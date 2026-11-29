mod server;

use anyhow::{Context, Result};
use clap::{Args, Parser, Subcommand};
use deacon::{
    BuildConfig, ComplexityAlgorithm, DEFAULT_CBQ_BLOCK_SIZE_MIB, DEFAULT_KMER_LENGTH,
    DEFAULT_WINDOW_SIZE, FilterConfig, FilterParams, filter_files, index_build, index_diff,
    index_dump, index_filter, index_freeze, index_info, index_intersect, index_union, kdust_stream,
    load_filter_index,
};
#[cfg(feature = "fetch")]
use deacon::{index_fetch_named, index_list};
use serde::{Deserialize, Serialize};
use std::io::IsTerminal;
use std::path::PathBuf;
use std::str::FromStr;
use std::sync::Arc;
use std::time::Instant;
use tracing::{Level, warn};

#[derive(Parser, Serialize, Deserialize)]
#[command(author, version, about, long_about = None)]
struct Cli {
    #[command(subcommand)]
    command: Command,
    #[arg(long)]
    /// Execute command using an existing server process
    use_server: bool,
    /// Suppress progress and info messages
    #[arg(short = 'q', long = "quiet", global = true, display_order = 998)]
    quiet: bool,
}

#[derive(Subcommand, Serialize, Deserialize)]
enum Command {
    /// Build, inspect, compose and fetch minimizer indexes
    Index {
        #[command(subcommand)]
        command: IndexCommand,
    },
    /// Retain or deplete sequence records with sufficient minimizer hits to the index
    Filter(FilterArgs),
    /// Stream FASTX and print a histogram of minimizer kdust complexity (TSV)
    Kdust(KdustArgs),
    /// Start/stop a server process for reduced latency filtering
    Server {
        #[command(subcommand)]
        command: ServerCommand,
    },
    /// Show citation information
    Cite,
}

#[derive(Subcommand, Serialize, Deserialize)]
enum ServerCommand {
    /// Start the server
    Start {
        /// Number of execution threads (0 = auto)
        #[arg(short = 't', long = "threads", default_value_t = 8)]
        threads: u16,
    },
    /// Print whether a server is running and the current index.
    Status,
    /// Stop the running server
    Stop,
}

#[derive(Subcommand, Serialize, Deserialize)]
enum IndexCommand {
    /// Index minimizers in a FASTX/CBQ file
    Build(BuildArgs),
    /// Combine multiple minimizer indexes (A ∪ B…)
    Union {
        /// Path(s) to one or more index file(s)
        #[arg(required = true)]
        inputs: Vec<PathBuf>,

        /// Path to output file (stdout if not specified)
        #[arg(short = 'o', long = "output")]
        output: Option<PathBuf>,
    },
    /// Intersect multiple minimizer indexes (A ∩ B…)
    Intersect {
        /// Path(s) to two or more index file(s)
        #[arg(required = true)]
        inputs: Vec<PathBuf>,

        /// Path to output file (stdout if not specified)
        #[arg(short = 'o', long = "output")]
        output: Option<PathBuf>,
    },
    /// Subtract minimizers in one index from another (A - B)
    Diff {
        /// Path to first index file
        #[arg(required = true)]
        first: PathBuf,

        /// Second index or FASTX path (- for FASTX stdin)
        #[arg(required = true)]
        second: PathBuf,

        /// Window size for FASTX input (defaults to the first index, w=1 uses every k-mer)
        #[arg(short = 'w', long = "window-size")]
        window_size: Option<u8>,

        /// Number of execution threads (0 = auto)
        #[arg(short = 't', long = "threads", default_value_t = 8)]
        threads: u16,

        /// Path to output file (stdout if not specified)
        #[arg(short = 'o', long = "output")]
        output: Option<PathBuf>,
    },
    /// Dump minimizer index to FASTA
    Dump {
        /// Path to index file
        index: PathBuf,

        /// Path to output file (stdout if not specified)
        #[arg(short = 'o', long = "output")]
        output: Option<PathBuf>,
    },
    /// Discard minimizers below a complexity threshold
    Filter {
        /// Path to index file
        index: PathBuf,

        /// Complexity measure
        #[arg(short = 'a', long = "algorithm", value_enum, default_value_t = ComplexityAlgorithm::Kdust)]
        algorithm: ComplexityAlgorithm,

        /// Discard minimizers with complexity below this threshold (0.0-1.0, ~0.9 recommended for kdust)
        #[arg(short = 'c', long = "complexity-threshold", value_parser = parse_unit_interval::<f32>)]
        threshold: f32,

        /// Invert: keep only minimizers below the threshold
        #[arg(short = 'i', long = "invert")]
        invert: bool,

        /// Path to output file (stdout if not specified)
        #[arg(short = 'o', long = "output")]
        output: Option<PathBuf>,
    },
    /// Show index information
    Info {
        /// Path to index file
        index: PathBuf,
    },
    /// Freeze an index into a binary fuse filter (BFF) index (k<=32)
    Freeze {
        /// Path to input index file
        index: PathBuf,

        /// Path to output file (stdout if not specified)
        #[arg(short = 'o', long = "output")]
        output: Option<PathBuf>,

        /// Fingerprint width in bits: 32 (FP ~2^-32, ~36 bits/key) or 16 (FP ~2^-16, ~18 bits/key)
        #[arg(short = 'b', long = "bits", default_value_t = 32, value_parser = parse_fingerprint_bits)]
        bits: u8,
    },
    /// List prebuilt indexes and aliases
    #[cfg(feature = "fetch")]
    List,
    /// Fetch a prebuilt index
    #[cfg(feature = "fetch")]
    Fetch {
        /// Asset filename, group or alias (catalog default if omitted)
        index_name: Option<String>,

        /// Output file or directory (default: asset filename)
        #[arg(short = 'o', long = "output")]
        output: Option<PathBuf>,

        /// Download even if the output file exists
        #[arg(short = 'f', long = "force")]
        force: bool,
    },
}

#[derive(Args, Serialize, Deserialize)]
struct FilterArgs {
    /// Path to minimizer index file (- for none, matching no records)
    index: PathBuf,

    /// FASTX/CBQ input path (- for stdin)
    #[arg(default_value = "-")]
    input: PathBuf,

    /// Second paired FASTX input path
    input2: Option<PathBuf>,

    /// Minimum absolute number of distinct minimizer hits for a match
    #[arg(short = 'a', long = "abs-threshold", default_value_t = 2, value_parser = clap::value_parser!(u16).range(1..))]
    abs_threshold: u16,

    /// Minimum proportion of distinct minimizer hits for a match (0.0-1.0)
    #[arg(short = 'r', long = "rel-threshold", default_value_t = 0.01, value_parser = parse_unit_interval::<f64>)]
    rel_threshold: f64,

    /// Search only the first N nucleotides per sequence (0 = entire sequence)
    #[arg(short = 'p', long = "prefix-length", default_value_t = 0)]
    prefix_length: usize,

    /// Ignore minimizer hits below this kdust complexity threshold (0.0-1.0)
    #[arg(short = 'c', long = "complexity-threshold", value_parser = parse_unit_interval::<f32>)]
    complexity_threshold: Option<f32>,

    /// Discard matching sequences (invert filtering behaviour)
    #[arg(short = 'd', long = "deplete", default_value_t = false)]
    deplete: bool,

    /// Replace sequence headers with incrementing numbers (deterministic with --ordered)
    #[arg(short = 'R', long = "rename", default_value_t = false)]
    rename: bool,

    /// Output path (FASTX to stdout by default, detects .gz, .zst, .xz, .cbq, .cba)
    #[arg(short = 'o', long = "output")]
    output: Option<PathBuf>,

    /// Second paired FASTX output path (detects .gz, .zst, .xz)
    #[arg(short = 'O', long = "output2")]
    output2: Option<PathBuf>,

    /// Path to JSON summary output file
    #[arg(short = 's', long = "summary")]
    summary: Option<PathBuf>,

    /// Number of threads (0 = auto)
    #[arg(short = 't', long = "threads", default_value_t = 8)]
    threads: u16,

    /// Number of threads used for output compression (0 = auto)
    #[arg(long = "compression-threads", default_value_t = 0)]
    compression_threads: u16,

    /// Output compression level (1-9 for gz & xz, 1-22 for zstd including CBQ)
    #[arg(long = "compression-level", default_value_t = 2)]
    compression_level: u8,

    /// CBQ output block size in MiB (raised to input block size if larger)
    #[arg(
        long = "cbq-block-size",
        default_value_t = DEFAULT_CBQ_BLOCK_SIZE_MIB,
        value_parser = clap::value_parser!(u16).range(1..=1024)
    )]
    cbq_block_size: u16,

    /// Emit FASTA or quality-free CBQ
    #[arg(long = "discard-quality", default_value_t = false)]
    discard_quality: bool,

    /// Treat INPUT as interleaved paired records from single file or stdin
    #[arg(
        long = "interleaved",
        default_value_t = false,
        conflicts_with = "input2"
    )]
    interleaved: bool,

    /// Preserve input record ordering (deterministic, slightly slower)
    #[arg(long = "ordered", default_value_t = false)]
    ordered: bool,

    /// Validate paired record names (Illumina CASAVA or /1 /2 suffixes)
    #[arg(long = "check-pairs", default_value_t = false)]
    check_pairs: bool,

    /// Write per-record minimizer hits to TSV (.tsv[.gz|.zst|.xz])
    #[arg(long = "debug", value_name = "PATH")]
    debug: Option<PathBuf>,
}

impl FilterArgs {
    /// Build library config.
    fn to_config(&self) -> FilterConfig {
        if self.output2.is_some() && self.input2.is_none() && !self.interleaved {
            warn!("Ignoring --output2 without a second input");
        }
        FilterConfig {
            input_path: self.input.clone(),
            input2_path: self.input2.clone(),
            interleaved: self.interleaved,
            check_pairs: self.check_pairs,
            output_path: self.output.clone(),
            output2_path: self.output2.clone(),
            params: FilterParams {
                abs_threshold: self.abs_threshold as usize,
                rel_threshold: self.rel_threshold,
                prefix_length: self.prefix_length,
                deplete: self.deplete,
            },
            summary_path: self.summary.clone(),
            rename: self.rename,
            discard_quality: self.discard_quality,
            ordered: self.ordered,
            threads: self.threads,
            compression_level: self.compression_level,
            cbq_block_size: self.cbq_block_size,
            compression_threads: self.compression_threads,
            debug: self.debug.clone(),
            progress: true,
        }
    }
}

#[derive(Args, Serialize, Deserialize)]
struct KdustArgs {
    /// FASTX input path (- for stdin)
    #[arg(default_value = "-")]
    input: PathBuf,

    /// K-mer length (k+w-1 must be <= 96 and odd)
    #[arg(short = 'k', default_value_t = DEFAULT_KMER_LENGTH)]
    kmer_length: u8,

    /// Minimizer window size (w=1 uses every k-mer)
    #[arg(short = 'w', default_value_t = DEFAULT_WINDOW_SIZE)]
    window_size: u8,

    /// Print every minimizer (id, k-mer, kdust) instead of a histogram
    #[arg(long = "raw")]
    raw: bool,

    /// Path to output file (stdout if not specified)
    #[arg(short = 'o', long = "output")]
    output: Option<PathBuf>,
}

#[derive(Args, Serialize, Deserialize)]
struct BuildArgs {
    /// FASTX/CBQ input path (- for stdin)
    input: PathBuf,

    /// K-mer length used for indexing (k+w-1 must be <= 96 and odd)
    #[arg(short = 'k', default_value_t = DEFAULT_KMER_LENGTH)]
    kmer_length: u8,

    /// Minimizer window size used for indexing
    #[arg(short = 'w', default_value_t = DEFAULT_WINDOW_SIZE)]
    window_size: u8,

    /// Path to output file (stdout if not specified)
    #[arg(short = 'o', long = "output")]
    output: Option<PathBuf>,

    /// Number of execution threads (0 = auto)
    #[arg(short = 't', long = "threads", default_value_t = 8)]
    threads: u16,
}

/// Parse and validate the BFF fingerprint width (16 or 32 bits)
fn parse_fingerprint_bits(s: &str) -> Result<u8, String> {
    match s {
        "16" => Ok(16),
        "32" => Ok(32),
        _ => Err(format!("expected 16 or 32, got `{s}`")),
    }
}

fn parse_unit_interval<T>(s: &str) -> Result<T, String>
where
    T: Copy + FromStr + Into<f64> + std::fmt::Display,
    T::Err: std::fmt::Display,
{
    let value = s.parse::<T>().map_err(|e| e.to_string())?;
    deacon::validate_unit_interval("threshold", value).map_err(|e| e.to_string())?;
    Ok(value)
}

fn print_citation() {
    println!("Bede Constantinides, John Lees, Derrick W Crook.");
    println!("\"Deacon: fast sequence filtering and contaminant depletion\"");
    println!("bioRxiv 2025.06.09.658732");
    println!("https://doi.org/10.1101/2025.06.09.658732");
}

/// Refuse to write binary index data directly to an interactive terminal.
fn ensure_index_output_is_redirected(output: &mut Option<PathBuf>) -> Result<()> {
    if output.is_none() && std::io::stdout().is_terminal() {
        warn!("Stdout is a tty, output bytes will be sent to /dev/null");
        *output = Some(PathBuf::from("/dev/null"));
    }
    Ok(())
}

fn main() -> Result<()> {
    // Check runtime AVX2 support if compiled with it
    ensure_simd::ensure_simd();

    let cli = Cli::parse();

    tracing_subscriber::fmt()
        .compact()
        .with_target(false)
        .with_writer(std::io::stderr)
        .with_ansi(std::io::stderr().is_terminal())
        .with_max_level(if cli.quiet { Level::WARN } else { Level::INFO })
        .with_timer(tracing_subscriber::fmt::time::ChronoLocal::new(
            "%H:%M:%S".to_string(),
        ))
        .init();

    // Warn if built without AVX2 or NEON
    #[cfg(not(any(target_feature = "avx2", target_feature = "neon")))]
    warn!(
        "SIMD acceleration is unavailable. For best performance, compile with `RUSTFLAGS=\"-C target-cpu=native\" cargo build --release`"
    );

    if let Command::Server {
        command: ServerCommand::Start { threads },
    } = &cli.command
    {
        return server::start(*threads);
    }
    if cli.use_server || matches!(cli.command, Command::Server { .. }) {
        return server::send(&cli.command);
    }

    process_command(cli.command, cli.quiet)?;

    Ok(())
}

fn process_command(command: Command, quiet: bool) -> Result<(), anyhow::Error> {
    match command {
        Command::Cite => {
            print_citation();
        }
        Command::Server { .. } => {
            unreachable!("Server commands are handled before this function is called")
        }
        Command::Index { command } => match command {
            IndexCommand::Build(mut args) => {
                ensure_index_output_is_redirected(&mut args.output)?;
                let config = BuildConfig {
                    input_path: args.input,
                    kmer_length: args.kmer_length,
                    window_size: args.window_size,
                    output_path: args.output,
                    threads: args.threads,
                };
                index_build(&config).context("Failed to run index build command")?;
            }
            IndexCommand::Info { index } => {
                index_info(&index).context("Failed to run index info command")?;
            }
            #[cfg(feature = "fetch")]
            IndexCommand::List => index_list(std::io::stdout().lock())?,
            #[cfg(feature = "fetch")]
            IndexCommand::Fetch {
                index_name,
                output,
                force,
            } => {
                index_fetch_named(index_name.as_deref(), output.as_deref(), force, !quiet)?;
            }
            IndexCommand::Union { inputs, mut output } => {
                ensure_index_output_is_redirected(&mut output)?;
                index_union(&inputs, output.as_deref())
                    .context("Failed to run index union command")?;
            }
            IndexCommand::Intersect { inputs, mut output } => {
                ensure_index_output_is_redirected(&mut output)?;
                index_intersect(&inputs, output.as_deref())
                    .context("Failed to run index intersect command")?;
            }
            IndexCommand::Diff {
                first,
                second,
                window_size,
                mut output,
                threads,
            } => {
                ensure_index_output_is_redirected(&mut output)?;
                index_diff(&first, &second, output.as_deref(), window_size, threads)
                    .context("Failed to run index diff command")?;
            }
            IndexCommand::Dump { index, output } => {
                index_dump(&index, output.as_deref())
                    .context("Failed to run index dump command")?;
            }
            IndexCommand::Filter {
                index,
                algorithm,
                threshold,
                invert,
                mut output,
            } => {
                ensure_index_output_is_redirected(&mut output)?;
                index_filter(&index, output.as_deref(), algorithm, threshold, invert)
                    .context("Failed to run index filter command")?;
            }
            IndexCommand::Freeze {
                index,
                mut output,
                bits,
            } => {
                ensure_index_output_is_redirected(&mut output)?;
                index_freeze(&index, output.as_deref(), bits)
                    .context("Failed to run index freeze command")?;
            }
        },
        Command::Kdust(args) => {
            kdust_stream(
                &args.input,
                args.kmer_length,
                args.window_size,
                args.raw,
                args.output.as_deref(),
            )
            .context("Failed to run kdust command")?;
        }
        Command::Filter(args) => {
            filter(&args, quiet).context("Failed to run filter command")?;
        }
    }

    Ok(())
}

fn filter(args: &FilterArgs, quiet: bool) -> Result<()> {
    let config = FilterConfig {
        progress: !quiet,
        ..args.to_config()
    };
    let start = Instant::now();
    let index = load_filter_index(&args.index, args.complexity_threshold)?;
    let load_time = start.elapsed();
    let label = args.index.to_string_lossy();
    filter_files(Arc::new(index), &label, Some(load_time), &config)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn check_pairs_survives_server_message_roundtrip() {
        let cli = Cli::try_parse_from([
            "deacon",
            "filter",
            "--check-pairs",
            "index.idx",
            "r1.fastq",
            "r2.fastq",
        ])
        .unwrap();
        let encoded = serde_json::to_vec(&cli.command).unwrap();
        let decoded: Command = serde_json::from_slice(&encoded).unwrap();

        assert!(matches!(
            decoded,
            Command::Filter(FilterArgs {
                check_pairs: true,
                ..
            })
        ));
    }
}
