# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/)

## [Unreleased]

### Added

- `deacon index list` shows all available remote index names, aliases etc. including compact `.pidx` variants.
- `deacon filter --debug` reports per-hit kdust complexity.
- `deacon kdust` streams FASTX (file or stdin) and prints a histogram of minimizer kdust complexity in 0.01-wide bins (the last including 1.0), for chosen `-k` and `-w`. `--raw` prints every minimizer instead.

### Changed

- `deacon index fetch` resolves filename aliases through a new repository manifest json, validating manifest-defined sizes and checksums upon fetch. `DEACON_REPOSITORY_URL` now points to a manifest json file, which as before can be overriden to use a custom, self-hosted index catalogue should you wish. but this should now point at the manifest.json rather than its parent.
- `deacon index fetch` uses the asset filename in the manifest's `default_index` when no index name is given.

## [0.20.0] - 2026-11-18

### Added

- `deacon filter` automatically detects gzip-, zstd- and xz-compressed FASTX received via stdin enabling, for example, many fastq.gz files to be piped into `deacon filter` without need for slow `zcat` or `gzip -dc` .
- Optionally short circuit filtering in `deacon filter` using `-` in place of an index. Useful for fast base counting etc.

### Changed
- `deacon index fetch` skips downloading an index if it already exists in the output location, unless `--force`d (`-f`).
- Improved wasm performance with gzip-compressed input
- Cargo features: gzip and zstd i/o are now part of `io`, `compression` is renamed `xz`, and `gz` is removed.


### Fixed

- `deacon index fetch` no longer saves truncated downloads as complete indexes.
- Truncated FASTQ input now raises an error

### Removed

- Undocumented bzip2 input support

## [0.19.1] - 2026-10-26

### Changed

- 20-30% increased filtering throughput for gzipped FASTX. The `gz` feature now enables optimised gzip i/o without other compression formats.
- Doubled filtering throughput under WebAssembly thanks to new `simd128` code paths added across packed-seq 5.1.1, seq-hash 0.2.1 and simd-minimizers 3.1.0, and an improved memchr-based FASTX parser.

### Fixed

- `deacon-wasm` parsing of input chunks starting with a newline.

## [0.19.0] - 2026-10-21

### Added

- `deacon index build` accepts CBQ (`.cbq`/`.cba`) input

### Changed

- Much faster, sharded `deacon index build`, using typically less memory. <5s for chm13v2 on M5.
- Improved `deacon filter` performance in some scenarios, most notably for sequences with many minimizer hits to the index, where early exit enables fewer membership queries without changing results. `--debug <PATH>` mode disables early exit. Paired filtering performance also improved for both low-hit and high-hit sequences.
- Commands that write indexes optimise *k*-mer order for loading speed. Identical *k*-mer sets are always written in the same order.
- Breaking Rust API overhaul
- Uses `tracing` crate for stderr logging with timestamps. Rust callers set verbosity.
- Rather than write to stderr, `deacon filter --debug <PATH>` writes a TSV (`id`, `len`, `hits`, `minimizers`, `match`, `keep`, `hit_kmers`) with one row per record. Path must end `.tsv`, `.tsv.gz`, `.tsv.zst` or `.tsv.xz`.
- Commands that write indexes detect uncaptured stdout and send it to `/dev/null` rather than clobber the current shell.
- `-q`/`--quiet` is now global.
- Python logging added via stdlib `logging` module. Removed `filter(quiet=)`, and `filter(debug=)` now takes a TSV path, matching CLI.

### Fixed

- Validate compression levels before touching outputs
- Properly surface errors finishing compressed output

## [0.18.0] - 2026-09-21

### Changed

- The relative threshold (`-r`) denominator now always equals the distinct minimizer count in a given record, pooled across both mates for paired reads. Previously only adjacent minimizers were deduplicated. Highly repetitive long reads are now more likely to be matched. Short read classification is unaffected unless using an extremely high non-standard relative threshold (`-r`).
- Relative threshold `-r` is now evaluated without rounding, enforcing the stated minimum. For a short sequence with 5 distinct minimizers and `-r 0.49` (with default `-a 2`), 3 hits rather than 2 hits are now required for a match.

## [0.17.1] - 2026-09-20

### Fixed

- Sound handling of rare (and horrid) Windows line endings in fastx input ([#101](https://github.com/bede/deacon/issues/101)). Previously `\r` was treated as an ambiguous base and would break minimizer selection in wrapped multiline fastx. Fixed via paraseq 0.6.0.
- Server mode continues after a failed request rather than exiting, and the client prints nicer errors.

## [0.17.0] - 2026-08-18

### Added

- `deacon filter --ordered` preserves output order via paraseq 0.5.0.  Arg `ordered` added to Python bindings and JSON summary.
- `deacon filter` accepts CBQ (BINSEQ) input and writes CBQ when given a `.cbq` path. Single and paired CBQ is supported. Output block size is the greater of `--cbq-block-size` (default 16 MiB) and the input block size given CBQ input. By convention an alternate `.cba` output extension writes CBQ without quality scores, implying `--discard-quality`.
- Python `Index.filter()` now exposes `check_pairs`, `summary`, and `cbq_block_size`, and accepts path-like objects for all paths.
- `deacon index intersect` accepts `w=1` indexes in any position after the first, intersecting them with an index of any `w`, as `deacon index diff` already does for its second index.

### Changed

- **Breaking (Python):** index/filter input paths are positional-only; options and all `Index.fetch()` arguments are keyword-only. `filter` also renames `fastq`/`fastq2` to `input`/`input2`.
- `index_diff` now derives k from the first index and no longer accepts a redundant k-mer length argument.
- Python filtering rejects `abs_threshold=0`, matching the CLI.
- Renamed `--fasta` (`-f`)/`output_fasta` to `--discard-quality`/`discard_quality`.

### Removed

- Removed the redundant `-k`/`--kmer-length` option from `deacon index diff`; use `-w 1` to subtract every k-mer from a FASTX source.
- Removed `--rename-random` CLI arg and `rename_random` from the JSON summary and Python bindings.

## [0.16.0] - 2026-08-09

### Added

- Support for filtering using smaller static fuse filter indexes (`.pidx`). These can be generated from standard Deacon indexes using `deacon index freeze`. Fuse filters reduce index size from ~64 bits/k-mer to ~36 bits/k-mer using default 32 bit fingerprints, or to ~18 bits/k-mer using 16 bit fingerprints. Default 32 bit fingerprints deliver a negligible false positive rate of ~2<sup>-32</sup>.
- Browser-based streaming FASTA/FASTQ filtering with `deacon-wasm`.
- kdust, a per-k-mer sdust-based complexity measure (0.0-1.0) for discarding low complexity minimizers. Apply it by filtering an existing index with `deacon index filter -c`, or at filter time with `deacon filter -c`, leaving the index unchanged.
- `deacon filter --interleaved` treats the input file/stream as interleaved pairs. The existing way to filter interleaved reads from stdin (`deacon filter INDEX - -`) is unaffected.
- `deacon filter --check-pairs` validates matching Illumina CASAVA or legacy `/1`/`/2` paired record names.
- Python bindings published to PyPI as `deacon` (maturin/PyO3).
- `deacon index diff` now accepts a `w=1` second source (fastx with `-w 1`, or a `w=1` index) for exact k-mer subtraction, removing every k-mer it contains from the first index regardless of the first index's window size.
- `deacon server status` shows whether a server is running, and its index.

### Changed

- Improved `deacon index diff` performance on fastx files.
- `deacon index build` reports progress once per Gbp rather than once per sequence, reducing overheads when indexing many small sequences.
- Bumped `simd-minimizers` and `packed-seq` dependencies.
- The `deacon-wasm` browser build now compiles with `simd128` enabled for faster minimizer computation.
- Relative (`-r`) and complexity (`-c`) thresholds outside 0.0-1.0 are rejected.

### Fixed

- Fixed truncated `.zst` output caused by a missing end-of-frame epilogue.

## [0.15.0] - 2026-03-13

### Fixed

- Fixed `--rename` counter across read batch boundaries
- Fixed paired read renaming.

## [0.14.0] - 2026-02-25

### Added

- `deacon filter` accepts `--fasta` (`-f`) to force FASTA-formatted output even if input is FASTQ. By default `deacon filter` outputs data in the same format as the input.
- `deacon filter` accepts named pipes / process substitution as input files.

## [0.13.2] - 2025-11-21

### Added

- `deacon filter` accepts `--rename-random` for anonymising read names using both incrementing and random (64 bit) integers to practically assure uniqueness. This mitigates a reported issue relating to identical read names across separate files causing problems during upload to the Eurpean Nucleotide Archive.

### Changed

- Groundwork for ensuring Bioconda binaries are always built for the most portable `x86-64-v3` (AVX2) target supporting all AMD and Intel CPUs released in the last decade.
- The crate `minreq` now uses the `rustls` backend enabling native compilation on a wider range of Linux systems. Implements a workaround for the previously described `rustls` & `ring` issue on MacOS ARM runners.

## [0.13.1] - 2025-11-14

### Changed

- `deacon index fetch` now uses `minreq` rather than `ureq` to download indexes, removing dependency on `rustls` & `ring`, which caused a curious build error on Bioconda arm64 MacOS runners, meaning that 0.13.0 was released via Cargo only.

## [0.13.0] - 2025-11-11

### Added

- Command `deacon index fetch` for downloading prebuilt indexes by name. If no index name is specified, the `panhuman-1` index is downloaded.
- Parallel gzip compression of output files with automatic ~1:1 thread allocation between filtering and compression tasks if .gz extensions for `--output` (`-o`) and `--output2` (`-O`) arguments are detected.
  - Automatic thread allocation can be overriden using new `--compression-threads` argument.
  - ~3x faster filtering when reading and writing gzip-compressed Illumina FASTQs.

## [0.12.0] - 2025-10-16

### Added

- Command `deacon index intersect` for finding the intersection of two or more minimizer indexes.
-  Command `deacon index dump` for extracting minimizers from an index as plain text (FASTA).
- Command `deacon cite` showing citation info.

### Changed
- Graceful handling of empty compressed input files.
- Fixes bug where `--debug` incorrectly showed the complement of the hitting minimizer.
- Uses paraseq 0.4.3, addressing a bug identified in paraseq 0.4.2 causing FASTQ records without a trailing newline byte to be ignored.
- 2x increase in filtering throughput on arm64 / MacOS systems enabled by a series of optimisations in latest versions of libraries packed-seq, seq-hash and simd-minimizers.


## [0.11.0] - 2025-10-07

### Added

- Local (socket) server mode, enabling successive filter commands to be handled by a persistent server process for low latency filtering.
- Support for longer k-mers of up to length 61, where k+w ≤ 96 (packed-seq 4.1.1). 

### Changed

- Much faster paired read filtering, particularly from separate input files which are now decompressed in parallel.
- Faster indexing and index loading.
- While minimizers containing non-ACGT nucleotides were already discarded, minimizer selection could still be influenced by non-ACGT nucleotides present in the window, occasionally impacting results. Enabled by changes in simd-minimizers ≥ 2.0, entire windows containing non-ACGT nucleotides are discarded. Records containing non-ACGT nucleotides may therefore be classified differently in this release.
- Redesigned index format (v3).
  - Index now stores 'concrete' k-mers using using 2*k rather than 64bit `xxh3` k-mer hashes.
  - Eliminates [tiny] risk of false positive matches caused by xxh3 collisions.
  - Serialised k-mers are byte-aligned, balancing efficient storage and deserialisation speed.
  - Index disk footprint reduced by 10%.
  - Paves way for painless future adoption of faster HashSet implementations.
  - Paves way for future index introspection functionality.
- `RapidHashSet` (`rapidhash::fast`) replaces combined use of `xxHash` (`xxh3`) and `FxHashSet` 
- Fails gracefully given empty input files.
- Bugfix for paired read I/O.
- Feature gating for reduced compile times.

### Removed

- Removed `--capacity` argument, which was easily misused for little performance benefit.

## [0.10.0] - 2025-09-01

### Added

- Support for k-mer length up to 57 (previously 32).

## [0.9.0] - 2025-08-15

### Changed

- Performance optimisations deliver up to 80% faster filtering with unchanged accuracy.

  - \>2Gbp/s with uncompressed long read input.

  - \>500Mbp/s with gzip-compressed long read input.

## [0.8.1] - 2025-08-14

### Changed

- Fixes bug handling multiline FASTA input introduced in 0.8.0.
- Fixes bug handling paired reads introduced in 0.8.0 which could lead to mispaired read output.

## [0.8.0] - 2025-08-11

### Added

- Added new independent absolute (`-a`) and relative (`-r`) match thresholds with respective default values of 2 and 0.01 (1%). The new default relative threshold improves specificity for long sequences over the previous absolute-only default threshold without affecting short read accuracy. These replace the previous dual purpose `-m` parameter which could accept _either_ an absolute (integer) threshold _or_ a relative (float) threshold. 
- `deacon index` now offers the ability to discard minimizers with information content below a specified scaled Shannon `--entropy` (`-e`) threshold. This is disabled by default.
- `deacon filter` now has a `--debug` mode which prints all records with minimizer matches to stderr including the matched minimizer sequence(s).
- The default worst-case hash table capacity preallocation used in `deacon index union` operations can now be overriden with the new `--capacity` (`-c`) argument, in similar fashion to `deacon index build`. 

### Changed

- Filtering performance has improved dramatically on multicore systems due to improved work allocation using the Paraseq library. Filtering at >1Gbp/s is possible with uncompressed long sequences, and >500Mbp/s is achievable on many systems with Gzip-compressed long reads.
- Minimizers containing ambiguous nucleotides are now ignored.

### Removed

- The filtering argument `--matches` (`-m`) has been removed and replaced with `--abs-threshold` (`-a`) and `--rel-threshold` (`-r`).




## [0.7.0] - 2025-07-08

### Added
- `deacon index diff` optionally accepts a fastx file or stream in place of a second index. This enables index masking using massive sequence collections without the need to first index them.

### Changed
- Deacon uses the recently added `simd-minimizers::iter_canonical_minimizer_values()`, increasing filtering speed by up to 50% on Linux/x86_64 systems. Speeds of 1Gbp/s are now possible with uncompressed FASTA input.
  - Index format is now version 2. Existing indexes must be rebuilt for use with this version. A new version of the panhuman-1 index is available from Zenodo and object storage. Attempting to load an incompatible index throws an error.
- Position-dependent IUPAC ambiguous base canonicalisation was replaced with a simpler and faster fixed mapping, meaning that records containing ambiguous IUPAC bases may be classified differently to before.
- `deacon index union` now automatically preallocates the required hash table capacity, eliminating slowdowns when combining indexes.
- Compatible minimizer _k_ and _w_ is now validated (k+w-1 must be odd) prior to indexing.
- Default index capacity is now 400M (Was 500).


## [0.6.0] - 2025-06-25

### Added

- Support for the .xz compression format via liblzma.
- Adjustable filter output compression level with `--compression-level`.
- Report fields `seqs_out_proportion` and `bp_out_proportion`.

### Changed

- Use zlib-rs for much faster gzip decompression.
- Displays number and proportion of _retained_ reads and base pairs during filtering.

## [0.5.0] - 2025-06-11

### Added

- `--deplete` (`-d`) flag to remove index matches.
- Support for relative thresholds (floats between 0.0 and 1.0) for required minimizer hits to `--matches`.
- `-O` short argument name for `--output2`.
- Tests.

### Changed

- Default filtering behaviour now _passes_ index matches. Use `--deplete` (`-d`) to remove matches.
- Renamed `--nucleotides` (`-n`) to `--prefix-length` (`-p`).
- Renamed `--report` to `--summary`.

### Removed

- `--invert` argument has been removed.

## [0.4.0] - 2025-05-23

### Added

- Non-interleaved paired output file support (`--output2`).

### Changed

- Faster indexing.
- Renamed `--log` argument to `--report`.
- Filter stats are now always sent to stderr (a json report can be written wherever one chooses).
- For paired input sequences, identical minimizer hits in both mates of a read pair are now counted only once.

## [0.3.0] - 2025-05-09

### Added

- Parallel filtering.
  - Up to 10x faster from initial testing.
  - Configurable with new `--threads` parameter.
  - Uses available CPU cores by default (`--threads 0`).
- Tests.

### Changed

- Default minimizer parameters changed to k=31 and w=15.

## [0.2.0] - 2025-04-23

### Added

- Paired read support using either third positional argument or interleaved stdin.

### Changed

- Faster indexing.
- More accurate default parameters.
- Optional argument changes.
- Refactored lib.rs.
- Dependency updates.
  - Bincode2.

## [0.1.0] - 2025-03-14

### Added

- Initial experimental release.
