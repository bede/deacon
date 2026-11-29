use assert_cmd::cargo;
use std::fs;
use std::path::Path;
use tempfile::tempdir;

// Create one of several test fastas with sequences long enough for k=31
fn create_test_fasta(path: &Path, variant: usize) {
    let fasta_content = match variant {
        1 => {
            ">seq1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n>seq2\nCGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTA\n"
        }
        2 => {
            ">seq1\nTGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCA\n>seq2\nGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCAT\n"
        }
        _ => {
            ">seq1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n>seq2\nGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC\n"
        }
    };
    fs::write(path, fasta_content).unwrap();
}

// 300bp sequence yielding 38 distinct minimizers at k=31, w=15
const DIVERSE_SEQ: &str = "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTGTGATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGACTGGCATTTTTATTACACTCAGAAACAGAACTCGGGTAATTTTGACAGGTCACGCAGAGGCGCGCCCTCCTGAAGTGCGTGGACACTCGCTATGAATCTCTGATTTACCCACTCTGCCAAACTCCAGCGCGGTCAGTTCCATCACCCTAAGTAACCGAATAATGCGTTCGCTCTATTGACT";

fn create_diverse_fasta(path: &Path) {
    fs::write(path, format!(">seq1\n{}\n", DIVERSE_SEQ)).unwrap();
}

// Index builder helper
fn build_index(fasta_path: &Path, bin_path: &Path) {
    let mut cmd = cargo::cargo_bin_cmd!("deacon");
    cmd.arg("index")
        .arg("build")
        .arg(fasta_path)
        .arg("-o")
        .arg(bin_path)
        .assert()
        .success();

    // Check file exists and isn't empty
    assert!(
        bin_path.exists(),
        "Index file wasn't created at {:?}",
        bin_path
    );
    assert!(
        fs::metadata(bin_path).unwrap().len() > 0,
        "Index file is empty"
    );
}

#[test]
fn test_index_build() {
    let temp_dir = tempdir().unwrap();
    let fasta_path = temp_dir.path().join("test.fasta");
    let bin_path = temp_dir.path().join("test.bin");

    create_test_fasta(&fasta_path, 1);

    // Build index and save to file using -o
    build_index(&fasta_path, &bin_path);
}

#[test]
fn test_index_build_with_custom_kmer_window() {
    let temp_dir = tempdir().unwrap();
    let fasta_path = temp_dir.path().join("test.fasta");
    let bin_path = temp_dir.path().join("test.bin");

    create_test_fasta(&fasta_path, 1);

    // Build index with custom k-mer length and window size using -o
    let mut cmd = cargo::cargo_bin_cmd!("deacon");
    cmd.arg("index")
        .arg("build")
        .arg(fasta_path)
        .arg("-k")
        .arg("15")
        .arg("-w")
        .arg("11")
        .arg("-o")
        .arg(&bin_path)
        .assert()
        .success();

    // Check file exists and isn't empty
    assert!(bin_path.exists());
    assert!(fs::metadata(&bin_path).unwrap().len() > 0);
}

#[test]
fn test_index_union() {
    let temp_dir = tempdir().unwrap();
    let fasta1_path = temp_dir.path().join("test1.fasta");
    let fasta2_path = temp_dir.path().join("test2.fasta");
    let bin1_path = temp_dir.path().join("test1.bin");
    let bin2_path = temp_dir.path().join("test2.bin");
    let combined_path = temp_dir.path().join("combined.bin");

    // Create different test FASTA files
    create_test_fasta(&fasta1_path, 1);
    create_test_fasta(&fasta2_path, 2);

    // Build indexes
    build_index(&fasta1_path, &bin1_path);
    build_index(&fasta2_path, &bin2_path);

    // Combine indexes
    let mut cmd = cargo::cargo_bin_cmd!("deacon");
    cmd.arg("index")
        .arg("union")
        .arg("-o")
        .arg(&combined_path)
        .arg(&bin1_path)
        .arg(&bin2_path)
        .assert()
        .success();

    // Check combined file exists
    assert!(combined_path.exists());

    // The combined size, should be larger than either index
    let combined_size = fs::metadata(&combined_path).unwrap().len();
    let bin1_size = fs::metadata(&bin1_path).unwrap().len();
    let bin2_size = fs::metadata(&bin2_path).unwrap().len();

    let max_individual_size = std::cmp::max(bin1_size, bin2_size);
    assert!(
        combined_size >= max_individual_size,
        "Combined index size {} should be at least as large as the largest individual index size {}",
        combined_size,
        max_individual_size
    );
}

#[test]
fn test_index_diff() {
    let temp_dir = tempdir().unwrap();
    let fasta1_path = temp_dir.path().join("test1.fasta");
    let fasta2_path = temp_dir.path().join("test2.fasta");
    let bin1_path = temp_dir.path().join("test1.bin");
    let bin2_path = temp_dir.path().join("test2.bin");
    let result_path = temp_dir.path().join("result.bin");

    // Create test FASTAs
    create_test_fasta(&fasta1_path, 1);
    create_test_fasta(&fasta2_path, 2);

    // Build indexes
    build_index(&fasta1_path, &bin1_path);
    build_index(&fasta2_path, &bin2_path);

    // Diff second index from first
    let mut cmd = cargo::cargo_bin_cmd!("deacon");
    cmd.arg("index")
        .arg("diff")
        .arg("-o")
        .arg(&result_path)
        .arg(&bin1_path)
        .arg(&bin2_path)
        .assert()
        .success();

    // Check diffed file exists
    assert!(result_path.exists());

    // The diffed should be smaller than or equal to the first index
    let result_size = fs::metadata(&result_path).unwrap().len();
    let bin1_size = fs::metadata(&bin1_path).unwrap().len();

    assert!(
        result_size <= bin1_size,
        "Result index size {} should be less than or equal to the first index size {}",
        result_size,
        bin1_size
    );
}

#[test]
fn test_index_diff_three_methods() {
    let temp_dir = tempdir().unwrap();
    let fasta1_path = temp_dir.path().join("test1.fasta");
    let fasta2_path = temp_dir.path().join("test2.fasta");
    let bin1_path = temp_dir.path().join("test1.bin");
    let bin2_path = temp_dir.path().join("test2.bin");
    let result_index_path = temp_dir.path().join("result_index.bin");
    let result_fastx_path = temp_dir.path().join("result_fastx.bin");
    let result_stdin_path = temp_dir.path().join("result_stdin.bin");

    // Create test FASTAs with overlapping content
    create_test_fasta(&fasta1_path, 1);
    create_test_fasta(&fasta2_path, 2);

    // Build indexes
    build_index(&fasta1_path, &bin1_path);
    build_index(&fasta2_path, &bin2_path);

    // Method 1: Index + Index diff
    let output1 = cargo::cargo_bin_cmd!("deacon")
        .arg("index")
        .arg("diff")
        .arg("-o")
        .arg(&result_index_path)
        .arg(&bin1_path)
        .arg(&bin2_path)
        .output()
        .unwrap();
    assert!(output1.status.success());

    // Method 2: Index + FASTX file diff (with explicit w)
    let output2 = cargo::cargo_bin_cmd!("deacon")
        .arg("index")
        .arg("diff")
        .arg("-w")
        .arg("15")
        .arg("-o")
        .arg(&result_fastx_path)
        .arg(&bin1_path)
        .arg(&fasta2_path)
        .output()
        .unwrap();
    assert!(output2.status.success());

    // Method 3: Index + FASTX stdin diff (auto-detect k,w)
    let fasta2_content = fs::read(&fasta2_path).unwrap();
    let output3 = cargo::cargo_bin_cmd!("deacon")
        .arg("index")
        .arg("diff")
        .arg("-o")
        .arg(&result_stdin_path)
        .arg(&bin1_path)
        .arg("-")
        .write_stdin(fasta2_content)
        .output()
        .unwrap();
    assert!(output3.status.success());

    // All three result files should exist
    assert!(result_index_path.exists());
    assert!(result_fastx_path.exists());
    assert!(result_stdin_path.exists());

    // Parse the number of remaining minimizers from stderr output
    fn extract_remaining_count(stderr: &[u8]) -> usize {
        let stderr_str = String::from_utf8_lossy(stderr);
        for line in stderr_str.lines() {
            if line.contains("remaining") {
                // Look for pattern like "Removed X minimizers, Y remaining"
                if let Some(parts) = line.split_once("remaining") {
                    let before_remaining = parts.0;
                    // Look for the last number before "remaining"
                    for word in before_remaining.split_whitespace().rev() {
                        // Try to parse the word, removing trailing comma if present
                        let clean_word = word.trim_end_matches(',');
                        if let Ok(count) = clean_word.parse::<usize>() {
                            return count;
                        }
                    }
                }
            }
        }
        panic!(
            "Could not extract remaining minimizer count from stderr: {}",
            stderr_str
        );
    }

    let remaining1 = extract_remaining_count(&output1.stderr);
    let remaining2 = extract_remaining_count(&output2.stderr);
    let remaining3 = extract_remaining_count(&output3.stderr);

    // All three methods should produce the same number of remaining minimizers
    assert_eq!(
        remaining1, remaining2,
        "Index+Index ({}) and Index+FASTX ({}) should have same remaining count",
        remaining1, remaining2
    );
    assert_eq!(
        remaining1, remaining3,
        "Index+Index ({}) and Index+FASTX stdin ({}) should have same remaining count",
        remaining1, remaining3
    );

    // Verify all result files have the same size (they should be identical)
    let size1 = fs::metadata(&result_index_path).unwrap().len();
    let size2 = fs::metadata(&result_fastx_path).unwrap().len();
    let size3 = fs::metadata(&result_stdin_path).unwrap().len();

    assert_eq!(
        size1, size2,
        "Index+Index and Index+FASTX should produce same file size"
    );
    assert_eq!(
        size1, size3,
        "Index+Index and Index+FASTX stdin should produce same file size"
    );
}

#[test]
fn test_index_diff_auto_detect_parameters() {
    let temp_dir = tempdir().unwrap();
    let fasta1_path = temp_dir.path().join("test1.fasta");
    let fasta2_path = temp_dir.path().join("test2.fasta");
    let bin1_path = temp_dir.path().join("test1.bin");
    let result_auto_path = temp_dir.path().join("result_auto.bin");
    let result_explicit_path = temp_dir.path().join("result_explicit.bin");

    // Create test FASTAs
    create_test_fasta(&fasta1_path, 1);
    create_test_fasta(&fasta2_path, 2);

    // Build index with default parameters (k=31, w=15)
    build_index(&fasta1_path, &bin1_path);

    // Method 1: Auto-detect k,w from first index
    let output_auto = cargo::cargo_bin_cmd!("deacon")
        .arg("index")
        .arg("diff")
        .arg("-o")
        .arg(&result_auto_path)
        .arg(&bin1_path)
        .arg(&fasta2_path)
        .output()
        .unwrap();
    assert!(output_auto.status.success());

    // Method 2: Explicitly specify w (k always comes from the first index)
    let output_explicit = cargo::cargo_bin_cmd!("deacon")
        .arg("index")
        .arg("diff")
        .arg("-w")
        .arg("15")
        .arg("-o")
        .arg(&result_explicit_path)
        .arg(&bin1_path)
        .arg(&fasta2_path)
        .output()
        .unwrap();
    assert!(output_explicit.status.success());

    // Both should produce identical results
    let auto_content = fs::read(&result_auto_path).unwrap();
    let explicit_content = fs::read(&result_explicit_path).unwrap();

    assert_eq!(
        auto_content, explicit_content,
        "Auto-detected and explicit parameters should produce identical results"
    );
}

// Parse "Removed X minimizers, Y remaining" from diff stderr
fn extract_remaining_count(stderr: &[u8]) -> usize {
    let s = String::from_utf8_lossy(stderr);
    for line in s.lines() {
        if let Some((before, _)) = line.split_once("remaining") {
            for word in before.split_whitespace().rev() {
                if let Ok(count) = word.trim_end_matches(',').parse::<usize>() {
                    return count;
                }
            }
        }
    }
    panic!("Could not extract remaining count from stderr: {}", s);
}

// Parse "Distinct minimizer count: N" from index info stdout
fn extract_distinct_count(stdout: &[u8]) -> usize {
    let s = String::from_utf8_lossy(stdout);
    for line in s.lines() {
        if let Some((_, n)) = line.split_once("Distinct minimizer count:") {
            return n.trim().parse::<usize>().unwrap();
        }
    }
    panic!("Could not extract distinct count from stdout: {}", s);
}

// A w=1 index from length-k records has one minimizer per distinct record
#[test]
fn test_index_build_w1_exact_kmers() {
    let temp_dir = tempdir().unwrap();
    let fasta_path = temp_dir.path().join("test.fasta");
    let ref_path = temp_dir.path().join("ref.bin");
    let kmers_fa = temp_dir.path().join("kmers.fa");
    let kmers_idx = temp_dir.path().join("kmers.bin");

    create_test_fasta(&fasta_path, 1);
    build_index(&fasta_path, &ref_path);

    // Dump the index minimizers as length-k (31bp) fasta records
    cargo::cargo_bin_cmd!("deacon")
        .args(["index", "dump", "-o"])
        .arg(&kmers_fa)
        .arg(&ref_path)
        .assert()
        .success();
    let dumped = fs::read_to_string(&kmers_fa).unwrap();
    let record_count = dumped.lines().filter(|l| l.starts_with('>')).count();
    assert!(record_count > 0);

    // Build a w=1 index from those length-k records
    cargo::cargo_bin_cmd!("deacon")
        .args(["index", "build", "-w", "1", "-o"])
        .arg(&kmers_idx)
        .arg(&kmers_fa)
        .assert()
        .success();

    let info = cargo::cargo_bin_cmd!("deacon")
        .args(["index", "info"])
        .arg(&kmers_idx)
        .output()
        .unwrap();
    assert!(info.status.success());
    assert_eq!(
        extract_distinct_count(&info.stdout),
        record_count,
        "w=1 index should have one minimizer per length-k record"
    );
}

// Paired CBQ mates are indexed and subtracted as separate records
#[test]
fn test_index_build_and_diff_paired_cbq_use_both_mates() {
    let temp_dir = tempdir().unwrap();
    let dir = temp_dir.path();
    let (seq1, seq2) = DIVERSE_SEQ.split_at(DIVERSE_SEQ.len() / 2);
    let rec1 = format!("@read1/1\n{seq1}\n+\n{}\n", "I".repeat(seq1.len()));
    let rec2 = format!("@read1/2\n{seq2}\n+\n{}\n", "I".repeat(seq2.len()));
    let (r1, r2, both) = (dir.join("r1.fq"), dir.join("r2.fq"), dir.join("both.fq"));
    fs::write(&r1, &rec1).unwrap();
    fs::write(&r2, &rec2).unwrap();
    fs::write(&both, format!("{rec1}{rec2}")).unwrap();

    // Depleting against an unrelated index keeps the pair, writing paired CBQ
    let (unrelated_fa, unrelated_idx) = (dir.join("unrelated.fa"), dir.join("unrelated.bin"));
    create_test_fasta(&unrelated_fa, 1);
    build_index(&unrelated_fa, &unrelated_idx);
    let cbq = dir.join("pair.cbq");
    cargo::cargo_bin_cmd!("deacon")
        .args(["filter", "-d"])
        .arg(&unrelated_idx)
        .arg(&r1)
        .arg(&r2)
        .arg("-o")
        .arg(&cbq)
        .assert()
        .success();

    let (cbq_idx, both_idx) = (dir.join("cbq.bin"), dir.join("both.bin"));
    build_index(&cbq, &cbq_idx);
    build_index(&both, &both_idx);
    assert_eq!(fs::read(&cbq_idx).unwrap(), fs::read(&both_idx).unwrap());

    // Detect CBQ by content.
    let (cba, cba_idx) = (dir.join("pair.cba"), dir.join("cba.bin"));
    fs::copy(&cbq, &cba).unwrap();
    build_index(&cba, &cba_idx);
    assert_eq!(fs::read(&cba_idx).unwrap(), fs::read(&both_idx).unwrap());

    // Diff subtracts both mates of paired CBQ, matching the concatenated FASTQ
    let (full_fa, full_idx) = (dir.join("full.fa"), dir.join("full.bin"));
    create_diverse_fasta(&full_fa);
    build_index(&full_fa, &full_idx);
    let diff = |second: &Path, out: &Path| {
        cargo::cargo_bin_cmd!("deacon")
            .args(["index", "diff"])
            .arg(&full_idx)
            .arg(second)
            .arg("-o")
            .arg(out)
            .assert()
            .success();
        fs::read(out).unwrap()
    };
    let both_diff = diff(&both, &dir.join("both-diff.bin"));
    assert_eq!(diff(&cbq, &dir.join("cbq-diff.bin")), both_diff);
    assert_eq!(diff(&cba, &dir.join("cba-diff.bin")), both_diff);
    assert_ne!(diff(&r1, &dir.join("r1-diff.bin")), both_diff);
}

// Sniffing must not consume pipe input.
#[test]
#[cfg(unix)]
fn test_index_diff_fastx_from_named_pipe() {
    use nix::sys::stat::Mode;
    use nix::unistd::mkfifo;

    let temp_dir = tempdir().unwrap();
    let dir = temp_dir.path();
    let (fasta, idx) = (dir.join("ref.fa"), dir.join("ref.bin"));
    let (fifo, out) = (dir.join("ref.fifo"), dir.join("out.bin"));
    create_diverse_fasta(&fasta);
    build_index(&fasta, &idx);
    mkfifo(&fifo, Mode::S_IRWXU).unwrap();

    let (fifo_writer, records) = (fifo.clone(), fs::read(&fasta).unwrap());
    let writer = std::thread::spawn(move || fs::write(fifo_writer, records).unwrap());
    let output = cargo::cargo_bin_cmd!("deacon")
        .args(["index", "diff", "-o"])
        .arg(&out)
        .arg(&idx)
        .arg(&fifo)
        .output()
        .unwrap();
    writer.join().unwrap();

    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(extract_remaining_count(&output.stderr), 0);
}

// Reject unsupported indexes before FASTX parsing.
#[test]
fn test_index_diff_reports_unsupported_index_version() {
    let temp_dir = tempdir().unwrap();
    let dir = temp_dir.path();
    let (fasta, idx) = (dir.join("ref.fa"), dir.join("ref.bin"));
    let (old, out) = (dir.join("old.bin"), dir.join("out.bin"));
    create_diverse_fasta(&fasta);
    build_index(&fasta, &idx);
    // Empty v2 index.
    fs::write(&old, [2, 31, 15, 0, 0, 0, 0, 0, 0, 0, 0]).unwrap();

    cargo::cargo_bin_cmd!("deacon")
        .args(["index", "diff", "-o"])
        .arg(&out)
        .arg(&idx)
        .arg(&old)
        .assert()
        .failure()
        .stderr(predicates::str::contains(
            "Unsupported index format version: 2",
        ));
}

// Diffing one k-mer as raw FASTX or as a w=1 index produces the same result.
#[test]
fn test_index_diff_one_kmer_fastx_matches_index() {
    let temp_dir = tempdir().unwrap();
    let fasta_path = temp_dir.path().join("test.fasta");
    let ref_path = temp_dir.path().join("ref.bin");
    let kmer_fa = temp_dir.path().join("kmer.fa");
    let kmer_idx = temp_dir.path().join("kmer.bin");
    let fastx_result = temp_dir.path().join("fastx-result.bin");
    let index_result = temp_dir.path().join("index-result.bin");

    // A 45bp sequence contains one k=31, w=15 minimizer window.
    fs::write(
        &fasta_path,
        ">seq\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTA\n",
    )
    .unwrap();
    build_index(&fasta_path, &ref_path);

    cargo::cargo_bin_cmd!("deacon")
        .args(["index", "dump", "-o"])
        .arg(&kmer_fa)
        .arg(&ref_path)
        .assert()
        .success();
    assert_eq!(
        fs::read_to_string(&kmer_fa)
            .unwrap()
            .lines()
            .filter(|line| line.starts_with('>'))
            .count(),
        1
    );

    cargo::cargo_bin_cmd!("deacon")
        .args(["index", "build", "-w", "1", "-o"])
        .arg(&kmer_idx)
        .arg(&kmer_fa)
        .assert()
        .success();

    let fastx_diff = cargo::cargo_bin_cmd!("deacon")
        .args(["index", "diff", "-w", "1", "-o"])
        .arg(&fastx_result)
        .arg(&ref_path)
        .arg(&kmer_fa)
        .output()
        .unwrap();
    let index_diff = cargo::cargo_bin_cmd!("deacon")
        .args(["index", "diff", "-o"])
        .arg(&index_result)
        .arg(&ref_path)
        .arg(&kmer_idx)
        .output()
        .unwrap();

    assert!(fastx_diff.status.success());
    assert!(index_diff.status.success());
    assert_eq!(extract_remaining_count(&fastx_diff.stderr), 0);
    assert_eq!(extract_remaining_count(&index_diff.stderr), 0);
    assert_eq!(
        fs::read(&fastx_result).unwrap(),
        fs::read(&index_result).unwrap()
    );
}

// A non-1 w mismatch between two indexes must still error.
#[test]
fn test_index_diff_w_mismatch_errors() {
    let temp_dir = tempdir().unwrap();
    let fasta_path = temp_dir.path().join("test.fasta");
    let w15_path = temp_dir.path().join("w15.bin");
    let w21_path = temp_dir.path().join("w21.bin");
    let out_path = temp_dir.path().join("out.bin");

    create_test_fasta(&fasta_path, 1);
    build_index(&fasta_path, &w15_path);

    cargo::cargo_bin_cmd!("deacon")
        .args(["index", "build", "-w", "21", "-o"])
        .arg(&w21_path)
        .arg(&fasta_path)
        .assert()
        .success();

    cargo::cargo_bin_cmd!("deacon")
        .args(["index", "diff", "-o"])
        .arg(&out_path)
        .arg(&w15_path)
        .arg(&w21_path)
        .assert()
        .failure();
}

#[test]
fn test_index_dump() {
    let temp_dir = tempdir().unwrap();
    let fasta_path = temp_dir.path().join("test.fasta");
    let bin_path = temp_dir.path().join("test.bin");
    let dump_path = temp_dir.path().join("dump.fa");

    // All As
    let test_sequence = ">test\nAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n";
    fs::write(&fasta_path, test_sequence).unwrap();

    let mut cmd = cargo::cargo_bin_cmd!("deacon");
    cmd.arg("index")
        .arg("build")
        .arg(&fasta_path)
        .arg("-o")
        .arg(&bin_path)
        .assert()
        .success();

    let mut cmd = cargo::cargo_bin_cmd!("deacon");
    cmd.arg("index")
        .arg("dump")
        .arg(&bin_path)
        .arg("-o")
        .arg(&dump_path)
        .assert()
        .success();

    // Check dump contains exactly one minimizer
    let dump_content = fs::read_to_string(&dump_path).unwrap();
    let lines: Vec<&str> = dump_content.trim().lines().collect();

    assert_eq!(lines.len(), 2, "Should have one record");
    assert_eq!(lines[0], ">1", "Header should be '>1'");
    assert_eq!(lines[1], "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA", "Just 31 As");
}

#[test]
fn test_index_intersect() {
    let temp_dir = tempdir().unwrap();
    let fasta1_path = temp_dir.path().join("test1.fasta");
    let fasta2_path = temp_dir.path().join("test2.fasta");
    let bin1_path = temp_dir.path().join("test1.bin");
    let bin2_path = temp_dir.path().join("test2.bin");
    let intersect_path = temp_dir.path().join("intersect.bin");

    create_test_fasta(&fasta1_path, 1);
    create_test_fasta(&fasta2_path, 2);

    build_index(&fasta1_path, &bin1_path);
    build_index(&fasta2_path, &bin2_path);

    let mut cmd = cargo::cargo_bin_cmd!("deacon");
    cmd.arg("index")
        .arg("intersect")
        .arg("-o")
        .arg(&intersect_path)
        .arg(&bin1_path)
        .arg(&bin2_path)
        .assert()
        .success();

    assert!(intersect_path.exists());

    // The intersection should smaller or equal to either index size
    let intersect_size = fs::metadata(&intersect_path).unwrap().len();
    let bin1_size = fs::metadata(&bin1_path).unwrap().len();
    let bin2_size = fs::metadata(&bin2_path).unwrap().len();

    assert!(
        intersect_size <= bin1_size,
        "Intersection size {} should be <= first index size {}",
        intersect_size,
        bin1_size
    );
    assert!(
        intersect_size <= bin2_size,
        "Intersection size {} should be <= second index size {}",
        intersect_size,
        bin2_size
    );
}

// Dump an index to length-k records, keep a subset, rebuild at w=1.
fn build_w1_subset_index(ref_path: &Path, dir: &Path, records: usize) -> std::path::PathBuf {
    let kmers_fa = dir.join("kmers.fa");
    let kmers_idx = dir.join("kmers.bin");

    cargo::cargo_bin_cmd!("deacon")
        .args(["index", "dump", "-o"])
        .arg(&kmers_fa)
        .arg(ref_path)
        .assert()
        .success();

    let dumped = fs::read_to_string(&kmers_fa).unwrap();
    let lines: Vec<&str> = dumped.lines().collect();
    assert!(
        lines.len() > records * 2,
        "index must have more than {} dumped records",
        records
    );
    let subset: String = lines[..records * 2]
        .iter()
        .map(|l| format!("{}\n", l))
        .collect();
    fs::write(&kmers_fa, &subset).unwrap();

    // These records are 31bp, shorter than k+w-1 = 45, so a w=15 build would
    // yield nothing at all: w=1 is the only way to index them.
    cargo::cargo_bin_cmd!("deacon")
        .args(["index", "build", "-w", "1", "-o"])
        .arg(&kmers_idx)
        .arg(&kmers_fa)
        .assert()
        .success();

    kmers_idx
}

// A w=1 operand intersects on exact k-mers regardless of the first index's w,
// and the output declares the first index's w.
#[test]
fn test_index_intersect_w1_operand() {
    const SUBSET_RECORDS: usize = 3;

    let temp_dir = tempdir().unwrap();
    let fasta_path = temp_dir.path().join("test.fasta");
    let ref_path = temp_dir.path().join("ref.bin");
    let out_path = temp_dir.path().join("out.bin");

    create_diverse_fasta(&fasta_path);
    build_index(&fasta_path, &ref_path);

    let kmers_idx = build_w1_subset_index(&ref_path, temp_dir.path(), SUBSET_RECORDS);

    cargo::cargo_bin_cmd!("deacon")
        .args(["index", "intersect", "-o"])
        .arg(&out_path)
        .arg(&ref_path)
        .arg(&kmers_idx)
        .assert()
        .success();

    let info = cargo::cargo_bin_cmd!("deacon")
        .args(["index", "info"])
        .arg(&out_path)
        .output()
        .unwrap();
    assert!(info.status.success());
    assert_eq!(
        extract_distinct_count(&info.stdout),
        SUBSET_RECORDS,
        "intersection should retain exactly the w=1 operand's k-mers"
    );
    let stdout = String::from_utf8_lossy(&info.stdout);
    assert!(
        stdout.contains("Window size (w): 15"),
        "output should declare w=15, not the w=1 operand's window: {}",
        stdout
    );

    // The w=1 exemption applies to later operands only, matching index diff.
    cargo::cargo_bin_cmd!("deacon")
        .args(["index", "intersect", "-o"])
        .arg(&out_path)
        .arg(&kmers_idx)
        .arg(&ref_path)
        .assert()
        .failure();
}

// A non-1 w mismatch between two indexes must still error.
#[test]
fn test_index_intersect_w_mismatch_errors() {
    let temp_dir = tempdir().unwrap();
    let fasta_path = temp_dir.path().join("test.fasta");
    let w15_path = temp_dir.path().join("w15.bin");
    let w21_path = temp_dir.path().join("w21.bin");
    let out_path = temp_dir.path().join("out.bin");

    create_test_fasta(&fasta_path, 1);
    build_index(&fasta_path, &w15_path);

    cargo::cargo_bin_cmd!("deacon")
        .args(["index", "build", "-w", "21", "-o"])
        .arg(&w21_path)
        .arg(&fasta_path)
        .assert()
        .success();

    cargo::cargo_bin_cmd!("deacon")
        .args(["index", "intersect", "-o"])
        .arg(&out_path)
        .arg(&w15_path)
        .arg(&w21_path)
        .assert()
        .failure();
}

#[test]
fn test_index_truncated() {
    let temp_dir = tempdir().unwrap();
    let fasta_path = temp_dir.path().join("test.fasta");
    let bin_path = temp_dir.path().join("test.bin");
    let truncated_path = temp_dir.path().join("truncated.bin");

    create_test_fasta(&fasta_path, 1);
    build_index(&fasta_path, &bin_path);
    let original_size = fs::metadata(&bin_path).unwrap().len();

    // Create a truncated copy (keep 90%)
    let original_content = fs::read(&bin_path).unwrap();
    let truncated_size = (original_size * 9) / 10;
    fs::write(
        &truncated_path,
        &original_content[..truncated_size as usize],
    )
    .unwrap();

    // Try using trunc index
    let output = cargo::cargo_bin_cmd!("deacon")
        .arg("index")
        .arg("info")
        .arg(&truncated_path)
        .output()
        .unwrap();

    // Fails hopefully
    assert!(
        !output.status.success(),
        "Loading truncated index should fail"
    );

    // Should have a helpful error message (not a panic)
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("corrupt") || stderr.contains("Failed to load minimizer batch"),
        "Error message should mention corruption or batch load failure. Got: {}",
        stderr
    );
}

#[test]
fn test_index_freeze_and_info() {
    let temp_dir = tempdir().unwrap();
    let fasta_path = temp_dir.path().join("test.fasta");
    let idx_path = temp_dir.path().join("test.idx");
    let bff_path = temp_dir.path().join("test.pidx");

    create_test_fasta(&fasta_path, 1);
    build_index(&fasta_path, &idx_path);

    // Convert exact index -> BFF
    cargo::cargo_bin_cmd!("deacon")
        .arg("index")
        .arg("freeze")
        .arg(&idx_path)
        .arg("-o")
        .arg(&bff_path)
        .assert()
        .success();
    assert!(bff_path.exists());
    assert!(fs::metadata(&bff_path).unwrap().len() > 0);

    // info should report the BFF format and the correct k/w
    let output = cargo::cargo_bin_cmd!("deacon")
        .arg("index")
        .arg("info")
        .arg(&bff_path)
        .output()
        .unwrap();
    assert!(output.status.success());
    let stdout = String::from_utf8_lossy(&output.stdout);
    assert!(
        stdout.contains("BFF (binary fuse filter"),
        "info should report BFF format. Got: {}",
        stdout
    );
    assert!(
        stdout.contains("K-mer length (k): 31"),
        "info should report k=31. Got: {}",
        stdout
    );
    // Specify correct FPR given BFF bits
    assert!(
        stdout.contains("~2^-32"),
        "info should report the 32-bit FP rate. Got: {}",
        stdout
    );
}

#[test]
fn test_index_freeze_filter_parity() {
    // The BFF index should produce identical filter output to the exact index for typical inputs
    // (default 32-bit fingerprints, FPR ~2^-32, so no divergence on a small read set).
    let temp_dir = tempdir().unwrap();
    let ref_path = temp_dir.path().join("ref.fasta");
    let idx_path = temp_dir.path().join("ref.idx");
    let bff_path = temp_dir.path().join("ref.pidx");
    let reads_path = temp_dir.path().join("reads.fasta");
    let out_exact = temp_dir.path().join("exact.out");
    let out_bff = temp_dir.path().join("bff.out");

    create_test_fasta(&ref_path, 1);
    build_index(&ref_path, &idx_path);

    cargo::cargo_bin_cmd!("deacon")
        .arg("index")
        .arg("freeze")
        .arg(&idx_path)
        .arg("-o")
        .arg(&bff_path)
        .assert()
        .success();

    // A mix of matching and non-matching reads
    fs::write(
        &reads_path,
        ">r1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n>r2\nTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT\n",
    )
    .unwrap();

    for (idx, out) in [(&idx_path, &out_exact), (&bff_path, &out_bff)] {
        cargo::cargo_bin_cmd!("deacon")
            .arg("filter")
            .arg("-t")
            .arg("1")
            .arg(idx)
            .arg(&reads_path)
            .arg("-o")
            .arg(out)
            .assert()
            .success();
    }

    let exact = fs::read(&out_exact).unwrap();
    let bff = fs::read(&out_bff).unwrap();
    assert_eq!(
        exact, bff,
        "BFF filter output should match exact index output"
    );
}

#[test]
fn test_index_freeze_rejects_high_k() {
    let temp_dir = tempdir().unwrap();
    let fasta_path = temp_dir.path().join("test.fasta");
    let idx_path = temp_dir.path().join("test.idx");
    let bff_path = temp_dir.path().join("test.pidx");

    create_test_fasta(&fasta_path, 1);

    // Build a k=41 (u128) index, which BFF cannot represent.
    cargo::cargo_bin_cmd!("deacon")
        .arg("index")
        .arg("build")
        .arg(&fasta_path)
        .arg("-k")
        .arg("41")
        .arg("-w")
        .arg("21")
        .arg("-o")
        .arg(&idx_path)
        .assert()
        .success();

    let output = cargo::cargo_bin_cmd!("deacon")
        .arg("index")
        .arg("freeze")
        .arg(&idx_path)
        .arg("-o")
        .arg(&bff_path)
        .output()
        .unwrap();
    assert!(!output.status.success(), "freeze on k>32 should fail");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("BFF supports k <= 32"),
        "Error should explain the k<=32 restriction. Got: {}",
        stderr
    );
}

#[test]
fn test_index_dump_rejects_bff() {
    let temp_dir = tempdir().unwrap();
    let fasta_path = temp_dir.path().join("test.fasta");
    let idx_path = temp_dir.path().join("test.idx");
    let bff_path = temp_dir.path().join("test.pidx");

    create_test_fasta(&fasta_path, 1);
    build_index(&fasta_path, &idx_path);

    cargo::cargo_bin_cmd!("deacon")
        .arg("index")
        .arg("freeze")
        .arg(&idx_path)
        .arg("-o")
        .arg(&bff_path)
        .assert()
        .success();

    let output = cargo::cargo_bin_cmd!("deacon")
        .arg("index")
        .arg("dump")
        .arg(&bff_path)
        .output()
        .unwrap();
    assert!(!output.status.success(), "dump on a BFF index should fail");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("Cannot dump a BFF index"),
        "Error should explain BFF cannot be dumped. Got: {}",
        stderr
    );
}

#[test]
fn test_index_filter_complexity() {
    let temp_dir = tempdir().unwrap();
    let fasta_path = temp_dir.path().join("mix.fasta");
    let idx_path = temp_dir.path().join("mix.idx");

    // High-complexity prefix then a homopolymer run, so the index holds
    // minimizers spanning the complexity range.
    fs::write(
        &fasta_path,
        ">mix\nGTCAGCATTGACCGGATACGTTAGCCAAGTGCATCGGATTCAGCTAACGGTCATGCAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n",
    )
    .unwrap();
    build_index(&fasta_path, &idx_path);

    let count = |p: &Path| deacon::load_index_from_path(p).unwrap().len();
    let total = count(&idx_path);
    assert!(total > 0);

    let run = |out: &Path, threshold: &str, invert: bool| {
        let mut cmd = cargo::cargo_bin_cmd!("deacon");
        cmd.arg("index")
            .arg("filter")
            .arg(&idx_path)
            .arg("-c")
            .arg(threshold)
            .arg("-o")
            .arg(out);
        if invert {
            cmd.arg("-i");
        }
        cmd.assert().success();
    };

    // -c 0.0 keeps everything (complexity is always >= 0)
    let keep_all = temp_dir.path().join("all.idx");
    run(&keep_all, "0.0", false);
    assert_eq!(count(&keep_all), total);

    // A mid threshold splits high- from low-complexity minimizers
    let kept = temp_dir.path().join("kept.idx");
    let inverted = temp_dir.path().join("inverted.idx");
    run(&kept, "0.5", false);
    run(&inverted, "0.5", true);
    let (k, i) = (count(&kept), count(&inverted));

    assert!(k > 0, "high-complexity minimizers should be kept");
    assert!(
        i > 0,
        "low-complexity minimizers should be dropped (and kept by -i)"
    );
    assert!(k < total, "filtering should drop some minimizers");
    assert_eq!(
        k + i,
        total,
        "filter and its inverse must partition the index"
    );
}

#[test]
fn test_index_empty_exact_and_bff() {
    // A shorter-than-k record should yield 0 k-mers and be queryable as both RapidHashSet and BFF
    let dir = tempdir().unwrap();
    let p = |name: &str| dir.path().join(name);
    fs::write(p("short.fa"), ">short\nACGTACGTAC\n").unwrap();
    create_diverse_fasta(&p("reads.fa"));
    let reads = fs::read_to_string(p("reads.fa")).unwrap();
    build_index(&p("short.fa"), &p("empty.idx"));
    cargo::cargo_bin_cmd!("deacon")
        .args(["index", "freeze"])
        .arg(p("empty.idx"))
        .arg("-o")
        .arg(p("empty.bff"))
        .assert()
        .success();

    for (idx, count) in [
        ("empty.idx", "Distinct minimizer count: 0"),
        ("empty.bff", "Key count: 0"),
    ] {
        cargo::cargo_bin_cmd!("deacon")
            .args(["index", "info"])
            .arg(p(idx))
            .assert()
            .success()
            .stdout(predicates::str::contains(count));
        // Deplete retains every record, search retains none even with one hit required
        for (args, expected) in [(&["-d"][..], reads.as_str()), (&["-a", "1", "-r", "0"], "")] {
            cargo::cargo_bin_cmd!("deacon")
                .arg("filter")
                .args(args)
                .arg(p(idx))
                .arg(p("reads.fa"))
                .assert()
                .success()
                .stdout(expected.to_string());
        }
    }
}
