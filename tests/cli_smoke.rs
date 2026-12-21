//! End-to-end CLI smoke tests for fqfilter-seq and fqstats.

use std::fs;
use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Stdio};

fn temp_fastq(name: &str, content: &str) -> PathBuf {
    let path = std::env::temp_dir().join(format!(
        "fqfilter-seq-test-{}-{name}.fastq",
        std::process::id()
    ));
    fs::write(&path, content).unwrap();
    path
}

const INPUT: &str = "\
@keep_high\nIIIIIIIIIIII\n+\nIIIIIIIIIIII\n@trim_tail\nIIIIIIIIIIII\n+\nIIIIIIII####\n@drop_short\nIIII\n+\nIIII\n";

#[test]
fn filter_trims_tail_and_drops_short_reads() {
    let path = temp_fastq("filter", INPUT);
    let output = Command::new(env!("CARGO_BIN_EXE_fqfilter-seq"))
        .args([
            "--min-len",
            "6",
            "--window",
            "4",
            "--window-threshold",
            "10",
            "--min-mean",
            "20",
        ])
        .arg(&path)
        .stdin(Stdio::null())
        .output()
        .unwrap();
    fs::remove_file(&path).ok();
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );

    let stdout = String::from_utf8(output.stdout).unwrap();
    let lines: Vec<&str> = stdout.lines().collect();
    assert_eq!(lines.len(), 8, "expected two kept records, got: {stdout}");
    assert_eq!(lines[0], "@keep_high");
    assert_eq!(lines[1].len(), 12);
    assert_eq!(lines[4], "@trim_tail");
    // The trailing "####" window averages Q2 and fails the threshold, so the
    // read is cut to 8 bases and still passes the mean-quality check.
    assert_eq!(lines[5], "IIIIIIII");
    assert_eq!(lines[7], "IIIIIIII");
    assert!(!stdout.contains("@drop_short"));
}

#[test]
fn stats_reports_json_summary_from_stdin() {
    let input = "@r1\nGGCC\n+\nIIII\n@r2\nAT\n+\n##\n";
    let mut child = Command::new(env!("CARGO_BIN_EXE_fqstats"))
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(input.as_bytes())
        .unwrap();
    let output = child.wait_with_output().unwrap();
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let json = String::from_utf8(output.stdout).unwrap();
    assert!(json.contains("\"reads\":2"), "json: {json}");
    assert!(json.contains("\"bases\":6"), "json: {json}");
    assert!(json.contains("\"min_len\":2"), "json: {json}");
    assert!(json.contains("\"max_len\":4"), "json: {json}");
    assert!(json.contains("\"gc_fraction\":0.6667"), "json: {json}");
    assert!(json.contains("\"mean_phred\":27.33"), "json: {json}");
}
