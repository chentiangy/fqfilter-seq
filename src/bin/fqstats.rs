//! fqstats: streaming summary statistics for FASTQ files.
//!
//! Reads one record at a time and prints a JSON summary to stdout: read
//! count, total bases, length range, GC fraction and mean Phred score across
//! all bases. Memory stays bounded by the longest read.

use std::env;
use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::process;

use fqfilter_seq::fastq;
use fqfilter_seq::quality;

const USAGE: &str = "\
fqstats - streaming FASTQ summary statistics

USAGE:
    fqstats [INPUT.fastq ...]

Reads FASTQ from the given files, or standard input when no file is named,
and prints a JSON summary of read count, bases, length range, GC fraction and
mean Phred score to standard output.
";

#[derive(Default)]
struct Summary {
    reads: u64,
    bases: u64,
    gc_bases: u64,
    qual_sum: u64,
    min_len: Option<usize>,
    max_len: usize,
}

impl Summary {
    fn add(&mut self, rec: &fastq::Record) -> Result<(), String> {
        let len = rec.seq.len();
        self.reads += 1;
        self.bases += len as u64;
        self.gc_bases += rec
            .seq
            .bytes()
            .filter(|b| matches!(b, b'G' | b'C' | b'g' | b'c'))
            .count() as u64;
        let scores = quality::phred_scores(&rec.qual)?;
        self.qual_sum += scores.iter().map(|&s| u64::from(s)).sum::<u64>();
        self.min_len = Some(self.min_len.map_or(len, |m| m.min(len)));
        self.max_len = self.max_len.max(len);
        Ok(())
    }

    fn print_json(&self) {
        let mean_len = ratio(self.bases, self.reads);
        let gc_fraction = ratio(self.gc_bases, self.bases);
        let mean_phred = ratio(self.qual_sum, self.bases);
        println!(
            "{{\"reads\":{},\"bases\":{},\"min_len\":{},\"max_len\":{},\"mean_len\":{:.2},\"gc_fraction\":{:.4},\"mean_phred\":{:.2}}}",
            self.reads,
            self.bases,
            self.min_len.unwrap_or(0),
            self.max_len,
            mean_len,
            gc_fraction,
            mean_phred
        );
    }
}

fn ratio(numerator: u64, denominator: u64) -> f64 {
    if denominator == 0 {
        0.0
    } else {
        numerator as f64 / denominator as f64
    }
}

fn summarize(reader: &mut dyn BufRead, summary: &mut Summary) -> io::Result<()> {
    let mut line_no = 0usize;
    while let Some(rec) = fastq::read_record(reader, &mut line_no)? {
        summary.add(&rec).map_err(|msg| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("line {line_no}: {msg}"),
            )
        })?;
    }
    Ok(())
}

fn run(inputs: &[String]) -> io::Result<()> {
    let mut summary = Summary::default();
    if inputs.is_empty() {
        let stdin = io::stdin();
        let mut reader = BufReader::new(stdin.lock());
        summarize(&mut reader, &mut summary)?;
    } else {
        for path in inputs {
            let file =
                File::open(path).map_err(|e| io::Error::new(e.kind(), format!("{path}: {e}")))?;
            let mut reader = BufReader::new(file);
            summarize(&mut reader, &mut summary)?;
        }
    }
    summary.print_json();
    Ok(())
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return;
    }
    if let Some(unknown) = args.iter().find(|a| a.starts_with('-') && a.len() > 1) {
        eprintln!("fqstats: unknown option: {unknown}");
        eprintln!("Try 'fqstats --help' for usage.");
        process::exit(2);
    }
    if let Err(err) = run(&args) {
        eprintln!("fqstats: {err}");
        process::exit(1);
    }
}
