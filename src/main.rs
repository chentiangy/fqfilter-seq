//! Command-line front end for the streaming FASTQ quality filter.

use std::env;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::process;

use fqfilter_seq::fastq::{self, Record};
use fqfilter_seq::quality::{self, FilterParams};

const USAGE: &str = "\
fqfilter-seq - streaming FASTQ quality filter

USAGE:
    fqfilter-seq [OPTIONS] [INPUT.fastq ...]

Reads FASTQ from the given files, or standard input when no file is named,
and writes trimmed reads as FASTQ to standard output or --output.

OPTIONS:
    -o, --output <FILE>            Write output to FILE instead of stdout
        --min-mean <FLOAT>         Minimum mean Phred score of trimmed read [default: 20]
        --window <INT>             Sliding window length in bases [default: 4]
        --window-threshold <FLOAT> Minimum mean Phred score per window [default: 15]
        --min-len <INT>            Minimum trimmed read length in bases [default: 36]
    -h, --help                     Print this help
";

struct Options {
    params: FilterParams,
    output: Option<String>,
    inputs: Vec<String>,
    help: bool,
}

fn take_value(args: &[String], i: &mut usize, flag: &str) -> Result<String, String> {
    *i += 1;
    args.get(*i)
        .cloned()
        .ok_or_else(|| format!("missing value for {flag}"))
}

fn parse_f64(raw: &str, flag: &str) -> Result<f64, String> {
    raw.parse::<f64>()
        .map_err(|_| format!("invalid number for {flag}: {raw}"))
}

fn parse_usize(raw: &str, flag: &str) -> Result<usize, String> {
    raw.parse::<usize>()
        .map_err(|_| format!("invalid integer for {flag}: {raw}"))
}

fn parse_args(args: &[String]) -> Result<Options, String> {
    let mut params = FilterParams::default();
    let mut output = None;
    let mut inputs = Vec::new();
    let mut help = false;
    let mut i = 0;
    while i < args.len() {
        let flag = args[i].as_str();
        match flag {
            "-h" | "--help" => help = true,
            "-o" | "--output" => output = Some(take_value(args, &mut i, flag)?),
            "--min-mean" => params.min_mean = parse_f64(&take_value(args, &mut i, flag)?, flag)?,
            "--window" => params.window = parse_usize(&take_value(args, &mut i, flag)?, flag)?,
            "--window-threshold" => {
                params.window_threshold = parse_f64(&take_value(args, &mut i, flag)?, flag)?;
            }
            "--min-len" => params.min_len = parse_usize(&take_value(args, &mut i, flag)?, flag)?,
            _ if flag.starts_with('-') && flag.len() > 1 => {
                return Err(format!("unknown option: {flag}"));
            }
            _ => inputs.push(flag.to_string()),
        }
        i += 1;
    }
    validate(&params)?;
    Ok(Options {
        params,
        output,
        inputs,
        help,
    })
}

fn validate(params: &FilterParams) -> Result<(), String> {
    if params.window == 0 {
        return Err("--window must be at least 1".to_string());
    }
    if !(0.0..=93.0).contains(&params.window_threshold) {
        return Err("--window-threshold must be between 0 and 93".to_string());
    }
    if !(0.0..=93.0).contains(&params.min_mean) {
        return Err("--min-mean must be between 0 and 93".to_string());
    }
    Ok(())
}

fn run(opts: &Options) -> io::Result<()> {
    let mut writer: Box<dyn Write> = match &opts.output {
        Some(path) => Box::new(BufWriter::new(File::create(path)?)),
        None => Box::new(BufWriter::new(io::stdout().lock())),
    };

    let mut total = 0u64;
    let mut kept = 0u64;
    let mut bases_in = 0u64;
    let mut bases_out = 0u64;

    let mut filter = |reader: &mut dyn BufRead, writer: &mut dyn Write| -> io::Result<()> {
        let mut line_no = 0usize;
        while let Some(rec) = fastq::read_record(reader, &mut line_no)? {
            total += 1;
            bases_in += rec.seq.len() as u64;
            let eval = quality::evaluate(&opts.params, &rec.qual).map_err(|msg| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("line {line_no}: {msg}"),
                )
            })?;
            if eval.keep {
                let trimmed = Record::new(
                    rec.header,
                    &rec.seq[..eval.trim_len],
                    &rec.qual[..eval.trim_len],
                );
                fastq::write_record(writer, &trimmed)?;
                kept += 1;
                bases_out += eval.trim_len as u64;
            }
        }
        Ok(())
    };

    if opts.inputs.is_empty() {
        let stdin = io::stdin();
        let mut reader = BufReader::new(stdin.lock());
        filter(&mut reader, &mut *writer)?;
    } else {
        for path in &opts.inputs {
            let file =
                File::open(path).map_err(|e| io::Error::new(e.kind(), format!("{path}: {e}")))?;
            let mut reader = BufReader::new(file);
            filter(&mut reader, &mut *writer)?;
        }
    }

    writer.flush()?;
    eprintln!("fqfilter-seq: kept {kept}/{total} reads ({bases_out}/{bases_in} bases)");
    Ok(())
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    let opts = match parse_args(&args) {
        Ok(opts) => opts,
        Err(msg) => {
            eprintln!("fqfilter-seq: {msg}");
            eprintln!("Try 'fqfilter-seq --help' for usage.");
            process::exit(2);
        }
    };
    if opts.help {
        print!("{USAGE}");
        return;
    }
    if let Err(err) = run(&opts) {
        if err.kind() == io::ErrorKind::BrokenPipe {
            return;
        }
        eprintln!("fqfilter-seq: {err}");
        process::exit(1);
    }
}
