# fqfilter-seq

A streaming FASTQ quality filter written in Rust. It trims low-quality tails
with a sliding window and drops reads that fall below length or mean-quality
thresholds, without ever loading a whole file into memory.

## Why

Raw sequencing output routinely carries reads whose 3' ends decay in quality.
Filtering those reads before alignment or assembly reduces mismatches and
wasted compute, but many quick scripts buffer an entire FASTQ in RAM. This
tool reads one record at a time, so memory stays bounded by the longest read
and it composes cleanly with pipes.

## Install

Requires Rust 1.75 or newer.

```sh
cargo build --release
# binaries at target/release/fqfilter-seq and target/release/fqstats

# or install into ~/.cargo/bin
cargo install --path .
```

## Usage

```text
fqfilter-seq [OPTIONS] [INPUT.fastq ...]
```

Reads FASTQ from the named files, or from standard input when no file is
given, and writes surviving reads as FASTQ to standard output or `--output`.
Statistics go to standard error.

| Option | Default | Meaning |
| --- | --- | --- |
| `-o, --output <FILE>` | stdout | Write filtered FASTQ to `FILE` |
| `--min-mean <FLOAT>` | `20` | Minimum mean Phred score of the trimmed read |
| `--window <INT>` | `4` | Sliding window length in bases |
| `--window-threshold <FLOAT>` | `15` | Minimum mean Phred score per window |
| `--min-len <INT>` | `36` | Minimum trimmed read length in bases |
| `-h, --help` | | Print help |

### Example

```sh
# from a file
fqfilter-seq --min-len 50 --min-mean 20 reads.fastq -o filtered.fastq

# in a pipeline (any gzip handling is left to the surrounding tools)
zcat reads.fastq.gz | fqfilter-seq --min-len 50 > filtered.fastq
```

Input:

```text
@read1
ACGTACGTAC
+
IIIIIIIIII
@read2
ACGTAC
+
III###
```

With `--window 4 --window-threshold 20 --min-len 6`, `read1` is kept intact.
For `read2`, the window `I###` averages 11.5 and fails the threshold, so the
read is cut at index 2 and then dropped for being shorter than 6 bases.
Stderr reports `fqfilter-seq: kept 1/2 reads (10/16 bases)`.

## Summary statistics (`fqstats`)

The `fqstats` binary streams the same FASTQ input and prints a one-line JSON
summary to standard output. It reuses the parser and Phred+33 validation from
the library.

```sh
fqstats reads.fastq
# or
zcat reads.fastq.gz | fqstats
```

```json
{"reads":2,"bases":6,"min_len":2,"max_len":4,"mean_len":3.00,"gc_fraction":0.6667,"mean_phred":27.33}
```

Fields: `reads` (records parsed), `bases` (total sequence bases), `min_len`
and `max_len` (read length range), `mean_len` (bases per read), `gc_fraction`
(fraction of bases that are G or C, case-insensitive) and `mean_phred` (mean
Phred score across all bases). Empty input prints zeroes.

## Input format

- Four-line FASTQ records: `@header`, sequence, `+` separator line, quality.
- Sequences must be printable ASCII; sequence and quality lines must have
  equal length.
- Quality scores are ASCII Phred+33 (`!` = Q0 through `~` = Q93), the format
  produced by current Illumina and Oxford Nanopore basecallers
  (Cock et al., 2010).
- Both LF and CRLF line endings are accepted.
- Multiple input files are processed in order as one stream.

## Algorithm

1. Validate the quality string as Phred+33 bytes.
2. Scan the read from the 5' end with a window of `--window` bases, keeping a
   running sum so the scan is O(n).
3. Cut at the start of the first window whose mean score is below
   `--window-threshold`. This is the sliding-window rule from Trimmomatic
   (Bolger et al., 2014).
4. Keep the read only if the trimmed length is at least `--min-len` and its
   mean Phred score is at least `--min-mean`.

## Memory bounds

- One FASTQ record is held at a time: O(L) memory, where L is the longest
  read, independent of file size.
- Input and output use buffered readers/writers (8 KiB buffers).
- `phred_scores` allocates one `Vec<u8>` per record for validation; that
  buffer is dropped before the next record is read.

## Layout

```text
Cargo.toml            package manifest
src/lib.rs            library root exporting the modules below
src/fastq.rs          four-line FASTQ reader/writer and validation
src/quality.rs        Phred+33 decoding, sliding-window trimming, thresholds
src/main.rs           fqfilter-seq command-line interface and streaming loop
src/bin/fqstats.rs    fqstats summary-statistics binary
tests/cli_smoke.rs    end-to-end tests for both binaries
```

## Citation

If you use this tool in work you publish, please cite the formats and
algorithm it implements:

- Cock PJA, Fields CJ, Goto N, Heuer ML, Rice PM (2010). The Sanger FASTQ
  file format for sequences with quality scores, and the Solexa/Illumina
  FASTQ variants. *Nucleic Acids Research* 38(6):1767-1771.
  doi:10.1093/nar/gkp1137
- Bolger AM, Lohse M, Usadel B (2014). Trimmomatic: a flexible trimmer for
  Illumina sequence data. *Bioinformatics* 30(15):2114-2120.
  doi:10.1093/bioinformatics/btu170

## License

MIT. See [LICENSE](LICENSE).
