//! Four-line FASTQ parsing and writing.
//!
//! Records follow the standard FASTQ layout (Cock et al., 2010):
//! `@header`, sequence, `+` separator, quality. Only printable ASCII
//! sequences are accepted; quality strings are validated later as Phred+33.

use std::io::{self, BufRead, Write};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Record {
    pub header: String,
    pub seq: String,
    pub qual: String,
}

impl Record {
    pub fn new(header: impl Into<String>, seq: impl Into<String>, qual: impl Into<String>) -> Self {
        Self {
            header: header.into(),
            seq: seq.into(),
            qual: qual.into(),
        }
    }
}

fn invalid(line: usize, message: impl Into<String>) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("line {line}: {}", message.into()),
    )
}

fn read_line<R: BufRead + ?Sized>(reader: &mut R, line_no: &mut usize) -> io::Result<Option<String>> {
    let mut buf = String::new();
    if reader.read_line(&mut buf)? == 0 {
        return Ok(None);
    }
    *line_no += 1;
    while matches!(buf.chars().last(), Some('\n') | Some('\r')) {
        buf.pop();
    }
    Ok(Some(buf))
}

fn required<R: BufRead + ?Sized>(reader: &mut R, line_no: &mut usize, what: &str) -> io::Result<String> {
    read_line(reader, line_no)?
        .ok_or_else(|| invalid(*line_no, format!("truncated record: missing {what} line")))
}

/// Read the next FASTQ record, or `Ok(None)` at end of input.
///
/// `line_no` is updated as lines are consumed so error messages point at the
/// offending line.
pub fn read_record<R: BufRead + ?Sized>(
    reader: &mut R,
    line_no: &mut usize,
) -> io::Result<Option<Record>> {
    let header = match read_line(reader, line_no)? {
        Some(line) => line,
        None => return Ok(None),
    };
    if !header.starts_with('@') {
        return Err(invalid(*line_no, "header must start with '@'"));
    }
    let seq = required(reader, line_no, "sequence")?;
    if !seq.bytes().all(|b| b.is_ascii_graphic()) {
        return Err(invalid(*line_no, "sequence must contain printable ASCII only"));
    }
    let plus = required(reader, line_no, "separator")?;
    if !plus.starts_with('+') {
        return Err(invalid(*line_no, "separator must start with '+'"));
    }
    let qual = required(reader, line_no, "quality")?;
    if seq.len() != qual.len() {
        return Err(invalid(
            *line_no,
            format!("sequence length {} != quality length {}", seq.len(), qual.len()),
        ));
    }
    Ok(Some(Record::new(header, seq, qual)))
}

/// Write one FASTQ record in four-line form.
pub fn write_record<W: Write + ?Sized>(writer: &mut W, record: &Record) -> io::Result<()> {
    writeln!(writer, "{}", record.header)?;
    writeln!(writer, "{}", record.seq)?;
    writeln!(writer, "+")?;
    writeln!(writer, "{}", record.qual)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_single_record() {
        let input = "@r1\nACGT\n+\nIIII\n";
        let mut reader = input.as_bytes();
        let mut line_no = 0;
        let rec = read_record(&mut reader, &mut line_no).unwrap().unwrap();
        assert_eq!(rec.header, "@r1");
        assert_eq!(rec.seq, "ACGT");
        assert_eq!(rec.qual, "IIII");
        assert_eq!(line_no, 4);
        assert!(read_record(&mut reader, &mut line_no).unwrap().is_none());
    }

    #[test]
    fn strips_crlf_line_endings() {
        let input = "@r1\r\nAC\r\n+\r\nII\r\n";
        let mut reader = input.as_bytes();
        let mut line_no = 0;
        let rec = read_record(&mut reader, &mut line_no).unwrap().unwrap();
        assert_eq!(rec.seq, "AC");
        assert_eq!(rec.qual, "II");
    }

    #[test]
    fn rejects_header_without_at_sign() {
        let input = "r1\nACGT\n+\nIIII\n";
        let mut reader = input.as_bytes();
        let mut line_no = 0;
        let err = read_record(&mut reader, &mut line_no).unwrap_err();
        assert!(err.to_string().contains("header must start with '@'"));
    }

    #[test]
    fn rejects_length_mismatch() {
        let input = "@r1\nACGT\n+\nIII\n";
        let mut reader = input.as_bytes();
        let mut line_no = 0;
        let err = read_record(&mut reader, &mut line_no).unwrap_err();
        assert!(err.to_string().contains("sequence length 4 != quality length 3"));
    }

    #[test]
    fn write_and_read_round_trip() {
        let rec = Record::new("@r1 extra", "ACGT", "IIII");
        let mut buf = Vec::new();
        write_record(&mut buf, &rec).unwrap();
        let mut reader = buf.as_slice();
        let mut line_no = 0;
        assert_eq!(read_record(&mut reader, &mut line_no).unwrap(), Some(rec));
    }
}
