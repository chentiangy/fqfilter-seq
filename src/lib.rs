//! `fqfilter-seq` is a streaming FASTQ quality filter.
//!
//! Records are read one at a time so memory usage is bounded by the longest
//! read rather than by the file size. See [`quality`] for the trimming rule
//! and [`fastq`] for the four-line record parser.

pub mod fastq;
pub mod quality;
