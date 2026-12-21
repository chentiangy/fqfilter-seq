//! Phred+33 quality scoring and sliding-window trimming.
//!
//! Quality characters are decoded as `byte - 33` (Cock et al., 2010).
//! Trimming uses the sliding-window rule popularised by Trimmomatic
//! (Bolger et al., 2014): scan windows of fixed size from the 5' end and cut
//! the read at the start of the first window whose mean score falls below the
//! threshold. The scan runs in O(n) with a running window sum.

pub const PHRED_OFFSET: u8 = 33;
pub const MAX_PHRED: u8 = 126 - PHRED_OFFSET;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FilterParams {
    /// Window width in bases.
    pub window: usize,
    /// Minimum mean Phred score for a window to pass.
    pub window_threshold: f64,
    /// Minimum mean Phred score for the trimmed read to be kept.
    pub min_mean: f64,
    /// Minimum trimmed length in bases for the read to be kept.
    pub min_len: usize,
}

impl Default for FilterParams {
    fn default() -> Self {
        Self {
            window: 4,
            window_threshold: 15.0,
            min_mean: 20.0,
            min_len: 36,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Evaluation {
    /// Number of bases retained after trimming (5'-anchored prefix).
    pub trim_len: usize,
    /// Mean Phred score of the retained bases.
    pub mean: f64,
    /// Whether the read passes both length and mean-quality thresholds.
    pub keep: bool,
}

/// Decode a Phred+33 quality string into scores.
pub fn phred_scores(qual: &str) -> Result<Vec<u8>, String> {
    qual.bytes()
        .map(|b| {
            if (PHRED_OFFSET..=126).contains(&b) {
                Ok(b - PHRED_OFFSET)
            } else {
                Err(format!(
                    "quality byte 0x{b:02x} outside Phred+33 range ('!'..='~')"
                ))
            }
        })
        .collect()
}

fn score(byte: u8) -> u8 {
    byte - PHRED_OFFSET
}

/// Mean Phred score of a validated quality byte slice.
pub fn mean_quality(qual: &[u8]) -> f64 {
    if qual.is_empty() {
        return 0.0;
    }
    let sum: u64 = qual.iter().map(|&b| u64::from(score(b))).sum();
    sum as f64 / qual.len() as f64
}

/// Index at which the read is cut using the sliding-window rule.
///
/// Returns `qual.len()` when every window passes.
pub fn sliding_window_cut(params: &FilterParams, qual: &str) -> usize {
    let bytes = qual.as_bytes();
    let n = bytes.len();
    let window = params.window;
    if window == 0 || n < window {
        return n;
    }
    let mut sum: i64 = 0;
    for (i, &b) in bytes.iter().enumerate() {
        sum += i64::from(score(b));
        if i >= window {
            sum -= i64::from(score(bytes[i - window]));
        }
        if i + 1 >= window {
            let mean = sum as f64 / window as f64;
            if mean < params.window_threshold {
                return i + 1 - window;
            }
        }
    }
    n
}

/// Trim a read with the sliding-window rule and apply length and mean-score thresholds.
pub fn evaluate(params: &FilterParams, qual: &str) -> Result<Evaluation, String> {
    if params.window == 0 {
        return Err("window size must be at least 1".to_string());
    }
    phred_scores(qual)?;
    let trim_len = sliding_window_cut(params, qual);
    let mean = mean_quality(&qual.as_bytes()[..trim_len]);
    let keep = trim_len > 0 && trim_len >= params.min_len && mean >= params.min_mean;
    Ok(Evaluation { trim_len, mean, keep })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn params(window: usize, window_threshold: f64, min_mean: f64, min_len: usize) -> FilterParams {
        FilterParams {
            window,
            window_threshold,
            min_mean,
            min_len,
        }
    }

    #[test]
    fn mean_of_high_quality_bases() {
        assert_eq!(mean_quality(b"IIII"), 40.0);
        assert_eq!(mean_quality(b""), 0.0);
    }

    #[test]
    fn window_cuts_at_low_quality_tail() {
        // 'I' = Q40, '#' = Q2. The window [3..=6] = "I###" averages 11.5 < 20,
        // so the cut lands at its start, index 3.
        let p = params(4, 20.0, 0.0, 0);
        assert_eq!(sliding_window_cut(&p, "IIII####"), 3);
    }

    #[test]
    fn sliding_window_keeps_clean_reads() {
        let p = params(4, 15.0, 20.0, 4);
        let eval = evaluate(&p, "IIIIIIII").unwrap();
        assert_eq!(eval.trim_len, 8);
        assert_eq!(eval.mean, 40.0);
        assert!(eval.keep);
    }

    #[test]
    fn rejects_too_short_or_low_mean_reads() {
        let p = params(4, 10.0, 30.0, 6);
        let short = evaluate(&p, "IIII").unwrap();
        assert!(!short.keep);
        let low_mean = evaluate(&p, "++++++").unwrap();
        assert_eq!(low_mean.trim_len, 6);
        assert!(!low_mean.keep);
    }

    #[test]
    fn rejects_bytes_outside_phred33() {
        assert!(phred_scores("II I").is_err());
        assert!(phred_scores("II\u{1f600}").is_err());
        assert_eq!(phred_scores("!~").unwrap(), vec![0, MAX_PHRED]);
    }
}
