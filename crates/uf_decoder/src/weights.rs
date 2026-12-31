//! Integer edge weights from error probabilities.

use std::fmt;

/// The scale factor K in `w = round(K · ln((1 − p) / p))`.
pub const WEIGHT_SCALE: f64 = 1000.0;

/// Why a probability cannot be turned into an edge weight.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum WeightError {
    /// `p >= 0.5`: the edge is at least as likely to flip as not, so its weight would be ≤ 0.
    TooLikely(f64),
    /// `p <= 0` or NaN: an edge that can never happen has no finite weight.
    NotPositive(f64),
}

impl fmt::Display for WeightError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            WeightError::TooLikely(p) => {
                write!(
                    f,
                    "edge probability {p} is not below 0.5, so it has no positive weight"
                )
            }
            WeightError::NotPositive(p) => {
                write!(
                    f,
                    "edge probability {p} is not above 0, so it has no finite weight"
                )
            }
        }
    }
}

impl std::error::Error for WeightError {}

/// Convert an error probability `p` into an integer edge weight.
///
/// The weight is `round(K · ln((1 − p) / p))` with `K = WEIGHT_SCALE`, clamped to at least 1
/// (a weight of 0 would mean the edge is already fully grown before decoding starts).
/// Probabilities outside `(0, 0.5)` are rejected.
pub fn weight_from_probability(p: f64) -> Result<u32, WeightError> {
    if p.is_nan() || p <= 0.0 {
        return Err(WeightError::NotPositive(p));
    }
    if p >= 0.5 {
        return Err(WeightError::TooLikely(p));
    }
    let weight = (WEIGHT_SCALE * ((1.0 - p) / p).ln()).round();
    // Float-to-int `as` casts saturate, so a tiny p cannot overflow.
    Ok((weight as u32).max(1))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn weight_follows_the_formula() {
        // 1000 · ln(99) = 4595.12
        assert_eq!(weight_from_probability(0.01), Ok(4595));
        // 1000 · ln(9) = 2197.22
        assert_eq!(weight_from_probability(0.1), Ok(2197));
    }

    #[test]
    fn weight_is_clamped_to_at_least_one() {
        // 1000 · ln(0.5001 / 0.4999) = 0.4, which rounds to 0.
        assert_eq!(weight_from_probability(0.4999), Ok(1));
    }

    #[test]
    fn probability_at_or_above_half_is_rejected() {
        assert_eq!(
            weight_from_probability(0.5),
            Err(WeightError::TooLikely(0.5))
        );
        assert_eq!(
            weight_from_probability(0.9),
            Err(WeightError::TooLikely(0.9))
        );
    }

    #[test]
    fn zero_negative_and_nan_probabilities_are_rejected() {
        assert_eq!(
            weight_from_probability(0.0),
            Err(WeightError::NotPositive(0.0))
        );
        assert_eq!(
            weight_from_probability(-0.1),
            Err(WeightError::NotPositive(-0.1))
        );
        assert!(matches!(
            weight_from_probability(f64::NAN),
            Err(WeightError::NotPositive(_))
        ));
    }
}
