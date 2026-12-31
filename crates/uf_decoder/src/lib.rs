//! Weighted Union-Find decoder for quantum error correction matching graphs.
//!
//! This crate is pure Rust and has no Python dependency. Build a [`Decoder`] from a list of
//! [`Edge`]s, with weights from [`weight_from_probability`], then call [`Decoder::decode`] with
//! the indices of the fired detectors.

#![forbid(unsafe_code)]
#![warn(missing_docs)]

mod decoder;
mod weights;

pub use decoder::{Decoder, Edge};
pub use weights::{WEIGHT_SCALE, WeightError, weight_from_probability};

/// The crate version, taken from `Cargo.toml`.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn version_is_set() {
        assert!(!VERSION.is_empty());
    }
}
