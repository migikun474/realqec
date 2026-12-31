//! Weighted Union-Find decoder for quantum error correction matching graphs.
//!
//! This crate is pure Rust and has no Python dependency. The graph types and
//! the decoder itself arrive in Phase 2 of `IMPLEMENTATION_PLAN.md`.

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
