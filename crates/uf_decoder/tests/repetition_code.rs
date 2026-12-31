//! Property tests on the matching graph of a distance-5 repetition-code memory experiment.

use proptest::prelude::*;
use uf_decoder::{Decoder, Edge};

const DISTANCE: usize = 5;
const ROUNDS: usize = 5;
/// Detector layers: one per round of parity measurements, plus the final data measurement.
const LAYERS: usize = ROUNDS + 1;
const CHECKS: usize = DISTANCE - 1;
const NUM_DETECTORS: usize = LAYERS * CHECKS;
const BOUNDARY: usize = NUM_DETECTORS;

/// The detector for parity check `check` in layer `layer`.
fn detector(layer: usize, check: usize) -> usize {
    layer * CHECKS + check
}

/// The graph's edges as `(u, v, obs_mask)`, laid out like Stim's repetition code.
///
/// - Data qubit `j` sits between checks `j - 1` and `j`. A flip of qubit 0 or qubit
///   `DISTANCE - 1` fires only one check, so its edge goes to the boundary. The observable is
///   the last data qubit, so only its edges flip L0.
/// - A measurement error on check `i` in layer `l` fires that check in layers `l` and `l + 1`.
fn repetition_edges() -> Vec<(usize, usize, u64)> {
    let mut edges = Vec::new();
    for layer in 0..LAYERS {
        edges.push((detector(layer, 0), BOUNDARY, 0));
        for check in 1..CHECKS {
            edges.push((detector(layer, check - 1), detector(layer, check), 0));
        }
        edges.push((detector(layer, CHECKS - 1), BOUNDARY, 1));
    }
    for layer in 0..LAYERS - 1 {
        for check in 0..CHECKS {
            edges.push((detector(layer, check), detector(layer + 1, check), 0));
        }
    }
    edges
}

/// Weights that vary by less than a factor of 1.5. Any other explanation of a single edge error
/// needs at least 4 edges in this graph (distance 5), so the error itself stays the lightest
/// explanation.
fn weights(num_edges: usize) -> impl Strategy<Value = Vec<u32>> {
    (100u32..10_000)
        .prop_flat_map(move |base| prop::collection::vec(base..base + base / 2, num_edges))
}

fn build(weights: &[u32]) -> Decoder {
    let edges = repetition_edges()
        .into_iter()
        .zip(weights)
        .map(|((u, v, obs_mask), &weight)| Edge {
            u,
            v,
            weight,
            obs_mask,
        })
        .collect();
    Decoder::new(NUM_DETECTORS, edges)
}

/// The detectors fired by a single error on edge `(u, v)`.
fn defects_of(u: usize, v: usize) -> Vec<usize> {
    [u, v].into_iter().filter(|&x| x != BOUNDARY).collect()
}

proptest! {
    #[test]
    fn single_edge_error_decodes_to_its_obs_mask(
        weights in weights(repetition_edges().len()),
        index in 0..repetition_edges().len(),
    ) {
        let (u, v, obs_mask) = repetition_edges()[index];
        let mut decoder = build(&weights);
        prop_assert_eq!(decoder.decode(&defects_of(u, v)), obs_mask);
    }

    #[test]
    fn reused_decoder_matches_fresh_decoder(
        weights in weights(repetition_edges().len()),
        syndromes in prop::collection::vec(
            prop::collection::vec(0..NUM_DETECTORS, 0..8), 1..10
        ),
    ) {
        let mut reused = build(&weights);
        for syndrome in &syndromes {
            prop_assert_eq!(reused.decode(syndrome), build(&weights).decode(syndrome));
        }
    }
}

#[test]
fn every_single_edge_error_decodes_with_uniform_weights() {
    let edges = repetition_edges();
    let mut decoder = build(&vec![1000; edges.len()]);
    for &(u, v, obs_mask) in &edges {
        assert_eq!(
            decoder.decode(&defects_of(u, v)),
            obs_mask,
            "edge ({u}, {v})"
        );
    }
}
