import numpy as np
import pytest

from realqec.dem_graph import Edge, MatchingGraph, dem_to_matching_graph, graph_to_dem
from realqec.pij import (
    P_MAX,
    P_MIN,
    edge_statistics,
    estimate_edge_probabilities,
    pair_probability,
)
from realqec.sim import repetition_memory_circuit, surface_memory_circuit


def test_pair_probability_inverts_the_papers_model() -> None:
    # Eq. (S10) with p_ij = 0.1, p_i = 0.2, p_j = 0.3 gives these averages; (S11) must give 0.1.
    pij, pi, pj = 0.1, 0.2, 0.3
    x_i = pi * (1 - pij) + (1 - pi) * pij
    x_j = pj * (1 - pij) + (1 - pj) * pij
    x_ij = pij * (1 - pi) * (1 - pj) + (1 - pij) * pi * pj
    assert pair_probability(np.array(x_i), np.array(x_j), np.array(x_ij)) == pytest.approx(0.1)


def sample_graph(graph: MatchingGraph, shots: int, seed: int) -> np.ndarray:
    """Bit-packed detection events from independent edge errors, each flipping its endpoints."""
    rng = np.random.default_rng(seed)
    x = np.zeros((shots, graph.num_detectors + 1), dtype=bool)
    for edge in graph.edges:
        fired = rng.random(shots) < edge.p
        x[:, edge.u] ^= fired
        x[:, edge.v] ^= fired
    return np.packbits(x[:, : graph.num_detectors], axis=1, bitorder="little")


def test_estimates_recover_known_probabilities() -> None:
    b = 4
    truth = MatchingGraph(
        num_detectors=4,
        edges=[
            Edge(0, 1, 0.05, 0),
            Edge(0, 3, 0.02, 0),
            Edge(0, b, 0.04, 1),
            Edge(1, 2, 0.08, 0),
            Edge(2, 3, 0.03, 0),
            Edge(3, b, 0.06, 0),
        ],
    )
    packed = sample_graph(truth, 400_000, seed=1)
    estimated, clipped = estimate_edge_probabilities(truth, packed)
    assert clipped.total == 0
    for true_edge, est_edge in zip(truth.edges, estimated.edges, strict=True):
        assert (est_edge.u, est_edge.v, est_edge.obs_mask) == (
            true_edge.u,
            true_edge.v,
            true_edge.obs_mask,
        )
        assert est_edge.p == pytest.approx(true_edge.p, abs=0.003), true_edge


def packed_columns(*columns: list[int]) -> np.ndarray:
    return np.packbits(np.array(columns, dtype=bool).T, axis=1, bitorder="little")


def test_negative_estimate_is_clipped_low_and_counted() -> None:
    # Detectors that never fire together have negative covariance, so p_01 < 0.
    graph = MatchingGraph(num_detectors=2, edges=[Edge(0, 1, 0.1, 0)])
    packed = packed_columns([1, 0, 0, 0, 0, 0, 0, 0], [0, 1, 0, 0, 0, 0, 0, 0])
    estimated, clipped = estimate_edge_probabilities(graph, packed)
    assert estimated.edges[0].p == P_MIN
    assert (clipped.low, clipped.high, clipped.no_real_solution) == (1, 0, 0)


def test_no_real_solution_is_clipped_high_and_counted() -> None:
    # Each fires on 40% of shots, never together: the square root's argument is negative.
    graph = MatchingGraph(num_detectors=2, edges=[Edge(0, 1, 0.1, 0)])
    packed = packed_columns([1, 1, 1, 1, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 1, 1, 1, 1, 0, 0])
    estimated, clipped = estimate_edge_probabilities(graph, packed)
    assert estimated.edges[0].p == P_MAX
    assert (clipped.low, clipped.high, clipped.no_real_solution) == (0, 1, 1)


def test_boundary_edge_that_would_be_negative_is_clipped_low() -> None:
    # Detector 0 fires only together with detector 1, so its pair edge explains all of <x_0>,
    # and the boundary edge solves to ~0.
    graph = MatchingGraph(num_detectors=2, edges=[Edge(0, 1, 0.1, 0), Edge(0, 2, 0.1, 1)])
    packed = packed_columns([1, 0, 0, 0, 0, 0, 0, 0, 0, 0], [1, 0, 0, 0, 0, 0, 0, 0, 0, 0])
    estimated, clipped = estimate_edge_probabilities(graph, packed)
    assert estimated.edges[1].p == P_MIN
    assert clipped.low == 1


@pytest.mark.parametrize(
    "circuit",
    [repetition_memory_circuit(5, 0.01, "code_capacity"), surface_memory_circuit(3, 0.005)],
)
def test_graph_to_dem_round_trips(circuit) -> None:
    graph = dem_to_matching_graph(circuit.detector_error_model(decompose_errors=True))
    dem = graph_to_dem(graph)
    assert dem.num_detectors == graph.num_detectors
    assert dem_to_matching_graph(dem) == graph


def test_edge_statistics_equal_the_dense_computation() -> None:
    rng = np.random.default_rng(4)
    shots, n = 1001, 37  # neither a multiple of 8
    x = rng.random((shots, n)) < 0.2
    packed = np.packbits(x, axis=1, bitorder="little")
    us, vs = rng.integers(0, n, 200), rng.integers(0, n, 200)
    mean, pair_mean = edge_statistics(packed, n, us, vs)
    dense = x.astype(np.float64)
    assert np.array_equal(mean, dense.mean(axis=0))
    assert np.array_equal(pair_mean, ((dense.T @ dense) / shots)[us, vs])
