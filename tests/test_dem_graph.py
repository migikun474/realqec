import math

import pymatching
import pytest
import stim

from realqec.dem_graph import (
    Edge,
    MatchingGraph,
    dem_to_matching_graph,
    merge_probabilities,
)
from realqec.sim import NOISE_MODELS, repetition_memory_circuit


def to_pymatching(graph: MatchingGraph) -> pymatching.Matching:
    """Build a PyMatching decoder from our graph, so decoding tests exercise our edges."""
    matching = pymatching.Matching()
    for edge in graph.edges:
        fault_ids = {i for i in range(64) if edge.obs_mask >> i & 1}
        weight = math.log((1 - edge.p) / edge.p)
        if edge.v == graph.boundary:
            matching.add_boundary_edge(
                edge.u, fault_ids=fault_ids, weight=weight, error_probability=edge.p
            )
        else:
            matching.add_edge(
                edge.u, edge.v, fault_ids=fault_ids, weight=weight, error_probability=edge.p
            )
    return matching


def test_merge_probabilities_is_probability_of_odd_count() -> None:
    assert merge_probabilities(0.1, 0.2) == pytest.approx(0.1 * 0.8 + 0.2 * 0.9)
    assert merge_probabilities(0.0, 0.3) == pytest.approx(0.3)


def test_parallel_edges_are_merged() -> None:
    dem = stim.DetectorErrorModel("""
        error(0.1) D0 D1
        error(0.2) D1 D0
    """)
    graph = dem_to_matching_graph(dem)
    assert graph.edges == [Edge(0, 1, pytest.approx(0.26), 0)]


def test_parallel_edges_with_different_observables_raise() -> None:
    dem = stim.DetectorErrorModel("""
        error(0.1) D0 D1
        error(0.2) D0 D1 L0
    """)
    with pytest.raises(ValueError, match="different observables"):
        dem_to_matching_graph(dem)


def test_single_detector_error_becomes_boundary_edge() -> None:
    dem = stim.DetectorErrorModel("""
        error(0.1) D0 L0
        error(0.05) D0 D1
    """)
    graph = dem_to_matching_graph(dem)
    assert graph.num_detectors == 2
    assert graph.boundary == 2
    assert graph.edges == [Edge(0, 1, 0.05, 0), Edge(0, 2, 0.1, 1)]


def test_detectors_without_errors_stay_in_the_graph() -> None:
    dem = stim.DetectorErrorModel("""
        error(0.1) D0
        detector D3
    """)
    graph = dem_to_matching_graph(dem)
    assert graph.num_detectors == 4
    assert graph.edges == [Edge(0, 4, 0.1, 0)]


def test_decomposed_error_gives_one_edge_per_component() -> None:
    dem = stim.DetectorErrorModel("error(0.1) D0 D1 ^ D2 L0")
    graph = dem_to_matching_graph(dem)
    assert graph.edges == [Edge(0, 1, 0.1, 0), Edge(2, 3, 0.1, 1)]


def test_component_with_three_detectors_raises_and_names_it() -> None:
    dem = stim.DetectorErrorModel("error(0.1) D0 D1 D2")
    with pytest.raises(ValueError, match=r"3 detectors \[0, 1, 2\]"):
        dem_to_matching_graph(dem)


@pytest.mark.parametrize("noise", NOISE_MODELS)
def test_graph_matches_pymatching_on_repetition_code(noise: str) -> None:
    dem = repetition_memory_circuit(5, 0.01, noise).detector_error_model(decompose_errors=True)
    graph = dem_to_matching_graph(dem)
    reference = sorted(
        (u, graph.boundary if v is None else v, attrs["error_probability"], attrs["fault_ids"])
        for u, v, attrs in pymatching.Matching.from_detector_error_model(dem).edges()
    )
    ours = [(e.u, e.v, e.p, {i for i in range(64) if e.obs_mask >> i & 1}) for e in graph.edges]
    assert len(ours) == len(reference)
    for (u, v, p, obs), (ru, rv, rp, robs) in zip(ours, reference, strict=True):
        assert (u, v, obs) == (ru, rv, robs)
        assert p == pytest.approx(rp, rel=1e-9)


@pytest.mark.parametrize("data_qubit", [0, 2, 4, 6, 8])
def test_single_data_qubit_error_on_d5_decodes_correctly(data_qubit: int) -> None:
    noisy = repetition_memory_circuit(5, 0.01, "code_capacity")
    matching = to_pymatching(
        dem_to_matching_graph(noisy.detector_error_model(decompose_errors=True))
    )

    # A noiseless copy with one certain X flip on a data qubit, right after the initial reset.
    clean = noisy.without_noise()
    assert clean[0].name == "R"
    injected = clean[:1] + stim.Circuit(f"X_ERROR(1) {data_qubit}") + clean[1:]

    detectors, observables = injected.compile_detector_sampler().sample(
        1, separate_observables=True
    )
    assert detectors[0].any(), "the injected error should fire at least one detector"
    # PyMatching only knows nodes that have edges; the detectors past those are isolated
    # (nothing can flip them), so they must be quiet and can be dropped.
    assert not detectors[0][matching.num_detectors :].any()
    assert matching.decode(detectors[0][: matching.num_detectors])[0] == observables[0][0]
