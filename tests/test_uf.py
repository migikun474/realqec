import numpy as np
import pytest
import stim

from realqec import UFDecoder
from realqec.analysis import count_logical_errors, packed_to_masks
from realqec.sim import NOISE_MODELS, repetition_memory_circuit, surface_memory_circuit


def chain_decoder() -> UFDecoder:
    """Boundary - 0 - 1 - 2 - boundary; only the left boundary edge flips L0."""
    return UFDecoder(3, [(0, 3, 0.1, 1), (0, 1, 0.1, 0), (1, 2, 0.1, 0), (2, 3, 0.1, 0)])


def test_decode_small_graph() -> None:
    decoder = chain_decoder()
    assert decoder.num_detectors == 3
    assert decoder.decode(np.array([False, False, False])) == 0
    assert decoder.decode(np.array([True, False, False])) == 1
    assert decoder.decode(np.array([True, True, False])) == 0


def test_decode_batch_reads_stim_bit_packing() -> None:
    syndromes = np.array([[False, False, False], [True, False, False], [False, False, True]])
    packed = np.packbits(syndromes, axis=1, bitorder="little")
    assert chain_decoder().decode_batch(packed).tolist() == [0, 1, 0]


def test_probability_at_half_is_rejected_with_edge_named() -> None:
    with pytest.raises(ValueError, match=r"edge 1 \(0, 1\): edge probability 0.5"):
        UFDecoder(2, [(0, 2, 0.1, 0), (0, 1, 0.5, 0)])


def test_endpoint_beyond_boundary_is_rejected() -> None:
    with pytest.raises(ValueError, match="at most num_detectors = 2"):
        UFDecoder(2, [(0, 3, 0.1, 0)])


def test_wrong_syndrome_length_is_rejected() -> None:
    with pytest.raises(ValueError, match="2 entries but the decoder has 3 detectors"):
        chain_decoder().decode(np.array([True, False]))


def test_wrong_packed_width_is_rejected() -> None:
    with pytest.raises(ValueError, match="2 bytes per row"):
        chain_decoder().decode_batch(np.zeros((4, 2), dtype=np.uint8))


def test_packed_to_masks_combines_bytes_little_endian() -> None:
    packed = np.array([[0b0000_0001, 0b0000_0000], [0b0000_0010, 0b0000_0001]], dtype=np.uint8)
    assert packed_to_masks(packed).tolist() == [1, 2 + 256]


@pytest.mark.parametrize("noise", NOISE_MODELS)
def test_decode_batch_matches_decode(noise: str) -> None:
    circuit = repetition_memory_circuit(5, 0.05, noise)
    decoder = UFDecoder.from_dem(circuit.detector_error_model(decompose_errors=True))
    sampler = circuit.compile_detector_sampler(seed=7)
    detectors = sampler.sample(500)
    packed = np.packbits(detectors, axis=1, bitorder="little")
    assert decoder.decode_batch(packed).tolist() == [decoder.decode(s) for s in detectors]


@pytest.mark.parametrize("data_qubit", [0, 2, 4, 6, 8])
def test_single_data_qubit_error_on_d5_decodes_correctly(data_qubit: int) -> None:
    noisy = repetition_memory_circuit(5, 0.01, "code_capacity")
    decoder = UFDecoder.from_dem(noisy.detector_error_model(decompose_errors=True))
    clean = noisy.without_noise()
    injected = clean[:1] + stim.Circuit(f"X_ERROR(1) {data_qubit}") + clean[1:]
    detectors, observables = injected.compile_detector_sampler().sample(
        1, separate_observables=True
    )
    assert detectors[0].any()
    assert decoder.decode(detectors[0]) == int(observables[0][0])


# With fewer than this many PyMatching errors the ratio is too noisy to test, so UF is then
# allowed up to 3x this many errors instead.
MIN_MWPM_ERRORS = 10


@pytest.mark.parametrize("noise", NOISE_MODELS)
@pytest.mark.parametrize("distance", [3, 5, 7, 9])
def test_uf_is_within_factor_3_of_pymatching_at_p_001(noise: str, distance: int) -> None:
    counts = count_logical_errors(
        repetition_memory_circuit(distance, 0.01, noise), shots=100_000, seed=distance
    )
    assert counts.uf_errors <= 3 * max(counts.mwpm_errors, MIN_MWPM_ERRORS), counts


@pytest.mark.parametrize("threads", [0, 2, 4])
def test_threaded_decode_batch_matches_single_thread(threads: int) -> None:
    circuit = surface_memory_circuit(5, 0.008)
    decoder = UFDecoder.from_dem(circuit.detector_error_model(decompose_errors=True))
    packed = circuit.compile_detector_sampler(seed=9).sample(3000, bit_packed=True)
    assert (
        decoder.decode_batch(packed, threads=threads).tolist()
        == decoder.decode_batch(packed).tolist()
    )


def test_negative_thread_count_is_rejected() -> None:
    with pytest.raises(OverflowError):
        chain_decoder().decode_batch(np.zeros((1, 1), dtype=np.uint8), threads=-1)
