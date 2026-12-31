import numpy as np
import sinter

from realqec import UFDecoder
from realqec.analysis import masks_to_packed, packed_to_masks
from realqec.sim import repetition_memory_circuit, surface_memory_circuit
from realqec.sinter_adapter import UnionFindDecoder, sinter_decoders


def test_masks_to_packed_inverts_packed_to_masks() -> None:
    masks = np.array([0, 1, 2, 255, 256, 2**40 + 3], dtype=np.uint64)
    packed = masks_to_packed(masks, num_observables=41)
    assert packed.shape == (6, 6)
    assert packed.dtype == np.uint8
    assert packed_to_masks(packed).tolist() == masks.tolist()


def test_compiled_decoder_matches_decode_batch_on_surface_code() -> None:
    circuit = surface_memory_circuit(5, 0.005)
    dem = circuit.detector_error_model(decompose_errors=True)
    detectors, _ = circuit.compile_detector_sampler(seed=3).sample(
        2000, separate_observables=True, bit_packed=True
    )
    compiled = UnionFindDecoder().compile_decoder_for_dem(dem=dem)
    predicted = compiled.decode_shots_bit_packed(bit_packed_detection_event_data=detectors)
    assert predicted.shape == (2000, 1)
    expected = UFDecoder.from_dem(dem).decode_batch(detectors)
    assert packed_to_masks(predicted).tolist() == expected.tolist()


def test_compiled_decoder_accepts_rows_from_a_larger_array() -> None:
    circuit = repetition_memory_circuit(5, 0.05, "circuit_level")
    dem = circuit.detector_error_model(decompose_errors=True)
    detectors = circuit.compile_detector_sampler(seed=4).sample(100, bit_packed=True)
    every_other_shot = detectors[::2]
    compiled = UnionFindDecoder().compile_decoder_for_dem(dem=dem)
    predicted = compiled.decode_shots_bit_packed(bit_packed_detection_event_data=every_other_shot)
    expected = UFDecoder.from_dem(dem).decode_batch(np.ascontiguousarray(every_other_shot))
    assert packed_to_masks(predicted).tolist() == expected.tolist()


def test_sinter_collect_runs_the_uf_decoder() -> None:
    task = sinter.Task(circuit=surface_memory_circuit(3, 0.01), json_metadata={"d": 3})
    (stats,) = sinter.collect(
        num_workers=1,
        tasks=[task],
        decoders=["uf"],
        custom_decoders=sinter_decoders(),
        max_shots=2000,
        max_errors=10_000,
    )
    assert stats.decoder == "uf"
    assert stats.shots == 2000
    # d = 3 at p = 1% fails sometimes but far from always.
    assert 0 < stats.errors < 1000
