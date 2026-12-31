"""Compare decoders on the same sampled shots."""

from dataclasses import dataclass

import numpy as np
import pymatching
import stim

from realqec.uf import UFDecoder


@dataclass(frozen=True)
class ErrorCounts:
    """Logical errors made by each decoder on the same `shots` shots."""

    shots: int
    uf_errors: int
    mwpm_errors: int


def packed_to_masks(packed: np.ndarray) -> np.ndarray:
    """Turn bit-packed observables, shape `(shots, bytes)`, into one `uint64` mask per shot."""
    if packed.shape[1] > 8:
        raise ValueError(f"{8 * packed.shape[1]} observable bits do not fit in a uint64 mask")
    masks = np.zeros(packed.shape[0], dtype=np.uint64)
    for j in range(packed.shape[1]):
        masks |= packed[:, j].astype(np.uint64) << np.uint64(8 * j)
    return masks


def count_logical_errors(circuit: stim.Circuit, shots: int, seed: int) -> ErrorCounts:
    """Sample `shots` shots with a seeded Stim sampler and decode them with UF and PyMatching.

    A shot is a logical error when the predicted observable mask differs from the actual one.
    """
    dem = circuit.detector_error_model(decompose_errors=True)
    detectors, observables = circuit.compile_detector_sampler(seed=seed).sample(
        shots, separate_observables=True, bit_packed=True
    )
    actual = packed_to_masks(observables)
    uf = UFDecoder.from_dem(dem).decode_batch(detectors)
    mwpm = packed_to_masks(
        pymatching.Matching.from_detector_error_model(dem).decode_batch(
            detectors, bit_packed_shots=True, bit_packed_predictions=True
        )
    )
    return ErrorCounts(
        shots=shots,
        uf_errors=int(np.count_nonzero(uf != actual)),
        mwpm_errors=int(np.count_nonzero(mwpm != actual)),
    )
