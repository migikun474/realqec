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


def masks_to_packed(masks: np.ndarray, num_observables: int) -> np.ndarray:
    """Turn one `uint64` mask per shot into bit-packed observables, shape `(shots, bytes)`.

    The inverse of `packed_to_masks`, in Stim's little-endian bit order.
    """
    if num_observables > 64:
        raise ValueError(f"{num_observables} observables do not fit in a uint64 mask")
    num_bytes = (num_observables + 7) // 8
    as_bytes = masks.astype("<u8").view(np.uint8).reshape(-1, 8)
    return np.ascontiguousarray(as_bytes[:, :num_bytes])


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


def per_round_error_rate(errors: np.ndarray, shots: np.ndarray, rounds: int) -> np.ndarray:
    """Logical error per round from per-shot counts.

    Inverts P_L = 1/2 (1 - (1 - 2 eps)^rounds), so eps = 1/2 (1 - (1 - 2 P_L)^(1/rounds)).
    """
    shot_rate = np.asarray(errors) / np.asarray(shots)
    return 0.5 * (1 - (1 - 2 * shot_rate) ** (1 / rounds))


def crossing_point(log_p: np.ndarray, eps_small: np.ndarray, eps_large: np.ndarray) -> float | None:
    """The first p at which the larger code stops beating the smaller one, or None.

    Looks for the first neighbouring pair of grid points where ln(eps_large / eps_small) goes
    from negative to non-negative, and interpolates linearly in ln p. Points where either rate
    is 0 (no errors seen) are skipped.
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        gap = np.log(eps_large) - np.log(eps_small)
    for i in range(len(gap) - 1):
        if np.isfinite(gap[i]) and np.isfinite(gap[i + 1]) and gap[i] < 0 <= gap[i + 1]:
            t = -gap[i] / (gap[i + 1] - gap[i])
            return float(np.exp(log_p[i] + t * (log_p[i + 1] - log_p[i])))
    return None
