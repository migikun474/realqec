"""Compare decoders on the same sampled shots."""

from dataclasses import dataclass

import numpy as np
import pymatching
import stim
from scipy.optimize import minimize_scalar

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


def logical_error_after_rounds(eps: float, rounds: np.ndarray) -> np.ndarray:
    """P_L(r) = 1/2 (1 - (1 - 2 eps)^r): the chance that an odd number of r rounds failed."""
    return 0.5 * (1 - (1 - 2 * eps) ** np.asarray(rounds, dtype=float))


def fit_error_per_round(rounds: np.ndarray, errors: np.ndarray, shots: np.ndarray) -> float:
    """Maximum-likelihood eps for P_L(r) = 1/2 (1 - (1 - 2 eps)^r).

    Each experiment's error count is treated as Binomial(shots, P_L(rounds)), and the summed
    log-likelihood is maximised over eps in (0, 1/2).
    """
    rounds, errors, shots = (np.asarray(a, dtype=float) for a in (rounds, errors, shots))

    def negative_log_likelihood(eps: float) -> float:
        p = np.clip(logical_error_after_rounds(eps, rounds), 1e-300, 1 - 1e-16)
        return -float(np.sum(errors * np.log(p) + (shots - errors) * np.log1p(-p)))

    result = minimize_scalar(
        negative_log_likelihood,
        bounds=(1e-12, 0.5 - 1e-12),
        method="bounded",
        options={"xatol": 1e-12},
    )
    return float(result.x)


def bootstrap_error_per_round(
    rounds: np.ndarray,
    errors: np.ndarray,
    shots: np.ndarray,
    resamples: int,
    rng: np.random.Generator,
) -> tuple[float, float]:
    """95% bootstrap interval for `fit_error_per_round`, resampling shots with replacement.

    Resampling an experiment's shots with replacement and counting the errors among them gives
    a count drawn from Binomial(shots, errors / shots), so each resample draws that directly.
    """
    shots = np.asarray(shots)
    rate = np.asarray(errors) / shots
    fits = [fit_error_per_round(rounds, rng.binomial(shots, rate), shots) for _ in range(resamples)]
    low, high = np.percentile(fits, [2.5, 97.5])
    return float(low), float(high)


def paired_difference_z(wrong_a: np.ndarray, wrong_b: np.ndarray) -> float:
    """McNemar z-score for two decoders judged on the same shots.

    Only shots where exactly one decoder is wrong carry information: with `only_a` and `only_b`
    such shots, z = (only_a - only_b) / sqrt(only_a + only_b). |z| below 2 means the
    difference in error counts is within statistical error. Returns 0 if they never disagree.
    """
    wrong_a, wrong_b = np.asarray(wrong_a, dtype=bool), np.asarray(wrong_b, dtype=bool)
    only_a = int(np.count_nonzero(wrong_a & ~wrong_b))
    only_b = int(np.count_nonzero(wrong_b & ~wrong_a))
    if only_a + only_b == 0:
        return 0.0
    return (only_a - only_b) / float(np.sqrt(only_a + only_b))


def bootstrap_crossing(
    log_p: np.ndarray,
    small: tuple[np.ndarray, np.ndarray, int],
    large: tuple[np.ndarray, np.ndarray, int],
    resamples: int,
    rng: np.random.Generator,
) -> tuple[float | None, float, float, int]:
    """Crossing of two distances' per-round error curves, with a 95% bootstrap interval.

    `small` and `large` are (errors, shots, rounds) on the grid `log_p`. Each resample redraws
    every count from Binomial(shots, errors / shots). Returns the crossing (or None), the
    interval (NaN if no resample crossed), and how many resamples did not cross.
    """
    (e_s, n_s, r_s), (e_l, n_l, r_l) = small, large
    point = crossing_point(
        log_p, per_round_error_rate(e_s, n_s, r_s), per_round_error_rate(e_l, n_l, r_l)
    )
    crossings = []
    for _ in range(resamples):
        b_s = rng.binomial(n_s, e_s / n_s)
        b_l = rng.binomial(n_l, e_l / n_l)
        c = crossing_point(
            log_p, per_round_error_rate(b_s, n_s, r_s), per_round_error_rate(b_l, n_l, r_l)
        )
        if c is not None:
            crossings.append(c)
    low, high = np.percentile(crossings, [2.5, 97.5]) if crossings else (np.nan, np.nan)
    return point, float(low), float(high), resamples - len(crossings)
