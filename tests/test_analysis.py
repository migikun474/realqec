import math

import numpy as np
import pytest

from realqec.analysis import (
    bootstrap_crossing,
    bootstrap_error_per_round,
    crossing_point,
    fit_error_per_round,
    logical_error_after_rounds,
    paired_difference_z,
    per_round_error_rate,
)


def test_per_round_rate_inverts_the_shot_rate_formula() -> None:
    eps, rounds = 0.01, 9
    shot_rate = 0.5 * (1 - (1 - 2 * eps) ** rounds)
    assert per_round_error_rate(np.array([shot_rate * 1e6]), np.array([1e6]), rounds)[
        0
    ] == pytest.approx(eps)


def test_per_round_rate_of_one_round_is_the_shot_rate() -> None:
    assert per_round_error_rate(np.array([30]), np.array([1000]), 1)[0] == pytest.approx(0.03)


def test_crossing_interpolates_in_log_p() -> None:
    log_p = np.log([0.001, 0.01])
    # ln(large/small) goes from -1 to +1, so the crossing is halfway in ln p: p = sqrt(1e-5).
    small = np.array([1.0, 1.0])
    large = np.array([math.exp(-1), math.exp(1)])
    assert crossing_point(log_p, small, large) == pytest.approx(math.sqrt(1e-5))


def test_crossing_is_none_when_the_larger_code_always_wins() -> None:
    log_p = np.log([0.001, 0.002, 0.004])
    assert crossing_point(log_p, np.array([0.1, 0.2, 0.3]), np.array([0.01, 0.1, 0.2])) is None


def test_crossing_skips_points_with_no_errors() -> None:
    log_p = np.log([0.001, 0.002, 0.004])
    small = np.array([0.1, 0.2, 0.3])
    large = np.array([0.0, 0.1, 0.4])
    expected = math.exp(np.log(0.002) + (np.log(2) / np.log(2 * 4 / 3)) * np.log(2))
    assert crossing_point(log_p, small, large) == pytest.approx(expected)


def test_fit_recovers_eps_from_exact_counts() -> None:
    rounds = np.array([1, 3, 5, 9, 15, 25])
    shots = np.full(rounds.shape, 10**9)
    errors = np.round(shots * logical_error_after_rounds(0.02, rounds))
    assert fit_error_per_round(rounds, errors, shots) == pytest.approx(0.02, rel=1e-6)


def test_bootstrap_interval_covers_the_true_eps() -> None:
    rng = np.random.default_rng(5)
    rounds = np.array([1, 3, 5, 7, 9, 11, 13])
    shots = np.full(rounds.shape, 50_000)
    errors = rng.binomial(shots, logical_error_after_rounds(0.03, rounds))
    low, high = bootstrap_error_per_round(rounds, errors, shots, 200, np.random.default_rng(6))
    assert low < fit_error_per_round(rounds, errors, shots) < high
    assert low < 0.03 < high
    assert high - low < 0.002


def test_paired_difference_z_counts_only_disagreements() -> None:
    a = np.array([1, 1, 1, 0, 0, 1, 0, 0], dtype=bool)
    b = np.array([1, 0, 0, 0, 1, 1, 0, 0], dtype=bool)
    # a alone wrong on 2 shots, b alone wrong on 1: z = (2 - 1) / sqrt(3).
    assert paired_difference_z(a, b) == pytest.approx(1 / math.sqrt(3))
    assert paired_difference_z(a, a) == 0.0


def test_bootstrap_crossing_brackets_a_known_crossing() -> None:
    # Two synthetic per-round curves that cross exactly at p = 0.01, with huge shot counts.
    p = np.geomspace(0.005, 0.02, 7)
    shots = np.full(p.shape, 10**9)
    eps_small, eps_large = 0.02 * (p / 0.01), 0.02 * (p / 0.01) ** 3
    errors_small = np.round(shots * eps_small)
    errors_large = np.round(shots * eps_large)
    point, low, high, misses = bootstrap_crossing(
        np.log(p), (errors_small, shots, 1), (errors_large, shots, 1), 50, np.random.default_rng(1)
    )
    assert point == pytest.approx(0.01, rel=0.05)
    assert low <= point <= high
    assert misses == 0
