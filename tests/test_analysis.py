import math

import numpy as np
import pytest

from realqec.analysis import crossing_point, per_round_error_rate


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
