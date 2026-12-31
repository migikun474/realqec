import numpy as np
import pytest
import stim

from realqec.dem_graph import dem_to_matching_graph
from realqec.si1000 import (
    add_si1000_noise,
    expected_detection_fraction,
    fit_si1000_strength,
)
from realqec.sim import surface_si1000_circuit


def test_rates_follow_table_2() -> None:
    circuit = stim.Circuit("""
        R 0 1 2
        TICK
        H 0
        CZ 1 2
        TICK
        M 0
    """)
    noisy = add_si1000_noise(circuit, 0.01)
    assert noisy == stim.Circuit("""
        R 0 1 2
        X_ERROR(0.02) 0 1 2
        TICK
        H 0
        DEPOLARIZE1(0.001) 0
        CZ 1 2
        DEPOLARIZE2(0.01) 1 2
        TICK
        X_ERROR(0.05) 0
        M 0
        DEPOLARIZE1(0.001) 1 2
        DEPOLARIZE1(0.02) 1 2
    """)


def test_idle_and_resonator_idle_stack() -> None:
    # While qubit 0 is measured, qubits 1 and 2 are unused (Idle, p/10) and also waiting on a
    # measurement (ResonatorIdle, 2p), so each gets both channels.
    circuit = stim.Circuit("R 0 1 2\nTICK\nM 0")
    layer = add_si1000_noise(circuit, 0.01)[3:]
    assert layer == stim.Circuit("""
        X_ERROR(0.05) 0
        M 0
        DEPOLARIZE1(0.001) 1 2
        DEPOLARIZE1(0.02) 1 2
    """)


def test_cx_becomes_h_cz_h_with_the_same_effect() -> None:
    circuit = stim.Circuit("CX 0 1 2 3")
    noiseless = add_si1000_noise(circuit, 0.0)
    assert [i.name for i in noiseless if i.name != "TICK"] == ["H", "CZ", "H"]
    assert noiseless.to_tableau() == circuit.to_tableau()


def test_mr_gets_measure_then_reset_noise() -> None:
    noisy = add_si1000_noise(stim.Circuit("MR 0"), 0.01)
    assert noisy == stim.Circuit("X_ERROR(0.05) 0\nMR 0\nX_ERROR(0.02) 0")


def test_sweep_controlled_cx_is_a_noisy_x_on_its_target() -> None:
    noisy = add_si1000_noise(stim.Circuit("CX sweep[0] 3"), 0.01)
    assert noisy == stim.Circuit("CX sweep[0] 3\nDEPOLARIZE1(0.001) 3")


@pytest.mark.parametrize("bad", ["MX 0", "RX 0", "CY 0 1", "MPP X0*X1"])
def test_gates_outside_the_gate_set_are_rejected(bad: str) -> None:
    with pytest.raises(ValueError, match="not in the SI1000 gate set"):
        add_si1000_noise(stim.Circuit(bad), 0.01)


def test_noisy_input_and_bad_strength_are_rejected() -> None:
    with pytest.raises(ValueError, match="already has noise"):
        add_si1000_noise(stim.Circuit("X_ERROR(0.1) 0\nM 0"), 0.01)
    with pytest.raises(ValueError, match="between 0 and 0.2"):
        add_si1000_noise(stim.Circuit("M 0"), 0.3)


def test_surface_code_is_deterministic_without_noise_and_graphlike_with_it() -> None:
    clean = surface_si1000_circuit(3, 0.0)
    detectors, observables = clean.compile_detector_sampler().sample(500, separate_observables=True)
    assert not np.any(detectors) and not np.any(observables)
    graph = dem_to_matching_graph(
        surface_si1000_circuit(5, 0.002).detector_error_model(decompose_errors=True)
    )
    assert graph.num_detectors == 120


def test_expected_detection_fraction_matches_sampling() -> None:
    circuit = surface_si1000_circuit(3, 0.004)
    expected = expected_detection_fraction(circuit.detector_error_model())
    sampled = circuit.compile_detector_sampler(seed=2).sample(100_000).mean()
    assert expected == pytest.approx(sampled, rel=0.02)


def test_fit_recovers_the_strength_that_made_the_data() -> None:
    noiseless = surface_si1000_circuit(3, 0.0)
    observed = surface_si1000_circuit(3, 0.003).compile_detector_sampler(seed=3).sample(100_000)
    fitted = fit_si1000_strength(noiseless, float(observed.mean()))
    assert fitted == pytest.approx(0.003, rel=0.05)
