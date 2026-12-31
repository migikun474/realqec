import numpy as np
import pymatching
import pytest
import stim

from realqec.biased import (
    biased_memory_circuit,
    biased_pauli_probabilities,
    hadamard_sublattice,
)


def test_bias_definition() -> None:
    px, py, pz = biased_pauli_probabilities(0.1, 10)
    assert px + py + pz == pytest.approx(0.1)
    assert pz / (px + py) == pytest.approx(10)
    assert px == py
    # eta = 1/2 is depolarizing: all three equal.
    assert biased_pauli_probabilities(0.3, 0.5) == pytest.approx((0.1, 0.1, 0.1))


def test_hadamards_hit_one_diagonal_of_every_plaquette() -> None:
    circuit = stim.Circuit.generated("surface_code:rotated_memory_z", distance=5, rounds=1)
    coordinates = circuit.get_final_qubit_coordinates()
    data = [q for q, (x, y) in coordinates.items() if x % 2 == 1 and y % 2 == 1]
    chosen = hadamard_sublattice(circuit, data)
    position = {tuple(int(c) for c in coordinates[q]): q for q in data}
    plaquettes = 0
    for x, y in (tuple(int(c) for c in coordinates[q]) for q in coordinates if q not in data):
        corners = [(x - 1, y - 1), (x + 1, y + 1), (x + 1, y - 1), (x - 1, y + 1)]
        if not all(c in position for c in corners):
            continue  # a weight-2 boundary check
        plaquettes += 1
        flags = [position[c] in chosen for c in corners]
        assert flags[0] == flags[1] and flags[2] == flags[3] and flags[0] != flags[2]
    assert plaquettes == (5 - 1) ** 2


def test_css_and_xzzx_coincide_for_unbiased_noise() -> None:
    # At eta = 1/2 the channel is symmetric under X <-> Z, so the swap changes nothing.
    css = biased_memory_circuit("css", "Z", 3, 0.06, 0.5)
    xzzx = biased_memory_circuit("xzzx", "Z", 3, 0.06, 0.5)
    assert css.detector_error_model() == xzzx.detector_error_model()


def test_circuits_are_noiseless_apart_from_the_data_channel() -> None:
    circuit = biased_memory_circuit("xzzx", "X", 3, 0.0, 10)
    detectors, observables = circuit.compile_detector_sampler().sample(
        200, separate_observables=True
    )
    assert not np.any(detectors) and not np.any(observables)
    noisy = biased_memory_circuit("xzzx", "X", 3, 0.1, 10)
    with_noise = {
        i.name
        for i in noisy.flattened()
        if stim.gate_data(i.name).is_noisy_gate and i.gate_args_copy()
    }
    assert with_noise == {"PAULI_CHANNEL_1"}


def test_xzzx_beats_css_under_strong_z_bias() -> None:
    # Near-pure dephasing at p = 0.15 is above the CSS code's threshold for Z errors but below
    # XZZX's, so decoded XZZX should fail clearly less often over both bases.
    shots = 20_000
    failures = {}
    for code in ("css", "xzzx"):
        failures[code] = 0
        for basis in ("X", "Z"):
            circuit = biased_memory_circuit(code, basis, 5, 0.15, 100)
            matching = pymatching.Matching.from_detector_error_model(
                circuit.detector_error_model(decompose_errors=True)
            )
            detectors, observables = circuit.compile_detector_sampler(seed=1).sample(
                shots, separate_observables=True
            )
            predicted = matching.decode_batch(detectors)
            failures[code] += int(np.count_nonzero(predicted[:, 0] != observables[:, 0]))
    assert failures["xzzx"] < 0.5 * failures["css"], failures
