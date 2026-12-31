"""Biased Pauli noise on the CSS and XZZX rotated surface codes (stretch phase S2).

Bias. With total strength p and bias eta = p_Z / (p_X + p_Y), a data qubit suffers
    p_Z = p * eta / (eta + 1),   p_X = p_Y = p / (2 (eta + 1)).
eta = 0.5 is depolarizing; eta -> infinity is pure dephasing.

XZZX from CSS. The XZZX code is the CSS rotated surface code with a Hadamard on every data
qubit of one checkerboard sublattice: each ZZZZ plaquette becomes ZXXZ-type and each XXXX
plaquette XZZX-type. Conjugating by those Hadamards, a Z error on a Hadamard qubit of the
XZZX code is an X error on the same qubit of the CSS code. So "XZZX under Z-biased noise" is
simulated exactly as the CSS circuit with p_X and p_Z swapped on that sublattice. This holds
for data-qubit noise, which is the only noise used here (code capacity: perfect gates and
measurements).

A memory experiment in one basis only sees one kind of logical error, and Z-biased noise
mostly causes the other kind in the CSS code. So both bases are run and combined.
"""

from typing import Literal

import stim

Code = Literal["css", "xzzx"]
Basis = Literal["X", "Z"]
# A probability that marks where Stim's generator puts before-round data noise.
_MARKER = 0.0123456789


def biased_pauli_probabilities(p: float, eta: float) -> tuple[float, float, float]:
    """(p_X, p_Y, p_Z) for total strength p and bias eta = p_Z / (p_X + p_Y)."""
    if not 0 <= p <= 1 or eta <= 0:
        raise ValueError(f"need 0 <= p <= 1 and eta > 0, got p={p}, eta={eta}")
    return p / (2 * (eta + 1)), p / (2 * (eta + 1)), p * eta / (eta + 1)


def hadamard_sublattice(circuit: stim.Circuit, data_qubits: list[int]) -> set[int]:
    """Data qubits whose coordinates (x, y) have (x + y) / 2 odd.

    In Stim's rotated layout every plaquette's four data qubits sit at (x +- 1, y +- 1), so one
    diagonal pair has each parity: the Hadamards hit exactly one diagonal of every plaquette.
    """
    coordinates = circuit.get_final_qubit_coordinates()
    chosen = set()
    for q in data_qubits:
        x, y = (int(round(c)) for c in coordinates[q][:2])
        if (x + y) % 2:
            raise ValueError(f"data qubit {q} at {(x, y)} is not on the expected lattice")
        if (x + y) // 2 % 2:
            chosen.add(q)
    return chosen


def biased_memory_circuit(
    code: Code, basis: Basis, distance: int, p: float, eta: float, rounds: int = 1
) -> stim.Circuit:
    """Rotated surface-code memory with biased data-qubit noise before each round only."""
    template = stim.Circuit.generated(
        f"surface_code:rotated_memory_{basis.lower()}",
        distance=distance,
        rounds=rounds,
        before_round_data_depolarization=_MARKER,
    )
    px, py, pz = biased_pauli_probabilities(p, eta)
    data_qubits = sorted(
        {
            t.value
            for i in template.flattened()
            if i.name == "DEPOLARIZE1" and i.gate_args_copy() == [_MARKER]
            for t in i.targets_copy()
        }
    )
    swapped = hadamard_sublattice(template, data_qubits) if code == "xzzx" else set()
    out = stim.Circuit()
    for instruction in template.flattened():
        if instruction.name == "DEPOLARIZE1" and instruction.gate_args_copy() == [_MARKER]:
            qubits = [t.value for t in instruction.targets_copy()]
            plain = [q for q in qubits if q not in swapped]
            flipped = [q for q in qubits if q in swapped]
            if plain:
                out.append("PAULI_CHANNEL_1", plain, [px, py, pz])
            if flipped:
                out.append("PAULI_CHANNEL_1", flipped, [pz, py, px])
        else:
            out.append(instruction)
    return out
