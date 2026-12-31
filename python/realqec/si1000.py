"""SI1000 noise: the superconducting-inspired model, added to a noiseless Stim circuit.

Source: C. Gidney, M. Newman, A. Fowler and M. Broughton, "A Fault-Tolerant Honeycomb
Memory", Quantum 5, 605 (2021), arXiv:2108.10457. Table 2, SI1000 column, with Table 1's
definitions. Checked against the paper on 2027-01-01. The companion project ftqasm uses the same
rates (its docs/design.md).

| Paper | Meaning (Table 1) | Stim |
|---|---|---|
| CZ(p) | CZ, then 2-qubit depolarizing (AnyClifford2's rule) | CZ, DEPOLARIZE2(p) |
| AnyClifford1 | 1-qubit Clifford, then 1-qubit depolarizing, p/10 | gate, DEPOLARIZE1(p/10) |
| InitZ(2p) | reset to the 0 state, then bit flip | R, X_ERROR(2p) |
| MZ(5p) | bit flip, then Z measurement | X_ERROR(5p), M |
| Idle(p/10) | qubit unused in a time step | DEPOLARIZE1(p/10) |
| ResonatorIdle | qubit not measured or reset while others are, 2p | DEPOLARIZE1(2p) |

Table 1 does not define "CZ(p)" itself. It is read as AnyClifford2 applied to CZ, as ftqasm
does. Noise rules stack (Table 1 caption).

Conventions for turning a circuit into SI1000 time steps:
- A time step is the stretch between two TICKs.
- CZ is the only two-qubit gate. A layer of CX gates becomes three layers: H on the targets,
  CZ, H on the targets. Adjacent H gates are not cancelled, so this costs more time steps
  than a circuit designed for CZ.
- A gate controlled by a sweep bit (`CX sweep[k] q`) is a classically chosen X on q, so q gets
  AnyClifford1 noise and counts as used.
- Only Z-basis reset and measurement exist in SI1000. `MR` is MZ followed by InitZ.
- "Used" qubits are those any operation touches in the layer. Idle and ResonatorIdle apply to
  the qubits that the circuit uses anywhere.
"""

import math

import stim

MAX_P = 0.2  # MZ(5p) must be a probability.
_ANNOTATIONS = {"DETECTOR", "OBSERVABLE_INCLUDE", "QUBIT_COORDS", "SHIFT_COORDS"}
_MEASURE = {"M", "MZ"}
_RESET = {"R", "RZ"}


def _qubits(instruction: stim.CircuitInstruction) -> list[int]:
    return [t.value for t in instruction.targets_copy() if t.is_qubit_target]


def _channel(name: str, p: float, qubits: list[int]) -> stim.Circuit:
    circuit = stim.Circuit()
    if qubits and p > 0:
        circuit.append(name, qubits, p)
    return circuit


def _split_layers(circuit: stim.Circuit) -> list[list[stim.CircuitInstruction]]:
    layers: list[list[stim.CircuitInstruction]] = [[]]
    for instruction in circuit.flattened():
        if instruction.name == "TICK":
            layers.append([])
        else:
            layers[-1].append(instruction)
    return layers


def _expand_cx(layer: list[stim.CircuitInstruction]) -> list[list[stim.CircuitInstruction]]:
    """Rewrite a layer's CX gates as H, CZ, H layers. Sweep-controlled CX is left alone."""
    gates = [i for i in layer if i.name not in _ANNOTATIONS]
    physical_cx = [i for i in gates if i.name in ("CX", "CNOT") and not _sweep_controlled(i)]
    if not physical_cx:
        return [layer]
    if len(physical_cx) != len(gates):
        others = sorted({i.name for i in gates} - {"CX", "CNOT"})
        raise ValueError(f"a layer mixes CX with {others}; SI1000 conversion needs CX alone")
    targets = [t.value for i in physical_cx for t in i.targets_copy()[1::2]]
    pairs = [t for i in physical_cx for t in i.targets_copy()]
    annotations = [i for i in layer if i.name in _ANNOTATIONS]
    return [
        [stim.CircuitInstruction("H", targets)],
        [stim.CircuitInstruction("CZ", pairs)],
        [stim.CircuitInstruction("H", targets), *annotations],
    ]


def _sweep_controlled(instruction: stim.CircuitInstruction) -> bool:
    return any(t.is_sweep_bit_target for t in instruction.targets_copy())


def _noisy_layer(
    layer: list[stim.CircuitInstruction], p: float, all_qubits: list[int]
) -> stim.Circuit:
    out = stim.Circuit()
    used: set[int] = set()
    measured_or_reset: set[int] = set()
    for instruction in layer:
        name = instruction.name
        if name in _ANNOTATIONS:
            out.append(instruction)
            continue
        qubits = _qubits(instruction)
        used.update(qubits)
        if _sweep_controlled(instruction):
            out.append(instruction)
            out += _channel("DEPOLARIZE1", p / 10, qubits)
        elif name in _MEASURE:
            out += _channel("X_ERROR", 5 * p, qubits)
            out.append(instruction)
            measured_or_reset.update(qubits)
        elif name in _RESET:
            out.append(instruction)
            out += _channel("X_ERROR", 2 * p, qubits)
            measured_or_reset.update(qubits)
        elif name in ("MR", "MRZ"):
            out += _channel("X_ERROR", 5 * p, qubits)
            out.append(instruction)
            out += _channel("X_ERROR", 2 * p, qubits)
            measured_or_reset.update(qubits)
        elif name == "CZ":
            out.append(instruction)
            out += _channel("DEPOLARIZE2", p, qubits)
        elif stim.gate_data(name).is_unitary and stim.gate_data(name).is_single_qubit_gate:
            out.append(instruction)
            out += _channel("DEPOLARIZE1", p / 10, qubits)
        else:
            raise ValueError(
                f"{name} is not in the SI1000 gate set (CZ, 1-qubit Cliffords, R, M, MR)"
            )
    out += _channel("DEPOLARIZE1", p / 10, [q for q in all_qubits if q not in used])
    if measured_or_reset:
        out += _channel("DEPOLARIZE1", 2 * p, [q for q in all_qubits if q not in measured_or_reset])
    return out


def add_si1000_noise(circuit: stim.Circuit, p: float) -> stim.Circuit:
    """Return `circuit` (which must be noiseless) with SI1000 noise of strength `p` added.

    REPEAT blocks are flattened. Raises ValueError for noise already present, gates outside the
    SI1000 gate set, or p outside [0, MAX_P].
    """
    if not 0 <= p <= MAX_P:
        raise ValueError(f"SI1000 strength {p} must be between 0 and {MAX_P}")
    noisy = [
        i.name
        for i in circuit.flattened()
        if stim.gate_data(i.name).is_noisy_gate and i.gate_args_copy()
    ]
    if noisy:
        raise ValueError(f"circuit already has noise ({sorted(set(noisy))}); pass a noiseless one")
    layers = [sub for layer in _split_layers(circuit) for sub in _expand_cx(layer)]
    all_qubits = sorted(
        {q for layer in layers for i in layer if i.name not in _ANNOTATIONS for q in _qubits(i)}
    )
    out = stim.Circuit()
    for index, layer in enumerate(layers):
        if index:
            out.append("TICK")
        out += _noisy_layer(layer, p, all_qubits)
    return out


def expected_detection_fraction(dem: stim.DetectorErrorModel) -> float:
    """Mean over detectors of the chance each fires, for independent error mechanisms.

    A detector fires when an odd number of its mechanisms happen:
    P = 1/2 (1 - prod_e (1 - 2 p_e)). Use a DEM built without decomposition, so that each
    mechanism lists its detectors once.
    """
    product = [1.0] * dem.num_detectors
    for instruction in dem.flattened():
        if instruction.type != "error":
            continue
        factor = 1 - 2 * instruction.args_copy()[0]
        flipped: set[int] = set()
        for target in instruction.targets_copy():
            if target.is_relative_detector_id():
                flipped ^= {target.val}
        for detector in flipped:
            product[detector] *= factor
    return sum(0.5 * (1 - x) for x in product) / dem.num_detectors


def fit_si1000_strength(
    circuit: stim.Circuit,
    detection_fraction: float,
    low: float = 1e-4,
    high: float = 0.05,
    iterations: int = 14,
) -> float:
    """The SI1000 strength p at which `circuit` (noiseless) has the given mean detection fraction.

    Bisection in ln p on [low, high]; the fraction grows with p. Returns the bound itself if the
    target lies outside what [low, high] can produce.
    """

    def fraction(p: float) -> float:
        dem = add_si1000_noise(circuit, p).detector_error_model(decompose_errors=False)
        return expected_detection_fraction(dem)

    if detection_fraction <= fraction(low):
        return low
    if detection_fraction >= fraction(high):
        return high
    log_low, log_high = math.log(low), math.log(high)
    for _ in range(iterations):
        middle = 0.5 * (log_low + log_high)
        if fraction(math.exp(middle)) < detection_fraction:
            log_low = middle
        else:
            log_high = middle
    return math.exp(0.5 * (log_low + log_high))
