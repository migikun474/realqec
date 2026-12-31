"""Stim circuits for repetition-code memory experiments at three levels of noise realism."""

from typing import Literal, get_args

import stim

from realqec.si1000 import add_si1000_noise

NoiseModel = Literal["code_capacity", "phenomenological", "circuit_level"]
NOISE_MODELS: tuple[NoiseModel, ...] = get_args(NoiseModel)


def noise_arguments(noise: NoiseModel, p: float) -> dict[str, float]:
    """Map a noise model name to Stim generator noise arguments, all at strength `p`.

    - code_capacity: depolarizing errors on data qubits at the start of each round only.
    - phenomenological: code_capacity plus a flip of every measurement result.
    - circuit_level: every noise argument the generator offers (gates, resets, measurements,
      idle data qubits).
    """
    if noise == "code_capacity":
        return {"before_round_data_depolarization": p}
    if noise == "phenomenological":
        return {
            "before_round_data_depolarization": p,
            "before_measure_flip_probability": p,
        }
    if noise == "circuit_level":
        return {
            "after_clifford_depolarization": p,
            "before_round_data_depolarization": p,
            "before_measure_flip_probability": p,
            "after_reset_flip_probability": p,
        }
    raise ValueError(f"unknown noise model {noise!r}; expected one of {NOISE_MODELS}")


def surface_memory_circuit(distance: int, p: float, rounds: int | None = None) -> stim.Circuit:
    """Generate a rotated surface-code Z-memory circuit with uniform circuit-level noise `p`.

    `rounds` defaults to `distance`.
    """
    return stim.Circuit.generated(
        "surface_code:rotated_memory_z",
        distance=distance,
        rounds=distance if rounds is None else rounds,
        **noise_arguments("circuit_level", p),
    )


def repetition_memory_circuit(
    distance: int, p: float, noise: NoiseModel, rounds: int | None = None
) -> stim.Circuit:
    """Generate a repetition-code memory circuit; `rounds` defaults to `distance`."""
    return stim.Circuit.generated(
        "repetition_code:memory",
        distance=distance,
        rounds=distance if rounds is None else rounds,
        **noise_arguments(noise, p),
    )


def surface_si1000_circuit(distance: int, p: float, rounds: int | None = None) -> stim.Circuit:
    """Rotated surface-code Z memory with SI1000 noise of strength `p` (`realqec.si1000`)."""
    return add_si1000_noise(surface_memory_circuit(distance, 0.0, rounds), p)
