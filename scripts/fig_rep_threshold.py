"""Phase 1 figure: repetition-code logical error rate vs p, decoded with PyMatching.

Writes:
    results/rep_code_threshold.csv        sinter statistics, one row per (noise, d, p)
    results/rep_code_threshold_meta.json  shot limits, package versions, command
    figures/rep_code_threshold.png        one panel per noise model, one curve per distance

Run from the repository root: python scripts/fig_rep_threshold.py
"""

import json
import os
import platform
import sys
from datetime import UTC, datetime
from importlib.metadata import version
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import sinter  # noqa: E402
from matplotlib.ticker import NullFormatter  # noqa: E402

from realqec.sim import NOISE_MODELS, NoiseModel, repetition_memory_circuit  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RESULTS_CSV = ROOT / "results" / "rep_code_threshold.csv"
RESULTS_META = ROOT / "results" / "rep_code_threshold_meta.json"
FIGURE = ROOT / "figures" / "rep_code_threshold.png"

DISTANCES = (3, 5, 7, 9)
MAX_SHOTS = 1_000_000
MAX_ERRORS = 1_000
# Each noise model gets a range that brackets where its curves meet (or, for code capacity,
# runs up to the largest DEPOLARIZE1 strength that still means anything, 0.75).
P_VALUES: dict[NoiseModel, list[float]] = {
    "code_capacity": np.geomspace(0.02, 0.7, 10).tolist(),
    "phenomenological": np.geomspace(0.02, 0.3, 10).tolist(),
    "circuit_level": np.geomspace(0.01, 0.15, 10).tolist(),
}
XTICKS: dict[NoiseModel, list[float]] = {
    "code_capacity": [0.02, 0.05, 0.1, 0.2, 0.5],
    "phenomenological": [0.02, 0.05, 0.1, 0.2],
    "circuit_level": [0.01, 0.02, 0.05, 0.1],
}
TITLES: dict[NoiseModel, str] = {
    "code_capacity": "Code capacity (data errors)",
    "phenomenological": "Phenomenological (+ measurement errors)",
    "circuit_level": "Circuit level (all noise channels)",
}


def make_tasks() -> list[sinter.Task]:
    """One sinter task per (noise model, distance, p), with rounds = distance."""
    return [
        sinter.Task(
            circuit=repetition_memory_circuit(d, p, noise),
            json_metadata={"noise": noise, "d": d, "rounds": d, "p": p},
        )
        for noise in NOISE_MODELS
        for d in DISTANCES
        for p in P_VALUES[noise]
    ]


def collect(num_workers: int) -> list[sinter.TaskStats]:
    """Sample and decode every task with PyMatching."""
    return sinter.collect(
        num_workers=num_workers,
        tasks=make_tasks(),
        decoders=["pymatching"],
        max_shots=MAX_SHOTS,
        max_errors=MAX_ERRORS,
        print_progress=True,
    )


def write_results(stats: list[sinter.TaskStats], num_workers: int) -> None:
    """Save the statistics as sinter CSV plus a metadata JSON."""
    RESULTS_CSV.parent.mkdir(exist_ok=True)
    RESULTS_CSV.write_text(sinter.CSV_HEADER + "\n" + "".join(f"{s}\n" for s in stats))
    meta = {
        "script": "scripts/fig_rep_threshold.py",
        "command": "python scripts/fig_rep_threshold.py",
        "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "decoder": "pymatching (sinter built-in)",
        "distances": list(DISTANCES),
        "rounds": "equal to distance",
        "p_values": P_VALUES,
        "max_shots": MAX_SHOTS,
        "max_errors": MAX_ERRORS,
        "num_workers": num_workers,
        "seed": None,
        "seed_note": "sinter.collect takes no seed; each worker draws fresh entropy, so reruns "
        "agree statistically but not shot for shot.",
        "python": platform.python_version(),
        "packages": {pkg: version(pkg) for pkg in ("stim", "sinter", "pymatching", "numpy")},
    }
    RESULTS_META.write_text(json.dumps(meta, indent=2) + "\n")


def plot(stats: list[sinter.TaskStats]) -> None:
    """One log-log panel per noise model, logical error rate per shot against p."""
    fig, axes = plt.subplots(1, len(NOISE_MODELS), figsize=(15, 4.5))
    for ax, noise in zip(axes, NOISE_MODELS, strict=True):
        sinter.plot_error_rate(
            ax=ax,
            stats=[s for s in stats if s.json_metadata["noise"] == noise],
            x_func=lambda s: s.json_metadata["p"],
            group_func=lambda s: f"d = {s.json_metadata['d']}",
        )
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xticks(XTICKS[noise], labels=[f"{x:g}" for x in XTICKS[noise]])
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_title(TITLES[noise])
        ax.set_xlabel("physical error rate p")
        ax.set_ylabel("logical error rate (per shot, rounds = d)")
        ax.grid(which="major", alpha=0.4)
        ax.grid(which="minor", alpha=0.1)
        ax.legend()
    fig.suptitle("Repetition-code memory, decoded with PyMatching")
    fig.tight_layout()
    FIGURE.parent.mkdir(exist_ok=True)
    fig.savefig(FIGURE, dpi=150)


def main() -> None:
    num_workers = os.cpu_count() or 1
    stats = collect(num_workers)
    write_results(stats, num_workers)
    plot(stats)
    print(f"wrote {RESULTS_CSV}, {RESULTS_META} and {FIGURE}", file=sys.stderr)


if __name__ == "__main__":
    main()
