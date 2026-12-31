"""Phase 2 figure: Union-Find vs PyMatching (MWPM) on the Phase 1 repetition-code circuits.

Both decoders see exactly the same seeded shots. Writes:
    results/rep_uf_vs_mwpm.csv          p sweep: one row per (noise, d, p)
    results/rep_uf_vs_mwpm_p001.csv     the p = 0.01 comparison, with more shots
    results/rep_uf_vs_mwpm_meta.json    shots, seeds, package versions, command
    figures/rep_uf_vs_mwpm.png          logical error rates (top) and UF/MWPM ratio (bottom)

Run from the repository root: python scripts/fig_rep_uf_vs_mwpm.py
"""

import csv
import json
import platform
from datetime import UTC, datetime
from importlib.metadata import version
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.ticker import NullFormatter  # noqa: E402

from realqec.analysis import count_logical_errors  # noqa: E402
from realqec.sim import NOISE_MODELS, NoiseModel, repetition_memory_circuit  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
SWEEP_CSV = ROOT / "results" / "rep_uf_vs_mwpm.csv"
P001_CSV = ROOT / "results" / "rep_uf_vs_mwpm_p001.csv"
META_JSON = ROOT / "results" / "rep_uf_vs_mwpm_meta.json"
FIGURE = ROOT / "figures" / "rep_uf_vs_mwpm.png"

DISTANCES = (3, 5, 7, 9)
SWEEP_SHOTS = 100_000
P001_SHOTS = 1_000_000
# Task i of the sweep uses seed SWEEP_SEED + i; task i of the p = 0.01 table uses P001_SEED + i.
SWEEP_SEED = 2_000_000
P001_SEED = 1_000_000
# A ratio is only plotted where PyMatching made at least this many errors.
MIN_ERRORS_FOR_RATIO = 10
# The same p ranges as scripts/fig_rep_threshold.py.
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
    "code_capacity": "Code capacity",
    "phenomenological": "Phenomenological",
    "circuit_level": "Circuit level",
}
FIELDS = ["noise", "d", "rounds", "p", "shots", "seed", "uf_errors", "mwpm_errors"]


def run(points: list[tuple[NoiseModel, int, float]], shots: int, seed0: int) -> list[dict]:
    """Decode every (noise, d, p) point on `shots` seeded shots with both decoders."""
    rows = []
    for i, (noise, d, p) in enumerate(points):
        counts = count_logical_errors(repetition_memory_circuit(d, p, noise), shots, seed0 + i)
        rows.append(
            {
                "noise": noise,
                "d": d,
                "rounds": d,
                "p": p,
                "shots": shots,
                "seed": seed0 + i,
                "uf_errors": counts.uf_errors,
                "mwpm_errors": counts.mwpm_errors,
            }
        )
    return rows


def write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(exist_ok=True)
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)


def write_meta() -> None:
    meta = {
        "script": "scripts/fig_rep_uf_vs_mwpm.py",
        "command": "python scripts/fig_rep_uf_vs_mwpm.py",
        "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "decoders": {
            "uf": "realqec.UFDecoder.from_dem (weights round(1000 ln((1-p)/p)))",
            "mwpm": "pymatching.Matching.from_detector_error_model",
        },
        "sampler": "stim compile_detector_sampler(seed=seed); both decoders see the same shots",
        "distances": list(DISTANCES),
        "rounds": "equal to distance",
        "sweep": {"p_values": P_VALUES, "shots": SWEEP_SHOTS, "seeds": f"{SWEEP_SEED} + i"},
        "p001": {"p": 0.01, "shots": P001_SHOTS, "seeds": f"{P001_SEED} + i"},
        "python": platform.python_version(),
        "packages": {
            pkg: version(pkg) for pkg in ("realqec", "stim", "pymatching", "numpy", "matplotlib")
        },
    }
    META_JSON.write_text(json.dumps(meta, indent=2) + "\n")


def rate(errors: int, shots: int) -> float:
    """Error rate, or NaN for zero errors so it is left off a log-scale plot."""
    return errors / shots if errors else float("nan")


def plot(rows: list[dict]) -> None:
    fig, axes = plt.subplots(
        2, len(NOISE_MODELS), figsize=(15, 8), sharex="col", height_ratios=[3, 1.4]
    )
    colors = dict(zip(DISTANCES, plt.rcParams["axes.prop_cycle"].by_key()["color"], strict=False))
    for col, noise in enumerate(NOISE_MODELS):
        top, bottom = axes[0, col], axes[1, col]
        for d in DISTANCES:
            pts = [r for r in rows if r["noise"] == noise and r["d"] == d]
            ps = [r["p"] for r in pts]
            top.plot(
                ps,
                [rate(r["mwpm_errors"], r["shots"]) for r in pts],
                "o-",
                color=colors[d],
                label=f"d = {d}, MWPM",
            )
            top.plot(
                ps,
                [rate(r["uf_errors"], r["shots"]) for r in pts],
                "x--",
                color=colors[d],
                label=f"d = {d}, UF",
            )
            ratio = [
                r["uf_errors"] / r["mwpm_errors"]
                if r["mwpm_errors"] >= MIN_ERRORS_FOR_RATIO
                else float("nan")
                for r in pts
            ]
            bottom.plot(ps, ratio, "o-", color=colors[d], label=f"d = {d}")
        top.set_xscale("log")
        top.set_yscale("log")
        top.set_title(TITLES[noise])
        top.set_ylabel("logical error rate (per shot, rounds = d)")
        top.grid(which="major", alpha=0.4)
        top.legend(fontsize=7, ncol=2)
        bottom.axhline(1, color="black", lw=0.8)
        bottom.set_ylabel("UF / MWPM errors")
        bottom.set_xlabel("physical error rate p")
        bottom.set_xticks(XTICKS[noise], labels=[f"{x:g}" for x in XTICKS[noise]])
        bottom.xaxis.set_minor_formatter(NullFormatter())
        bottom.grid(alpha=0.4)
    fig.suptitle(
        f"Repetition code: Union-Find vs PyMatching on the same {SWEEP_SHOTS:,} shots per point "
        f"(ratio shown where MWPM has ≥ {MIN_ERRORS_FOR_RATIO} errors)"
    )
    fig.tight_layout()
    FIGURE.parent.mkdir(exist_ok=True)
    fig.savefig(FIGURE, dpi=150)


def print_p001_table(rows: list[dict]) -> None:
    print(f"p = 0.01, {P001_SHOTS:,} shots per circuit")
    print(f"{'noise':<17} {'d':>2} {'UF':>7} {'MWPM':>7} {'UF/MWPM':>8}")
    for r in rows:
        ratio = f"{r['uf_errors'] / r['mwpm_errors']:.3f}" if r["mwpm_errors"] else "n/a"
        print(f"{r['noise']:<17} {r['d']:>2} {r['uf_errors']:>7} {r['mwpm_errors']:>7} {ratio:>8}")


def main() -> None:
    sweep_points = [(n, d, p) for n in NOISE_MODELS for d in DISTANCES for p in P_VALUES[n]]
    sweep = run(sweep_points, SWEEP_SHOTS, SWEEP_SEED)
    write_csv(SWEEP_CSV, sweep)

    p001 = run([(n, d, 0.01) for n in NOISE_MODELS for d in DISTANCES], P001_SHOTS, P001_SEED)
    write_csv(P001_CSV, p001)

    write_meta()
    plot(sweep)
    print_p001_table(p001)


if __name__ == "__main__":
    main()
