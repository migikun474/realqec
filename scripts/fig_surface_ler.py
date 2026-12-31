"""Phase 3 figure: logical error per round under uniform circuit-level noise, UF vs PyMatching.

Codes: Stim's rotated surface-code Z memory and, for comparison, the repetition code, with
d in {3, 5, 7, 9} and rounds = d. Noise: every generator noise argument set to p, for 10
log-spaced p from 1e-4 to 1e-2.

Writes:
    results/surface_ler.csv         sinter statistics, one row per (code, d, p, decoder)
    results/surface_ler_meta.json   shot limits, package versions, command
    figures/surface_ler.png         per-round logical error rate (top), UF/MWPM ratio (bottom)

Run from the repository root: python scripts/fig_surface_ler.py
"""

import json
import os
import platform
from datetime import UTC, datetime
from importlib.metadata import version
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import sinter  # noqa: E402

from realqec.sim import repetition_memory_circuit, surface_memory_circuit  # noqa: E402
from realqec.sinter_adapter import sinter_decoders  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RESULTS_CSV = ROOT / "results" / "surface_ler.csv"
RESULTS_META = ROOT / "results" / "surface_ler_meta.json"
FIGURE = ROOT / "figures" / "surface_ler.png"

CODES = ("surface", "repetition")
DISTANCES = (3, 5, 7, 9)
P_VALUES = np.geomspace(1e-4, 1e-2, 10).tolist()
DECODERS = ("pymatching", "uf")
MAX_SHOTS = 10_000_000
MAX_ERRORS = 1_000
# A UF/MWPM ratio is only plotted where PyMatching made at least this many errors.
MIN_ERRORS_FOR_RATIO = 10
TITLES = {
    "surface": "Rotated surface code (Z memory)",
    "repetition": "Repetition code",
}
DECODER_STYLE = {"pymatching": ("o", "-", "MWPM"), "uf": ("x", "--", "UF")}


def circuit(code: str, d: int, p: float):
    if code == "surface":
        return surface_memory_circuit(d, p)
    return repetition_memory_circuit(d, p, "circuit_level")


def make_tasks() -> list[sinter.Task]:
    return [
        sinter.Task(
            circuit=circuit(code, d, p),
            json_metadata={"code": code, "d": d, "rounds": d, "p": p, "noise": "circuit_level"},
        )
        for code in CODES
        for d in DISTANCES
        for p in P_VALUES
    ]


def per_round(stat: sinter.TaskStats) -> float:
    """Logical error per round, from the per-shot rate over `rounds` rounds."""
    if stat.errors == 0:
        return float("nan")
    return sinter.shot_error_rate_to_piece_error_rate(
        stat.errors / stat.shots, pieces=stat.json_metadata["rounds"]
    )


def write_results(stats: list[sinter.TaskStats], num_workers: int) -> None:
    RESULTS_CSV.parent.mkdir(exist_ok=True)
    RESULTS_CSV.write_text(sinter.CSV_HEADER + "\n" + "".join(f"{s}\n" for s in stats))
    meta = {
        "script": "scripts/fig_surface_ler.py",
        "command": "python scripts/fig_surface_ler.py",
        "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "codes": {
            "surface": "stim surface_code:rotated_memory_z",
            "repetition": "stim repetition_code:memory",
        },
        "noise": "circuit_level: after_clifford_depolarization, before_round_data_depolarization, "
        "before_measure_flip_probability and after_reset_flip_probability all equal to p",
        "distances": list(DISTANCES),
        "rounds": "equal to distance",
        "p_values": P_VALUES,
        "decoders": {"pymatching": "sinter built-in", "uf": "realqec.sinter_adapter"},
        "per_round_rate": "sinter.shot_error_rate_to_piece_error_rate(errors/shots, rounds)",
        "max_shots": MAX_SHOTS,
        "max_errors": MAX_ERRORS,
        "num_workers": num_workers,
        "seed": None,
        "seed_note": "sinter.collect takes no seed; each worker draws fresh entropy, so reruns "
        "agree statistically but not shot for shot.",
        "python": platform.python_version(),
        "packages": {
            pkg: version(pkg) for pkg in ("realqec", "stim", "sinter", "pymatching", "numpy")
        },
    }
    RESULTS_META.write_text(json.dumps(meta, indent=2) + "\n")


def plot(stats: list[sinter.TaskStats]) -> None:
    fig, axes = plt.subplots(2, len(CODES), figsize=(13, 8), sharex=True, height_ratios=[3, 1.4])
    colors = dict(zip(DISTANCES, plt.rcParams["axes.prop_cycle"].by_key()["color"], strict=False))
    for col, code in enumerate(CODES):
        top, bottom = axes[0, col], axes[1, col]
        for d in DISTANCES:
            by_decoder = {}
            for decoder in DECODERS:
                pts = sorted(
                    (
                        s
                        for s in stats
                        if s.json_metadata["code"] == code
                        and s.json_metadata["d"] == d
                        and s.decoder == decoder
                    ),
                    key=lambda s: s.json_metadata["p"],
                )
                by_decoder[decoder] = pts
                marker, line, label = DECODER_STYLE[decoder]
                top.plot(
                    [s.json_metadata["p"] for s in pts],
                    [per_round(s) for s in pts],
                    marker=marker,
                    linestyle=line,
                    color=colors[d],
                    label=f"d = {d}, {label}",
                )
            ratio = [
                per_round(u) / per_round(m) if m.errors >= MIN_ERRORS_FOR_RATIO else float("nan")
                for u, m in zip(by_decoder["uf"], by_decoder["pymatching"], strict=True)
            ]
            bottom.plot(
                [s.json_metadata["p"] for s in by_decoder["uf"]], ratio, "o-", color=colors[d]
            )
        top.set_xscale("log")
        top.set_yscale("log")
        top.set_title(TITLES[code])
        top.set_ylabel("logical error per round")
        top.grid(which="major", alpha=0.4)
        top.legend(fontsize=7, ncol=2)
        bottom.axhline(1, color="black", lw=0.8)
        bottom.set_ylabel("UF / MWPM (per round)")
        bottom.set_xlabel("physical error rate p")
        bottom.grid(alpha=0.4)
    fig.suptitle(
        "Uniform circuit-level noise, rounds = d "
        f"(ratio shown where MWPM has ≥ {MIN_ERRORS_FOR_RATIO} errors; "
        f"points with 0 errors in {MAX_SHOTS:,} shots are omitted)"
    )
    fig.tight_layout()
    FIGURE.parent.mkdir(exist_ok=True)
    fig.savefig(FIGURE, dpi=150)


def main() -> None:
    num_workers = os.cpu_count() or 1
    stats = sinter.collect(
        num_workers=num_workers,
        tasks=make_tasks(),
        decoders=list(DECODERS),
        custom_decoders=sinter_decoders(),
        max_shots=MAX_SHOTS,
        max_errors=MAX_ERRORS,
        print_progress=True,
    )
    write_results(stats, num_workers)
    plot(stats)
    print(f"wrote {RESULTS_CSV}, {RESULTS_META} and {FIGURE}")


if __name__ == "__main__":
    main()
