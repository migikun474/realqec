"""Phase 3 (SI1000 part): surface-code benchmarks under SI1000 noise, UF vs PyMatching.

SI1000 comes from `realqec.si1000` (Gidney, Newman, Fowler and Broughton, Quantum 5, 605
(2021), Table 2), added to Stim's noiseless rotated surface-code Z memory. CX is converted to
H·CZ·H. d in {3, 5, 7, 9}, rounds = d.

1. Main sweep: 10 log-spaced p from 1e-4 to 1e-2 (the plan's grid), max_shots 1e7,
   max_errors 1000.
2. Threshold: a dense grid (P_ZOOM) chosen after a range-finding run, max_errors 20,000. Each
   neighbouring pair's crossing is interpolated in ln p, with a 1000-resample bootstrap, as in
   scripts/surface_threshold.py. The d = 7/9 crossing is the estimate.

Writes:
    results/surface_si1000_ler.csv           sinter statistics, main sweep
    results/surface_si1000_threshold_sweep.csv
    results/surface_si1000_thresholds.csv    one row per (decoder, distance pair)
    results/surface_si1000_meta.json
    figures/surface_si1000.png               per-round error (left), near threshold (right)

Run from the repository root: python scripts/surface_si1000.py
"""

import csv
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

from realqec.analysis import bootstrap_crossing, per_round_error_rate  # noqa: E402
from realqec.sim import surface_si1000_circuit  # noqa: E402
from realqec.sinter_adapter import sinter_decoders  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
LER_CSV = ROOT / "results" / "surface_si1000_ler.csv"
SWEEP_CSV = ROOT / "results" / "surface_si1000_threshold_sweep.csv"
THRESHOLDS_CSV = ROOT / "results" / "surface_si1000_thresholds.csv"
META_JSON = ROOT / "results" / "surface_si1000_meta.json"
FIGURE = ROOT / "figures" / "surface_si1000.png"

DISTANCES = (3, 5, 7, 9)
PAIRS = ((3, 5), (5, 7), (7, 9))
DECODERS = ("pymatching", "uf")
LABELS = {"pymatching": "MWPM", "uf": "UF"}
P_MAIN = np.geomspace(1e-4, 1e-2, 10).tolist()
# Chosen after a range-finding run (d = 3 and 9 crossed between p = 0.006 and 0.008).
P_ZOOM = np.geomspace(0.004, 0.010, 11).tolist()
MAIN_LIMITS = {"max_shots": 10_000_000, "max_errors": 1_000}
ZOOM_LIMITS = {"max_shots": 2_000_000, "max_errors": 20_000}
BOOTSTRAP_RESAMPLES = 1000
BOOTSTRAP_SEED = 20270101


def collect(p_values: list[float], limits: dict, workers: int) -> list[sinter.TaskStats]:
    tasks = [
        sinter.Task(
            circuit=surface_si1000_circuit(d, p),
            json_metadata={"code": "surface", "noise": "si1000", "d": d, "rounds": d, "p": p},
        )
        for d in DISTANCES
        for p in p_values
    ]
    return sinter.collect(
        num_workers=workers,
        tasks=tasks,
        decoders=list(DECODERS),
        custom_decoders=sinter_decoders(),
        print_progress=True,
        **limits,
    )


def counts(stats: list[sinter.TaskStats], decoder: str, d: int) -> tuple[np.ndarray, np.ndarray]:
    by_p = {
        s.json_metadata["p"]: s for s in stats if s.decoder == decoder and s.json_metadata["d"] == d
    }
    return (
        np.array([by_p[p].errors for p in P_ZOOM]),
        np.array([by_p[p].shots for p in P_ZOOM]),
    )


def thresholds(stats: list[sinter.TaskStats]) -> list[dict]:
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    rows = []
    for decoder in DECODERS:
        for small, large in PAIRS:
            e_s, n_s = counts(stats, decoder, small)
            e_l, n_l = counts(stats, decoder, large)
            point, low, high, misses = bootstrap_crossing(
                np.log(P_ZOOM), (e_s, n_s, small), (e_l, n_l, large), BOOTSTRAP_RESAMPLES, rng
            )
            rows.append(
                {
                    "decoder": decoder,
                    "d_small": small,
                    "d_large": large,
                    "crossing_p": "" if point is None else point,
                    "ci95_low": low,
                    "ci95_high": high,
                    "bootstrap_no_crossing": misses,
                }
            )
    return rows


def write(main: list, zoom: list, rows: list[dict], workers: int) -> None:
    LER_CSV.parent.mkdir(exist_ok=True)
    LER_CSV.write_text(sinter.CSV_HEADER + "\n" + "".join(f"{s}\n" for s in main))
    SWEEP_CSV.write_text(sinter.CSV_HEADER + "\n" + "".join(f"{s}\n" for s in zoom))
    with THRESHOLDS_CSV.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    meta = {
        "script": "scripts/surface_si1000.py",
        "command": "python scripts/surface_si1000.py",
        "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "method": (__doc__ or "").split("Writes:")[0].strip(),
        "noise": "SI1000 (realqec.si1000): CZ(p), AnyClifford1(p/10), InitZ(2p), MZ(5p), "
        "Idle(p/10), ResonatorIdle(2p); Gidney, Newman, Fowler, Broughton, Quantum 5, 605 (2021)",
        "distances": list(DISTANCES),
        "rounds": "equal to distance",
        "p_main": P_MAIN,
        "p_zoom": P_ZOOM,
        "main_limits": MAIN_LIMITS,
        "zoom_limits": ZOOM_LIMITS,
        "workers": workers,
        "sampling_seed": None,
        "sampling_seed_note": "sinter.collect takes no seed; reruns agree statistically.",
        "bootstrap": {"resamples": BOOTSTRAP_RESAMPLES, "seed": BOOTSTRAP_SEED},
        "python": platform.python_version(),
        "packages": {
            pkg: version(pkg) for pkg in ("realqec", "stim", "sinter", "pymatching", "numpy")
        },
    }
    META_JSON.write_text(json.dumps(meta, indent=2) + "\n")


def per_round(stat: sinter.TaskStats) -> float:
    if stat.errors == 0:
        return float("nan")
    return float(per_round_error_rate(stat.errors, stat.shots, stat.json_metadata["rounds"]))


def plot(main: list, zoom: list, rows: list[dict]) -> None:
    fig, (left, right) = plt.subplots(1, 2, figsize=(13, 5))
    colors = dict(zip(DISTANCES, plt.rcParams["axes.prop_cycle"].by_key()["color"], strict=False))
    styles = {"pymatching": ("o", "-"), "uf": ("x", "--")}
    for ax, stats in ((left, main), (right, zoom)):
        for decoder in DECODERS:
            marker, line = styles[decoder]
            for d in DISTANCES:
                pts = sorted(
                    (s for s in stats if s.decoder == decoder and s.json_metadata["d"] == d),
                    key=lambda s: s.json_metadata["p"],
                )
                ax.plot(
                    [s.json_metadata["p"] for s in pts],
                    [per_round(s) for s in pts],
                    marker=marker,
                    linestyle=line,
                    color=colors[d],
                    label=f"d = {d}, {LABELS[decoder]}",
                )
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("SI1000 strength p")
        ax.grid(which="both", alpha=0.3)
    left.set_ylabel("logical error per round")
    left.set_title("Main sweep (points with 0 errors omitted)")
    estimate = {r["decoder"]: r for r in rows if r["d_large"] == 9}
    right.set_title(
        "Near threshold: d = 7/9 crossing "
        + ", ".join(
            f"{LABELS[k]} {v['crossing_p']:.4f}" if v["crossing_p"] != "" else f"{LABELS[k]} none"
            for k, v in estimate.items()
        )
    )
    left.legend(fontsize=7, ncol=2)
    fig.suptitle("Rotated surface code under SI1000 noise, rounds = d")
    fig.tight_layout()
    FIGURE.parent.mkdir(exist_ok=True)
    fig.savefig(FIGURE, dpi=150)


def main() -> None:
    workers = os.cpu_count() or 1
    main_stats = collect(P_MAIN, MAIN_LIMITS, workers)
    zoom_stats = collect(P_ZOOM, ZOOM_LIMITS, workers)
    rows = thresholds(zoom_stats)
    write(main_stats, zoom_stats, rows, workers)
    plot(main_stats, zoom_stats, rows)
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
