"""Phase 3 table and figure: surface-code threshold estimates for UF and PyMatching.

Method (also recorded in the metadata JSON):

1. Sample a dense p grid around the crossing (P_ZOOM) for d in {3, 5, 7, 9}, rounds = d,
   uniform circuit-level noise, with both decoders.
2. Convert each point to a logical error per round, eps_d(p).
3. For each pair of neighbouring distances (d, d + 2), find the first pair of neighbouring grid
   points where ln(eps_{d+2} / eps_d) changes sign from negative (bigger code better) to
   non-negative, and interpolate linearly in ln p. That p is the pair's crossing.
4. Uncertainty: a parametric bootstrap. Redraw every point's error count from
   Binomial(shots, errors / shots), recompute the crossing, repeat BOOTSTRAP_RESAMPLES times with
   a fixed seed, and report the 2.5th and 97.5th percentiles.
5. The threshold estimate is the crossing of the largest pair, (7, 9), where finite-size drift
   is smallest. Smaller pairs are reported too, to show the drift.

Writes:
    results/surface_threshold_sweep.csv   sinter statistics for the dense grid
    results/surface_thresholds.csv        one row per (decoder, distance pair)
    results/surface_threshold_meta.json   method, grid, shot limits, seeds, versions
    figures/surface_threshold.png         eps per round vs p near the crossing

Run from the repository root: python scripts/surface_threshold.py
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

from realqec.analysis import crossing_point, per_round_error_rate  # noqa: E402
from realqec.sim import surface_memory_circuit  # noqa: E402
from realqec.sinter_adapter import sinter_decoders  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
SWEEP_CSV = ROOT / "results" / "surface_threshold_sweep.csv"
THRESHOLDS_CSV = ROOT / "results" / "surface_thresholds.csv"
META_JSON = ROOT / "results" / "surface_threshold_meta.json"
FIGURE = ROOT / "figures" / "surface_threshold.png"

DISTANCES = (3, 5, 7, 9)
PAIRS = ((3, 5), (5, 7), (7, 9))
# Chosen after the main sweep (scripts/fig_surface_ler.py) showed the d = 7 and d = 9 curves
# meeting near p = 0.01 for both decoders.
P_ZOOM = np.geomspace(0.006, 0.016, 11).tolist()
DECODERS = ("pymatching", "uf")
LABELS = {"pymatching": "PyMatching (MWPM)", "uf": "Union-Find"}
MAX_SHOTS = 2_000_000
MAX_ERRORS = 20_000
BOOTSTRAP_RESAMPLES = 1000
BOOTSTRAP_SEED = 20261231


def grid(stats: list[sinter.TaskStats], decoder: str, d: int) -> tuple[np.ndarray, np.ndarray]:
    """Errors and shots for one (decoder, d), in P_ZOOM order."""
    by_p = {
        s.json_metadata["p"]: s for s in stats if s.decoder == decoder and s.json_metadata["d"] == d
    }
    points = [by_p[p] for p in P_ZOOM]
    return np.array([s.errors for s in points]), np.array([s.shots for s in points])


def estimate(stats: list[sinter.TaskStats], rng: np.random.Generator) -> list[dict]:
    log_p = np.log(P_ZOOM)
    rows = []
    for decoder in DECODERS:
        counts = {d: grid(stats, decoder, d) for d in DISTANCES}
        for small, large in PAIRS:
            (e_s, n_s), (e_l, n_l) = counts[small], counts[large]
            point = crossing_point(
                log_p, per_round_error_rate(e_s, n_s, small), per_round_error_rate(e_l, n_l, large)
            )
            resampled = []
            for _ in range(BOOTSTRAP_RESAMPLES):
                b_s = rng.binomial(n_s, e_s / n_s)
                b_l = rng.binomial(n_l, e_l / n_l)
                c = crossing_point(
                    log_p,
                    per_round_error_rate(b_s, n_s, small),
                    per_round_error_rate(b_l, n_l, large),
                )
                if c is not None:
                    resampled.append(c)
            low, high = np.percentile(resampled, [2.5, 97.5]) if resampled else (np.nan, np.nan)
            rows.append(
                {
                    "decoder": decoder,
                    "d_small": small,
                    "d_large": large,
                    "crossing_p": point if point is not None else "",
                    "ci95_low": float(low),
                    "ci95_high": float(high),
                    "bootstrap_no_crossing": BOOTSTRAP_RESAMPLES - len(resampled),
                }
            )
    return rows


def write_outputs(stats: list[sinter.TaskStats], rows: list[dict], num_workers: int) -> None:
    SWEEP_CSV.parent.mkdir(exist_ok=True)
    SWEEP_CSV.write_text(sinter.CSV_HEADER + "\n" + "".join(f"{s}\n" for s in stats))
    with THRESHOLDS_CSV.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    meta = {
        "script": "scripts/surface_threshold.py",
        "command": "python scripts/surface_threshold.py",
        "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "method": (__doc__ or "").split("Writes:")[0].strip(),
        "code": "stim surface_code:rotated_memory_z, uniform circuit-level noise p",
        "distances": list(DISTANCES),
        "rounds": "equal to distance",
        "p_zoom": P_ZOOM,
        "max_shots": MAX_SHOTS,
        "max_errors": MAX_ERRORS,
        "num_workers": num_workers,
        "sampling_seed": None,
        "sampling_seed_note": "sinter.collect takes no seed; reruns agree statistically.",
        "bootstrap_resamples": BOOTSTRAP_RESAMPLES,
        "bootstrap_seed": BOOTSTRAP_SEED,
        "python": platform.python_version(),
        "packages": {
            pkg: version(pkg) for pkg in ("realqec", "stim", "sinter", "pymatching", "numpy")
        },
    }
    META_JSON.write_text(json.dumps(meta, indent=2) + "\n")


def plot(stats: list[sinter.TaskStats], rows: list[dict]) -> None:
    fig, axes = plt.subplots(1, len(DECODERS), figsize=(12, 4.8), sharey=True)
    colors = dict(zip(DISTANCES, plt.rcParams["axes.prop_cycle"].by_key()["color"], strict=False))
    for ax, decoder in zip(axes, DECODERS, strict=True):
        for d in DISTANCES:
            errors, shots = grid(stats, decoder, d)
            ax.plot(
                P_ZOOM,
                per_round_error_rate(errors, shots, d),
                "o-",
                color=colors[d],
                label=f"d = {d}",
            )
        (top,) = [r for r in rows if r["decoder"] == decoder and r["d_large"] == 9]
        if top["crossing_p"] != "":
            ax.axvspan(top["ci95_low"], top["ci95_high"], color="grey", alpha=0.2)
            ax.axvline(top["crossing_p"], color="black", lw=0.8, ls="--")
            ax.set_title(f"{LABELS[decoder]}: d = 7/9 cross at p ≈ {top['crossing_p']:.4f}")
        else:
            ax.set_title(f"{LABELS[decoder]}: d = 7/9 do not cross in this range")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("physical error rate p")
        ax.grid(which="both", alpha=0.3)
        ax.legend()
    axes[0].set_ylabel("logical error per round")
    fig.suptitle("Rotated surface code near threshold (shaded: 95% bootstrap interval)")
    fig.tight_layout()
    FIGURE.parent.mkdir(exist_ok=True)
    fig.savefig(FIGURE, dpi=150)


def main() -> None:
    num_workers = os.cpu_count() or 1
    tasks = [
        sinter.Task(
            circuit=surface_memory_circuit(d, p),
            json_metadata={"code": "surface", "d": d, "rounds": d, "p": p},
        )
        for d in DISTANCES
        for p in P_ZOOM
    ]
    stats = sinter.collect(
        num_workers=num_workers,
        tasks=tasks,
        decoders=list(DECODERS),
        custom_decoders=sinter_decoders(),
        max_shots=MAX_SHOTS,
        max_errors=MAX_ERRORS,
        print_progress=True,
    )
    rows = estimate(stats, np.random.default_rng(BOOTSTRAP_SEED))
    write_outputs(stats, rows, num_workers)
    plot(stats, rows)
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
