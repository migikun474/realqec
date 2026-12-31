"""Phase 4 baseline: PyMatching on Google's 2023 surface-code data, with the dataset's own DEM.

For every surface-code experiment:
1. Decode all shots with PyMatching configured from `circuit_detector_error_model.dem`. That is
   how the dataset's own `obs_flips_predicted_by_pymatching.01` was made (README).
2. Compare with that provided file, shot by shot. A McNemar z-score (`paired_difference_z`)
   says whether the two error counts differ by more than statistical error (|z| < 2 is within
   it).
3. Fit the logical error per round eps for each (distance, patch, basis) series of round counts,
   by maximum likelihood on P_L(r) = 1/2 (1 - (1 - 2 eps)^r), for our PyMatching and for each
   provided decoder. The 95% intervals come from 1000 bootstrap resamples over shots, with a
   fixed seed.

The repetition-code experiment is left out (agreed with Sai): it has no series of round counts.

Writes:
    results/google_baseline_experiments.csv   one row per experiment
    results/google_eps.csv                    one row per (series, decoder)
    results/google_baseline_meta.json         method, seeds, versions, command
    figures/google_logical_error_vs_rounds.png

Run from the repository root (after scripts/download_google_2023.py):
    python scripts/google_baseline.py [--data data/google_qec3v5_experiment_data]
"""

import argparse
import csv
import json
import os
import platform
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from datetime import UTC, datetime
from importlib.metadata import version
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pymatching  # noqa: E402

from realqec.analysis import (  # noqa: E402
    bootstrap_error_per_round,
    fit_error_per_round,
    logical_error_after_rounds,
    paired_difference_z,
)
from realqec.datasets import PREDICTION_FILES, list_experiments, load_experiment  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_DATA = ROOT / "data" / "google_qec3v5_experiment_data"
EXPERIMENTS_CSV = ROOT / "results" / "google_baseline_experiments.csv"
EPS_CSV = ROOT / "results" / "google_eps.csv"
META_JSON = ROOT / "results" / "google_baseline_meta.json"
FIGURE = ROOT / "figures" / "google_logical_error_vs_rounds.png"

BOOTSTRAP_RESAMPLES = 1000
BOOTSTRAP_SEED = 20261231
OURS = "pymatching_ours"
DECODERS = [OURS, *(f"{name}_provided" for name in PREDICTION_FILES)]


def decode_experiment(path: Path) -> dict:
    """Decode one experiment with PyMatching and compare against the provided predictions."""
    experiment = load_experiment(path)
    matching = pymatching.Matching.from_detector_error_model(experiment.dems["circuit"])
    ours = matching.decode_batch(experiment.detection_events, bit_packed_shots=True)[:, 0] == 1
    actual = experiment.obs_flips
    provided = experiment.predictions["pymatching"]
    row = {
        "experiment": path.name,
        "distance": experiment.key.distance,
        "basis": experiment.key.basis,
        "center_row": experiment.key.center[0],
        "center_col": experiment.key.center[1],
        "rounds": experiment.key.rounds,
        "shots": experiment.shots,
        f"{OURS}_errors": int(np.count_nonzero(ours != actual)),
        "shots_where_ours_and_provided_pymatching_differ": int(np.count_nonzero(ours != provided)),
        "mcnemar_z_ours_vs_provided": paired_difference_z(ours != actual, provided != actual),
    }
    for name in PREDICTION_FILES:
        prediction = experiment.predictions.get(name)
        row[f"{name}_provided_errors"] = (
            int(np.count_nonzero(prediction != actual)) if prediction is not None else ""
        )
    return row


def series_key(row: dict) -> tuple:
    return row["distance"], (row["center_row"], row["center_col"]), row["basis"]


def fit_series(rows: list[dict], rng: np.random.Generator) -> list[dict]:
    groups = defaultdict(list)
    for row in rows:
        groups[series_key(row)].append(row)
    fits = []
    for (distance, center, basis), members in sorted(groups.items()):
        members.sort(key=lambda r: r["rounds"])
        rounds = np.array([r["rounds"] for r in members])
        shots = np.array([r["shots"] for r in members])
        for decoder in DECODERS:
            errors = np.array([r[f"{decoder}_errors"] for r in members])
            low, high = bootstrap_error_per_round(rounds, errors, shots, BOOTSTRAP_RESAMPLES, rng)
            fits.append(
                {
                    "distance": distance,
                    "center_row": center[0],
                    "center_col": center[1],
                    "basis": basis,
                    "decoder": decoder,
                    "experiments": len(members),
                    "rounds": " ".join(str(r) for r in rounds),
                    "eps": fit_error_per_round(rounds, errors, shots),
                    "ci95_low": low,
                    "ci95_high": high,
                }
            )
    return fits


def write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(exist_ok=True)
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_meta(data: Path, workers: int) -> None:
    meta = {
        "script": "scripts/google_baseline.py",
        "command": "python scripts/google_baseline.py",
        "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "dataset": "Zenodo 6804040, google_qec3v5_experiment_data.zip "
        "(MD5 a7fd8b481c3087090093106382dc217d)",
        "data_path": str(data.relative_to(ROOT)) if data.is_relative_to(ROOT) else str(data),
        "experiments": "the 130 surface-code folders (repetition code left out)",
        "decoder": "pymatching.Matching.from_detector_error_model(circuit_detector_error_model.dem)"
        ", all shots",
        "comparison": "McNemar z = (only_ours_wrong - only_provided_wrong) / sqrt(sum); "
        "|z| < 2 is within statistical error",
        "fit": "maximum likelihood of P_L(r) = 1/2 (1 - (1 - 2 eps)^r) over each series' "
        "round counts, binomial counts",
        "bootstrap": {
            "resamples": BOOTSTRAP_RESAMPLES,
            "seed": BOOTSTRAP_SEED,
            "method": "per experiment, error count redrawn from Binomial(shots, errors/shots), "
            "which equals resampling shots with replacement",
        },
        "workers": workers,
        "python": platform.python_version(),
        "packages": {
            pkg: version(pkg) for pkg in ("realqec", "stim", "pymatching", "numpy", "scipy")
        },
    }
    META_JSON.write_text(json.dumps(meta, indent=2) + "\n")


def plot(rows: list[dict], fits: list[dict]) -> None:
    patches = sorted({(r["distance"], (r["center_row"], r["center_col"])) for r in rows})
    fig, axes = plt.subplots(2, len(patches), figsize=(4 * len(patches), 7), sharey=True)
    styles = {
        OURS: ("o", "PyMatching (ours)"),
        "tensor_network_contraction_provided": ("s", "tensor network (provided)"),
    }
    for col, (distance, center) in enumerate(patches):
        for row_index, basis in enumerate(("X", "Z")):
            ax = axes[row_index, col]
            members = sorted(
                (r for r in rows if series_key(r) == (distance, center, basis)),
                key=lambda r: r["rounds"],
            )
            rounds = np.array([r["rounds"] for r in members])
            shots = np.array([r["shots"] for r in members])
            for (decoder, (marker, label)), color in zip(styles.items(), ("C0", "C3"), strict=True):
                errors = np.array([r[f"{decoder}_errors"] for r in members])
                (fit,) = [
                    f
                    for f in fits
                    if f["decoder"] == decoder
                    and (f["distance"], (f["center_row"], f["center_col"]), f["basis"])
                    == (distance, center, basis)
                ]
                ax.plot(
                    rounds,
                    errors / shots,
                    marker,
                    color=color,
                    ms=4,
                    label=f"{label}: ε = {fit['eps']:.4f}",
                )
                smooth = np.linspace(1, rounds.max(), 100)
                ax.plot(
                    smooth, logical_error_after_rounds(fit["eps"], smooth), "-", color=color, lw=1
                )
            ax.set_title(f"d = {distance}, centre {center}, basis {basis}", fontsize=9)
            ax.set_xlabel("rounds")
            ax.grid(alpha=0.3)
            ax.legend(fontsize=7, loc="lower right")
        axes[0, col].set_ylim(0, 0.55)
    axes[0, 0].set_ylabel("logical error probability P_L")
    axes[1, 0].set_ylabel("logical error probability P_L")
    fig.suptitle("Google 2023 surface-code data: P_L vs rounds, with fits of ½(1 − (1 − 2ε)^r)")
    fig.tight_layout()
    FIGURE.parent.mkdir(exist_ok=True)
    fig.savefig(FIGURE, dpi=150)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--data", type=Path, default=DEFAULT_DATA)
    data = parser.parse_args().data.resolve()
    paths = list_experiments(data, code="surface_code")
    workers = os.cpu_count() or 1
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = list(pool.map(decode_experiment, paths))
    fits = fit_series(rows, np.random.default_rng(BOOTSTRAP_SEED))
    write_csv(EXPERIMENTS_CSV, rows)
    write_csv(EPS_CSV, fits)
    write_meta(data, workers)
    plot(rows, fits)

    z = np.array([r["mcnemar_z_ours_vs_provided"] for r in rows])
    differ = sum(r["shots_where_ours_and_provided_pymatching_differ"] for r in rows)
    total = sum(r["shots"] for r in rows)
    print(f"{len(rows)} experiments, {total:,} shots")
    print(f"ours vs provided PyMatching predictions differ on {differ:,} shots")
    print(
        f"experiments with |z| >= 2: {int(np.sum(np.abs(z) >= 2))}; max |z| = {np.abs(z).max():.2f}"
    )
    for f in fits:
        if f["decoder"] in (OURS, "pymatching_provided"):
            print(
                f"d={f['distance']} centre=({f['center_row']},{f['center_col']}) {f['basis']} "
                f"{f['decoder']:<20} eps = {f['eps']:.5f} "
                f"[{f['ci95_low']:.5f}, {f['ci95_high']:.5f}]"
            )


if __name__ == "__main__":
    main()
