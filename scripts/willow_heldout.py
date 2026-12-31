"""Stretch phase S1: Union-Find and PyMatching on Google's Willow data, with learned weights.

Data: the 105-qubit d = 3/5/7 XZZX surface-code archive of Zenodo 13273331 (see
docs/willow_notes.md). 14 patches x 2 bases x 15 round counts (1-250), 50,000 shots each.

Rows decoded here, on the device's own shots:

    pm_si1000      PyMatching, Google's SI1000 prior (DEM of circuit_noisy_si1000.stim), all shots
    uf_si1000      Union-Find, the same prior
    pm_learned     PyMatching, our p_ij weights on the SI1000 graph, held out
    uf_learned     Union-Find, our p_ij weights, held out
    pm_rl_prior    PyMatching with Google's RL-optimised prior (the
                   correlated_matching_decoder_with_rl_optimized_prior pathway's DEM). Google
                   optimised it on 13-cycle calibration data, which may include this archive's
                   r13 shots, so this row is NOT guaranteed held out at r = 13.

Rows read from the dataset (Google's decoders): every decoding pathway's provided predictions.

Held-out rule for our weights: each experiment's shots are split at random into halves A and B
(seed [SPLIT_SEED, experiment index]). Weights learned on A decode B and vice versa, and the
errors are added.

eps is fitted per (patch, basis) series over the 15 round counts, by maximum likelihood of
P_L(r) = 1/2 (1 - (1 - 2 eps)^r), with a 1000-resample bootstrap (as in Phase 4). Lambda, the
error-suppression factor, is the mean eps over the d = 3 patches divided by the mean over the
d = 5 patches (Lambda_3/5), and likewise for d = 5 over d = 7 (Lambda_5/7).

Writes:
    results/willow_experiments.csv    errors per experiment and decoder, clip counts
    results/willow_eps.csv            eps per series and decoder, 95% intervals
    results/willow_lambda.csv         mean eps per distance and Lambda, per decoder
    results/willow_meta.json
    figures/willow_eps.png

Run from the repository root (after scripts/download_willow.py):
    python scripts/willow_heldout.py [--data PATH]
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
import stim  # noqa: E402

from realqec import UFDecoder  # noqa: E402
from realqec.analysis import bootstrap_error_per_round, fit_error_per_round  # noqa: E402
from realqec.datasets import (  # noqa: E402
    list_willow_experiments,
    load_willow_experiment,
    parse_willow_path,
)
from realqec.dem_graph import dem_to_matching_graph, graph_to_dem  # noqa: E402
from realqec.pij import estimate_edge_probabilities  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_DATA = (
    ROOT / "data" / "google_105Q_surface_code_d3_d5_d7" / "google_105Q_surface_code_d3_d5_d7"
)
EXPERIMENTS_CSV = ROOT / "results" / "willow_experiments.csv"
EPS_CSV = ROOT / "results" / "willow_eps.csv"
LAMBDA_CSV = ROOT / "results" / "willow_lambda.csv"
META_JSON = ROOT / "results" / "willow_meta.json"
FIGURE = ROOT / "figures" / "willow_eps.png"

SPLIT_SEED = 13_273_331
BOOTSTRAP_RESAMPLES = 1000
BOOTSTRAP_SEED = 20270103
RL_PATHWAY = "correlated_matching_decoder_with_rl_optimized_prior"
OURS = ["uf_si1000", "pm_si1000", "pm_rl_prior", "uf_learned", "pm_learned"]
PROVIDED = {
    "correlated_matching_decoder_with_si1000_prior": "Google corr. matching, SI1000",
    "correlated_matching_decoder_with_rl_optimized_prior": "Google corr. matching, RL prior",
    "harmony_decoder_with_si1000_prior": "Google Harmony, SI1000",
    "harmony_decoder_with_rl_optimized_prior": "Google Harmony, RL prior",
    "libra_decoder_with_rl_optimized_prior": "Google Libra, RL prior",
}
LABELS = {
    "uf_si1000": "UF, SI1000 prior",
    "pm_si1000": "MWPM, SI1000 prior",
    "pm_rl_prior": "MWPM, Google RL prior*",
    "uf_learned": "UF, our p_ij",
    "pm_learned": "MWPM, our p_ij",
    **PROVIDED,
}


def errors_with(
    kind: str, dem: stim.DetectorErrorModel, packed: np.ndarray, actual: np.ndarray
) -> int:
    if kind == "uf":
        predicted = UFDecoder.from_dem(dem).decode_batch(np.ascontiguousarray(packed)) & 1
    else:
        matching = pymatching.Matching.from_detector_error_model(dem)
        predicted = matching.decode_batch(packed, bit_packed_shots=True)[:, 0]
    return int(np.count_nonzero(predicted.astype(bool) != actual))


def evaluate(args: tuple[int, Path]) -> dict:
    index, path = args
    experiment = load_willow_experiment(path, with_dems=False)
    rl_prior = stim.DetectorErrorModel(
        (path / "decoding_results" / RL_PATHWAY / "error_model.dem").read_text()
    )
    packed, actual = experiment.detection_events, experiment.obs_flips
    si1000 = experiment.circuit_noisy.detector_error_model(decompose_errors=True)
    reference = dem_to_matching_graph(si1000)

    order = np.random.default_rng([SPLIT_SEED, index]).permutation(experiment.shots)
    half_a = np.sort(order[: experiment.shots // 2])
    half_b = np.sort(order[experiment.shots // 2 :])
    learned_a, clip_a = estimate_edge_probabilities(reference, packed[half_a])
    learned_b, clip_b = estimate_edge_probabilities(reference, packed[half_b])
    dem_a, dem_b = graph_to_dem(learned_a), graph_to_dem(learned_b)

    key = experiment.key
    row = {
        "experiment": str(path.relative_to(path.parents[2])),
        "distance": key.distance,
        "basis": key.basis,
        "center_row": key.center[0],
        "center_col": key.center[1],
        "rounds": key.rounds,
        "shots": experiment.shots,
        "detectors": experiment.num_detectors,
        "uf_si1000_errors": errors_with("uf", si1000, packed, actual),
        "pm_si1000_errors": errors_with("pm", si1000, packed, actual),
        "pm_rl_prior_errors": errors_with("pm", rl_prior, packed, actual),
    }
    for name, kind in (("uf_learned", "uf"), ("pm_learned", "pm")):
        on_b = errors_with(kind, dem_a, packed[half_b], actual[half_b])
        on_a = errors_with(kind, dem_b, packed[half_a], actual[half_a])
        row[f"{name}_errors"] = on_a + on_b
    for pathway in PROVIDED:
        predicted = experiment.predictions.get(pathway)
        row[f"{pathway}_errors"] = (
            "" if predicted is None else int(np.count_nonzero(predicted != actual))
        )
    row["edges"] = len(reference.edges)
    row["clipped_a"] = clip_a.total
    row["clipped_b"] = clip_b.total
    return row


def decoders_present(rows: list[dict]) -> list[str]:
    """Our rows plus every provided pathway that has predictions in all experiments."""
    provided = [p for p in PROVIDED if all(r[f"{p}_errors"] != "" for r in rows)]
    return OURS + provided


def fit_series(rows: list[dict], decoders: list[str], rng: np.random.Generator) -> list[dict]:
    groups = defaultdict(list)
    for row in rows:
        groups[(row["distance"], (row["center_row"], row["center_col"]), row["basis"])].append(row)
    fits = []
    for (distance, center, basis), members in sorted(groups.items()):
        members.sort(key=lambda r: r["rounds"])
        rounds = np.array([r["rounds"] for r in members])
        shots = np.array([r["shots"] for r in members])
        for decoder in decoders:
            errors = np.array([r[f"{decoder}_errors"] for r in members])
            low, high = bootstrap_error_per_round(rounds, errors, shots, BOOTSTRAP_RESAMPLES, rng)
            fits.append(
                {
                    "distance": distance,
                    "center_row": center[0],
                    "center_col": center[1],
                    "basis": basis,
                    "decoder": decoder,
                    "eps": fit_error_per_round(rounds, errors, shots),
                    "ci95_low": low,
                    "ci95_high": high,
                }
            )
    return fits


def lambdas(fits: list[dict], decoders: list[str]) -> list[dict]:
    rows = []
    for decoder in decoders:
        mean = {
            d: float(
                np.mean([f["eps"] for f in fits if f["decoder"] == decoder and f["distance"] == d])
            )
            for d in (3, 5, 7)
        }
        rows.append(
            {
                "decoder": decoder,
                "mean_eps_d3": mean[3],
                "mean_eps_d5": mean[5],
                "mean_eps_d7": mean[7],
                "lambda_3_5": mean[3] / mean[5],
                "lambda_5_7": mean[5] / mean[7],
            }
        )
    return rows


def write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(exist_ok=True)
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def plot(fits: list[dict], decoders: list[str]) -> None:
    fig, ax = plt.subplots(figsize=(13, 5.5))
    offsets = {3: -0.25, 5: 0.0, 7: 0.25}
    colors = {3: "C0", 5: "C1", 7: "C3"}
    for d in (3, 5, 7):
        for i, decoder in enumerate(decoders):
            values = [f["eps"] for f in fits if f["decoder"] == decoder and f["distance"] == d]
            x = np.full(len(values), i + offsets[d])
            ax.scatter(
                x, values, s=10, color=colors[d], alpha=0.6, label=f"d = {d}" if i == 0 else None
            )
            ax.hlines(
                np.mean(values), i + offsets[d] - 0.1, i + offsets[d] + 0.1, color=colors[d], lw=2
            )
    ax.set_xticks(range(len(decoders)), [LABELS[d] for d in decoders], rotation=30, ha="right")
    ax.set_yscale("log")
    ax.set_ylabel("logical error per round ε")
    ax.set_title(
        "Willow (105Q, XZZX surface code): ε by decoder and prior; one point per patch and basis, "
        "bar = mean.\n*The RL prior may have seen the r = 13 data."
    )
    ax.grid(axis="y", which="both", alpha=0.3)
    ax.legend()
    fig.tight_layout()
    FIGURE.parent.mkdir(exist_ok=True)
    fig.savefig(FIGURE, dpi=150)


def main() -> None:
    parser = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    parser.add_argument("--data", type=Path, default=DEFAULT_DATA)
    parser.add_argument(
        "--plot-only", action="store_true", help="redraw the figure from results/willow_eps.csv"
    )
    args = parser.parse_args()
    if args.plot_only:
        fits = list(csv.DictReader(EPS_CSV.open()))
        for f in fits:
            f["distance"], f["eps"] = int(f["distance"]), float(f["eps"])
        plot(fits, list(dict.fromkeys(f["decoder"] for f in fits)))
        return
    data = args.data.resolve()
    paths = list_willow_experiments(data)
    # Half the CPUs: each worker can hold a d = 7, 250-round experiment, and the laptop has
    # 14 GB of memory.
    workers = max(1, (os.cpu_count() or 2) // 2)
    # Largest experiments first, so the slow ones do not finish last on their own.
    size = [parse_willow_path(p).distance ** 2 * parse_willow_path(p).rounds for p in paths]
    order = sorted(range(len(paths)), key=lambda i: -size[i])
    with ProcessPoolExecutor(max_workers=workers) as pool:
        results = dict(zip(order, pool.map(evaluate, [(i, paths[i]) for i in order]), strict=True))
    rows = [results[i] for i in range(len(paths))]
    decoders = decoders_present(rows)
    fits = fit_series(rows, decoders, np.random.default_rng(BOOTSTRAP_SEED))
    lambda_rows = lambdas(fits, decoders)
    write_csv(EXPERIMENTS_CSV, rows)
    write_csv(EPS_CSV, fits)
    write_csv(LAMBDA_CSV, lambda_rows)
    META_JSON.write_text(
        json.dumps(
            {
                "script": "scripts/willow_heldout.py",
                "command": "python scripts/willow_heldout.py",
                "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
                "method": (__doc__ or "").split("Writes:")[0].strip(),
                "dataset": "Zenodo 13273331, google_105Q_surface_code_d3_d5_d7.zip "
                "(MD5 21fa6ad35b395d838ebcdbc92e364a12)",
                "experiments": len(rows),
                "decoders_with_full_coverage": decoders,
                "split_seed": f"numpy default_rng([{SPLIT_SEED}, experiment index])",
                "clipped_edge_estimates": sum(r["clipped_a"] + r["clipped_b"] for r in rows),
                "edge_estimates": sum(2 * r["edges"] for r in rows),
                "bootstrap": {"resamples": BOOTSTRAP_RESAMPLES, "seed": BOOTSTRAP_SEED},
                "workers": workers,
                "python": platform.python_version(),
                "packages": {
                    pkg: version(pkg) for pkg in ("realqec", "stim", "pymatching", "numpy", "scipy")
                },
            },
            indent=2,
        )
        + "\n"
    )
    plot(fits, decoders)
    for r in lambda_rows:
        print(
            f"{LABELS[r['decoder']]:<34} eps d3 {r['mean_eps_d3']:.5f} d5 {r['mean_eps_d5']:.5f} "
            f"d7 {r['mean_eps_d7']:.5f}  Lambda3/5 {r['lambda_3_5']:.2f}  "
            f"Lambda5/7 {r['lambda_5_7']:.2f}"
        )


if __name__ == "__main__":
    main()
