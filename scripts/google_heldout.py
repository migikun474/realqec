"""Phase 5: held-out comparison of edge weights on Google's 2023 surface-code data.

Decoders, as in IMPLEMENTATION_PLAN.md Phase 5, plus the two pij rows Sai asked for:

    1  uf_uniform        UF, every edge p = UNIFORM_P (only equality matters)
    2  pm_uniform        PyMatching, uniform
    3  pm_si1000         PyMatching, SI1000 (realqec.si1000) on the dataset's circuit_ideal.stim,
                         at the p whose expected detection fraction matches the training half,
                         held out like our weights (fit on A to decode B, and the reverse)
    4  pm_noise_model    PyMatching, the dataset's circuit_detector_error_model.dem
    5  uf_learned        UF, our p_ij weights (realqec.pij), held out
    6  pm_learned        PyMatching, our p_ij weights, held out
    7  pm_google_pij     PyMatching, the dataset's pij DEMs, held out as Google intended
    8  uf_google_pij     UF, the dataset's pij DEMs, held out as Google intended

Held-out rule: shots that estimated a set of weights are never decoded with those weights.

- **Our weights:** each experiment's shots are split at random into halves A and B, with seed
  [SPLIT_SEED, experiment index]. Weights are estimated on A to decode B, and on B to decode A.
  The error counts of the two halves are added, so the rate is the mean of the two halves.
- **Google's weights:** `pij_from_even_for_odd.dem` decodes the odd-index shots and
  `pij_from_odd_for_even.dem` the even ones, as the README recommends.

The edge set and observable masks are always those of the circuit DEM; only the probabilities
change. Then eps per (distance, patch, basis) series is fitted as in Phase 4: maximum
likelihood, with a 1000-resample bootstrap.

Writes:
    results/google_heldout_experiments.csv   errors per experiment and decoder, clip counts
    results/google_heldout_eps.csv           eps per series and decoder, 95% intervals
    results/google_edge_weights.csv          one experiment's edges: noise model vs learned
    results/google_heldout_meta.json         method, seeds, versions, command
    figures/google_heldout_eps.png           eps by decoder and distance
    figures/google_edge_weights.png          learned vs noise-model p, most-different edges

Run from the repository root: python scripts/google_heldout.py [--data PATH]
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
from realqec.datasets import list_experiments, load_experiment  # noqa: E402
from realqec.dem_graph import Edge, MatchingGraph, dem_to_matching_graph, graph_to_dem  # noqa: E402
from realqec.pij import P_MAX, P_MIN, estimate_edge_probabilities  # noqa: E402
from realqec.si1000 import add_si1000_noise, fit_si1000_strength  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_DATA = ROOT / "data" / "google_qec3v5_experiment_data"
EXPERIMENTS_CSV = ROOT / "results" / "google_heldout_experiments.csv"
EPS_CSV = ROOT / "results" / "google_heldout_eps.csv"
EDGES_CSV = ROOT / "results" / "google_edge_weights.csv"
META_JSON = ROOT / "results" / "google_heldout_meta.json"
EPS_FIGURE = ROOT / "figures" / "google_heldout_eps.png"
EDGES_FIGURE = ROOT / "figures" / "google_edge_weights.png"

UNIFORM_P = 0.01
SPLIT_SEED = 50_000
BOOTSTRAP_RESAMPLES = 1000
BOOTSTRAP_SEED = 20261231
EDGE_EXAMPLE = "surface_code_bZ_d5_r25_center_5_5"
MOST_DIFFERENT = 20
DECODERS = [
    "uf_uniform",
    "pm_uniform",
    "pm_si1000",
    "pm_noise_model",
    "uf_learned",
    "pm_learned",
    "pm_google_pij",
    "uf_google_pij",
]
LABELS = {
    "uf_uniform": "UF, uniform",
    "pm_uniform": "MWPM, uniform",
    "pm_si1000": "MWPM, SI1000 at fitted p",
    "pm_noise_model": "MWPM, dataset noise-model DEM",
    "uf_learned": "UF, our p_ij",
    "pm_learned": "MWPM, our p_ij",
    "pm_google_pij": "MWPM, Google pij DEM",
    "uf_google_pij": "UF, Google pij DEM",
}


def errors_with(
    decode, dem: stim.DetectorErrorModel, packed: np.ndarray, actual: np.ndarray
) -> int:
    """Logical errors made decoding `packed` with a decoder built from `dem`."""
    if decode == "uf":
        predicted = UFDecoder.from_dem(dem).decode_batch(np.ascontiguousarray(packed)) & 1
    else:
        matching = pymatching.Matching.from_detector_error_model(dem)
        predicted = matching.decode_batch(packed, bit_packed_shots=True)[:, 0]
    return int(np.count_nonzero(predicted.astype(bool) != actual))


def uniform_graph(reference: MatchingGraph) -> MatchingGraph:
    edges = [Edge(e.u, e.v, UNIFORM_P, e.obs_mask) for e in reference.edges]
    return MatchingGraph(reference.num_detectors, edges)


def evaluate(args: tuple[int, Path]) -> dict:
    index, path = args
    experiment = load_experiment(path)
    packed, actual = experiment.detection_events, experiment.obs_flips
    reference = dem_to_matching_graph(experiment.dems["circuit"])
    uniform = graph_to_dem(uniform_graph(reference))

    order = np.random.default_rng([SPLIT_SEED, index]).permutation(experiment.shots)
    half_a, half_b = (
        np.sort(order[: experiment.shots // 2]),
        np.sort(order[experiment.shots // 2 :]),
    )
    learned_a, clip_a = estimate_edge_probabilities(reference, packed[half_a])
    learned_b, clip_b = estimate_edge_probabilities(reference, packed[half_b])
    dem_a, dem_b = graph_to_dem(learned_a), graph_to_dem(learned_b)

    odd, even = np.arange(1, experiment.shots, 2), np.arange(0, experiment.shots, 2)
    google_for_odd = experiment.dems["pij_from_even_for_odd"]
    google_for_even = experiment.dems["pij_from_odd_for_even"]

    row = {
        "experiment": path.name,
        "distance": experiment.key.distance,
        "basis": experiment.key.basis,
        "center_row": experiment.key.center[0],
        "center_col": experiment.key.center[1],
        "rounds": experiment.key.rounds,
        "shots": experiment.shots,
        "uf_uniform_errors": errors_with("uf", uniform, packed, actual),
        "pm_uniform_errors": errors_with("pm", uniform, packed, actual),
        "pm_noise_model_errors": errors_with("pm", experiment.dems["circuit"], packed, actual),
    }
    for name, decode in (("uf_learned", "uf"), ("pm_learned", "pm")):
        on_b = errors_with(decode, dem_a, packed[half_b], actual[half_b])
        on_a = errors_with(decode, dem_b, packed[half_a], actual[half_a])
        row[f"{name}_errors"] = on_a + on_b
        row[f"{name}_errors_on_a"] = on_a
        row[f"{name}_errors_on_b"] = on_b
    for name, decode in (("pm_google_pij", "pm"), ("uf_google_pij", "uf")):
        row[f"{name}_errors"] = errors_with(
            decode, google_for_odd, packed[odd], actual[odd]
        ) + errors_with(decode, google_for_even, packed[even], actual[even])
    # Row 3: SI1000 at the p that matches each training half's mean detection fraction.
    detections = np.unpackbits(packed, axis=1, count=experiment.num_detectors, bitorder="little")
    p_a = fit_si1000_strength(experiment.circuit_ideal, float(detections[half_a].mean()))
    p_b = fit_si1000_strength(experiment.circuit_ideal, float(detections[half_b].mean()))
    dem_si_a = add_si1000_noise(experiment.circuit_ideal, p_a).detector_error_model(
        decompose_errors=True
    )
    dem_si_b = add_si1000_noise(experiment.circuit_ideal, p_b).detector_error_model(
        decompose_errors=True
    )
    on_b = errors_with("pm", dem_si_a, packed[half_b], actual[half_b])
    on_a = errors_with("pm", dem_si_b, packed[half_a], actual[half_a])
    row["pm_si1000_errors"] = on_a + on_b
    row["pm_si1000_errors_on_a"] = on_a
    row["pm_si1000_errors_on_b"] = on_b
    row["si1000_p_fit_on_a"] = p_a
    row["si1000_p_fit_on_b"] = p_b
    row["edges"] = len(reference.edges)
    for label, clip in (("a", clip_a), ("b", clip_b)):
        row[f"clipped_low_{label}"] = clip.low
        row[f"clipped_high_{label}"] = clip.high
        row[f"no_real_solution_{label}"] = clip.no_real_solution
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
                    "eps": fit_error_per_round(rounds, errors, shots),
                    "ci95_low": low,
                    "ci95_high": high,
                }
            )
    return fits


def edge_comparison(data: Path) -> list[dict]:
    """Noise-model p, our p_ij from the even shots, and Google's pij from the same even shots."""
    experiment = load_experiment(data / EDGE_EXAMPLE)
    reference = dem_to_matching_graph(experiment.dems["circuit"])
    ours, _ = estimate_edge_probabilities(reference, experiment.detection_events[0::2])
    google = {
        (e.u, e.v): e.p
        for e in dem_to_matching_graph(experiment.dems["pij_from_even_for_odd"]).edges
    }
    rows = []
    for ref, learned in zip(reference.edges, ours.edges, strict=True):
        rows.append(
            {
                "u": ref.u,
                "v": ref.v,
                "boundary_edge": ref.v == reference.boundary,
                "p_noise_model": ref.p,
                "p_ours_even_shots": learned.p,
                "p_google_pij_even_shots": google.get((ref.u, ref.v), ""),
                "clipped": learned.p in (P_MIN, P_MAX),
                "log10_ratio_ours_vs_noise_model": float(np.log10(learned.p / ref.p)),
            }
        )
    rows.sort(key=lambda r: -abs(r["log10_ratio_ours_vs_noise_model"]))
    return rows


def write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(exist_ok=True)
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_meta(data: Path, workers: int, rows: list[dict]) -> None:
    clipped = sum(r[f"clipped_{k}_{h}"] for r in rows for k in ("low", "high") for h in "ab")
    estimated = sum(2 * r["edges"] for r in rows)
    meta = {
        "script": "scripts/google_heldout.py",
        "command": "python scripts/google_heldout.py",
        "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "method": (__doc__ or "").split("Writes:")[0].strip(),
        "data_path": str(data.relative_to(ROOT)) if data.is_relative_to(ROOT) else str(data),
        "experiments": len(rows),
        "uniform_p": UNIFORM_P,
        "split_seed": f"numpy default_rng([{SPLIT_SEED}, experiment index in sorted order])",
        "clip_range": [P_MIN, P_MAX],
        "clipped_edge_estimates": clipped,
        "edge_estimates": estimated,
        "bootstrap": {"resamples": BOOTSTRAP_RESAMPLES, "seed": BOOTSTRAP_SEED},
        "bootstrap_note": "resamples shots of the decoded data only; the uncertainty from "
        "estimating the weights is not included",
        "edge_example": EDGE_EXAMPLE,
        "drift_check": "not run: the dataset has no timestamps or batch labels, and the README "
        "does not say shot order is chronological",
        "workers": workers,
        "python": platform.python_version(),
        "packages": {
            pkg: version(pkg) for pkg in ("realqec", "stim", "pymatching", "numpy", "scipy")
        },
    }
    META_JSON.write_text(json.dumps(meta, indent=2) + "\n")


def plot_eps(fits: list[dict]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
    for ax, distance in zip(axes, (3, 5), strict=True):
        series = sorted(
            {
                (f["center_row"], f["center_col"], f["basis"])
                for f in fits
                if f["distance"] == distance
            }
        )
        offsets = np.linspace(-0.3, 0.3, len(series)) if len(series) > 1 else [0.0]
        for (row, col, basis), offset in zip(series, offsets, strict=True):
            points = [
                next(
                    f
                    for f in fits
                    if (f["distance"], f["center_row"], f["center_col"], f["basis"], f["decoder"])
                    == (distance, row, col, basis, decoder)
                )
                for decoder in DECODERS
            ]
            x = np.arange(len(DECODERS)) + offset
            y = np.array([p["eps"] for p in points])
            err = np.array(
                [
                    [p["eps"] - p["ci95_low"] for p in points],
                    [p["ci95_high"] - p["eps"] for p in points],
                ]
            )
            ax.errorbar(
                x,
                y,
                yerr=err,
                fmt="o" if basis == "Z" else "s",
                ms=4,
                capsize=2,
                label=f"centre ({row},{col}), {basis}",
            )
        ax.set_xticks(range(len(DECODERS)), [LABELS[d] for d in DECODERS], rotation=35, ha="right")
        ax.set_title(f"d = {distance}")
        ax.grid(axis="y", alpha=0.3)
        ax.legend(fontsize=7)
    axes[0].set_ylabel("logical error per round ε (95% bootstrap interval)")
    fig.suptitle("Google 2023 data: ε by decoder and weights (learned weights held out)")
    fig.tight_layout()
    EPS_FIGURE.parent.mkdir(exist_ok=True)
    fig.savefig(EPS_FIGURE, dpi=150)


def plot_edges(edges: list[dict]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.2))
    noise = np.array([e["p_noise_model"] for e in edges])
    ours = np.array([e["p_ours_even_shots"] for e in edges])
    google = np.array([e["p_google_pij_even_shots"] for e in edges], dtype=float)
    clipped = np.array([e["clipped"] for e in edges])
    top = np.zeros(len(edges), dtype=bool)
    top[[i for i, e in enumerate(edges) if not e["clipped"]][:MOST_DIFFERENT]] = True
    for ax, other, name in (
        (axes[0], noise, "noise-model p"),
        (axes[1], google, "Google pij p (same even shots)"),
    ):
        ax.scatter(
            other[~top & ~clipped], ours[~top & ~clipped], s=4, alpha=0.4, color="C0", label="edges"
        )
        ax.scatter(
            other[clipped],
            ours[clipped],
            s=8,
            marker="v",
            color="grey",
            label=f"clipped ({clipped.sum()})",
        )
        ax.scatter(
            other[top],
            ours[top],
            s=18,
            color="C3",
            label=f"{MOST_DIFFERENT} most different from noise model",
        )
        lims = [min(other.min(), ours.min()) / 2, max(other.max(), ours.max()) * 2]
        ax.plot(lims, lims, color="black", lw=0.8)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel(name)
        ax.set_ylabel("our p_ij (even shots)")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
    fig.suptitle(f"Edge probabilities, {EDGE_EXAMPLE} ({len(edges)} edges)")
    fig.tight_layout()
    fig.savefig(EDGES_FIGURE, dpi=150)


def main() -> None:
    parser = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    parser.add_argument("--data", type=Path, default=DEFAULT_DATA)
    data = parser.parse_args().data.resolve()
    paths = list_experiments(data, code="surface_code")
    workers = os.cpu_count() or 1
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = list(pool.map(evaluate, enumerate(paths)))
    fits = fit_series(rows, np.random.default_rng(BOOTSTRAP_SEED))
    edges = edge_comparison(data)
    write_csv(EXPERIMENTS_CSV, rows)
    write_csv(EPS_CSV, fits)
    write_csv(EDGES_CSV, edges)
    write_meta(data, workers, rows)
    plot_eps(fits)
    plot_edges(edges)

    for distance in (3, 5):
        print(f"d = {distance}: mean eps over series")
        for decoder in DECODERS:
            eps = [f["eps"] for f in fits if f["distance"] == distance and f["decoder"] == decoder]
            print(f"  {LABELS[decoder]:<32} {np.mean(eps):.5f}")
    clipped = sum(r[f"clipped_{k}_{h}"] for r in rows for k in ("low", "high") for h in "ab")
    print(f"clipped edge estimates: {clipped} of {sum(2 * r['edges'] for r in rows)}")


if __name__ == "__main__":
    main()
