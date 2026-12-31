"""Stretch phase S2: XZZX vs CSS rotated surface code under Z-biased noise, eta in {1, 10, 100}.

Noise: biased Pauli errors on data qubits before a single round, with perfect gates and
measurements (code capacity; see realqec.biased for the XZZX construction). For each code, bias,
distance and p, both an X-basis and a Z-basis memory are run. A shot fails the code if its basis
observable is mispredicted, and the combined failure rate is 1 - (1 - P_X)(1 - P_Z), treating the
two experiments as independent.

Thresholds are the d = 7/9 crossing of the combined rate, interpolated in ln p, with a 1000-sample
bootstrap that redraws each basis's count from Binomial(shots, errors / shots).

Writes:
    results/biased_xzzx.csv          sinter statistics per (code, basis, eta, d, p, decoder)
    results/biased_xzzx_thresholds.csv
    results/biased_xzzx_meta.json
    figures/biased_xzzx.png

Run from the repository root: python scripts/biased_xzzx.py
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
from matplotlib.ticker import NullFormatter  # noqa: E402

from realqec.analysis import crossing_point  # noqa: E402
from realqec.biased import biased_memory_circuit  # noqa: E402
from realqec.sinter_adapter import sinter_decoders  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
STATS_CSV = ROOT / "results" / "biased_xzzx.csv"
THRESHOLDS_CSV = ROOT / "results" / "biased_xzzx_thresholds.csv"
META_JSON = ROOT / "results" / "biased_xzzx_meta.json"
FIGURE = ROOT / "figures" / "biased_xzzx.png"

CODES = ("css", "xzzx")
BASES = ("X", "Z")
ETAS = (1, 10, 100)
DISTANCES = (3, 5, 7, 9)
# Up to 0.49: XZZX at eta = 100 crosses near 0.43, and every edge stays below p = 0.5.
P_VALUES = np.geomspace(0.03, 0.49, 14).tolist()
XTICKS = [0.03, 0.05, 0.1, 0.2, 0.3, 0.45]
DECODERS = ("pymatching", "uf")
LIMITS = {"max_shots": 2_000_000, "max_errors": 20_000}
BOOTSTRAP_RESAMPLES = 1000
BOOTSTRAP_SEED = 20270102


def tasks() -> list[sinter.Task]:
    return [
        sinter.Task(
            circuit=biased_memory_circuit(code, basis, d, p, eta),
            json_metadata={"code": code, "basis": basis, "eta": eta, "d": d, "p": p, "rounds": 1},
        )
        for code in CODES
        for basis in BASES
        for eta in ETAS
        for d in DISTANCES
        for p in P_VALUES
    ]


def counts(stats, decoder: str, code: str, eta: int, d: int, basis: str):
    by_p = {
        s.json_metadata["p"]: s
        for s in stats
        if s.decoder == decoder
        and s.json_metadata["code"] == code
        and s.json_metadata["eta"] == eta
        and s.json_metadata["d"] == d
        and s.json_metadata["basis"] == basis
    }
    return (
        np.array([by_p[p].errors for p in P_VALUES], dtype=float),
        np.array([by_p[p].shots for p in P_VALUES], dtype=float),
    )


def combined(ex, nx, ez, nz) -> np.ndarray:
    return 1 - (1 - ex / nx) * (1 - ez / nz)


def thresholds(stats) -> list[dict]:
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    log_p = np.log(P_VALUES)
    rows = []
    for decoder in DECODERS:
        for code in CODES:
            for eta in ETAS:
                small = [counts(stats, decoder, code, eta, 7, b) for b in BASES]
                large = [counts(stats, decoder, code, eta, 9, b) for b in BASES]
                point = crossing_point(
                    log_p, combined(*small[0], *small[1]), combined(*large[0], *large[1])
                )
                found = []
                for _ in range(BOOTSTRAP_RESAMPLES):
                    draw = lambda c: [(rng.binomial(n.astype(int), e / n), n) for e, n in c]  # noqa: E731
                    s, lg = draw(small), draw(large)
                    c = crossing_point(log_p, combined(*s[0], *s[1]), combined(*lg[0], *lg[1]))
                    if c is not None:
                        found.append(c)
                low, high = np.percentile(found, [2.5, 97.5]) if found else (np.nan, np.nan)
                rows.append(
                    {
                        "decoder": decoder,
                        "code": code,
                        "eta": eta,
                        "d_small": 7,
                        "d_large": 9,
                        "crossing_p": "" if point is None else point,
                        "ci95_low": float(low),
                        "ci95_high": float(high),
                        "bootstrap_no_crossing": BOOTSTRAP_RESAMPLES - len(found),
                    }
                )
    return rows


def write(stats, rows, workers: int) -> None:
    STATS_CSV.parent.mkdir(exist_ok=True)
    STATS_CSV.write_text(sinter.CSV_HEADER + "\n" + "".join(f"{s}\n" for s in stats))
    with THRESHOLDS_CSV.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    META_JSON.write_text(
        json.dumps(
            {
                "script": "scripts/biased_xzzx.py",
                "command": "python scripts/biased_xzzx.py",
                "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
                "method": (__doc__ or "").split("Writes:")[0].strip(),
                "noise": "PAULI_CHANNEL_1(p/(2(eta+1)), p/(2(eta+1)), p*eta/(eta+1)) on data "
                "qubits before the round; X and Z swapped on the XZZX Hadamard sublattice",
                "etas": list(ETAS),
                "distances": list(DISTANCES),
                "rounds": 1,
                "p_values": P_VALUES,
                "limits": LIMITS,
                "workers": workers,
                "sampling_seed": None,
                "sampling_seed_note": "sinter.collect takes no seed; reruns agree statistically.",
                "bootstrap": {"resamples": BOOTSTRAP_RESAMPLES, "seed": BOOTSTRAP_SEED},
                "python": platform.python_version(),
                "packages": {
                    pkg: version(pkg)
                    for pkg in ("realqec", "stim", "sinter", "pymatching", "numpy")
                },
            },
            indent=2,
        )
        + "\n"
    )


def plot(stats, rows) -> None:
    fig, axes = plt.subplots(1, len(ETAS), figsize=(15, 4.8), sharey=True)
    colors = dict(zip(DISTANCES, plt.rcParams["axes.prop_cycle"].by_key()["color"], strict=False))
    styles = {"css": ("o", "-", "CSS"), "xzzx": ("s", "--", "XZZX")}
    for ax, eta in zip(axes, ETAS, strict=True):
        for code, (marker, line, label) in styles.items():
            for d in DISTANCES:
                (ex, nx), (ez, nz) = (counts(stats, "pymatching", code, eta, d, b) for b in BASES)
                rate = combined(ex, nx, ez, nz)
                rate[rate == 0] = np.nan
                ax.plot(
                    P_VALUES,
                    rate,
                    marker=marker,
                    linestyle=line,
                    color=colors[d],
                    ms=4,
                    label=f"{label}, d = {d}",
                )
            (row,) = [
                r
                for r in rows
                if r["decoder"] == "pymatching" and r["code"] == code and r["eta"] == eta
            ]
            if row["crossing_p"] != "":
                ax.axvline(row["crossing_p"], color="black", ls=line, lw=0.8)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xticks(XTICKS, labels=[f"{x:g}" for x in XTICKS])
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_title(f"η = {eta}")
        ax.set_xlabel("total data-qubit error rate p")
        ax.grid(which="both", alpha=0.3)
    axes[0].set_ylabel("combined logical failure (X or Z memory)")
    axes[0].legend(fontsize=7, ncol=2)
    fig.suptitle(
        "CSS vs XZZX surface code under Z-biased code-capacity noise, decoded with PyMatching "
        "(vertical lines: d = 7/9 crossings)"
    )
    fig.tight_layout()
    FIGURE.parent.mkdir(exist_ok=True)
    fig.savefig(FIGURE, dpi=150)


def main() -> None:
    workers = os.cpu_count() or 1
    stats = sinter.collect(
        num_workers=workers,
        tasks=tasks(),
        decoders=list(DECODERS),
        custom_decoders=sinter_decoders(),
        print_progress=True,
        **LIMITS,
    )
    rows = thresholds(stats)
    write(stats, rows, workers)
    plot(stats, rows)
    for r in rows:
        print(
            f"{r['decoder']:<10} {r['code']:<5} eta={r['eta']:<4} crossing {r['crossing_p']!s:<22} "
            f"[{r['ci95_low']:.4f}, {r['ci95_high']:.4f}]"
        )


if __name__ == "__main__":
    main()
