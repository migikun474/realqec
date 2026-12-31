"""Phase 3 timing: mean decode time per shot and per round, UF vs PyMatching, single-threaded.

For each (d, p): sample shots first (not timed), build both decoders (not timed), decode
WARMUP_SHOTS shots to warm up, then time `decode_batch` on TIMED_SHOTS fresh shots, REPEATS
times. Both `decode_batch` calls run on the calling thread. Run this on an otherwise idle
machine, and never alongside the sampling scripts.

Writes:
    results/decode_timing.csv        one row per (decoder, d, p, repeat)
    results/decode_timing_meta.json  CPU model, shot counts, seeds, versions, command
    figures/decode_timing.png        time per round vs d

Run from the repository root: python scripts/decode_timing.py
"""

import csv
import json
import platform
import time
from datetime import UTC, datetime
from importlib.metadata import version
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pymatching  # noqa: E402

from realqec import UFDecoder  # noqa: E402
from realqec.sim import surface_memory_circuit  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RESULTS_CSV = ROOT / "results" / "decode_timing.csv"
META_JSON = ROOT / "results" / "decode_timing_meta.json"
FIGURE = ROOT / "figures" / "decode_timing.png"

DISTANCES = (3, 5, 7, 9)
P_VALUES = (0.001, 0.003, 0.01)
WARMUP_SHOTS = 2_000
TIMED_SHOTS = 20_000
REPEATS = 3
# Task i (in DISTANCES x P_VALUES order) samples with seed SEED + i.
SEED = 3_000_000


def cpu_model() -> str:
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or "unknown"


def time_once(decode, shots: np.ndarray) -> float:
    start = time.perf_counter()
    decode(shots)
    return time.perf_counter() - start


def measure(d: int, p: float, seed: int) -> list[dict]:
    circuit = surface_memory_circuit(d, p)
    dem = circuit.detector_error_model(decompose_errors=True)
    shots = circuit.compile_detector_sampler(seed=seed).sample(
        WARMUP_SHOTS + TIMED_SHOTS, bit_packed=True
    )
    warmup, timed = shots[:WARMUP_SHOTS], np.ascontiguousarray(shots[WARMUP_SHOTS:])
    uf = UFDecoder.from_dem(dem)
    matching = pymatching.Matching.from_detector_error_model(dem)
    decoders = {
        "uf": uf.decode_batch,
        "pymatching": lambda s: matching.decode_batch(s, bit_packed_shots=True),
    }
    rows = []
    for name, decode in decoders.items():
        decode(np.ascontiguousarray(warmup))
        for repeat in range(REPEATS):
            seconds = time_once(decode, timed)
            rows.append(
                {
                    "decoder": name,
                    "d": d,
                    "rounds": d,
                    "p": p,
                    "repeat": repeat,
                    "shots": TIMED_SHOTS,
                    "seed": seed,
                    "seconds": seconds,
                    "us_per_shot": 1e6 * seconds / TIMED_SHOTS,
                    "us_per_round": 1e6 * seconds / TIMED_SHOTS / d,
                }
            )
    return rows


def write_outputs(rows: list[dict]) -> None:
    RESULTS_CSV.parent.mkdir(exist_ok=True)
    with RESULTS_CSV.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    meta = {
        "script": "scripts/decode_timing.py",
        "command": "python scripts/decode_timing.py",
        "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "cpu_model": cpu_model(),
        "machine": platform.machine(),
        "os": platform.platform(),
        "threads": "single: both decode_batch calls run on the calling thread",
        "code": "stim surface_code:rotated_memory_z, uniform circuit-level noise p, rounds = d",
        "distances": list(DISTANCES),
        "p_values": list(P_VALUES),
        "warmup_shots": WARMUP_SHOTS,
        "timed_shots": TIMED_SHOTS,
        "repeats": REPEATS,
        "seeds": f"{SEED} + i over (d, p) in order",
        "python": platform.python_version(),
        "packages": {pkg: version(pkg) for pkg in ("realqec", "stim", "pymatching", "numpy")},
    }
    META_JSON.write_text(json.dumps(meta, indent=2) + "\n")


def plot(rows: list[dict]) -> None:
    fig, ax = plt.subplots(figsize=(7, 4.8))
    colors = dict(zip(P_VALUES, plt.rcParams["axes.prop_cycle"].by_key()["color"], strict=False))
    styles = {"pymatching": ("o", "-", "MWPM"), "uf": ("x", "--", "UF")}
    for decoder, (marker, line, label) in styles.items():
        for p in P_VALUES:
            means = [
                np.mean(
                    [
                        r["us_per_round"]
                        for r in rows
                        if r["decoder"] == decoder and r["d"] == d and r["p"] == p
                    ]
                )
                for d in DISTANCES
            ]
            ax.plot(
                DISTANCES,
                means,
                marker=marker,
                linestyle=line,
                color=colors[p],
                label=f"{label}, p = {p:g}",
            )
    ax.set_yscale("log")
    ax.set_xticks(DISTANCES)
    ax.set_xlabel("distance d (rounds = d)")
    ax.set_ylabel("mean decode time per round (µs)")
    ax.set_title(f"Single-threaded decode time, surface code\n{cpu_model()}")
    ax.grid(which="both", alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    FIGURE.parent.mkdir(exist_ok=True)
    fig.savefig(FIGURE, dpi=150)


def main() -> None:
    rows = []
    for i, (d, p) in enumerate((d, p) for d in DISTANCES for p in P_VALUES):
        rows.extend(measure(d, p, SEED + i))
    write_outputs(rows)
    plot(rows)
    for r in rows:
        if r["repeat"] == 0:
            print(f"{r['decoder']:<10} d={r['d']} p={r['p']:<6g} {r['us_per_shot']:9.2f} us/shot")


if __name__ == "__main__":
    main()
