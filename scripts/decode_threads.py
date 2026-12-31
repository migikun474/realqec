"""Stretch phase S3: how `UFDecoder.decode_batch` scales with threads (rayon).

Surface code, uniform circuit-level noise, d = 9, rounds = 9. For each p, the same seeded shots
are decoded with 1, 2, 4, 8 and 16 threads after a warm-up, three times each, and the
predictions are checked to be identical across thread counts.

Writes:
    results/decode_threads.csv        one row per (p, threads, repeat)
    results/decode_threads_meta.json  CPU model, shots, seed, versions, command
    figures/decode_threads.png        speed-up vs threads

Run from the repository root, on an otherwise idle machine: python scripts/decode_threads.py
"""

import csv
import json
import os
import platform
import time
from datetime import UTC, datetime
from importlib.metadata import version
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from realqec import UFDecoder  # noqa: E402
from realqec.sim import surface_memory_circuit  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RESULTS_CSV = ROOT / "results" / "decode_threads.csv"
META_JSON = ROOT / "results" / "decode_threads_meta.json"
FIGURE = ROOT / "figures" / "decode_threads.png"

DISTANCE = 9
P_VALUES = (0.001, 0.01)
THREADS = (1, 2, 4, 8, 16)
SHOTS = 100_000
REPEATS = 3
SEED = 4_000_000


def cpu_model() -> str:
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or "unknown"


def main() -> None:
    rows = []
    for i, p in enumerate(P_VALUES):
        circuit = surface_memory_circuit(DISTANCE, p)
        decoder = UFDecoder.from_dem(circuit.detector_error_model(decompose_errors=True))
        packed = circuit.compile_detector_sampler(seed=SEED + i).sample(SHOTS, bit_packed=True)
        reference = decoder.decode_batch(packed)
        for threads in THREADS:
            decoder.decode_batch(packed[:2000], threads=threads)
            for repeat in range(REPEATS):
                start = time.perf_counter()
                predicted = decoder.decode_batch(packed, threads=threads)
                seconds = time.perf_counter() - start
                if not np.array_equal(predicted, reference):
                    raise AssertionError(f"threads={threads} changed the predictions at p={p}")
                rows.append(
                    {
                        "d": DISTANCE,
                        "rounds": DISTANCE,
                        "p": p,
                        "threads": threads,
                        "repeat": repeat,
                        "shots": SHOTS,
                        "seed": SEED + i,
                        "seconds": seconds,
                        "us_per_shot": 1e6 * seconds / SHOTS,
                    }
                )
    RESULTS_CSV.parent.mkdir(exist_ok=True)
    with RESULTS_CSV.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    META_JSON.write_text(
        json.dumps(
            {
                "script": "scripts/decode_threads.py",
                "command": "python scripts/decode_threads.py",
                "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
                "cpu_model": cpu_model(),
                "logical_cpus": os.cpu_count(),
                "code": "stim surface_code:rotated_memory_z, uniform circuit-level noise",
                "distance": DISTANCE,
                "p_values": list(P_VALUES),
                "threads": list(THREADS),
                "shots": SHOTS,
                "repeats": REPEATS,
                "seeds": f"{SEED} + index of p",
                "check": "predictions identical to threads=1 for every run",
                "python": platform.python_version(),
                "packages": {pkg: version(pkg) for pkg in ("realqec", "stim", "numpy")},
            },
            indent=2,
        )
        + "\n"
    )

    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    for p in P_VALUES:
        mean = {
            t: np.mean([r["seconds"] for r in rows if r["p"] == p and r["threads"] == t])
            for t in THREADS
        }
        ax.plot(THREADS, [mean[1] / mean[t] for t in THREADS], "o-", label=f"p = {p:g}")
        for t in THREADS:
            print(
                f"p={p:<6g} threads={t:<3} {1e6 * mean[t] / SHOTS:8.2f} us/shot "
                f"speed-up {mean[1] / mean[t]:5.2f}"
            )
    ax.plot(THREADS, THREADS, color="grey", lw=0.8, ls="--", label="ideal")
    ax.set_xscale("log", base=2)
    ax.set_yscale("log", base=2)
    ax.set_xticks(THREADS, [str(t) for t in THREADS])
    ax.set_yticks(THREADS, [str(t) for t in THREADS])
    ax.set_xlabel("threads")
    ax.set_ylabel("speed-up over 1 thread")
    ax.set_title(f"UF decode_batch, surface code d = {DISTANCE}\n{cpu_model()}")
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    FIGURE.parent.mkdir(exist_ok=True)
    fig.savefig(FIGURE, dpi=150)


if __name__ == "__main__":
    main()
