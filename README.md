# realqec

A weighted Union-Find decoder for quantum error correction, written in Rust with Python bindings. It is benchmarked against PyMatching in simulation and then used on Google's published 2023 surface-code hardware data, with edge weights learned from that data and tested on held-out shots.

![ε by decoder and edge weights on Google's 2023 data](figures/google_heldout_eps.png)

*Logical error per round on Google's 2023 surface-code data, by decoder and edge weights. Learned weights are always tested on shots they were not learned from. Made by `scripts/google_heldout.py`.*

## What's new here

We decode Google's 2023 surface-code hardware shots with an open-source Union-Find decoder whose edge weights are learned from the device's own syndrome statistics and tested on held-out shots, which neither of the two closest prior works we found does: arXiv 2609.04557 leaves Union-Find out, and Google's dataset pairs its learned weights only with other decoders. Learned weights matter more than the choice between Union-Find and exact matching, but our plain p_ij estimate beats the dataset's noise-model weights only at d = 3, and Google's own learned weights stay the best.

On Google's newer Willow data (d = 3–7, 21 million shots), the same held-out learned weights beat Google's SI1000 prior in 27 of 28 series and match its RL-optimised prior.

The full write-up, with limitations, is [`docs/report.md`](docs/report.md).

## Quick start

Requires a stable Rust toolchain and Python 3.11 or newer.

```bash
python -m venv .venv
source .venv/bin/activate
pip install maturin
maturin develop --extras dev
```

Decode with the Union-Find decoder:

```python
import realqec, stim

circuit = stim.Circuit.generated(
    "surface_code:rotated_memory_z", distance=5, rounds=5, after_clifford_depolarization=0.005
)
decoder = realqec.UFDecoder.from_dem(circuit.detector_error_model(decompose_errors=True))
dets, obs = circuit.compile_detector_sampler().sample(
    10_000, separate_observables=True, bit_packed=True
)
predicted = decoder.decode_batch(dets)  # one uint64 observable mask per shot
faster = decoder.decode_batch(dets, threads=0)  # same answers, all CPU cores
```

Regenerate every figure and table in `figures/` and `results/`. This downloads the 315.5 MB Google dataset into `data/` and takes about 20 minutes:

```bash
bash scripts/reproduce_all.sh
```

## Checks

```bash
cargo fmt --all --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
pytest
ruff check .
```

## Layout

| Path | Contents |
|---|---|
| `crates/uf_decoder/` | Pure Rust decoder, no Python dependency |
| `crates/uf_py/` | PyO3 bindings, built with maturin as `realqec._core` |
| `python/realqec/` | Simulation (uniform, SI1000, biased/XZZX), DEM graphs, sinter adapter, dataset loaders, p_ij estimation, analysis |
| `scripts/` | One script per figure or table, plus `reproduce_all.sh` |
| `tests/` | pytest suite (no dataset download needed) |
| `results/`, `figures/` | Script outputs, with metadata (seeds, shot counts, versions) |
| `data/` | Downloaded datasets (git-ignored) |
| `docs/` | `report.md` (research note), `dataset_notes.md`, `learning_notes.md` |

[`IMPLEMENTATION_PLAN.md`](IMPLEMENTATION_PLAN.md) is the plan; [`IMPLEMENTATION_LOG.md`](IMPLEMENTATION_LOG.md) records what was done and how it was checked.

## Licence

MIT; see [`LICENSE`](LICENSE). The Google dataset used in Phases 4 and 5 is CC-BY-4.0 and is downloaded, not redistributed.
