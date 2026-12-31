# realqec — Implementation Plan

This project builds a Union-Find decoder in Rust (with Python bindings), benchmarks it under simulated noise models of increasing realism, and then decodes Google's published quantum error correction (QEC) hardware data, including a decoder whose edge weights are learned from that data.

`realqec` is a working name. Rename it freely; if you do, rename it everywhere in one commit.

## Overview

### Goals

1. Build a fast, correct Union-Find (UF) decoder in Rust, usable from Python and from `sinter`.
2. Study decoding strategies under noise models of increasing realism:
   - code-capacity noise: errors on data qubits only
   - phenomenological noise: data-qubit errors plus measurement errors
   - circuit-level depolarizing noise
   - SI1000, a superconducting-inspired noise model
   - biased noise (stretch phase)
3. Decode **real hardware data** from Google's published QEC experiments, comparing:
   - textbook noise weights
   - the noise model shipped with the dataset
   - weights learned from the data itself
4. Write a research note with figures. Every number must be reproducible from scripts in this repository.

### Coverage of the target internship's duties

| Duty | Where it is covered |
|---|---|
| Research QEC codes, syndrome extraction and decoding strategies under realistic noise models | Phases 1, 3, 5 and 6; code comparison in Phase 3; stretch phase S2 (XZZX under biased noise) |
| Build and benchmark simulation experiments in Python or Rust for noisy QEC decoding workflows | Phases 2–4: Rust decoder, `sinter` benchmarks, thresholds, timing |
| Technical research notes | `docs/learning_notes.md` every phase; `docs/report.md` in Phase 6 |
| OpenQASM circuit testing and fault-tolerant compilation checks | The companion project `ftqasm`; this decoder is used by its Phase 10 |

### Prior work to cite and build on

- Delfosse & Nickerson, *Almost-linear time decoding algorithm for topological codes* (2021, Quantum): the Union-Find decoder.
- Higgott & Gidney, *Sparse Blossom* (2023): PyMatching v2, the baseline decoder.
- Google Quantum AI, *Exponential suppression of bit or phase errors with cyclic error correction* (Nature 2021): the source of the p_ij method for estimating edge weights from data (see Phase 5).
- Google Quantum AI, *Suppressing quantum errors by scaling a surface code logical qubit* (Nature 2023): its dataset is Zenodo record 6804040, `google_qec3v5_experiment_data.zip`, 315.5 MB.
- arXiv 2609.04557, *A Sim-to-Real Study of Surface-Code Decoder Benchmarking* (2026). It already compares simulated and real Willow data. Our contribution must be framed relative to it: learned-weight Union-Find decoding on the 2023 dataset, with held-out evaluation. Read it in Phase 5, before writing any claim of novelty.

Before citing any paper, check its title, authors and year against the paper itself. If something cannot be verified, stop and ask.

### Repository layout (target)

```
realqec/
  Cargo.toml                 (workspace)
  crates/uf_decoder/         (pure Rust: graph, Union-Find, peeling; no Python dependency)
  crates/uf_py/              (PyO3 bindings, built with maturin)
  python/realqec/
    dem_graph.py   sim.py   sinter_adapter.py   datasets.py   pij.py   analysis.py
  scripts/                   (one script per figure or table; each writes to results/)
  tests/                     (pytest)
  results/                   (CSV and JSON outputs; small and committed)
  figures/                   (PNG and PDF, produced only by scripts)
  data/                      (git-ignored; downloaded datasets)
  docs/                      (learning_notes.md, dataset_notes.md, report.md)
  IMPLEMENTATION_PLAN.md   IMPLEMENTATION_LOG.md   CLAUDE.md
```

### Tooling

- **Rust:** stable toolchain, `cargo fmt`, `cargo clippy -- -D warnings`, `cargo test`.
- **Python:** 3.11 or newer, with `maturin`, `stim`, `sinter`, `pymatching`, `numpy`, `scipy`, `matplotlib`, `pytest` and `ruff`.
- **CI (GitHub Actions):**
  - `cargo fmt --check`, `cargo clippy` and `cargo test`
  - `maturin develop`, then `pytest`
  - `ruff`
  - no dataset downloads in CI; tests use small synthetic data

## Phase 0: Scaffold

1. Create the layout above.
2. Set up the Cargo workspace with both crates and a `pyproject.toml` using maturin.
3. Add the CI workflow and a README stub.
4. Create `IMPLEMENTATION_LOG.md`.
5. The Python package imports the Rust extension and exposes `realqec.__version__`.

**Done when:** `maturin develop && python -c "import realqec"` works and CI passes.

## Phase 1: Repetition code, simulated (no Rust yet)

This phase is for learning. Keep it small and explain it well.

1. In `sim.py`, generate Stim circuits for repetition-code memory experiments:
   - `stim.Circuit.generated("repetition_code:memory", ...)`
   - distances d ∈ {3, 5, 7, 9}, with rounds = d
   - three noise levels:
     - code-capacity: data errors only, set through the generator's noise arguments
     - phenomenological: data errors plus measurement errors
     - circuit-level: all of the generator's noise arguments set to p
2. In `dem_graph.py`, convert a detector error model (DEM, from `circuit.detector_error_model(decompose_errors=True)`) into a matching graph:
   - nodes: the detectors plus one boundary node
   - edges: `(u, v, p, obs_mask)`
   - merge parallel edges using p = p₁(1−p₂) + p₂(1−p₁), with the observable masks required to be equal
   - if a decomposed error has more than two detectors, raise an error naming it
3. Decode with PyMatching (`pymatching.Matching.from_detector_error_model`) and plot logical error rate against p for each distance. Use `sinter` for sampling, with an explicit `max_shots` and `max_errors`, and record them.
4. Write `docs/learning_notes.md` §1:
   - what a detector is
   - why measurement errors force several rounds
   - what the matching graph's nodes and edges mean
   - what a "threshold" is, shown with the plot

**Tests:**
- edge merging
- the boundary node is handled
- a single data-qubit error on a d = 5 code decodes correctly

**Done when:** the figure `figures/rep_code_threshold.png` exists, produced by `scripts/fig_rep_threshold.py`, the tests pass and the learning note is written.

## Phase 2: Union-Find decoder in Rust

### Rust API (`crates/uf_decoder`)

```rust
pub struct Edge { pub u: usize, pub v: usize, pub weight: u32, pub obs_mask: u64 }
pub struct Decoder { /* graph + scratch buffers */ }
impl Decoder {
    pub fn new(num_detectors: usize, edges: Vec<Edge>) -> Self; // node num_detectors = boundary
    pub fn decode(&mut self, defects: &[usize]) -> u64;         // returns predicted obs_mask
}
```

**Weights.** Each weight is an integer: w = round(K · ln((1−p)/p)), with K = 1000. Weights are clamped to at least 1. Edges with p ≥ 0.5 are rejected with an error.

### Algorithm

The decoder is weighted Union-Find with half-edge growth, as in Delfosse & Nickerson:

1. **Growth.**
   - Start with clusters at the defects.
   - Grow every odd cluster by the smallest step that fully grows some edge.
   - Fuse clusters with union by size and path compression.
   - A cluster becomes neutral when its parity is even or it touches the boundary.
   - Repeat until no odd cluster remains.
2. **Peeling.** Build a spanning forest of the grown edges in each cluster and peel from the leaves to produce the correction. XOR the obs_mask of each chosen edge into the result.

Reuse scratch buffers between calls; do not allocate inside `decode` once it has warmed up.

**Rust tests:**
- small hand-made graphs: a single defect next to the boundary, and two adjacent defects
- an empty syndrome returns 0
- property test with `proptest`: on a d = 5 repetition-code graph, any single edge error is decoded to exactly that edge's obs_mask

### Python bindings (`crates/uf_py`)

```python
d = realqec.UFDecoder(num_detectors, edges)        # edges: list of (u, v, p, obs_mask)
d.decode(syndrome: np.ndarray[bool]) -> int
d.decode_batch(packed: np.ndarray[np.uint8]) -> np.ndarray[np.uint64]
```

- `decode_batch` takes bit-packed shots in Stim's little-endian `b8` layout and releases the GIL while it runs.
- Add `UFDecoder.from_dem(dem)` in Python, built on `dem_graph.py`.

**Python tests:**
- on the Phase 1 circuits, compare the UF logical error rate with PyMatching at p = 0.01
- UF may be worse, but by no more than a factor of 3; if the factor is larger, stop and investigate before continuing
- record the measured ratios in the log

**Done when:**
- the Rust and Python tests pass
- `cargo clippy -D warnings` passes
- `figures/rep_uf_vs_mwpm.png` exists

## Phase 3: Surface code benchmarks under circuit-level noise

1. **`sinter` adapter.** Wrap the decoder as a custom `sinter` decoder in `sinter_adapter.py`. Check the current `sinter` documentation for the exact custom-decoder interface (`sinter.Decoder` / `compile_decoder_for_dem` / `decode_shots_bit_packed` in recent versions) and record the version used.
2. **Codes:**
   - Stim's `surface_code:rotated_memory_z`, with d ∈ {3, 5, 7, 9} and rounds = d
   - the repetition code, for comparison
3. **Noise models:**
   - uniform circuit-level depolarizing noise, using the generator's noise arguments
   - SI1000: build these circuits with `ftqasm`'s `si1000` noise if that project's Phase 5 is done; otherwise stop and ask how to proceed, without inventing the rates
4. **Experiments:**
   - logical error per round, with p swept over 10 values from 1e-4 to 1e-2 on a log scale
   - threshold estimates, from where the distance curves cross, with the method documented
   - UF vs PyMatching, compared on both accuracy and speed
5. **Timing.** Measure the mean decode time per shot and per round, single-threaded, on the owner's machine:
   - warm up first, then use ≥ 10⁴ shots
   - record the CPU model in `results/` metadata
   - plot time against d
6. **Code comparison note.** Write `docs/learning_notes.md` §3 comparing the repetition code with the surface code:
   - what each protects against
   - how many qubits each uses per distance
   - why the surface code needs stabilizers of both types

   This is where Sai first meets the stabilizer formalism. Introduce it from the repetition code ("two repetition codes woven together") and stay under 500 words.

**Done when:** the figures and CSVs are produced by scripts, and the threshold and timing numbers are recorded in the log with the commands that produced them.

## Phase 4: Real data — loading and baseline

1. **Download.** Write `scripts/download_google_2023.py` to download `google_qec3v5_experiment_data.zip` from Zenodo record 6804040 into `data/`. Check the MD5 against the value on the Zenodo page; record the expected MD5 in the script, with the page URL in a comment. If the download is blocked, print instructions for a manual download.
2. **Read before parsing.**
   - Read the dataset's README.
   - Write `docs/dataset_notes.md`: the folder structure, each file's meaning and format, which noise models and DEMs are included, and which decoder predictions are included.
   - **Then stop and show the notes to Sai before writing loaders.** Do not assume file formats.
3. **Loaders.** Once approved, write loaders in `datasets.py` that return, for each experiment:
   - the Stim circuit
   - the detection events (bit-packed)
   - the actual observable flips
   - the DEMs that are available
   - metadata: distance, rounds, basis, patch
4. **Baseline.**
   - Decode with PyMatching using the dataset's own DEM, if one is provided.
   - Reproduce the dataset's or the paper's reported logical error figures, or the provided decoder predictions, within statistical error.
   - If they do not match, stop and report. Do not tune anything to force a match.
5. **Logical error per round.** Fit P_L(r) = ½(1 − (1 − 2ε)^r) across round counts. Get confidence intervals by bootstrap over shots, with 1000 resamples and a fixed seed.

**Done when:**
- the baseline reproduction is recorded, with the numbers and the commands that produced them
- the loaders' tests pass on a small synthetic fixture that mimics the real format (no download in CI)

## Phase 5: Learned edge weights (p_ij) and held-out comparison

1. **Read the prior work first.** Read arXiv 2609.04557 and summarise in `docs/report.md` what it did and did not do. Write down our exact contribution in one paragraph, and get Sai's OK before continuing.
2. **Estimate edge weights from data (`pij.py`).** For each pair of detectors (i, j) joined by an edge in the reference DEM graph:

   p_ij = ½ − ½·√(1 − 4(⟨xᵢxⱼ⟩ − ⟨xᵢ⟩⟨xⱼ⟩) / (1 − 2⟨xᵢ⟩ − 2⟨xⱼ⟩ + 4⟨xᵢxⱼ⟩))

   Then estimate boundary edges from ⟨xᵢ⟩ given the other edges at i:

   1 − 2⟨xᵢ⟩ = ∏ₑ (1 − 2pₑ)

   - **Before implementing, check both formulas** against the supplementary information of the 2021 Google repetition-code paper. If they differ, stop and ask.
   - **Clip** estimates to [1e-6, 0.49]. Count how many values were clipped and record the number.
3. **Held-out evaluation.**
   - Split the shots of each experiment into two halves, A and B, with a fixed seed.
   - Estimate weights on A and decode B, then estimate on B and decode A. Report the mean.
   - Never decode shots that were used to estimate the weights being used.
4. **Decoders to compare on every experiment:**

| # | Decoder | Weights |
|---|---|---|
| 1 | UF | uniform |
| 2 | PyMatching | uniform |
| 3 | PyMatching | simulated noise model (SI1000 at a fitted p) |
| 4 | PyMatching | the dataset's own DEM (if provided) |
| 5 | UF | learned p_ij |
| 6 | PyMatching | learned p_ij |

5. **Outputs:**
   - a table of ε per decoder, with 95% confidence intervals
   - a figure of ε by decoder and distance
   - an edge-weight comparison: learned vs simulated p, with a scatter plot of the most-different edges
6. **Drift check (optional, if the data has timestamps or batches):** estimate the weights on the first half of the run and the second half, and compare them.

**Done when:** the table and figures are produced by scripts and Sai has reviewed the numbers.

## Phase 6: Research note and polish

1. Write `docs/report.md`:
   - question, method, results and limitations
   - relation to arXiv 2609.04557
   - next steps
   - every number with the script that produced it
2. Write a README with a quick start, one headline figure and a "what's new here" section in two honest sentences.
3. Make `scripts/reproduce_all.sh` regenerate every figure and table. Run it from a clean checkout and record the run time.

**Done when:** a clean-checkout reproduction works and Sai has approved the report.

## Stretch phases (only if Sai asks)

- **S1:** Willow data (Zenodo record 13273331). Start with the smallest archive, and check its size before downloading.
- **S2:** Biased noise and the XZZX surface code, compared with the CSS surface code under Z-biased noise of η ∈ {1, 10, 100}.
- **S3:** A multi-threaded `decode_batch` using `rayon`.
