# Implementation log

The source of truth for what is done. One entry per phase.

| Phase | Status |
|---|---|
| 0. Scaffold | Complete (2026-12-31) |
| 1. Repetition code, simulated | Complete (2026-12-31) |
| 2. Union-Find decoder in Rust | Complete (2026-12-31) |
| 3. Surface code benchmarks | Complete (SI1000 added 2027-01-01) |
| 4. Real data: loading and baseline | Complete (2026-12-31) |
| 5. Learned edge weights and held-out comparison | Complete (SI1000 row added 2027-01-01) |
| 6. Research note and polish | Complete (2027-01-01) |
| S1. Willow data | Complete (2027-01-01; smallest archive only) |
| S2. XZZX vs CSS under biased noise | Complete (2027-01-01) |
| S3. Multi-threaded decode_batch | Complete (2027-01-01) |

## Phase 0: Scaffold — Complete (2026-12-31)

### What was built

- A Cargo workspace with two crates:
  - `crates/uf_decoder`: pure Rust, no Python dependency. For now it only exposes `VERSION`; the decoder arrives in Phase 2.
  - `crates/uf_py`: a PyO3 extension module compiled as `realqec._core`, exposing `__version__`.
- `pyproject.toml` using the maturin build backend, with the Python package in `python/realqec/`. `realqec.__version__` is re-exported from the Rust extension, and the version has one source: `[workspace.package]` in `Cargo.toml`.
- The target directories: `scripts/`, `tests/`, `results/`, `figures/`, `docs/`, and `data/` (git-ignored).
- A GitHub Actions workflow (`.github/workflows/ci.yml`) with two jobs:
  - `rust`: `cargo fmt --check`, `cargo clippy -D warnings`, `cargo test`
  - `python`: `maturin develop`, `pytest`, `ruff check .`
- README stub, `docs/learning_notes.md` §0, and this log.
- GitHub repository: `migikun474/realqec` (private).

### Files touched

`Cargo.toml`, `Cargo.lock`, `crates/uf_decoder/{Cargo.toml,src/lib.rs}`, `crates/uf_py/{Cargo.toml,src/lib.rs}`, `pyproject.toml`, `python/realqec/__init__.py`, `tests/test_import.py`, `.gitignore`, `.github/workflows/ci.yml`, `README.md`, `docs/learning_notes.md`, `IMPLEMENTATION_LOG.md`, plus `CLAUDE.md` and `IMPLEMENTATION_PLAN.md` copied in unchanged.

### Dependencies added

- `pyo3` 0.30.1 (Rust, `uf_py` only): the Rust–Python binding layer the plan specifies. Built with `abi3-py311`, so one compiled wheel works on every Python from 3.11 up instead of one per version.
- `maturin` 1.17.3, `pytest` 9.2.0, `ruff` 0.17.8 (Python, dev only): the build tool, test runner and linter named in the plan's Tooling section.

No runtime Python dependencies yet. `stim`, `sinter`, `pymatching`, `numpy`, `scipy` and `matplotlib` are added in the phases that first use them.

### Key decisions

- Rust edition 2024, workspace resolver 3.
- The extension module is named `realqec._core`, so the pure-Python modules (`dem_graph.py`, `sim.py`, …) sit beside it in `python/realqec/` and import from it.
- CI uses Python 3.11, the oldest supported version, so anything newer-only fails in CI.
- No license file or license metadata yet: that choice is Sai's.

### Verification

Local (Rust 1.99.0, Python 3.14.4):

```bash
cargo fmt --all --check                                 # passed
cargo clippy --workspace --all-targets -- -D warnings   # passed
cargo test --workspace                                  # 1 passed
maturin develop                                         # built realqec-0.1.0-cp311-abi3
python -c "import realqec; print(realqec.__version__)"  # 0.1.0
pytest                                                  # 1 passed
ruff check .                                            # passed
```

CI: both jobs passed on the first push to `main` (run 52985487585). That run warned that `actions/checkout@v4` and `actions/setup-python@v5` target the deprecated Node.js 20, so they were bumped to `@v5` and `@v6`.

## Phase 1: Repetition code, simulated — Complete (2026-12-31)

### What was built

- `python/realqec/sim.py`: `repetition_memory_circuit(distance, p, noise, rounds=None)` wraps `stim.Circuit.generated("repetition_code:memory", ...)` with rounds = d by default, for three noise models (`noise_arguments` maps a name to Stim's generator arguments):

  | Model | Stim generator arguments set to p |
  |---|---|
  | `code_capacity` | `before_round_data_depolarization` |
  | `phenomenological` | `before_round_data_depolarization`, `before_measure_flip_probability` |
  | `circuit_level` | all four: the two above plus `after_clifford_depolarization`, `after_reset_flip_probability` |

- `python/realqec/dem_graph.py`: `dem_to_matching_graph(dem)` returns a `MatchingGraph` (detectors `0..n-1`, boundary node `n`, a sorted list of `Edge(u, v, p, obs_mask)` with `u < v`).
  - The DEM is flattened first, so `repeat` blocks and `shift_detectors` are handled.
  - Each `^`-separated component of a decomposed error becomes an edge with that error's probability.
  - Parallel edges are merged with p = p₁(1−p₂) + p₂(1−p₁). If their observable masks differ, a `ValueError` names the edge and the instruction.
  - A component with zero or more than two detectors raises a `ValueError` naming it.
- `scripts/fig_rep_threshold.py`: samples and decodes every (noise, d, p) with sinter's built-in PyMatching decoder and writes `results/rep_code_threshold.csv`, `results/rep_code_threshold_meta.json` and `figures/rep_code_threshold.png`.
- `docs/learning_notes.md` §1: detectors, why several rounds, matching-graph nodes and edges, a d = 3 worked example from the real DEM, and thresholds shown with the figure.

### Files touched

`python/realqec/sim.py`, `python/realqec/dem_graph.py`, `tests/test_dem_graph.py`, `scripts/fig_rep_threshold.py`, `results/rep_code_threshold.csv`, `results/rep_code_threshold_meta.json`, `figures/rep_code_threshold.png`, `docs/learning_notes.md`, `pyproject.toml`, `.github/workflows/ci.yml`, `README.md`, `IMPLEMENTATION_LOG.md`.

### Dependencies added

- Runtime: `stim` 1.16.0 (circuits and DEMs), `sinter` 1.16.0 (sampling, the plan requires it), `pymatching` 2.4.0 (the baseline decoder), `numpy` 2.6.0 (arrays; also needed by all three).
- Dev only: `matplotlib` 3.11.2, for the figure scripts. CI now installs with `maturin develop --extras dev`.

### Key decisions

- **Noise mapping** (table above). Code capacity and phenomenological use only the generator arguments that touch data qubits and measurements. `before_measure_flip_probability` also flips the final data-qubit measurements, which acts like one extra round of data errors.
- **p ranges** per model, 10 log-spaced points each, chosen after a quick range-finding run (d = 3 and 9, 20,000 shots; not kept as a result) so that each sweep brackets where the curves meet:
  - code capacity: 0.02–0.7 (DEPOLARIZE1 tops out at 0.75)
  - phenomenological: 0.02–0.3
  - circuit level: 0.01–0.15
- **Sampling limits:** `max_shots = 1,000,000`, `max_errors = 1,000`, 16 workers. 19 of the 120 tasks stopped at the shot cap with fewer than 1,000 errors (the smallest p at d ≥ 5), so those points have wider error bands. d = 9, code capacity, p = 0.02 saw 1 error in 10⁶ shots.
- **Seeds:** `sinter.collect` has no seed argument; each worker draws fresh entropy. Reruns agree within error bars but not shot for shot. This is recorded in the metadata JSON.
- **Isolated detectors are kept.** Under code-capacity noise, the last round of detectors (d = 5: D20–D23) has no edges, because nothing can flip them. `MatchingGraph.num_detectors` still counts them, so detector indices match Stim's. The Phase 2 decoder must accept nodes with no edges.
- The plot shows the logical error rate **per shot** (over d rounds), not per round. Per-round rates are a Phase 3 and 4 quantity.

### Verification

- `pytest`: 16 passed.
  - merge formula, merging parallel edges, raising on different observable masks
  - boundary edge for a single-detector error; isolated detectors kept
  - one edge per decomposed component; three-detector component raises and names it
  - for all three noise models at d = 5, every edge (endpoints, probability, observables) matches `pymatching.Matching.from_detector_error_model`'s own graph
  - a certain X flip injected on each of the 5 data qubits of a d = 5 noiseless circuit fires detectors and is decoded correctly by a PyMatching decoder built from *our* graph
- `python scripts/fig_rep_threshold.py`: 120 tasks, 30,271,086 shots, 113,191 logical errors, about 6 s on an AMD Ryzen 7 7840HS (16 threads).
- Crossings read off the figure by eye (not fitted; Phase 3 sets the method): phenomenological about 0.12–0.16, circuit level about 0.05–0.06. Code-capacity curves only meet near 0.4–0.5, where every distance fails about half the time.
- `cargo fmt --check`, `cargo clippy -D warnings`, `cargo test`, `maturin develop`, `ruff check .`: passed.
- CI: both jobs passed on the push of this phase (run 52988281987), on Python 3.11.

## Phase 2: Union-Find decoder in Rust — Complete (2026-12-31)

### What was built

- `crates/uf_decoder` (pure Rust, `#![forbid(unsafe_code)]`, `#![warn(missing_docs)]`):
  - `weight_from_probability(p) -> Result<u32, WeightError>`: w = round(1000 · ln((1−p)/p)), clamped to at least 1. Rejects p ≥ 0.5 (`TooLikely`), and also p ≤ 0 or NaN (`NotPositive`).
  - `Edge { u, v, weight, obs_mask }` and `Decoder::new(num_detectors, edges) -> Self` (node `num_detectors` is the boundary). It panics on an endpoint above the boundary, a self-loop or weight 0.
  - `Decoder::decode(&mut self, defects: &[usize]) -> u64`: weighted Union-Find with half-edge growth (Delfosse & Nickerson 2021), union by size and path halving, then peeling of a spanning forest. Trees that touch the boundary are rooted at it.
- `crates/uf_py`: `realqec._core.UFDecoder(num_detectors, edges)` with `edges` as `(u, v, p, obs_mask)`, plus `decode(syndrome: bool array) -> int`, `decode_batch(packed: uint8 array) -> uint64 array` (Stim `b8` layout, GIL released while decoding) and `num_detectors`. Invalid edges, syndrome lengths and packed widths raise `ValueError` naming the problem.
- `python/realqec/uf.py`: `realqec.UFDecoder`, a Python subclass adding `UFDecoder.from_dem(dem)`, built on `dem_graph.py`. `python/realqec/_core.pyi` gives type stubs.
- `python/realqec/analysis.py`: `count_logical_errors(circuit, shots, seed)` samples with a seeded Stim sampler and decodes the same shots with UF and PyMatching. `packed_to_masks` turns bit-packed observables into `uint64` masks.
- `scripts/fig_rep_uf_vs_mwpm.py` writes `results/rep_uf_vs_mwpm.csv` (the sweep), `results/rep_uf_vs_mwpm_p001.csv` (p = 0.01), `results/rep_uf_vs_mwpm_meta.json` and `figures/rep_uf_vs_mwpm.png`.
- `docs/learning_notes.md` §2.

### Files touched

`crates/uf_decoder/{Cargo.toml,src/lib.rs,src/weights.rs,src/decoder.rs,tests/repetition_code.rs}`, `crates/uf_py/{Cargo.toml,src/lib.rs}`, `Cargo.lock`, `python/realqec/{__init__.py,uf.py,_core.pyi,analysis.py}`, `tests/test_uf.py`, `scripts/fig_rep_uf_vs_mwpm.py`, `results/rep_uf_vs_mwpm*.{csv,json}`, `figures/rep_uf_vs_mwpm.png`, `pyproject.toml`, `docs/learning_notes.md`, `README.md`, `IMPLEMENTATION_LOG.md`.

### Dependencies added

- `numpy` crate 0.30.0 (Rust, `uf_py` only): reads and returns NumPy arrays directly in the bindings. It is the version that matches `pyo3` 0.30.
- `proptest` 1.12 (Rust, dev-dependency of `uf_decoder`): the property test the plan asks for.
- No new Python dependencies.

### Key decisions

- **Integer growth steps.** The smallest step is `ceil(remaining / rate)`, where rate is 2 when both ends of an edge are active. So an edge growing from both ends with an odd remainder overshoots by at most 1 weight unit (1/1000 of a log-likelihood unit); growth is clamped at the weight. This keeps everything in integers.
- **One boundary node.** Clusters that both reach the boundary merge through it. Any cluster containing the boundary is inactive, so the merge changes nothing about growth, and peeling roots that tree at the boundary.
- **Edge cases with no error path in the planned API** (`decode -> u64`): a detector listed twice cancels out, and defects that cannot be paired at all (for example, on a detector with no edges) are left uncorrected rather than looping forever. Rust panics on an out-of-range defect; Python checks first and raises.
- **p ≤ 0 is rejected as well as p ≥ 0.5.** The plan only names p ≥ 0.5, but ln((1−p)/p) has no finite value at p = 0.
- **`decode_batch` ignores padding bits** past `num_detectors` in each packed row, as Stim pads with zeros.
- **No allocation in `decode`, at all.** Every work list is sized in `new()` for its largest possible length, and cluster frontiers are linked lists threaded through one preallocated array, so merging them is O(1) and never allocates. `decode_never_grows_its_work_lists` decodes 1,200 syndromes of 2–100% density on a 6×6 grid and checks that no capacity changes. Temporarily shrinking one buffer made that test fail, so it does catch growth.
- **Release builds by default.** `[tool.maturin] profile = "release"`, so plain `maturin develop` builds an optimised extension. An informal check showed the debug build decoding about 8× slower; timing proper is Phase 3.
- **Factor-of-3 test.** `test_uf_is_within_factor_3_of_pymatching_at_p_001` runs all 12 Phase 1 circuits at p = 0.01 on 100,000 seeded shots, and asserts `uf_errors ≤ 3 · max(mwpm_errors, 10)`. Below 10 PyMatching errors the ratio is too noisy, so UF is then allowed up to 30.

### Verification

- `cargo test`: 19 passed.
  - 10 decoder unit tests: empty syndrome, single defect next to the boundary, two adjacent defects, lighter path wins, duplicate defect cancels, isolated defect returns, a reused decoder matches a fresh one, no work-list growth, and two panics
  - 4 weight tests and 1 version test
  - 3 property and graph tests on a d = 5, 5-round repetition-code graph: every single edge error decodes to its own obs_mask under random weights within a factor of 1.5, and also with uniform weights; a reused decoder equals a fresh one on random syndromes
  - 1 bit-unpacking test in `uf_py`
- `pytest`: 43 passed (27 new): small-graph decoding, Stim bit packing, error messages, `decode_batch` equals `decode`, single data-qubit errors on d = 5, and the factor-of-3 test on all 12 circuits.
- `python scripts/fig_rep_uf_vs_mwpm.py` (79 s): UF vs PyMatching at p = 0.01, 1,000,000 seeded shots per circuit (seeds 1,000,000 + i):

  | Noise | d | UF errors | MWPM errors | UF / MWPM |
  |---|---|---|---|---|
  | code capacity | 3 | 367 | 367 | 1.000 |
  | code capacity | 5 | 14 | 14 | 1.000 |
  | code capacity | 7 | 0 | 0 | n/a |
  | code capacity | 9 | 0 | 0 | n/a |
  | phenomenological | 3 | 1614 | 1626 | 0.993 |
  | phenomenological | 5 | 93 | 88 | 1.057 |
  | phenomenological | 7 | 5 | 7 | 0.714 |
  | phenomenological | 9 | 1 | 0 | n/a |
  | circuit level | 3 | 7095 | 7102 | 0.999 |
  | circuit level | 5 | 1505 | 1451 | 1.037 |
  | circuit level | 7 | 286 | 276 | 1.036 |
  | circuit level | 9 | 63 | 60 | 1.050 |

  Every ratio is far inside the factor of 3, so nothing needed investigating. The counts below about 10 are too small to read as a ratio.
- Sweep (100,000 shots per point, the Phase 1 p ranges, seeds 2,000,000 + i). Over the points where PyMatching made at least 10 errors, UF / MWPM was:
  - code capacity: exactly 1.000 at all 35 points
  - phenomenological: 0.996–1.154 (37 points; worst d = 7, p = 0.027: 30 vs 26)
  - circuit level: 0.871–1.103 (39 points)
- `cargo fmt --check`, `cargo clippy --workspace --all-targets -- -D warnings`, `maturin develop`, `ruff check .`: passed.
- CI: both jobs passed on the push of this phase (run 52992007794), on Python 3.11.

## Phase 3: Surface code benchmarks — Complete except SI1000 (2026-12-31)

**SI1000 is not done.** The plan says to build SI1000 circuits with `ftqasm`'s `si1000` noise if that project's Phase 5 is done, and otherwise to stop and ask, without inventing rates. `ftqasm`'s log (`~/Desktop/ftqasm/IMPLEMENTATION_LOG.md`, read 2026-12-31) shows Phases 0–2 complete and Phase 5 not started, so no SI1000 rates were used anywhere. Everything else in the phase is done.

**Decision (Sai, 2026-12-31):** wait for `ftqasm`. The SI1000 benchmarks stay open until `ftqasm`'s Phase 5 provides its `si1000` noise; then come back to Phase 3 step 3 and add them. Until then, no SI1000 rates are used anywhere in this project.

### What was built

- `python/realqec/sinter_adapter.py`: `UnionFindDecoder(sinter.Decoder)` and `CompiledUnionFind(sinter.CompiledDecoder)`, plus `sinter_decoders()` → `{"uf": ...}`.
  - Written against **sinter 1.16.0**, whose interface is `compile_decoder_for_dem(*, dem)` and `decode_shots_bit_packed(*, bit_packed_detection_event_data)`, read from the installed package's source.
  - sinter only promises contiguous *rows*, so the adapter makes the array contiguous before calling `decode_batch`.
- `python/realqec/sim.py`: `surface_memory_circuit(distance, p, rounds=None)`, Stim's `surface_code:rotated_memory_z` with the same four circuit-level noise arguments as Phase 1.
- `python/realqec/analysis.py`: `masks_to_packed` (the inverse of `packed_to_masks`), `per_round_error_rate`, `crossing_point`.
- `scripts/fig_surface_ler.py` → `results/surface_ler.csv`, `results/surface_ler_meta.json`, `figures/surface_ler.png`
- `scripts/surface_threshold.py` → `results/surface_threshold_sweep.csv`, `results/surface_thresholds.csv`, `results/surface_threshold_meta.json`, `figures/surface_threshold.png`
- `scripts/decode_timing.py` → `results/decode_timing.csv`, `results/decode_timing_meta.json` (records the CPU model), `figures/decode_timing.png`
- `docs/learning_notes.md` §3, including the code-comparison note: 486 words by `wc -w`, so under the 500-word limit.

### Files touched

`python/realqec/{sinter_adapter.py,sim.py,analysis.py}`, `tests/{test_sinter_adapter.py,test_analysis.py}`, `scripts/{fig_surface_ler.py,surface_threshold.py,decode_timing.py}`, the results and figures above, `docs/learning_notes.md`, `README.md`, `IMPLEMENTATION_LOG.md`.

### Dependencies added

None.

### Key decisions

- **Main sweep** (as the plan specifies): 10 log-spaced p from 1e-4 to 1e-2, d ∈ {3, 5, 7, 9}, rounds = d, both codes, both decoders. `max_shots = 10,000,000`, `max_errors = 1,000`.
  - 160 tasks, 1,132,684,938 shots, 66,624 logical errors, 133 s on 16 workers.
  - Points with 0 errors are left off the plot: they are upper bounds, not values.
- **Per-round rate:** ε = ½ (1 − (1 − 2P_L)^(1/r)), via `sinter.shot_error_rate_to_piece_error_rate` in the figure and `per_round_error_rate` in the threshold script (the two agree; see `tests/test_analysis.py`).
- **Threshold method** (full text in `results/surface_threshold_meta.json`). The plan's grid has only one point between 6e-3 and 1e-2, where the curves cross, so the threshold script **adds a dense grid**: 11 log-spaced p from 0.006 to 0.016, chosen after the main sweep showed d = 7 and 9 meeting near 0.01. `max_shots = 2,000,000`, `max_errors = 20,000`.
  - For each neighbouring pair of distances, the crossing is the first sign change of ln(ε_large / ε_small), interpolated linearly in ln p.
  - The 95% interval comes from a parametric bootstrap: 1000 resamples, each count redrawn from Binomial(shots, errors/shots), seed 20261231.
  - The headline threshold is the d = 7/9 crossing.
  - This is my method, not one the plan prescribes; flagged for Sai.
- **Timing p values:** the plan doesn't name a p for timing, so I timed three, p ∈ {0.001, 0.003, 0.01}, rather than pick one. Flagged for Sai.
- **Timing method:** shots sampled first with seeds 3,000,000 + i (not timed); decoders built (not timed); 2,000 warm-up shots; then `decode_batch` on 20,000 shots, timed 3 times. Both decoders run single-threaded on the calling thread.
  - The machine was otherwise idle (load average below 2), except a desktop file indexer (`tracker-miner-f`) that was using about one core.
  - An earlier run made while the load average was still decaying from the sampling runs gave numbers within a few percent; the committed numbers are from the idle rerun.
- **Repetition code for comparison:** under the same circuit-level noise in the same sweep (not in the threshold or timing runs).

### Verification

- **Threshold** (`python scripts/surface_threshold.py`, 85 s; 1st–2nd column: crossing p; 3rd: 95% bootstrap interval; no bootstrap resample failed to cross):

  | Decoder | 3/5 | 5/7 | **7/9 (estimate)** |
  |---|---|---|---|
  | PyMatching | 0.01224 | 0.01179 | **0.01097** [0.01062, 0.01123] |
  | Union-Find | 0.01140 | 0.01112 | **0.01043** [0.01013, 0.01085] |

  The crossings drift down as d grows, so these are upper-leaning estimates.
- **Accuracy** (`python scripts/fig_surface_ler.py`). UF's logical error per round divided by PyMatching's, over the points where PyMatching made at least 100 errors:
  - surface code: 0.950–1.205 (25 points; worst d = 9, p = 6.0e-3)
  - repetition code: 0.859–1.099 (14 points)

  Counting points with only 10–99 PyMatching errors as well widens these to 0.364–1.205 and 0.721–1.714, which is the noise of small counts. At p = 0.01, d = 9 the per-round rates were:

  | Code | UF | PyMatching |
  |---|---|---|
  | surface | 1.83e-2 | 1.54e-2 |
  | repetition | 6.21e-6 | 6.09e-6 |
- **Timing** (`python scripts/decode_timing.py`, AMD Ryzen 7 7840HS, single-threaded, µs per round, mean of 3 repeats; the repeats agreed within about 2%):

  | p | d | UF | PyMatching | UF / PyMatching |
  |---|---|---|---|---|
  | 0.001 | 3 | 0.015 | 0.014 | 1.04 |
  | 0.001 | 5 | 0.084 | 0.060 | 1.40 |
  | 0.001 | 7 | 0.242 | 0.141 | 1.71 |
  | 0.001 | 9 | 0.546 | 0.266 | 2.05 |
  | 0.003 | 3 | 0.052 | 0.039 | 1.34 |
  | 0.003 | 5 | 0.364 | 0.198 | 1.83 |
  | 0.003 | 7 | 1.158 | 0.498 | 2.32 |
  | 0.003 | 9 | 2.726 | 0.923 | 2.96 |
  | 0.01 | 3 | 0.196 | 0.137 | 1.43 |
  | 0.01 | 5 | 1.973 | 0.912 | 2.16 |
  | 0.01 | 7 | 7.280 | 2.629 | 2.77 |
  | 0.01 | 9 | 18.451 | 5.349 | 3.45 |

  Our UF is slower than PyMatching v2 at every point, and the gap grows with d and p. Not yet investigated. One guess is that the smallest-step growth runs one round per growth event, rescanning every active frontier each time. Checking this (counting growth rounds per shot) would be a separate piece of work for Sai to decide on.
- **Graph checks:** surface-code DEMs for d = 3–9 at p = 1e-4 and 1e-2 convert with no errors, with the same edge count as PyMatching's graph (78, 502, 1558, 3534). At d = 3 and 5, only the half of the graph holding the round-1 (Z-type) detectors has edges that flip L0.
- **Qubit counts**, from the circuits: surface 17/49/97/161 (2d² − 1), repetition 5/9/13/17 (2d − 1).
- `pytest`: 52 passed (9 new: adapter, packing round trip, sinter end to end, per-round rate, crossing interpolation).
- `cargo fmt --check`, `cargo clippy -D warnings`, `cargo test` (19 passed), `maturin develop`, `ruff check .`: passed.
- CI: both jobs passed on the push of this phase (run 52994255519), on Python 3.11.

## Phase 4: Real data — loading and baseline — Complete (2026-12-31)

Steps 1 and 2 were done first, then work stopped for Sai's review of `docs/dataset_notes.md` before any loader was written. Sai approved the notes on 2026-12-31 by choosing "Approve, go on", the option that carried these answers to the three open questions:

1. The baseline covers the 130 surface-code experiments only.
2. ε is fitted separately for each of the 10 (distance, patch, basis) series.
3. Whether the pij DEMs become a comparison row is decided in Phase 5.

The loaders still read any folder, the repetition code included.

### Steps 1 and 2

- `scripts/download_google_2023.py`: downloads `google_qec3v5_experiment_data.zip` from Zenodo record 6804040 into `data/`.
  - It checks the MD5 `a7fd8b481c3087090093106382dc217d`, read from <https://zenodo.org/api/records/6804040>, and the record URL is in a comment.
  - It unpacks into `data/google_qec3v5_experiment_data/`, refusing any zip member that would land outside that folder.
  - If the download fails, it prints manual instructions.
  - Run on 2026-12-31: 315,490,804 bytes downloaded, MD5 matched, 2,095 entries unpacked. `data/` is git-ignored, so none of it is committed.
- Read `README.txt` in full, then inspected the files read-only from the scratchpad, without running anything from the dataset folder.
- `docs/dataset_notes.md`: folder structure, every file's meaning and format, the noise models and DEMs, the decoder predictions, consistency checks, README discrepancies, and three open questions.

### Checked facts the loaders will rely on

- 131 experiments: 104 at d = 3 (4 patches × 2 bases × 13 round counts), 26 at d = 5 (1 patch), and 1 repetition-code experiment at d = 25 with 50 rounds.
- Every b8 and 01 file has exactly the size that `properties.yml` implies.
- Stim's measurements-to-detections conversion reproduces `detection_events.b8` and `obs_flips_actual.01` bit for bit in all 131 experiments.
- All 393 DEMs decompose into components of 1 or 2 detectors, and every probability lies strictly between 0 and 0.5.

### Dependencies added

None. The download script uses only the standard library.

### Steps 3–5

- `python/realqec/datasets.py`: `list_experiments(root, code=None)`, `parse_folder_name`, `load_experiment(path) -> Experiment`. An `Experiment` holds:
  - `key`: code, basis, distance, rounds, centre, plus `key.patch`
  - `shots`, `num_detectors`
  - `circuit_ideal`, `circuit_noisy`
  - `detection_events`: bit-packed `uint8`, shape `(shots, ceil(detectors / 8))`
  - `obs_flips`: bool, shape `(shots,)`
  - `dems`: whichever of `circuit`, `pij_from_even_for_odd`, `pij_from_odd_for_even` are present
  - `predictions`: whichever of the four provided decoder files are present

  Every read is checked, and a mismatch raises `DatasetFormatError` naming the file:
  - folder name against `properties.yml`
  - b8 file sizes
  - zero padding bits
  - 01 line counts and contents
  - detector counts in the circuit and DEMs

  `properties.yml` is read with a small parser that accepts only flat `key: value` lines, so no YAML dependency is needed. All 131 real folders load and pass every check, in 3.5 s.
- `python/realqec/analysis.py`:
  - `logical_error_after_rounds`
  - `fit_error_per_round`: maximum likelihood with binomial counts, via `scipy.optimize.minimize_scalar`
  - `bootstrap_error_per_round`: each experiment's error count is redrawn from Binomial(shots, errors/shots), which is the same as resampling its shots with replacement
  - `paired_difference_z`: McNemar
- `scripts/google_baseline.py` writes:
  - `results/google_baseline_experiments.csv`
  - `results/google_eps.csv`
  - `results/google_baseline_meta.json`
  - `figures/google_logical_error_vs_rounds.png`
- `docs/learning_notes.md` §4.

### Files touched

`python/realqec/{datasets.py,analysis.py}`, `tests/{test_datasets.py,test_analysis.py}`, `scripts/{download_google_2023.py,google_baseline.py}`, `docs/{dataset_notes.md,learning_notes.md}`, the results and figure above, `pyproject.toml`, `README.md`, `IMPLEMENTATION_LOG.md`.

### Dependencies added

- `scipy` (≥ 1.11; 1.18.1 installed locally) as a declared runtime dependency, for the maximum-likelihood fit. The first push pinned `scipy>=1.18`, which needs Python ≥ 3.12; CI on Python 3.11 failed to install it (run 52996965379), which caught the bad pin, so the floor was lowered to 1.11. It was already installed through `sinter`; it is now declared because `analysis.py` imports it directly. It is listed in the plan's Tooling section.

### Key decisions

- **Fit:** maximum likelihood of the plan's one-parameter model over *all* 13 round counts in a series, including r = 1, with no offset term.
  - Fitting experiment by experiment shows ε rising from 0.008 at r = 1 to about 0.04 at r = 13–25 (d = 5, Z basis). The model is therefore an approximation, and the d = 5 fits visibly miss some curvature.
  - Leaving out early rounds, or adding an offset, would give different ε. **Open question for Sai.**
- **"Within statistical error"** is judged per experiment with the paired McNemar z, because both decoders see the same shots; |z| < 2 counts as within it.
- **Bootstrap:** 1000 resamples, seed 20261231, via the binomial shortcut (equivalent to resampling shots).
- **No comparison with the paper's reported ε.** The paper itself hasn't been read in this project yet, so no number from it is quoted. The reproduction target is the dataset's own PyMatching predictions, which the plan allows.

### Verification

- **Baseline reproduction** (`python scripts/google_baseline.py`, 19 s on 16 processes; 130 experiments, 6,500,000 shots):
  - Our PyMatching and the provided PyMatching predictions differ on 8,448 shots (0.13%).
  - Total errors: ours 1,861,332, provided 1,861,576.
  - Paired z: 2 experiments of 130 have |z| ≥ 2. They are `surface_code_bX_d3_r21_center_7_5`, z = 2.00 (20,187 vs 20,183 errors, 4 differing shots), and `surface_code_bX_d5_r15_center_5_5`, z = −2.34 (18,123 vs 18,146, 97 differing shots). At |z| ≥ 2, about 6 of 130 would be expected by chance if there were no real difference, so this counts as **reproduced within statistical error**. Nothing was tuned.
- **ε per series** (our PyMatching / the provided PyMatching file, with 95% bootstrap intervals; full table for all decoders in `results/google_eps.csv`):

  | d | Centre | Basis | ε ours | ε provided |
  |---|---|---|---|---|
  | 3 | (3,5) | X | 0.03802 [0.03777, 0.03828] | 0.03803 [0.03778, 0.03829] |
  | 3 | (3,5) | Z | 0.03810 [0.03784, 0.03833] | 0.03809 [0.03785, 0.03836] |
  | 3 | (5,3) | X | 0.03904 [0.03877, 0.03929] | 0.03904 [0.03879, 0.03928] |
  | 3 | (5,3) | Z | 0.03689 [0.03666, 0.03714] | 0.03689 [0.03665, 0.03714] |
  | 3 | (5,7) | X | 0.03606 [0.03582, 0.03629] | 0.03606 [0.03581, 0.03630] |
  | 3 | (5,7) | Z | 0.03766 [0.03741, 0.03792] | 0.03766 [0.03740, 0.03791] |
  | 3 | (7,5) | X | 0.03685 [0.03663, 0.03709] | 0.03685 [0.03660, 0.03710] |
  | 3 | (7,5) | Z | 0.03476 [0.03453, 0.03498] | 0.03476 [0.03455, 0.03498] |
  | 5 | (5,5) | X | 0.03865 [0.03838, 0.03891] | 0.03870 [0.03845, 0.03894] |
  | 5 | (5,5) | Z | 0.03658 [0.03635, 0.03681] | 0.03660 [0.03637, 0.03684] |

- **Mean ε over series** (from `results/google_eps.csv`):

  | Decoder | d = 3 | d = 5 |
  |---|---|---|
  | PyMatching (ours) | 0.0372 | 0.0376 |
  | correlated matching (provided) | 0.0331 | 0.0319 |
  | belief matching (provided) | 0.0299 | 0.0274 |
  | tensor network (provided) | 0.0289 | 0.0260 |

- `pytest`: 64 passed (12 new):
  - 9 loader tests on a synthetic fixture written in the real format, including a repetition-code fixture to test the padding check
  - 3 for the fit, the bootstrap and the paired z

  No dataset is downloaded in CI.
- `cargo fmt --check`, `cargo clippy -D warnings`, `cargo test` (19 passed), `maturin develop`, `ruff check .`: passed.
- CI: both jobs passed after the scipy fix (run 52997232928), on Python 3.11.

## Phase 5: Learned edge weights and held-out comparison — Complete except the SI1000 row (2026-12-31)

Step 1 is done. Work has stopped where the plan says to: Sai's OK on the contribution paragraph is needed before anything else is built. The fit of ε over all round counts stays as in Phase 4, as Sai chose when starting this phase.

### Done so far

- Read arXiv 2609.04557: Manor, Erhili and Jebbouri, "A Sim-to-Real Study of Surface-Code Decoder Benchmarking", v1, 3 September 2026, quant-ph.
  - Title, authors, date and category were checked against the abstract page.
  - The full v1 HTML text was read on 2026-12-31; the linked code repository was not read.
  - It uses only Willow data, leaves out Union-Find, and decodes Willow shots only with SI1000 weights. Its data-calibrated noise models are scored on synthetic samples.
- `docs/report.md` (new):
  - a summary of what that paper did and did not do;
  - a note that the 2023 dataset already ships Google's held-out pij DEMs, used only with Google's own decoders;
  - our contribution in one paragraph, scoped to "the two closest prior works we have read";
  - three open questions: whether the contribution is accepted, the SI1000 row, and the Google-pij comparison row.

### Decisions from Sai (2026-12-31)

Sai chose "OK, go on", the option that carried these answers:

- The contribution paragraph is approved.
- Row 3 (PyMatching with SI1000) stays empty until `ftqasm` provides SI1000.
- Google's pij DEMs are added as extra rows.

Sai also asked, mid-phase, for the repository to be made public. Before that, the tracked files were checked: no files from `data/`, no secret-like strings, 2 MB in total. `migikun474/realqec` has been public since 2026-12-31. It still has no licence file.

### Step 2: formulas checked against the source

- **Source:** Z. Chen, K. J. Satzinger et al. (Google Quantum AI), "Exponential suppression of bit or phase flip errors with repetitive error correction", Nature 595, 383–387 (2021), arXiv:2102.06132. The v1 HTML, which includes the supplement, was read on 2026-12-31. **The plan gives the title slightly wrong** ("…bit or phase errors with cyclic error correction"); `docs/report.md` uses the correct one.
- **Formula (A)** is identical to the paper's exact Eq. (S11).
  - Spot check: the paper's model (S10) with p_ij = 0.1, p_i = 0.2, p_j = 0.3 gives back 0.1.
  - The paper's main-text Eq. (2) and supplement Eq. (S13) are only the small-p approximation.
- **Formula (B)** is not written as a product in the paper. It is algebraically the same as the paper's boundary procedure (S14)–(S16), because 1 − 2(p + q − 2pq) = (1 − 2p)(1 − 2q). This was checked numerically.
- **Caveats the paper itself gives:**
  - The boundary procedure assumes uncorrelated edges.
  - Google "actually" used a slightly different, undescribed procedure.
  - Nothing is said about a negative square-root argument. We clip it to 0.49 and count it separately.

  Since (A) and (B) match the source, there was no conflict to stop for.

### Steps 2–6: built and run

- `python/realqec/pij.py`: `pair_probability`, `detection_statistics`, `estimate_edge_probabilities(graph, packed) -> (graph, ClipCounts)`.
  - Pair edges are estimated first; boundary edges are then solved from the product rule using the clipped pair estimates.
  - Clipping is to [1e-6, 0.49], counting low, high and no-real-solution cases separately.
- `python/realqec/dem_graph.py`: `graph_to_dem(graph)`, the inverse of `dem_to_matching_graph`, declaring every detector. This makes every decoder in the comparison come from a DEM in the same way.
- `scripts/google_heldout.py` writes:
  - `results/google_heldout_experiments.csv`
  - `results/google_heldout_eps.csv`
  - `results/google_edge_weights.csv`
  - `results/google_heldout_meta.json`
  - `figures/google_heldout_eps.png`
  - `figures/google_edge_weights.png`
- `docs/learning_notes.md` §5; `docs/report.md`: citation corrected.

### Files touched

`python/realqec/{pij.py,dem_graph.py}`, `tests/test_pij.py`, `scripts/google_heldout.py`, the results and figures above, `docs/{report.md,learning_notes.md}`, `README.md`, `IMPLEMENTATION_LOG.md`.

### Dependencies added

None.

### Key decisions

- **Split:** a random half split per experiment, seed `default_rng([50000, experiment index])`. Errors on A (weights from B) and on B (weights from A) are added, so the rate is the mean of the two halves.
- **Uniform weights:** every edge at p = 0.01. Only the fact that the weights are equal matters to either decoder.
- **Edge set:** always the circuit DEM's merged graph. Learned and uniform weights replace only the probabilities. Google's pij DEMs are used as shipped, each on the half it was not estimated from (odd/even), as their README recommends.
- **Bootstrap:** 1000 resamples, seed 20261231, over the decoded shots only. It **does not include the uncertainty from estimating the weights**, so the intervals are narrower than a full analysis would give.
- **Drift check** (optional in the plan): not run. The dataset has no timestamps or batch labels, and the README doesn't say the shot order is chronological.

### Verification

- `python scripts/google_heldout.py`: 132 s, 16 processes, 130 experiments, 6.5 M shots.
  - The `pm_noise_model` row equals Phase 4's PyMatching count in **130 of 130** experiments.
  - Half A vs half B total errors differ by 0.03% (UF) and 0.02% (MWPM).
- **Clipping:** 928 of 155,716 edge estimates (0.60%) were clipped, all low (estimate below 1e-6). None were clipped high or had no real solution. The most in any half was 27.
- **Mean ε over series:**

  | Decoder | d = 3 | d = 5 |
  |---|---|---|
  | 1 UF, uniform | 0.04350 | 0.04853 |
  | 2 MWPM, uniform | 0.04073 | 0.04768 |
  | 3 MWPM, SI1000 | not run (deferred) | not run |
  | 4 MWPM, noise-model DEM | 0.03717 | 0.03761 |
  | 5 UF, our p_ij | 0.03779 | 0.04095 |
  | 6 MWPM, our p_ij | 0.03658 | 0.03876 |
  | + MWPM, Google pij | 0.03605 | 0.03713 |
  | + UF, Google pij | 0.03722 | 0.03923 |

  Per-series values with 95% intervals are in `results/google_heldout_eps.csv`.
- **Per series (10):**
  - MWPM with our p_ij beats the noise-model DEM in 6 of 8 d = 3 series, and loses in (3,5) X, (3,5) Z and both d = 5 series.
  - Google's pij beats the noise-model DEM in all 10.
  - UF with learned weights beats UF with uniform weights in all 10.
- **Edge weights** (`surface_code_bZ_d5_r25_center_5_5`, from the even shots only, 2,742 edges): our estimates match Google's pij in the median (ratio 0.999), but scatter much more. The correlation of log10 p is 0.72 against Google's, against 0.95 between Google's and the noise model. That spread is what limits our weights at d = 5.
- `pytest`: 71 passed (7 new): the (S11) spot check, recovering known probabilities from simulated shots, the three clipping cases, and two `graph_to_dem` round trips.

### Review

Sai reviewed and approved the numbers above on 2026-12-31. Row 3 (SI1000) stays open until `ftqasm` Phase 5.
- CI: both jobs passed on the push of this phase (run 52999882640), on Python 3.11.

## Phase 6: Research note and polish — Complete (2027-01-01)

Sai approved the Phase 5 numbers on 2026-12-31, so Phase 5 is marked complete, except the SI1000 row.

### What was built

- `docs/report.md`: the research note.
  - Sections: question, summary, methods, results (simulation, hardware baseline, learned weights), relation to arXiv 2609.04557 (as approved in Phase 5), our contribution, limitations, next steps, reproducing.
  - Every table names the script and results file it comes from.
  - The Union-Find citation was checked against the paper: N. Delfosse and N. H. Nickerson, "Almost-linear time decoding algorithm for topological codes", Quantum 5, 595 (2021), arXiv:1709.06218. The note says our weighted, smallest-step growth adapts that paper's unweighted half-edge growth, as the plan specifies.
- `README.md`: quick start (setup, a decoding example that was run and works, the reproduce command), one headline figure (`figures/google_heldout_eps.png`), a two-sentence "What's new here", checks and layout.
- `scripts/reproduce_all.sh`: runs all eight scripts in order, and refuses to start if `realqec` isn't importable.
- `docs/learning_notes.md` §6.

### Files touched

`docs/{report.md,learning_notes.md}`, `README.md`, `scripts/reproduce_all.sh`, `IMPLEMENTATION_LOG.md`.

### Dependencies added

None.

### Clean-checkout reproduction (2027-01-01)

- **Command:** `git clone` of commit 01b6f75 into the scratchpad, then a new venv, `pip install maturin`, `maturin develop --extras dev` (27 s, release profile), then `bash scripts/reproduce_all.sh`.
- **Result:** exit 0, **4,727 s** in total. That includes downloading and checking the 315.5 MB dataset (136 s).
- **Per script:**

  | Script | Time |
  |---|---|
  | `fig_rep_threshold` | 6 s |
  | `fig_rep_uf_vs_mwpm` | 80 s |
  | `fig_surface_ler` | **4,238 s** |
  | `surface_threshold` | 103 s |
  | `decode_timing` | 23 s |
  | `download_google_2023` | 136 s |
  | `google_baseline` | 17 s |
  | `google_heldout` | 124 s |
- **The `fig_surface_ler` time is explained by the laptop sleeping.** The system journal shows a suspend at 2026-12-31 22:11:34, about a minute into that script, and a resume at 23:19:18: 4,064 s asleep. The actual running time was therefore about 174 s for that script, and **about 663 s (11 minutes) for the whole reproduction**, in line with the README's "about 10 minutes".
  - Re-timed on 2027-01-01 in the same clean clone: `fig_surface_ler.py` took 133 s, the same as in Phase 3.
  - That run was with the power profile still set to `low-power`, so the power profile is not a factor.
- **Comparison with the committed results:**
  - **Seeded, byte-identical (7 of 7):** `rep_uf_vs_mwpm.csv`, `rep_uf_vs_mwpm_p001.csv`, `google_baseline_experiments.csv`, `google_eps.csv`, `google_heldout_experiments.csv`, `google_heldout_eps.csv`, `google_edge_weights.csv`.
  - **sinter, statistical**, using a z-score per task on error rates:

    | File | Tasks | |z| > 2 | |z| > 3 | Max |z| |
    |---|---|---|---|---|
    | `rep_code_threshold.csv` | 120 | 3 | 0 | 2.59 |
    | `surface_ler.csv` | 122 with errors | 8 | 0 | 2.66 |
    | `surface_threshold_sweep.csv` | 88 | 6 | 0 | 2.99 |

    Consistent with sampling noise.
  - **Thresholds:** all 6 re-estimated crossings lie inside the committed 95% intervals. The d = 7/9 crossings came out at 0.01068 for PyMatching (committed 0.01097) and 0.01016 for UF (committed 0.01043).
  - **Timing:** the clean-run times are 0.92–1.07× the committed ones.
- The committed results are kept as they are: they are the ones the report's numbers come from.

### Verification

- `cargo fmt --check`, `cargo clippy -D warnings`, `cargo test` (19 passed), `maturin develop`, `pytest` (71 passed), `ruff check .`: passed.

### Review

Sai approved `docs/report.md` on 2027-01-01.

### Still open across the project

- SI1000: the Phase 3 benchmarks and Phase 5 row 3 wait on `ftqasm` Phase 5.
- No licence file yet (Sai's choice).
- Stretch phases S1–S3 are only started if Sai asks.
- CI: both jobs passed on the push of this phase (run 53033004948), on Python 3.11.

## Follow-ups: licence, SI1000, stretch phases — 2027-01-01

Sai asked to "finish" the open items. Asked together (2027-01-01), Sai chose:
- licence: **MIT**;
- SI1000: **implement it here from the paper**;
- check-ins: **a summary after each phase, carrying on unless a decision or a failure needs Sai**.

### Licence

`LICENSE` (MIT, © 2026 Amirishetty Sai Vignesh). `license = "MIT"` is set in the Cargo workspace (inherited by both crates) and in `pyproject.toml`, with `license-files`. The README has a licence section noting that the Google dataset (CC-BY-4.0) is downloaded, not redistributed.

### SI1000 (Phase 3 step 3 and Phase 5 row 3)

- **Why not ftqasm's.** When this started, `ftqasm`'s log showed its Phase 5 complete, with an SI1000 model. Sai's answer had assumed it wasn't there yet. The plan prefers ftqasm's model, but ftqasm is a **private** repository and realqec is public. Depending on it would break CI and stop anyone else reproducing the results. So SI1000 is implemented in realqec, as Sai chose, and checked against both the paper and ftqasm's rates.
- **Source check.** C. Gidney, M. Newman, A. Fowler and M. Broughton, "A Fault-Tolerant Honeycomb Memory", Quantum 5, 605 (2021), arXiv:2108.10457. The v2 HTML was read on 2027-01-01.
  - Table 2's SI1000 column is CZ(p), AnyClifford1(p/10), InitZ(2p), MZ(5p), Idle(p/10), ResonatorIdle(2p). This matches ftqasm's `docs/design.md`.
  - Table 1 says the rules stack.
  - Table 1 does not define "CZ(p)" itself. It is read as AnyClifford2 applied to CZ (a two-qubit depolarizing channel after the gate), as ftqasm does.
- **`python/realqec/si1000.py`:**
  - `add_si1000_noise(circuit, p)` adds the model to a noiseless circuit, using TICK-delimited time steps.
  - CX becomes H·CZ·H in three time steps, with no H cancellation, so the circuits are longer than CZ-native designs.
  - A sweep-controlled CX is treated as an X gate on its target.
  - It rejects gates outside the gate set, noisy input, and p outside [0, 0.2].
  - `expected_detection_fraction(dem)` and `fit_si1000_strength(circuit, fraction)` support the fit below.
  - `sim.surface_si1000_circuit`.
- **Tests:** 13 in `tests/test_si1000.py`:
  - exact noisy circuits for the rates, Idle/ResonatorIdle stacking and MR;
  - the CX decomposition's tableau, and the sweep-controlled CX;
  - rejections;
  - a noiseless surface code giving no detections;
  - the expected detection fraction against sampling;
  - the fit recovering the p that generated the data (within 5%).
- **Phase 3, SI1000** (`scripts/surface_si1000.py`, 177 s, 362,428,413 shots):
  - The plan's main grid (10 p from 1e-4 to 1e-2) plus a dense grid from 0.004 to 0.010, chosen after a range-finding run, d = 3–9, both decoders.
  - d = 7/9 threshold:

    | Decoder | Crossing p | 95% interval |
    |---|---|---|
    | PyMatching | 0.00659 | [0.00636, 0.00682] |
    | UF | 0.00613 | [0.00587, 0.00640] |

  - UF ÷ PyMatching per round, at points with at least 100 PyMatching errors: 0.91–1.25 (29 points).
  - Outputs: `results/surface_si1000_*.csv`, `figures/surface_si1000.png`. `analysis.bootstrap_crossing` was added, with a test.
- **Phase 5 row 3, PyMatching with SI1000 at a fitted p** (`scripts/google_heldout.py`, 151 s).
  - **How p is fitted.** The plan says "at a fitted p" without saying fitted to what. The choice made, in line with the rest of Phase 5, uses no observable flips and is held out. For each half of each experiment, p is chosen so that Google's own `circuit_ideal.stim` with SI1000 added predicts the half's mean detection fraction (from the DEM, by bisection in ln p). PyMatching built from that circuit then decodes the other half. **Flagged for Sai.**
  - **Fitted p:** 0.00406–0.00587, median 0.00538.
  - **Mean ε:** 0.03768 (d = 3) and 0.03813 (d = 5). That beats uniform weights in 10 of 10 series and the dataset's noise-model DEM in 3 of 10.
  - **Unchanged:** every earlier column of `google_heldout_experiments.csv`, every earlier ε, and `google_edge_weights.csv`.
  - **Changed:** the earlier rows' bootstrap intervals moved by at most 9% of their width (median 4%), because the new row takes draws from the same seeded generator.

### S3: multi-threaded `decode_batch`

- **`UFDecoder.decode_batch(packed, threads=1)`.**
  - `threads=1` (the default) is unchanged and single-threaded, so the Phase 3 timings keep their meaning. `0` means one thread per CPU.
  - Built on rayon `par_chunks_exact` + `map_init`: each worker clones the decoder (`Decoder` now derives `Clone`), so `decode` stays allocation-free.
  - The pool is built per call. The code is in `uf_py`; `uf_decoder` keeps no dependencies.
- **Dependency:** `rayon` 1.12, in `uf_py` only, for the work-stealing thread pool.
- **Tests:** threaded results equal single-threaded ones for 0, 2 and 4 threads; a negative count is rejected.
- **Scaling** (`scripts/decode_threads.py`, 121 s, d = 9 surface code, 100,000 seeded shots, 3 repeats; predictions identical to single-threaded in every run):

  | Threads | p = 0.001 | p = 0.01 |
  |---|---|---|
  | 2 | 1.98× | 1.98× |
  | 4 | 3.95× | 3.94× |
  | 8 | 6.95× | 7.48× |
  | 16 | 8.19× | 8.89× |

  The 7840HS has 8 cores and 16 hardware threads, so going past 8 adds little. Outputs: `results/decode_threads.csv`, `figures/decode_threads.png`.

### S2: XZZX vs CSS under Z-biased noise

- **`python/realqec/biased.py`.**
  - Bias η = p_Z / (p_X + p_Y).
  - The XZZX code is the CSS rotated code with H on the data qubits where (x + y)/2 is odd (one diagonal of every plaquette, which is tested).
  - Z-biased noise on XZZX is therefore simulated exactly as the CSS circuit with p_X and p_Z swapped on that sublattice. Circuits come from Stim's verified CSS generators.
  - Noise is on data qubits only (code capacity, one round).
  - Both bases are run, and the combined failure is 1 − (1 − P_X)(1 − P_Z). A single basis would hide most of the CSS code's Z-error failures.
- **Tests:** 5, including CSS = XZZX for unbiased noise, and decoded XZZX failing under half as often as CSS at η = 100, p = 0.15.
- **Results** (`scripts/biased_xzzx.py`, 89 s; d = 3–9; 14 p from 0.03 to 0.49; up to 2 million shots and 20,000 errors per point). d = 7/9 crossing of the combined failure:

  | η | CSS, PyMatching | XZZX, PyMatching | CSS, UF | XZZX, UF |
  |---|---|---|---|---|
  | 1 | 0.148 [0.143, 0.153] | 0.163 [0.159, 0.169] | 0.153 [0.148, 0.157] | 0.161 [0.157, 0.168] |
  | 10 | 0.101 [0.098, 0.105] | 0.274 [0.265, 0.282] | 0.099 [0.096, 0.102] | 0.266 [0.256, 0.275] |
  | 100 | 0.098 [0.096, 0.101] | 0.486 [0.452, 0.489] | 0.098 [0.095, 0.100] | none below 0.49 |

  - At η = 100, XZZX sits at the top of the measurable range (every edge probability must stay below 0.5). 414 (PyMatching) and 909 (UF) of the 1,000 resamples found no crossing below 0.49, so that threshold is only "≥ about 0.45".
  - Earlier runs with 2,000 errors per point and a grid ending at 0.45 could not resolve these crossings, which is why the limits were raised.
  - Outputs: `results/biased_xzzx*.{csv,json}`, `figures/biased_xzzx.png`.

### S1: Willow data (first look, before the download was approved)

- Zenodo 13273331, "Data for 'Quantum error correction below the surface code threshold'", Google Quantum AI, CC-BY-4.0, 2024-08-26, version 1.0.0. Read from <https://zenodo.org/api/records/13273331>.
- Four archives, 112.5 GB in total:

  | Archive | Size | MD5 |
  |---|---|---|
  | `google_105Q_surface_code_d3_d5_d7.zip` | 5.72 GB | `21fa6ad35b395d838ebcdbc92e364a12` |
  | `google_72Q_surface_code_d3_d5_set2.zip` | 11.6 GB | |
  | `google_72Q_surface_code_d3_d5_set1.zip` | 30.2 GB | |
  | `google_72Q_repetition_code_d29.zip` | 65.0 GB | |

- The smallest is over CLAUDE.md's 1 GB limit, so nothing was downloaded. Waiting for Sai's OK; the disk has 125 GB free.

### Verification

- `pytest`: 94 passed (23 new: 13 SI1000, 5 biased, 3 threading, 2 analysis).
- `cargo fmt --check`, `cargo clippy -D warnings`, `cargo test` (19 passed), `maturin develop`, `ruff check .`, `ruff format --check .`: passed.
- CI: both jobs passed on the push of these follow-ups (run 53042096433), on Python 3.11.

## S1: Willow data — Complete (2027-01-01)

Sai OK'd downloading the 5.7 GB archive ("Willow the data vro").

### What was built

- **`scripts/download_willow.py`.** It fetches only the smallest archive, `google_105Q_surface_code_d3_d5_d7.zip` (5,716,907,033 bytes), and checks its MD5 (`21fa6ad35b395d838ebcdbc92e364a12`, from the Zenodo record). It unpacks it safely into `data/` (git-ignored).
  - Run: 1,513 s, MD5 matched, 9,959 entries, 12 GB unpacked.
  - The machine was kept awake for the long jobs (app keep-awake).
- **`docs/willow_notes.md`,** written from the archive's own README (read in full) and read-only checks:
  - 420 folders: 14 patches (9 × d = 3, 4 × d = 5, 1 × d = 7) × X/Z × 15 round counts (1–250), 50,000 shots each.
  - Every b8 file has the size its circuit implies.
  - m2d reproduces the stored detection events and observables in 56 of 56 folders checked.
  - The code is the **XZZX** surface code.
  - There is **no plain-PyMatching pathway** to reproduce; Google ships correlated matching, Harmony and Libra.
  - The README independently confirms the 2023 paper's citation (Nature 614, 676–681 (2023)).
- **Google's SI1000 file compared with `realqec.si1000`,** on the same circuit:
  - They agree on CZ, measurement and reset counts.
  - They differ on ResonatorIdle (293 vs our 480 qubit-steps) and Idle, and Google's file adds a p-depolarization after each measurement, which isn't in Table 2.
  - Google's expected detection fraction is 0.0277 against our 0.0315.
  - Our implementation is kept as the paper's literal reading; for Willow, Google's own file is the SI1000 prior.
- **`datasets.py`:** `parse_willow_path`, `list_willow_experiments`, and `load_willow_experiment(path, with_dems=True)`, returning the same `Experiment` type with metadata checks. All 420 real folders load (11.4 s without DEMs). Four new tests use a synthetic folder tree.
- **`pij.py`: per-edge statistics.**
  - The dense detector × detector matrix (12,000² at d = 7, r = 250) is replaced by per-detector packed bitsets with AND + popcount (`np.bitwise_count`), done in chunks.
  - A test checks it equals the dense computation exactly.
  - Rerunning `scripts/google_heldout.py` afterwards reproduced every 2023 CSV and figure **byte for byte** (143 s).
- **`scripts/willow_heldout.py`** (`--plot-only` redraws from the CSV). Rows:
  - PyMatching and UF with Google's SI1000 prior;
  - PyMatching and UF with our p_ij weights, held out on random halves;
  - PyMatching with Google's RL-optimised prior;
  - every provided pathway.

  ε is fitted per (patch, basis) over the 15 round counts; Λ_3/5 and Λ_5/7 are the ratios of mean ε.
- **`reproduce_all.sh`:** Willow runs only with `WILLOW=1`.

### Key decisions

- **Learned-weight graph:** the edges of Google's SI1000 DEM; only the probabilities change.
- **RL prior caveat:** Google optimised it on "13-cycle calibration data", which may include this archive's r13 shots. So the PyMatching + RL prior row is **not guaranteed held out**. Our p_ij rows always are.
- **Libra:** its predictions exist in 364 of 420 folders, so it is left out of the ε fits, which need full series.
- **Workers:** 8 rather than 16, because of the laptop's 14 GB of memory.

### Verification

- `python scripts/willow_heldout.py`: 4,542 s, 8 workers, 420 experiments, 21,000,000 shots.
- **Clipping:** 3,194 of 6,622,328 edge estimates (0.05%) were clipped.
- **Mean ε per distance, and Λ** (`results/willow_lambda.csv`):

  | Decoder, prior | ε d = 3 | ε d = 5 | ε d = 7 | Λ 3/5 | Λ 5/7 |
  |---|---|---|---|---|---|
  | UF, SI1000 | 0.01027 | 0.00700 | 0.00459 | 1.47 | 1.53 |
  | MWPM, SI1000 | 0.01025 | 0.00674 | 0.00424 | 1.52 | 1.59 |
  | MWPM, Google RL prior* | 0.00975 | 0.00644 | 0.00412 | 1.51 | 1.56 |
  | UF, our p_ij | 0.00997 | 0.00671 | 0.00447 | 1.49 | 1.50 |
  | MWPM, our p_ij | 0.00971 | 0.00635 | 0.00405 | 1.53 | 1.57 |
  | Google correlated matching, SI1000 | 0.00834 | 0.00439 | 0.00227 | 1.90 | 1.94 |
  | Google correlated matching, RL | 0.00759 | 0.00403 | 0.00208 | 1.89 | 1.93 |
  | Google Harmony, SI1000 | 0.00779 | 0.00403 | 0.00210 | 1.93 | 1.92 |
  | Google Harmony, RL | 0.00732 | 0.00381 | 0.00200 | 1.92 | 1.90 |

- **Per series (28):**
  - our p_ij beats the SI1000 prior in 27 of 28 for MWPM and 25 of 28 for UF;
  - MWPM with our p_ij beats MWPM with Google's RL prior in 19 of 28;
  - UF with our p_ij beats MWPM with the SI1000 prior in 19 of 28;
  - MWPM with the SI1000 prior never beats Google's correlated matching with the same prior (0 of 28).
- `pytest`: 99 passed. `cargo fmt --check`, `cargo clippy -D warnings`, `cargo test` (19), `ruff check .`, `ruff format --check .`: passed.
- CI: both jobs passed on the push of S1 (run 53056111175), on Python 3.11.

## Union-Find speed: profile and a first fix — 2027-01-01

Sai said "continue" after everything in the plan was complete. The report's first next step was chosen: UF is slower than PyMatching.

### Profile

An instrumented copy of the decoder (scratchpad only, not committed) timed each phase of `decode` on 20,000 shots per case:

| Case | Defects per shot | Rounds per shot | Frontier nodes per shot | Edge visits per shot | Time share |
|---|---|---|---|---|---|
| d = 9, p = 0.001 | 11.9 | 5.6 | 42 | 402 | step 34%, grow 28%, peel 11% |
| d = 9, p = 0.01 | 102.8 | 44.7 | 1,684 | 16,674 | step 46%, grow 41%, peel 4% |
| d = 5, p = 0.01 | 15.4 | 10.8 | 95 | 773 | step 37%, grow 33% |

Frontier nodes and edge visits are counted in the step-finding walk only.

### Fix

`smallest_step` now records each edge leaving an active cluster (once per active end) in a new preallocated buffer, `growing` (capacity 2 × edges). `grow_active_clusters` replays that buffer instead of walking the frontiers again and calling `find` on every edge. The buffer holds the same edges in the same order, so the algorithm is unchanged. The work-list capacity test now includes `growing`.

### Verification

- **Identical predictions:** in 10 of 10 reference problems (250,000 shots in total), against predictions saved from the previous build before the change:
  - the surface code at d = 3–9 under uniform noise;
  - the surface code at d = 7 under SI1000;
  - the repetition code under three noise models;
  - a Google 2023 experiment;
  - a Willow d = 7 experiment.

  So no committed UF result changes.
- **Speed:** `scripts/decode_timing.py` was rerun on an idle machine. UF is 1.05–1.24× faster than before. UF ÷ PyMatching per round now ranges from 0.97 (d = 3, p = 0.001) to 2.73 (d = 9, p = 0.01); it was 1.04–3.45.
- **Threads:** `scripts/decode_threads.py` was rerun with the faster decoder:

  | Threads | p = 0.001 | p = 0.01 |
  |---|---|---|
  | 8 | 5.72× | 7.16× |
  | 16 | 7.20× | 8.47× |

  The committed results and figures were updated, and the report and learning notes now use the new numbers.
- **Not done:** event-driven growth (an indexed priority queue of edge completion times, updating only changed clusters). It could remove most of the remaining cost, but it can change tie-breaking between equally good corrections, so every seeded UF result (including the 76-minute Willow run) would need regenerating. It is listed as the next step.
- `cargo fmt --check`, `cargo clippy -D warnings`, `cargo test` (19), `maturin develop`, `pytest` (99), `ruff check .`: passed.
- CI: both jobs passed (run 53123384278), on Python 3.11.

## Event-driven Union-Find growth: tried, not merged — 2027-01-01

Sai approved trying event-driven growth and regenerating the results if needed.

### What was built (branch `experiment/event-driven-growth`, pushed, not merged)

- Each edge stores (growth, time, rate), where the rate is its number of active ends. An indexed binary min-heap holds (completion time, edge), with the edge index breaking ties. It is sized to the number of edges, so it never allocates.
- A round jumps to the earliest completion time and fuses every edge completing then. This is the same rule as the round-based decoder, so the set of fully grown edges is the same.
- Rates are updated only where they can have changed:
  - at the frontier nodes of the smaller side of each merge;
  - across the whole frontier of a surviving cluster whose active status flipped.

### Verification

- All 19 Rust tests passed, including the property tests and the no-growth work-list test, which was extended to the heap and the new buffers.
- **Predictions identical** to the current decoder in 10 of 10 reference problems (250,000 shots). Only the merge order changes, and in practice that never changed a correction.

### Result: slower, so not merged

`scripts/decode_timing.py`, µs per shot for UF:

| p | d | round-based + replay (main) | event-driven |
|---|---|---|---|
| 0.001 | 3 | 0.04 | 0.08 |
| 0.001 | 9 | 4.45 | 8.01 |
| 0.003 | 9 | 21.01 | 27.39 |
| 0.01 | 7 | 42.43 | 43.79 |
| 0.01 | 9 | 137.31 | 114.02 |

The event-driven version is slower in 11 of 12 settings and faster only at d = 9, p = 0.01 (by 17%).
- **Why:** every rate change costs a heap operation (log n), and a cluster that goes inactive must have all its edges switched off. The round-based decoder simply stops visiting inactive clusters, at no cost.
- **A better design** would keep a clock per cluster, counting how long it has been active, so that deactivation costs nothing. That is left as future work.
- **Outcome:** `main` keeps the round-based decoder with the replay fix, and every committed result stays as it is. The timing files overwritten during the experiment were restored from git.
