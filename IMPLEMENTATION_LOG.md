# Implementation log

The source of truth for what is done. One entry per phase.

| Phase | Status |
|---|---|
| 0. Scaffold | Complete (2026-12-31) |
| 1. Repetition code, simulated | Complete (2026-12-31) |
| 2. Union-Find decoder in Rust | Not started |
| 3. Surface code benchmarks | Not started |
| 4. Real data: loading and baseline | Not started |
| 5. Learned edge weights and held-out comparison | Not started |
| 6. Research note and polish | Not started |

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
