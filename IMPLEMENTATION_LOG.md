# Implementation log

The source of truth for what is done. One entry per phase.

| Phase | Status |
|---|---|
| 0. Scaffold | Complete (2026-12-31) |
| 1. Repetition code, simulated | Not started |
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
