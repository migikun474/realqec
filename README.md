# realqec

A Union-Find decoder for quantum error correction, written in Rust with Python bindings. It is benchmarked under simulated noise models of increasing realism and then used to decode Google's published surface-code hardware data, including with edge weights learned from that data.

**Status:** Phase 5 built and run (learned edge weights, held-out comparison on Google 2023 data); waiting for review. Phase 3's SI1000 benchmarks wait on `ftqasm`.

![Repetition-code logical error rate vs p](figures/rep_code_threshold.png)

See [`IMPLEMENTATION_PLAN.md`](IMPLEMENTATION_PLAN.md) for the plan and [`IMPLEMENTATION_LOG.md`](IMPLEMENTATION_LOG.md) for progress.

## Quick start

Requires a stable Rust toolchain and Python 3.11 or newer.

```bash
python -m venv .venv
source .venv/bin/activate
pip install maturin
maturin develop --extras dev
python -c "import realqec; print(realqec.__version__)"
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
| `python/realqec/` | The Python package |
| `scripts/` | One script per figure or table |
| `tests/` | pytest suite |
| `results/`, `figures/` | Script outputs |
| `data/` | Downloaded datasets (git-ignored) |
| `docs/` | Learning notes, dataset notes, report |
