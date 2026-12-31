# Learning notes

## §0 Scaffold: how Rust and Python fit together

**What this phase does.** It sets up two Rust crates and one Python package. `uf_decoder` is ordinary Rust: it will hold the decoder and knows nothing about Python. `uf_py` is a thin wrapper that uses PyO3 to compile into a Python extension module, `realqec._core` (a `.so` file on Linux). `maturin develop` compiles that wrapper and installs it into the active virtual environment next to the pure-Python files in `python/realqec/`.

**The one idea to explain in an interview.** The decoder's core is kept free of Python so that it can be tested and benchmarked with `cargo` alone, and the binding layer only converts types. That keeps the hot loop in Rust and keeps the Python side free to use Stim, sinter and NumPy.

**A tiny worked example.** The version string is defined once, in the workspace `Cargo.toml` (`0.1.0`). It flows like this:

1. `uf_decoder::VERSION` reads it at compile time with `env!("CARGO_PKG_VERSION")`.
2. `uf_py` adds it to the extension module as `_core.__version__`.
3. `python/realqec/__init__.py` re-exports it as `realqec.__version__`.
4. maturin also reads it from `Cargo.toml` for the package metadata (`dynamic = ["version"]` in `pyproject.toml`).

So `python -c "import realqec; print(realqec.__version__)"` printing `0.1.0` proves that the Rust extension was built, installed and imported.
