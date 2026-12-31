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

## §1 Repetition code: detectors, rounds, matching graphs and thresholds

**What this phase does.** It simulates the simplest quantum error-correcting code, the repetition code, with Stim, and decodes it with PyMatching. It also writes `dem_graph.py`, which turns Stim's list of possible errors into the graph that a matching decoder works on. Phase 2's Union-Find decoder will read exactly this graph.

**The one idea to explain in an interview.** A decoder never sees errors, only *detectors* that fire. Each possible error is an *edge* between the detectors it would fire. Decoding means finding the most likely set of edges whose endpoints are exactly the fired detectors, then asking whether that set crosses the logical observable an odd number of times.

### The circuit

Stim's `repetition_code:memory` circuit for distance d has d **data qubits** (even indices 0, 2, 4, …) holding the encoded bit, and d − 1 **measure qubits** (odd indices) between them. Each round, measure qubit 1 learns the parity of data qubits 0 and 2 (via two CNOTs), measure qubit 3 the parity of 2 and 4, and so on. A parity reading of 1 means the neighbours disagree, so something flipped. At the end, every data qubit is measured directly. The **logical observable** is the final value of the last data qubit.

The repetition code only protects against bit flips (X errors). That is enough to learn decoding. Phase 3 adds phase flips with the surface code.

### What a detector is

A **detector** is a set of measurement results whose XOR is always 0 if no error happened. In this circuit:

- in round 1, each parity measurement is a detector on its own (the qubits start in 0, so every parity is 0);
- in later rounds, a detector is *this round's parity XOR last round's parity of the same pair*, so it fires only when something *changed*;
- at the end, a detector compares the parity of two measured data qubits with the last parity measurement.

A detector that fires is called a **defect**.

### Why measurement errors force several rounds

Suppose measure qubit 1 reads 1 in a single round. Either one of its data neighbours really flipped, or the measurement itself was wrong. From one round, the two cases look the same.

With repeated rounds they look different:

- A **data flip** changes the parity permanently. Two *neighbouring* detectors fire in the *same* round: a **space-like** pair.
- A **measurement flip** is a one-off. The same parity check fires in *two consecutive* rounds (wrong, then back to normal): a **time-like** pair.

So the decoder needs a history of rounds to tell the two cases apart. It needs about d rounds so that the time direction is protected as well as the space direction. Hence rounds = d.

### What the matching graph's nodes and edges mean

`circuit.detector_error_model(decompose_errors=True)` lists every independent error mechanism with its probability and the detectors (`D…`) and observables (`L…`) it flips. `dem_to_matching_graph` turns that list into:

- **nodes:** the detectors, plus one extra **boundary** node;
- **edges** `(u, v, p, obs_mask)`: one error that fires detectors u and v. If an error fires only *one* detector (a flip on an end qubit of the chain has only one neighbouring check), the other end is the boundary. `obs_mask` records which logical observables the error flips.
- If two mechanisms fire the same pair, they become one edge. The edge "happens" if an odd number of them occur: p = p₁(1 − p₂) + p₂(1 − p₁).

### Tiny worked example (d = 3, p = 0.01, phenomenological noise)

Six lines of the d = 3 DEM:

```
error(0.006667) D0 D1      data qubit 2 flips before round 1
error(0.006667) D1 L0      data qubit 4 flips before round 1
error(0.01)     D0 D2      measure qubit 1 misreads in round 1
detector(1, 0) D0          measure qubit 1, round 1
detector(3, 0) D1          measure qubit 3, round 1
detector(1, 0) D2          measure qubit 1, round 2 (vs round 1)
```

The data flip has probability 0.00667, not 0.01. The noise is depolarizing: X, Y and Z each happen with probability p/3, and only X and Y flip a bit, so 2p/3 = 0.00667.

1. **Data qubit 2 flips.** Both of its checks fire in round 1, so the defects are {D0, D1}. The cheapest explanation is the edge D0–D1, with `obs_mask = 0`, so the prediction is *no logical flip*. That is correct: qubit 2 is not the observable qubit.
2. **Data qubit 4 flips.** Only its one check fires, so the defect is {D1}. The cheapest explanation is the boundary edge D1–boundary, with `obs_mask = 1` (L0), so the prediction is *logical flipped*. That is also correct: qubit 4 is the observable.
3. **Measure qubit 1 misreads once.** D0 fires (round 1 reads 1), and so does D2 (round 2 reads 0, which differs from round 1). The time-like edge D0–D2 explains it, with no logical flip.

### What a threshold is

![Repetition-code logical error rate vs p](../figures/rep_code_threshold.png)

*Produced by `scripts/fig_rep_threshold.py`; data in `results/rep_code_threshold.csv`. Logical error rate is per shot, over d rounds.*

Increasing d adds qubits, and each one is another place for errors. It also means more errors are needed to fool the decoder. Which effect wins depends on p:

- **below the threshold**, each step up in d *divides* the logical error rate, and the curves fan out (look at p = 0.02);
- **above the threshold**, bigger codes do *worse*, because errors pile up faster than the code can correct them;
- **the threshold** is the p where the curves for different d cross.

Reading the crossings off the figure by eye: about 0.12–0.16 for phenomenological noise and about 0.05–0.06 for circuit-level noise. Circuit-level noise has more places for errors to enter (every gate and reset), so its threshold is lower. In the code-capacity panel, the curves only come together near 0.4–0.5, where every distance fails about half the time. These are rough visual readings, not fitted estimates; Phase 3 defines the method for estimating thresholds properly.
