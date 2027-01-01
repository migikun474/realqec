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

## §2 The Union-Find decoder

**What this phase does.** It writes our own decoder in Rust (`crates/uf_decoder`) and makes it callable from Python as `realqec.UFDecoder`. It takes the matching graph from §1 and a list of fired detectors, and returns which logical observables it thinks were flipped. It is then compared with PyMatching on the same shots.

**The one idea to explain in an interview.** PyMatching finds the minimum-weight explanation exactly. Union-Find gets close to it much more cheaply. It grows a *cluster* around each fired detector, and merges clusters when they touch. A cluster stops growing as soon as it can explain itself: it holds an even number of defects (they can pair up inside it), or it touches the boundary (a lone defect can pair with the boundary). Then any explanation inside each cluster will do, and peeling a spanning tree finds one in linear time. The name comes from the *union-find* data structure that tracks which cluster each node is in. With union by size and path compression, a lookup costs almost O(1).

### Edge weights

Each edge gets an integer weight w = round(1000 · ln((1 − p) / p)):

- a likely error (large p) gets a light edge, and an unlikely one a heavy edge;
- adding the weights along a path is the same as multiplying the probabilities, so the lightest explanation is the most likely one (for independent errors);
- the factor 1000 keeps three decimal places of ln((1 − p) / p) in an integer;
- p ≥ 0.5 would give a weight ≤ 0, so such edges are rejected, and weights are at least 1.

For example, p = 0.01 gives 1000 · ln 99 ≈ 4595.

### Growth, one round at a time

A cluster is **active** while it has an odd number of defects and does not touch the boundary. Each round:

1. Look at every edge leaving an active cluster. If the cluster on the other side is also active, the edge grows from both ends (rate 2); otherwise from one (rate 1).
2. Pick the **smallest step** that will fully grow at least one of those edges: the minimum of `ceil(remaining / rate)`.
3. Grow every one of those edges by that step from each active side.
4. **Fuse** the clusters at both ends of every edge that is now fully grown.

The process stops when no cluster is active. Jumping straight to the next "edge becomes fully grown" event is what keeps the number of rounds small, even though the weights are in the thousands.

### Peeling

Inside each cluster, take a spanning tree of the fully grown edges. Clusters that touch the boundary are rooted at the boundary. Walk the tree from the leaves inwards. When a node holds a defect, put its tree edge in the correction and pass the defect up to its parent. Every defect gets paired: with another defect, or with the boundary at the root. The answer is the XOR of the correction edges' observable masks.

### Tiny worked example

A chain `boundary –30– D0 –10– D1 –10– D2 –30– boundary`, with defects at D0 and D2:

1. **Round 1.** The active clusters are {D0} and {D2}. Their edges D0–D1 and D1–D2 each lead to the untouched node D1, so each grows at rate 1 and needs 10. The boundary edges need 30. So the smallest step is 10.
2. Both inner edges become fully grown, and D0, D1 and D2 fuse into one cluster with two defects: even, so no longer active. **Growth stops.** The boundary edges grew to 10 out of 30, which doesn't matter.
3. **Peeling.** The tree is D0 – D1 – D2. D2 is a leaf holding a defect, so D1–D2 goes in the correction and the defect moves to D1. D1 now holds a defect, so D0–D1 goes in, and the defect moves to D0. It cancels with D0's own defect.
4. **Answer.** The correction is {D0–D1, D1–D2}, weight 20, rather than the two boundary edges, weight 60. Neither inner edge flips the observable, so the prediction is 0.

If the defects were D0 and D1 instead, both ends of D0–D1 would be active. The edge would grow from both sides and be fully grown after `ceil(10 / 2) = 5`.

### How close is it to PyMatching?

![Union-Find vs PyMatching on the repetition code](../figures/rep_uf_vs_mwpm.png)

*Produced by `scripts/fig_rep_uf_vs_mwpm.py`; both decoders see the same seeded shots.*

On these repetition-code circuits, Union-Find is almost as accurate as PyMatching. Where PyMatching made at least 10 errors, Union-Find made between 0.87× and 1.15× as many. Under code-capacity noise the two made exactly the same number of errors at every point. That fits the graph: with perfect measurements it splits into one separate chain per round, and both decoders pick the same, lighter side of each chain. Phase 3 will test the harder case, the surface code, where Union-Find's shortcuts are expected to cost more.

## §3 Surface code benchmarks under circuit-level noise

**What this phase does.** It moves from the repetition code to the surface code, the code real hardware uses, under uniform circuit-level noise. It measures three things for both decoders: the logical error per round, the threshold, and the decode time. The Union-Find decoder now plugs into `sinter` like any built-in decoder (`realqec.sinter_adapter`).

**The one idea to explain in an interview.** The surface code is two repetition codes woven together, one against bit flips and one against phase flips. Below threshold, every step up in distance divides the logical error rate. Our Union-Find decoder reaches about the same threshold as PyMatching, 1.04% against 1.10% here, and stays within about 1.2× of its accuracy. But it is up to 2.7× slower on this machine, even though Union-Find is meant to be the fast one. The implementation matters as much as the algorithm.

### Repetition code vs surface code

**What each protects against.** A qubit can suffer a bit flip (X error), a phase flip (Z error), or both at once (Y). The repetition code catches only bit flips. Its checks compare neighbours with Z ⊗ Z, which cannot see phase. A single Z error anywhere flips the phase of the whole encoded state, so against phase flips the repetition code is worse than no code. The surface code catches both.

**Stabilizers, starting from the repetition code.** Each repetition-code check is a *stabilizer*: an operator, here Z₀Z₁, whose value is +1 on every valid code state. Measuring it leaves the encoded information alone; an X error on either qubit flips its value to −1, and that −1 is what makes a detector fire. The surface code keeps this idea and adds a second kind of check:

- **Z-type stabilizers** (Z on the 2 or 4 qubits around a square) catch X errors, like the repetition code's checks.
- **X-type stabilizers** (X on the qubits around a square) catch Z errors: the same construction with X and Z swapped.

Lay the data qubits on a d × d grid and put the two kinds of check on alternate squares, like a chessboard. The result is two repetition codes woven together: one in each direction, one against bit flips and one against phase flips. All the checks can be measured without disturbing each other. Every X-type square shares an even number of qubits (0 or 2) with every Z-type square, and that makes the two operators commute.

**Qubits per distance** (counted from the Stim circuits used here):

| d | Repetition: d data + (d − 1) measure | Surface: d² data + (d² − 1) measure |
|---|---|---|
| 3 | 5 | 17 |
| 5 | 9 | 49 |
| 7 | 13 | 97 |
| 9 | 17 | 161 |

The repetition code grows linearly (2d − 1) and the surface code quadratically (2d² − 1).

**Why both kinds of stabilizer appear in a Z-memory experiment.** `rotated_memory_z` reads the logical qubit in the Z basis, so only X errors can flip the observable, and only Z-type detectors see those. Stim still turns X-type checks into detectors from round 2 onwards, for (d² − 1)·d detectors in all. With `decompose_errors=True`, a Y error becomes one edge among the Z-type detectors and one among the X-type detectors. The X-type edges never flip this observable. In an X-memory experiment the roles swap.

**What the comparison shows.** Under the same circuit-level noise, the repetition code reaches far lower logical error rates than the surface code: at p = 0.01 and d = 9, about 6 × 10⁻⁶ per round against 1.5 × 10⁻². It fights only half the errors with far fewer qubits that can fail. The surface code is solving the problem a quantum computer actually has.

### Logical error per round

A memory experiment that runs r rounds fails with probability P_L per shot. If each round independently fails with probability ε, the logical qubit ends up flipped when an odd number of rounds failed, so

P_L = ½ (1 − (1 − 2ε)^r),  so  ε = ½ (1 − (1 − 2P_L)^(1/r)).

**Tiny worked example.** PyMatching on d = 3 at p = 0.01 failed 1026 times in 17,681 shots of 3 rounds, so P_L = 0.0580. Then ε = ½ (1 − (1 − 0.1161)^(1/3)) = 0.0201 per round, which is the d = 3 point at p = 0.01 in the figure. Dividing by rounds instead (0.0580 / 3 = 0.0193) is close for small rates, but not right.

![Logical error per round, surface and repetition codes](../figures/surface_ler.png)

*Produced by `scripts/fig_surface_ler.py`.*

### Threshold

![Surface-code threshold](../figures/surface_threshold.png)

*Produced by `scripts/surface_threshold.py`, which also documents the method: a denser p grid, the crossing of each neighbouring pair of distances interpolated in ln p, and a 1000-resample bootstrap for the 95% interval.*

The crossing points move to lower p as d grows (PyMatching: 1.22%, 1.18%, 1.10% for the 3/5, 5/7 and 7/9 pairs). So the d = 7/9 crossing is the best estimate here, but it is still an upper-leaning estimate of the true threshold.

### Speed

![Decode time per round](../figures/decode_timing.png)

*Produced by `scripts/decode_timing.py`: single-threaded, after a warm-up, 20,000 shots timed three times.*

Our Union-Find takes longer than PyMatching almost everywhere, and the gap grows with d and p: up to 2.7× at d = 9, p = 0.01 (3.5× before the fix below). An instrumented copy of the decoder shows why. A shot there has about 103 defects and needs about 45 growth rounds, and each round walks every active cluster's frontier twice: once to find the smallest step, once to grow. Those two walks took 87% of the time. Now the first walk records the edges and the second replays them, which made it 1.05–1.24× faster with identical results. The rest of the cost is rescanning unchanged clusters every round. An event-driven version (a heap of edge completion times) was tried and gave the same answers, but was slower almost everywhere. Keeping a heap up to date, and switching off every edge of a cluster that goes quiet, costs more than the simple rescans it replaced. A good lesson: asymptotically better isn't faster until the constants are paid for.

## §4 Real hardware data: loading and a PyMatching baseline

**What this phase does.** It downloads Google's 2023 surface-code data, measured on a real superconducting chip (each experiment uses up to 49 of its qubits). It documents its format (`docs/dataset_notes.md`), and writes loaders that check every file against that format. It then decodes all 130 surface-code experiments with PyMatching, configured the way Google configured it. Our predictions match the PyMatching predictions shipped with the dataset, so our pipeline reads the data correctly before Phase 5 starts changing the weights.

**The one idea to explain in an interview.** On hardware there is no "true" noise model to build the decoder from. The matching graph's weights have to come from *somewhere*. Google ships one DEM derived from a Pauli noise model that approximates the hardware, and two DEMs re-weighted from the data, and the choice changes the logical error rate a lot. Phase 5 is about that choice.

### From raw measurements to detection events

The chip only gives measurement bits (`measurements.b8`). Between shots, the data qubits are also started in different patterns of 0s and 1s, recorded in `sweep.b8` (README). A detector is still "these measurements XOR to their expected value". Stim's `m2d` conversion takes the circuit, the measurements and the sweep bits, and produces the detection events and observable flips. We checked that it reproduces the dataset's `detection_events.b8` and `obs_flips_actual.01` exactly, in all 131 experiments.

### Checking against the provided predictions

Our PyMatching (v2.4) and the dataset's PyMatching file disagree on 8,448 of 6,500,000 shots (0.13%). That is expected: when two corrections have exactly equal weight, different versions can break the tie differently. The right question is whether either one is *more often wrong*. Only shots where exactly one of them is wrong say anything about that. If they are equally good, those shots should split roughly evenly: z = (only ours wrong − only theirs wrong) / √(sum) behaves like a standard normal. Only 2 of 130 experiments reach |z| ≥ 2, fewer than the 6 or so that chance alone would give. In total, ours made 1,861,332 errors and theirs 1,861,576.

### Fitting the error per round

The plan's model is P_L(r) = ½ (1 − (1 − 2ε)^r): every round fails independently with probability ε, and the logical qubit is flipped after an odd number of failures. Each patch and basis has 13 experiments (r = 1, 3, …, 25), and one ε is fitted to all 13 by maximum likelihood.

**Tiny worked example** (d = 5, Z basis, our PyMatching, 50,000 shots each). Inverting the model one experiment at a time gives:

| Rounds r | Errors | P_L | ε from that experiment alone |
|---|---|---|---|
| 1 | 408 | 0.00816 | 0.00816 |
| 13 | 16,328 | 0.32656 | 0.03911 |
| 25 | 21,902 | 0.43804 | 0.04007 |

The joint fit gives ε = 0.0366. The single-experiment values are not constant: the first round costs much less than the later ones. A one-parameter model can't capture that, which is why the d = 5 curves in the figure sit slightly off the points. Whether to fit with an offset, or leave out the first rounds, is an open choice for Sai.

![Google data: P_L vs rounds](../figures/google_logical_error_vs_rounds.png)

*Produced by `scripts/google_baseline.py`.*

Averaged over patches, PyMatching with the circuit DEM gives ε ≈ 0.0372 at d = 3 and 0.0376 at d = 5. So with this decoder, a bigger code is *not* better on this chip. The tensor-network predictions shipped with the dataset, which use the re-weighted DEMs and a far more expensive decoder, give 0.0289 and 0.0260: there, the bigger code wins. The decoder and its weights decide whether scaling up helps.

## §5 Learning edge weights from the data (p_ij), tested on held-out shots

**What this phase does.** It learns the matching graph's edge probabilities from the hardware's own detection events, with no noise model and without looking at the answers (the observable flips). It then decodes the real 2023 shots with those weights, using shots the weights were *not* learned from. It compares seven decoder and weight combinations: uniform weights, the dataset's noise-model DEM, our learned weights, and Google's own learned (pij) DEMs, each with PyMatching and with our Union-Find where the plan asks for it.

**The one idea to explain in an interview.** If an error mechanism flips detectors i and j together, those two detectors fire together more often than chance. The size of that excess correlation tells you how likely the mechanism is. You can read a noise model straight off the syndrome statistics. But you must test it on shots you didn't learn from, or you are partly testing on your training data.

### The estimate (Chen, Satzinger et al., Nature 2021, supplement Eq. S11)

For an edge between detectors i and j, with ⟨·⟩ the average over shots:

p_ij = ½ − ½ √(1 − 4 (⟨x_i x_j⟩ − ⟨x_i⟩⟨x_j⟩) / (1 − 2⟨x_i⟩ − 2⟨x_j⟩ + 4⟨x_i x_j⟩))

The numerator is the covariance: zero if the two detectors fire independently. The rest of the formula undoes the fact that each detector is also flipped by other errors.

A boundary edge touches only one detector, so it has no partner to correlate with. Instead, use the fact that detector i fires when an odd number of its edges flip. For independent edges, 1 − 2⟨x_i⟩ = ∏ (1 − 2 p_e) over every edge at i. Once the pair edges are known, solve for the boundary edge.

**Tiny worked example.** In 1,000 shots, detector i fires 100 times, j 80 times, and both together 20 times. So ⟨x_i⟩ = 0.1, ⟨x_j⟩ = 0.08, ⟨x_i x_j⟩ = 0.02.

- Covariance: 0.02 − 0.1 · 0.08 = 0.012.
- Denominator: 1 − 0.2 − 0.16 + 0.08 = 0.72.
- p_ij = ½ − ½ √(1 − 0.048 / 0.72) = ½ − ½ √0.9333 = **0.0170**. (The paper's small-p shortcut, covariance / ((1 − 2⟨x_i⟩)(1 − 2⟨x_j⟩)), gives 0.0179, a slight overestimate, as the paper says.)

If i's only other edges are that one (0.0170) and one of 0.03, its boundary edge follows from 1 − 0.2 = (1 − 0.034)(1 − 0.06)(1 − 2p_B), so p_B = **0.0595**.

### Held out, and how

Each experiment's 50,000 shots are split at random into halves A and B. Weights learned on A decode B, and weights learned on B decode A. Google's pij DEMs use their own split, even- and odd-index shots, so they get the same treatment. The two halves made almost the same number of errors (within 0.03% in total), so the random split isn't hiding anything.

### What came out

![ε by decoder and weights](../figures/google_heldout_eps.png)

*Produced by `scripts/google_heldout.py`.*

Mean ε over series:

| Decoder, weights | d = 3 | d = 5 |
|---|---|---|
| UF, uniform | 0.0435 | 0.0485 |
| MWPM, uniform | 0.0407 | 0.0477 |
| MWPM, dataset noise-model DEM | 0.0372 | 0.0376 |
| UF, our p_ij | 0.0378 | 0.0410 |
| MWPM, our p_ij | 0.0366 | 0.0388 |
| MWPM, Google pij DEM | 0.0361 | 0.0371 |
| UF, Google pij DEM | 0.0372 | 0.0392 |

1. **Weights matter more than the decoder.** Going from uniform to learned weights cuts ε by 13% for UF at d = 3 (0.0435 → 0.0378). Swapping UF for MWPM at fixed weights changes it by 2–6% (from 1.7% for uniform weights at d = 5 to 6.4% for uniform weights at d = 3).
2. **Our learned weights are as good as the hand-built noise model at d = 3, but not at d = 5.** At d = 3, MWPM with our p_ij beats the noise-model DEM in 6 of 8 series. At d = 5 it loses in both. A d = 5 graph has more edges and smaller probabilities, and 25,000 shots estimate small p_ij noisily. Edge by edge, our estimates scatter widely around Google's from the same shots, but agree in the median.
3. **Google's pij DEMs are the best weights for both decoders.** They beat the noise model in all 10 series. Their estimate starts from the same p_ij idea, but the paper says it used a refined procedure in practice that it does not describe.

![Learned vs noise-model edge probabilities](../figures/google_edge_weights.png)

## §6 Writing it up and proving it reproduces

**What this phase does.** It writes the research note (`docs/report.md`) and a README. It adds `scripts/reproduce_all.sh`, which regenerates every figure and table, and checks that script by running it from a fresh clone with a new Python environment.

**The one idea to explain in an interview.** "Reproducible" means different things for different kinds of numbers:

- **Seeded** computations (our own sampling with fixed seeds, deterministic decoders, a seeded bootstrap) should reproduce *exactly*, byte for byte.
- **sinter** draws fresh randomness each run, so its numbers should reproduce *statistically*: within their error bars.
- **Timings** depend on the machine.

A reproduction check has to test each kind against the right standard.

**Tiny worked example.** A repeated sinter task gives a new error count. Is the change just noise? With rates p₁ = k₁/n₁ and p₂ = k₂/n₂, compute z = (p₁ − p₂) / √(p₁(1 − p₁)/n₁ + p₂(1 − p₂)/n₂). Over the 122 surface-code tasks with errors, chance alone should push |z| above 2 in about 5% of them, around 6. The clean run had 8, and none above 3. That's consistent with noise. The seeded files, meanwhile, came out byte-identical.

## §7 SI1000, and two stretch phases (XZZX under biased noise, threads)

**What this does.**

- **SI1000:** adds the "superconducting-inspired" noise model and uses it twice: for the simulated surface-code threshold, and as a simulated noise model fitted to the real Google data.
- **S2:** compares the XZZX surface code with the ordinary (CSS) one when Z errors dominate.
- **S3:** lets `decode_batch` use several CPU threads.

**The one idea to explain in an interview.** A code should match the noise. Real qubits often dephase (Z errors) much more than they bit-flip. In the CSS surface code, only the X-type checks see Z errors, so strong bias wastes half the checks and the threshold *drops*, towards about 10%. The XZZX code is the same code with a Hadamard on every other qubit. Now every check sees Z errors, and under strong bias they line up along diagonals that act like long repetition codes. The threshold *rises*: about 16% at η = 1, 27% at η = 10, and about 45% or more at η = 100.

### SI1000 in one table

Each operation gets its own noise, scaled from one number p:

- a two-qubit CZ gets p;
- one-qubit gates get p/10;
- reset gets a 2p bit flip;
- measurement gets a 5p bit flip, the worst, as on real superconducting chips;
- a qubit idling for a step gets p/10;
- a qubit waiting while others are measured gets 2p.

Measurement is slow and noisy here, which is why SI1000 thresholds (about 0.66% for MWPM) are lower than with uniform noise (about 1.1%).

### Why XZZX can be simulated with CSS circuits

H swaps X and Z: H X H = Z. Put H on qubit q, and a Z error on q in the XZZX code is the same thing as an X error on q in the CSS code. So rather than build new circuits, we run Stim's CSS circuits and swap p_X and p_Z on the Hadamard qubits.

**Tiny worked example.** p = 0.1 and η = 10 gives p_Z = 0.1 · 10/11 = 0.0909 and p_X = p_Y = 0.1 / 22 = 0.0045.

- **CSS:** every data qubit gets (p_X, p_Y, p_Z) = (0.0045, 0.0045, 0.0909).
- **XZZX:** half the qubits get (0.0045, 0.0045, 0.0909) and the other half get (0.0909, 0.0045, 0.0045).

The XZZX version spreads the dominant error over both check types.

### Threads

Each thread gets its own copy of the decoder and a share of the shots. The shots are independent, so the answers can't change, only how fast they arrive. On this 8-core laptop, 8 threads are about 7× faster than one at p = 0.01. 16 threads give only about 8.5×, because two hardware threads share each core.

## §8 Willow: the same questions on Google's newest chip

**What this phase does.** It repeats the real-data analysis on part of Google's Willow release:
- the 105-qubit d = 3, 5 and 7 XZZX surface-code experiments;
- runs of up to 250 rounds, 21 million shots in all.

It decodes them with PyMatching and our Union-Find, using Google's SI1000 weights, Google's RL-optimised weights, and our own learned weights (held out). It compares the results with Google's far more elaborate decoders.

**The one idea to explain in an interview.** Λ (lambda) is how much the logical error per round shrinks each time the distance grows by 2. Λ > 1 means bigger codes help, which is "below threshold". On Willow, plain matching gets Λ ≈ 1.5 whatever the weights. Google's correlated decoders get about 1.9. Better weights moved ε by about 5%; correlated decoding moves it by about 45% at d = 7. A Y error flips an X-type check and a Z-type check together, and only a decoder that links the two halves of the graph can use that.

**Tiny worked example.** With MWPM and our learned weights, ε = 0.00971 at d = 3 and 0.00635 at d = 5. So Λ_3/5 = 0.00971 / 0.00635 = 1.53. At that rate, every extra 2 in distance divides the error per round by about 1.5. Google's correlated matching gets 0.00759 / 0.00403 = 1.89: it divides by almost 2 for the same qubits.

**Why learned weights did better here than on the 2023 data.** Same estimator, same 25,000 shots per half. But Willow's experiments are much longer (up to 250 rounds), so each edge type is seen many more times, and Willow's rarer errors keep the estimator in its accurate small-p regime. Only 0.05% of estimates were clipped, against 0.6% on the 2023 data. Even so, that's a plausible reason, not a tested one.
