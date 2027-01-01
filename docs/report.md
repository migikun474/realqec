# Learned edge weights for Union-Find decoding of Google's 2023 surface-code data

*realqec research note. Every number here was produced by a script in `scripts/` and is stored in `results/`. The source of each table is given next to it. Rerun everything with `scripts/reproduce_all.sh`.*

## Question

How much do edge weights learned from a device's own syndrome data help a fast, approximate decoder (Union-Find) on real hardware data? And how does that compare with what they do for exact minimum-weight matching (PyMatching)? Along the way we build the Union-Find decoder, check it against PyMatching in simulation, and reproduce a known baseline on the real data before changing any weights.

## Summary

- **Our Union-Find decoder** (Rust, with Python bindings) is close to PyMatching in accuracy:
  - within a factor of 1.15 on simulated repetition codes;
  - within 1.21 on the simulated surface code under uniform noise, where its threshold is 1.04% against PyMatching's 1.10%;
  - under SI1000 noise, 0.61% against 0.66%.

  It is up to 2.7× *slower* than PyMatching on this machine, which is unexpected for Union-Find. Profiling shows why: about 45 growth rounds per shot at d = 9, p = 0.01, each rescanning every active cluster's frontier. Removing a second, redundant walk per round made it 1.05–1.24× faster, with identical predictions.
- **On Google's 2023 data**, our PyMatching run reproduces the dataset's own PyMatching predictions within statistical error.
- **Learned weights matter more than the choice of decoder.** Held-out learned weights cut UF's logical error per round by 13% at d = 3 compared with uniform weights; switching decoder at fixed weights changes it by 2–6%. Our own p_ij weights beat the dataset's noise-model weights at d = 3 (6 of 8 series) but not at d = 5. Google's own learned weights, shipped with the dataset, are the best for both decoders in all 10 series.

## Methods

**Decoder** (`crates/uf_decoder`). Union-Find decoding after N. Delfosse and N. H. Nickerson, "Almost-linear time decoding algorithm for topological codes", Quantum 5, 595 (2021), arXiv:1709.06218 (checked against the paper). That paper grows odd clusters by half an edge at a time on an unweighted graph, merges them with a union-find structure, then applies a peeling decoder. We use a weighted version, as the project plan specifies.

- Edge weights are w = round(1000 · ln((1 − p)/p)), at least 1.
- Each growth round advances every odd cluster by the smallest integer step that fully grows some edge.
- Peeling works on a spanning forest rooted at the boundary where it can be.
- `decode` never allocates. A test checks that no buffer capacity changes over 1,200 decodes.
- Python bindings (`crates/uf_py`, PyO3) take Stim bit-packed shots and release the GIL. `realqec.sinter_adapter` makes the decoder usable from sinter.

**Simulation.** Stim's generated circuits:

- `repetition_code:memory` and `surface_code:rotated_memory_z`;
- rounds = d;
- uniform noise through Stim's four generator noise arguments, at three levels of realism (`realqec.sim`).

DEMs become matching graphs with `realqec.dem_graph`, whose edges match PyMatching's own graph edge for edge.

**SI1000** (`realqec.si1000`). The superconducting-inspired model of C. Gidney, M. Newman, A. Fowler and M. Broughton, "A Fault-Tolerant Honeycomb Memory", Quantum 5, 605 (2021), Table 2, checked against the paper: CZ(p), AnyClifford1(p/10), InitZ(2p), MZ(5p), Idle(p/10), ResonatorIdle(2p).

- It is added to noiseless circuits one TICK-delimited time step at a time.
- CX is rewritten as H·CZ·H, without cancelling neighbouring H gates. Our SI1000 circuits are therefore longer, and noisier, than circuits designed for CZ.

**Hardware data.** Zenodo record 6804040 (Google Quantum AI, data for "Suppressing quantum errors by scaling a surface code logical qubit"; CC-BY-4.0). Its format is documented and checked in `docs/dataset_notes.md`.

- We use its 130 surface-code experiments: d = 3 on 4 patches and d = 5 on 1 patch; X and Z bases; 13 round counts from 1 to 25; 50,000 shots each.
- That makes 10 (distance, patch, basis) series.

**Logical error per round.**

- ε is fitted for each series by maximum likelihood of P_L(r) = ½(1 − (1 − 2ε)^r) over all 13 round counts, treating each count as binomial.
- 95% intervals come from 1,000 bootstrap resamples over shots, with a fixed seed.

**Learned weights** (`realqec.pij`). The method is from Chen, Satzinger et al., Nature 595 (2021), supplement Section VI, checked against that text.

- Each graph edge (i, j) gets p_ij from Eq. (S11), using detection-event averages.
- Each boundary edge is then solved from 1 − 2⟨x_i⟩ = ∏_e (1 − 2p_e).
- Estimates are clipped to [10⁻⁶, 0.49] and counted.

**Held-out evaluation.**

- Each experiment's shots are split at random into halves A and B. Weights learned on A decode B, weights learned on B decode A, and the error counts are added.
- Google's pij DEMs are used the way their README recommends: the even-shot DEM decodes the odd shots, and the other way round.
- The graph's edges and observable masks always come from the dataset's noise-model DEM; only the probabilities change.

## Results

### 1. Union-Find vs PyMatching in simulation

**Repetition code**, d = 3–9, both decoders on the same seeded shots. UF made between 0.87× and 1.15× PyMatching's errors at every sweep point where PyMatching made at least 10 errors. Under code-capacity noise the two decoders were identical at every point. At p = 0.01 with 1,000,000 shots per circuit, the largest ratio was 1.057. *Source: `scripts/fig_rep_uf_vs_mwpm.py`; `results/rep_uf_vs_mwpm.csv`, `results/rep_uf_vs_mwpm_p001.csv`; `figures/rep_uf_vs_mwpm.png`.*

**Rotated surface code**, uniform circuit-level noise. Logical error per round, UF ÷ PyMatching, over points where PyMatching made at least 100 errors: 0.95–1.21. *Source: `scripts/fig_surface_ler.py`; `results/surface_ler.csv`; `figures/surface_ler.png`.*

**Threshold**, where the d = 7 and d = 9 curves cross, on a dense grid, with 95% bootstrap intervals:

| Decoder | Crossing p | 95% interval |
|---|---|---|
| PyMatching | 0.01097 | [0.01062, 0.01123] |
| Union-Find | 0.01043 | [0.01013, 0.01085] |

The crossing moves down as d grows: PyMatching's 3/5, 5/7 and 7/9 crossings are 0.01224, 0.01179 and 0.01097. So these are upper-leaning estimates. *Source: `scripts/surface_threshold.py`; `results/surface_thresholds.csv`; `figures/surface_threshold.png`.*

**Threshold under SI1000** (d = 7/9 crossing, same method):

| Decoder | Crossing p | 95% interval |
|---|---|---|
| PyMatching | 0.00659 | [0.00636, 0.00682] |
| Union-Find | 0.00613 | [0.00587, 0.00640] |

Per round, UF ÷ PyMatching was 0.91–1.25 at points with at least 100 PyMatching errors. *Source: `scripts/surface_si1000.py`; `results/surface_si1000_thresholds.csv`, `results/surface_si1000_ler.csv`; `figures/surface_si1000.png`.*

**Speed**, single-threaded on an AMD Ryzen 7 7840HS, µs per round:

| p | d = 3, UF / MWPM | d = 9, UF / MWPM | Ratio at d = 9 |
|---|---|---|---|
| 0.001 | 0.014 / 0.015 | 0.494 / 0.253 | 1.95 |
| 0.01 | 0.179 / 0.135 | 15.26 / 5.58 | 2.73 |

*Source: `scripts/decode_timing.py`; `results/decode_timing.csv`; `figures/decode_timing.png`.*

### 2. Baseline on the 2023 hardware data

PyMatching configured from the dataset's `circuit_detector_error_model.dem` was run on all 6,500,000 shots and compared with the dataset's own PyMatching predictions:

- **Shots where the predictions differ:** 8,448 (0.13%).
- **Total errors:** ours 1,861,332, theirs 1,861,576.
- **Paired McNemar test:** 2 of 130 experiments reach |z| ≥ 2, where about 6 are expected by chance.
- **ε:** our fitted ε matches theirs to within 5 × 10⁻⁵ in all 10 series.

*Source: `scripts/google_baseline.py`; `results/google_baseline_experiments.csv`, `results/google_eps.csv`; `figures/google_logical_error_vs_rounds.png`.*

### 3. Learned weights, held out

Mean ε over series:

| Decoder, weights | d = 3 | d = 5 |
|---|---|---|
| UF, uniform | 0.04350 | 0.04853 |
| MWPM, uniform | 0.04073 | 0.04768 |
| MWPM, SI1000 at fitted p | 0.03768 | 0.03813 |
| MWPM, dataset noise-model DEM | 0.03717 | 0.03761 |
| UF, our p_ij | 0.03779 | 0.04095 |
| MWPM, our p_ij | 0.03658 | 0.03876 |
| MWPM, Google pij DEM | 0.03605 | 0.03713 |
| UF, Google pij DEM | 0.03722 | 0.03923 |

*Source: `scripts/google_heldout.py`; `results/google_heldout_eps.csv` (per series, with 95% intervals) and `results/google_heldout_experiments.csv`; `figures/google_heldout_eps.png`.*

Across the 10 series:

- UF with our learned weights beats UF with uniform weights in 10 of 10.
- MWPM with our learned weights beats the noise-model DEM in 6 of 8 d = 3 series and 0 of 2 d = 5 series.
- Google's pij DEM beats the noise-model DEM in 10 of 10.
- MWPM with SI1000 at a fitted p beats uniform weights in 10 of 10, and the noise-model DEM in 3 of 10. For each half of each experiment, p is fitted so that Google's own circuit with SI1000 noise predicts that half's mean detection fraction; it is then used on the other half. The fitted values are p = 0.0041–0.0059.
- 928 of 155,716 edge estimates (0.60%) were clipped, all at the lower bound.

**Edge weights.** On `surface_code_bZ_d5_r25_center_5_5`, from the same even-index shots, our p_ij agrees with Google's pij in the median (ratio 0.999) but scatters much more. The correlation of log₁₀ p with Google's is 0.72; Google's correlates 0.95 with the noise model. With 25,000 shots, small edge probabilities are noisy, and d = 5 graphs have more of them, which fits our weights doing worse at d = 5. The 20 most different edges are marked in the figure. *Source: `results/google_edge_weights.csv`; `figures/google_edge_weights.png`.*

### 4. Stretch phases

**S3: multi-threaded decoding.** `UFDecoder.decode_batch(packed, threads=n)` spreads shots over n threads with rayon. Each thread works on its own copy of the decoder, so the predictions are identical to single-threaded decoding (checked in every run). Speed-up on the d = 9 surface code:

| Threads | p = 0.001 | p = 0.01 |
|---|---|---|
| 2 | 1.96× | 1.95× |
| 4 | 3.87× | 3.96× |
| 8 | 5.72× | 7.16× |
| 16 | 7.20× | 8.47× |

This machine has 8 cores and 16 hardware threads, which explains the small gain from 8 to 16. With 8 threads, UF is faster than single-threaded PyMatching, though PyMatching can be parallelised the same way. *Source: `scripts/decode_threads.py`; `results/decode_threads.csv`; `figures/decode_threads.png`.*

**S2: XZZX vs CSS under Z-biased noise.**

- **Bias:** η = p_Z / (p_X + p_Y).
- **Codes:** the XZZX code is the CSS rotated surface code with a Hadamard on one diagonal of every plaquette. Biased noise on XZZX is simulated exactly as CSS with X and Z swapped on those qubits.
- **Setting:** data-qubit noise only (code capacity), with both logical bases combined.

Threshold of the combined failure, d = 7/9 crossing:

| η | CSS, MWPM | XZZX, MWPM | CSS, UF | XZZX, UF |
|---|---|---|---|---|
| 1 | 0.148 | 0.163 | 0.153 | 0.161 |
| 10 | 0.101 | 0.274 | 0.099 | 0.266 |
| 100 | 0.098 | ≈ 0.45–0.49 | 0.098 | ≥ 0.45 |

The CSS code gets *worse* as noise becomes more biased. It approaches its pure-dephasing threshold of about 10%, because only one of its two check types sees Z errors. XZZX gets much *better*, because every check sees Z errors and, under strong bias, they line up along diagonals that behave like long repetition codes. At η = 100 its threshold reaches the top of the measurable range: edge probabilities must stay below 0.5, so it is only bounded below. UF tracks MWPM closely here too. Intervals are in the CSV. *Source: `scripts/biased_xzzx.py`; `results/biased_xzzx_thresholds.csv`; `figures/biased_xzzx.png`.*

**S1: Willow data.** Data: the 105-qubit d = 3/5/7 archive of Zenodo 13273331 (Google Quantum AI, data for "Quantum error correction below the surface code threshold"; CC-BY-4.0). It covers the XZZX surface code: 14 patches, 2 bases and 15 round counts up to 250, with 21 million shots in all; see `docs/willow_notes.md`. All decoding is on the device's real shots, and our learned weights are held out as in Phase 5.

| Decoder, prior | ε d = 3 | ε d = 5 | ε d = 7 | Λ 3/5 | Λ 5/7 |
|---|---|---|---|---|---|
| UF, SI1000 | 0.01027 | 0.00700 | 0.00459 | 1.47 | 1.53 |
| MWPM, SI1000 | 0.01025 | 0.00674 | 0.00424 | 1.52 | 1.59 |
| MWPM, Google RL prior* | 0.00975 | 0.00644 | 0.00412 | 1.51 | 1.56 |
| UF, our p_ij | 0.00997 | 0.00671 | 0.00447 | 1.49 | 1.50 |
| MWPM, our p_ij | 0.00971 | 0.00635 | 0.00405 | 1.53 | 1.57 |
| Google correlated matching, RL | 0.00759 | 0.00403 | 0.00208 | 1.89 | 1.93 |
| Google Harmony, RL | 0.00732 | 0.00381 | 0.00200 | 1.92 | 1.90 |

\*Google optimised this prior on 13-cycle calibration data, which may include the r = 13 shots, so it is not guaranteed held out.

On Willow, our learned weights do better than on the 2023 data:
- They beat Google's SI1000 prior in 27 of 28 series with MWPM and 25 of 28 with UF.
- With MWPM they match Google's RL-optimised prior on average, beating it in 19 of 28 series.
- UF with our weights beats MWPM with SI1000 weights in 19 of 28 series.

Every plain-matching decoder stays at Λ ≈ 1.5, while Google's correlated decoders reach Λ ≈ 1.9. On this chip, decoding correlated X/Z errors is worth far more than better edge weights. *Source: `scripts/willow_heldout.py`; `results/willow_eps.csv`, `results/willow_lambda.csv`; `figures/willow_eps.png`.*

## Relation to prior work: arXiv 2609.04557

**The paper.** Shay J. Manor, Leila S. Erhili and Yassine Jebbouri, "A Sim-to-Real Study of Surface-Code Decoder Benchmarking", arXiv:2609.04557 (quant-ph, cross-listed to cs.LG), v1 submitted 3 September 2026, the only version listed. Title, authors, date and category were checked against the arXiv abstract page. The summary below comes from reading the v1 HTML full text on 2026-12-31. Its linked code repository was not read.

**What it did.**

- **Data:** only Google's Willow below-threshold memory experiments, cited as Google Quantum AI, "Quantum error correction below the surface code threshold" (Nature, 2025):
  - rotated surface code, d = 3, 5, 7
  - 14 patches, both bases, 15 round counts
  - 50,000 shots per configuration

  The paper recomputes detection events from the raw measurements and sweep bits.
- **Decoders:** a panel of third-party ones: PyMatching (MWPM), BeliefMatching, BP+OSD, BP+LSD, Tesseract, and NVIDIA's Ising neural pre-decoder in front of PyMatching, in two sizes. On Willow it also runs MWPM with an RL-tuned DEM from other work.
- **Noise models:** four simulated ones, in rising realism:
  - uniform depolarizing
  - SI1000
  - a 25-parameter model fitted per patch
  - a syndrome-estimated DEM, built edge by edge by inverting detection-event correlation (p_ij-style) statistics

  The last two are learned from the device's detection events, without using logical outcomes.
- **The question it asks:** does the ranking of decoders on simulated noise match their ranking on hardware? It measures this with Kendall τ. Main findings:
  - structured noise models (SI1000 and the two calibrated ones) give rankings close to hardware;
  - calibrating to the device improves absolute error rates but not the ranking;
  - the Ising pre-decoder is the only decoder whose per-round error *rises* with distance.

**What it did not do** (as far as the text says):

- **No Union-Find decoder.** It is left out on purpose, as a faster member of the matching family already covered by MWPM.
- **No Google 2023 dataset.** It cites the 2023 paper but states that Willow is its only hardware source.
- **No decoding of device shots with learned weights.** Its device-calibrated models are only used to *generate synthetic shots*, which are then decoded. On the Willow shots themselves, every decoder uses the SI1000 DEM as its prior. So its held-out procedure (a bootstrap that re-fits and re-samples) is synthetic, not a split of real device shots.
- Limitations it states itself:
  - only one d = 7 patch
  - coarse τ steps with seven decoders
  - few errors in some SI1000 d = 7 cells
  - Pauli-only noise models, which miss correlated structure

**Other prior work relevant to the same claim.** The 2023 dataset itself (Zenodo 6804040; see `docs/dataset_notes.md`) already ships Google's own data-derived **pij DEMs**. Each is estimated from one half of the shots, even or odd index. The dataset's belief-matching and tensor-network predictions were decoded with the DEM from the *other* half, so learned weights with held-out evaluation on this dataset already exist, from Google, with Google's decoders. Google's PyMatching predictions, by contrast, use the noise-model DEM. The p_ij method comes from Z. Chen, K. J. Satzinger et al. (Google Quantum AI), "Exponential suppression of bit or phase flip errors with repetitive error correction", Nature 595, 383–387 (2021), arXiv:2102.06132, supplementary Section VI. The title was checked against arXiv on 2026-12-31; `IMPLEMENTATION_PLAN.md` gives it slightly wrong, as "…bit or phase errors with cyclic error correction".

## Our contribution

On Google's 2023 surface-code data (130 experiments, d = 3 and 5), we decode the real device shots with our own open-source weighted Union-Find decoder and compare it with PyMatching on the same shots. PyMatching runs with uniform weights, the dataset's noise-model DEM, and weights we learn from the detection events with the p_ij method; Union-Find runs with uniform and learned weights. Learned weights are always estimated on one half of each experiment's shots and used on the other half, never on the shots they came from. Neither of the two closest prior works we have read does this (we have not done a wider literature search): arXiv 2609.04557 leaves Union-Find out, never decodes device shots with learned weights, and uses Willow rather than the 2023 data. Google's dataset ships learned (pij) weights, but pairs them only with its own belief-matching and tensor-network decoders. So the question we can answer is how much learned weights help a fast, approximate decoder on real hardware data, compared with exact matching. We claim nothing about thresholds or about Willow. Our p_ij estimate is a reimplementation of a published method, not a new one. The SI1000 comparison (decoder 3 in the plan) uses our own implementation of the published SI1000 model.


## Limitations

- **SI1000 caveats.**
  - Our CX-to-CZ rewrite isn't optimised, so simulated SI1000 thresholds are probably lower than for circuits designed for CZ.
  - The plan doesn't say what "fitted p" is fitted to. We chose the mean detection fraction, held out.
  - We implement SI1000 ourselves rather than using `ftqasm`'s, because `ftqasm` is private. The rates agree with both the paper and `ftqasm`.
- **Union-Find is slower than PyMatching** in our implementation, up to 2.7× at d = 9, p = 0.01.
  - Profiling confirms the cause: each shot needs a growth round per growth event (about 45 at d = 9, p = 0.01), and each round rescans every active cluster's frontier.
  - Finding the step and growing took 87% of the time.
  - Recording the edges during the first walk and replaying them in the second removed one walk per round. That gave 1.05–1.24×, with predictions identical on 250,000 test shots.
  - An event-driven version (kept unmerged on branch `experiment/event-driven-growth`) gave identical predictions but was slower in 11 of 12 settings. Its heap bookkeeping costs more than the rescans it saves.
- **The ε model has one parameter.** Fitting single experiments gives ε rising from about 0.008 at r = 1 to about 0.04 at r ≥ 13 (d = 5, Z basis), so one ε per series is an approximation. An offset term, or leaving out early rounds, would change the values.
- **Intervals are too narrow for learned weights.** They resample the decoded shots but leave out the uncertainty of estimating the weights.
- **Our p_ij is the plain published estimator,** with no smoothing. Google reports using a refined procedure for boundary edges that it does not describe.
- **The comparison with the 2023 paper is limited.** Our numbers are checked against the dataset's own predictions, not against the paper's reported ε; we have not read the paper in this project. Our novelty claim rests on the two closest works we read (arXiv 2609.04557 and the dataset itself), not on a wider literature search.
- **Scope:**
  - simulated thresholds only to d = 9;
  - hardware data only at d = 3 and 5, with one d = 5 patch;
  - the d = 25 repetition-code experiment left out;
  - no drift check, since the dataset has no timestamps.
- **Timing comes from one machine,** with a desktop file indexer using one core.

## Next steps

1. Union-Find speed.
   - A straightforward event-driven version (an indexed heap of edge completion times, updating only the clusters that changed) was tried. It gave identical predictions, but was slower in 11 of 12 settings (branch `experiment/event-driven-growth`), because switching off the edges of clusters that go inactive costs more than the rescans it saves.
   - The next thing to try is a clock per cluster, counting how long it has been active, so that deactivation costs nothing.
2. Make the p_ij estimate less noisy: pool round counts of the same patch, regularise towards the noise model, and estimate per-edge uncertainty, which arXiv 2609.04557 also names as future work.
3. Fit ε with an offset term and compare it with the paper's own fitting method, after reading the paper.
4. Correlated decoding: Willow shows Λ ≈ 1.5 for plain matching against ≈ 1.9 for correlated matching. A correlated re-weighting step (as in Fowler, arXiv:1310.0863) on top of UF is the biggest available gain.

## Reproducing

`scripts/reproduce_all.sh` regenerates every figure and table, after the setup in `README.md`. A run from a clean checkout is recorded in `IMPLEMENTATION_LOG.md` (Phase 6).

- The seeded scripts reproduce their error counts exactly.
- sinter does not take a seed, so the sinter-sampled scripts (Phase 1 and 3 figures, thresholds) agree statistically.
- Timing depends on the machine.
