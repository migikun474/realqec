# realqec: research note

*Draft. Phase 5 step 1: prior work and our contribution, written before any Phase 5 code. The rest of the report is written in Phase 6.*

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

On Google's 2023 surface-code data (130 experiments, d = 3 and 5), we decode the real device shots with our own open-source weighted Union-Find decoder and compare it with PyMatching on the same shots. PyMatching runs with uniform weights, the dataset's noise-model DEM, and weights we learn from the detection events with the p_ij method; Union-Find runs with uniform and learned weights. Learned weights are always estimated on one half of each experiment's shots and used on the other half, never on the shots they came from. Neither of the two closest prior works we have read does this (we have not done a wider literature search): arXiv 2609.04557 leaves Union-Find out, never decodes device shots with learned weights, and uses Willow rather than the 2023 data. Google's dataset ships learned (pij) weights, but pairs them only with its own belief-matching and tensor-network decoders. So the question we can answer is how much learned weights help a fast, approximate decoder on real hardware data, compared with exact matching. We claim nothing about thresholds or about Willow. Our p_ij estimate is a reimplementation of a published method, not a new one, and the comparison with SI1000 weights (decoder 3 in the plan) waits on `ftqasm`'s SI1000 noise.

## Open questions for Sai before Phase 5 continues

1. Is the contribution paragraph above accurate and modest enough to build on?
2. **Decoder 3** (PyMatching with SI1000 at a fitted p) needs SI1000, which is deferred until `ftqasm` Phase 5. Should Phase 5 leave that row empty and fill it later, as Phase 3 does?
3. Should Google's own pij DEMs be added as an extra row, PyMatching and UF each decoding the half of shots they were *not* estimated from? This compares our p_ij weights with Google's directly. It is the open question deferred from Phase 4.
