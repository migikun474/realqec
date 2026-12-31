# Dataset notes: Google Quantum AI 2023 surface-code data

These notes describe the dataset before any loader is written (Phase 4, step 2). Facts marked **README** come from the dataset's own `README.txt`. Facts marked **checked** were confirmed by reading the files, with read-only inspection run on 2026-12-31 (stim 1.16.0).

## Source

- **Record:** Zenodo 6804040, "Data for 'Suppressing quantum errors by scaling a surface code logical qubit'", creator "Google Quantum AI Team", published on Zenodo 2022-07-14, licence CC-BY-4.0, DOI 10.5281/zenodo.6804040. Read from <https://zenodo.org/api/records/6804040>.
- **File:** `google_qec3v5_experiment_data.zip`, 315,490,804 bytes, MD5 `a7fd8b481c3087090093106382dc217d` (from the record; the download matched).
- **Paper:** the title above. `IMPLEMENTATION_PLAN.md` gives it as Nature 2023. I have not yet checked the journal details against the paper itself.
- **How to get it:** `python scripts/download_google_2023.py`. This downloads into `data/` (git-ignored), checks the MD5, and unpacks into `data/google_qec3v5_experiment_data/` (528 MB unpacked).

## Folder structure

The archive holds `README.txt` and **131 experiment folders**, named

```
{code}_b{basis}_d{distance}_r{rounds}_center_{row}_{col}
```

- `basis` is the logical observable that was tested, X or Z.
- `rounds` counts how many times each measure qubit was measured. The final data-qubit measurement is not counted as a round. **README**
- `row`, `col` are the chip coordinates of the patch's centre data qubit. **README**

The inventory is **checked**:

| Code | d | Bases | Rounds | Centres (patches) | Folders | Shots each |
|---|---|---|---|---|---|---|
| surface code | 3 | X, Z | 1, 3, 5, …, 25 (13 values) | (3,5), (5,3), (5,7), (7,5) | 104 | 50,000 |
| surface code | 5 | X, Z | 1, 3, 5, …, 25 (13 values) | (5,5) | 26 | 50,000 |
| repetition code | 25 | Z | 50 | (5,5) | 1 | 500,000 |

So for each surface-code (distance, patch, basis) there is a series of 13 experiments at different round counts. That series is what the plan's fit of P_L(r) = ½(1 − (1 − 2ε)^r) needs. There are 10 such series: 4 patches × 2 bases at d = 3, plus 1 patch × 2 bases at d = 5.

## Files in each folder

| File | What it is | Format |
|---|---|---|
| `properties.yml` | Experiment summary (keys below) | YAML |
| `layout.svg` | Diagram of the stabilizers, the observable and chip positions | SVG |
| `circuit_ideal.stim` | The circuit that was run, with `DETECTOR` and `OBSERVABLE_INCLUDE` annotations; no noise | Stim circuit |
| `circuit_noisy.stim` | The same circuit with a Pauli noise model added | Stim circuit |
| `circuit_detector_error_model.dem` | DEM derived from `circuit_noisy.stim` by Stim, with suggested graphlike decompositions | Stim DEM |
| `pij_from_even_for_odd.dem` | DEM reweighted from detection events of **even**-index shots; intended for decoding **odd**-index shots | Stim DEM |
| `pij_from_odd_for_even.dem` | DEM reweighted from detection events of **odd**-index shots; intended for decoding **even**-index shots | Stim DEM |
| `measurements.b8` | Raw hardware measurements | b8 |
| `sweep.b8` | Per-shot sweep bits, which set the data qubits' initial pattern (`CX sweep[k] q` becomes X or I) | b8 |
| `detection_events.b8` | Detection events derived from measurements and sweep | b8 |
| `obs_flips_actual.01` | Ground truth: whether the observable flipped relative to a noiseless run | 01 |
| `obs_flips_predicted_by_pymatching.01` | PyMatching predictions | 01 |
| `obs_flips_predicted_by_correlated_matching.01` | Google's internal correlated-matching predictions | 01 |
| `obs_flips_predicted_by_belief_matching.01` | Google's internal belief-matching predictions (surface code only) | 01 |
| `obs_flips_predicted_by_tensor_network_contraction.01` | Google's internal tensor-network predictions (surface code only) | 01 |

**Formats.**

- **b8** (**README**, sizes **checked**): bit-packed, little-endian bit order. Each shot is padded to a whole number of bytes, so a file holds `shots × ceil(bits / 8)` bytes. The number of bits per shot comes from `properties.yml`:
  - `circuit_measurements` for `measurements.b8`
  - `circuit_sweep_bits` for `sweep.b8`
  - `circuit_detectors` for `detection_events.b8`

  Every b8 file in all 131 folders has exactly the expected size.
- **01**: one line per shot, `0` or `1`. Every 01 file has exactly `shots` lines (**checked**).

**`properties.yml` keys** (the same 14 in every folder; **checked**): `type`, `basis`, `rounds`, `distance`, `data_qubits`, `measure_qubits`, `shots`, `center_data_qubit_row`, `center_data_qubit_col`, `circuit_measurements`, `circuit_sweep_bits`, `circuit_detectors`, `circuit_observables`, `circuit_qubits`. `type` is `surface_code_memory_experiment` or `repetition_code_memory_experiment`.

Example, `surface_code_bZ_d5_r13_center_5_5`: 49 qubits (25 data + 24 measure), 337 measurements, 25 sweep bits, 312 detectors, 1 observable, 50,000 shots. The 312 detectors are (d² − 1) · rounds = 24 · 13, which matches the formula for our own Stim circuits in Phase 3.

## Consistency checks

- **Detection events are derived data** (**README**, **checked**). Stim's measurements-to-detections conversion (`circuit_ideal.compile_m2d_converter()`, applied to `measurements.b8` and `sweep.b8`) reproduces `detection_events.b8` and `obs_flips_actual.01` bit for bit in **all 131 experiments**. So the loaders can read `detection_events.b8` and `obs_flips_actual.01` directly. The circuit is still needed for metadata and for building DEMs.
- **Only one observable** per experiment (**README**, **checked**: `circuit_observables` is 1 everywhere).
- **Example error counts** (d = 5, Z basis, 13 rounds, 50,000 shots; mismatches against `obs_flips_actual.01`):

  | Decoder | Mistakes |
  |---|---|
  | tensor network | 12,358 |
  | belief matching | 12,903 |
  | correlated matching | 14,431 |
  | PyMatching | 16,333 |

  The raw observable was flipped in 48.4% of these shots. These are counts read from the files, not results of ours.

## Noise models and DEMs included

- **`circuit_noisy.stim`** (**checked**, over all 131 circuits): the noise uses only `DEPOLARIZE1`, `DEPOLARIZE2` and `X_ERROR`. `M` instructions carry no flip probability; measurement error is modelled with `X_ERROR` before the measurement. Probabilities vary by qubit and by operation: the d = 5, 13-round circuit has 276 distinct values, from 0 to about 0.042. Some 4,350 noise instructions across the dataset have probability exactly 0.
- **`circuit_detector_error_model.dem`**: derived from `circuit_noisy.stim` with `stim analyze_errors --decompose_errors --fold_loops` (**README**). The README warns that regenerating it may differ slightly through float rounding.
- **`pij_from_even_for_odd.dem` / `pij_from_odd_for_even.dem`**: Google's own data-derived reweighting of the DEM, each estimated from one half of the shots (even or odd index; the first shot is index 0). The README recommends using each only on the *other* half. They have fewer error mechanisms than the circuit DEM: 4,566 and 4,647 against 5,759 in the d = 5, 13-round example.
- **DEM structure** (**checked**, all 393 DEM files):
  - The DEMs hold only `error` and `detector` instructions at the top level.
  - Every error's `^`-separated components have 1 or 2 detectors, so all of them convert with our `dem_to_matching_graph` without hitting its error cases.
  - Error probabilities lie between 1.3e-4 and 0.075 in the circuit DEMs, and between 5.3e-9 and 0.079 in the pij DEMs. None is ≤ 0 or ≥ 0.5, so our weight function accepts all of them.

## Decoder predictions included

| Prediction file | Configured with (**README**) | Present in |
|---|---|---|
| PyMatching | `circuit_detector_error_model.dem`, all shots | all 131 |
| correlated matching | `circuit_detector_error_model.dem`, all shots | all 131 |
| belief matching | `pij_from_even_for_odd.dem` on odd shots, `pij_from_odd_for_even.dem` on even shots | 130 (not the repetition code) |
| tensor network | as for belief matching | 130 (not the repetition code) |

## README discrepancies and caveats

- The README calls the ground-truth file both `obs_flips_actual.b8` and `obs_flips_actual.01`. Only **`obs_flips_actual.01`** exists in the folders, and it is in 01 format.
- The repetition-code folder holds only the full d = 25, 50-round experiment. The truncated and postselected variants used in the paper are not included (**README**). The README also points to a high-energy event near shot 57,775 in that experiment, which raised its logical error rate.
- The README does not say which PyMatching version made the predictions. Matching decoders can break ties differently between versions, so our rerun may differ from the file in a few shots even with the same DEM.

## What this means for the next steps (for discussion, nothing built yet)

- **Loaders** (step 3) can return, per folder: the ideal and noisy circuits; detection events as bit-packed `uint8`, shape `(shots, ceil(detectors / 8))`, which is the layout `UFDecoder.decode_batch` takes; actual observable flips; the three DEMs; and metadata from `properties.yml` plus the folder name.
- **Baseline** (step 4): "PyMatching with the dataset's own DEM" most naturally means `circuit_detector_error_model.dem` on all shots. That is the configuration behind `obs_flips_predicted_by_pymatching.01`, so the provided predictions are the target to reproduce.
- **Questions for Sai** before writing loaders:
  1. Include the repetition-code experiment in the loaders and baseline, or only the 130 surface-code experiments? It has no belief-matching or tensor-network predictions and no round series to fit ε from.
  2. Fit ε separately for each of the 10 (distance, patch, basis) series? Or also report a combined value per distance? The plan's fit is per experiment series, but doesn't say how to group patches.
  3. The pij DEMs are Google's own learned weights. Phase 5 learns weights ourselves; should the pij DEMs appear there as an extra comparison row? (Phase 5's decision, flagged now only because it shapes what the loaders return.)
