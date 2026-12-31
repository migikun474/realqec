# Dataset notes: Google Willow (105-qubit) surface-code data

Stretch phase S1. These notes were written from the archive's own `README/README.md`, read in full, and from read-only inspection of the files on 2027-01-01 (stim 1.16.0). Facts marked **README** come from that file; facts marked **checked** were confirmed against the files.

## Source

- **Record:** Zenodo 13273331, "Data for 'Quantum error correction below the surface code threshold'", Google Quantum AI, version 1.0.0, 2024-08-26, CC-BY-4.0. Read from <https://zenodo.org/api/records/13273331>.
- **The record holds four archives, 112.5 GB in all.** Only the smallest was downloaded, as the plan asks, with Sai's OK since it is over 1 GB:
  - `google_105Q_surface_code_d3_d5_d7.zip`, 5,716,907,033 bytes, MD5 `21fa6ad35b395d838ebcdbc92e364a12`. The download matched.
  - It unpacks to 12 GB.
  - Script: `scripts/download_willow.py` → `data/google_105Q_surface_code_d3_d5_d7/` (git-ignored).
- The README lists the 2023 dataset (Zenodo 6804040) as related and cites its paper as Google Quantum AI, "Suppressing quantum errors by scaling a surface code logical qubit", Nature 614, 676–681 (2023). This independently confirms the citation in `IMPLEMENTATION_PLAN.md`.

## Layout

The data sits in nested folders, `patch/basis/rNN` (**README**, **checked**):

- **Patches:** 14, named `dN_at_qR_C` for distance N with centre qubit (R, C).
  - 9 at d = 3
  - 4 at d = 5
  - 1 at d = 7 (`d7_at_q6_7`)
- **Bases:** `X` and `Z`. The README notes these are arbitrary labels for the **XZZX surface code** used here; the protected observable is defined in each `circuit_ideal.stim`.
- **Rounds:** 15 round counts per patch and basis: 1, 10, 13, 30, 50, 70, 90, …, 250.
- **Total:** 420 experiment folders, each with 50,000 shots.

## Files in each experiment folder

| File | What it is | Format |
|---|---|---|
| `circuit_ideal.stim` | The circuit run on hardware, with detectors and the observable | Stim circuit |
| `circuit_noisy_si1000.stim` | The same circuit with Google's SI1000 noise at p = 0.001 | Stim circuit |
| `measurements.b8` | Raw measurements | b8, `num_measurements` bits |
| `sweep_bits.b8` | Data-qubit initial patterns (`CX sweep[k] q`) | b8 |
| `detection_events.b8` | Detection events | b8, `num_detectors` bits |
| `obs_flips_actual.b8` | Ground truth (1 bit per shot); **b8, not 01 as in 2023** | b8 |
| `metadata.json` | `basis`, `distance`, `rounds`, `shots`, `data_qubit_coords`, `meas_qubit_coords` | JSON |
| `decoding_results/<pathway>/error_model.dem` | The prior DEM for that pathway | Stim DEM |
| `decoding_results/<pathway>/obs_flips_predicted.b8` | That pathway's predictions | b8 |

**Checked:**

- All 420 folders have this exact set of files.
- Every b8 file has the size its circuit implies: shots × ceil(bits / 8).
- `metadata.json` always has the same six keys.

## Decoding pathways (provided predictions)

| Pathway | Decoder (**README**) | Prior | Present in |
|---|---|---|---|
| `correlated_matching_decoder_with_si1000_prior` | correlated matching (sparse blossom with two-step re-weighting) | SI1000 | 420 |
| `correlated_matching_decoder_with_rl_optimized_prior` | same | prior optimised with reinforcement learning, jointly for all d = 3 and d = 5 patches, on 13-cycle calibration data | 420 |
| `harmony_decoder_with_si1000_prior` | Harmony: an ensemble of 51 correlated matchers | SI1000 | 420 |
| `harmony_decoder_with_rl_optimized_prior` | same | RL-optimised | 420 |
| `libra_decoder_with_rl_optimized_prior` | Libra: an ensemble of 51 correlated matchers | RL-optimised | 364 |

**There is no plain PyMatching pathway.** The README's Example 2 shows how to produce one, from `circuit_noisy_si1000.stim`, but its output is not shipped. So unlike the 2023 data, there is no PyMatching prediction file to reproduce shot for shot. Our PyMatching baseline can only be *compared* with Google's correlated-matching decoders, which should be more accurate.

The README does not say whether the "13-cycle calibration data" used to optimise the RL prior is the `r13` experiments in this archive. So the RL-prior pathways cannot be assumed to be held out at r = 13.

## Consistency checks

- **m2d:** Stim's measurements-to-detections conversion (`circuit_ideal` + `measurements.b8` + `sweep_bits.b8`) reproduces `detection_events.b8` and `obs_flips_actual.b8` bit for bit in **56 of 56** folders checked: the shortest and longest run of every patch and basis.
- **Gates** (d5_at_q4_7, X, r10): H, CZ, X, Y, R, M and a sweep-controlled CX. That is within the SI1000 gate set, so `realqec.si1000` accepts these circuits.

## Google's SI1000 file compared with `realqec.si1000`

On the same circuit (d5_at_q4_7, X, r10) at p = 0.001:

| Rule | Google's `circuit_noisy_si1000.stim` | `add_si1000_noise(circuit_ideal, 0.001)` |
|---|---|---|
| CZ(p): DEPOLARIZE2(0.001) | 800 | 800 |
| MZ(5p) | 265 (as `M(0.005)`) | 265 (as `X_ERROR(0.005)`, the same channel) |
| InitZ(2p): X_ERROR(0.002) | 243 | 243 |
| AnyClifford1 / Idle: DEPOLARIZE1(0.0001) | 3,886 qubit-steps | 3,716 |
| ResonatorIdle: DEPOLARIZE1(0.002) | 293 | 480 |
| DEPOLARIZE1(0.001) on measured qubits | 265 | none (not in Table 2) |

Expected detection fraction: Google's 0.0277, ours 0.0315.

The two agree on gates, measurement and reset. They differ in how ResonatorIdle and Idle are assigned:
- We give ResonatorIdle to every qubit not being measured, which is Table 1 read literally.
- Google's file gives it to fewer qubits.
- Google's file also adds a p-strength depolarization after each measurement.

Without Google's generator code, the exact rule can't be settled. **For Willow, the "SI1000 prior" is Google's own file**, as the README intends. `realqec.si1000` is left as it is, following the paper's text and matching ftqasm.

## What this means for the analysis

- **Loaders:** need a second reader for this layout (`metadata.json`, b8 observables, pathway folders). Detection events are bit-packed as before.
- **Baseline:** PyMatching and UF with Google's SI1000 prior on all shots, compared with the provided correlated-matching (SI1000 prior) predictions.
- **Learned weights:** p_ij from detection events, held out exactly as in Phase 5.
- **ε:** fitted per (patch, basis) over the 15 round counts, as in Phase 4.
- **Size:** at d = 7, r = 250 a shot has 48 × 250 = 12,000 detectors. The p_ij estimator needs a sparse, per-edge computation instead of a full detector-by-detector matrix.
