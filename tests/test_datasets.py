"""Loader tests on a small synthetic experiment folder laid out like the real dataset.

The fixture mirrors the format documented in docs/dataset_notes.md (folder name, flat
properties.yml, Stim circuits and DEMs, b8 detection events, 01 observable files). Like the
repetition-code folder, it lacks the belief-matching and tensor-network prediction files.
"""

import json
from pathlib import Path

import numpy as np
import pytest
import stim

from realqec.datasets import (
    DatasetFormatError,
    ExperimentKey,
    list_experiments,
    list_willow_experiments,
    load_experiment,
    load_willow_experiment,
    parse_folder_name,
    parse_willow_path,
    read_01,
    read_properties,
)
from realqec.sim import repetition_memory_circuit, surface_memory_circuit

SHOTS = 64
NAME = "surface_code_bZ_d3_r03_center_5_7"


def write_experiment(
    root: Path, name: str = NAME, shots: int = SHOTS, properties_rounds: int | None = None
) -> dict:
    """Write a fake experiment folder and return what was written, for comparison.

    The circuit's code, distance and rounds follow the folder name. `properties_rounds`
    overrides the rounds written to properties.yml, to make the two disagree.
    """
    key = parse_folder_name(name)
    folder = root / name
    folder.mkdir(parents=True)
    if key.code == "surface_code":
        noisy = surface_memory_circuit(key.distance, 0.02, rounds=key.rounds)
    else:
        noisy = repetition_memory_circuit(key.distance, 0.02, "circuit_level", rounds=key.rounds)
    ideal = noisy.without_noise()
    dem = noisy.detector_error_model(decompose_errors=True)
    detectors, observables = noisy.compile_detector_sampler(seed=11).sample(
        shots, separate_observables=True
    )
    properties = {
        "type": f"{key.code}_memory_experiment",
        "basis": key.basis,
        "rounds": key.rounds if properties_rounds is None else properties_rounds,
        "distance": key.distance,
        "shots": shots,
        "center_data_qubit_row": key.center[0],
        "center_data_qubit_col": key.center[1],
        "circuit_measurements": ideal.num_measurements,
        "circuit_sweep_bits": 0,
        "circuit_detectors": ideal.num_detectors,
        "circuit_observables": 1,
    }
    (folder / "properties.yml").write_text("".join(f"{k}: {v}\n" for k, v in properties.items()))
    (folder / "circuit_ideal.stim").write_text(str(ideal))
    (folder / "circuit_noisy.stim").write_text(str(noisy))
    for file in (
        "circuit_detector_error_model.dem",
        "pij_from_even_for_odd.dem",
        "pij_from_odd_for_even.dem",
    ):
        (folder / file).write_text(str(dem))
    stim.write_shot_data_file(
        data=detectors,
        path=str(folder / "detection_events.b8"),
        format="b8",
        num_detectors=ideal.num_detectors,
    )
    (folder / "obs_flips_actual.01").write_text("".join(f"{int(b)}\n" for b in observables[:, 0]))
    predicted = observables[:, 0] ^ (np.arange(shots) % 5 == 0)
    for file in (
        "obs_flips_predicted_by_pymatching.01",
        "obs_flips_predicted_by_correlated_matching.01",
    ):
        (folder / file).write_text("".join(f"{int(b)}\n" for b in predicted))
    return {
        "folder": folder,
        "detectors": detectors,
        "observables": observables[:, 0],
        "predicted": predicted,
        "num_detectors": ideal.num_detectors,
    }


@pytest.fixture
def written(tmp_path: Path) -> dict:
    return write_experiment(tmp_path)


def test_parse_folder_name() -> None:
    assert parse_folder_name("surface_code_bX_d5_r13_center_5_5") == ExperimentKey(
        code="surface_code", basis="X", distance=5, rounds=13, center=(5, 5)
    )
    assert parse_folder_name("repetition_code_bZ_d25_r50_center_5_5").code == "repetition_code"


def test_parse_folder_name_rejects_other_names() -> None:
    with pytest.raises(DatasetFormatError, match="does not match"):
        parse_folder_name("surface_code_d3_r03")


def test_load_experiment_returns_what_was_written(written: dict) -> None:
    experiment = load_experiment(written["folder"])
    assert experiment.key == parse_folder_name(NAME)
    assert experiment.key.patch == ("surface_code", 3, (5, 7))
    assert experiment.shots == SHOTS
    assert experiment.num_detectors == written["num_detectors"]
    unpacked = np.unpackbits(experiment.detection_events, axis=1, bitorder="little")
    assert np.array_equal(unpacked[:, : written["num_detectors"]], written["detectors"])
    assert experiment.detection_events.shape == (SHOTS, (written["num_detectors"] + 7) // 8)
    assert np.array_equal(experiment.obs_flips, written["observables"])
    assert sorted(experiment.dems) == ["circuit", "pij_from_even_for_odd", "pij_from_odd_for_even"]
    assert sorted(experiment.predictions) == ["correlated_matching", "pymatching"]
    assert np.array_equal(experiment.predictions["pymatching"], written["predicted"])


def test_list_experiments_filters_by_code(tmp_path: Path) -> None:
    write_experiment(tmp_path, "surface_code_bZ_d3_r03_center_5_7")
    write_experiment(tmp_path, "surface_code_bX_d3_r03_center_5_7")
    (tmp_path / "not_an_experiment").mkdir()
    (tmp_path / "README.txt").write_text("readme")
    names = [p.name for p in list_experiments(tmp_path)]
    assert names == ["surface_code_bX_d3_r03_center_5_7", "surface_code_bZ_d3_r03_center_5_7"]
    assert list_experiments(tmp_path, code="repetition_code") == []


def test_truncated_detection_events_are_rejected(written: dict) -> None:
    path = written["folder"] / "detection_events.b8"
    path.write_bytes(path.read_bytes()[:-1])
    with pytest.raises(DatasetFormatError, match="bytes, expected 64 shots"):
        load_experiment(written["folder"])


def test_bits_in_padding_are_rejected(tmp_path: Path) -> None:
    # Surface-code circuits have (d^2 - 1) * rounds detectors, always a multiple of 8, so use a
    # repetition code with (3 - 1) * (2 + 1) = 6 detectors to get padding bits.
    written = write_experiment(tmp_path, "repetition_code_bZ_d3_r02_center_5_7")
    path = written["folder"] / "detection_events.b8"
    data = bytearray(path.read_bytes())
    assert written["num_detectors"] % 8 != 0, "fixture needs padding bits to test"
    data[(written["num_detectors"] + 7) // 8 - 1] |= 0x80
    path.write_bytes(bytes(data))
    with pytest.raises(DatasetFormatError, match="padding"):
        load_experiment(written["folder"])


def test_folder_name_must_agree_with_properties(tmp_path: Path) -> None:
    written = write_experiment(tmp_path, properties_rounds=5)
    with pytest.raises(DatasetFormatError, match="rounds = '5'.*implies '3'"):
        load_experiment(written["folder"])


def test_read_01_rejects_wrong_count_and_bad_lines(tmp_path: Path) -> None:
    path = tmp_path / "x.01"
    path.write_text("0\n1\n")
    assert read_01(path, 2).tolist() == [False, True]
    with pytest.raises(DatasetFormatError, match="2 lines, expected 3"):
        read_01(path, 3)
    path.write_text("0\n2\n")
    with pytest.raises(DatasetFormatError, match="exactly '0' or '1'"):
        read_01(path, 2)


def test_read_properties_rejects_nested_yaml(tmp_path: Path) -> None:
    path = tmp_path / "properties.yml"
    path.write_text("shots: 5\nnested:\n  key: value\n")
    with pytest.raises(DatasetFormatError, match="flat 'key: value'"):
        read_properties(path)


# --- Willow layout --------------------------------------------------------------------------


def write_willow_experiment(
    root: Path, patch: str, basis: str, rounds: int, shots: int = 40, metadata_rounds=None
) -> dict:
    """A fake Willow folder: patch/basis/rNN with metadata.json, b8 files and one pathway."""
    folder = root / patch / basis / f"r{rounds:02d}"
    pathway = folder / "decoding_results" / "pymatching_decoder_with_si1000_prior"
    pathway.mkdir(parents=True)
    distance = int(patch.split("_")[0][1:])
    noisy = surface_memory_circuit(distance, 0.02, rounds=rounds)
    ideal = noisy.without_noise()
    detectors, observables = noisy.compile_detector_sampler(seed=5).sample(
        shots, separate_observables=True
    )
    metadata = {
        "basis": basis,
        "rounds": rounds if metadata_rounds is None else metadata_rounds,
        "shots": shots,
        "distance": distance,
        "data_qubit_coords": [],
        "meas_qubit_coords": [],
    }
    (folder / "metadata.json").write_text(json.dumps(metadata))
    (folder / "circuit_ideal.stim").write_text(str(ideal))
    (folder / "circuit_noisy_si1000.stim").write_text(str(noisy))
    stim.write_shot_data_file(
        data=detectors,
        path=str(folder / "detection_events.b8"),
        format="b8",
        num_detectors=ideal.num_detectors,
    )
    stim.write_shot_data_file(
        data=observables,
        path=str(folder / "obs_flips_actual.b8"),
        format="b8",
        num_observables=1,
    )
    (pathway / "error_model.dem").write_text(str(noisy.detector_error_model()))
    stim.write_shot_data_file(
        data=observables,
        path=str(pathway / "obs_flips_predicted.b8"),
        format="b8",
        num_observables=1,
    )
    return {"folder": folder, "detectors": detectors, "observables": observables[:, 0]}


def test_load_willow_experiment_returns_what_was_written(tmp_path: Path) -> None:
    written = write_willow_experiment(tmp_path, "d3_at_q6_7", "X", 2)
    experiment = load_willow_experiment(written["folder"])
    assert experiment.key == ExperimentKey("xzzx_surface_code", "X", 3, 2, (6, 7))
    assert experiment.shots == 40
    unpacked = np.unpackbits(experiment.detection_events, axis=1, bitorder="little")
    assert np.array_equal(unpacked[:, : experiment.num_detectors], written["detectors"])
    assert np.array_equal(experiment.obs_flips, written["observables"])
    assert list(experiment.predictions) == ["pymatching_decoder_with_si1000_prior"]
    assert list(experiment.dems) == ["pymatching_decoder_with_si1000_prior"]
    assert load_willow_experiment(written["folder"], with_dems=False).dems == {}


def test_list_willow_experiments_sorts_rounds_numerically(tmp_path: Path) -> None:
    for rounds in (10, 2):
        write_willow_experiment(tmp_path, "d3_at_q6_7", "Z", rounds)
    write_willow_experiment(tmp_path, "d3_at_q4_5", "Z", 2)
    names = [str(p.relative_to(tmp_path)) for p in list_willow_experiments(tmp_path)]
    assert names == ["d3_at_q4_5/Z/r02", "d3_at_q6_7/Z/r02", "d3_at_q6_7/Z/r10"]


def test_willow_metadata_must_agree_with_folder_names(tmp_path: Path) -> None:
    written = write_willow_experiment(tmp_path, "d3_at_q6_7", "X", 2, metadata_rounds=3)
    with pytest.raises(DatasetFormatError, match="rounds = 3.*imply 2"):
        load_willow_experiment(written["folder"])


def test_bad_willow_path_is_rejected() -> None:
    with pytest.raises(DatasetFormatError, match="not a dN_at_qR_C"):
        parse_willow_path(Path("d3_at_q6_7/Y/r10"))
