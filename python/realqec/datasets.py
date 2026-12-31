"""Loaders for Google Quantum AI's 2023 surface-code dataset (Zenodo record 6804040).

The format is described in `docs/dataset_notes.md`, which was written from the dataset's own
README and checked against the files. Each experiment folder is named
`{code}_b{basis}_d{distance}_r{rounds}_center_{row}_{col}`.

The loaders check what they read against `properties.yml` and the folder name, and raise
`DatasetFormatError` on any mismatch instead of guessing.
"""

import json
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import stim

FOLDER_PATTERN = re.compile(
    r"(?P<code>[a-z_]+)_b(?P<basis>[XZ])_d(?P<distance>\d+)_r(?P<rounds>\d+)"
    r"_center_(?P<row>\d+)_(?P<col>\d+)"
)
# Short name -> file name for the DEMs the dataset provides.
DEM_FILES = {
    "circuit": "circuit_detector_error_model.dem",
    "pij_from_even_for_odd": "pij_from_even_for_odd.dem",
    "pij_from_odd_for_even": "pij_from_odd_for_even.dem",
}
# Short name -> file name for the provided decoder predictions. Not every folder has all four.
PREDICTION_FILES = {
    "pymatching": "obs_flips_predicted_by_pymatching.01",
    "correlated_matching": "obs_flips_predicted_by_correlated_matching.01",
    "belief_matching": "obs_flips_predicted_by_belief_matching.01",
    "tensor_network_contraction": "obs_flips_predicted_by_tensor_network_contraction.01",
}


class DatasetFormatError(ValueError):
    """A file does not match the documented dataset format."""


@dataclass(frozen=True)
class ExperimentKey:
    """The metadata in an experiment folder's name."""

    code: str
    basis: str
    distance: int
    rounds: int
    center: tuple[int, int]

    @property
    def patch(self) -> tuple[str, int, tuple[int, int]]:
        """(code, distance, centre): which patch of the chip, ignoring basis and rounds."""
        return self.code, self.distance, self.center


@dataclass(frozen=True)
class Experiment:
    """One experiment folder, loaded and checked."""

    path: Path
    key: ExperimentKey
    shots: int
    num_detectors: int
    circuit_ideal: stim.Circuit
    circuit_noisy: stim.Circuit
    #: Bit-packed detection events, shape `(shots, ceil(num_detectors / 8))`, Stim's `b8`
    #: little-endian layout (what `UFDecoder.decode_batch` and PyMatching take).
    detection_events: np.ndarray
    #: Whether the observable actually flipped in each shot, shape `(shots,)`.
    obs_flips: np.ndarray
    #: The DEMs present, keyed as in `DEM_FILES`.
    dems: dict[str, stim.DetectorErrorModel]
    #: The provided decoder predictions present, keyed as in `PREDICTION_FILES`.
    predictions: dict[str, np.ndarray]


def parse_folder_name(name: str) -> ExperimentKey:
    """Parse `{code}_b{basis}_d{distance}_r{rounds}_center_{row}_{col}`."""
    match = FOLDER_PATTERN.fullmatch(name)
    if match is None:
        raise DatasetFormatError(f"{name!r} does not match the experiment folder pattern")
    return ExperimentKey(
        code=match["code"],
        basis=match["basis"],
        distance=int(match["distance"]),
        rounds=int(match["rounds"]),
        center=(int(match["row"]), int(match["col"])),
    )


def list_experiments(root: Path, code: str | None = None) -> list[Path]:
    """Experiment folders under `root`, sorted by name, optionally only those of one `code`."""
    folders = sorted(
        p for p in Path(root).iterdir() if p.is_dir() and FOLDER_PATTERN.fullmatch(p.name)
    )
    if code is not None:
        folders = [p for p in folders if parse_folder_name(p.name).code == code]
    return folders


def read_properties(path: Path) -> dict[str, str]:
    """Read `properties.yml`, which holds only flat `key: value` lines in this dataset."""
    properties = {}
    for number, line in enumerate(Path(path).read_text().splitlines(), start=1):
        if not line.strip():
            continue
        key, sep, value = line.partition(":")
        if not sep or line.startswith((" ", "\t", "-")) or not value.strip():
            raise DatasetFormatError(f"{path}:{number}: expected a flat 'key: value' line")
        properties[key.strip()] = value.strip()
    return properties


def read_b8(path: Path, shots: int, bits_per_shot: int) -> np.ndarray:
    """Read a `b8` file as bit-packed bytes, shape `(shots, ceil(bits_per_shot / 8))`."""
    row_bytes = (bits_per_shot + 7) // 8
    data = np.fromfile(path, dtype=np.uint8)
    if data.size != shots * row_bytes:
        raise DatasetFormatError(
            f"{path}: {data.size} bytes, expected {shots} shots x {row_bytes} bytes"
        )
    return data.reshape(shots, row_bytes)


def read_01(path: Path, shots: int) -> np.ndarray:
    """Read a one-bit-per-shot `01` file (one `0` or `1` per line) as a bool array."""
    lines = Path(path).read_text().split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    if len(lines) != shots:
        raise DatasetFormatError(f"{path}: {len(lines)} lines, expected {shots}")
    values = np.array(lines)
    if not np.isin(values, ["0", "1"]).all():
        raise DatasetFormatError(f"{path}: every line must be exactly '0' or '1'")
    return values == "1"


def _check_properties(path: Path, key: ExperimentKey, properties: dict[str, str]) -> None:
    expected = {
        "basis": key.basis,
        "distance": str(key.distance),
        "rounds": str(key.rounds),
        "center_data_qubit_row": str(key.center[0]),
        "center_data_qubit_col": str(key.center[1]),
        "type": f"{key.code}_memory_experiment",
        "circuit_observables": "1",
    }
    for name, value in expected.items():
        if properties.get(name) != value:
            raise DatasetFormatError(
                f"{path}: properties.yml has {name} = {properties.get(name)!r}, "
                f"but the folder name implies {value!r}"
            )


def load_experiment(path: Path) -> Experiment:
    """Load and check one experiment folder."""
    path = Path(path)
    key = parse_folder_name(path.name)
    properties = read_properties(path / "properties.yml")
    _check_properties(path, key, properties)
    shots = int(properties["shots"])
    num_detectors = int(properties["circuit_detectors"])

    circuit_ideal = stim.Circuit((path / "circuit_ideal.stim").read_text())
    circuit_noisy = stim.Circuit((path / "circuit_noisy.stim").read_text())
    if circuit_ideal.num_detectors != num_detectors:
        raise DatasetFormatError(
            f"{path}: circuit_ideal.stim has {circuit_ideal.num_detectors} detectors, "
            f"properties.yml says {num_detectors}"
        )

    detection_events = read_b8(path / "detection_events.b8", shots, num_detectors)
    padding = num_detectors % 8
    if padding and (detection_events[:, -1] >> padding).any():
        raise DatasetFormatError(f"{path}: detection_events.b8 has bits set in its padding")

    dems = {}
    for name, file in DEM_FILES.items():
        if (path / file).exists():
            dem = stim.DetectorErrorModel((path / file).read_text())
            if dem.num_detectors != num_detectors:
                raise DatasetFormatError(
                    f"{path / file}: {dem.num_detectors} detectors, expected {num_detectors}"
                )
            dems[name] = dem

    return Experiment(
        path=path,
        key=key,
        shots=shots,
        num_detectors=num_detectors,
        circuit_ideal=circuit_ideal,
        circuit_noisy=circuit_noisy,
        detection_events=detection_events,
        obs_flips=read_01(path / "obs_flips_actual.01", shots),
        dems=dems,
        predictions={
            name: read_01(path / file, shots)
            for name, file in PREDICTION_FILES.items()
            if (path / file).exists()
        },
    )


# --- Willow (Zenodo 13273331), documented in docs/willow_notes.md -------------------------

WILLOW_PATCH_PATTERN = re.compile(r"d(?P<distance>\d+)_at_q(?P<row>\d+)_(?P<col>\d+)")
WILLOW_ROUNDS_PATTERN = re.compile(r"r(?P<rounds>\d+)")
WILLOW_CODE = "xzzx_surface_code"


def parse_willow_path(path: Path) -> ExperimentKey:
    """Parse `.../dN_at_qR_C/{X,Z}/rNN` into an `ExperimentKey`."""
    path = Path(path)
    patch, basis, rounds = path.parts[-3:]
    patch_match = WILLOW_PATCH_PATTERN.fullmatch(patch)
    rounds_match = WILLOW_ROUNDS_PATTERN.fullmatch(rounds)
    if patch_match is None or rounds_match is None or basis not in ("X", "Z"):
        raise DatasetFormatError(f"{path} is not a dN_at_qR_C/{{X,Z}}/rNN experiment folder")
    return ExperimentKey(
        code=WILLOW_CODE,
        basis=basis,
        distance=int(patch_match["distance"]),
        rounds=int(rounds_match["rounds"]),
        center=(int(patch_match["row"]), int(patch_match["col"])),
    )


def list_willow_experiments(root: Path) -> list[Path]:
    """Willow experiment folders under `root`, sorted by patch, basis and round count."""
    folders = [p.parent for p in Path(root).rglob("metadata.json")]

    def order(folder: Path) -> tuple:
        key = parse_willow_path(folder)
        return key.distance, key.center, key.basis, key.rounds

    return sorted(folders, key=order)


def _read_willow_bits(path: Path, shots: int) -> np.ndarray:
    """A one-bit-per-shot b8 file (each shot padded to a byte) as a bool array."""
    data = read_b8(path, shots, 1)[:, 0]
    if (data >> 1).any():
        raise DatasetFormatError(f"{path} has bits set in its padding")
    return data == 1


def load_willow_experiment(path: Path, with_dems: bool = True) -> Experiment:
    """Load and check one Willow experiment folder.

    `dems` holds each decoding pathway's prior (`with_dems=False` skips parsing them, which is
    slow for long experiments); `predictions` holds each pathway's predictions. The noisy
    circuit is Google's `circuit_noisy_si1000.stim`.
    """
    path = Path(path)
    key = parse_willow_path(path)
    metadata = json.loads((path / "metadata.json").read_text())
    expected = {"basis": key.basis, "distance": key.distance, "rounds": key.rounds}
    for name, value in expected.items():
        if metadata.get(name) != value:
            raise DatasetFormatError(
                f"{path}: metadata.json has {name} = {metadata.get(name)!r}, "
                f"but the folder names imply {value!r}"
            )
    shots = int(metadata["shots"])
    circuit_ideal = stim.Circuit((path / "circuit_ideal.stim").read_text())
    circuit_noisy = stim.Circuit((path / "circuit_noisy_si1000.stim").read_text())
    num_detectors = circuit_ideal.num_detectors
    if circuit_ideal.num_observables != 1:
        raise DatasetFormatError(
            f"{path}: expected 1 observable, found {circuit_ideal.num_observables}"
        )
    detection_events = read_b8(path / "detection_events.b8", shots, num_detectors)
    padding = num_detectors % 8
    if padding and (detection_events[:, -1] >> padding).any():
        raise DatasetFormatError(f"{path}: detection_events.b8 has bits set in its padding")

    dems, predictions = {}, {}
    for pathway in sorted(p for p in (path / "decoding_results").iterdir() if p.is_dir()):
        predictions[pathway.name] = _read_willow_bits(pathway / "obs_flips_predicted.b8", shots)
        if with_dems:
            dems[pathway.name] = stim.DetectorErrorModel((pathway / "error_model.dem").read_text())

    return Experiment(
        path=path,
        key=key,
        shots=shots,
        num_detectors=num_detectors,
        circuit_ideal=circuit_ideal,
        circuit_noisy=circuit_noisy,
        detection_events=detection_events,
        obs_flips=_read_willow_bits(path / "obs_flips_actual.b8", shots),
        dems=dems,
        predictions=predictions,
    )
