"""Download and unpack Google Quantum AI's 2023 surface-code dataset into data/.

Source: Zenodo record 6804040, "Data for 'Suppressing quantum errors by scaling a surface code
logical qubit'", Google Quantum AI Team, CC-BY-4.0.
    https://zenodo.org/records/6804040
The file name, size and MD5 below were read from that record's API on 2026-12-31:
    https://zenodo.org/api/records/6804040

Writes:
    data/google_qec3v5_experiment_data.zip   the archive, checked against EXPECTED_MD5
    data/google_qec3v5_experiment_data/      its contents

Run from the repository root: python scripts/download_google_2023.py
Skips the download if a zip with the right MD5 is already there.
"""

import hashlib
import sys
import urllib.error
import urllib.request
import zipfile
from pathlib import Path

RECORD_URL = "https://zenodo.org/records/6804040"
FILE_NAME = "google_qec3v5_experiment_data.zip"
DOWNLOAD_URL = f"https://zenodo.org/api/records/6804040/files/{FILE_NAME}/content"
EXPECTED_SIZE = 315_490_804
EXPECTED_MD5 = "a7fd8b481c3087090093106382dc217d"

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
ZIP_PATH = DATA / FILE_NAME
EXTRACT_DIR = DATA / FILE_NAME.removesuffix(".zip")
CHUNK = 1 << 20


def md5_of(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as f:
        while chunk := f.read(CHUNK):
            digest.update(chunk)
    return digest.hexdigest()


def manual_instructions(reason: str) -> str:
    return (
        f"Automatic download failed: {reason}\n"
        f"Download it by hand instead:\n"
        f"  1. Open {RECORD_URL}\n"
        f"  2. Download {FILE_NAME} ({EXPECTED_SIZE:,} bytes)\n"
        f"  3. Save it as {ZIP_PATH}\n"
        f"  4. Re-run this script; it checks the MD5 ({EXPECTED_MD5}) and unpacks the archive."
    )


def download() -> None:
    """Stream the archive to a .part file, checking the MD5 as it arrives."""
    part = ZIP_PATH.with_suffix(".zip.part")
    digest = hashlib.md5()
    received = 0
    try:
        with urllib.request.urlopen(DOWNLOAD_URL, timeout=60) as response, part.open("wb") as f:
            while chunk := response.read(CHUNK):
                f.write(chunk)
                digest.update(chunk)
                received += len(chunk)
                print(f"\r{received / 1e6:7.1f} / {EXPECTED_SIZE / 1e6:.1f} MB", end="", flush=True)
        print()
    except (urllib.error.URLError, TimeoutError, OSError) as error:
        part.unlink(missing_ok=True)
        sys.exit(manual_instructions(str(error)))
    if digest.hexdigest() != EXPECTED_MD5:
        part.unlink(missing_ok=True)
        sys.exit(manual_instructions(f"MD5 was {digest.hexdigest()}, expected {EXPECTED_MD5}"))
    part.rename(ZIP_PATH)


def extract() -> None:
    """Unpack the archive, refusing any member that would land outside EXTRACT_DIR."""
    target = EXTRACT_DIR.resolve()
    with zipfile.ZipFile(ZIP_PATH) as archive:
        for member in archive.namelist():
            if not (target / member).resolve().is_relative_to(target):
                sys.exit(f"refusing to extract {member!r}: it would land outside {target}")
        archive.extractall(target)
    print(f"unpacked {len(archive.namelist())} entries into {EXTRACT_DIR}")


def main() -> None:
    DATA.mkdir(exist_ok=True)
    if ZIP_PATH.exists() and md5_of(ZIP_PATH) == EXPECTED_MD5:
        print(f"{ZIP_PATH} already present with the expected MD5")
    else:
        ZIP_PATH.unlink(missing_ok=True)
        download()
        print(f"downloaded {ZIP_PATH}, MD5 {EXPECTED_MD5} matches")
    extract()


if __name__ == "__main__":
    main()
