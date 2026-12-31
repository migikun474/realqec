"""Download and unpack the smallest archive of Google Quantum AI's Willow dataset into data/.

Source: Zenodo record 13273331, "Data for 'Quantum error correction below the surface code
threshold'", Google Quantum AI, CC-BY-4.0, version 1.0.0.
    https://zenodo.org/records/13273331
The record has four archives (112.5 GB in total). This script fetches only the smallest,
the 105-qubit d = 3/5/7 surface-code set (5.72 GB). Its name, size and MD5 were read from the
record's API on 2027-01-01:
    https://zenodo.org/api/records/13273331

Writes:
    data/google_105Q_surface_code_d3_d5_d7.zip   the archive, checked against EXPECTED_MD5
    data/google_105Q_surface_code_d3_d5_d7/      its contents

Run from the repository root: python scripts/download_willow.py
Skips the download if a zip with the right MD5 is already there.
"""

import hashlib
import sys
import urllib.error
import urllib.request
import zipfile
from pathlib import Path

RECORD_URL = "https://zenodo.org/records/13273331"
FILE_NAME = "google_105Q_surface_code_d3_d5_d7.zip"
DOWNLOAD_URL = f"https://zenodo.org/api/records/13273331/files/{FILE_NAME}/content"
EXPECTED_SIZE = 5_716_907_033
EXPECTED_MD5 = "21fa6ad35b395d838ebcdbc92e364a12"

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
        with urllib.request.urlopen(DOWNLOAD_URL, timeout=120) as response, part.open("wb") as f:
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
