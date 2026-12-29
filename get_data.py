"""Fetch the Episode 2 inputs or verify local copies, without changing the row order."""

from pathlib import Path
from hashlib import sha256
from urllib.request import urlopen
from urllib.parse import quote
import argparse
import shutil
import tempfile

ROOT = Path(__file__).resolve().parent
COMMIT = "82af1443540fa9e046c317545c9b93cbbad573f8"
URL = (
    f"https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/{COMMIT}/"
    "Pantheon%2B_Data/4_DISTANCES_AND_COVAR/"
)
INPUTS = {
    Path(name).name: digest
    for digest, name in (
        line.split() for line in (ROOT / "SHA256SUMS").read_text().splitlines() if line
    )
}


def verify(file):
    digest = sha256(file.read_bytes()).hexdigest()
    if digest != INPUTS[file.name]:
        raise ValueError(
            f"Unexpected contents for {file}. Keep a backup, move it out of data/ and rerun get_data.py."
        )
    print("Verified", file.name, digest[:12])


def prepare(folder=None, check=False):
    data = ROOT / "data"
    data.mkdir(exist_ok=True)
    for name in INPUTS:
        dest = data / name
        if not dest.exists():
            if check:
                raise FileNotFoundError(
                    f"Missing {dest}. Run python get_data.py first."
                )
            if folder is None:
                print("Downloading", name, flush=True)
                stream = urlopen(URL + quote(name, safe=""), timeout=120)
            else:
                stream = (Path(folder) / name).open("rb")
            with stream, tempfile.TemporaryDirectory(dir=data) as tmp:
                candidate = Path(tmp) / name
                with candidate.open("wb") as handle:
                    shutil.copyfileobj(stream, handle)
                verify(candidate)
                candidate.replace(dest)
        else:
            verify(dest)
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--from-dir",
        type=Path,
        help="Copy the two release files from an offline folder",
    )
    group.add_argument(
        "--check", action="store_true", help="Verify only, never download"
    )
    args = parser.parse_args()
    prepare(args.from_dir, args.check)
