"""Restore the six files that exceed GitHub's per-file limit."""
import gzip
import hashlib
from pathlib import Path
import tempfile

ROOT = Path(__file__).resolve().parents[2]
FILES = {
    "tables/matrices/bacteria.csv": "cf92f17d4d9e45372e93cee8c74a62cd6ccd3f861c627bee0ede993f167a096e",
    "tables/matrices/viruses_filtered.csv": "a203cbc901f6fd770c9d16f2c11768a810e1c0c34a29ed0d8d28b188015829b9",
    "visualization/fig5/rds/age_bacterial_genus_inputs.rds": "73e269f71d13aad64e94d90c4ba3f1e25e9770b3f131c6f1d9973139740ffbc1",
    "visualization/fig7/rds/cohort.rds": "fd14888859b5822f8f8c22cfdf61a5964465d273a772d1b724519f5a0deab1f9",
    "visualization/fig7/rds/ordination.rds": "903a790afaeefe6425add465fb502600aef54a765c6d613aa302749401ed3a5e",
    "visualization/fig7/rds/supplement_distances.rds": "a2521ac52f08054a01938d8ccbde96868cbe93492c5f404e37757e7ad70f16bb"
}


def check(path, expected):
    with path.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != expected:
            raise ValueError(f"Checksum mismatch: {path.name}")


def unpack(name, expected):
    path = ROOT / name
    if path.is_file():
        check(path, expected)
        return
    if path.suffix == ".csv":
        sources = [path.with_suffix(".csv.gz")]
        read = gzip.open
    else:
        sources = sorted(path.parent.glob(path.name + ".[0-9][0-9][0-9]"))
        read = open
    if not sources or not all(source.is_file() for source in sources):
        raise FileNotFoundError(f"Missing input for {name}")
    print(f"Restoring {name}", flush=True)
    with tempfile.TemporaryDirectory(dir=path.parent) as temp:
        output = Path(temp) / path.name
        with output.open("xb") as dest:
            for source in sources:
                with read(source, "rb") as stream:
                    for block in iter(lambda: stream.read(1024 * 1024), b""):
                        dest.write(block)
        check(output, expected)
        if path.exists():
            check(path, expected)
        else:
            output.rename(path)


if __name__ == "__main__":
    for relative_path, expected_sha in FILES.items():
        unpack(relative_path, expected_sha)
