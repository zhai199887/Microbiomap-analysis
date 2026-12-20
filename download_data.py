"""Restore the versioned data files used by the figure scripts."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import shutil
import tempfile
import time
from urllib.error import URLError
from urllib.request import urlopen
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parent
RELEASE = "https://github.com/zhai199887/Microbiomap-analysis/releases/download/v1.0.0"


def checksum(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify(path, size, digest):
    if path.stat().st_size != size or checksum(path) != digest:
        raise ValueError(f"File differs from the release: {path}")


def download(archive, expected):
    if archive.is_file():
        verify(archive, expected["bytes"], expected["sha256"])
        return
    part = archive.with_name(archive.name + ".part")
    if "volumes" in expected:
        volumes = expected["volumes"]
        paths = [archive.with_name(f"{archive.name}.{i:03d}") for i in range(1, len(volumes) + 1)]
        if [p.name for p in paths] != [v["name"] for v in volumes]:
            raise ValueError(f"Unexpected volume order for {archive.name}")
        with ThreadPoolExecutor(max_workers=3) as pool:
            list(pool.map(download, paths, volumes))
        with part.open("wb") as out:
            for path in paths:
                with path.open("rb") as source:
                    shutil.copyfileobj(source, out, length=1024 * 1024)
        verify(part, expected["bytes"], expected["sha256"])
        part.replace(archive)
        return
    for attempt in range(3):
        try:
            with urlopen(f"{RELEASE}/{archive.name}", timeout=120) as response, part.open("wb") as out:
                for block in iter(lambda: response.read(1024 * 1024), b""):
                    out.write(block)
            verify(part, expected["bytes"], expected["sha256"])
            part.replace(archive)
            return
        except (URLError, TimeoutError, ConnectionError, ValueError) as error:
            if attempt == 2:
                raise RuntimeError(
                    f"Could not download {archive.name}. See the offline instructions in README.md."
                ) from error
            time.sleep(3 * (attempt + 1))


def restore(name, spec, archives):
    if Path(name).name != name or not name.endswith(".zip"):
        raise ValueError(f"Unexpected archive name: {name}")
    missing = {}
    for entry, (size, sha) in spec["files"].items():
        dest = ROOT / entry
        if not dest.resolve().is_relative_to(ROOT) or dest.is_symlink():
            raise ValueError(f"Invalid path: {entry}")
        if dest.is_file():
            verify(dest, size, sha)
        else:
            missing[entry] = dest
    if not missing:
        return
    print(f"Restoring {name} ({spec['bytes'] / 1e6:.1f} MB)", flush=True)
    archive = archives / name
    download(archive, spec)
    with ZipFile(archive) as data:
        if sorted(data.namelist()) != sorted(spec["files"]):
            raise ValueError(f"Unexpected file list in {name}")
        for entry, dest in missing.items():
            size, sha = spec["files"][entry]
            if data.getinfo(entry).file_size != size:
                raise ValueError(f"Unexpected size for {entry}")
            dest.parent.mkdir(parents=True, exist_ok=True)
            with tempfile.TemporaryDirectory(dir=dest.parent) as folder:
                tmp = Path(folder) / "extracted"
                with data.open(entry) as source, tmp.open("xb") as output:
                    for chunk in iter(lambda: source.read(1024 * 1024), b""):
                        output.write(chunk)
                verify(tmp, size, sha)
                if dest.exists():
                    verify(dest, size, sha)
                else:
                    tmp.rename(dest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="Include source tables and reference outputs.")
    parser.add_argument("--archives", type=Path, default=ROOT / "archives",
                        help="Directory containing downloaded release archives.")
    args = parser.parse_args()
    manifest = json.loads((ROOT / "release-files.json").read_text(encoding="utf-8"))
    for name, spec in manifest.items():
        if args.all or (name.startswith("fig") and name != "figures-and-tables.zip"):
            args.archives.mkdir(parents=True, exist_ok=True)
            restore(name, spec, args.archives)
    print("Data checksums verified.", flush=True)


if __name__ == "__main__":
    main()
