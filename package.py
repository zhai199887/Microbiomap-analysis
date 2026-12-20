"""Assemble the project from the immutable, checksum-verified data release."""
from pathlib import Path
import gzip
import hashlib
import json
import shutil
import subprocess
from zipfile import ZipFile, ZIP_DEFLATED

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parent / "project"
ARCHIVE = ROOT.parent / "Microbiomap-analysis-complete.zip"
BASE = "f25b6f574198d36b4b809ecadd1e9045d6a5f7fc"
CHUNK_SIZE = 90 * 1024**2
EXPECTED = json.loads((ROOT / "members.json").read_text())


def git(*args):
    return subprocess.check_output(["git", "-C", str(PROJECT), *args], text=True).strip()


def checksum(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write_branch_copy(path):
    if path.stat().st_size <= 100 * 1024**2:
        return [path]
    assert path.suffix in {".rds", ".csv"}
    result = []
    with path.open("rb") as source:
        if path.suffix == ".csv":
            dest = path.with_suffix(".csv.gz")
            with gzip.GzipFile(filename=str(dest), mode="wb", compresslevel=5, mtime=0) as encoded:
                shutil.copyfileobj(source, encoded, 1024**2)
            result.append(dest)
        else:
            while block := source.read(CHUNK_SIZE):
                dest = path.with_name(f"{path.name}.{len(result)+1:03d}")
                dest.write_bytes(block)
                result.append(dest)
    return result


assert git("rev-parse", "HEAD") == BASE
subprocess.run(["python3", "-u", str(PROJECT / "download_data.py"), "--all"], check=True)
print("All release files restored")
files = []
with ZipFile(ARCHIVE, "x", compression=ZIP_DEFLATED, compresslevel=4, allowZip64=True) as archive:
    for name, (size, sha) in EXPECTED.items():
        path = PROJECT / name
        assert path.resolve().is_relative_to(PROJECT) and not path.is_symlink()
        overlay = ROOT / "overlay" / name
        if overlay.is_file():
            path.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(overlay, path)
        if path.stat().st_size != size or checksum(path) != sha:
            assert name in ["visualization/fig4/Figure4.R", "visualization/fig6/Figure6.R"], name
            path.write_bytes(path.read_bytes().replace(b"\r\n", b"\n").replace(b"\n", b"\r\n"))
        assert path.stat().st_size == size and checksum(path) == sha, name
        archive.write(path, "Microbiomap-analysis/" + name)
        files.extend(write_branch_copy(path))

assert len(EXPECTED) == 260 and ARCHIVE.stat().st_size < 2 * 1024**3
assert all(f.stat().st_size < 100 * 1024**2 for f in files)
with ZipFile(ARCHIVE) as archive:
    assert len(archive.namelist()) == len(EXPECTED)
    for name, (size, sha) in EXPECTED.items():
        with archive.open("Microbiomap-analysis/" + name) as f:
            assert hashlib.file_digest(f, "sha256").hexdigest() == sha, name
print("Verified full archive", ARCHIVE.stat().st_size, checksum(ARCHIVE))
attrs = PROJECT / ".gitattributes"
attrs.write_bytes(b"* -text\n.gitattributes export-ignore\n")
git("read-tree", "--empty")
git("add", "-f", "--", ".gitattributes", *(p.relative_to(PROJECT).as_posix() for p in files))
assert set(git("ls-files").splitlines()) == {p.relative_to(PROJECT).as_posix() for p in files + [attrs]}
git("config", "user.name", "Jinxia Zhai")
git("config", "user.email", "243947927+zhai199887@users.noreply.github.com")
git("commit", "-m", "Include the complete input matrices, saved R objects and figure tables")
print("Project tree", git("rev-parse", "HEAD"), len(files), "files")
git("-c", "pack.threads=2", "-c", "http.version=HTTP/1.1", "push", "origin", "HEAD:refs/heads/main")
