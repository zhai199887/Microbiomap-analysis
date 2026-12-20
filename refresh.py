from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
import hashlib
import shutil
import subprocess
import json
import csv

repo = "zhai199887/Microbiomap-analysis"
release_id = 489837711
base = f"repos/{repo}/releases/{release_id}"
source = Path("overlay/tables/matrices/samples.csv")
sha = "012d4ad110818981252dc34abf483547a162e666e0872ce111aab7aa6a1ca823"
old_sha = "5cf97a430b60dafcc7a932ced24a4a8dc64d384694272b46703caac09d3f8dd5"
targets = {
    "fig4-inputs.zip": (909744078, "f2ea8e864ff23aa85308ce2b4d21d363496a86235935989a3b705a3c3a1c648e"),
    "figure-matrices.zip": (909767645, "18b53c3b9e63b8a15053d2ab01d22d8c3275b4329761eee492c38360d149c85f"),
}


def checksum(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def assets():
    items = json.loads(subprocess.check_output(["gh", "api", base + "/assets?per_page=100"]))
    return {i["name"]: i for i in items}


def release(*args):
    subprocess.run(["gh", "release", *args, "--repo", repo], check=True)


def digests(path):
    with ZipFile(path) as archive:
        values = {}
        for file in archive.namelist():
            with archive.open(file) as h:
                values[file] = hashlib.file_digest(h, "sha256").hexdigest()
    return values


def refresh(name, index, original):
    previous = assets()[name]
    if previous["id"] != index:
        release("download", "v1.0.0", "--pattern", name, "--dir", "current")
        assert any(p.endswith("/samples.csv") and h == sha for p,h in digests(Path("current")/name).items())
        return
    assert previous["digest"] == "sha256:" + original
    release("download", "v1.0.0", "--pattern", name, "--dir", "before")
    old = Path("before") / name
    assert checksum(old) == original
    content = digests(old)
    key, = [k for k in content if k.endswith("/samples.csv")]
    assert content[key] == old_sha
    content[key] = sha
    Path("updated").mkdir(exist_ok=True)
    revised = Path("updated") / name
    with ZipFile(old) as z, ZipFile(revised, "x", ZIP_DEFLATED, compresslevel=5, allowZip64=True) as new:
        for member in z.infolist():
            if member.filename == key:
                new.write(source, key)
            else:
                with z.open(member) as a, new.open(member.filename, "w", force_zip64=True) as b:
                    shutil.copyfileobj(a, b, 1024**2)
    assert digests(revised) == content
    wanted = "sha256:" + checksum(revised)
    assert assets()[name]["id"] == index
    for attempt in range(3):
        try:
            release("upload", "v1.0.0", str(revised), "--clobber")
            break
        except subprocess.CalledProcessError:
            if assets().get(name, {}).get("digest") == wanted:
                break
            if attempt == 2:
                raise
    assert assets()[name]["digest"] == wanted
    print(name, key, wanted, "verified", flush=True)


assert checksum(source) == sha
with source.open(encoding="utf-8-sig", newline="") as h:
    csv_rows = csv.reader(h)
    assert len(next(csv_rows)) == 14 and sum(1 for row in csv_rows) == 135010
for target, (asset_id, previous_sha) in targets.items():
    refresh(target, asset_id, previous_sha)
release("edit", "v1.0.0", "--notes", "The sample metadata in figure-matrices.zip and fig4-inputs.zip were updated to match the 14 columns in the [Zenodo dataset](https://zenodo.org/records/25444128). For the associated scripts and data, download the [complete project](https://github.com/zhai199887/Microbiomap-analysis/releases/download/v1.1.0/Microbiomap-analysis-complete.zip).")
