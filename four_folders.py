from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
import hashlib
import json
import shutil

out = Path("Microbiomap-analysis-complete.zip")
source = Path("old") / out.name
with source.open("rb") as stream:
    assert hashlib.file_digest(stream, "sha256").hexdigest() == "dfc9f62a5beaf3822853618678f3ef05483a8f88cb387322a7d053c3accc6979"
expected = json.loads(Path("final-files.json").read_text())
prefix = "Microbiomap-analysis/"
assert len(expected) == 260
assert {s.split("/")[0] for s in expected} == {"README.md", "inputs", "pipeline", "tables", "visualization"}
with ZipFile(source) as prior, ZipFile(out, "x", ZIP_DEFLATED, compresslevel=4, allowZip64=True) as new:
    for name, (size, sha) in expected.items():
        updated = Path("final") / name
        inp = updated.open("rb") if updated.is_file() else prior.open(prefix + name)
        with inp, new.open(prefix + name, "w", force_zip64=(size >= 2**31 - 1)) as dest:
            shutil.copyfileobj(inp, dest, length=1024**2)
with ZipFile(out) as z:
    assert len(z.infolist()) == 260
    for name, (size, sha) in expected.items():
        assert z.getinfo(prefix + name).file_size == size, name
        with z.open(prefix + name) as f:
            assert hashlib.file_digest(f, "sha256").hexdigest() == sha, name
with out.open("rb") as stream:
    print("Verified", out.stat().st_size, hashlib.file_digest(stream, "sha256").hexdigest())
