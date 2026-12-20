from pathlib import Path
import hashlib
import json
import subprocess

project = Path(__file__).resolve().parents[1] / "project"
expected = json.loads((project.parent / "builder" / "final-files.json").read_text())


def git(*args):
    return subprocess.check_output(["git", "-C", str(project), *args], text=True).strip()


assert git("rev-parse","HEAD") == "23b516e9816ab08dc79cd280b6b62ffe8069ebc2"
git("lfs","install","--local")
git("config","user.name","Jinxia Zhai")
git("config","user.email","243947927+zhai199887@users.noreply.github.com")
objects = [p for p, (n, sha) in expected.items() if p.endswith(".rds") and n > 100 * 1024**2]
assert len(objects) == 4
for directory in sorted({Path(name).parent for name in objects}):
    paths = [Path(p).name for p in objects if Path(p).parent == directory]
    rules = [name+" filter=lfs diff=lfs merge=lfs -text" for name in paths]
    attr = directory / ".gitattributes"
    assert not (project / attr).exists()
    (project / attr).write_text("\n".join(rules+[".gitattributes export-ignore"])+"\n")
    git("add",str(attr))

for name in objects:
    path = project / name
    parts = sorted(path.parent.glob(path.name+".[0-9][0-9][0-9]"))
    assert parts and not path.exists()
    with path.open("xb") as out:
        for i, part in enumerate(parts,1):
            assert part.name == path.name + f".{i:03d}"
            out.write(part.read_bytes())
    size, sha = expected[name]
    assert path.stat().st_size==size
    with path.open("rb") as f:
        assert hashlib.file_digest(f,"sha256").hexdigest()==sha
    git("add","--",name)
    entry=git("show",":"+name)
    assert ("oid sha256:"+sha) in entry and ("size "+str(size)) in entry
    git("rm","--cached","--",*(str(part.relative_to(project)) for part in parts))
    print("Verified",name,size,sha,flush=True)
files=git("ls-files").splitlines()
assert {s.split("/")[0] for s in files} == {"README.md", "inputs", "pipeline", "tables", "visualization"}
assert sum(s.endswith(".rds") for s in files)==85
git("commit","-m","Store all 85 R objects under their original filenames")
git("lfs","push","origin","HEAD")
git("push","origin","HEAD:refs/heads/main")
print("Current revision",git("rev-parse","HEAD"))
