"""Quantify the frozen gut viral catalogue from public Wort abundance sketches (Linux)."""

import argparse
import csv
import fcntl
import gzip
import hashlib
import json
import math
import re
import shutil
import sqlite3
import subprocess
import sys
from collections import defaultdict
from fractions import Fraction
from importlib.metadata import version
from itertools import batched
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from sourmash import MinHash, SourmashSignature, load_file_as_signatures
from sourmash.signature import save_signatures_to_json


INPUTS = Path(__file__).resolve().parents[1] / "inputs" / "virome"
AXIS_FIELDS = ("matrix_row_index", "sandpiper_row_index", "sample_key", "runs", "n_runs", "total_weight")


def sha(path, algorithm="sha256"):
    with path.open("rb") as source:
        return hashlib.file_digest(source, algorithm).hexdigest()


def check(condition, message):
    if not condition:
        raise ValueError(message)


def rows(path, delimiter="\t"):
    with path.open(encoding="utf-8-sig", newline="") as source:
        yield from csv.DictReader(source, delimiter=delimiter)


def reference(folder):
    """The supplied index contains the same bacterial, archaeal, fungal and viral competitors."""
    frozen = json.loads((INPUTS / "reference_lock.json").read_bytes())
    params = json.loads((INPUTS / "parameter_lock.json").read_bytes())
    evidence = {"threshold_comparisons.tsv": "comparisons_sha256",
                "bulk_reference_comparison.tsv": "human_bulk_comparison_sha256",
                "viral_containment_calibration.tsv": "viral_calibration_sha256",
                "viral_reporting_holdout.tsv": "viral_holdout_sha256"}
    checks = {name: params[field] for name, field in evidence.items()}
    checks.update({"reference_lock.json": params["reference_lock_sha256"],
                   "reference_manifest.tsv": frozen["manifest_sha256"],
                   "parameter_lock.json": "1a15f1cefa5a57616dc339baaed2a25478435725704778f64d75c0e2809aea77",
                   "wort_runs.tsv": "b71c12c099850f97f1e10ced7b73c2925594ac55456e005a39ff0e2f3fa61e92",
                   "viruses_taxa.tsv": "6f37ebd5cce759ff453510876d4a44ff9c2fe322282d91038f32b1c7ed586abe",
                   "joint_index.zip": "b0789456740d28964d43e9a1975bc0775a391f4b826c53a47de7c98c15d14fa4"})
    for name, expected in checks.items():
        check(sha(INPUTS / name) == expected, f"Frozen input changed: {name}")
    check(version("sourmash") == frozen["sourmash"] and
          version("sourmash-plugin-branchwater") == frozen["branchwater"], "Install the pinned environment")
    index = folder / frozen["index_name"]
    with ZipFile(INPUTS / "joint_index.zip") as archive:
        archive.extractall(index)
        for name in archive.namelist():
            with archive.open(name) as member:
                check(sha(index / name) == hashlib.file_digest(member, "sha256").hexdigest(),
                      f"Index extraction failed: {name}")
    columns = {r["taxon_id"]: int(r["column_index"]) for r in rows(INPUTS / "viruses_taxa.tsv")}
    taxon = {r["reference_id"]: (r["md5"], columns.get(r["taxon_id"]) if r["domain"] == "Viruses" else None)
             for r in rows(INPUTS / "reference_manifest.tsv") if r["status"] == "included"}
    return index, taxon, params["threshold_bp"], Fraction(params["viral_min_reference_containment_pct"], 100)


def merge_specimen(key, runs, cache, folder):
    sketch = MinHash(n=0, ksize=31, scaled=1000, seed=42, track_abundance=True)
    weight, usable = 0, True
    for run in runs:
        accession = run["run_accession"]
        path = (cache if cache is not None else folder) / f"{accession}.sig"
        if not path.is_file():
            path = folder / f"{accession}.sig"
            url = f"https://wort.sourmash.bio/v1/view/sra/{accession}"
            subprocess.run(["curl", "-fsSL", "--retry", "4", "--connect-timeout", "30",
                            "--speed-limit", "1", "--speed-time", "120", "-o", str(path), url], check=True)
        etag = run["etag"]
        check(path.stat().st_size == int(run["stored_bytes"]), f"Stored size differs for {accession}")
        if "-" not in etag:
            check(sha(path, "md5") == etag, f"Object checksum differs for {accession}")
        # Parsing the entire signature also checks the gzip stream of multipart objects.
        signatures = list(load_file_as_signatures(str(path), ksize=31, select_moltype="DNA"))
        sig = signatures[0] if len(signatures) == 1 else None
        if (sig is None or accession not in sig.name.split() or not sig.minhash.track_abundance or
                sig.minhash.seed != 42 or sig.minhash.scaled != 1000 or not sig.minhash.sum_abundances):
            usable = False
            continue
        sketch.merge(sig.minhash)
        weight += int(sig.minhash.sum_abundances)
    check(sketch.sum_abundances == weight, f"Merged weights differ for {key}")
    check(usable or weight == 0, f"{key} has both usable and unusable runs; the release requires QC review")
    if usable:
        output = folder / f"{key}.sig.gz"
        output.write_bytes(save_signatures_to_json([SourmashSignature(sketch, name=key)], compression=1))
    return weight, usable


def quantify(keys, groups, ref, cache, folder, cores, db):
    index, taxon, threshold, containment = ref
    weights, ready = {}, {}
    for key in keys:
        weight, usable = merge_specimen(key, groups[key], cache, folder)
        weights[key] = weight
        if usable:
            ready[key] = weight
    raw, ranks = defaultdict(int), defaultdict(set)
    if ready:
        queries, matches = folder / "queries.txt", folder / "gather.csv"
        queries.write_text("".join(f"{folder}/{key}.sig.gz\n" for key in ready), encoding="utf-8")
        log = subprocess.run([sys.executable, "-B", "-m", "sourmash", "scripts", "fastmultigather",
                              str(queries), str(index), "-k", "31", "-s", "1000", "-m", "DNA",
                              "-t", str(threshold), "-c", str(cores), "-o", str(matches)],
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        check(log.returncode == 0 and
              re.findall(r"DONE\. Processed (\d+) queries total\.", log.stdout) == [str(len(ready))] and
              not re.search(r"Error (?:gathering matches|loading sketch)|skipped \d+ query|query paths failed",
                            log.stdout), f"Gather did not finish all queries:\n{log.stdout[-2500:]}")
        for row in rows(matches, ","):
            key, rank = row["query_name"], int(row["gather_result_rank"])
            md5, col = taxon[row["match_name"]]
            amount, total = int(row["n_unique_weighted_found"]), int(row["total_weighted_hashes"])
            check(key in ready and total == ready[key] and row["match_md5"] == md5 and
                  rank not in ranks[key] and amount > 0 and
                  math.isclose(float(row["f_unique_weighted"]), amount / total, rel_tol=0, abs_tol=1e-12),
                  f"Invalid gather match for {key}")
            ranks[key].add(rank)
            raw[key] += amount
            check(raw[key] <= total, f"Assignments exceed the specimen denominator for {key}")
            if col is not None and Fraction(row["f_match_orig"]) >= containment:
                db.execute("INSERT INTO hit VALUES (?, ?, ?)", (int(groups[key][0]["row_index"]), col, amount))
    for key in keys:
        db.execute("INSERT INTO sample(r,total) VALUES (?, ?)", (int(groups[key][0]["row_index"]), weights[key]))


def publish(db, groups, keys, stage):
    columns = sum(1 for _ in rows(INPUTS / "viruses_taxa.tsv"))
    nnz, = db.execute("SELECT count(*) FROM hit").fetchone()
    n_valid, = db.execute("SELECT count(*) FROM sample WHERE total > 0").fetchone()
    n_detected = 0
    with gzip.open(stage / "viruses.mtx.gz", "wt", encoding="ascii") as matrix, \
            (stage / "samples.tsv").open("w", newline="", encoding="utf-8") as valid, \
            (stage / "excluded_samples.tsv").open("w", newline="", encoding="utf-8") as excluded:
        matrix.write(f"%%MatrixMarket matrix coordinate real general\n{n_valid} {columns} {nnz}\n")
        good, bad = (csv.writer(f, delimiter="\t", lineterminator="\n") for f in (valid, excluded))
        good.writerow(AXIS_FIELDS)
        bad.writerow(AXIS_FIELDS)
        i = 0
        for key in keys:
            runs = groups[key]
            row = int(runs[0]["row_index"])
            total, = db.execute("SELECT total FROM sample WHERE r=?", (row,)).fetchone()
            base = [row, key, ",".join(r["run_accession"] for r in runs), len(runs), total]
            if total == 0:
                bad.writerow(["", *base])
                continue
            hits = list(db.execute("SELECT c,n FROM hit WHERE r=? ORDER BY c", (row,)))
            good.writerow([i, *base])
            n_detected += bool(hits)
            i += 1
            for col, amount in hits:
                matrix.write(f"{i} {col + 1} {amount / total:.17g}\n")
    shutil.copyfile(INPUTS / "viruses_taxa.tsv", stage / "viruses_taxa.tsv")
    summary = dict(cohort_specimens=len(groups),
                   processed_specimens=len(keys), unprocessed_specimens=0,
                   quantifiable_specimens=n_valid, excluded_specimens=len(keys) - n_valid,
                   specimens_with_viral_hits=n_detected, valid_specimens_without_viral_hits=n_valid - n_detected,
                   viral_reference_columns=columns, nonzero_entries=nnz)
    summary["production_lock_sha256"] = {
        "production/reference/reference_lock.json": sha(INPUTS / "reference_lock.json"),
        "production/validation/parameter_lock.json": sha(INPUTS / "parameter_lock.json")}
    (stage / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    sums = "".join(f"{sha(p)}  {p.name}\n" for p in sorted(stage.iterdir()))
    (stage / "SHA256SUMS").write_text(sums, encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="New output directory")
    parser.add_argument("--sketch-dir", type=Path,
                        help="Use existing verified <run>.sig files where available")
    parser.add_argument("--cores", type=int, default=4)
    args = parser.parse_args()
    output = args.output.resolve()
    check(not output.exists() and args.cores >= 1, "Use a new output directory and a positive core count")
    output.parent.mkdir(parents=True, exist_ok=True)
    groups = defaultdict(list)
    for run in rows(INPUTS / "wort_runs.tsv"):
        groups[run["sample_key"]].append(run)
    keys = sorted(groups, key=lambda k: int(groups[k][0]["row_index"]))
    # Transactions preserve finished specimens if a download or an interrupted run must be retried.
    work = output.with_name(output.name + ".work")
    work.mkdir(exist_ok=True)
    with (work / "lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        check(not output.exists(), f"Output exists: {output}")
        db = sqlite3.connect(work / "profiles.sqlite")
        try:
            db.executescript("CREATE TABLE IF NOT EXISTS config(fingerprint TEXT PRIMARY KEY);"
                             "CREATE TABLE IF NOT EXISTS sample(r INTEGER PRIMARY KEY,total INTEGER NOT NULL CHECK(total>=0));"
                             "CREATE TABLE IF NOT EXISTS hit(r INTEGER,c INTEGER,n INTEGER,PRIMARY KEY(r,c));")
            fingerprint = sha(Path(__file__)) + hashlib.sha256("\n".join(keys).encode()).hexdigest()
            db.execute("INSERT OR IGNORE INTO config VALUES (?)", (fingerprint,))
            check(db.execute("SELECT fingerprint FROM config").fetchall() == [(fingerprint,)],
                  "The saved run has a different cohort or code version. Choose another output path.")
            db.commit()
            with TemporaryDirectory(dir=work) as tmp:
                scratch = Path(tmp)
                ref = reference(scratch)
                done = {i for (i,) in db.execute("SELECT r FROM sample")}
                pending = (k for k in keys if int(groups[k][0]["row_index"]) not in done)
                for selected in batched(pending, args.cores):
                    with TemporaryDirectory(dir=scratch) as folder, db:
                        quantify(selected, groups, ref, args.sketch_dir, Path(folder), args.cores, db)
                stage = scratch / "release"
                stage.mkdir()
                publish(db, groups, keys, stage)
                stage.rename(output)
        finally:
            db.close()
    print(f"Wrote {output} ({len(keys):,} processed specimens)")


if __name__ == "__main__":
    main()
