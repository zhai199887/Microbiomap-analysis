"""Export a verified viral profile as a specimen-by-vOTU matrix and a long table."""

import argparse
import gzip
import hashlib
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from scipy.io import mmread
from scipy.sparse import save_npz

from sample_workbook import write_samples


ROOT = Path(__file__).resolve().parents[1]
PAYLOAD = {"summary.json", "samples.tsv", "excluded_samples.tsv", "viruses_taxa.tsv", "viruses.mtx.gz"}
# Column order and annotation bytes of the study's frozen 98,077-vOTU axis.
AXIS_SHA256 = "6f37ebd5cce759ff453510876d4a44ff9c2fe322282d91038f32b1c7ed586abe"
COHORT_SIZE = 135010
COHORT_SHA256 = "a4fc8ec9e44337e22ead4af10a13450a181beaf945ccc38740f5958b5bdc1063"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_release(path):
    def read_members(read):
        lines = read("SHA256SUMS").decode("utf-8-sig").splitlines()
        checksums = {name: digest for digest, name in (line.split(maxsplit=1) for line in lines)}
        require(len(lines) == len(checksums) and set(checksums) == PAYLOAD, "Incomplete checksum manifest.")
        require(checksums["viruses_taxa.tsv"] == AXIS_SHA256, "Viral reference axis differs from the study.")
        contents = {}
        for name in ["summary.json", *sorted(PAYLOAD - {"summary.json"})]:
            contents[name] = read(name)
            require(hashlib.sha256(contents[name]).hexdigest() == checksums[name], f"Checksum mismatch: {name}")
            if name == "summary.json":
                summary = json.loads(contents[name])
                require(summary["processed_specimens"] == summary["cohort_specimens"]
                        and summary["unprocessed_specimens"] == 0, "A complete viral release is required.")
                for key in ["production/reference/reference_lock.json", "production/validation/parameter_lock.json"]:
                    frozen = ROOT / "inputs" / "virome" / Path(key).name
                    require(hashlib.sha256(frozen.read_bytes()).hexdigest() == summary["production_lock_sha256"][key],
                            f"Method lock differs: {frozen.name}")
        return contents, summary

    if path.is_dir():
        return read_members(lambda name: (path / name).read_bytes())
    with ZipFile(path) as archive:
        require(len(archive.namelist()) == len(set(archive.namelist())), "Duplicate archive members.")
        return read_members(archive.read)


def read_tsv(source, columns=None):
    return pd.read_csv(source, sep="\t", usecols=columns, dtype=str, keep_default_na=False)


def validate(contents, summary, samples_path):
    if str(samples_path).lower().endswith(".xlsx"):
        samples = pd.read_excel(samples_path, sheet_name="samples", dtype=str, keep_default_na=False)
    else:
        samples = read_tsv(samples_path)
    cohort = samples.loc[:, ~samples.columns.str.startswith("viral_")].set_index("sample_key", verify_integrity=True)
    ordered = cohort.row_index.astype("int64")
    identity = "".join(f"{key}\t{runs}\n" for key, runs in cohort.runs.items())
    require(len(cohort) == COHORT_SIZE and np.array_equal(ordered, np.arange(COHORT_SIZE))
            and hashlib.sha256(identity.encode()).hexdigest() == COHORT_SHA256,
            "Specimen identities or run sets differ from the frozen cohort.")

    fields = ["matrix_row_index", "sandpiper_row_index", "sample_key", "runs", "n_runs", "total_weight"]
    valid = read_tsv(io.BytesIO(contents["samples.tsv"]), fields)
    excluded = read_tsv(io.BytesIO(contents["excluded_samples.tsv"]), fields)
    qc = pd.concat([valid, excluded], ignore_index=True).set_index("sample_key", verify_integrity=True)
    require(len(qc) == COHORT_SIZE and qc.index.isin(cohort.index).all(),
            "Viral results must account for every frozen specimen exactly once.")
    source = cohort.loc[qc.index]
    require(np.array_equal(source.row_index, qc.sandpiper_row_index)
            and np.array_equal(source.runs, qc.runs) and np.array_equal(source.n_runs, qc.n_runs)
            and np.array_equal(qc.n_runs.astype("int64"), qc.runs.str.count(",") + 1),
            "Specimen row, run identity or run count differs from the cohort.")
    expected = {"cohort_specimens": COHORT_SIZE, "processed_specimens": COHORT_SIZE,
                "unprocessed_specimens": 0, "quantifiable_specimens": len(valid)}
    require(all(summary[k] == v for k, v in expected.items()), "Release specimen counts disagree.")
    require(summary.get("excluded_specimens", len(excluded)) == len(excluded), "Excluded specimen count differs.")
    require(np.array_equal(valid.matrix_row_index.astype("int64"), np.arange(len(valid)))
            and excluded.matrix_row_index.eq("").all() and valid.sandpiper_row_index.astype("int64").is_monotonic_increasing
            and excluded.sandpiper_row_index.astype("int64").is_monotonic_increasing, "Invalid viral matrix row order.")
    require(valid.total_weight.astype("int64").gt(0).all() and excluded.total_weight.eq("0").all(),
            "Invalid specimen denominator.")

    taxa = pd.read_csv(io.BytesIO(contents["viruses_taxa.tsv"]), sep="\t", usecols=["taxon_id"]).taxon_id
    with gzip.GzipFile(fileobj=io.BytesIO(contents["viruses.mtx.gz"])) as raw:
        matrix = mmread(raw).tocoo()
    require(matrix.shape == (len(valid), len(taxa)) and matrix.nnz == summary["nonzero_entries"]
            and len(taxa) == summary["viral_reference_columns"], "Viral matrix dimensions or entry count differ.")
    require(np.isfinite(matrix.data).all() and np.all(matrix.data > 0) and np.all(matrix.data <= 1),
            "Invalid viral abundance. Expected positive whole-sample fractions.")
    weights = matrix.data * valid.total_weight.to_numpy(dtype="int64")[matrix.row]
    require(np.all(np.rint(weights) > 0) and np.all(np.abs(weights - np.rint(weights)) <= 2 * np.spacing(weights)),
            "Viral abundance and specimen denominator do not recover an integer assigned weight.")
    csr = matrix.tocsr()
    require(csr.nnz == matrix.nnz and np.all(np.asarray(csr.sum(axis=1)) <= 1 + 1e-12),
            "Repeated viral assignment or specimen fractions exceed one.")
    detected = np.diff(csr.indptr) > 0
    for field, count in {"specimens_with_viral_hits": sum(detected),
                         "valid_specimens_without_viral_hits": sum(~detected),
                         "detected_viral_reference_columns": np.unique(matrix.col).size}.items():
        require(summary.get(field, count) == count, f"Release count disagrees: {field}")

    metadata = cohort
    metadata["viral_total_weight"] = qc.total_weight
    metadata["viral_matrix_row_index"] = qc.matrix_row_index
    metadata = metadata.reset_index()[["row_index", "sample_key", *metadata.columns.drop("row_index")]]
    row_axis = valid[["matrix_row_index", "sandpiper_row_index", "sample_key"]]
    table = pa.table({"sample_key": pc.take(pa.array(valid.sample_key, type=pa.string()), matrix.row),
                      "taxon_id": pc.take(pa.array(taxa, type=pa.string()), matrix.col),
                      "abundance": pa.array(matrix.data, type=pa.float64())})
    return metadata, row_axis, csr, table


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path, help="Step 02 profile directory or assembled ZIP.")
    parser.add_argument("--samples", type=Path, help="Cohort metadata from step 01 or the published samples.xlsx.")
    args = parser.parse_args()
    source = args.samples
    if source is None:
        source = ROOT / "tables" / "samples.tsv.gz"
        if not source.exists():
            source = source.with_name("samples.xlsx")
    destination = source.parent
    contents, summary = read_release(args.archive)
    metadata, row_axis, matrix, table = validate(contents, summary, source)
    (destination / "matrices").mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destination) as scratch:
        tmp = Path(scratch)
        matrices = tmp / "matrices"
        matrices.mkdir()
        save_npz(tmp / "viruses.npz", matrix)
        row_axis.to_csv(matrices / "viruses_samples.tsv", sep="\t", index=False, lineterminator="\n")
        (matrices / "viruses_taxa.tsv").write_bytes(contents["viruses_taxa.tsv"])
        metadata.to_csv(tmp / "samples.tsv.gz", sep="\t", index=False, lineterminator="\n",
                        compression={"method": "gzip", "compresslevel": 3, "mtime": 0})
        sample_output = "samples.tsv.gz"
        if source.suffix.lower() == ".xlsx":
            sample_output = "samples.xlsx"
            write_samples(tmp / "samples.tsv.gz", tmp / sample_output)
        pq.write_table(table, tmp / "viruses.parquet", compression="zstd")
        for name in ("viruses.npz", "matrices/viruses_samples.tsv", "matrices/viruses_taxa.tsv",
                     "viruses.parquet", sample_output):
            (tmp / name).replace(destination / name)
    print(f"{len(metadata):,} specimens processed, {matrix.shape[0]:,} quantified, "
          f"{matrix.shape[1]:,} reference vOTUs and {matrix.nnz:,} reported abundances.")


if __name__ == "__main__":
    main()
