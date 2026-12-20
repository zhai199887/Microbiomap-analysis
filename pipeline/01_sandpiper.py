"""Reproduce the specimen table and the published Sandpiper bacteria/archaea abundances."""

import argparse
import hashlib
import json
import shutil
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryFile
from urllib.request import urlopen
from zipfile import ZipFile

import pandas as pd
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
RELEASE = "https://github.com/OlmLab/microbiome_repo-data/releases/download/data-v1.35.0/"
SUMMARY = "catalog_sandpiper_sample_summary.parquet"
PARTS = [f"catalog_sandpiper_sample_species_v1.35.0_part{i}.parquet" for i in range(3)]
DIGESTS = {
    "eligible_runs.parquet": "5f1eef5db3e8854fe2d5d399f9a32343f7b1b00e25f7117150b657355d06bcb0",
    "clinical_samples.parquet": "c377988cdd1783260b542627477075c79ca33cf8a98010949f9ed089e777e716",
    "VERSION.json": "0b56117cd085730a0edb9b46f35cce3ff029b7a9c4322ad3ee61e3df00643f0c",
    SUMMARY: "cc39bd63709d912f1f7618f202b0c33e6feaccccffacfd6cbebad0d7275d2542",
    PARTS[0]: "ca052985798e85908ee8d7496dba659bf99798146fede8b279c2d4ed8650eb6c",
    PARTS[1]: "527a8303aadcdcb1494fd19dda5dfd37a71d69515ed56987a0e1124d787cfe47",
    PARTS[2]: "b7e663725b135fefd365534dd4ce1818550d9ede7a0267d2c15122234775980c",
}


def fetch_public(name, output):
    if name == SUMMARY:
        with TemporaryFile(dir=output.parent) as buffer:
            with urlopen(RELEASE + "data_package_v1.35.0.zip", timeout=120) as source:
                shutil.copyfileobj(source, buffer)
            with ZipFile(buffer) as archive:
                member, = [item for item in archive.namelist() if Path(item).name == SUMMARY]
                with archive.open(member) as source, output.open("wb") as dest:
                    shutil.copyfileobj(source, dest)
    else:
        with urlopen(RELEASE + name, timeout=120) as source, output.open("wb") as dest:
            shutil.copyfileobj(source, dest)


def check_inputs(folder, fetch):
    for name, expected in DIGESTS.items():
        path = folder / name
        source = path
        if not path.exists() and fetch and name in ["VERSION.json", SUMMARY, *PARTS]:
            source = path.with_name(name + ".partial")
            fetch_public(name, source)
        with source.open("rb") as handle:
            if hashlib.file_digest(handle, "sha256").hexdigest() != expected:
                raise ValueError(f"Input checksum mismatch: {name}")
        if source != path:
            source.replace(path)
    manifest = json.loads((folder / "VERSION.json").read_text(encoding="utf-8"))
    if manifest["tables"][SUMMARY]["sha256"] != DIGESTS[SUMMARY]:
        raise ValueError("Publisher manifest differs from pinned sample summary.")


def verify_rebuilt(frozen, rebuilt):
    """Allow equivalent Parquet encodings and row or column order."""
    for name, key in [("eligible_runs.parquet", "run_accession"), ("clinical_samples.parquet", "sample_key")]:
        reference = pq.read_table(frozen / name).sort_by(key)
        observed = pq.read_table(rebuilt / name, columns=reference.column_names).sort_by(key)
        if not observed.cast(reference.schema).equals(reference):
            raise ValueError(f"Rebuilt values differ from the frozen input: {name}")


def build_samples(folder, cohort_folder):
    runs = pd.read_parquet(cohort_folder / "eligible_runs.parquet").sort_values(["sample_key", "run_accession"])
    grouped = runs.groupby("sample_key", sort=True)
    if not runs.run_accession.is_unique or grouped.country.nunique().ne(1).any():
        raise ValueError("Duplicate run or inconsistent specimen geography.")
    cohort = grouped.agg(country=("country", "first"), n_runs=("run_accession", "size"),
                         runs=("run_accession", ",".join),
                         study_accession=("study_accession", lambda x: ",".join(sorted(set(x)))))
    fields = ["sample_key", "study_accession", "n_runs_profiled", "n_runs_total", "runs_profiled",
              "root_coverage_sum", "unassigned_species_relabund", "taxonomy_db", "taxonomy_version",
              "sandpiper_version", "zenodo_record"]
    summary = folder / SUMMARY
    fields += [name for name in pq.read_schema(summary).names if name.startswith("qc_")]
    public = pd.read_parquet(summary, columns=fields).set_index("sample_key", verify_integrity=True)
    shared = cohort.join(public.rename(columns={"study_accession": "sandpiper_study_accession"}),
                         how="inner", validate="one_to_one")
    public_runs = shared.pop("runs_profiled").str.split(";").map(lambda ids: ",".join(sorted(ids)))
    exact = shared.loc[shared.runs.eq(public_runs) & shared.n_runs.eq(shared.n_runs_profiled)].sort_index()
    if len(exact) != 135010 or exact.n_runs.sum() != 142389:
        raise ValueError("The exact-match specimen cohort differs from the frozen release.")

    clinical_fields = ["sample_key", "biosample_accession", "sample_unit", "country_source", "sex",
                       "sex_source", "age_at_collection_days", "age_at_collection_days_source",
                       "age_category", "age_category_basis", "health_condition", "health_condition_detail",
                       "health_condition_group", "repo_sample_matched", "sex_sources_differ",
                       "bw_sex_conflict", "age_at_collection_days_sources_differ",
                       "bw_age_at_collection_days_conflict"]
    for field in ["country", "sex", "age_at_collection_days", "health_condition"]:
        clinical_fields.extend([field + "__route", field + "__confidence"])
    clinical = pd.read_parquet(cohort_folder / "clinical_samples.parquet", columns=clinical_fields)
    clinical = clinical.set_index("sample_key", verify_integrity=True).loc[exact.index]
    samples = exact.join(clinical, validate="one_to_one").reset_index()
    samples.insert(0, "row_index", range(len(samples)))
    return samples


DOMAINS = ("bacteria", "archaea")


def write_abundance(folder, output, cohort):
    """Write separate domain tables and retain the full cohort's sorted taxon axes."""
    columns = ["sample_key", "lineage", "relabund"]
    schema = pa.schema([("sample_key", pa.string()), ("lineage", pa.string()), ("relabund", pa.float64())])
    taxa = {domain: set() for domain in DOMAINS}
    with ExitStack() as stack:
        writers = {d: stack.enter_context(pq.ParquetWriter(output / f"{d}.parquet.partial", schema,
                                                           compression="zstd")) for d in DOMAINS}
        for filename in PARTS:
            for batch in pq.ParquetFile(folder / filename).iter_batches(columns=columns):
                table = pa.Table.from_batches([batch]).filter(pc.is_in(batch["sample_key"], value_set=cohort))
                table = table.filter(pc.not_equal(table["lineage"], "unassigned_at_species"))
                assigned = 0
                for domain in DOMAINS:
                    prefix = f"Root; d__{domain.title()};"
                    selected = table.filter(pc.starts_with(table["lineage"], prefix))
                    assigned += len(selected)
                    taxa[domain].update(pc.unique(selected["lineage"]).to_pylist())
                    if len(selected):
                        writers[domain].write_table(selected.cast(schema))
                if assigned != len(table):
                    raise ValueError("Unexpected lineage in the frozen release.")
    return {domain: sorted(names) for domain, names in taxa.items()}


def write_matrix(output, domain, keys, lineages):
    """Build specimen × species CSR directly from one domain's reported coordinates."""
    table = pq.ParquetFile(output / f"{domain}.parquet.partial")
    count = table.metadata.num_rows
    rows = np.empty(count, dtype=np.int32)
    cols = np.empty(count, dtype=np.int32)
    values = np.empty(count, dtype=np.float64)
    axis = pa.array(lineages, type=pa.string())
    start = 0
    for batch in table.iter_batches():
        end = start + batch.num_rows
        rows[start:end] = pc.index_in(batch["sample_key"], value_set=keys).to_numpy()
        cols[start:end] = pc.index_in(batch["lineage"], value_set=axis).to_numpy()
        values[start:end] = batch["relabund"].to_numpy()
        start = end
    matrix = sparse.csr_matrix((values, (rows, cols)), shape=(len(keys), len(axis)))
    if matrix.nnz != count or not np.isfinite(values).all() or np.any(values < 0.001):
        raise ValueError(f"Duplicate coordinates or invalid {domain} abundances.")
    with (output / "matrices" / f"{domain}.npz.partial").open("wb") as file:
        sparse.save_npz(file, matrix)
    labels = pd.DataFrame({"column_index": range(len(axis)), "lineage": lineages,
                           "species": [x.rsplit("; ", 1)[-1] for x in lineages]})
    labels.to_csv(output / "matrices" / f"{domain}_taxa.tsv.partial", sep="\t", index=False, lineterminator="\n")
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=ROOT / "inputs" / "sandpiper")
    parser.add_argument("--cohort-inputs", type=Path, help="Use tables reproduced by 00_cohort.py.")
    parser.add_argument("--output", type=Path, default=ROOT / "tables")
    parser.add_argument("--fetch", action="store_true", help="Retrieve missing public Sandpiper release files.")
    args = parser.parse_args()
    check_inputs(args.inputs, args.fetch)
    if args.cohort_inputs:
        verify_rebuilt(args.inputs, args.cohort_inputs)
    samples = build_samples(args.inputs, args.cohort_inputs or args.inputs)
    (args.output / "matrices").mkdir(parents=True, exist_ok=True)
    keys = pa.array(samples.sample_key, type=pa.string())
    taxa = write_abundance(args.inputs, args.output, keys)
    counts = {d: write_matrix(args.output, d, keys, taxa[d]) for d in DOMAINS}
    if counts != {"bacteria": 7329891, "archaea": 18755}:
        raise ValueError("Domain counts differ from the frozen release.")
    metadata = args.output / "samples.tsv.gz.partial"
    samples.to_csv(metadata, sep="\t", index=False, lineterminator="\n",
                   compression={"method": "gzip", "compresslevel": 3, "mtime": 0})
    for domain in DOMAINS:
        for name in [f"{domain}.parquet", f"matrices/{domain}.npz", f"matrices/{domain}_taxa.tsv"]:
            (args.output / (name + ".partial")).replace(args.output / name)
    metadata.replace(args.output / "samples.tsv.gz")
    print(f"{len(samples):,} specimens; named-species entries by domain: {counts}.")


if __name__ == "__main__":
    main()
