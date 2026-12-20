"""Rebuild or verify the frozen eligible runs and specimen annotations."""
import argparse
import csv
import hashlib
import shutil
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryFile
from urllib.request import urlopen
from zipfile import ZipFile

import pyarrow as pa
import pyarrow.parquet as pq

from cohort_methods.clinical import annotate
from cohort_methods.eligibility import link_runs, select_runs

ROOT = Path(__file__).resolve().parents[1]


def prepare_inputs(folder, fetch):
    with (folder / "sources.tsv").open(encoding="utf-8", newline="") as manifest, ExitStack() as stack:
        archives = {}
        for record in csv.DictReader(manifest, delimiter="\t"):
            path = folder / record["filename"]
            source = path
            if not path.exists() and fetch and record["access"] != "frozen":
                url = record["source"]
                if record["access"] == "archive":
                    if url not in archives:
                        buffer = stack.enter_context(TemporaryFile(dir=folder))
                        with urlopen(url, timeout=120) as response:
                            shutil.copyfileobj(response, buffer)
                        archives[url] = stack.enter_context(ZipFile(buffer))
                    archive = archives[url]
                    member, = [name for name in archive.namelist() if Path(name).name == path.name]
                    stream = archive.open(member)
                else:
                    stream = urlopen(url, timeout=120)
                source = path.with_suffix(path.suffix + ".partial")
                with stream, source.open("wb") as dest:
                    shutil.copyfileobj(stream, dest)
            if not source.is_file():
                raise FileNotFoundError(f"Restore {path.name} from the deposited inputs/cohort directory.")
            with source.open("rb") as stream:
                if hashlib.file_digest(stream, "sha256").hexdigest() != record["sha256"]:
                    raise ValueError(f"Source checksum differs for {path.name}")
            if source != path:
                source.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=ROOT / "inputs/cohort")
    parser.add_argument("--output", type=Path, default=ROOT / "tables/rebuilt_cohort")
    parser.add_argument("--fetch", action="store_true", help="Retrieve missing publisher files.")
    parser.add_argument("--verify-only", action="store_true", help="Validate the reconstructed tables against the reference tables.")
    args = parser.parse_args()
    prepare_inputs(args.inputs, args.fetch)
    links = link_runs(args.inputs)
    runs = select_runs(args.inputs, links)
    samples = annotate(runs, args.inputs / "catalog_sample_metadata_wide.parquet",
                       links, args.inputs / "20241128-metadata.parquet")
    tables = [
        ("eligible_runs.parquet", runs[["run_accession", "sample_key", "country", "study_accession"]], "run_accession"),
        ("clinical_samples.parquet", samples, "sample_key")
    ]
    for name, frame, key in tables:
        reference = pq.read_table(ROOT / "inputs/sandpiper" / name)
        actual = pa.Table.from_pandas(frame[reference.column_names], schema=reference.schema, preserve_index=False)
        if not actual.sort_by(key).equals(reference.sort_by(key)):
            raise ValueError(f"Rebuilt {name} differs from the frozen table.")
        if not args.verify_only:
            args.output.mkdir(parents=True, exist_ok=True)
            target = args.output / name
            staged = target.with_suffix(".parquet.partial")
            pq.write_table(actual, staged, compression="zstd")
            staged.replace(target)
        print(f"Verified {name}: {len(frame):,} rows")


if __name__ == "__main__":
    main()
