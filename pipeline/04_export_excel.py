"""Export specimen metadata, abundance matrices, and within-specimen log-ratio profiles."""

import argparse
import csv
import filecmp
import hashlib
import os
import shutil
import subprocess
import tempfile
from array import array
from io import BytesIO
from pathlib import Path
from xml.sax.saxutils import escape
from zipfile import ZIP_DEFLATED, ZipFile

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pycountry
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Font
from openpyxl.utils import get_column_letter
from scipy.sparse import csr_matrix, load_npz, save_npz

from sample_workbook import sample_keys, write_samples


ROOT = Path(__file__).resolve().parents[1]
TAXA_PER_SHEET = 16_384 - 1  # Column A contains the specimen identifier.
ROWS_PER_SHEET = 1_048_576
NETWORK_SOURCE = ROOT / "inputs/twinsuk/2.1.Phage_species_ggraph_network_POSITIVE_SCRIPT.R"
NETWORK_SHA256 = "76717706162c95bd5b80c800bdd50967e05b40382518f4c54b633faac93f610b"
CLR_ROWS = 512
RELEASE_CSV = ("samples.csv", "bacteria.csv", "archaea.csv", "viruses.csv",
               "bacteria_filtered.csv", "viruses_filtered.csv", "bacteria_clr.csv", "viruses_clr.csv")

# The R driver reads a CSR matrix and calls the function defined in the archived
# analysis script. Every block contains all selected features of one domain.
CLR_DRIVER = """
args <- commandArgs(trailingOnly = TRUE)
expressions <- as.list(parse(file = args[1L]))
definition <- vapply(expressions, function(x) {
    is.call(x) && identical(x[[1L]], as.name("<-")) && identical(x[[2L]], as.name("CLRnorm"))
}, logical(1L))
stopifnot(sum(definition) == 1L, requireNamespace("chemometrics", quietly = TRUE))
eval(expressions[[which(definition)]])

nr <- as.integer(args[4L])
nc <- as.integer(args[5L])
block <- as.integer(args[6L])
input <- file(args[2L], "rb")
p <- readBin(input, "integer", nr + 1L, size = 4L, endian = "little")
nnz <- p[nr + 1L]
j <- readBin(input, "integer", nnz, size = 4L, endian = "little") + 1L
x <- readBin(input, "double", nnz, size = 8L, endian = "little")
close(input)
stopifnot(length(x) == nnz, length(j) == nnz)
output <- file(args[3L], "wb")
for (first in seq.int(1L, nr, by = block)) {
    last <- min(first + block - 1L, nr)
    ptr <- p[first:(last + 1L)]
    batch <- matrix(0, nrow = last - first + 1L, ncol = nc)
    if (ptr[length(ptr)] > ptr[1L]) {
        idx <- seq.int(ptr[1L] + 1L, ptr[length(ptr)])
        i <- rep.int(seq_len(nrow(batch)), diff(ptr))
        batch[cbind(i, j[idx])] <- x[idx]
    }
    result <- as.matrix(CLRnorm(batch))
    stopifnot(identical(dim(result), dim(batch)))
    writeBin(as.vector(t(result)), output, size = 8L, endian = "little")
}
close(output)
"""


def taxon_lineages(path):
    labels = []
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for index, record in enumerate(csv.DictReader(stream, delimiter="\t")):
            if int(record["column_index"]) != index or not record["lineage"]:
                raise ValueError(f"Invalid column index or lineage in {path.name}.")
            labels.append(record["lineage"])
    if not labels or len(labels) != len(set(labels)):
        raise ValueError(f"Empty or duplicated axis in {path.name}.")
    return labels


def workbook_layout(domain, taxa, sample_count):
    """Create one worksheet with taxonomic headings and a frozen specimen column."""
    book = Workbook()
    sheet = book.active
    sheet.title = domain
    sheet.freeze_panes = "B2"
    sheet.sheet_format.defaultColWidth = 21
    sheet.column_dimensions["A"].width = 23
    sheet.append(["sample_key", *taxa])
    for cell in sheet[1]:
        cell.font = Font(bold=True)
    sheet.cell(sample_count + 1, 1)  # Give the sparse worksheet its full extent.
    buffer = BytesIO()
    book.save(buffer)
    book.close()
    return buffer


def write_sparse_sheet(stream, layout, keys, matrix):
    """Stream existing CSR entries as numeric cells; omitted cells represent zero."""
    # Preserve the workbook writer's header and worksheet metadata.
    header, body = layout.split(b"</row>", 1)
    _, footer = body.split(b"</sheetData>", 1)
    stream.write(header + b"</row>")
    columns = [get_column_letter(i + 2) for i in range(matrix.shape[1])]
    for row, key in enumerate(keys):
        number = row + 2
        first, last = matrix.indptr[row:row + 2]
        cells = [f'<row r="{number}"><c r="A{number}" t="inlineStr"><is><t>{escape(key)}</t></is></c>']
        for col, value in zip(matrix.indices[first:last], matrix.data[first:last]):
            # repr(float) round-trips the binary64 abundance without decimal truncation.
            cells.append(f'<c r="{columns[col]}{number}"><v>{float(value)!r}</v></c>')
        cells.append("</row>")
        stream.write("".join(cells).encode("utf-8"))
    stream.write(b"</sheetData>" + footer)


def read_matrix(path, shape):
    matrix = load_npz(path)
    matrix.check_format(full_check=True)
    if (matrix.format != "csr" or not matrix.has_canonical_format or matrix.shape != shape
            or not np.isfinite(matrix.data).all() or np.any(matrix.data <= 0) or np.any(matrix.data > 1)):
        raise ValueError(f"Invalid sparse abundance matrix or axes for {path.name}.")
    return matrix


def export_matrix(tables, domain, cohort, destination):
    axes = tables / "matrices"
    taxa = taxon_lineages(axes / f"{domain}_taxa.tsv")
    matrix = read_matrix(axes / f"{domain}.npz", (len(cohort), len(taxa)))
    if len(taxa) > TAXA_PER_SHEET or len(cohort) + 1 > ROWS_PER_SHEET:
        raise ValueError(f"The {domain} matrix exceeds the Excel worksheet limits.")
    layout = workbook_layout(domain, taxa, len(cohort))
    with ZipFile(layout) as source, ZipFile(destination, "w", ZIP_DEFLATED, compresslevel=3) as out:
        for name in source.namelist():
            if name == "xl/worksheets/sheet1.xml":
                with out.open(name, "w") as stream:
                    write_sparse_sheet(stream, source.read(name), cohort, matrix)
            else:
                out.writestr(name, source.read(name))
    print(f"{domain}: {len(cohort):,} specimens, {len(taxa):,} taxa, {matrix.nnz:,} abundances.", flush=True)


def read_specimens(source):
    fields = ["row_index", "sample_key", "country"]
    if source.suffix == ".xlsx":
        book = load_workbook(source, read_only=True, data_only=True)
        try:
            sheet = book["samples"]
            header = next(sheet.values)
            columns = [header.index(field) for field in fields]
            rows = sheet.iter_rows(min_row=2, max_col=max(columns) + 1, values_only=True)
            specimens = pd.DataFrame.from_records(
                (tuple(row[col] for col in columns) for row in rows), columns=fields)
        finally:
            book.close()
    else:
        specimens = pd.read_csv(source, sep="\t", usecols=fields, keep_default_na=False,
                                dtype={"sample_key": str, "country": str})
    if (specimens.empty or not np.array_equal(specimens.row_index, np.arange(len(specimens)))
            or not specimens.sample_key.is_unique or specimens.sample_key.isna().any()
            or specimens.sample_key.eq("").any()):
        raise ValueError("Invalid specimen identifiers or row order in specimen metadata.")
    return specimens


def read_taxa(path, key, fields):
    taxa = pd.read_csv(path, sep="\t", usecols=["column_index", *fields], keep_default_na=False)
    if (not np.array_equal(taxa.column_index, np.arange(len(taxa))) or not taxa[key].is_unique
            or taxa[key].eq("").any()):
        raise ValueError(f"Invalid taxon identifiers or source column order in {path.name}.")
    return taxa.rename(columns={"column_index": "source_column_index"})


def write_selected(stage, domain, matrix, taxa, keep):
    selected = taxa.loc[keep].copy()
    selected.insert(0, "column_index", np.arange(len(selected)))
    selected.to_csv(stage / f"{domain}_taxa.tsv", sep="\t", index=False, lineterminator="\n")
    save_npz(stage / f"{domain}.npz", matrix[:, keep])


def select_bacterial_taxa(b, bacteria):
    """Select prevalent and abundant taxa on the published prokaryotic scale."""
    n = b.shape[0]
    bacteria["n_detected"] = np.bincount(b.indices, minlength=len(bacteria))
    bacteria["prevalence_fraction"] = bacteria.n_detected / n
    bacteria["mean_prokaryotic_fraction"] = np.asarray(b.sum(axis=0)).ravel() / n
    keep = (100 * bacteria.n_detected >= 5 * n) & (bacteria.mean_prokaryotic_fraction >= 0.0001)
    return keep


def select_viral_taxa(v, viruses, rows):
    """Compute within-virome fractions before geographic and abundance filtering."""
    n = v.shape[0]
    totals = np.asarray(v.sum(axis=1)).ravel()
    n_with_signal = np.count_nonzero(totals)
    if not n_with_signal or np.any(totals > 1 + 1e-12):
        raise ValueError("The full viral profile has no positive totals or exceeds the specimen total.")
    # CSR stores only detections. Each stored value has a strictly positive row total.
    v.data = v.data / np.repeat(totals, np.diff(v.indptr))
    country_counts = np.zeros(len(viruses), dtype=np.int64)
    for indices in rows.groupby("country").indices.values():
        country_counts[np.unique(v[indices].indices)] += 1
    viruses["n_detected"] = np.bincount(v.indices, minlength=len(viruses))
    viruses["prevalence_fraction"] = viruses.n_detected / n
    viruses["n_countries_or_territories"] = country_counts
    viruses["mean_within_virome_fraction"] = np.asarray(v.sum(axis=0)).ravel() / n_with_signal
    keep = ((viruses.n_detected >= 50) & (country_counts >= 3)
            & (viruses.mean_within_virome_fraction > 0.00001))
    return keep


def export_coabundance(tables, specimens, stage):
    """Preserve paired row order and compute feature statistics before column selection."""
    axes = tables / "matrices"
    rows = pd.read_csv(axes / "viruses_samples.tsv", sep="\t", keep_default_na=False,
                       dtype={"matrix_row_index": "int64", "sandpiper_row_index": "int64", "sample_key": str})
    rows = rows.sort_values("matrix_row_index", ignore_index=True)
    n = len(rows)
    source_rows = rows.sandpiper_row_index.to_numpy()
    if (not n or not np.array_equal(rows.matrix_row_index, np.arange(n))
            or np.any(source_rows < 0) or np.any(source_rows >= len(specimens))
            or not rows.sample_key.is_unique
            or not np.array_equal(rows.sample_key, specimens.sample_key.to_numpy()[source_rows])):
        raise ValueError("The viral row map does not match the specimen metadata.")
    rows["country"] = specimens.country.to_numpy()[source_rows]
    if not rows.country.str.fullmatch("[A-Z]{2}", na=False).all():
        raise ValueError("A paired specimen lacks a country or territory code.")

    # CRM differential-abundance feature criteria, evaluated on paired Sandpiper fractions.
    bacteria = read_taxa(axes / "bacteria_taxa.tsv", "lineage", ["lineage", "species"])
    b = read_matrix(axes / "bacteria.npz", (len(specimens), len(bacteria)))[source_rows]
    keep = select_bacterial_taxa(b, bacteria)
    write_selected(stage, "bacteria", b, bacteria, keep.to_numpy())

    # UHGV geographic criteria and Louca et al. mean within-virome abundance criterion.
    viruses = read_taxa(axes / "viruses_taxa.tsv", "taxon_id", ["reference_id", "taxon_id"])
    v = read_matrix(tables / "viruses.npz", (n, len(viruses)))
    keep = select_viral_taxa(v, viruses, rows)
    write_selected(stage, "viruses", v, viruses, keep.to_numpy())
    rows.to_csv(stage / "samples.tsv", sep="\t", index=False, lineterminator="\n")


def publish_coabundance(stage, destination):
    """Publish the complete directory or verify a previous export from the same inputs."""
    try:
        stage.rename(destination)
    except OSError:
        if not destination.is_dir():
            raise
        for source in stage.iterdir():
            target = destination / source.name
            if not target.is_file() or not filecmp.cmp(source, target, shallow=False):
                raise ValueError(f"Existing export differs at {target}. Use a separate directory for different inputs.")


def find_rscript(executable):
    if executable:
        return executable
    found = shutil.which("Rscript")
    if found:
        return found
    if os.name == "nt":
        import winreg
        for hive in (winreg.HKEY_CURRENT_USER, winreg.HKEY_LOCAL_MACHINE):
            try:
                with winreg.OpenKey(hive, r"SOFTWARE\R-core\R") as registry:
                    installation, _ = winreg.QueryValueEx(registry, "InstallPath")
            except OSError:
                continue
            candidate = Path(installation) / "bin/Rscript.exe"
            if candidate.is_file():
                return str(candidate)
    raise FileNotFoundError("Install R with chemometrics or specify the Rscript executable with --rscript.")


def write_clr_table(destination, scratch, domain, matrix, specimens, rscript):
    n, k = matrix.shape
    if not n or not k or max(n, k, matrix.nnz) >= np.iinfo(np.int32).max:
        raise ValueError(f"Input dimensions exceed the supported R binary layout for {domain}.")
    with tempfile.TemporaryDirectory(dir=scratch) as temporary:
        work = Path(temporary).resolve()
        source, transformed = work / "input.bin", work / "clr.bin"
        with source.open("wb") as f:
            matrix.indptr.astype("<i4", copy=False).tofile(f)
            matrix.indices.astype("<i4", copy=False).tofile(f)
            matrix.data.astype("<f8", copy=False).tofile(f)
        driver = work / "export.R"
        driver.write_text(CLR_DRIVER, encoding="utf-8")
        subprocess.run([rscript, "--vanilla", str(driver), str(NETWORK_SOURCE), str(source),
                        str(transformed), str(n), str(k), str(CLR_ROWS)], check=True,
                       env={**os.environ, "TMPDIR": str(work), "TMP": str(work), "TEMP": str(work)})
        if transformed.stat().st_size != n * k * 8:
            raise ValueError(f"Incomplete CLR output for {domain}.")
        schema = pa.schema([("sample_key", pa.string()), ("clr", pa.list_(pa.float64()))],
                           metadata={b"column_axis": f"../coabundance/{domain}_taxa.tsv".encode(),
                                     b"source_sha256": NETWORK_SHA256.encode()})
        with transformed.open("rb") as src, pq.ParquetWriter(
                destination, schema, compression="zstd", use_dictionary=False) as writer:
            for start in range(0, n, CLR_ROWS):
                stop = min(start + CLR_ROWS, n)
                values = np.fromfile(src, dtype="<f8", count=(stop - start) * k).reshape(-1, k)
                if not np.isfinite(values).all():
                    raise ValueError(f"Nonfinite CLR value in {domain} at rows {start}:{stop}.")
                offsets = np.arange(stop - start + 1, dtype=np.int32) * k
                vectors = pa.ListArray.from_arrays(offsets, pa.array(values.ravel()))
                table = pa.Table.from_arrays([pa.array(specimens.sample_key.iloc[start:stop]), vectors],
                                             schema=schema)
                writer.write_table(table)


def clr_runtime(executable):
    with NETWORK_SOURCE.open("rb") as handle:
        if hashlib.file_digest(handle, "sha256").hexdigest() != NETWORK_SHA256:
            raise ValueError("The archived TwinsUK network script differs from the cited version.")
    return find_rscript(executable)


def export_normalized(source, stage, executable):
    rscript = clr_runtime(executable)
    specimens = pd.read_csv(source / "samples.tsv", sep="\t", keep_default_na=False,
                            usecols=["matrix_row_index", "sample_key"], dtype={"sample_key": str})
    if (not np.array_equal(specimens.matrix_row_index, np.arange(len(specimens)))
            or not specimens.sample_key.is_unique or specimens.sample_key.eq("").any()):
        raise ValueError("Invalid paired specimen index.")
    stage.mkdir()
    for domain, key in (("bacteria", "lineage"), ("viruses", "taxon_id")):
        taxa = read_taxa(source / f"{domain}_taxa.tsv", key, [key])
        matrix = read_matrix(source / f"{domain}.npz", (len(specimens), len(taxa)))
        write_clr_table(stage / f"{domain}.parquet", stage.parent, domain, matrix, specimens, rscript)
        print(f"{domain} CLR: {len(specimens):,} specimens, {len(taxa):,} taxa.", flush=True)


def specimen_csv(workbook, destination):
    """Copy every worksheet field in specimen order. Missing cells remain empty."""
    book = load_workbook(workbook, read_only=True, data_only=True)
    keys = []
    try:
        rows = iter(book["samples"].values)
        fields = next(rows)
        if any(not field for field in fields) or len(set(fields)) != len(fields):
            raise ValueError("Missing or duplicated specimen column names.")
        key, index = fields.index("sample_key"), fields.index("row_index")
        with destination.open("w", encoding="utf-8-sig", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\r\n")
            writer.writerow(fields)
            for i, row in enumerate(rows):
                if row[index] != i or not isinstance(row[key], str) or not row[key]:
                    raise ValueError(f"Invalid specimen identifier or row index on row {i + 2}.")
                writer.writerow(row)
                keys.append(row[key])
    finally:
        book.close()
    if not keys or len(set(keys)) != len(keys):
        raise ValueError("Empty or duplicated specimen identifiers.")
    return keys


def csv_identifier(text):
    if any(char in text for char in ',"\r\n'):
        text = '"' + text.replace('"', '""') + '"'
    return text.encode("utf-8")


def export_supplementary_table_7(tables):
    """Export specimen identifiers and reported clinical metadata in source row order."""
    columns = {
        "sample_key": "sample_key",
        "biosample_accession": "biosample_accession",
        "study_accession": "study_accession",
        "runs": "run_accessions",
        "country": "country_or_region",
        "sex": "sex",
        "age_at_collection_days": "age_at_collection_days",
        "age_category": "age_group",
        "health_condition": "reported_health_condition",
        "health_condition_detail": "health_condition_detail",
    }
    condition_labels = {
        "allergy_or_atopy": "Allergy or atopy",
        "autoimmune_inflammatory": "Autoimmune or inflammatory disease",
        "cardiometabolic_other": "Other cardiometabolic condition",
        "colorectal_adenoma": "Colorectal adenoma",
        "colorectal_cancer": "Colorectal cancer",
        "crohns_disease": "Crohn's disease",
        "gi_infection_or_diarrhoea": "Gastrointestinal infection or diarrhoea",
        "healthy_control": "Healthy control",
        "ibd_or_gi_disease": "Inflammatory bowel disease or other gastrointestinal disease",
        "ibd_unspecified": "Inflammatory bowel disease, unspecified",
        "ibs": "Irritable bowel syndrome",
        "intervention_cohort": "Intervention cohort",
        "kidney_disease": "Kidney disease",
        "liver_disease": "Liver disease",
        "malnutrition": "Malnutrition",
        "nec": "Necrotizing enterocolitis",
        "neurological_psychiatric": "Neurological or psychiatric condition",
        "obesity": "Obesity",
        "other_cancer": "Other cancer",
        "other_disease": "Other disease",
        "other_infection": "Other infection",
        "pregnancy_postpartum": "Pregnancy or postpartum",
        "preterm_nicu": "Preterm or neonatal intensive care cohort",
        "sepsis_or_infection": "Sepsis or infection",
        "transplant_or_immunocompromised": "Transplant or immunocompromised",
        "type1_diabetes": "Type 1 diabetes",
        "type2_diabetes": "Type 2 diabetes",
        "ulcerative_colitis": "Ulcerative colitis",
        "unknown": "Unknown",
    }
    samples = pd.read_csv(tables / "matrices" / "samples.csv", usecols=list(columns),
                          dtype=str, encoding="utf-8-sig", keep_default_na=False)
    if samples.empty or samples.sample_key.eq("").any() or not samples.sample_key.is_unique:
        raise ValueError("Expected one row per specimen in samples.csv.")
    country_names = {country.alpha_2: country.name for country in pycountry.countries}
    samples["country"] = samples["country"].map(country_names)
    if samples["country"].isna().any():
        raise ValueError("Missing or unrecognised country or territory code in samples.csv.")
    samples["health_condition"] = samples["health_condition"].replace(condition_labels)
    with tempfile.TemporaryDirectory(dir=tables) as directory:
        stage = Path(directory)
        samples.to_csv(stage / "Supplementary_Table_7_sample_metadata.csv", columns=list(columns),
                       header=list(columns.values()), index=False, encoding="utf-8-sig", lineterminator="\r\n")
        publish_csv(stage, tables)


def csv_heading(names):
    return b"\xef\xbb\xbfsample_key," + b",".join(map(csv_identifier, names)) + b"\r\n"


def write_fraction_csv(matrix, destination, keys, names):
    """Write explicit zero runs and round-trippable binary64 measurements from CSR."""
    zeros = memoryview(b",0" * len(names))
    with destination.open("wb", buffering=1024 * 1024) as stream:
        stream.write(csv_heading(names))
        for row, key in enumerate(keys):
            fields = [csv_identifier(key)]
            start, end = matrix.indptr[row:row + 2]
            prior = 0
            for col, value in zip(matrix.indices[start:end], matrix.data[start:end]):
                col = int(col)
                fields.extend((zeros[:2 * (col - prior)], b",", repr(float(value)).encode("ascii")))
                prior = col + 1
            fields.append(zeros[:2 * (len(names) - prior)])
            fields.append(b"\r\n")
            stream.write(b"".join(fields))
    print(f"{destination.name}: {matrix.shape[0]:,} specimens, "
          f"{matrix.shape[1]:,} taxa, {matrix.nnz:,} reported abundances.", flush=True)


def abundance_csv(source, destination, keys, names):
    matrix = read_matrix(source, (len(keys), len(names)))
    write_fraction_csv(matrix, destination, keys, names)


def clr_fields(values):
    """Serialize repeated binary64 coordinates once, preserving signed zeros."""
    bits = values.view(np.uint64)
    baseline = bits[-1]
    exceptions = np.flatnonzero(bits != baseline)
    if exceptions.size > len(values) // 2:
        sample = bits[::max(1, len(bits) // 17)]
        distinct, counts = np.unique(sample, return_counts=True)
        baseline = distinct[counts.argmax()]
        exceptions = np.flatnonzero(bits != baseline)
    token = b"," + repr(float(baseline.view(np.float64))).encode("ascii")
    fields = []
    start = 0
    for i in exceptions:
        col = int(i)
        fields.extend((token * (col - start), b",", repr(float(values[col])).encode("ascii")))
        start = col + 1
    fields.append(token * (len(bits) - start))
    return b"".join(fields)


def clr_csv(source, destination, keys, names):
    """Write the archived R values in paired specimen order."""
    pfile = pq.ParquetFile(source)
    schema = pfile.schema_arrow
    if (schema.names != ["sample_key", "clr"] or schema.field("clr").type != pa.list_(pa.float64())
            or pfile.metadata.num_rows != len(keys) or not len(names)):
        raise ValueError(f"Invalid CLR profile schema or dimensions in {source}.")
    row = 0
    with destination.open("wb", buffering=1024 * 1024) as stream:
        stream.write(csv_heading(names))
        for batch in pfile.iter_batches(batch_size=CLR_ROWS):
            stop = row + len(batch)
            column = batch.column("clr")
            offsets = column.offsets.to_numpy()
            values = column.values.to_numpy(zero_copy_only=False)
            if (batch.column("sample_key").to_pylist() != keys[row:stop]
                    or column.null_count or np.any(np.diff(offsets) != len(names))
                    or not np.isfinite(values).all()):
                raise ValueError(f"Invalid CLR values or axes in {source} at rows {row}:{stop}.")
            for i in range(len(batch)):
                data = clr_fields(values[offsets[i]:offsets[i+1]])
                stream.write(csv_identifier(keys[row + i]) + data + b"\r\n")
            row = stop
    print(f"{destination.name}: {row:,} specimens, {len(names):,} taxa.", flush=True)


def verify_release_csv(directory, filenames):
    """Validate an installed CSV-only release against the distributed checksums."""
    records = (ROOT / "inputs/SHA256SUMS").read_text(encoding="utf-8").splitlines()
    checksums = {name: digest for digest, name in (line.split("  ", 1) for line in records)}
    for name in filenames:
        path = directory / name
        if not path.is_file():
            raise FileNotFoundError(f"Missing {path}. Rebuild steps 00-04 in a separate results directory.")
        with path.open("rb") as handle:
            if hashlib.file_digest(handle, "sha256").hexdigest() != checksums.get("tables/matrices/" + name):
                raise ValueError(f"The distributed checksum does not match {path}.")
    print(f"Verified {len(filenames)} release CSV files in {directory}.", flush=True)


def read_fraction_csv(path, keys):
    """Read wide release CSVs into CSR without allocating the dense zero entries."""
    columns, data, pointers = array("i"), array("d"), [0]
    with path.open("rb") as stream:
        header = csv.reader(line.decode("utf-8-sig") for line in stream)
        first, *names = next(header)
        if first != "sample_key" or not names or "" in names or len(set(names)) != len(names):
            raise ValueError(f"Invalid specimen or taxon headings in {path}.")
        size = len(names)
        for i, key in enumerate(keys):
            prefix = csv_identifier(key) + b","
            if stream.read(len(prefix)) != prefix:
                raise ValueError(f"Incorrect specimen order in {path} at row {i}.")
            fields = b"," + stream.readline().rstrip(b"\r\n") + b","
            # A released zero occupies exactly two bytes, ",0". Identify the
            # other field starts in bulk and parse their original decimal text.
            buf = np.frombuffer(fields, dtype=np.uint8)
            starts = np.flatnonzero((buf[:-2] == ord(",")) &
                                    ((buf[1:-1] != ord("0")) | (buf[2:] != ord(","))))
            cursor = col = 0
            for pos in starts.tolist():
                col += (pos - cursor) // 2
                cursor = fields.index(b",", pos + 1)
                val = float(fields[pos + 1:cursor])
                if val != 0:
                    columns.append(col)
                    data.append(val)
                col += 1
            if fields.endswith(b",,") or cursor + 2 * (size - col) != len(fields) - 1:
                raise ValueError(f"Invalid column count in {path} at row {i}.")
            pointers.append(len(data))
        if stream.read(1):
            raise ValueError(f"Additional specimen rows in {path}.")
    values = np.frombuffer(data, dtype=np.float64)
    if not np.isfinite(values).all() or np.any(values < 0) or np.any(values > 1):
        raise ValueError(f"Invalid relative abundance in {path}.")
    matrix = csr_matrix((values, np.asarray(columns, dtype=np.int32), pointers), shape=(len(keys), size))
    matrix.check_format(full_check=True)
    return names, matrix


def release_specimens(directory):
    fields = ["row_index", "country", "sample_key", "viral_matrix_row_index"]
    metadata = pd.read_csv(directory / "samples.csv", usecols=fields, dtype=str, keep_default_na=False)
    selected = metadata.loc[metadata.viral_matrix_row_index.ne("")].copy()
    selected["matrix_row_index"] = selected.viral_matrix_row_index.astype("int64")
    selected.sort_values("matrix_row_index", inplace=True)
    if (selected.empty or not np.array_equal(selected.matrix_row_index, np.arange(len(selected)))
            or not np.array_equal(metadata.row_index.astype("int64"), np.arange(len(metadata)))
            or not metadata.sample_key.is_unique or metadata.sample_key.eq("").any()
            or not selected.country.str.fullmatch("[A-Z]{2}", na=False).all()):
        raise ValueError("Invalid paired specimen metadata in samples.csv.")
    return metadata, selected.reset_index(drop=True)


def filter_release(tables):
    """Rebuild the two filtered profiles from full release abundances and specimen metadata."""
    directory = tables / "matrices"
    metadata, rows = release_specimens(directory)
    keys = rows.sample_key.to_list()
    with tempfile.TemporaryDirectory(dir=tables) as folder:
        stage = Path(folder)
        for domain in ("bacteria", "viruses"):
            is_viral = domain == "viruses"
            source_keys = keys if is_viral else metadata.sample_key.to_list()
            names, matrix = read_fraction_csv(directory / f"{domain}.csv", source_keys)
            taxa = pd.DataFrame(index=range(len(names)))
            if is_viral:
                keep = select_viral_taxa(matrix, taxa, rows)
            else:
                matrix = matrix[rows.row_index.astype("int64").to_numpy()]
                keep = select_bacterial_taxa(matrix, taxa)
            write_fraction_csv(matrix[:, keep.to_numpy()], stage / f"{domain}_filtered.csv",
                               keys, np.asarray(names)[keep.to_numpy()])
        publish_csv(stage, directory)


def normalize_release(tables, executable):
    """Recalculate both CLR CSVs using the distributed fraction and metadata tables."""
    rscript = clr_runtime(executable)
    directory = tables / "matrices"
    _, selected = release_specimens(directory)
    keys = selected.sample_key.to_list()
    with tempfile.TemporaryDirectory(dir=tables) as folder:
        scratch = Path(folder)
        stage = scratch / "matrices"
        stage.mkdir()
        for domain in ("bacteria", "viruses"):
            names, matrix = read_fraction_csv(directory / f"{domain}_filtered.csv", keys)
            profile = scratch / f"{domain}.parquet"
            write_clr_table(profile, scratch, domain, matrix, selected, rscript)
            clr_csv(profile, stage / f"{domain}_clr.csv", keys, names)
        publish_csv(stage, directory)


def publish_csv(stage, directory):
    directory.mkdir(exist_ok=True)
    for staged in stage.iterdir():
        destination = directory / staged.name
        if destination.exists() and not filecmp.cmp(staged, destination, shallow=False):
            raise FileExistsError(f"Existing CSV differs from the new export: {destination}")
    for staged in stage.iterdir():
        destination = directory / staged.name
        if not destination.exists():
            try:
                os.link(staged, destination)
            except FileExistsError:
                if not filecmp.cmp(staged, destination, shallow=False):
                    raise


def export_csv(tables, clr_only=False):
    axes, paired = tables / "matrices", tables / "coabundance"
    normalized = tables / "coabundance_normalized"
    required = [paired / "samples.tsv"]
    for domain in ("bacteria", "viruses"):
        required.extend([paired / f"{domain}_taxa.tsv", normalized / f"{domain}.parquet"])
    if not clr_only:
        required.extend([tables / "samples.xlsx", paired / "bacteria.npz", paired / "viruses.npz",
                         axes / "bacteria.npz", axes / "archaea.npz", tables / "viruses.npz"])
    if not all(source.is_file() for source in required):
        verify_release_csv(axes, RELEASE_CSV[-2:] if clr_only else RELEASE_CSV)
        return
    selected = pd.read_csv(paired / "samples.tsv", sep="\t", keep_default_na=False,
                           dtype={"sample_key": str})
    paired_keys = selected.sample_key.to_list()
    if (not paired_keys or not selected.sample_key.is_unique or selected.sample_key.eq("").any()
            or not np.array_equal(selected.matrix_row_index, np.arange(len(selected)))):
        raise ValueError("Invalid paired specimen axis.")
    with tempfile.TemporaryDirectory(dir=tables) as folder:
        stage = Path(folder)
        if not clr_only:
            keys = specimen_csv(tables / "samples.xlsx", stage / "samples.csv")
            rows = pd.read_csv(axes / "viruses_samples.tsv", sep="\t", keep_default_na=False)
            source_rows = rows.sandpiper_row_index.to_numpy(dtype=np.int64)
            if (np.any(source_rows < 0) or np.any(source_rows >= len(keys))
                    or not np.array_equal(rows.sample_key, np.asarray(keys, dtype=object)[source_rows])
                    or not rows.equals(selected.loc[:, rows.columns])):
                raise ValueError("The full and filtered matrix row indices do not match the specimen workbook.")
            for domain in ("bacteria", "archaea", "viruses"):
                key = "taxon_id" if domain == "viruses" else "lineage"
                taxa = read_taxa(axes / f"{domain}_taxa.tsv", key, [key])
                matrix = (tables if domain == "viruses" else axes) / f"{domain}.npz"
                abundance_csv(matrix, stage / f"{domain}.csv",
                              paired_keys if domain == "viruses" else keys, taxa[key])
        for domain, key in (("bacteria", "lineage"), ("viruses", "taxon_id")):
            names = read_taxa(paired / f"{domain}_taxa.tsv", key, [key])[key]
            if not clr_only:
                abundance_csv(paired / f"{domain}.npz", stage / f"{domain}_filtered.csv",
                              paired_keys, names)
            clr_csv(normalized / f"{domain}.parquet", stage / f"{domain}_clr.csv", paired_keys, names)
        publish_csv(stage, axes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path, default=ROOT / "tables")
    parser.add_argument("--rscript", help="Path to the Rscript executable for the TwinsUK CLR transformation.")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--matrices-only", action="store_true", help="Export only bacterial and archaeal workbooks.")
    mode.add_argument("--coabundance-only", action="store_true", help="Filter paired co-abundance tables from upstream matrices or full release CSVs.")
    mode.add_argument("--normalize-only", action="store_true", help="Apply the TwinsUK CLR to the paired tables.")
    mode.add_argument("--csv-only", action="store_true", help="Export all eight release CSV files in matrices/.")
    mode.add_argument("--clr-csv-only", action="store_true", help="Export the two wide CLR tables in matrices/.")
    mode.add_argument("--supplementary-table-7", action="store_true", help="Export the ten specimen metadata columns in Supplementary Table 7.")
    mode.add_argument("--remove-sample-tsv", action="store_true",
                      help="Remove the intermediate sample TSV after verified Excel export.")
    args = parser.parse_args()
    tables = args.tables
    if args.supplementary_table_7:
        export_supplementary_table_7(tables)
        return
    if args.csv_only or args.clr_csv_only:
        export_csv(tables, args.clr_csv_only)
        return
    if args.normalize_only:
        paired = tables / "coabundance"
        if not all((paired / name).exists() for name in
                   ("samples.tsv", "bacteria.npz", "viruses.npz", "bacteria_taxa.tsv", "viruses_taxa.tsv")):
            normalize_release(tables, args.rscript)
            return
        with tempfile.TemporaryDirectory(dir=tables) as directory:
            normalized = Path(directory) / "coabundance_normalized"
            export_normalized(tables / "coabundance", normalized, args.rscript)
            publish_coabundance(normalized, tables / normalized.name)
        return
    if (args.coabundance_only and (tables / "matrices/samples.csv").is_file()
            and not (tables / "matrices/bacteria.npz").is_file()):
        filter_release(tables)
        return
    tsv = tables / "samples.tsv.gz"
    xlsx = tables / "samples.xlsx"
    if not tsv.exists() and not xlsx.exists() and (tables / "matrices/samples.csv").is_file() and not any(
            (args.matrices_only, args.coabundance_only, args.remove_sample_tsv)):
        verify_release_csv(tables / "matrices", RELEASE_CSV)
        return
    source = tsv if tsv.exists() else xlsx
    viral_files = [tables / "viruses.npz", tables / "matrices" / "viruses_samples.tsv",
                   tables / "matrices" / "viruses_taxa.tsv"]
    paired = args.coabundance_only or (not args.matrices_only and any(path.exists() for path in viral_files))
    if paired and not all(path.is_file() for path in viral_files):
        raise FileNotFoundError("Step 03 must provide the viral matrix and both viral axes.")
    specimens = read_specimens(source) if paired else None
    cohort = specimens.sample_key.tolist() if paired else sample_keys(source)
    if not cohort:
        raise ValueError("The specimen index is empty.")
    with tempfile.TemporaryDirectory(dir=tables) as directory:
        stage = Path(directory)
        # The workbook library creates temporary worksheet parts while saving.
        prior_tempdir = tempfile.tempdir
        tempfile.tempdir = str(stage.resolve())
        try:
            if paired:
                paired_stage = stage / "coabundance"
                paired_stage.mkdir()
                export_coabundance(tables, specimens, paired_stage)
            if args.coabundance_only:
                publish_coabundance(paired_stage, tables / "coabundance")
                return
            if paired:
                normalized = stage / "coabundance_normalized"
                export_normalized(paired_stage, normalized, args.rscript)
            if not args.matrices_only and tsv.exists():
                write_samples(tsv, stage / xlsx.name)
            for domain in ("bacteria", "archaea"):
                export_matrix(tables, domain, cohort, stage / f"{domain}.xlsx")
            if paired:
                publish_coabundance(paired_stage, tables / "coabundance")
                publish_coabundance(normalized, tables / normalized.name)
            for workbook in stage.glob("*.xlsx"):
                workbook.replace(tables / workbook.name)
        finally:
            tempfile.tempdir = prior_tempdir
    if paired:
        export_csv(tables)
    if args.remove_sample_tsv and tsv.exists():
        tsv.unlink()


if __name__ == "__main__":
    main()
