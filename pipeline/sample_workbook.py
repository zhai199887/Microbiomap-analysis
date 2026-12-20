"""Preserve specimen metadata and its row order in an Excel workbook."""

import csv
import gzip
from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory

import xlsxwriter
from openpyxl import load_workbook


NUMERIC = {
    "row_index", "n_runs", "n_runs_profiled", "n_runs_total", "root_coverage_sum",
    "unassigned_species_relabund", "age_at_collection_days", "viral_total_weight",
    "viral_matrix_row_index",
}


def _column_type(name):
    if name in NUMERIC or name.endswith("__confidence"):
        return "number"
    if ((name.startswith("qc_") and name != "qc_flags") or name == "repo_sample_matched"
            or name.endswith(("_sources_differ", "_conflict"))):
        return "boolean"
    return "text"


def _cell_value(kind, text):
    if not text:
        return None
    if kind == "boolean" and text in ("True", "False"):
        return text == "True"
    if kind == "number":
        # Excel retains 15 significant digits. Preserve longer decimals as source text.
        exact = Decimal(text)
        value = float(exact)
        if exact.is_finite() and Decimal(format(value, ".15g")) == exact == Decimal(format(value, ".16g")):
            return value
    if len(text) > 16383 and len(text.encode("utf-16-le")) > 65534:
        raise ValueError("A specimen field exceeds Excel's 32,767-character limit.")
    return text


def verify_samples(source: Path, workbook: Path) -> None:
    """Compare the saved sample headers, rows and typed values against the source."""
    book = load_workbook(workbook, read_only=True)
    try:
        sheet = book["samples"]
        with gzip.open(source, "rt", encoding="utf-8", newline="") as handle:
            records = csv.reader(handle, delimiter="\t")
            fields = next(records)
            values = sheet.values
            if tuple(fields) != next(values):
                raise ValueError("Excel specimen headers differ from the source.")
            kinds = [_column_type(field) for field in fields]
            for row_number, (record, row) in enumerate(zip(records, values, strict=True), start=2):
                for field, kind, original, actual in zip(fields, kinds, record, row, strict=True):
                    expected = _cell_value(kind, original)
                    if type(expected) is float:
                        match = type(actual) in (int, float) and Decimal(str(actual)) == Decimal(original)
                    else:
                        match = type(actual) is type(expected) and actual == expected
                    if not match:
                        raise ValueError(f"Excel specimen value differs at row {row_number}, field {field}.")
    finally:
        book.close()


def write_samples(source: Path, destination: Path) -> None:
    """Write and read back every specimen field before publishing the workbook."""
    with TemporaryDirectory(dir=destination.parent) as scratch:
        stage = Path(scratch) / destination.name
        options = {"constant_memory": True, "tmpdir": scratch, "strings_to_formulas": False,
                   "strings_to_urls": False}
        with xlsxwriter.Workbook(stage, options) as book, gzip.open(
                source, "rt", encoding="utf-8", newline="") as handle:
            sheet = book.add_worksheet("samples")
            records = csv.reader(handle, delimiter="\t")
            fields = next(records)
            if len(fields) != len(set(fields)) or len(fields) > 16_384:
                raise ValueError("Invalid specimen header.")
            kinds = [_column_type(field) for field in fields]
            key_column = fields.index("sample_key")
            seen = set()
            style = book.add_format({"bold": True, "font_color": "#FFFFFF", "bg_color": "#29435A"})
            sheet.write_row(0, 0, fields, style)
            for i, name in enumerate(fields):
                width = 40 if name in ("runs", "health_condition_detail", "qc_flags") else 18
                sheet.set_column(i, i, max(width, len(name) + 3))
            sheet.freeze_panes(1, key_column + 1)
            for row_index, record in enumerate(records, start=1):
                if row_index >= 1_048_576 or len(record) != len(fields):
                    raise ValueError(f"Invalid specimen record at row {row_index + 1}.")
                key = record[key_column]
                if not key or key in seen:
                    raise ValueError(f"Missing or repeated specimen key at row {row_index + 1}.")
                seen.add(key)
                sheet.write_row(row_index, 0, [_cell_value(kind, value) for kind, value in zip(kinds, record)])
            sheet.autofilter(0, 0, len(seen), len(fields) - 1)
        verify_samples(source, stage)
        stage.replace(destination)


def sample_keys(path: Path) -> list[str]:
    """Read the ordered sample_key axis from the metadata workbook or source TSV."""
    if path.suffix == ".xlsx":
        book = load_workbook(path, read_only=True)
        try:
            sheet = book["samples"]
            header = next(sheet.values)
            col = header.index("sample_key") + 1
            keys = [value for value, in sheet.iter_rows(min_row=2, min_col=col, max_col=col, values_only=True)]
        finally:
            book.close()
    else:
        with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
            records = csv.reader(handle, delimiter="\t")
            col = next(records).index("sample_key")
            keys = [row[col] for row in records]
    if any(not isinstance(key, str) or not key for key in keys) or len(set(keys)) != len(keys):
        raise ValueError("Missing or repeated specimen key.")
    return keys
