"""Summarise sampling geography and clinical metadata for an accession-matched cohort.

The unit is the specimen key assigned during cohort construction. A BioSample can
be the parent of distinct stool specimens in studies that deposited one run per stool.
Field definitions: https://microbiome-repo.colorado.edu/fields/index.html
Sample units: https://microbiome-repo.colorado.edu/docs/DATA_DICTIONARY.html
"""

import json
import re

import numpy as np
import pandas as pd
import pycountry


FIELDS = ["country", "sex", "age_at_collection_days", "health_condition"]
ROUTES = [field + "__route" for field in FIELDS]
CONFIDENCE = [field + "__confidence" for field in FIELDS]

# The source vocabulary includes diagnoses, broad disease groups, and cohort states.
# Unmapped labels retain their original text and are grouped as outside_vocabulary.
CONDITION_GROUPS = {
    "disease_related_code": {
        "crohns_disease", "ulcerative_colitis", "ibs", "colorectal_cancer",
        "type1_diabetes", "nec",
        "ibd_unspecified", "other_cancer", "cardiometabolic_other", "liver_disease",
        "kidney_disease", "gi_infection_or_diarrhoea", "other_infection",
        "autoimmune_inflammatory", "neurological_psychiatric", "allergy_or_atopy",
        "malnutrition", "other_disease", "sepsis_or_infection", "ibd_or_gi_disease",
        "colorectal_adenoma", "obesity", "type2_diabetes",
    },
    "mixed_clinical_state": {"transplant_or_immunocompromised", "preterm_nicu"},
    "other_cohort_state": {"pregnancy_postpartum", "intervention_cohort"},
    "healthy_control": {"healthy_control"},
    "unknown": {"unknown"},
}
CODE_GROUP = {code: group for group, codes in CONDITION_GROUPS.items() for code in codes}


def explicit_age_days(text):
    """Read single postnatal ages with explicit units. One year = 365.25 days."""
    label = text.lower().strip().replace("_", " ")
    if label in {"at birth", "birth"}:
        return 0.0
    pattern = r"(\d+(?:\.\d+)?)\s*[- ]?\s*(d|days?|wks?|weeks?|mo|mos|months?|y|yrs?|years?)(?:[ -]+old)?"
    match = re.fullmatch(pattern, label)
    if not match:
        return None
    value, unit = match.groups()
    days = {"d": 1, "w": 7, "m": 365.25 / 12, "y": 365.25}
    return float(value) * days[unit[0]]


def sex_label(text):
    return {"male": "male", "m": "male", "female": "female", "f": "female"}.get(text.lower().strip())


def archive_values(runs, fields, parser):
    values = runs[["sample_key", *fields]].melt(id_vars="sample_key", value_name="source_value")
    values = values[["sample_key", "source_value"]].dropna().drop_duplicates()
    parsed = {}
    for text in values.source_value.unique():
        raw = text.strip()
        decoded = json.loads(raw) if raw.startswith(("[", '"')) else raw
        entries = decoded if isinstance(decoded, list) else [decoded]
        parsed[text] = [value for entry in entries if isinstance(entry, str)
                        and (value := parser(entry)) is not None]
    values["value"] = values.source_value.map(parsed)
    values = values.explode("value").dropna(subset="value")
    groups = values.groupby("sample_key").value
    conflict = groups.nunique().gt(1)
    return groups.first().mask(conflict), conflict


def combine_sources(samples, field, archives, internal_conflict):
    repo = samples[field].replace("unknown", None)
    archive = archives.reindex(samples.index)
    samples["repo_" + field] = repo
    samples["bw_" + field] = archive
    samples["bw_" + field + "_conflict"] = internal_conflict.reindex(samples.index, fill_value=False)
    if field == "age_at_collection_days":
        # Differences due only to conversion or rounding are still visible here.
        archive = pd.to_numeric(archive)
    difference = repo.notna() & archive.notna() & repo.ne(archive)
    samples[field + "_sources_differ"] = difference
    samples[field + "_source"] = np.select(
        [repo.notna(), archive.notna()], ["microbiome_repo", "branchwater"], default="missing")
    samples[field] = repo.where(repo.notna(), archive)


def annotate(runs, metadata, links, branchwater):
    keys = ["run_accession", "sample_key", "sample_accession", "country", "country_source",
            "country_conflict", "study_accession"]
    runs = runs[keys].astype("string").astype(object).where(runs[keys].notna(), None).replace("", None)
    if runs.empty or runs[["run_accession", "sample_key"]].isna().any().any() or runs.run_accession.duplicated().any():
        raise ValueError("Expected a nonempty manifest with unique runs and complete specimen keys")
    if runs.groupby("sample_key").sample_accession.nunique().gt(1).any():
        raise ValueError("A catalog sample maps to multiple BioSamples")
    groups = runs.groupby("sample_key")
    samples = groups[["sample_accession", "country", "country_source", "study_accession"]].first()
    samples["included_runs"] = groups.size()
    flags = runs.country_conflict.str.lower().map({"true": True, "false": False})
    if flags.isna().any():
        raise ValueError("Expected an explicit country_conflict flag for each retained run")
    samples["country_between_sources_conflict"] = flags.groupby(runs.sample_key).any()
    samples["country_within_sample_conflict"] = groups.country.nunique().gt(1)
    if samples.country_between_sources_conflict.any() or samples.country_within_sample_conflict.any():
        raise ValueError("Conflicting country or territory assignments in the analytical cohort")
    for field in ("study_accession", "country_source"):
        shared = groups[field].nunique().gt(1)
        records = runs[runs.sample_key.isin(shared.index[shared])]
        joint = records.dropna(subset=field).groupby("sample_key")[field].agg(lambda x: ";".join(sorted(set(x))))
        samples.loc[joint.index, field] = joint
    samples = samples.rename(columns={"sample_accession": "biosample_accession"})
    links = links[["run_accession", "sample_key"]]
    linked = runs[["run_accession", "sample_key"]].merge(
        links, on=["run_accession", "sample_key"], validate="one_to_one")
    columns = ["sample_key", "biosample_accession", "release_retired", "study_accession",
               "sample_unit", "age_category", "age_category_basis", "health_condition_detail",
               *FIELDS, *ROUTES, *CONFIDENCE]
    catalog = pd.read_parquet(metadata, columns=columns)
    catalog = catalog.loc[catalog.release_retired.isna() & catalog.sample_key.isin(linked.sample_key)]
    catalog = catalog.rename(columns={"biosample_accession": "repo_biosample", "country": "repo_country",
                                     "study_accession": "repo_study"}).drop(columns="release_retired")
    samples = samples.join(catalog.set_index("sample_key"), validate="one_to_one")
    matched = samples.repo_biosample.notna()
    if not samples.loc[matched, "biosample_accession"].eq(samples.loc[matched, "repo_biosample"]).all():
        raise ValueError("The run and sample catalogs disagree on BioSample accession")
    samples["repo_sample_matched"] = matched
    samples["sample_unit"] = samples.sample_unit.fillna(
        samples.biosample_accession.notna().map({True: "archive_biosample", False: "archive_run"}))
    samples["study_accession"] = samples.study_accession.fillna(samples.repo_study)
    cols = ["acc", "age", "host_age", "host_sex"]
    archive = pd.read_parquet(branchwater, columns=cols).rename(columns={"acc": "run_accession"})
    archive = runs[["run_accession", "sample_key"]].merge(archive, on="run_accession", validate="one_to_one")
    if len(archive) != len(runs):
        raise ValueError("An included run has no matching Branchwater row")
    for field in ("age", "host_age", "host_sex"):
        observed = archive[["sample_key", field]].dropna().drop_duplicates()
        samples["bw_raw_" + field] = observed.groupby("sample_key")[field].agg(list)
    age, age_conflict = archive_values(archive, ["age", "host_age"], explicit_age_days)
    sex, sex_conflict = archive_values(archive, ["host_sex"], sex_label)
    combine_sources(samples, "age_at_collection_days", age, age_conflict)
    combine_sources(samples, "sex", sex, sex_conflict)
    countries = {item.alpha_2 for item in pycountry.countries}
    if not runs.country.isin(countries).all():
        raise ValueError("Every run requires a resolved ISO 3166-1 alpha-2 country or area code")
    age = samples.age_at_collection_days.dropna()
    if not np.isfinite(age).all() or age.lt(0).any():
        raise ValueError("Unexpected nonfinite or negative age in days")
    labels = samples.health_condition
    samples["health_condition_group"] = labels.map(CODE_GROUP).fillna("outside_vocabulary")
    samples.loc[labels.isna(), "health_condition_group"] = "missing"
    return samples.reset_index()
