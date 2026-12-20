#!/usr/bin/env python3
"""Figure 4 functional analysis: freeze the 100% CheckV cohort and extract DNA.
Also audit and, when verifiable, extract existing CheckV Prodigal-gv predictions.
Run with the script saved in functional_analysis, using Python 3.10+.
No existing file is overwritten, moved, or deleted. No new biological threshold.
"""
import argparse
import csv
import hashlib
import re
import shutil
import tempfile
from collections import Counter
from pathlib import Path

EXPECTED_N = 6258
EXPECTED_SELECTED = 2134
EXPECTED_BP = 99615689
EXPECTED_PROTEINS = 141332
EXPECTED_ID_SHA256 = '2cee7c0c0aef3b7c1c17ce94874f25975a1e9533fe350a4e328201a647daff07'
EXPECTED_GROUPS = {('Adult Clade', '0'): 96, ('Adult Clade', '1'): 31,
                   ('Other vOTUs', '0'): 1656, ('Other vOTUs', '1'): 351}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_tsv(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write_tsv(path, rows, fields):
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def sha256_file(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def freeze_cohort(manifest, quality):
    m = read_tsv(manifest)
    q = read_tsv(quality)
    require(len(m) == len(q) == EXPECTED_N, 'Expected 6258 manifest and CheckV rows')
    by_id = {r['contig_id']: r for r in q}
    require(len(by_id) == EXPECTED_N, 'Duplicate CheckV IDs')
    require(len({r['vOTU'] for r in m}) == EXPECTED_N, 'Duplicate vOTUs')
    require(len({r['tree_genome'] for r in m}) == EXPECTED_N, 'Duplicate tree genomes')
    require(set(by_id) == {r['tree_genome'] for r in m}, 'Manifest / CheckV ID mismatch')
    rows, selected = [], {}
    for r in m:
        ident = r['tree_genome']
        z = by_id[ident]
        require(int(r['tree_genome_length_bp']) == int(z['contig_length']), f'Length mismatch: {ident}')
        # Numeric 100% exactly, not CheckV quality tier; NA is not selected.
        include = z['completeness'] not in ('', 'NA', 'NaN') and float(z['completeness']) == 100.0
        row = {**r, **{'CheckV_1_0_1_' + k: v for k, v in z.items()},
               'included_in_100pct_functional_analysis': int(include)}
        rows.append(row)
        if include:
            # Validation of this specific frozen result, not a new filter.
            require(float(z['contamination']) == 0.0 and z['provirus'] == 'No',
                    f'Unexpected host-region result in frozen cohort: {ident}')
            selected[ident] = row
    ids_text = '\n'.join(sorted(selected)) + '\n'
    require(len(selected) == EXPECTED_SELECTED, 'Unexpected number of 100% genomes')
    require(hashlib.sha256(ids_text.encode()).hexdigest() == EXPECTED_ID_SHA256,
            'Selected genome IDs differ from the previously verified frozen cohort')
    groups = Counter((r['group'], r['displayed_in_Figure4B']) for r in selected.values())
    require(groups == EXPECTED_GROUPS, f'Unexpected group counts: {groups}')
    require(sum(int(r['tree_genome_length_bp']) for r in selected.values()) == EXPECTED_BP,
            'Unexpected selected DNA length total')
    require(sum(int(r['CheckV_1_0_1_gene_count']) for r in selected.values()) == EXPECTED_PROTEINS,
            'Unexpected gene-count total in CheckV report')
    return rows, selected, ids_text


def fasta_records(path):
    header, seq = None, []
    with path.open(encoding='ascii') as f:
        for line in f:
            line = line.rstrip('\r\n')
            if line.startswith('>'):
                if header is not None:
                    yield header, seq
                header, seq = line, []
            elif line.strip():
                require(header is not None, f'Invalid FASTA: {path}')
                seq.append(line)
        if header is not None:
            yield header, seq


def write_record(f, header, seq):
    f.write(header + '\n' + '\n'.join(seq) + '\n')


def extract_dna(source, destination, all_rows, selected):
    lengths = {r['tree_genome']: int(r['tree_genome_length_bp']) for r in all_rows}
    seen, written, bp = set(), set(), 0
    with destination.open('w', encoding='ascii', newline='\n') as out:
        for header, seq in fasta_records(source):
            ident = header[1:].split()[0]
            require(ident in lengths and ident not in seen, f'Unknown or duplicate DNA ID: {ident}')
            seen.add(ident)
            n = sum(len(s.strip()) for s in seq)
            require(n == lengths[ident], f'DNA length mismatch: {ident}')
            if ident in selected:
                write_record(out, header, seq)
                written.add(ident)
                bp += n
    require(seen == set(lengths), 'Input FASTA does not match all 6258 tree genome IDs')
    require(written == set(selected) and bp == EXPECTED_BP, 'Extracted DNA verification failed')
    return bp


def audit_proteins(source, stage, all_rows, selected):
    """Reuse only if original headers and per-genome counts match the CheckV report.
    The results are unfiltered CheckV predictions, not new or final functional calls.
    """
    expected = {r['tree_genome']: int(r['CheckV_1_0_1_gene_count']) for r in all_rows}
    counts, seen, partials = Counter(), set(), Counter()
    fields = ['genome_id', 'protein_id', 'start', 'end', 'strand', 'partial', 'protein_length_aa']
    with (stage/'checkv_predicted_2134.faa').open('w', encoding='ascii', newline='\n') as out, \
         (stage/'checkv_predicted_2134_coordinates.tsv').open('w', encoding='utf-8', newline='') as meta:
        w = csv.DictWriter(meta, fieldnames=fields, delimiter='\t', lineterminator='\n')
        w.writeheader()
        for header, seq in fasta_records(source):
            token = header[1:].split()[0]
            ident, sep, suffix = token.rpartition('_')
            require(sep and suffix.isdigit() and ident in expected, f'Unrecognized Prodigal protein ID: {token}')
            require(token not in seen, f'Duplicate protein ID: {token}')
            seen.add(token)
            counts[ident] += 1
            if ident not in selected:
                continue
            # Standard Prodigal FASTA header: id # start # end # strand # attributes.
            parts = header[1:].split('#', 4)
            require(len(parts) == 5, f'Missing Prodigal coordinates: {token}')
            start, end, strand = [int(x.strip()) for x in parts[1:4]]
            match = re.search(r'(?:^|;)\s*partial=([01]{2})(?:;|\s|$)', parts[4].strip())
            require(match is not None, f'Missing/invalid partial flag: {token}')
            require(1 <= start <= end <= int(selected[ident]['tree_genome_length_bp']) and strand in (-1,1),
                    f'Unexpected protein coordinates: {token}')
            partial = match.group(1)
            aa = ''.join(s.strip() for s in seq)
            require(bool(aa), f'Empty protein sequence: {token}')
            write_record(out, header, seq)
            partials[partial] += 1
            w.writerow(dict(genome_id=ident, protein_id=token, start=start, end=end, strand=strand,
                            partial=partial, protein_length_aa=len(aa.rstrip('*'))))
    require(all(counts[k] == v for k, v in expected.items()), 'Original protein counts do not match CheckV report')
    require(sum(partials.values()) == EXPECTED_PROTEINS, 'Selected raw protein count mismatch')
    return partials


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--base', type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    base = args.base.resolve()
    manifest = base/'UHGV'/'UHGV_6258_functional_manifest.tsv'
    quality = base/'checkv_round1_fast'/'quality_summary.tsv'
    source = base/'UHGV'/'UHGV_6258_tree_genomes.fna'
    old_proteins = base/'checkv_round1'/'tmp'/'proteins.faa'
    final = base/'01_complete_2134'
    for p in (manifest, quality, source):
        require(p.is_file(), f'Missing required input: {p}')
    require(not final.exists(), f'Output already exists; not overwriting: {final}')
    print('[1/4] Freeze the 100% CheckV cohort', flush=True)
    rows, selected, ids_text = freeze_cohort(manifest, quality)
    stage = Path(tempfile.mkdtemp(prefix='.prepare_2134_', dir=base))
    print(f'Working directory: {stage}', flush=True)
    print('PASS: 6258 screened; 2134 selected; group counts verified', flush=True)
    fields = list(rows[0])
    write_tsv(stage/'screening_6258.tsv', rows, fields)
    write_tsv(stage/'selected_2134.tsv', list(selected.values()), fields)
    (stage/'genome_ids_2134.txt').write_bytes(ids_text.encode())
    group_rows = [dict(analysis='S22_displayed', group='Adult Clade', screened=90, selected=31),
                  dict(analysis='S22_displayed', group='Other vOTUs', screened=964, selected=351),
                  dict(analysis='S23_all_tree', group='Adult Clade', screened=499, selected=127),
                  dict(analysis='S23_all_tree', group='Other vOTUs', screened=5759, selected=2007)]
    write_tsv(stage/'cohort_counts.tsv', group_rows, ['analysis','group','screened','selected'])
    print('[2/4] Extract DNA without changing sequence IDs or sequence content', flush=True)
    bp = extract_dna(source, stage/'UHGV_2134_complete_genomes.fna', rows, selected)
    print(f'PASS: {len(selected)} unique DNA records; {bp} bp', flush=True)
    print('[3/4] Audit existing, unfiltered CheckV protein predictions (optional)', flush=True)
    status = 'NOT_REUSED: Original CheckV protein intermediate not found.'
    if old_proteins.is_file():
        audit = stage/'checkv_protein_prediction_audit'
        audit.mkdir()
        try:
            partials = audit_proteins(old_proteins, audit, rows, selected)
        except (ValueError, OSError, UnicodeError) as exc:
            # Only delete our newly generated, invalid audit files, not original inputs.
            shutil.rmtree(audit)
            status = f'NOT_REUSED: {exc}. DNA cohort is valid; inspect or rerun gene calling separately.'
        else:
            write_tsv(audit/'partial_flag_counts.tsv',
                      [dict(partial=k, protein_count=partials.get(k,0)) for k in ('00','01','10','11')],
                      ['partial','protein_count'])
            status = f'REUSED_RAW_CHECKV_PREDICTIONS: {sum(partials.values())} proteins; partial flags {dict(partials)}. No protein QC applied.'
            (audit/'README.txt').write_text(
                'Original CheckV gene predictions only, subset by tree-genome ID. '
                'Do not interpret as final protein annotation or a reconstruction of undisclosed Zhu et al. gene-calling flags.\n'
                f'Source: {old_proteins}\nSource SHA256: {sha256_file(old_proteins)}\n', encoding='utf-8')
    print(status, flush=True)
    (stage/'protein_reuse_status.txt').write_text(status+'\n', encoding='utf-8')
    print('[4/4] Record provenance and publish output to E drive', flush=True)
    (stage/'README.txt').write_text(
        'Figure 4 functional follow-up: Supplementary Figures 22 and 23.\n'
        'Selection: new CheckV 1.0.1 / database v1.5 numeric completeness exactly 100.0.\n'
        'No extra biological selection threshold. All 2134 selected genomes already had zero reported contamination.\n'
        'One actual tree genome per vOTU. S22 is nested in S23.\n'
        'Zhu et al., Nature Microbiology, DOI 10.1038/s41564-026-02543-9, Fig. 3a.\n'
        'UHGV original quality data retained for transparency, not used for the inclusion decision.\n'
        'Previous 2700-ID union was a proposed alternative, not the current cohort.\n'
        'Protein files, if present, are raw CheckV predictions awaiting separate method/QC verification.\n'
        'No prior Figure 4 or abundance result has been modified.\n'
        f'Frozen selected ID SHA256: {EXPECTED_ID_SHA256}\n'
        f'Manifest: {manifest}\nSHA256: {sha256_file(manifest)}\n'
        f'CheckV table: {quality}\nSHA256: {sha256_file(quality)}\n'
        f'Source DNA FASTA: {source}\nSHA256: {sha256_file(source)}\n', encoding='utf-8')
    require(not final.exists(), f'Output already exists: {final}')
    stage.rename(final)
    print(f'SUCCESS: {final}', flush=True)
    print('All original data preserved; no WSL working copy created.', flush=True)


if __name__ == '__main__':
    main()
