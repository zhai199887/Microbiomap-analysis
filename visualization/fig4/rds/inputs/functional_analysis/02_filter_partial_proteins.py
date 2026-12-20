#!/usr/bin/env python3
"""Filter raw CheckV/Prodigal-gv predictions by partial=00, preserving all inputs."""
import csv
import hashlib
import re
import tempfile
from collections import Counter
from pathlib import Path

BASE = Path(__file__).resolve().parent
SOURCE = BASE / '01_complete_2134'
AUDIT = SOURCE / 'checkv_protein_prediction_audit'
FAA = AUDIT / 'checkv_predicted_2134.faa'
COORDS = AUDIT / 'checkv_predicted_2134_coordinates.tsv'
DEST = BASE / '02_protein_QC_partial'
EXPECTED = Counter({'00': 139256, '10': 1014, '01': 1062})

def require(cond, msg):
    if not cond:
        raise ValueError(msg)

def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()

def records(path):
    header, seq = None, []
    with path.open(encoding='ascii') as f:
        for line in f:
            line = line.rstrip('\r\n')
            if line.startswith('>'):
                if header is not None:
                    yield header, seq
                header, seq = line, []
            elif line.strip():
                require(header is not None, 'Invalid FASTA')
                seq.append(line)
        if header is not None:
            yield header, seq

def main():
    require(not DEST.exists(), f'Output already exists; refusing to overwrite: {DEST}')
    genomes = (SOURCE / 'genome_ids_2134.txt').read_text().splitlines()
    require(len(genomes) == len(set(genomes)) == 2134, 'Unexpected frozen genome count')
    id_sha = hashlib.sha256(('\n'.join(sorted(genomes))+'\n').encode()).hexdigest()
    require(id_sha == '2cee7c0c0aef3b7c1c17ce94874f25975a1e9533fe350a4e328201a647daff07', 'Frozen ID hash mismatch')
    with COORDS.open(newline='', encoding='utf-8-sig') as f:
        reader = csv.DictReader(f, delimiter='\t')
        fields = reader.fieldnames
        rows = {r['protein_id']: r for r in reader}
    require(len(rows) == 141332, 'Unexpected coordinate count')
    require(set(r['genome_id'] for r in rows.values()) == set(genomes), 'Coordinate genome IDs mismatch')
    stage = Path(tempfile.mkdtemp(prefix='.partial_qc_', dir=BASE))
    counts, seen = Counter(), set()
    per_genome = {g: Counter() for g in genomes}
    print('[1/3] Validate headers and filter partial != 00', flush=True)
    with (stage/'proteins_partial00.faa').open('w', encoding='ascii', newline='\n') as keep, \
         (stage/'retained_protein_coordinates.tsv').open('w', encoding='utf-8', newline='') as kept, \
         (stage/'excluded_partial_proteins.tsv').open('w', encoding='utf-8', newline='') as dropped:
        wk = csv.DictWriter(kept, fieldnames=fields, delimiter='\t', lineterminator='\n'); wk.writeheader()
        wd = csv.DictWriter(dropped, fieldnames=fields+['exclusion_reason'], delimiter='\t', lineterminator='\n'); wd.writeheader()
        for header, seq in records(FAA):
            pid = header[1:].split()[0]
            require(pid in rows and pid not in seen, f'Unexpected/duplicate protein: {pid}')
            seen.add(pid)
            row = rows[pid]
            attrs = header.split('#',4)
            require(len(attrs)==5, f'Invalid Prodigal header: {pid}')
            flag = re.search(r'(?:^|;)\s*partial=([01]{2})(?:;|\s|$)', attrs[4].strip())
            require(flag is not None and flag.group(1)==row['partial'], f'Partial flag mismatch: {pid}')
            p = flag.group(1)
            require(len(''.join(s.strip() for s in seq).rstrip('*')) == int(row['protein_length_aa']), f'Length mismatch: {pid}')
            counts[p] += 1
            per_genome[row['genome_id']][p] += 1
            if p == '00':
                keep.write(header+'\n'+'\n'.join(seq)+'\n')
                wk.writerow(row)
            else:
                wd.writerow({**row, 'exclusion_reason':'partial_not_00'})
    require(seen == set(rows), 'FASTA/coordinates IDs mismatch')
    require(counts == EXPECTED, f'Unexpected partial counts: {dict(counts)}')
    print(f'PASS: {sum(counts.values())} raw, {counts["00"]} retained, {sum(counts.values())-counts["00"]} excluded', flush=True)
    print('[2/3] Write audit counts and provenance', flush=True)
    with (stage/'per_genome_partial_QC.tsv').open('w', newline='', encoding='utf-8') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(['genome_id','raw_count','retained_count','excluded_count'])
        for g in sorted(genomes):
            c=per_genome[g]; w.writerow([g,sum(c.values()),c['00'],sum(c.values())-c['00']])
    with (stage/'partial_QC_summary.tsv').open('w', newline='', encoding='utf-8') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(['partial','protein_count','decision'])
        for p in ('00','01','10','11'): w.writerow([p,counts[p],'retain' if p=='00' else 'exclude'])
    (stage/'README.txt').write_text('Zhu et al. Nature Microbiology (2026), DOI 10.1038/s41564-026-02543-9: protein QC step 1, retain partial=00.\nRaw predictions reused from CheckV 1.0.1 / Prodigal-gv, not a reconstruction of unpublished gene calling parameters.\nNo genome is removed from the frozen cohort. No AntiFam or chimaera filtering has been performed.\n'+f'Input FASTA SHA256: {sha(FAA)}\nInput coordinates SHA256: {sha(COORDS)}\nOutput FASTA SHA256: {sha(stage/"proteins_partial00.faa")}\n',encoding='utf-8')
    print('[3/3] Publish validated outputs', flush=True)
    require(not DEST.exists(), 'Destination unexpectedly exists')
    stage.rename(DEST)
    print(f'SUCCESS: {DEST}', flush=True)
    print('All original files and 2134 genome IDs preserved.', flush=True)

if __name__=='__main__': main()
