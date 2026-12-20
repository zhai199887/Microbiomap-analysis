#!/usr/bin/env python3
"""Recover/publish a completed historical DefenseFinder scan without rerunning it.
Remove only identical duplicated system rows after reconciliation with native
MacSyFinder best_solution.tsv and best_solution_summary.tsv. Preserve all raw
results and audit logs. No new search, sequence changes, or biological filters.
"""
import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

BASE = Path('/mnt/d/Virus/visualization/fig4/rds/inputs/functional_analysis')
DEFAULT_WORK = Path.home() / 'fig4_work/defensefinder_kHuRzj'
STEM = 'UHGV_2134_complete_genomes'
SYSTEMS = STEM + '_defense_finder_systems.tsv'
N = 2134
ID_SHA = '2cee7c0c0aef3b7c1c17ce94874f25975a1e9533fe350a4e328201a647daff07'
MODEL_SHA = '32fdaeabb1f708d48b9912184d72375b00a10404673fc9d2d3989bd31187bb3c'


def require(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda: f.read(1024*1024), b''):
            h.update(b)
    return h.hexdigest()


def table(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        rd = csv.DictReader((line for line in f if line.strip() and not line.startswith('#')), delimiter='\t')
        fields = rd.fieldnames or []
        require(bool(fields) and len(set(fields)) == len(fields), f'Bad header: {path}')
        rows = list(rd)
    require(all(None not in r and None not in r.values() for r in rows), f'Malformed TSV rows: {path}')
    return fields, rows


def write_table(path, fields, rows):
    with path.open('w', encoding='utf-8', newline='') as f:
        wr = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n')
        wr.writeheader(); wr.writerows(rows)


def fasta_ids(path):
    with path.open(encoding='ascii') as f:
        return [line[1:].split()[0] for line in f if line.startswith('>')]


def reconcile(systems_file, raw_dir, allowed):
    fields, rows = table(systems_file)
    required = {'sys_id','type','subtype','sys_beg','sys_end','protein_in_syst','genes_count'}
    require(required <= set(fields), 'Unexpected DefenseFinder systems schema')
    raw_fields, raw = table(raw_dir/'best_solution.tsv')
    require({'replicon','hit_id','sys_id','model_fqn'} <= set(raw_fields), 'Unexpected native best_solution schema')
    groups = defaultdict(set)
    models = {}
    genomes = {}
    for r in raw:
        sid, gid, model, hit = (r[x] for x in ('sys_id','replicon','model_fqn','hit_id'))
        require(sid and gid in allowed and model and hit, 'Invalid native best_solution record')
        require(genomes.setdefault(sid,gid) == gid and models.setdefault(sid,model) == model,
                f'Conflicting native system identity: {sid}')
        groups[sid].add(hit)
    sf, sr = table(raw_dir/'best_solution_summary.tsv')
    require(sf[0] == 'replicon' and len(sf) > 1, 'Unexpected native summary schema')
    require(len(sr) == len(allowed) and {r['replicon'] for r in sr} == allowed,
            'Native summary does not contain the exact frozen genome set')
    native_counts = Counter((genomes[sid], models[sid]) for sid in groups)
    require(set(models.values()) <= set(sf[1:]), 'Native model labels do not match summary')
    for r in sr:
        for col in sf[1:]:
            v = int(r[col])
            require(v >= 0 and v == native_counts[(r['replicon'],col)],
                    f'Native summary mismatch: {r["replicon"]}, {col}')
    seen = {}; kept = []; duplicates = []
    for i,r in enumerate(rows,1):
        sid = r['sys_id']
        require(sid in groups, f'System absent from native best_solution: {sid}')
        genes = [x.strip() for x in r['protein_in_syst'].split(',')]
        require(all(genes) and len(genes) == len(set(genes)) == int(r['genes_count']),
                f'Invalid component list: {sid}')
        gs = {x.rsplit('_',1)[0] for x in genes}
        require(gs == {genomes[sid]} and all(re.fullmatch(r'.+_\d+',x) for x in genes),
                f'System genome mapping mismatch: {sid}')
        require(r['sys_beg'] in genes and r['sys_end'] in genes,
                f'System boundary mismatch: {sid}')
        require(set(genes) == groups[sid], f'Component membership differs from native best_solution: {sid}')
        require(r['type'] and r['subtype'], f'Missing system classification: {sid}')
        if 'activity' in r:
            require(re.sub(r'[^a-z]', '', r['activity'].lower()) == 'antidefense',
                    f'Unexpected activity in anti-defense-only output: {sid}')
        if sid in seen:
            require(r == seen[sid], f'Conflicting repeated sys_id; no automatic deletion: {sid}')
            duplicates.append({'original_data_row':i, **r})
        else:
            seen[sid] = r; kept.append(r)
    require(set(seen) == set(groups), 'Deduplicated system IDs do not equal native best_solution IDs')
    require(len(kept) == sum(native_counts.values()), 'Native system total mismatch')
    return fields, rows, kept, duplicates, len(set(genomes.values())), len(sf)-1


def main(base, work):
    base,work = base.resolve(),work.resolve()
    dest=base/'11_DefenseFinder_1_3_0'
    src=base/'01_complete_2134'/f'{STEM}.fna'
    frozen_ids=base/'01_complete_2134/genome_ids_2134.txt'
    membership=base/'06_genomic_traits/group_membership_2134.tsv'
    archive=base/'databases/DefenseFinder_models_1.3.0/defense-finder-models-v1.3.0.tar.gz'
    out=work/'result'; audit=work/'audit'
    raw_dir=out/'defense-finder-tmp/AntiDefenseFinder'
    require(not dest.exists(), f'Destination already exists, refusing overwrite: {dest}')
    require(work.is_dir() and out.is_dir(), f'Original completed working directory missing: {work}')
    print('[1/4] Verify frozen inputs and original completed scan',flush=True)
    ids=fasta_ids(src); allowed=set(ids)
    require(len(ids)==len(allowed)==N, 'Frozen DNA IDs are not unique or wrong count')
    require(hashlib.sha256(('\n'.join(sorted(ids))+'\n').encode()).hexdigest()==ID_SHA, 'Frozen DNA cohort ID hash mismatch')
    frozen=frozen_ids.read_text(encoding='utf-8-sig').splitlines()
    require(len(frozen)==len(set(frozen))==N and set(frozen)==allowed, 'Frozen ID list mismatch')
    _,mr=table(membership)
    require(len(mr)==N and {r['genome_id'] for r in mr}==allowed, 'Group membership mismatch')
    dna_sha=sha(src)
    require(sha(work/f'{STEM}.fna')==dna_sha, 'Scanned DNA differs from frozen DNA')
    require(sha(work/'group_membership_2134.tsv')==sha(membership),'Scanned group membership differs')
    require(sha(archive)==MODEL_SHA, 'Historical archive differs from recorded run hash')
    require((audit/'model_sha256.txt').read_text().split()[0]==MODEL_SHA, 'Original run model hash mismatch')
    log=(audit/'run.log').read_text(errors='replace')
    require('Prodigal annotated 2134 replicons' in log and 'Analysis done.' in log and 'Using DefenseFinder version 1.3.0' in log,'Missing native completion/version evidence')
    command=(audit/'command.txt').read_text()
    require(re.search(r'(?:^|\s)-A(?:\s|$)',command) and '--preserve-raw' in command, 'Unexpected original command')
    summary=raw_dir/'best_solution_summary.tsv'
    text=summary.read_text(encoding='utf-8-sig')
    require(re.search(r'^#\s*macsyfinder\s+2\.1\.1\s*$',text,re.M) and re.search(r'^#\s*models\s*:\s*.*defense-finder-models-1\.3\.0',text,re.M), 'Native summary version differs')
    require(not re.search(r'^#.*has been SKIPPED',text,re.I|re.M), 'Native summary reports skipped replicons')
    mslog=(raw_dir/'macsyfinder.log').read_text(errors='replace')
    require(re.search(r'^INFO\s*:\s*END\s*$',mslog,re.M), 'Missing native MacSyFinder END marker')
    require(not re.search(r'^.*(?:has been SKIPPED|Cannot be solved before timeout)',mslog,re.I|re.M), 'Native log reports skipped replicons')
    for k in ('systems','genes','hmmer'):
        p=out/(STEM+'_defense_finder_'+k+'.tsv')
        require(p.is_file() and p.stat().st_size>0,f'Missing native output: {p}')
    print('[2/4] Reconcile native system IDs and counts; remove only identical repeated rows',flush=True)
    fields,rows,kept,dups,positive,nmodels=reconcile(out/SYSTEMS,raw_dir,allowed)
    print(f'PASS: {N} genomes; {nmodels} model columns; {len(rows)} raw rows; {len(dups)} identical repeated rows; {len(kept)} unique systems',flush=True)
    print(f'PASS: {positive} genomes with >=1 system; {N-positive} with no detected system',flush=True)
    print('[3/4] Stage results and preserve original unmodified output',flush=True)
    stage=Path(tempfile.mkdtemp(prefix='.defensefinder_recovery_',dir=base))
    try:
        shutil.copytree(out,stage,dirs_exist_ok=True)
        prov=stage/'provenance'; prov.mkdir(exist_ok=True)
        shutil.copytree(audit,prov,dirs_exist_ok=True)
        original=prov/(STEM+'_defense_finder_systems_original.tsv')
        shutil.copy2(out/SYSTEMS,original)
        require(sha(original)==sha(out/SYSTEMS),'Original systems copy mismatch')
        write_table(stage/SYSTEMS,fields,kept)
        write_table(prov/'duplicate_system_rows_audit.tsv',['original_data_row',*fields],dups)
        _,staged_rows=table(stage/SYSTEMS)
        require(staged_rows==kept,'Published systems table differs from validated rows')
        for p in out.rglob('*'):
            if p.is_file() and p.relative_to(out)!=Path(SYSTEMS):
                require(sha(p)==sha(stage/p.relative_to(out)),f'Copy mismatch: {p}')
        for p in audit.rglob('*'):
            if p.is_file():
                require(sha(p)==sha(prov/p.relative_to(audit)),f'Audit copy mismatch: {p}')
        record=dict(status='complete',n_genomes=N,genome_ids=ids,defense_finder_version='1.3.0',model_version='1.3.0',
                    genome_sha256=dna_sha,systems_sha256=sha(stage/SYSTEMS),system_records=len(kept),
                    original_systems_sha256=sha(original),original_system_records=len(rows),identical_duplicate_rows_removed=len(dups),
                    n_genomes_with_system=positive,n_genomes_without_detected_system=N-positive,model_columns=nmodels,
                    native_best_solution_sha256=sha(raw_dir/'best_solution.tsv'),native_summary_sha256=sha(summary),
                    method='Original completed DefenseFinder 1.3.0 -A scan on frozen DNA; no search rerun. Exact duplicate output rows collapsed only after complete native system-ID, component and per-genome/per-model count reconciliation.',
                    source_workdir=str(work))
        (stage/'completed_scan.json').write_text(json.dumps(record,indent=2)+'\n',encoding='utf-8')
        shutil.copy2(Path(__file__).resolve(),prov/'11_publish_DefenseFinder_1_3_0.py')
        print('[4/4] Publish verified scan to E drive',flush=True)
        require(not dest.exists(),'Destination appeared during recovery; no overwrite')
        os.rename(stage,dest)
    except BaseException:
        print(f'FAILED: staging retained at {stage}; original WSL result unchanged.',flush=True)
        raise
    print(f'SUCCESS: {dest}',flush=True)
    print(f'SUCCESS: {len(kept)} verified unique systems; original raw scan and duplicate audit retained.',flush=True)
    print('No software installation, HMM search, or GPU job started. WSL originals retained for review.',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--base',type=Path,default=BASE)
    p.add_argument('--work',type=Path,default=DEFAULT_WORK)
    a=p.parse_args()
    main(a.base,a.work)
