#!/usr/bin/env python3
"""Resumable CPU Phold 1.0.0 proteins-compare on the frozen 78,315 proteins.
Uses existing checked 3Di predictions only. No GPU prediction or package installation.
Each batch is committed to E: only after validation; raw hits and logs are retained.
"""
import argparse
import csv
import fcntl
import hashlib
import importlib.metadata as md
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time
from collections import Counter

BASE = Path('/mnt/d/Virus/visualization/fig4/rds/inputs/functional_analysis')
WORK = Path.home() / 'fig4_work'
DB = WORK / 'phold_db_v1_0_0'
PRED = BASE / '10_Phold_3Di_prediction'
SRC = BASE / '08_Phold_input/proteins_unknown_function.faa'
OUT = BASE / '11_Phold_Foldseek_annotation'
N, BATCH, THREADS = 78315, 1000, 12
AA = 'phold_aa.fasta'
DI = 'phold_3di.fasta'
MEAN = 'phold_prostT5_3di_mean_probabilities.csv'
TABLE = 'phold_per_cds_predictions.tsv'
RAW = 'foldseek_results.tsv'
OPTIONS = ['-t', str(THREADS), '-p', 'phold', '-e', '1e-3', '-s', '9.5',
           '--max_seqs', '1000', '--card_vfdb_evalue', '1e-10', '--keep_tmp_files']
EXCLUDE_TMP = {'foldseek_db', 'result_db', 'temp_db'}


def require(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def sha(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda: f.read(1024*1024), b''):
            h.update(b)
    return h.hexdigest()


def read_json(p):
    return json.loads(p.read_text(encoding='utf-8'))


def write_json(p, data):
    fd, tmp = tempfile.mkstemp(prefix='.json_', dir=p.parent)
    try:
        with os.fdopen(fd, 'w', encoding='utf-8') as f:
            json.dump(data, f, indent=2, sort_keys=True)
            f.write('\n')
        os.replace(tmp, p)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)


def hashes(p, exclude=()):
    return {str(x.relative_to(p)): sha(x) for x in sorted(p.rglob('*'))
            if x.is_file() and str(x.relative_to(p)) not in exclude}


def fasta(p):
    records, name, seq = {}, None, []
    def finish():
        if name is not None:
            require(name not in records and bool(seq), f'Invalid FASTA record {name}: {p}')
            records[name] = ''.join(seq)
    with p.open(encoding='ascii') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                finish()
                fields = line[1:].split()
                require(bool(fields), f'Empty FASTA header: {p}')
                name, seq = fields[0], []
            elif line:
                require(name is not None, f'Sequence before FASTA header: {p}')
                seq.append(line)
    finish()
    return records


def write_fasta(p, records, ids):
    with p.open('w', encoding='ascii', newline='\n') as f:
        for ident in ids:
            f.write('>'+ident+'\n')
            seq = records[ident]
            for k in range(0, len(seq), 80):
                f.write(seq[k:k+80]+'\n')


def load_frozen_inputs():
    merged = PRED / 'merged'
    m = read_json(merged/'merged_manifest.json')
    pm = read_json(PRED/'run_manifest.json')
    source_hash = sha(SRC)
    require(source_hash == read_json(SRC.parent/'input_audit.json')['selected_fasta_sha256']
            == pm['source_sha256'], 'Frozen input checksum mismatch')
    require(pm['n'] == N and pm['batch_records'] == BATCH and pm['ordering_seed'] == '20261209',
            'Unexpected prediction batch settings')
    require(m['run_key'] == hashlib.sha256(json.dumps(pm, sort_keys=True).encode()).hexdigest(),
            'Prediction manifests disagree')
    require(m['n'] == N and m['all_x_3di'] == 0, 'Unexpected merged prediction status')
    require(set(m['sha256']) == {AA, DI, MEAN}, 'Unexpected prediction file list')
    for name, expected in m['sha256'].items():
        require(sha(merged/name) == expected, 'Prediction checksum mismatch: '+name)
    original, aa, di = fasta(SRC), fasta(merged/AA), fasta(merged/DI)
    confidence = {}
    with (merged/MEAN).open(newline='', encoding='utf-8') as f:
        for row in csv.reader(f):
            require(len(row)==2 and row[0] not in confidence, 'Bad confidence record')
            score = float(row[1])
            require(math.isfinite(score) and 0 <= score <= 100, 'Invalid confidence value')
            confidence[row[0]] = row[1]
    require(len(original)==N and set(original)==set(aa)==set(di)==set(confidence), 'Protein ID mismatch')
    require(sum(map(len, original.values())) == 11502463 and max(map(len, original.values())) == 4259,
            'Unexpected frozen protein lengths')
    for k, seq in original.items():
        require(len(seq)==len(aa[k])==len(di[k]) and set(di[k])!={'X'}, 'Prediction length/3Di mismatch: '+k)
        require(all(a==b or b=='X' for a,b in zip(seq,aa[k])), 'AA mismatch: '+k)
    ids = sorted(original, key=lambda k: hashlib.sha256(('20261209|'+k).encode()).digest())
    batches = [ids[i:i+BATCH] for i in range(0,N,BATCH)]
    return original, aa, di, confidence, batches, m, source_hash


def validate_table(p, expected):
    require(p.is_file() and p.stat().st_size > 0, 'Missing annotation table: '+str(p))
    seen, functions, conf = set(), Counter(), Counter()
    with p.open(encoding='utf-8-sig',newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        fields = reader.fieldnames or []
        require({'cds_id','function','product','annotation_confidence'} <= set(fields),
                'Unexpected Phold annotation fields: '+str(fields))
        for row in reader:
            ident = row['cds_id']
            require(None not in row and ident in expected and ident not in seen and row['function'],
                    'Missing, duplicate or unexpected annotation: '+str(ident))
            seen.add(ident)
            functions[row['function']] += 1
            conf[row['annotation_confidence'] or '(blank)'] += 1
        require(seen == expected, f'Annotation IDs mismatch: {len(seen)}/{len(expected)}')
    return fields, functions, conf


def validate_hits(p, expected):
    require(p.is_file(), 'Missing raw Foldseek TSV: '+str(p))
    n = 0
    with p.open(encoding='utf-8',newline='') as f:
        for line in f:
            row = line.rstrip('\r\n').split('\t')
            require(len(row)==11 and row[0] in expected, 'Unexpected raw Foldseek hit: '+line[:180])
            n += 1
    return n


def batch_manifest(p, expected, key):
    m = read_json(p/'batch_manifest.json')
    require(m['run_key']==key and m['n']==len(expected), 'Batch configuration mismatch: '+str(p))
    require(m['sha256']==hashes(p, ('batch_manifest.json',)), 'Saved batch checksum mismatch: '+str(p))
    fields, functions, conf = validate_table(p/'output'/TABLE, expected)
    n = validate_hits(p/'output'/RAW, expected)
    require(n==m['raw_hits'] and dict(functions)==m['functions'] and dict(conf)==m['confidence'],
            'Saved batch summary mismatch: '+str(p))
    return m


def verify_environment():
    packages = {k:md.version(k) for k in ['phold','pandas','numpy','biopython']}
    require(packages['phold']=='1.0.0' and packages['pandas']=='2.2.3', 'Unexpected software: '+str(packages))
    require(sys.version_info[:2]==(3,11), 'Expected Python 3.11 environment')
    bindir = Path(sys.executable).parent
    phold, foldseek = bindir/'phold', bindir/'foldseek'
    require(phold.is_file() and foldseek.is_file(), 'Phold/Foldseek executables missing')
    v = subprocess.check_output([str(foldseek),'version'],text=True).strip()
    require(v=='10.941cd33', 'Unexpected Foldseek version: '+v)
    from phold.databases.db import check_db_installation
    require(check_db_installation(DB, False)[0], 'Incomplete Phold reference database')
    # Freeze the actual search database and annotation metadata, excluding the unused ProstT5 model.
    targets = sorted(p for p in DB.iterdir() if p.is_file() and
                     (p.name.startswith('all_phold_structures') or p.name.endswith('.tsv')))
    require((DB/'all_phold_structures').is_file() and (DB/'phold_annots.tsv').is_file(),
            'Expected native Phold search database/annotation files missing')
    print('Checking search database file checksums (read-only)...',flush=True)
    db_hashes = {p.name:sha(p) for p in targets}
    return phold, packages, v, db_hashes


def check_space():
    # Windows host disk space, not the advertised size of the sparse Linux VHDX.
    for p in [Path('/mnt/c'), BASE]:
        require(shutil.disk_usage(p).free >= 15*1024**3, 'Less than 15 GiB free at '+str(p))


def run_command(cmd, scratch, env):
    with (scratch/'run.log').open('wb') as f:
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE,stderr=subprocess.STDOUT,env=env,cwd=scratch)
        try:
            while True:
                b = proc.stdout.read1(65536)
                if not b: break
                f.write(b); f.flush()
                sys.stdout.buffer.write(b); sys.stdout.buffer.flush()
            require(proc.wait()==0, 'Phold failed; scratch retained: '+str(scratch))
        except BaseException:
            if proc.poll() is None:
                proc.terminate()
                try: proc.wait(timeout=15)
                except subprocess.TimeoutExpired: proc.kill(); proc.wait()
            raise
        finally:
            proc.stdout.close()


def publish_batch(scratch, dest, expected, key, elapsed):
    output = scratch/'output'
    fields, functions, conf = validate_table(output/TABLE, expected)
    raw_n = validate_hits(output/RAW, expected)
    stage = Path(tempfile.mkdtemp(prefix='.'+dest.name+'_',dir=dest.parent))
    for name in ['query.faa','predictions','command.json','run.log']:
        src = scratch/name
        if src.is_dir(): shutil.copytree(src,stage/name)
        else: shutil.copy2(src,stage/name)
    (stage/'output').mkdir()
    for src in output.iterdir():
        if src.name in EXCLUDE_TMP:
            continue
        if src.is_dir(): shutil.copytree(src,stage/'output'/src.name)
        else: shutil.copy2(src,stage/'output'/src.name)
    copied = hashes(stage)
    require(all(sha(scratch/k)==v for k,v in copied.items()), 'Copy checksum failed: '+str(stage))
    m = {'run_key':key,'n':len(expected),'seconds':elapsed,'raw_hits':raw_n,
         'functions':dict(functions),'confidence':dict(conf),'sha256':copied,
         'omitted_recreatable_output_dirs':sorted(EXCLUDE_TMP)}
    write_json(stage/'batch_manifest.json',m)
    batch_manifest(stage,expected,key)
    require(not dest.exists(),'Batch destination already exists: '+str(dest))
    os.rename(stage,dest)
    return m


def publish_merged(folder, batches, key, known):
    final = OUT/'merged'
    expected = {x for ids in batches for x in ids}
    if final.exists():
        m=read_json(final/'completed_annotation.json')
        require(m['run_key']==key and m['n']==N and m['sha256']==hashes(final,('completed_annotation.json',)),
                'Existing merged annotation is inconsistent; will not overwrite')
        validate_table(final/TABLE,expected)
        return m
    stage=Path(tempfile.mkdtemp(prefix='.merged_',dir=OUT))
    fields=None
    with (stage/TABLE).open('w',encoding='utf-8',newline='') as dst:
        writer=None
        for j,ids in enumerate(batches,1):
            with (folder/f'batch_{j:03d}'/'output'/TABLE).open(encoding='utf-8-sig',newline='') as f:
                reader=csv.DictReader(f,delimiter='\t')
                if fields is None:
                    fields=reader.fieldnames
                    writer=csv.DictWriter(dst,fieldnames=fields,delimiter='\t',lineterminator='\n')
                    writer.writeheader()
                require(reader.fieldnames==fields,'Batch output columns differ')
                writer.writerows(reader)
    _, functions, conf=validate_table(stage/TABLE,expected)
    combined=Counter()
    for m in known.values(): combined.update(m['functions'])
    require(functions==combined,'Merged function counts disagree with batch summaries')
    m={'status':'complete','run_key':key,'n':N,'batches':len(batches),'functions':dict(functions),
       'confidence':dict(conf),'raw_hit_rows':sum(x['raw_hits'] for x in known.values()),
       'raw_hits_location':'../batches/batch_*/output/foldseek_results.tsv',
       'sha256':hashes(stage)}
    write_json(stage/'completed_annotation.json',m)
    require(not final.exists(),'Merged output already exists')
    os.rename(stage,final)
    return m


def status():
    p=OUT/'progress.json'
    if not p.is_file():
        print('No formal Foldseek run yet.'); return
    s=read_json(p)
    print(f"Verified: {s['verified_proteins']:,}/{N:,} proteins ({100*s['verified_proteins']/N:.2f}%)")
    print(f"Batches: {s['verified_batches']}/79 | phase: {s['phase']} | current batch: {s['current_batch']}")
    if s.get('message'): print(s['message'])
    if s.get('current_log'): print('Current log:',s['current_log'])


def main():
    original,aa,di,confidence,batches,pred_manifest,source_hash=load_frozen_inputs()
    print(f'PASS: all {N:,} frozen AA, 3Di and confidence records verified.',flush=True)
    phold,packages,fsver,db_hashes=verify_environment()
    conf={'schema':1,'phold_versions':packages,'foldseek':fsver,'python':sys.version.split()[0],
          'prediction_manifest':pred_manifest,'source_sha256':source_hash,'n':N,'batch_size':BATCH,
          'ordering_seed':'20261209','reference_database':'Phold Search DB 1.0.0',
          'reference_archive_md5':'ddbe0d94b1d94a392cfeb4ec113f4362',
          'search_db_sha256':db_hashes,'options':OPTIONS,'gpu':False}
    key=hashlib.sha256(json.dumps(conf,sort_keys=True).encode()).hexdigest()
    OUT.mkdir(exist_ok=True); folder=OUT/'batches'; folder.mkdir(exist_ok=True)
    manifest=OUT/'run_manifest.json'
    if manifest.exists(): require(read_json(manifest)==conf,'Run configuration changed; refuse to mix results')
    else:
        require(not any(folder.iterdir()),'Existing batches without run manifest')
        write_json(manifest,conf)
    blocker=WORK/'phold_offline_bin'; blocker.mkdir(exist_ok=True)
    blocked=blocker/'aria2c'
    if not blocked.exists():
        blocked.write_text('#!/bin/sh\necho "Automatic download blocked" >&2\nexit 1\n'); blocked.chmod(0o755)
    env=dict(os.environ,PATH=str(blocker)+os.pathsep+os.environ['PATH'],HF_HUB_OFFLINE='1',
             TRANSFORMERS_OFFLINE='1',PYTHONUNBUFFERED='1')
    st={'phase':'validating','verified_proteins':0,'verified_batches':0,'current_batch':0,
        'current_log':'','message':'','runner_pid':os.getpid()}
    def save(**kw): st.update(kw); write_json(OUT/'progress.json',st)
    known={}
    save()
    try:
        for j,ids in enumerate(batches,1):
            dest=folder/f'batch_{j:03d}'
            if dest.exists():
                known[j]=batch_manifest(dest,set(ids),key)
                print(f'SKIP verified batch {j:03d}',flush=True)
        save(verified_proteins=sum(m['n'] for m in known.values()),verified_batches=len(known),phase='ready')
        for j,ids in enumerate(batches,1):
            if j in known: continue
            check_space()
            scratch=Path(tempfile.mkdtemp(prefix=f'phold_compare_{j:03d}_',dir=WORK))
            pred=scratch/'predictions'; pred.mkdir()
            write_fasta(scratch/'query.faa',original,ids)
            write_fasta(pred/AA,aa,ids); write_fasta(pred/DI,di,ids)
            with (pred/MEAN).open('w',encoding='utf-8',newline='') as f:
                csv.writer(f,lineterminator='\n').writerows((k,confidence[k]) for k in ids)
            cmd=[str(phold),'proteins-compare','-i',str(scratch/'query.faa'),
                 '--predictions_dir',str(pred),'-o',str(scratch/'output'),'-d',str(DB)]+OPTIONS
            write_json(scratch/'command.json',cmd)
            save(phase='searching',current_batch=j,current_log=str(scratch/'run.log'),message='Scratch: '+str(scratch))
            print(f'\n=== Foldseek batch {j:03d}/{len(batches)} | {len(ids)} proteins | {st["verified_proteins"]:,}/{N:,} saved ===',flush=True)
            t=time.monotonic()
            run_command(cmd,scratch,env)
            save(phase='publishing')
            known[j]=publish_batch(scratch,folder/f'batch_{j:03d}',set(ids),key,time.monotonic()-t)
            # Only the current, verified scratch directory is removed; predictions, DB, and pilot stay untouched.
            shutil.rmtree(scratch)
            save(phase='ready',verified_proteins=sum(m['n'] for m in known.values()),
                 verified_batches=len(known),current_log='',message='')
            print(f'PASS: batch {j:03d} saved; {st["verified_proteins"]:,}/{N:,} verified.',flush=True)
        save(phase='merging',current_batch=0)
        m=publish_merged(folder,batches,key,known)
        save(phase='complete',verified_proteins=N,verified_batches=len(batches),message='Merged annotation verified.')
        print('\n===== FINAL FUNCTION COUNTS (unfiltered native annotations) =====',flush=True)
        for k,v in sorted(m['functions'].items(),key=lambda kv:-kv[1]): print(f'{k}\t{v}')
        print('SUCCESS: all 78,315 proteins annotated or retained as unknown; all IDs verified.',flush=True)
        print('Final table:',OUT/'merged'/TABLE,flush=True)
        print('Raw Foldseek results and logs retained per batch on E drive.',flush=True)
    except BaseException as e:
        save(phase='stopped',message=f'{type(e).__name__}: {e}')
        print('STOPPED: verified batches retained. Rerun the same command to resume.',file=sys.stderr,flush=True)
        raise


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--status',action='store_true')
    args=parser.parse_args()
    if args.status: status()
    else:
        WORK.mkdir(exist_ok=True)
        with (WORK/'phold_compare.lock').open('a') as lock:
            try: fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            except BlockingIOError: sys.exit('Another formal Foldseek process already holds the lock.')
            main()
