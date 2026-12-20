#!/usr/bin/env python3
"""Resumable wrapper for the unchanged Phold 1.0.0 proteins-predict CLI.
One GPU job at a time; verified batches are committed to E: before scratch removal.
--status is read-only and can be run in a second terminal.
"""
import argparse
import csv
import fcntl
import hashlib
import importlib.metadata as metadata
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time

BASE = Path('/mnt/d/Virus/visualization/fig4/rds/inputs/functional_analysis')
WORK = Path.home() / 'fig4_work'
DB = WORK / 'phold_db_v1_0_0'
OUT = BASE / '10_Phold_3Di_prediction'
SRC = BASE / '08_Phold_input/proteins_unknown_function.faa'
N, BATCH, SEED = 78315, 1000, '20261209'
PREFIX = 'phold'
AA = PREFIX + '_aa.fasta'
DI = PREFIX + '_3di.fasta'
MEAN = PREFIX + '_prostT5_3di_mean_probabilities.csv'
PROBS = PREFIX + '_prostT5_3di_all_probabilities.json'


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding='utf-8'))


def atomic_json(path, obj):
    fd, name = tempfile.mkstemp(prefix='.json_', dir=path.parent)
    try:
        with os.fdopen(fd, 'w', encoding='utf-8') as f:
            json.dump(obj, f, indent=2, sort_keys=True)
            f.write('\n')
        os.replace(name, path)
    finally:
        if os.path.exists(name):
            os.unlink(name)


def fasta(path):
    data = {}
    ident, parts = None, []
    def finish():
        if ident is not None:
            seq = ''.join(parts)
            require(ident not in data and bool(seq), f'Duplicate/empty FASTA record: {ident} in {path}')
            data[ident] = seq
    with path.open(encoding='ascii') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                finish()
                fields = line[1:].split()
                require(bool(fields), f'Empty FASTA ID in {path}')
                ident, parts = fields[0], []
            elif line:
                require(ident is not None, f'Sequence before header in {path}')
                parts.append(line)
    finish()
    return data


def write_fasta(path, seqs):
    with path.open('w', encoding='ascii', newline='\n') as f:
        for ident, seq in seqs.items():
            f.write(f'>{ident}\n')
            for i in range(0, len(seq), 80):
                f.write(seq[i:i+80] + '\n')


def validate_prediction(folder, expected, per_residue=True):
    failure = folder / 'fails.tsv'
    require(not failure.exists() or not failure.read_text().strip(), f'Phold reported failed predictions: {failure}')
    aa, di = fasta(folder / AA), fasta(folder / DI)
    for name, observed in [(AA, aa), (DI, di)]:
        missing = sorted(expected.keys() - observed.keys())
        extra = sorted(observed.keys() - expected.keys())
        require(not missing and not extra, f'{name}: {len(missing)} missing, {len(extra)} extra; example missing: {missing[:10]}')
    mean = {}
    with (folder / MEAN).open(newline='', encoding='utf-8') as f:
        for row in csv.reader(f):
            require(len(row) == 2, f'Invalid mean confidence row: {row[:2]}')
            ident, value = row
            score = float(value)
            require(ident not in mean and math.isfinite(score) and 0 <= score <= 100, f'Invalid/duplicate mean confidence: {ident}')
            mean[ident] = value
    require(mean.keys() == expected.keys(), 'Mean confidence IDs differ from input')
    for ident, seq in expected.items():
        require(len(seq) == len(aa[ident]) == len(di[ident]), f'Length mismatch: {ident}')
        require(all(a == b or b == 'X' for a, b in zip(seq, aa[ident])), f'Unexpected amino acid change: {ident}')
        require(set(di[ident]) <= set('ACDEFGHIKLMNPQRSTVWYX'), f'Invalid 3Di character: {ident}')
    if per_residue:
        seen = set()
        with (folder / PROBS).open(encoding='utf-8') as f:
            for line in f:
                row = json.loads(line)
                ident, values = row['seq_id'], row['probability']
                require(ident in expected and ident not in seen and len(values) == len(expected[ident]), f'Invalid per-residue record: {ident}')
                require(all(isinstance(v, (int, float)) and math.isfinite(v) and 0 <= v <= 100 for v in values), f'Invalid per-residue probability: {ident}')
                seen.add(ident)
        require(seen == set(expected), 'Per-residue probability IDs differ from input')
    return aa, di, mean, sum(set(v) == {'X'} for v in di.values())


def checksums(directory):
    return {str(p.relative_to(directory)): sha(p) for p in sorted(directory.rglob('*'))
            if p.is_file() and p.name != 'batch_manifest.json'}


def validate_batch(path, expected, run_key):
    manifest = read_json(path / 'batch_manifest.json')
    require(manifest['run_key'] == run_key and manifest['n'] == len(expected), f'Batch configuration mismatch: {path}')
    require(manifest['sha256'] == checksums(path), f'Batch checksum mismatch: {path}')
    require(fasta(path / 'query.faa') == expected, f'Batch query changed: {path}')
    aa, di, mean, all_x = validate_prediction(path / 'result', expected)
    require(all_x == manifest['all_x_3di'], f'Batch masking audit mismatch: {path}')
    return manifest, aa, di, mean


def run_cmd(cmd, env, log):
    # Tee the original CLI progress and warnings to the terminal and a local log.
    with log.open('wb') as f:
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env)
        try:
            while True:
                data = proc.stdout.read1(65536)
                if not data:
                    break
                f.write(data)
                f.flush()
                sys.stdout.buffer.write(data)
                sys.stdout.buffer.flush()
            require(proc.wait() == 0, f'Phold returned nonzero exit code; see {log}')
        except BaseException:
            if proc.poll() is None:
                proc.terminate()
                try:
                    proc.wait(timeout=15)
                except subprocess.TimeoutExpired:
                    proc.kill()
                    proc.wait()
            raise
        finally:
            proc.stdout.close()


def duration(s):
    s = max(0, int(s))
    return f'{s//3600}h {(s%3600)//60:02d}m {s%60:02d}s'


def status():
    path = OUT / 'progress.json'
    if not path.exists():
        print('No formal Phold run has started.'); return
    st = read_json(path)
    done = st['verified_proteins']
    count = 0
    phase = st['phase']
    live = phase == 'predicting' and Path(f"/proc/{st['runner_pid']}").exists()
    if live:
        log = Path(st['current_log'])
        if log.is_file():
            with log.open('rb') as f:
                f.seek(max(0, log.stat().st_size - 131072))
                tail = f.read().decode('utf-8', errors='replace')
            hits = re.findall(r'(\d+)\s*/\s*(\d+)\s*\[', tail)
            if hits:
                a, b = map(int, hits[-1])
                if b == st['current_batch_n']:
                    count = min(a, b)
    if phase == 'validating' and Path(f"/proc/{st['runner_pid']}").exists():
        count = st['current_batch_n']  # Loop ended; these are not yet verified/saved.
    processed = min(N, done + count)
    fill = 40 * processed // N
    print(f"[{('#'*fill).ljust(40, '-')}] {100*processed/N:6.2f}% (loop progress)")
    print(f'Verified and saved: {done:,} / {N:,}')
    print(f"Verified batches: {st['verified_batches']} / {st['total_batches']}")
    print(f'Stage: {phase}' + (' (runner not detected)' if phase == 'predicting' and not live else ''))
    if live:
        print(f"Current batch: {st['current_batch']} | processed {count:,}/{st['current_batch_n']:,}")
    if live and done > 0 and st['verified_seconds'] > 0:
        rate = done / st['verified_seconds']
        print('Approx. remaining (from completed batches):', duration((N-processed)/rate))
    elif done < N:
        print('ETA: available after first verified batch; current speed may vary.')
    if st.get('message'):
        print(st['message'])
    sys.stdout.flush()
    smi = shutil.which('nvidia-smi') or '/usr/lib/wsl/lib/nvidia-smi'
    try:
        subprocess.run([smi, '--query-gpu=utilization.gpu,memory.used,memory.total,temperature.gpu', '--format=csv'], timeout=8, check=False)
    except (OSError, subprocess.TimeoutExpired):
        print('GPU telemetry unavailable.')


def main():
    require(SRC.is_file(), f'Missing input: {SRC}')
    source_hash = sha(SRC)
    require(source_hash == read_json(SRC.parent / 'input_audit.json')['selected_fasta_sha256'], 'Input checksum differs from step 08')
    records = fasta(SRC)
    require(len(records) == N and sum(map(len, records.values())) == 11502463 and max(map(len, records.values())) == 4259, 'Unexpected input cohort')
    require(all('*' not in seq for seq in records.values()), 'Unexpected stop character in input')
    versions = {p: metadata.version(p) for p in ['phold', 'torch', 'transformers', 'numpy', 'biopython']}
    require(versions['phold'] == '1.0.0' and versions['torch'] == '2.7.1+cu128', f'Unexpected software version: {versions}')
    import torch
    require(torch.cuda.is_available() and torch.version.cuda == '12.8', 'CUDA 12.8 GPU unavailable')
    phold = Path(sys.executable).parent / 'phold'
    require(phold.is_file(), 'Phold CLI not found in active Python environment')
    from phold.databases.db import check_db_installation, check_prostT5_download
    require(check_db_installation(DB, False)[0], 'Phold reference database incomplete')
    require(not check_prostT5_download(DB, 'Rostlab/ProstT5_fp16'), 'ProstT5 model missing or changed; do not download automatically')
    # Deterministic mixing of genome sources and sequence lengths; batch size is still 1 in the model.
    ids = sorted(records, key=lambda k: hashlib.sha256((SEED+'|'+k).encode()).digest())
    batches = [ids[i:i+BATCH] for i in range(0, N, BATCH)]
    conf = {'schema': 1, 'source_sha256': source_hash, 'n': N, 'batch_records': BATCH,
            'ordering_seed': SEED, 'software': versions, 'cuda': torch.version.cuda,
            'model': 'Rostlab/ProstT5_fp16', 'reference_database': 'Phold Search DB 1.0.0',
            'reference_archive_md5': 'ddbe0d94b1d94a392cfeb4ec113f4362',
            'model_archive_md5': '118c1997e6d2cb5025abda95d36681e0',
            'predict_options': ['-t','20','--batch_size','1','--mask_threshold','25'],
            'per_residue_probabilities': True}
    run_key = hashlib.sha256(json.dumps(conf, sort_keys=True).encode()).hexdigest()
    OUT.mkdir(exist_ok=True)
    folder = OUT / 'batches'; folder.mkdir(exist_ok=True)
    lock_path = OUT / 'run_manifest.json'
    if lock_path.exists():
        require(read_json(lock_path) == conf, 'Run parameters/input changed: use a separate output directory')
    else:
        require(not any(folder.iterdir()), 'Existing batches without run manifest')
        atomic_json(lock_path, conf)
    blocker = WORK / 'phold_offline_bin'; blocker.mkdir(exist_ok=True)
    blocked = blocker / 'aria2c'
    blocked.write_text('#!/bin/sh\necho "Automatic model download blocked" >&2\nexit 1\n')
    blocked.chmod(0o755)
    env = dict(os.environ, HF_HUB_OFFLINE='1', TRANSFORMERS_OFFLINE='1', HF_HUB_DISABLE_TELEMETRY='1',
               PATH=str(blocker)+os.pathsep+os.environ['PATH'], PYTHONUNBUFFERED='1')
    st = {'phase':'initializing', 'runner_pid':os.getpid(), 'verified_proteins':0, 'verified_batches':0,
          'verified_seconds':0.0, 'total_batches':len(batches), 'current_batch':0, 'current_batch_n':0,
          'current_log':'', 'message':''}
    def save(**kw):
        st.update(kw); atomic_json(OUT/'progress.json', st)
    save()
    # Validate existing batches before any new GPU work. Never overwrite them.
    known = {}
    try:
        for j, chunk in enumerate(batches, 1):
            dest = folder / f'batch_{j:03d}'
            if dest.exists():
                m, _, _, _ = validate_batch(dest, {k:records[k] for k in chunk}, run_key)
                known[j] = m
        save(verified_proteins=sum(m['n'] for m in known.values()), verified_batches=len(known),
             verified_seconds=sum(m['seconds'] for m in known.values()), phase='ready')
        for j, chunk in enumerate(batches, 1):
            if j in known:
                print(f'SKIP validated batch {j:03d}/{len(batches)}', flush=True); continue
            expected = {k: records[k] for k in chunk}
            dest = folder / f'batch_{j:03d}'
            scratch = Path(tempfile.mkdtemp(prefix=f'phold_batch_{j:03d}_', dir=WORK))
            write_fasta(scratch/'query.faa', expected)
            cmd = [str(phold),'proteins-predict','-i',str(scratch/'query.faa'),'-o',str(scratch/'result'),
                   '-d',str(DB),'-p',PREFIX] + conf['predict_options']
            atomic_json(scratch/'command.json', cmd)
            save(phase='predicting', current_batch=j, current_batch_n=len(chunk), current_log=str(scratch/'run.log'),
                 message=f'Scratch retained on failure: {scratch}')
            print(f'\n=== Batch {j:03d}/{len(batches)} | {len(chunk)} proteins | saved {st["verified_proteins"]}/{N} ===', flush=True)
            started = time.monotonic()
            run_cmd(cmd, env, scratch/'run.log')
            save(phase='validating')
            _, _, _, all_x = validate_prediction(scratch/'result', expected)
            seconds = time.monotonic()-started
            stage = Path(tempfile.mkdtemp(prefix=f'.batch_{j:03d}_',dir=folder))
            shutil.copytree(scratch, stage, dirs_exist_ok=True)
            original = checksums(scratch)
            require(original == checksums(stage), 'Copy to E drive failed checksum verification')
            manifest = {'run_key':run_key,'n':len(chunk),'seconds':seconds,'all_x_3di':all_x,'sha256':original}
            atomic_json(stage/'batch_manifest.json', manifest)
            require(not dest.exists(), f'Destination already exists: {dest}')
            os.rename(stage, dest)
            shutil.rmtree(scratch)
            known[j] = manifest
            save(phase='ready', verified_proteins=sum(m['n'] for m in known.values()), verified_batches=len(known),
                 verified_seconds=sum(m['seconds'] for m in known.values()), message='')
            print(f'PASS: batch {j:03d} saved; {st["verified_proteins"]}/{N} verified; all-X 3Di={all_x}; time={duration(seconds)}', flush=True)
        save(phase='merging', message='Merging the three files required by Phold proteins-compare.')
        all_aa, all_di, all_mean = {}, {}, {}
        for j, chunk in enumerate(batches, 1):
            _, aa, di, mean = validate_batch(folder/f'batch_{j:03d}', {k:records[k] for k in chunk}, run_key)
            for target, part in [(all_aa, aa),(all_di,di),(all_mean,mean)]:
                require(not target.keys() & part.keys(), 'Duplicate IDs across batches'); target.update(part)
        require(all_aa.keys() == all_di.keys() == all_mean.keys() == records.keys(), 'Merged cohort differs from frozen input')
        final = OUT/'merged'
        if not final.exists():
            stage = Path(tempfile.mkdtemp(prefix='.merged_',dir=OUT))
            write_fasta(stage/AA, {k:all_aa[k] for k in records})
            write_fasta(stage/DI, {k:all_di[k] for k in records})
            with (stage/MEAN).open('w',encoding='ascii',newline='') as f:
                csv.writer(f,lineterminator='\n').writerows((k,all_mean[k]) for k in records)
            _, _, _, all_x = validate_prediction(stage, records, per_residue=False)
            atomic_json(stage/'merged_manifest.json', {'run_key':run_key, 'n':N,'all_x_3di':all_x,
                                                       'sha256':{f:sha(stage/f) for f in [AA,DI,MEAN]}})
            os.rename(stage, final)
        manifest = read_json(final/'merged_manifest.json')
        require(manifest['run_key'] == run_key and manifest['n'] == N and manifest['sha256'] == {f:sha(final/f) for f in [AA,DI,MEAN]},'Merged checksum mismatch')
        aa, di, mean, all_x = validate_prediction(final, records, per_residue=False)
        require(aa==all_aa and di==all_di and mean==all_mean and all_x==manifest['all_x_3di'],'Merged results differ from verified batches')
        save(phase='complete',message=f'All {N:,} predictions verified; {all_x:,} all-X 3Di records (low confidence, not deleted).')
        print(f'SUCCESS: All {N:,} protein predictions saved to {final}', flush=True)
        print('Original inputs, per-residue confidences and batch logs preserved. Model kept for Foldseek.', flush=True)
    except BaseException as exc:
        save(phase='stopped',message=f'{type(exc).__name__}: {exc}; inspect retained scratch/log: {st["current_log"]}')
        print('STOPPED: completed batches on E drive retained; rerun same command after resolving error.', file=sys.stderr, flush=True)
        raise


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--status', action='store_true')
    a = parser.parse_args()
    if a.status:
        status()
    else:
        WORK.mkdir(exist_ok=True)
        with (WORK/'phold_3di.lock').open('a') as lock:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                sys.exit('Another formal Phold run already holds the lock.')
            main()
