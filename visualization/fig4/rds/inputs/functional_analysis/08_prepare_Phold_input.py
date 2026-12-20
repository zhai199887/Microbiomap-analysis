#!/usr/bin/env python3
"""Prepare the unknown-function subset for complementary Phold annotation.
No source input is changed. No GPU task or software installation is started.
"""
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
from collections import Counter

BASE=Path('/mnt/d/Virus/visualization/fig4/rds/inputs/functional_analysis')
N_TOTAL=126669
N_UNKNOWN=78315
N_OTHER=3340

def require(ok, msg):
    if not ok: raise RuntimeError(msg)

def sha256(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024*1024), b''): h.update(chunk)
    return h.hexdigest()

def records(path):
    header=None; seq=[]
    with path.open(encoding='ascii') as f:
        for line in f:
            line=line.rstrip('\r\n')
            if line.startswith('>'):
                if header is not None: yield header, ''.join(seq)
                header=line[1:]; seq=[]
            elif line.strip():
                require(header is not None, 'Sequence before FASTA header')
                seq.append(line.strip())
    if header is not None: yield header,''.join(seq)

def main(base=BASE):
    source=base/'07_PHROGs_annotation'
    summary=source/'pharokka_proteins_summary_output.tsv'
    fasta=source/'annotation_input.faa'
    target=base/'08_Phold_input'
    require(summary.is_file() and fasta.is_file(),'Missing verified Pharokka outputs')
    require(not target.exists(),f'Output exists: {target}; will not overwrite')
    print('[1/3] Validate all sequence-based annotations',flush=True)
    by_id={}
    with summary.open(encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f,delimiter='\t')
        require({'ID','length','phrog','annot','category'}<=set(reader.fieldnames or []),'Unexpected annotation columns')
        for row in reader:
            pid=row['ID']; require(pid and pid not in by_id,f'Duplicate or empty protein ID: {pid}')
            require(bool(row['category'].strip()),f'Missing category: {pid}')
            by_id[pid]=row
    counts=Counter(r['category'] for r in by_id.values())
    require(len(by_id)==N_TOTAL and counts['unknown function']==N_UNKNOWN and counts['other']==N_OTHER,f'Unexpected cohort: {len(by_id)}, {counts}')
    unknown={i for i,r in by_id.items() if r['category']=='unknown function'}
    print(f'PASS: {N_TOTAL} annotations; {len(unknown)} unknown-function proteins',flush=True)
    stage=Path(tempfile.mkdtemp(prefix='.phold_input_',dir=base))
    try:
        print('[2/3] Extract unknown-function proteins without changing sequence or ID',flush=True)
        seen=set(); selected=set(); aa=0; mx=0
        with (stage/'proteins_unknown_function.faa').open('w',encoding='ascii',newline='\n') as out, (stage/'protein_ids_unknown_function.txt').open('w',encoding='ascii',newline='\n') as ids, (stage/'unknown_function_original_annotations.tsv').open('w',encoding='utf-8',newline='') as tsv:
            writer=csv.DictWriter(tsv,fieldnames=['ID','length','phrog','annot','category'],delimiter='\t',lineterminator='\n',extrasaction='ignore'); writer.writeheader()
            for header,seq in records(fasta):
                pid=header.split()[0]; require(pid in by_id and pid not in seen,f'Invalid FASTA ID: {pid}'); seen.add(pid)
                require(seq and len(seq)==int(by_id[pid]['length']) and '*' not in seq,f'Invalid amino-acid sequence: {pid}')
                if pid in unknown:
                    selected.add(pid); aa+=len(seq); mx=max(mx,len(seq)); out.write('>'+header+'\n')
                    for start in range(0,len(seq),80): out.write(seq[start:start+80]+'\n')
                    ids.write(pid+'\n'); writer.writerow(by_id[pid])
        require(seen==set(by_id) and selected==unknown,'FASTA/TSV IDs do not match')
        reread={h.split()[0]:s for h,s in records(stage/'proteins_unknown_function.faa')}
        require(len(reread)==N_UNKNOWN and set(reread)==unknown,'Selected IDs failed reread validation')
        # Check selected sequence bytes against the original amino-acid records.
        for h,s in records(fasta):
            pid=h.split()[0]
            if pid in unknown: require(reread[pid]==s,f'Sequence changed: {pid}')
        report={'total_proteins':N_TOTAL,'unknown_function_selected':N_UNKNOWN,'existing_function_categories_preserved':N_TOTAL-N_UNKNOWN,'other_category_preserved':N_OTHER,'selected_amino_acids':aa,'max_selected_protein_length':mx,'summary_sha256':sha256(summary),'input_fasta_sha256':sha256(fasta),'selected_fasta_sha256':sha256(stage/'proteins_unknown_function.faa')}
        print(f'PASS: {len(selected)} protein IDs; {aa} amino acids; max length {mx} aa',flush=True)
        print('[3/3] Inspect WSL GPU and publish verified inputs',flush=True)
        smi=shutil.which('nvidia-smi') or ('/usr/lib/wsl/lib/nvidia-smi' if Path('/usr/lib/wsl/lib/nvidia-smi').is_file() else None)
        gpu='nvidia-smi not found in WSL. No GPU test performed.'
        if smi:
            try:
                result=subprocess.run([smi,'--query-gpu=name,memory.total,memory.free,driver_version','--format=csv,noheader'],capture_output=True,text=True,timeout=20)
                gpu='Exit code: '+str(result.returncode)+'\n'+result.stdout+result.stderr
            except (OSError,subprocess.TimeoutExpired) as e: gpu='GPU query failed: '+str(e)
        (stage/'gpu_status.txt').write_text(gpu+'\n',encoding='utf-8')
        (stage/'input_audit.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
        (stage/'README.txt').write_text('Zhu et al., Nature Microbiology (2026), doi:10.1038/s41564-026-02543-9: Phold 1.0.0 was used to supplement sequence-based annotations. The publication does not specify whether all proteins or only unknown-function proteins were submitted. Our proposed supplementary annotation subset includes all and only the 78,315 proteins with Pharokka category "unknown function", including PHROG hits with unknown function. The 48,354 remaining annotations, including the category "other", are preserved; no protein or viral genome is removed. This is a documented study-specific implementation, not a claim of exact original parameters. No structural annotation has been performed. GPU report is a device/driver visibility check, not a PyTorch CUDA compatibility test.\n',encoding='utf-8')
        require(not target.exists(),f'Output appeared: {target}')
        os.rename(stage,target)
        print('GPU status:\n'+gpu,flush=True)
        print(f'SUCCESS: {target}',flush=True)
        print('No input deleted; no WSL compute copy created. No new analysis executed.',flush=True)
    except BaseException:
        print(f'FAILED: staging files retained at {stage}; original inputs unchanged.',flush=True)
        raise

if __name__=='__main__': main()
