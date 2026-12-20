#!/usr/bin/env python3
"""Screen putative chimaeras from the completed UniRef90 alignment.

Study-specific implementation of the reported Zhu et al. criterion, not the
unpublished authors' script. Preserve the frozen 2,134-genome cohort and all
inputs. All output is staged on the E drive; no large WSL working copy.
"""
import csv
import gzip
import hashlib
import math
import re
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import NamedTuple

BASE = Path(__file__).resolve().parent
PRE = BASE / '03_protein_QC_AntiFam'
FAA = PRE / 'proteins_AntiFam_pass.faa'
COORD = PRE / 'retained_protein_coordinates.tsv'
IDS = BASE / '01_complete_2134' / 'genome_ids_2134.txt'
ALIGN = BASE / '04_UniRef90_alignment'
HITS = ALIGN / 'uniref90_hits.tsv.gz'
DEST = BASE / '04_protein_QC_chimaera'
N_GENOMES, N_PROTEINS = 2134, 139251
N_HITS, N_ALIGNED = 948125, 100481
ID_HASH = '2cee7c0c0aef3b7c1c17ce94874f25975a1e9533fe350a4e328201a647daff07'

class Hit(NamedTuple):
    subject: str
    start: int
    end: int
    nident: int
    length: int
    evalue: float
    bitscore: float


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def fasta(path):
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
                seq.append(line.strip())
        if header is not None:
            yield header, seq


def tsv(path, columns, rows):
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(columns)
        w.writerows(rows)


def overlap(a, b):
    # BLAST query coordinates are 1-based inclusive.
    return max(0, min(a.end, b.end) - max(a.start, b.start) + 1)


def qualifies(nident, length):
    # Use exact counts instead of rounding of the displayed percentage.
    return 10 * nident > 7 * length


def find_pair(hits):
    """Return a deterministic witness pair with different reference IDs.

    Sorted by query start. Of earlier hits, the smallest end from a different
    reference minimizes the intersection with the current interval. Keep the
    two smallest-end hits from distinct subjects to avoid quadratic work.
    """
    best = []
    for b in sorted(hits, key=lambda h: (h.start,h.end,h.subject,-h.bitscore,h.evalue,h.nident,h.length)):
        for a in best:
            if a.subject != b.subject:
                if overlap(a,b) < 10:
                    return a,b
                break
        best = [a for a in best if a.subject != b.subject] + [min([a for a in best if a.subject == b.subject]+[b], key=lambda a:a.end)]
        best.sort(key=lambda h: (h.end,h.start,h.subject))
        best = best[:2]
    return None


def main():
    require(not DEST.exists(), f'Output already exists: {DEST}; refusing to overwrite')
    genomes=IDS.read_text(encoding='utf-8-sig').splitlines()
    require(len(genomes)==len(set(genomes))==N_GENOMES,'Unexpected genome count')
    require(hashlib.sha256(('\n'.join(sorted(genomes))+'\n').encode()).hexdigest()==ID_HASH,'Frozen genome IDs mismatch')
    with COORD.open(encoding='utf-8-sig',newline='') as f:
        rd=csv.DictReader(f,delimiter='\t'); fields=rd.fieldnames
        require(fields is not None and {'genome_id','protein_id','partial','protein_length_aa','start','end','strand'}<=set(fields),'Invalid coordinates header')
        coords={}
        for r in rd:
            require(r['protein_id'] not in coords,'Duplicate coordinate protein ID')
            coords[r['protein_id']]=r
    require(len(coords)==N_PROTEINS and all(r['partial']=='00' for r in coords.values()),'Invalid AntiFam-passing protein table')
    require(set(r['genome_id'] for r in coords.values())<=set(genomes),'Unexpected genome ID')
    print('[1/4] Verify alignment checksum, query IDs and DIAMOND log',flush=True)
    log=(ALIGN/'diamond_blastp.log').read_text(encoding='utf-8',errors='replace')
    require(re.search(r'Reported\s+948125\s+pairwise alignments,\s+948125\s+HSPs',log) and re.search(r'\b100481\s+queries aligned',log),'Alignment log does not match the completed run')
    recorded=(ALIGN/'hits.sha256').read_text().split()[0].lower()
    require(bool(re.fullmatch('[0-9a-f]{64}',recorded)) and recorded==sha(HITS),'Alignment checksum mismatch')
    # Exact FASTA lengths, with/without the terminal stop, for DIAMOND's qlen.
    lens={}
    for header,seq in fasta(FAA):
        pid=header[1:].split()[0]; s=''.join(seq)
        require(pid in coords and pid not in lens and s,'Unknown/duplicate/empty FASTA record')
        n=len(s.rstrip('*'))
        require(n==int(coords[pid]['protein_length_aa']),'Protein length mismatch: '+pid)
        lens[pid]=(n,len(s))
    require(set(lens)==set(coords),'FASTA/coordinate IDs mismatch')
    stage=Path(tempfile.mkdtemp(prefix='.chimaera_qc_',dir=BASE))
    print('Output staging:',stage,flush=True)
    try:
        print('[2/4] Read 948125 alignments and identify qualifying pairs',flush=True)
        grouped=defaultdict(list); aligned=set(); count=0; passing=0
        with gzip.open(HITS,'rt',encoding='utf-8',newline='') as f:
            for line in f:
                a=line.rstrip('\r\n').split('\t')
                require(len(a)==13,'Unexpected DIAMOND tabular format')
                q,s=a[:2]
                require(q in lens and bool(s),'Unknown alignment query/subject: '+q)
                qlen,slen,qs,qe,ss,se,ni,ln=map(int,a[2:10])
                pi,ev,bs=map(float,a[10:])
                require(qlen in lens[q] and slen>0 and 1<=min(qs,qe)<=max(qs,qe)<=qlen and 1<=min(ss,se)<=max(ss,se)<=slen,'Invalid alignment coordinates: '+q)
                require(0<=ni<=ln and ln>0 and 0<=pi<=100 and math.isfinite(ev) and ev>=0 and math.isfinite(bs),'Invalid alignment statistics: '+q)
                # pident is a rounded output field; the decision uses nident/length.
                require(abs(pi-100*ni/ln)<=0.11,'Inconsistent percent identity: '+q)
                count+=1; aligned.add(q)
                if qualifies(ni,ln):
                    passing+=1
                    grouped[q].append(Hit(s,min(qs,qe),max(qs,qe),ni,ln,ev,bs))
                if count%200000==0:
                    print(f'  {count}/{N_HITS} alignment rows read',flush=True)
        require(count==N_HITS and len(aligned)==N_ALIGNED,'Alignment counts differ from the validated DIAMOND run')
        pairs={}
        for q,group in grouped.items():
            if len(group)>=2:
                pair=find_pair(group)
                if pair is not None:
                    a,b=pair
                    require(a.subject!=b.subject and qualifies(a.nident,a.length) and qualifies(b.nident,b.length) and overlap(a,b)<10,'Internal pair validation failed')
                    pairs[q]=pair
        print(f'PASS: {count} alignments; {len(aligned)} aligned proteins; {N_PROTEINS-len(aligned)} without reported hits',flush=True)
        print(f'PASS: {passing} alignments with exact identity >70%; {len(pairs)} putative chimaeric proteins',flush=True)
        print('[3/4] Write retained proteins, exclusion evidence and per-genome counts',flush=True)
        extra=['subject_1','query_start_1','query_end_1','nident_1','alignment_length_1','identity_pct_1','evalue_1','bitscore_1','subject_2','query_start_2','query_end_2','nident_2','alignment_length_2','identity_pct_2','evalue_2','bitscore_2','query_overlap_aa','exclusion_reason']
        per={g:Counter() for g in genomes}; seen=set()
        kept=stage/'proteins_QC_pass.faa'; keep_coord=stage/'retained_protein_coordinates.tsv'; dropped=stage/'excluded_chimaeric_proteins.tsv'
        with kept.open('w',encoding='ascii',newline='\n') as fout, keep_coord.open('w',encoding='utf-8',newline='') as fk, dropped.open('w',encoding='utf-8',newline='') as fd:
            wk=csv.DictWriter(fk,fieldnames=fields,delimiter='\t',lineterminator='\n'); wk.writeheader()
            wd=csv.DictWriter(fd,fieldnames=fields+extra,delimiter='\t',lineterminator='\n'); wd.writeheader()
            for header,seq in fasta(FAA):
                q=header[1:].split()[0]; require(q not in seen and q in coords,'Unexpected FASTA ID'); seen.add(q)
                row=coords[q]; c=per[row['genome_id']]; c['input']+=1
                c['aligned' if q in aligned else 'no_hit']+=1
                if q in pairs:
                    a,b=pairs[q]; c['excluded']+=1
                    evidence={}
                    for i,h in enumerate((a,b),1):
                        evidence.update({f'subject_{i}':h.subject,f'query_start_{i}':h.start,f'query_end_{i}':h.end,f'nident_{i}':h.nident,f'alignment_length_{i}':h.length,f'identity_pct_{i}':format(100*h.nident/h.length,'.12g'),f'evalue_{i}':h.evalue,f'bitscore_{i}':h.bitscore})
                    wd.writerow({**row,**evidence,'query_overlap_aa':overlap(a,b),'exclusion_reason':'putative_chimaera_UniRef90'})
                else:
                    c['retained']+=1; wk.writerow(row); fout.write(header+'\n'+'\n'.join(seq)+'\n')
        require(seen==set(coords),'Input IDs changed')
        retained=N_PROTEINS-len(pairs)
        require(sum(c['retained'] for c in per.values())==retained and sum(c['excluded'] for c in per.values())==len(pairs),'QC counts mismatch')
        require(sum(c['no_hit'] for c in per.values())==N_PROTEINS-N_ALIGNED,'No-hit count mismatch')
        require(sum(1 for _ in fasta(kept))==retained,'Output FASTA count mismatch')
        tsv(stage/'per_genome_chimaera_QC.tsv',['genome_id','input_count','aligned_count','no_reported_hit_count','excluded_count','retained_count'],[(g,per[g]['input'],per[g]['aligned'],per[g]['no_hit'],per[g]['excluded'],per[g]['retained']) for g in sorted(genomes)])
        tsv(stage/'protein_QC_summary.tsv',['stage','input_proteins','excluded_proteins','retained_proteins','genomes'],[('partial',141332,2076,139256,N_GENOMES),('AntiFam_7.0',139256,5,N_PROTEINS,N_GENOMES),('UniRef90_putative_chimaera',N_PROTEINS,len(pairs),retained,N_GENOMES)])
        tsv(stage/'alignment_summary.tsv',['input_proteins','alignment_rows','aligned_proteins','no_reported_hit_proteins','strict_identity_gt70_rows','excluded_unique_proteins','retained_proteins','genomes'],[(N_PROTEINS,count,len(aligned),N_PROTEINS-len(aligned),passing,len(pairs),retained,N_GENOMES)])
        note=('Source: Zhu et al., Nature Microbiology (2026), DOI 10.1038/s41564-026-02543-9, Virus protein quality control and taxonomic classification.\n'
              'Implementation: any two reported matches to DISTINCT UniRef90 subjects with exact identity nident/alignment_length >0.70 in each and query interval intersection <10 aa (1-based inclusive). One deterministic qualifying pair is recorded per excluded protein. No additional alignment length/coverage threshold or gap threshold. No-hit proteins are retained; an exclusion is a putative chimaera, not experimental proof of an error.\n'
              'The authors did not report exact search parameters or UniRef90 release. This study used the recorded DIAMOND 2.1.8 command, UniRef90 2026_04, default sensitivity, E-value 0.001, identity reporting threshold 70, unlimited target sequences, one HSP per target. The two criteria follow the article; choice of any qualifying pair and search settings are study-specific. Heuristic search does not guarantee recovery of every possible alignment.\n'
              'Input FASTA and coordinates are reused CheckV/Prodigal-gv predictions after partial and AntiFam filtering. All 2,134 genome IDs and original files preserved; proteins only are filtered. No downstream annotation has been run.\n'
              f'Frozen genome-ID SHA256: {ID_HASH}\nInput FASTA SHA256: {sha(FAA)}\nInput coordinates SHA256: {sha(COORD)}\nInput alignment SHA256: {recorded}\nOutput FASTA SHA256: {sha(kept)}\nOutput coordinates SHA256: {sha(keep_coord)}\nOutput excluded evidence SHA256: {sha(dropped)}\n\nDIAMOND command:\n'+(ALIGN/'command.txt').read_text())
        (stage/'README.txt').write_text(note,encoding='utf-8')
        print('[4/4] Publish verified results to E drive',flush=True)
        require(not DEST.exists(),'Destination unexpectedly exists')
        stage.rename(DEST)
        print(f'SUCCESS: {N_PROTEINS} input; {len(pairs)} excluded; {retained} retained',flush=True)
        print(f'SUCCESS: {DEST}',flush=True)
        print('All original inputs and 2134 genome IDs preserved; no WSL working copy created.',flush=True)
    except BaseException:
        print('FAILED: staged output retained at '+str(stage)+'; inputs untouched.',flush=True)
        raise

if __name__=='__main__':
    main()
