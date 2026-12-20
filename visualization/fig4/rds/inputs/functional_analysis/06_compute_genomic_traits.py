#!/usr/bin/env python3
"""Compute the ten Zhu et al. genomic traits on the frozen 2,134 tree genomes.

The published supplementary table defines several numerical relationships, but
its custom trait scripts are not public. Our explicit implementation choices
are recorded in README.txt. No additional genomes/proteins are filtered.
"""
import csv
import hashlib
import re
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from Bio import Phylo, __version__ as BIO_VERSION
from Bio.SeqUtils import gc_fraction

BASE = Path(__file__).resolve().parent
COHORT = BASE / '01_complete_2134'
RAW = COHORT / 'checkv_protein_prediction_audit'
QC = BASE / '04_protein_QC_chimaera'
TRNA = BASE / '05_tRNA_prediction'
TREE = BASE.parent / 'UHGV_6258_vOTUs.nwk'
DEST = BASE / '06_genomic_traits'
ID_HASH = '2cee7c0c0aef3b7c1c17ce94874f25975a1e9533fe350a4e328201a647daff07'
# Side-chain atoms only; backbone atoms are excluded. Standard 20 amino acids.
C = dict(zip('ARNDCEQGHILKMFPSTWYV', [1,4,2,2,1,3,3,0,4,4,4,4,3,7,3,1,2,9,7,3]))
N = dict.fromkeys(C, 0); N.update(R=3, N=1, Q=1, H=2, K=1, W=1)
S = dict.fromkeys(C, 0); S.update(C=1, M=1)
TRAITS = ['genome_length_bp','GC_pct','protein_mean_length_aa','coding_density_pct',
          'protein_density_per_kb','CDS_overlap_pct','tRNA_pct','NARSC','CARSC','SARSC']
CLADES = {'Infant Clade': (34,'85309dd5f619779395e120f83188b0703ac8d0f2cdb05cc595064077afb048e0',295,'e36a4831300af559d830803eca766c9b20f83fc21971539ed9718cb7e618f06a'),
          'Adult Clade': (90,'38c82ff3a32a56addbfb58b30e171d4588b1c97e5b488292e6074a193eaab958',499,'80d3e55d02ad90dd8537c1a44c2132121c952ff260a9e13a7a3aacd5bde7af85')}

def require(ok, message):
    if not ok: raise ValueError(message)

def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024), b''): h.update(block)
    return h.hexdigest()

def ids_hash(ids, newline=True):
    return hashlib.sha256(('\n'.join(sorted(ids))+ ('\n' if newline else '')).encode()).hexdigest()

def read_tsv(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))

def tsv(path, fields, rows):
    with path.open('w', encoding='utf-8', newline='') as f:
        w=csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(rows)

def fasta(path):
    h=None; seq=[]
    with path.open(encoding='ascii') as f:
        for line in f:
            line=line.strip()
            if line.startswith('>'):
                if h is not None: yield h, ''.join(seq).upper()
                h=line[1:].split()[0]; seq=[]
            elif line:
                require(h is not None, 'Invalid FASTA: '+str(path)); seq.append(line)
    if h is not None: yield h, ''.join(seq).upper()

def unique(rows, key):
    d={r[key]:r for r in rows}
    require(len(d)==len(rows), 'Duplicate IDs: '+key)
    return d

def resolve_clades(screen):
    tree=Phylo.read(TREE, 'newick')
    by_votu=unique(screen, 'vOTU')
    display={r['vOTU'] for r in screen if r['displayed_in_Figure4B']=='1'}
    require(len(display)==1054, 'Display count mismatch')
    memberships={}
    found=defaultdict(list)
    for node in tree.find_clades(order='postorder'):
        s={node.name.removeprefix('UHGV:')} if node.is_terminal() else set().union(*(memberships[c] for c in node.clades))
        memberships[node]=s
        d=s & display
        for label,(n,hd,nfull,hfull) in CLADES.items():
            if len(d)==n and ids_hash(d,False)==hd: found[label].append(s)
    require(memberships[tree.root]==set(by_votu) and len(tree.get_terminals())==6258, 'Full tree tips differ from screen')
    out={}
    for label,(n,hd,nfull,hfull) in CLADES.items():
        require(len(found[label])==1, 'Ambiguous/missing clade: '+label)
        s=found[label][0]
        require(len(s)==nfull and ids_hash(s)==hfull, 'Full clade signature mismatch: '+label)
        out[label]=s
    require(not out['Adult Clade'] & out['Infant Clade'], 'Clades overlap')
    require(out['Adult Clade']=={r['vOTU'] for r in screen if r['group']=='Adult Clade'}, 'Adult clade differs from prior group')
    return out

def union_bp(intervals):
    total=0; right=0
    for a,b in sorted(intervals):
        total+=max(0,b-max(a,right+1)+1)
        right=max(right,b)
    return total

def overlap_adjacent(intervals):
    # Count adjacent intervals with any overlap in ascending genomic order;
    # all strands, no circular wrap, one event per adjacent pair.
    ordered=sorted(intervals)
    return sum(max(a,c)<=min(b,d) for (a,b),(c,d) in zip(ordered,ordered[1:]))

def protein_metrics(intervals, lengths, composition, genome_bp):
    n=len(lengths); require(n==len(intervals), 'Protein metrics mismatch')
    ub=union_bp(intervals); ov=overlap_adjacent(intervals)
    known=sum(composition[a] for a in C)
    total=sum(composition.values())
    return {'protein_count':n,'protein_total_aa':sum(lengths),'protein_mean_length_aa':sum(lengths)/n if n else 'NA',
            'nonoverlapping_coding_bp':ub,'coding_density_pct':100*ub/genome_bp,
            'protein_density_per_kb':1000*n/genome_bp,
            'CDS_overlapping_adjacent_pairs':ov,'CDS_adjacent_pairs':max(0,n-1),
            'CDS_overlap_pct':100*ov/(n-1) if n>=2 else 'NA',
            'standard_residue_count':known,'nonstandard_residue_count':total-known,
            'NARSC':sum(N[a]*composition[a] for a in C)/known if known else 'NA',
            'CARSC':sum(C[a]*composition[a] for a in C)/known if known else 'NA',
            'SARSC':sum(S[a]*composition[a] for a in C)/known if known else 'NA'}

def load_proteins(faa, coords, genome_lengths, expected):
    rows=unique(read_tsv(coords),'protein_id'); require(len(rows)==expected, 'Coordinate count mismatch: '+str(coords))
    seen=set(); acc={g:([],[],Counter()) for g in genome_lengths}
    for pid,seq in fasta(faa):
        require(pid not in seen and pid in rows, 'Unexpected protein ID: '+pid); seen.add(pid)
        r=rows[pid]; g=r['genome_id']; a,b=int(r['start']),int(r['end'])
        require(g in acc and 1<=a<=b<=genome_lengths[g] and int(r['strand']) in (-1,1), 'Invalid CDS: '+pid)
        seq=seq.rstrip('*'); require(len(seq)==int(r['protein_length_aa']) and len(seq)>0, 'Protein length mismatch: '+pid)
        require('*' not in seq, 'Internal stop in '+pid)
        intervals,lens,c=acc[g]; intervals.append((a,b)); lens.append(len(seq)); c.update(seq)
    require(seen==set(rows), 'FASTA/coordinate mismatch')
    return acc, rows

def load_trna(path, genome_lengths):
    seen=set(); hits=defaultdict(list); table=[]
    for line in path.read_text(encoding='utf-8').splitlines():
        a=line.split()
        if not a or a[0] in ('Sequence','Name') or set(a[0])=={'-'}: continue
        require(len(a)>=9 and a[0] in genome_lengths,'Unexpected tRNA report row: '+line)
        g=a[0]; i,b,e=map(int,a[1:4]); lo,hi=sorted((b,e)); key=(g,i)
        require(key not in seen and 1<=lo<=hi<=genome_lengths[g], 'Bad tRNA coordinates: '+line); seen.add(key)
        # tRNAscan-SE note fields follow the score. Keep all reported records;
        # count flagged pseudogenes separately to make this choice auditable.
        note=' '.join(a[9:]); pseudo=bool(re.search('pseudo', note, re.I))
        row=dict(genome_id=g,trna_number=i,begin=b,end=e,strand='+' if b<=e else '-',
                 type=a[4],anticodon=a[5],intron_begin=a[6],intron_end=a[7],score=a[8],note=note,
                 pseudogene_flag=int(pseudo),genomic_span_bp=hi-lo+1)
        hits[g].append(row); table.append(row)
    require(len(table)==1638 and len(hits)==932, f'Unexpected tRNA counts {len(table)}, {len(hits)}')
    return hits,table

def main():
    require(not DEST.exists(), 'Output exists; no overwrite: '+str(DEST))
    source=COHORT/'UHGV_2134_complete_genomes.fna'; ids=COHORT/'genome_ids_2134.txt'
    screening=COHORT/'screening_6258.tsv'; selected=COHORT/'selected_2134.tsv'
    raw_faa=RAW/'checkv_predicted_2134.faa'; raw_coords=RAW/'checkv_predicted_2134_coordinates.tsv'
    qc_faa=QC/'proteins_QC_pass.faa'; qc_coords=QC/'retained_protein_coordinates.tsv'
    trna_report=TRNA/'trnascan_results.tsv'; trna_hash=TRNA/'input.sha256'
    paths=[source,ids,screening,selected,raw_faa,raw_coords,qc_faa,qc_coords,trna_report,trna_hash,TREE]
    for p in paths: require(p.is_file(), 'Missing input: '+str(p))
    print('[1/5] Validate frozen genomes and age-clade membership',flush=True)
    frozen=ids.read_text(encoding='utf-8-sig').splitlines(); require(len(frozen)==len(set(frozen))==2134 and ids_hash(frozen)==ID_HASH, 'Frozen IDs mismatch')
    scr=read_tsv(screening); sel=unique(read_tsv(selected),'tree_genome')
    require(len(scr)==6258 and set(sel)==set(frozen), 'Screening or selected table mismatch')
    require({r['tree_genome'] for r in scr if r['included_in_100pct_functional_analysis']=='1'}==set(frozen),'Screening selection mismatch')
    require(all(float(r['CheckV_1_0_1_completeness'])==100 and float(r['CheckV_1_0_1_contamination'])==0 for r in sel.values()), 'Quality mismatch')
    clades=resolve_clades(scr)
    genome_lengths={}; gc={}
    for g,seq in fasta(source):
        require(g in sel and g not in genome_lengths,'Unexpected DNA ID '+g)
        require(len(seq)==int(sel[g]['tree_genome_length_bp']), 'DNA length mismatch: '+g)
        genome_lengths[g]=len(seq); gc[g]=100*gc_fraction(seq,ambiguous='ignore')
    require(set(genome_lengths)==set(frozen) and sum(genome_lengths.values())==99615689, 'DNA validation failed')
    require(sha(source)==trna_hash.read_text().split()[0], 'tRNA report input DNA checksum differs')
    groups={}
    for g,r in sel.items():
        v=r['vOTU']; adult=v in clades['Adult Clade']; infant=v in clades['Infant Clade']; display=r['displayed_in_Figure4B']=='1'
        groups[g]=dict(vOTU=v,genome_id=g,displayed_in_Figure4B=int(display),age_clade='Adult Clade' if adult else 'Infant Clade' if infant else 'Other vOTUs',
                       S23_group=('Adult Clade' if adult else 'Other vOTUs') if display else 'NA',
                       S24_group='Adult Clade' if adult else 'Other vOTUs',
                       S25_group='Adult Clade' if adult else 'Infant Clade' if infant else 'NA')
    expected={'S23_group':{'Adult Clade':31,'Other vOTUs':351,'NA':1752},'S24_group':{'Adult Clade':127,'Other vOTUs':2007},'S25_group':{'Adult Clade':127,'Infant Clade':113,'NA':1894}}
    for field,c in expected.items(): require(Counter(r[field] for r in groups.values())==c, 'Comparison group mismatch: '+field)
    print('PASS: 2134 genomes; S23 31/351; S24 127/2007; S25 113/127 (Infant/Adult)',flush=True)
    print('[2/5] Validate raw and QC-passed protein records and CDS coordinates',flush=True)
    raw,raw_rows=load_proteins(raw_faa,raw_coords,genome_lengths,141332)
    qc,qc_rows=load_proteins(qc_faa,qc_coords,genome_lengths,126669)
    require(all(pid in raw_rows and r==raw_rows[pid] for pid,r in qc_rows.items()),'QC protein coordinates differ from original predictions')
    require(all(r['partial']=='00' for r in qc_rows.values()), 'Incomplete protein retained')
    require(all(len(raw[g][1])==int(sel[g]['CheckV_1_0_1_gene_count']) for g in frozen),'Raw gene count mismatch')
    print('PASS: 141332 raw; 126669 retained; 14663 excluded',flush=True)
    print('[3/5] Validate tRNA predictions',flush=True)
    hits,trna_rows=load_trna(trna_report,genome_lengths)
    print(f'PASS: {len(trna_rows)} reported records; {len(hits)} genomes; {sum(r["pseudogene_flag"] for r in trna_rows)} pseudogene flags',flush=True)
    print('[4/5] Compute genome-level traits and audit raw vs QC values',flush=True)
    metrics=[]; raw_metrics=[]
    for g in sorted(frozen):
        L=genome_lengths[g]; h=hits.get(g,[]); tb=sum(x['genomic_span_bp'] for x in h)
        common={**groups[g],'genome_length_bp':L,'GC_pct':gc[g],'tRNA_count':len(h),'tRNA_pseudogene_count':sum(x['pseudogene_flag'] for x in h),
                'tRNA_total_span_bp':tb if h else 'NA','tRNA_pct':100*tb/L if h else 'NA',
                'tRNA_present':int(bool(h))}
        for accum,out in [(raw,raw_metrics),(qc,metrics)]:
            it,ll,cc=accum[g]; out.append({**common,**protein_metrics(it,ll,cc,L)})
    require(sum(r['protein_count'] for r in metrics)==126669,'Protein total mismatch')
    require(sum(r['tRNA_count'] for r in metrics)==1638,'tRNA total mismatch')
    require(sum(r['genome_length_bp'] for r in metrics)==99615689,'DNA total mismatch')
    stage=Path(tempfile.mkdtemp(prefix='.genomic_traits_',dir=BASE))
    try:
        tsv(stage/'genomic_traits_2134.tsv',list(metrics[0]),metrics)
        tsv(stage/'raw_prodigal_traits_audit.tsv',list(raw_metrics[0]),raw_metrics)
        tsv(stage/'group_membership_2134.tsv',list(next(iter(groups.values()))),[groups[g] for g in sorted(groups)])
        tsv(stage/'trna_records_audit.tsv',list(trna_rows[0]),trna_rows)
        # Record metric-specific availability before testing, especially tRNA.
        counts=[]
        for fig in ['S23','S24','S25']:
            field=fig+'_group'
            for group in sorted(set(r[field] for r in metrics)-{'NA'}):
                sub=[r for r in metrics if r[field]==group]
                for trait in TRAITS:
                    vals=[r[trait] for r in sub if r[trait]!='NA']
                    counts.append(dict(figure=fig,group=group,trait=trait,n_genomes=len(sub),n_nonmissing=len(vals),n_missing=len(sub)-len(vals)))
        tsv(stage/'trait_availability_by_group.tsv',list(counts[0]),counts)
        mapping=[dict(figure=fig,group=group,n_genomes=sum(r[fig+'_group']==group for r in metrics),n_tRNA_nonmissing=sum(r[fig+'_group']==group and r['tRNA_pct']!='NA' for r in metrics)) for fig in ['S23','S24','S25'] for group in sorted(set(r[fig+'_group'] for r in metrics)-{'NA'})]
        tsv(stage/'cohort_counts_S23_S25.tsv',list(mapping[0]),mapping)
        note='''Reference: Zhu et al., Nature Microbiology (2026), doi:10.1038/s41564-026-02543-9, Figure 3a, Viral genomic characteristics analysis, Supplementary Table 4.
The authors' custom feature scripts were not released. These are explicit study-specific implementations of the reported traits; not the original code. No group results were used to select parameters.
Input: fixed 2,134 tree genomes with numeric CheckV 100%; original UHGV sequences and IDs are unchanged. Protein-dependent primary traits use final QC-passed Prodigal-gv calls (126,669 proteins). This choice is made prospectively; the source does not explicitly resolve all raw-vs-QC denominators. Raw Prodigal-gv metrics are preserved in a separate audit file, not used to select significant results.
Genome length: original DNA length (bp). GC: Bio.SeqUtils.gc_fraction(ambiguous='ignore')*100, numerically equivalent to Biopython 1.79 GC (G/C/S counted, all bases denominator).
Protein size: arithmetic mean of protein lengths in aa, terminal stop markers excluded. Protein density: retained proteins / genome kb. Coding density: union of 1-based inclusive genomic CDS intervals / genome length * 100; both strands; includes any annotated terminal stop codon in CDS coordinates. CDS overlap: fraction of adjacent CDS pairs sharing >=1 nucleotide, sorted by genomic coordinates (both strands); denominator n_CDS-1; no circular wrap. Supplementary Table 4 supports the denominator; adjacency and boundary details are this implementation. NA when n_CDS<2.
ARSC: pool standard amino acid residues across QC-passed proteins within each genome; count C/N/S side-chain atoms divided by the total number of standard residues; omit unknown residues from these denominators and report their counts. No rounding before statistical analysis.
 tRNA: sum inclusive genomic spans of all tRNAscan-SE reported records, including flagged pseudogenes and any intron spans; count pseudogene flags separately, no extra filters. No reported tRNA -> NA for tRNA length/percentage; tRNA_count=0. This missing-value convention follows Supplementary Table 4/Fig.3a. The publication does not specify its pseudogene or intron treatment; our inclusive-span policy is explicit. Nonmissing tRNA analysis is conditional on having a reported record, not a test of prevalence.
S23: displayed Adult Clade vs Other vOTUs. S24: full-tree Adult Clade vs Other vOTUs. S25: full-tree Infant Clade vs Adult Clade. Recovered by matching displayed-clade SHA256 signatures from the user's frozen Figure4.R to the full tree. No modification of Figure4/S21/S22 or their caches. All metrics are per genome; downstream Wilcoxon/BH and effect sizes are separate steps.
'''.lstrip()
        (stage/'README.txt').write_text(note+f'\nBiopython actual version: {BIO_VERSION}\nInput SHA256:\n'+'\n'.join(f'{sha(p)}  {p.relative_to(BASE.parent)}' for p in paths)+'\n',encoding='utf-8')
        outputs=[p for p in stage.iterdir() if p.is_file()]
        (stage/'outputs.sha256').write_text(''.join(f'{sha(p)}  {p.name}\n' for p in sorted(outputs)),encoding='utf-8')
        print('[5/5] Publish verified outputs to E drive',flush=True)
        require(not DEST.exists(),'Output exists'); stage.rename(DEST)
    except BaseException:
        print('FAILED: staged output retained at '+str(stage),flush=True); raise
    for r in mapping: print(f'{r["figure"]}: {r["group"]}; genomes={r["n_genomes"]}; tRNA nonmissing={r["n_tRNA_nonmissing"]}',flush=True)
    print('SUCCESS: '+str(DEST),flush=True)
    print('All 2134 genome IDs preserved; no WSL temporary copy created.',flush=True)

if __name__=='__main__': main()
