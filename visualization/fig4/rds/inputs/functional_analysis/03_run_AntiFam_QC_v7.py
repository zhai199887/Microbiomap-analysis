#!/usr/bin/env python3
"""AntiFam screening of the frozen Figure 4 cohort; all source files retained."""
import csv
import hashlib
from urllib.parse import urljoin, urlparse
from html.parser import HTMLParser
import re
import shutil
import subprocess
import tarfile
import tempfile
from collections import Counter
from pathlib import Path

BASE = Path(__file__).resolve().parent
PRE = BASE / '02_protein_QC_partial'
FAA = PRE / 'proteins_partial00.faa'
COORD = PRE / 'retained_protein_coordinates.tsv'
GENOMES = BASE / '01_complete_2134' / 'genome_ids_2134.txt'
DEST = BASE / '03_protein_QC_AntiFam'
DB = BASE / 'databases' / 'AntiFam_v7.0'
# Only version-specific archives; never use the mutable current URL.
ROOTS = (
    'https://ftp.ebi.ac.uk/pub/databases/Pfam/AntiFam/',
    'https://ftp.funet.fi/pub/sci/molbio/mirrors/ftp.sanger.ac.uk/pub/databases/Pfam/AntiFam/',
    'https://boileri.nic.funet.fi/pub/sci/molbio/mirrors/ftp.sanger.ac.uk/pub/databases/Pfam/AntiFam/',
)
N = 139256


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda: f.read(1024*1024), b''):
            h.update(b)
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
                seq.append(line)
        if header is not None:
            yield header, seq


def verify_hmm(path):
    models = [b for b in path.read_text(encoding='ascii').split('//') if b.strip()]
    names, accs = set(), set()
    for model in models:
        require(model.lstrip().startswith('HMMER3/'), 'Invalid HMM record')
        name = re.search(r'^NAME\s+(\S+)', model, re.M)
        acc = re.search(r'^ACC\s+(\S+)', model, re.M)
        ga = re.search(r'^GA\s+\S+\s+\S+', model, re.M)
        require(name and acc and ga, 'Missing HMM name, accession or GA cutoff')
        require(name[1] not in names and acc[1] not in accs, 'Duplicate HMM')
        names.add(name[1]); accs.add(acc[1])
    require(len(models) == 263, f'Expected 263 models for v7.0; found {len(models)}. Stop, do not substitute database version.')
    return names


def write_tsv(path, header, rows):
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n'); w.writerow(header); w.writerows(rows)


def publish(src, dest):
    require(not dest.exists(), f'Refusing to overwrite {dest}')
    dest.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix='.' + dest.name + '_', dir=dest.parent))
    for p in sorted(src.rglob('*')):
        if p.is_file():
            q = stage / p.relative_to(src); q.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(p, q)
            require(sha(p) == sha(q), f'Copy hash mismatch: {q}')
    require(not dest.exists(), f'Destination unexpectedly exists: {dest}')
    stage.rename(dest)



class LinkParser(HTMLParser):
    def __init__(self):
        super().__init__(); self.links = []
    def handle_starttag(self, tag, attrs):
        if tag == 'a':
            href = dict(attrs).get('href')
            if href: self.links.append(href)


def version_specific(url):
    p = urlparse(url)
    return (p.scheme == 'https' and p.hostname in {urlparse(x).hostname for x in ROOTS}
            and '/antifam/' in p.path.lower()
            and 'current/' not in p.path.lower()
            and re.search(r'(?<![0-9])7\.0(?![0-9])', p.path) is not None
            and p.path.lower().endswith(('.tar.gz', '.tgz')))


def fetch_v7(archive, d):
    # The archived filenames have not been independently fetched in the authoring environment.
    # Check the real directory listings on the user's machine and try explicit release names.
    attempted = set()
    audit = d / 'download_attempts.txt'
    probe = d / 'candidate.tar.gz'
    def attempt(url):
        if url in attempted or not version_specific(url): return None
        attempted.add(url)
        print('Trying historical archive: ' + url, flush=True)
        try:
            if probe.exists(): probe.unlink()
            r = subprocess.run(['curl','-fLsS','--connect-timeout','10','--max-time','90','--max-filesize','41943040','-o',str(probe),'-w','%{url_effective}',url],check=True,capture_output=True,text=True)
            effective = r.stdout.strip()
            require(version_specific(effective), 'Redirect did not retain explicit v7.0 provenance')
            with tarfile.open(probe,'r:gz') as tf:
                m = [m for m in tf.getmembers() if m.isfile() and Path(m.name).name == 'AntiFam.hmm']
                require(len(m)==1 and m[0].size <= 50*1024*1024, 'Missing or invalid AntiFam.hmm member')
                obj = tf.extractfile(m[0]); require(obj is not None, 'Unreadable HMM member')
                test = d/'candidate.hmm'; test.write_bytes(obj.read())
                verify_hmm(test)
                test.unlink()
            probe.rename(archive)
            with audit.open('a') as f: f.write(f'ACCEPTED {url} -> {effective}\n')
            return effective
        except (OSError, RuntimeError, ValueError, tarfile.TarError, subprocess.SubprocessError) as e:
            with audit.open('a') as f: f.write(f'REJECTED {url}: {e}\n')
            print('Not usable: ' + str(e), flush=True)
            return None
    for root in ROOTS:
        # Prioritise release-specific links actually advertised by the repository.
        dirs = [root]
        candidates = []
        for directory in dirs:
            try:
                result = subprocess.run(['curl','-fLsS','--connect-timeout','8','--max-time','20',directory],check=True,capture_output=True,text=True)
                parser = LinkParser(); parser.feed(result.stdout)
                for href in parser.links:
                    u = urljoin(directory,href)
                    if version_specific(u): candidates.append(u)
                    elif (len(dirs)<4 and u.startswith(root) and u.endswith('/') and re.search(r'(?<![0-9])7\.0(?![0-9])',urlparse(u).path) and u not in dirs): dirs.append(u)
            except (subprocess.SubprocessError, OSError, ValueError) as e:
                with audit.open('a') as f: f.write(f'LISTING unavailable {directory}: {e}\n')
        candidates.extend(urljoin(root,n) for n in ('Antifam_7.0.tar.gz','AntiFam_7.0.tar.gz','7.0/Antifam.tar.gz','7.0/AntiFam.tar.gz'))
        for u in candidates:
            source = attempt(u)
            if source: return source
    raise RuntimeError('No accessible version-specific AntiFam 7.0 archive passed verification. See download_attempts.txt. No v8.0 substitution or protein filtering performed.')


def main():
    require(not DEST.exists(), f'Output already exists: {DEST}')
    genomes = GENOMES.read_text().splitlines()
    require(len(genomes) == len(set(genomes)) == 2134, 'Unexpected genome count')
    require(hashlib.sha256(('\n'.join(sorted(genomes))+'\n').encode()).hexdigest() == '2cee7c0c0aef3b7c1c17ce94874f25975a1e9533fe350a4e328201a647daff07', 'Frozen genome ID hash mismatch')
    root = Path.home() / 'fig4_work'; root.mkdir(exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix='antifam_', dir=root))
    print(f'WSL working directory: {work}', flush=True)
    try:
        print('[1/4] Prepare and verify AntiFam database', flush=True)
        d = work / 'database'; d.mkdir()
        archive = d / 'Antifam.tar.gz'; hmm = d / 'AntiFam.hmm'
        if DB.exists():
            # Reuse only the archived source and verified model from this workflow.
            require((DB/'Antifam.tar.gz').is_file() and (DB/'AntiFam.hmm').is_file() and (DB/'README.txt').is_file(), f'Unrecognized database folder: {DB}')
            shutil.copy2(DB/'Antifam.tar.gz', archive)
            shutil.copy2(DB/'AntiFam.hmm', hmm)
            note=(DB/'README.txt').read_text()
            sources=re.findall(r'^Source: (.+)$',note,re.M)
            require(len(sources)==1 and version_specific(sources[0]),'Saved database lacks version-specific v7.0 source; do not reuse')
            source=sources[0]
            require(f'Archive SHA256: {sha(archive)}' in note, 'Saved archive checksum mismatch')
            require(f'HMM SHA256: {sha(hmm)}' in (DB/'README.txt').read_text(), 'Saved HMM checksum mismatch')
        else:
            source = fetch_v7(archive, d)
        with tarfile.open(archive, 'r:gz') as tf:
            candidates = [m for m in tf.getmembers() if m.isfile() and Path(m.name).name == 'AntiFam.hmm']
            require(len(candidates)==1, f'Expected exactly one AntiFam.hmm; found {len(candidates)}')
            member = tf.extractfile(candidates[0]); require(member is not None, 'Cannot read HMM member')
            payload = member.read()
            if hmm.exists(): require(hmm.read_bytes()==payload, 'Archive/HMM mismatch')
            else: hmm.write_bytes(payload)
            (d/'archive_members.txt').write_text('\n'.join(m.name for m in tf.getmembers())+'\n')
            # Save any small, human-readable release notes if supplied by the source.
            for i,m in enumerate(tf.getmembers()):
                if m.isfile() and m.size < 1000000 and re.search(r'readme|release|version', Path(m.name).name, re.I):
                    obj=tf.extractfile(m)
                    if obj is not None: (d/f'source_note_{i}.txt').write_bytes(obj.read())
        names = verify_hmm(hmm)
        version = subprocess.run(['hmmsearch','-h'],capture_output=True,text=True,check=True).stdout.splitlines()[:5]
        version_text='\n'.join(version)
        require('3.3.2' in version_text, 'Expected installed HMMER 3.3.2')
        (d/'README.txt').write_text(f'Source: {source}\nInterPro documentation: https://interpro-documentation.readthedocs.io/en/latest/antifam.html\nHistorical release: 7.0, 263 models. Accepted only from a version-specific historical archive URL with 263 unique models and GA cutoffs; the SHA256 is computed locally, not an independently published checksum.\nArchive SHA256: {sha(archive)}\nHMM SHA256: {sha(hmm)}\n',encoding='utf-8')
        if not DB.exists(): publish(d, DB)
        print('PASS: 263 unique HMM models with GA thresholds', flush=True)
        print('[2/4] Run HMMER on native WSL filesystem', flush=True)
        inp=work/'proteins_partial00.faa'; shutil.copy2(FAA,inp)
        require(sha(inp)==sha(FAA), 'Input FASTA copy mismatch')
        output=work/'result'; output.mkdir()
        command=['hmmsearch','--cut_ga','--noali','--cpu','20','--tblout',str(output/'antifam_hits.tbl'),'-o',str(output/'hmmsearch_report.txt'),str(hmm),str(inp)]
        (output/'command.txt').write_text(' '.join(command)+'\n'+version_text+'\n',encoding='utf-8')
        subprocess.run(['hmmpress',str(hmm)],check=True,cwd=work)
        subprocess.run(command,check=True,cwd=work)
        print('[3/4] Filter unique hit proteins and verify all input IDs', flush=True)
        with COORD.open(newline='',encoding='utf-8-sig') as f:
            reader=csv.DictReader(f,delimiter='\t'); fields=reader.fieldnames; require(fields is not None,'Missing coordinate columns')
            rows={}
            for r in reader:
                require(r['protein_id'] not in rows,'Duplicate coordinate protein ID'); rows[r['protein_id']]=r
        require(len(rows)==N and all(r['partial']=='00' for r in rows.values()), 'Unexpected partial=00 coordinate table')
        require(set(r['genome_id'] for r in rows.values()) <= set(genomes), 'Unexpected genome IDs')
        hits={}
        table=output/'antifam_hits.tbl'
        lines=table.read_text().splitlines()
        require(any(l.strip()=='# [ok]' for l in lines), 'HMMER table missing successful completion marker')
        for line in lines:
            if not line.strip() or line.startswith('#'): continue
            a=line.split(); require(len(a)>=18,'Malformed HMMER table row')
            pid,model=a[0],a[2]
            require(pid in rows and model in names,f'Unknown HMM hit: {pid} {model}')
            hits.setdefault(pid,set()).add(model)
        counts={g:Counter() for g in genomes}; seen=set()
        with (output/'proteins_AntiFam_pass.faa').open('w',encoding='ascii',newline='\n') as keep, \
             (output/'retained_protein_coordinates.tsv').open('w',encoding='utf-8',newline='') as f1, \
             (output/'excluded_AntiFam_proteins.tsv').open('w',encoding='utf-8',newline='') as f2:
            w1=csv.DictWriter(f1,fieldnames=fields,delimiter='\t',lineterminator='\n'); w1.writeheader()
            w2=csv.DictWriter(f2,fieldnames=fields+['antifam_models','exclusion_reason'],delimiter='\t',lineterminator='\n'); w2.writeheader()
            for header,seq in fasta(inp):
                pid=header[1:].split()[0]
                require(pid in rows and pid not in seen,f'Unknown or duplicate protein: {pid}'); seen.add(pid)
                row=rows[pid]; require(len(''.join(seq).rstrip('*'))==int(row['protein_length_aa']),f'Length mismatch: {pid}')
                c=counts[row['genome_id']]; c['input']+=1
                if pid in hits:
                    c['excluded']+=1; w2.writerow({**row,'antifam_models':';'.join(sorted(hits[pid])),'exclusion_reason':'AntiFam_GA_hit'})
                else:
                    c['retained']+=1; w1.writerow(row); keep.write(header+'\n'+'\n'.join(seq)+'\n')
        require(seen==set(rows) and len(seen)==N,'Input FASTA/coordinates mismatch')
        excluded=len(hits); retained=N-excluded
        require(sum(c['retained'] for c in counts.values())==retained and sum(c['excluded'] for c in counts.values())==excluded,'QC counts mismatch')
        write_tsv(output/'antifam_QC_summary.tsv',['input_proteins','excluded_unique_proteins','retained_proteins','excluded_pct','genomes'],[(N,excluded,retained,100*excluded/N,2134)])
        write_tsv(output/'per_genome_AntiFam_QC.tsv',['genome_id','input_count','excluded_count','retained_count'],[(g,counts[g]['input'],counts[g]['excluded'],counts[g]['retained']) for g in sorted(genomes)])
        (output/'README.txt').write_text('AntiFam QC following the described Zhu et al. method, using the official InterPro recommended GA cutoff (the article does not supply an exact command).\nThis step uses the audited partial=00 predictions from CheckV/Prodigal-gv, not an independently reconstructed unpublished gene-calling pipeline.\nA protein is excluded if it has at least one reported GA-passing hit; each protein is counted once. All 2,134 genome IDs remain in the cohort.\n'+(d/'README.txt').read_text()+f'Input FASTA SHA256: {sha(FAA)}\nInput coordinates SHA256: {sha(COORD)}\nOutput FASTA SHA256: {sha(output/"proteins_AntiFam_pass.faa")}\n',encoding='utf-8')
        print(f'PASS: {N} input; {excluded} excluded; {retained} retained',flush=True)
        print('[4/4] Copy verified output to E drive and clean WSL working copy',flush=True)
        publish(output, DEST)
        shutil.rmtree(work)
        print(f'SUCCESS: {DEST}',flush=True)
        print('All original inputs preserved; temporary WSL copy removed.',flush=True)
    except BaseException:
        print(f'FAILED: work retained at {work}; no input was deleted.',flush=True)
        raise

if __name__=='__main__': main()
