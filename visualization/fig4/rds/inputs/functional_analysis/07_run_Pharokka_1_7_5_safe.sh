#!/usr/bin/env bash
# PHROGs annotation of the frozen QC-passed Figure 4 proteins.
# Zhu et al. 2026, doi:10.1038/s41564-026-02543-9: Pharokka 1.7.5 / PyHMMER.
# Official protein-only CLI; no new gene prediction. Default E-value 1e-5.
# 2026-12-09: libmamba only; installation process address-space limit 24 GiB.
set -euo pipefail
BASE=/mnt/d/Virus/visualization/fig4/rds/inputs/functional_analysis
QUERY="$BASE/04_protein_QC_chimaera/proteins_QC_pass.faa"
DEST="$BASE/07_PHROGs_annotation"
CONDA="$HOME/miniforge3/bin/conda"
ENV="$HOME/miniforge3/envs/fig4_pharokka"
PY="$HOME/miniforge3/envs/fig4_checkv/bin/python"
DBSTORE="$BASE/databases/Pharokka_v1.4.0"
ARCHIVE="$DBSTORE/pharokka_v1.4.0_databases.tar.gz"
MD5=c21144209b993c06fae2dac906d73b96
URL=https://zenodo.org/records/8276347/files/pharokka_v1.4.0_databases.tar.gz
[[ -s "$QUERY" && -x "$CONDA" && -x "$PY" && ! -e "$DEST" ]]
[[ $(grep -c '^>' "$QUERY") -eq 126669 ]]
mkdir -p "$HOME/fig4_work" "$DBSTORE"
WORK=$(mktemp -d "$HOME/fig4_work/pharokka_XXXXXX")
trap 'echo "FAILED: working files retained at $WORK; original inputs unchanged." >&2' ERR
mkdir "$WORK/audit" "$WORK/database" "$WORK/tmp"
export TMPDIR="$WORK/tmp"
echo "WSL working directory: $WORK"
echo '[1/5] Install and validate Pharokka 1.7.5 in an independent Conda environment'
if [[ ! -x "$ENV/bin/pharokka_proteins.py" ]]; then
    # Use only libmamba; fail safely rather than fall back to classic.
    HELP=$(CONDA_NO_PLUGINS=false "$CONDA" create --help 2>&1)
    if ! grep -q 'libmamba' <<< "$HELP"; then
        echo 'ERROR: libmamba solver is not available. No classic fallback.' >&2
        exit 1
    fi
    echo 'Solver: libmamba; virtual-memory cap for installation: 24 GiB.'
    (
        ulimit -v 25165824
        export CONDA_NO_PLUGINS=false
        "$CONDA" create --solver libmamba --override-channels --strict-channel-priority -c conda-forge -c bioconda -p "$ENV" 'python=3.10' 'pharokka=1.7.5' 'pyhmmer>=0.11,<0.12' 'pandas<3' 'mmseqs2=13.45111' -y
    ) 2>&1 | tee "$WORK/audit/install.log"
fi
"$CONDA" list -p "$ENV" --json > "$WORK/audit/conda_packages.json"
"$PY" - "$WORK/audit/conda_packages.json" <<'PY'
import json,sys
p={x['name']:x['version'] for x in json.load(open(sys.argv[1]))}
assert p.get('pharokka')=='1.7.5',p.get('pharokka')
assert p.get('pyhmmer','').startswith('0.11.'),p.get('pyhmmer')
assert p.get('mmseqs2','').startswith('13.45111'),p.get('mmseqs2')
print('PASS: Pharokka',p['pharokka'],'PyHMMER',p['pyhmmer'],'MMseqs2',p['mmseqs2'])
PY
"$CONDA" list -p "$ENV" --explicit > "$WORK/audit/conda_explicit.txt"
"$CONDA" run -p "$ENV" --no-capture-output pharokka_proteins.py --help > "$WORK/audit/pharokka_help.txt"
grep -q -- '--hmm_only' "$WORK/audit/pharokka_help.txt"
echo '[2/5] Download and verify the versioned Pharokka v1.4.0 database'
if [[ ! -e "$ARCHIVE" ]]; then
    curl -fL --retry 5 --retry-delay 3 -C - -o "$ARCHIVE.part" "$URL"
    printf '%s  %s\n' "$MD5" "$ARCHIVE.part" | md5sum -c -
    mv -- "$ARCHIVE.part" "$ARCHIVE"
fi
printf '%s  %s\n' "$MD5" "$ARCHIVE" | md5sum -c -
printf '%s  %s\n' "$MD5" "$(basename "$ARCHIVE")" > "$WORK/audit/database.md5"
printf '%s\n' "$URL" > "$WORK/audit/database_source.txt"
sha256sum "$ARCHIVE" > "$WORK/audit/database.sha256"
tar -xzf "$ARCHIVE" -C "$WORK/database"
mapfile -t HMM < <(find "$WORK/database" -type f -name all_phrogs.h3m)
[[ ${#HMM[@]} -eq 1 ]]
DB=$(dirname "${HMM[0]}")
[[ -s "$DB/phrog_annot_v4.tsv" ]]
"$CONDA" run -p "$ENV" --no-capture-output python -c 'import sys; from pyhmmer.plan7 import HMMFile; f=HMMFile(sys.argv[1]); n=sum(1 for h in f); f.close(); assert n==38880,n; print("PASS:",n,"PHROG HMMs")' "${HMM[0]}"
cp "$DB/phrog_annot_v4.tsv" "$WORK/audit/phrog_annot_v4.tsv"
sha256sum "${HMM[0]}" "$DB/phrog_annot_v4.tsv" > "$WORK/audit/phrog_files.sha256"
echo '[3/5] Prepare the frozen 126669 protein sequences'
# Simplify FASTA headers to the exact existing first-token ID. Remove terminal
# translation-stop symbols only (not amino acid residues). No other changes.
"$PY" - "$QUERY" "$WORK/query.faa" "$WORK/audit/query_preparation.txt" <<'PY'
import sys,hashlib
from Bio import SeqIO
src,out,audit=sys.argv[1:]
seen=set(); stops=0; aa=0
with open(out,'w',encoding='ascii') as f:
    for r in SeqIO.parse(src,'fasta'):
        assert r.id not in seen,r.id
        seen.add(r.id)
        s=str(r.seq)
        if s.endswith('*'): s=s[:-1];stops+=1
        assert s and '*' not in s,('internal stop',r.id)
        aa+=len(s)
        f.write('>'+r.id+'\n')
        for k in range(0,len(s),80):f.write(s[k:k+80]+'\n')
assert len(seen)==126669,len(seen)
with open(audit,'w') as f:
    f.write(f'126669 unique protein IDs; {aa} amino acid symbols; {stops} terminal stop symbols removed. Only first-token IDs retained in headers. Original FASTA unchanged.\n')
print(f'PASS: {len(seen)} protein IDs; {stops} terminal stop symbols removed.')
PY
sha256sum "$QUERY" > "$WORK/audit/original_input.sha256"
sha256sum "$WORK/query.faa" > "$WORK/audit/annotation_input.sha256"
echo '[4/5] Run the official Pharokka protein-only PyHMMER annotation'
cd "$WORK"
CMD=(pharokka_proteins.py -i "$WORK/query.faa" -d "$DB" -o "$WORK/result" -p pharokka_proteins -t 20 --hmm_only -e 1e-5)
printf '%q ' "${CMD[@]}" > audit/command.txt; printf '\n' >> audit/command.txt
"$CONDA" run -p "$ENV" --no-capture-output "${CMD[@]}" 2>&1 | tee audit/pharokka_run.log
echo '[5/5] Validate complete protein annotations, publish to E drive and clean'
"$PY" - query.faa result/pharokka_proteins_summary_output.tsv result/pharokka_proteins_full_merged_output.tsv audit/category_counts.tsv <<'PY'
import csv,sys
from collections import Counter
from Bio import SeqIO
expected={r.id:len(r.seq) for r in SeqIO.parse(sys.argv[1],'fasta')}
assert len(expected)==126669
for file in sys.argv[2:4]:
    with open(file,newline='',encoding='utf-8-sig') as f:
        rd=csv.DictReader(f,delimiter='\t'); assert {'ID','length','phrog','annot','category'}<=set(rd.fieldnames or []),rd.fieldnames
        rows=list(rd)
    obs={r['ID']:int(r['length']) for r in rows}
    assert len(rows)==len(obs)==126669 and obs==expected,('ID/length mismatch',file)
    if file==sys.argv[2]:
        counts=Counter(r['category'] for r in rows)
        with open(sys.argv[4],'w',newline='',encoding='utf-8') as f:
            w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['category','protein_count']);w.writerows(sorted(counts.items()))
        print('PASS: all 126669 proteins represented in the annotation summary.')
        for c,n in sorted(counts.items()):print(f'{c}: {n}')
PY
cat > audit/README.txt <<'EOF'
Zhu et al., Nature Microbiology (2026), doi:10.1038/s41564-026-02543-9, Functional annotation and structural analysis: Pharokka 1.7.5 against PHROGs using PyHMMER.
We use the official Pharokka v1.7.5 protein-only CLI, --hmm_only, 20 threads, software default E-value 1e-5. The historical compatible official database is Pharokka v1.4.0 (Zenodo 8276347, 38,880 PHROGs), verified against its published archive MD5. The source study does not report the exact PHROGs snapshot, PyHMMER version or CLI arguments. The local dependency versions are recorded; PyHMMER 0.11.x, Python 3.10 and pandas <3 are compatibility constraints, not claimed as the source-study environment.
Original QC protein sequences and IDs remain untouched. For the annotation input, retain first-token IDs and remove only terminal translation-stop symbols; the exact annotation FASTA is archived. This stage contains sequence-based annotation only, not Phold structural supplementation. Unassigned proteins remain present and are not filtered. Genome-level category prevalence will be computed separately using the frozen cohort. No S23–S25 plot has been produced by this stage.
EOF
cp query.faa result/annotation_input.faa
cp -r audit result/provenance
STAGE=$(mktemp -d "$BASE/.pharokka_publish_XXXXXX")
cp -r result/. "$STAGE/"
diff -qr result "$STAGE"
[[ ! -e "$DEST" ]]
mv -T "$STAGE" "$DEST"
cd "$HOME"
rm -rf -- "$WORK"
echo "SUCCESS: $DEST"
echo 'SUCCESS: verified outputs saved; WSL temporary copies removed; original inputs and environment preserved.'
df -h "$HOME" /mnt/c /mnt/d
