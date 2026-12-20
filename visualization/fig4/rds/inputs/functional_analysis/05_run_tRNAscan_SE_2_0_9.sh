#!/usr/bin/env bash
# Predict tRNA genes in the frozen Figure 4 complete-genome cohort.
# Zhu et al. (2026) report tRNAscan-SE 2.0.9 but do not publish the invocation.
# General model (-G), default score/pseudogene settings, 20 threads: study-specific choices.
set -euo pipefail
BASE=/mnt/d/Virus/visualization/fig4/rds/inputs/functional_analysis
INPUT="$BASE/01_complete_2134/UHGV_2134_complete_genomes.fna"
IDS="$BASE/01_complete_2134/genome_ids_2134.txt"
DEST="$BASE/05_tRNA_prediction"
CONDA="$HOME/miniforge3/bin/conda"
PY="$HOME/miniforge3/envs/fig4_checkv/bin/python"
ENV="$HOME/miniforge3/envs/fig4_trnascan"
[[ -s "$INPUT" && -s "$IDS" && -x "$CONDA" && -x "$PY" && ! -e "$DEST" ]]
mkdir -p "$HOME/fig4_work"
WORK=$(mktemp -d "$HOME/fig4_work/trnascan_XXXXXX")
trap 'echo "FAILED: working files retained at $WORK; original inputs untouched." >&2' ERR
mkdir "$WORK/result" "$WORK/tmp"
export TMPDIR="$WORK/tmp"
echo "WSL working directory: $WORK"
echo '[1/4] Install and verify tRNAscan-SE 2.0.9 in a separate environment'
if [[ ! -x "$ENV/bin/tRNAscan-SE" ]]; then
    "$CONDA" --no-plugins create --solver classic --override-channels --strict-channel-priority -c conda-forge -c bioconda -p "$ENV" 'trnascan-se=2.0.9' -y 2>&1 | tee "$WORK/result/install.log"
fi
"$CONDA" list -p "$ENV" --json > "$WORK/result/conda_packages.json"
"$PY" - "$WORK/result/conda_packages.json" <<'PY'
import json,sys
p=[x for x in json.load(open(sys.argv[1])) if x['name']=='trnascan-se']
assert len(p)==1 and p[0]['version']=='2.0.9',p
print('PASS: tRNAscan-SE 2.0.9')
PY
"$CONDA" list -p "$ENV" --explicit > "$WORK/result/conda_explicit.txt"
echo '[2/4] Validate and copy 2134 viral genomes'
cp "$INPUT" "$WORK/input.fna"
cmp "$INPUT" "$WORK/input.fna"
"$PY" - "$WORK/input.fna" "$IDS" <<'PY'
import hashlib,sys
ids=open(sys.argv[2],encoding='utf-8-sig').read().splitlines()
assert len(ids)==len(set(ids))==2134
assert hashlib.sha256(('\n'.join(sorted(ids))+'\n').encode()).hexdigest()=='2cee7c0c0aef3b7c1c17ce94874f25975a1e9533fe350a4e328201a647daff07'
n=0; observed=[]; bp=0
for line in open(sys.argv[1],encoding='ascii'):
    if line.startswith('>'):
        observed.append(line[1:].split()[0]);n+=1
    else: bp+=len(line.strip())
assert n==len(set(observed))==2134 and set(observed)==set(ids) and bp==99615689,(n,bp)
print(f'PASS: {n} genomes; {bp} bp')
PY
sha256sum "$WORK/input.fna" | awk '{print $1 "  UHGV_2134_complete_genomes.fna"}' > "$WORK/result/input.sha256"
echo '[3/4] Predict tRNAs on the native WSL filesystem'
cd "$WORK"
CMD=(tRNAscan-SE -G --thread 20 -d -o result/trnascan_results.tsv -f result/trnascan_structures.txt -m result/trnascan_statistics.txt input.fna)
printf '%q ' "${CMD[@]}" > result/command.txt
printf '\n' >> result/command.txt
"$CONDA" run -p "$ENV" --no-capture-output "${CMD[@]}" 2>&1 | tee result/trnascan_run.log
# Retain the native report, including any predictions marked pseudogene. Do not
# silently reinterpret absent predictions or apply further biological filtering.
echo '[4/4] Validate reported sequence IDs and coordinates, publish and clean'
test -s result/trnascan_results.tsv
test -s result/trnascan_statistics.txt
"$PY" - input.fna result/trnascan_results.tsv <<'PY'
import sys
lengths={}; key=None
for line in open(sys.argv[1],encoding='ascii'):
    if line.startswith('>'):
        key=line[1:].split()[0]; lengths[key]=0
    else: lengths[key]+=len(line.strip())
seen=set(); genomes=set(); count=0
for line in open(sys.argv[2],encoding='utf-8'):
    a=line.split()
    if not a or a[0] in ('Sequence','Name') or set(a[0])=={'-'}: continue
    if len(a)<9 or a[0] not in lengths:
        raise ValueError('Unexpected tRNAscan row: '+line)
    key=a[0]; i,b,e=map(int,a[1:4]); assert 1<=min(b,e)<=max(b,e)<=lengths[key]
    assert (key,i) not in seen; seen.add((key,i)); genomes.add(key); count+=1
print(f'PASS: {count} reported tRNA records in {len(genomes)} genomes (including any pseudogene flags); {len(lengths)-len(genomes)} genomes without a reported record.')
PY
cat > result/README.txt <<'EOF'
Input: frozen 2134 UHGV tree genomes with CheckV numerical completeness 100%.
Reference: Zhu et al., Nature Microbiology (2026), doi:10.1038/s41564-026-02543-9, Viral genomic characteristics analysis.
The article reports tRNAscan-SE v2.0.9; exact search mode, pseudogene policy and commands were not supplied. This run uses -G (general tRNA model), default score and pseudogene detection settings, and 20 threads. The raw report retains all reported records; no additional filtering is done here. Genomes with no predicted tRNA remain in the frozen cohort. Downstream tRNA proportion and pseudogene handling will be separately documented.
All original DNA and protein QC files remain unchanged. Environment is kept for reproducibility; native WSL working data are removed only after verified copying to E drive.
EOF
STAGE=$(mktemp -d "$BASE/.trnascan_publish_XXXXXX")
cp -r result/. "$STAGE/"
diff -qr result "$STAGE"
[[ ! -e "$DEST" ]]
mv -T "$STAGE" "$DEST"
cd "$HOME"
rm -rf -- "$WORK"
echo "SUCCESS: $DEST"
echo 'SUCCESS: WSL temporary working files removed; software environment preserved.'
df -h "$HOME" /mnt/c /mnt/d
