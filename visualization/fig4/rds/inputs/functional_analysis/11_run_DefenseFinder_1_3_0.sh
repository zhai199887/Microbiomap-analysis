#!/usr/bin/env bash
# Zhu et al. Nature Microbiology 2026, DOI 10.1038/s41564-026-02543-9.
# Independent descriptive scan of the frozen complete-genome cohort using
# official DefenseFinder 1.3.0 -A. Do not alter the existing Phold GPU task.
# Model 1.3.0 is the historical compatible release; paper did not specify model version.
set -euo pipefail
source "$HOME/miniforge3/etc/profile.d/conda.sh"
BASE="/mnt/d/Virus/visualization/fig4/rds/inputs/functional_analysis"
SRC="$BASE/01_complete_2134/UHGV_2134_complete_genomes.fna"
MEM="$BASE/06_genomic_traits/group_membership_2134.tsv"
ARCH="$BASE/databases/DefenseFinder_models_1.3.0"
DEST="$BASE/11_DefenseFinder_1_3_0"
ENV="$HOME/miniforge3/envs/fig4_defensefinder"
URL="https://github.com/mdmparis/defense-finder-models/releases/download/1.3.0/defense-finder-models-v1.3.0.tar.gz"
PKG="defense-finder-models-v1.3.0.tar.gz"
WORKROOT="$HOME/fig4_work"
mkdir -p "$ARCH" "$WORKROOT"
test -s "$SRC"; test -s "$MEM"
if [[ -s "$DEST/completed_scan.json" ]]; then
  echo "Verified run already exists; do not overwrite: $DEST"; exit 0
fi
test ! -e "$DEST"
# No concurrency with another DefenseFinder run; Phold may remain active.
exec 9>"$WORKROOT/defensefinder_run.lock"
flock -n 9 || { echo 'DefenseFinder already running.' >&2; exit 1; }
WORK=$(mktemp -d "$WORKROOT/defensefinder_XXXXXX")
trap 'rc=$?; if ((rc!=0)); then echo "FAILED: diagnostic files retained at $WORK" >&2; fi' EXIT
mkdir -p "$WORK/audit" "$WORK/models"
echo "WSL work: $WORK"
echo '[1/4] Prepare isolated software environment'
# Reuse existing environment only when its versions pass the validation below.
if [[ ! -x "$ENV/bin/defense-finder" ]]; then
  (ulimit -v 12582912; conda create --solver libmamba --override-channels \
      -c conda-forge -c bioconda --strict-channel-priority -n fig4_defensefinder \
      python=3.10 defense-finder=1.3.0 macsyfinder=2.1.1 hmmer=3.3.2 pyhmmer=0.10.14 'numpy<2' 'pandas<2' aria2 -y) \
      2>&1 | tee "$WORK/audit/install.log"
fi
conda activate fig4_defensefinder
defense-finder version | tee "$WORK/audit/software_version.txt"
grep -Eq '(^|[^0-9])1\.3\.0([^0-9]|$)' "$WORK/audit/software_version.txt"
python - <<'PY'
from importlib.metadata import version
assert version('mdmparis-defense-finder')=='1.3.0'
assert version('macsyfinder')=='2.1.1'
PY
conda list --explicit > "$WORK/audit/conda_explicit.txt"
echo '[2/4] Download fixed historical model release (aria2, 16 connections)'
# Official release asset size was checked in GitHub metadata; no publisher SHA256
# available. Record a local SHA256 and keep the source archive; never call update.
if [[ ! -s "$ARCH/$PKG" || -e "$ARCH/$PKG.aria2" || $(stat -c %s "$ARCH/$PKG") != 33005829 ]]; then
  aria2c -x 16 -s 16 -k 1M -c --auto-file-renaming=false --dir="$ARCH" --out="$PKG" "$URL"
fi
[[ ! -e "$ARCH/$PKG.aria2" ]]
[[ $(stat -c %s "$ARCH/$PKG") == 33005829 ]]
(cd "$ARCH"; sha256sum "$PKG") | tee "$WORK/audit/model_sha256.txt"
printf '%s\n' "$URL" > "$WORK/audit/model_source.txt"
# Extract the original historical model package directly.
# Avoid the macsydata archive extraction error.
mkdir -p "$WORK/models"

tar -xzf "$ARCH/$PKG" -C "$WORK/models"

test -d "$WORK/models/defense-finder-models/definitions"
test -d "$WORK/models/defense-finder-models/profiles"

printf '%s\n' "Original DefenseFinder 1.3.0 models extracted successfully." | tee "$WORK/audit/models_install.log"
# Verify the installed model metadata before running; avoid using latest models.
python - "$WORK/models" <<'PY'
import sys,yaml
from pathlib import Path
p=Path(sys.argv[1]); files=list(p.glob('**/metadata.yml'))
assert files, 'Model metadata not found'
matching=[]
for f in files:
    d=yaml.safe_load(f.read_text())
    if isinstance(d,dict) and str(d.get('vers'))=='1.3.0': matching.append(f)
assert matching, 'No installed model metadata version 1.3.0'
assert any(x.is_dir() for x in p.glob('**/ADF')), 'AntiDefenseFinder model directory missing'
print('PASS: historical model version metadata and ADF directory present')
PY

echo '[3/4] Run the original DefenseFinder -A on the frozen genome DNA'
cp "$SRC" "$WORK/UHGV_2134_complete_genomes.fna"
cp "$MEM" "$WORK/group_membership_2134.tsv"
python - "$WORK" <<'PY'
from pathlib import Path
import csv,sys
p=Path(sys.argv[1]); ids=[s[1:].split()[0] for s in (p/'UHGV_2134_complete_genomes.fna').open() if s.startswith('>')]
with (p/'group_membership_2134.tsv').open() as f: mem=[r['genome_id'] for r in csv.DictReader(f,delimiter='\t')]
assert len(ids)==len(set(ids))==len(mem)==len(set(mem))==2134 and set(ids)==set(mem)
print('PASS: 2134 frozen genomes')
PY
cd "$WORK"
# Six CPU workers only while the independent GPU prediction is running.
# The native nucleotide input routine performs its own CDS annotation and
# assigns gembase grouping. This scan does not use/remove the QC protein set.
CMD=(defense-finder run UHGV_2134_complete_genomes.fna -A --models-dir "$WORK/models" -w 6 --preserve-raw -o "$WORK/result")
printf '%q ' "${CMD[@]}" > audit/command.txt; printf '\n' >> audit/command.txt
"${CMD[@]}" 2>&1 | tee audit/run.log

echo '[4/4] Validate complete scan and publish to E drive'
python - "$WORK" <<'PY'
from pathlib import Path
import csv,hashlib,json,sys,re
p=Path(sys.argv[1]); stem='UHGV_2134_complete_genomes'; src=p/(stem+'.fna'); out=p/'result'
ids=[s[1:].split()[0] for s in src.open() if s.startswith('>')]; allowed=set(ids)
log=(p/'audit/run.log').read_text(errors='replace')
assert re.search(r'Prodigal annotated 2134 replicons',log), 'Cannot confirm 2134 genomes were passed to annotation'
assert 'Analysis done.' in log, 'Missing completion message'
files={k:out/(stem+'_defense_finder_'+k+'.tsv') for k in ('systems','genes','hmmer')}
for f in files.values(): assert f.is_file() and f.stat().st_size>0, f
with files['systems'].open() as f:
    reader=csv.DictReader(f,delimiter='\t'); assert {'sys_id','type','subtype','sys_beg','sys_end','protein_in_syst','genes_count'}<=set(reader.fieldnames or [])
    rows=list(reader)
assert len({r['sys_id'] for r in rows})==len(rows)
for r in rows:
    genes=r['protein_in_syst'].split(','); gs={x.rsplit('_',1)[0] for x in genes}
    assert len(gs)==1 and gs<=allowed and len(genes)==int(r['genes_count'])
    assert r['sys_beg'] in genes and r['sys_end'] in genes
sha=lambda f: hashlib.sha256(f.read_bytes()).hexdigest()
m=dict(status='complete',n_genomes=len(ids),genome_ids=ids,defense_finder_version='1.3.0',model_version='1.3.0',genome_sha256=sha(src),systems_sha256=sha(files['systems']),system_records=len(rows),method='official -A on genome DNA; software-native gene calling; six workers; defaults')
(out/'completed_scan.json').write_text(json.dumps(m,indent=2)+'\n',encoding='utf-8')
print('PASS:',len(ids),'genomes;',len(rows),'system records')
PY
cp -r audit result/provenance
STAGE=$(mktemp -d "$BASE/.defensefinder_publish_XXXXXX")
cp -r result/. "$STAGE/"
diff -qr result "$STAGE"
[[ ! -e "$DEST" ]]; mv -T "$STAGE" "$DEST"
cd "$HOME"; rm -rf -- "$WORK"
echo "SUCCESS: $DEST"
echo 'Input and reference archives preserved; WSL work copy removed.'
