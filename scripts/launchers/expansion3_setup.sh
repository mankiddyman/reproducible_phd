#!/usr/bin/env bash
# expansion3_setup.sh -- batch 3 of the holocentricity gene scan (2026-12-15): the two outgroups still missing.
#   Ipomoea_cairica     outgroup of the Cuscuta transition (T8). HiFi + Hi-C; 15 pseudochromosomes hold 717.4 Mb
#                       (97.9%) of 733.0 Mb; 2n = 30 (Jiang et al. 2022, G3, doi:10.1093/g3journal/jkac187).
#                       There is no NCBI assembly: the FASTA comes from the paper's Zenodo record
#                       (doi:10.5281/zenodo.6792002) and is checked against the record's md5.
#   Fragaria_vesca_T2T  outgroup of the Morus transition (T5), in place of the 2011 draft (Fragaria_vesca,
#                       GCF_000184155.1, which stays in the configs under its own name so the 28-species OrthoFinder
#                       run stays traceable). Same accession, 'Hawaii 4': 7 gap-free chromosomes, 14 telomeres,
#                       220,785,082 bp (Zhou et al. 2023, Hortic Res, doi:10.1093/hr/uhad027); from GDR
#                       (Fvesca_NAU-CN_v1.0).
# Run on the hpc09 login node (it needs internet and ssh to gpu01). Re-running is safe: every step skips what is done.
#   1  downloads -> Aaryan/external_genomes/<species>/<species>.fa + SOURCE.tsv
#   2  the longest sequences listed; naming map by make_naming_map.py --expect <n>, so only the n chromosomes are
#      annotated; the kept length is checked against the paper
#   3  rows in config/external_genomes.csv and config/annotation.csv, with the NCBI taxid OMArk needs
#   4  commit + push
#   5  import (frozen *_chr.fa) with a local snakemake
#   6  annotation (ANNEVO -> OMArk -> final proteins) and FANTASIA on gpu01: launch_batch_gpu01.sh logs/expansion3
# Log: logs/expansion3/setup.log. The last lines printed say how to follow the gpu01 run.

REPO=${REPO:-/netscratch/dep_mercier/grp_marques/Aaryan/reproducible_phd}
EXT=${EXT:-/netscratch/dep_mercier/grp_marques/Aaryan/external_genomes}
ENVS=/netscratch/dep_mercier/grp_marques/Aaryan/micromamba_envs
DS=${DS:-$ENVS/ncbi/bin/datasets}
GPU_HOST=${GPU_HOST:-gpu01}
RUN=$REPO/logs/expansion3
export PATH="$ENVS/smk/bin:/opt/share/software/bin:$PATH"
cd "$REPO" || exit 1
mkdir -p "$RUN" "$EXT"
log() { echo "[$(date '+%F %T')] $*"; }
md5_of() { md5sum < "$1" | cut -d' ' -f1; }

# species | 2n | n kept (chromosomes) | kept bp the paper gives | NCBI taxon for the taxid | fallback taxid
#   fallback taxids: Ipomoea nil (a congener gives OMArk the same lineage); F. vesca subsp. vesca as for the 2011 draft
TABLE="Ipomoea_cairica|30|15|717400000|Ipomoea cairica|35883
Fragaria_vesca_T2T|14|7|220785082|Fragaria vesca subsp. vesca|101020"

log "== 0. preflight"
for c in python3 git samtools seqkit snakemake curl gzip md5sum; do command -v "$c" > /dev/null || log "MISSING: $c"; done
[ -x "$DS" ] || log "no NCBI datasets at $DS: fallback taxids will be used"

log "== 1. genomes"
get_cairica() {
  local sp=Ipomoea_cairica rec=6792002 f=Ipomoea_cairica_scaffolds_v1.fa
  local d=$EXT/Ipomoea_cairica z=$EXT/Ipomoea_cairica/_zenodo want="" from="" got
  if [ -s "$d/$sp.fa" ]; then log "$sp: $d/$sp.fa already there"; return 0; fi
  mkdir -p "$z"
  log "$sp: Zenodo record $rec, file $f (745 MB)"
  curl -fsSL --retry 3 -o "$z/md5.txt" "https://zenodo.org/records/$rec/files/md5.txt?download=1" < /dev/null \
    || log "$sp: md5.txt of the record not fetched"
  curl -fsSL --retry 3 -o "$z/record.json" "https://zenodo.org/api/records/$rec" < /dev/null \
    || log "$sp: record metadata not fetched"
  if [ -s "$z/md5.txt" ]; then
    want=$(grep -F "$f" "$z/md5.txt" | grep -oiE '[0-9a-f]{32}' | head -n 1)
    [ -n "$want" ] && from="md5.txt of the record"
  fi
  if [ -z "$want" ] && [ -s "$z/record.json" ]; then
    want=$(python3 - "$z/record.json" "$f" <<'PYEOF'
import json, sys
try:
    d = json.load(open(sys.argv[1]))
except Exception:
    sys.exit(0)
files = d.get("files") or []
if isinstance(files, dict):
    files = list((files.get("entries") or {}).values())
for e in files:
    if e.get("key") == sys.argv[2] or e.get("filename") == sys.argv[2]:
        print(str(e.get("checksum", "")).split(":")[-1])
        break
PYEOF
)
    [ -n "$want" ] && from="the record metadata"
  fi
  [ -n "$want" ] || { want=dc2463bd6859b4141f4cda57f17ef88c; from="the record page on 2026-12-15 (its 745.3 MB file)"; }
  [ -s "$z/$f" ] || {
    curl -fL --retry 3 -C - -o "$z/$f.part" "https://zenodo.org/records/$rec/files/$f?download=1" < /dev/null \
      || { rm -f "${z:?}/${f:?}.part"; curl -fL --retry 3 -o "$z/$f.part" "https://zenodo.org/records/$rec/files/$f?download=1" < /dev/null; } \
      && mv "$z/$f.part" "$z/$f"
  }
  [ -s "$z/$f" ] || { log "$sp: download FAILED"; return 1; }
  got=$(md5_of "$z/$f")
  if [ "$got" = "$want" ]; then
    log "$sp: md5 $got matches $from"
  else
    log "$sp: md5 MISMATCH: got $got, expected $want ($from). File left in $z, not used"; return 1
  fi
  mv "$z/$f" "$d/$sp.fa"
  printf 'species\t%s\nsource\tZenodo record %s (doi:10.5281/zenodo.6792002), file %s\npaper\tJiang et al. 2022, G3 12(9):jkac187, doi:10.1093/g3journal/jkac187\nmd5_expected\t%s (%s)\nmd5\t%s\nfetched\t%s\n' \
    "$sp" "$rec" "$f" "$want" "$from" "$got" "$(date '+%F %T')" > "$d/SOURCE.tsv"
}
get_fvesca_t2t() {
  local sp=Fragaria_vesca_T2T f=Fragaria_vesca_v6_genome.fasta.gz
  local d=$EXT/Fragaria_vesca_T2T g=$EXT/Fragaria_vesca_T2T/_gdr
  local url=https://www.rosaceae.org/rosaceae_downloads/Fragaria_vesca/Fvesca_NAU-CN_v1.0/assembly/Fragaria_vesca_v6_genome.fasta.gz
  if [ -s "$d/$sp.fa" ]; then log "$sp: $d/$sp.fa already there"; return 0; fi
  mkdir -p "$g"
  log "$sp: GDR Fvesca_NAU-CN_v1.0, $f"
  [ -s "$g/$f" ] || curl -fL --retry 3 -o "$g/$f" "$url" < /dev/null \
    || { log "$sp: download FAILED ($url)"; rm -f "${g:?}/${f:?}"; return 1; }
  if gzip -t "$g/$f" 2> /dev/null; then
    gzip -dc "$g/$f" > "$d/$sp.fa.part"
  elif head -c 1 "$g/$f" | grep -q '>'; then
    cp "$g/$f" "$d/$sp.fa.part"
  else
    log "$sp: $g/$f is neither gzip nor FASTA (starts: $(head -c 80 "$g/$f" | tr -d '\n'))"; return 1
  fi
  mv "$d/$sp.fa.part" "$d/$sp.fa"
  printf 'species\t%s\nsource\tGDR, Fragaria vesca Hawaii 4 NAU v1.0 (T2T): %s\npaper\tZhou et al. 2023, Hortic Res 10(4):uhad027, doi:10.1093/hr/uhad027\nmd5_download\t%s\nmd5\t%s\nfetched\t%s\n' \
    "$sp" "$url" "$(md5_of "$g/$f")" "$(md5_of "$d/$sp.fa")" "$(date '+%F %T')" > "$d/SOURCE.tsv"
}
get_cairica
get_fvesca_t2t

log "== 2. naming maps (the n chromosomes only), 3. config rows"
taxid_of() {  # "Genus species" -> NCBI taxid, empty if not found
  [ -x "$DS" ] || return 0
  "$DS" summary taxonomy taxon "$1" --as-json-lines 2> /dev/null < /dev/null | python3 -c '
import json, sys
def find(o):
    if isinstance(o, dict):
        for k in ("tax_id", "taxId"):
            if str(o.get(k, "")).isdigit():
                return str(o[k])
        for v in o.values():
            r = find(v)
            if r:
                return r
    elif isinstance(o, list):
        for v in o:
            r = find(v)
            if r:
                return r
    return None
for line in sys.stdin:
    try:
        r = find(json.loads(line))
    except ValueError:
        continue
    if r:
        print(r)
        break
'
}
add_row() {  # file species row
  if grep -q "^$2," "$1"; then log "$2 already in $1"; return 0; fi
  [ -n "$(tail -c1 "$1")" ] && echo >> "$1"
  echo "$3" >> "$1"
}
: > "$RUN/new_species.txt"
printf 'species\tmode\tkept_n\tkept_bp\ttotal_bp\tkept_fraction\tpaper_bp\tcheck\ttaxid\n' > "$RUN/naming_summary.tsv"
while IFS='|' read -r sp n2 n want taxon ftax; do
  [ -z "$sp" ] && continue
  fa=$EXT/$sp/$sp.fa
  [ -s "$fa" ] || { log "$sp: no genome, skipped"; continue; }
  [ -s "$fa.fai" ] || samtools faidx "$fa" 2>> "$RUN/faidx.log" < /dev/null || seqkit faidx "$fa" 2>> "$RUN/faidx.log" < /dev/null
  log "$sp: $(wc -l < "$fa.fai") sequences, $(awk '{ s += $2 } END { printf "%.1f", s / 1e6 }' "$fa.fai") Mb; the $((n + 3)) longest:"
  sort -k2,2nr "$fa.fai" | head -n $((n + 3)) | awk '{ printf "   %-32s %14d\n", $1, $2 }'
  log "$sp: first headers: $(grep -m 3 '^>' "$fa" | tr '\n' ' ' | cut -c1-200)"
  map=config/naming/$sp.csv
  if [ -s "$map" ]; then
    kept_n=$(( $(wc -l < "$map") - 1 ))
    kept_bp=$(tail -n +2 "$map" | cut -d, -f1 | awk -F'\t' 'NR == FNR { k[$1] = 1; next } ($1 in k) { s += $2 } END { print s + 0 }' - "$fa.fai")
    line=$(printf '%s\texisting_map\t%s\t%s\t.\t.' "$sp" "$kept_n" "$kept_bp")
  else
    line=$(python3 workflow/scripts/make_naming_map.py --fasta "$fa" --species "$sp" --out "$map" --expect "$n" < /dev/null) \
      || { log "$sp: no naming map written (lengths above): not added"; continue; }
  fi
  kept_n=$(echo "$line" | cut -f3); kept_bp=$(echo "$line" | cut -f4)
  if [ "$kept_n" = "$n" ]; then
    chk=$(awk -v k="$kept_bp" -v w="$want" 'BEGIN { d = (k - w) / w; if (d < 0) d = -d; print (d <= 0.01 ? "matches the paper" : "DIFFERS from the paper by more than 1%") }')
  else
    log "$sp: the map keeps $kept_n sequences, not $n: not added (check $map)"; continue
  fi
  tid=$(taxid_of "$taxon")
  [ -n "$tid" ] || { tid=$ftax; log "$sp: NCBI taxid lookup for '$taxon' failed, using $tid"; }
  log "$sp: kept $kept_n chromosomes, $kept_bp bp; paper $want bp: $chk; taxid $tid"
  printf '%s\t%s\t%s\t%s\n' "$line" "$want" "$chk" "$tid" >> "$RUN/naming_summary.tsv"
  add_row config/external_genomes.csv "$sp" "$sp,$fa,$n2,2,monocentric,,$tid,$kept_n"
  add_row config/annotation.csv "$sp" "$sp,no,,land_plant,Magnoliopsida,angiosperms,external_collapsed"
  echo "$sp" >> "$RUN/new_species.txt"
done <<< "$TABLE"
sed 's/^/   /' "$RUN/naming_summary.tsv"
NEW=$(tr -s ' \n' ' ' < "$RUN/new_species.txt")
[ -n "$NEW" ] || { log "no species ready: stopping"; exit 1; }

log "== 4. commit + push (these paths only)"
PATHS="workflow/scripts/make_naming_map.py scripts/launchers/expansion3_setup.sh scripts/launchers/launch_batch_gpu01.sh
  config/external_genomes.csv config/annotation.csv $(for s in $NEW; do echo "config/naming/$s.csv"; done)"
PATHS=$(for f in $PATHS; do [ -e "$f" ] && echo "$f"; done)
git add $PATHS
git commit -m "holocentricity scan, batch 3: $(echo $NEW | tr ' ' ','): outgroups for Cuscuta and Morus; make_naming_map --expect, chr0 skipped; launch_batch_gpu01.sh" -- $PATHS \
  && { git push || log "push failed: commit is local"; } || log "nothing to commit"

log "== 5. import (frozen *_chr.fa), local snakemake"
snakemake $(for s in $NEW; do echo "results/$s/assembly_final/external_collapsed/${s}_chr.fa"; done) \
  --cores 8 --allowed-rules import_external_genome --rerun-triggers mtime --latency-wait 30 > "$RUN/import.snakemake.log" 2>&1
log "import: snakemake exit $? (log $RUN/import.snakemake.log)"
for s in $NEW; do
  c=results/$s/assembly_final/external_collapsed/${s}_chr.fa; b=results/$s/assembly_final/external_collapsed/${s}_debris.fa
  nseq() { [ -e "$1" ] && awk '/^>/ { n++ } END { print n + 0 }' "$1" || echo MISSING; }
  printf '   %-20s chr: %-8s debris: %-8s names: %s\n' "$s" "$(nseq "$c")" "$(nseq "$b")" \
    "$([ -s "$c" ] && grep '^>' "$c" | tr -d '>' | tr '\n' ' ')"
done

log "== 6. annotation + FANTASIA on $GPU_HOST"
if [ -s "$RUN/env.sh" ]; then :
elif [ -s logs/expansion2/env.sh ]; then cp logs/expansion2/env.sh "$RUN/env.sh"
else { echo "export MAMBA_EXE=${MAMBA_EXE:-}"; echo "export MAMBA_ROOT_PREFIX=${MAMBA_ROOT_PREFIX:-}"
       [ -n "${MAMBA_EXE:-}" ] && echo "export PATH=$(dirname "$MAMBA_EXE"):\$PATH"; } > "$RUN/env.sh"; fi
# not twice: a second launcher would clear the markers of the first and fail on Snakemake's lock
running=""
if [ -s "$RUN/A.log" ] && grep -q '^OK' "$RUN/A.preflight" 2> /dev/null; then
  tail -n 1 "$RUN/A.log" | grep -q 'stage A finished' || running=yes
fi
if [ -e "$RUN/A2.ok" ]; then
  log "annotation and FANTASIA already done: $(cat "$RUN/A2.ok")"
elif [ -n "$running" ]; then
  log "already running on $GPU_HOST since $(date -r "$RUN/A.preflight" '+%F %T'): not started again (if it died, start it by hand, below)"
  echo "   ssh $GPU_HOST, then: cd $REPO && nohup setsid bash scripts/launchers/launch_batch_gpu01.sh logs/expansion3 > logs/expansion3/A.log 2>&1 < /dev/null &"
elif ssh -o BatchMode=yes -o ConnectTimeout=15 "$GPU_HOST" \
     "cd $REPO && nohup setsid bash scripts/launchers/launch_batch_gpu01.sh logs/expansion3 > logs/expansion3/A.log 2>&1 < /dev/null &" < /dev/null; then
  sleep "${A_WAIT:-45}"; log "gpu01: $(cat "$RUN/A.preflight" 2>/dev/null || echo 'no preflight yet: check logs/expansion3/A.log')"
else
  log "could not start it over ssh. By hand: ssh $GPU_HOST, then:"
  echo "   cd $REPO && nohup setsid bash scripts/launchers/launch_batch_gpu01.sh logs/expansion3 > logs/expansion3/A.log 2>&1 < /dev/null &"
fi
log "batch 2 on gpu01 for comparison (9 genomes):"
for m in A.preflight A1.ok A2.ok; do [ -e logs/expansion2/$m ] && echo "   $m $(date -r logs/expansion2/$m '+%F %T')"; done
log "follow it from hpc09 any time:"
echo "   cd $REPO; cat logs/expansion3/A.preflight logs/expansion3/A1.* logs/expansion3/A2.* 2>/dev/null; grep -E '[0-9]+ of [0-9]+ steps' logs/expansion3/A1.snakemake.log | tail -n 1"
