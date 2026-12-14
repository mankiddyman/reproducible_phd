#!/usr/bin/env bash
# expansion2_setup.sh -- setup of the 2026-12 expansion (batch 2) of the holocentricity gene scan. Run once on hpc09
# (login node: it needs internet, sbatch and ssh to gpu01). Re-running is safe: every step skips what is done.
#   1  code: debris fix in import_external_genome, rule compleasm_frozen (qc.smk) and its Slurm resources
#   2  genomes into Aaryan/external_genomes/<species>/<species>.fa: NCBI datasets downloads, copies of lab files;
#      Magnoliales (Myristica, Cananga) only if NCBI has them, plus a listing of Aaryan/Cananga
#   3  per species: naming map (workflow/scripts/make_naming_map.py), rows in config/external_genomes.csv and
#      config/annotation.csv, NCBI taxid for OMArk
#   4  commit + push
#   5  import (frozen *_chr.fa) with a local snakemake
#   6  start stage A on gpu01 (annotation + FANTASIA), stage B (OrthoFinder via Slurm, waits for A1),
#      stage C (compleasm via Slurm)
# Log: logs/expansion2/setup.log. Status any time: bash scripts/launchers/expansion2_status.sh

REPO=/netscratch/dep_mercier/grp_marques/Aaryan/reproducible_phd
EXT=/netscratch/dep_mercier/grp_marques/Aaryan/external_genomes
ENVS=/netscratch/dep_mercier/grp_marques/Aaryan/micromamba_envs
NCASTRO=/netscratch/dep_mercier/grp_marques/ncastro/assemblies/busco_snakemake_tutorial/mculloch_species/genomas
RHYNCHO=/biodata/dep_mercier/grp_marques/marques/Assemblies/Rhynchospora_genomes
RUN=$REPO/logs/expansion2
DS=$ENVS/ncbi/bin/datasets
export PATH="$ENVS/smk/bin:/opt/share/software/bin:$PATH"
cd "$REPO" || exit 1
mkdir -p "$RUN" "$EXT"
log() { echo "[$(date '+%F %T')] $*"; }

# species | source kind | accession, taxon or path | 2n (blank = not sure) | centromere | fallback NCBI taxid for OMArk
#   ncbi       NCBI datasets download of that accession
#   ncbi_best  "Taxon name:fallback accession": the chromosome-level assembly of the taxon on NCBI with the
#              largest contig N50 (a T2T beats the 2011 Fragaria draft), else the fallback; no fallback and
#              nothing on NCBI = species not added (logged)
#   copy       a lab file
# Fallback taxids are used only if the NCBI lookup fails; a congener's taxid gives OMArk the same lineage.
# A species with no taxid at all is not added (OMArk would default to Drosera and drop its genes).
TABLE="Ipomoea_nil|ncbi|GCF_001879475.1|30|monocentric|35883
Cuscuta_australis|ncbi|GCA_003260385.1||monocentric|132261
Cuscuta_europaea|ncbi|GCA_945859875.1|14|holocentric|132261
Fragaria_vesca|ncbi_best|Fragaria vesca:GCF_000184155.1|14|monocentric|57918
Myristica_fragrans|ncbi_best|Myristica fragrans:|44|holocentric|
Cananga_odorata|ncbi_best|Cananga odorata:|16|monocentric|
Oryza_sativa|copy|$NCASTRO/Oryza_sativa/GCF_034140825.1_ASM3414082v1_genomic.fna|24|monocentric|4530
Ananas_comosus|copy|$NCASTRO/Ananas_comosus/GCF_001540865.1_ASM154086v1_genomic.fna|50|monocentric|4615
Carex_sylvatica|copy|$NCASTRO/Carex_sylvatica/GCA_964058815.1_lpCarSylv1.1_genomic.fna||holocentric|59018
Luzula_pallescens|copy|$NCASTRO/Luzula_pallescens/GCA_964274315.1_lpLuzPall1.1_genomic.fna||holocentric|59018"
# Rhynchospora: R. breviuscula if the lab folder has it (diploid, 2n = 10), else R. tenuis hap1 (2n = 4).
# Not R. pubera: octoploid.
RBREV=$(ls "$RHYNCHO"/*[Bb]reviuscula* 2>/dev/null | grep -E '\.(fa|fasta|fna)$' | head -n 1)
if [ -n "$RBREV" ]; then TABLE="$TABLE
Rhynchospora_breviuscula|copy|$RBREV|10|holocentric|59018"
else TABLE="$TABLE
Rhynchospora_tenuis|copy|$RHYNCHO/Rhync_tenuis.hap1.chr.fasta|4|holocentric|59018"
fi

log "== 0. preflight"
for c in python3 git samtools seqkit snakemake unzip md5sum; do command -v "$c" > /dev/null || log "MISSING: $c"; done
[ -x "$DS" ] || log "MISSING: NCBI datasets at $DS"
echo "$TABLE" | cut -d'|' -f1-3 | tr '|' '\t' | sed 's/^/   /'

log "== 1. code edits (idempotent)"
python3 - <<'PYEOF'
import pathlib, sys
root = pathlib.Path(".")

# 1. import_external_genome: debris = sequences whose ID is not in the keep-list
p = root / "workflow/rules/annotation.smk"; s = p.read_text()
old = '        seqkit grep -v -n -f "$KEEPLIST" "$SRC" > "$REPO_ROOT/{output.debris}" 2>> "$LOG"\n'
new = ('        #    Matched by ID (first word of the header), not -n (whole header): with -n the\n'
       '        #    NCBI/ENA/DToL headers, which carry a description, never matched the keep-list,\n'
       '        #    so debris held the whole assembly (Luzula, Juncus, Morus alba, C. campestris;\n'
       '        #    found 2026-12-14). Annotation was unaffected: it reads {output.chr} only.\n'
       '        seqkit grep -v -f "$KEEPLIST" "$SRC" > "$REPO_ROOT/{output.debris}" 2>> "$LOG"\n')
if old in s:
    p.write_text(s.replace(old, new, 1)); print("annotation.smk: debris now matched by ID")
elif new in s:
    print("annotation.smk: debris fix already in")
else:
    sys.exit("annotation.smk: debris line not found; nothing changed")

# 2. compleasm on the frozen chromosome FASTA every species was annotated from
p = root / "workflow/rules/qc.smk"; s = p.read_text()
rule = r'''

# Genome-mode completeness of the sequence each species was ANNOTATED from (the
# frozen {species}_chr.fa, frozen_chr_fasta() in annotation.smk), with one lineage
# for every species so monocots and eudicots are scored alike. Paired with the
# final gene models it gives the genes that are in the genome but not in the
# annotation: the control for presence/absence calls in the holocentricity gene
# scan. The lineage is a wildcard, so a second lineage can run beside the first.
rule compleasm_frozen:
    input:
        fa=lambda wc: frozen_chr_fasta(wc.species),
    output:
        summary="results/{species}/qc/compleasm/frozen/{lineage}/summary.txt",
    params:
        outdir="results/{species}/qc/compleasm/frozen/{lineage}",
        library_path=config["compleasm"].get("library_path", "resources/compleasm_lineages"),
    wildcard_constraints:
        species=r"[^/]+",
        lineage=r"[a-z]+_odb1[0-2]",
    threads: 32
    resources:
        mem_mb=128000,
    conda:
        "../../envs/compleasm.yaml"
    log:
        "logs/compleasm_frozen/{species}.{lineage}.log",
    shell:
        r"""
        set -euo pipefail
        mkdir -p {params.outdir} "$(dirname {log})"
        compleasm run \
            -a {input.fa} \
            -o {params.outdir} \
            -l {wildcards.lineage} \
            -L {params.library_path} \
            -t {threads} \
            > {log} 2>&1
        """
'''
if "rule compleasm_frozen:" in s:
    print("qc.smk: compleasm_frozen already in")
else:
    p.write_text(s.rstrip("\n") + "\n" + rule); print("qc.smk: compleasm_frozen added")

# 3. Slurm resources for it (cpus_per_task, not threads, sets the allocation)
p = root / "profiles/slurm/config.yaml"; s = p.read_text()
block = ("  compleasm_frozen:\n"
         "    cpus_per_task: 32\n"
         "    mem_mb: 128000\n"
         "    slurm_extra: \"'--time=12:00:00 --exclude=hpc15'\"\n")
if "  compleasm_frozen:" in s:
    print("profile: compleasm_frozen already in")
elif "\nscheduler: greedy" in s:
    p.write_text(s.replace("\nscheduler: greedy", "\n" + block + "scheduler: greedy", 1)); print("profile: compleasm_frozen resources added")
else:
    sys.exit("profile: 'scheduler: greedy' line not found; nothing changed")
PYEOF
[ $? -eq 0 ] || { log "code edits failed: stopping before anything else changes"; exit 1; }

log "== 2. genomes"
fetch_ncbi() {  # species accession include-list
  local sp=$1 acc=$2 inc=$3 d=$EXT/$1
  mkdir -p "$d/_ncbi"
  if [ -s "$d/$sp.fa" ]; then log "$sp: $d/$sp.fa already there"; return 0; fi
  log "$sp: downloading $acc ($inc)"
  # the accession as given, then without its version (a paper may cite GCA_945859875 when .2 is current)
  { "$DS" download genome accession "$acc" --include "$inc" --filename "$d/_ncbi/pkg.zip" > "$d/_ncbi/download.log" 2>&1 < /dev/null \
    || "$DS" download genome accession "${acc%.*}" --include "$inc" --filename "$d/_ncbi/pkg.zip" >> "$d/_ncbi/download.log" 2>&1 < /dev/null; } \
    && unzip -o -q "$d/_ncbi/pkg.zip" -d "$d/_ncbi" < /dev/null \
    || { log "$sp: download of $acc FAILED (see $d/_ncbi/download.log)"; return 1; }
  local fna; fna=$(ls "$d"/_ncbi/ncbi_dataset/data/GC*/*_genomic.fna 2>/dev/null | head -n 1)
  [ -s "$fna" ] || { log "$sp: no *_genomic.fna in the $acc package"; return 1; }
  cp "$fna" "$d/$sp.fa"
  printf 'species\t%s\nsource\tNCBI datasets genome accession %s\nfile\t%s\nfetched\t%s\nmd5\t%s\n' \
    "$sp" "$(basename "$(dirname "$fna")")" "$(basename "$fna")" "$(date '+%F %T')" "$(md5sum < "$d/$sp.fa" | cut -d' ' -f1)" > "$d/SOURCE.tsv"
}
copy_local() {  # species path
  local sp=$1 src=$2 d=$EXT/$1
  mkdir -p "$d"
  if [ -s "$d/$sp.fa" ]; then log "$sp: $d/$sp.fa already there"; return 0; fi
  [ -s "$src" ] || { log "$sp: source $src missing"; return 1; }
  log "$sp: copying $src"
  cp "$src" "$d/$sp.fa"
  printf 'species\t%s\nsource\tcopy of %s\nfetched\t%s\nmd5\t%s\n' \
    "$sp" "$src" "$(date '+%F %T')" "$(md5sum < "$d/$sp.fa" | cut -d' ' -f1)" > "$d/SOURCE.tsv"
}
best_ncbi() {  # "Genus species" -> accession, name, level, date, contig N50 of its best chromosome-level NCBI assembly
  "$DS" summary genome taxon "$1" --as-json-lines 2> /dev/null < /dev/null | python3 -c '
import json, sys
best = None
for line in sys.stdin:
    try:
        r = json.loads(line)
    except ValueError:
        continue
    info = r.get("assemblyInfo") or {}
    level = str(info.get("assemblyLevel") or "")
    if level not in ("Chromosome", "Complete Genome"):
        continue
    acc = str(r.get("accession") or "")
    n50 = int((r.get("assemblyStats") or {}).get("contigN50") or 0)
    key = (n50, str(info.get("releaseDate") or ""), acc.startswith("GCF_"))
    if acc and (best is None or key > best[0]):
        best = (key, acc, str(info.get("assemblyName") or ""), level)
if best:
    print(best[1], best[2], best[3], best[0][1], "contigN50=%d" % best[0][0], sep="\t")
'
}
while IFS='|' read -r sp kind src n2 cen ftax; do
  [ -z "$sp" ] && continue
  if [ "$kind" = ncbi_best ]; then
    [ -s "$EXT/$sp/$sp.fa" ] && { log "$sp: $EXT/$sp/$sp.fa already there"; continue; }
    best=$(best_ncbi "${src%%:*}")
    if [ -n "$best" ]; then log "$sp: best chromosome-level assembly on NCBI: $best"; src=$(echo "$best" | cut -f1)
    elif [ -n "${src#*:}" ]; then log "$sp: no chromosome-level assembly found by taxon; fallback ${src#*:}"; src=${src#*:}
    else log "$sp: no chromosome-level assembly of ${src%%:*} on NCBI: not added"; continue; fi
    kind=ncbi
  fi
  if [ "$kind" = ncbi ]; then
    case "$src" in GCF_*) fetch_ncbi "$sp" "$src" genome,protein,gff3 ;; *) fetch_ncbi "$sp" "$src" genome ;; esac
  else copy_local "$sp" "$src"; fi
done <<< "$TABLE"
# Magnoliales: the published Myristica fragrans (10KP/CNGB) and Cananga odorata T2T (Science Data Bank)
# assemblies are not on NCBI as far as we know; show what the lab folder holds
for d in /netscratch/dep_mercier/grp_marques/Aaryan/Cananga /biodata/dep_mercier/grp_marques/Aaryan/Cananga; do
  [ -d "$d" ] && { log "Magnoliales: $d holds (not used automatically):"; ls -la "$d" | head -n 15 | sed 's/^/   /'; }
done
# query proteins for tomorrow's gene panel (not annotated, not in OrthoFinder)
Q=$EXT/_queries/Arabidopsis_thaliana_GCF_000001735.4
if [ ! -d "$Q/ncbi_dataset" ]; then
  mkdir -p "$Q"
  "$DS" download genome accession GCF_000001735.4 --include protein,gff3 --filename "$Q/a.zip" > "$Q/download.log" 2>&1 \
    && unzip -o -q "$Q/a.zip" -d "$Q" && log "Arabidopsis proteins + GFF3 in $Q" || log "Arabidopsis download FAILED (see $Q/download.log)"
fi

log "== 3. naming maps, config rows, taxids"
taxid_of() {  # species report-or-empty -> taxid on stdout (empty if not found)
  python3 - "$1" "$DS" "$2" <<'PYEOF'
import json, subprocess, sys
sp, ds, report = sys.argv[1], sys.argv[2], sys.argv[3]
def find(o, keys):
    if isinstance(o, dict):
        for k in keys:
            if k in o and str(o[k]).isdigit():
                return str(o[k])
        for v in o.values():
            r = find(v, keys)
            if r: return r
    elif isinstance(o, list):
        for v in o:
            r = find(v, keys)
            if r: return r
    return None
tid = None
if report:
    try:
        with open(report) as fh:
            tid = find(json.loads(fh.readline()), ("taxId", "tax_id"))
    except Exception:
        tid = None
if not tid:
    try:
        out = subprocess.run([ds, "summary", "taxonomy", "taxon", sp.replace("_", " "), "--as-json-lines"],
                             capture_output=True, text=True, timeout=60)
        for line in out.stdout.splitlines():
            tid = find(json.loads(line), ("tax_id", "taxId"))
            if tid: break
    except Exception:
        tid = None
print(tid or "")
PYEOF
}
add_row() {  # file species row
  if grep -q "^$2," "$1"; then log "$2 already in $1"; return 0; fi
  [ -n "$(tail -c1 "$1")" ] && echo >> "$1"
  echo "$3" >> "$1"
}
: > "$RUN/new_species.txt"
printf 'species\tmode\tkept_n\tkept_bp\ttotal_bp\tkept_fraction\ttaxid\n' > "$RUN/naming_summary.tsv"
while IFS='|' read -r sp kind src n2 cen ftax; do
  [ -z "$sp" ] && continue
  fa=$EXT/$sp/$sp.fa
  [ -s "$fa" ] || { log "$sp: no genome, skipped"; continue; }
  [ -s "$fa.fai" ] || samtools faidx "$fa" 2>> "$RUN/setup.faidx.log" < /dev/null || seqkit faidx "$fa" 2>> "$RUN/setup.faidx.log" < /dev/null
  map=config/naming/$sp.csv
  if [ -s "$map" ]; then
    line=$(printf '%s\texisting_map\t%s\t.\t.\t.' "$sp" "$(( $(wc -l < "$map") - 1 ))")
  else
    line=$(python3 workflow/scripts/make_naming_map.py --fasta "$fa" --species "$sp" --out "$map" < /dev/null) \
      || { log "$sp: naming map FAILED, skipped"; continue; }
  fi
  keep_n=$(echo "$line" | cut -f3)
  tid=$(taxid_of "$sp" "$(ls "$EXT/$sp"/_ncbi/ncbi_dataset/data/assembly_data_report.jsonl 2>/dev/null | head -n 1)")
  [ -n "$tid" ] || { tid=$ftax; log "$sp: NCBI taxid lookup failed, using fallback ${tid:-(none)}"; }
  [ -n "$tid" ] || { log "$sp: no taxid at all: not added (OMArk would default to Drosera)"; continue; }
  printf '%s\t%s\n' "$line" "$tid" >> "$RUN/naming_summary.tsv"
  add_row config/external_genomes.csv "$sp" "$sp,$fa,$n2,2,$cen,,$tid,$keep_n"
  add_row config/annotation.csv "$sp" "$sp,no,,land_plant,Magnoliopsida,angiosperms,external_collapsed"
  echo "$sp" >> "$RUN/new_species.txt"
done <<< "$TABLE"
{ column -t -s $'\t' "$RUN/naming_summary.tsv" 2>/dev/null || cat "$RUN/naming_summary.tsv"; } | sed 's/^/   /'
NEW=$(tr -s ' \n' ' ' < "$RUN/new_species.txt")
[ -n "$NEW" ] || { log "no species ready: stopping"; exit 1; }

log "== 4. commit + push (these paths only; config/species.csv and anything else stay as they are)"
PATHS="workflow/scripts/make_naming_map.py workflow/rules/qc.smk workflow/rules/annotation.smk profiles/slurm/config.yaml
  scripts/launchers/expansion2_setup.sh scripts/launchers/launch_expansion2_gpu01.sh scripts/launchers/launch_expansion2_orthofinder.sh
  scripts/launchers/launch_expansion2_compleasm.sh scripts/launchers/expansion2_status.sh
  config/external_genomes.csv config/annotation.csv $(for s in $NEW; do echo "config/naming/$s.csv"; done)"
PATHS=$(for f in $PATHS; do [ -e "$f" ] && echo "$f"; done)
git add $PATHS
git commit -m "holocentricity scan, batch 2: $(echo $NEW | tr ' ' ','); naming-map script; compleasm on frozen genomes; import debris matched by ID" -- $PATHS \
  && { git push || log "push failed: commit is local"; } || log "nothing to commit"

log "== 5. import (frozen *_chr.fa), local snakemake"
snakemake $(for s in $NEW; do echo "results/$s/assembly_final/external_collapsed/${s}_chr.fa"; done) \
  --cores 8 --allowed-rules import_external_genome --rerun-triggers mtime --latency-wait 30 > "$RUN/import.snakemake.log" 2>&1
log "import: snakemake exit $? (log $RUN/import.snakemake.log)"
for s in $NEW; do
  c=results/$s/assembly_final/external_collapsed/${s}_chr.fa; b=results/$s/assembly_final/external_collapsed/${s}_debris.fa
  printf '   %-26s chr: %-6s debris: %s\n' "$s" "$([ -s "$c" ] && grep -c '^>' "$c" || echo MISSING)" "$([ -e "$b" ] && grep -c '^>' "$b" || echo -)"
done

log "== batch 1 (2026-11) timings, for reference"
for m in A.preflight A1.ok A2.ok B.ok; do [ -e logs/expansion/$m ] && echo "   $m $(date -r logs/expansion/$m '+%F %T')"; done
[ -s logs/orthofinder/node_memory_trees.txt ] && echo "   OrthoFinder trees job started: $(sed -n 2p logs/orthofinder/node_memory_trees.txt)"

log "== 6. start stages A (gpu01), B and C (hpc09 -> Slurm)"
if [ ! -s "$RUN/env.sh" ]; then
  if [ -s logs/expansion/env.sh ]; then cp logs/expansion/env.sh "$RUN/env.sh"
  else { echo "export MAMBA_EXE=${MAMBA_EXE:-}"; echo "export MAMBA_ROOT_PREFIX=${MAMBA_ROOT_PREFIX:-}"
         [ -n "${MAMBA_EXE:-}" ] && echo "export PATH=$(dirname "$MAMBA_EXE"):\$PATH"; } > "$RUN/env.sh"; fi
fi
if ssh -o BatchMode=yes -o ConnectTimeout=15 gpu01 \
     "cd $REPO && nohup setsid bash scripts/launchers/launch_expansion2_gpu01.sh > logs/expansion2/A.log 2>&1 < /dev/null &"; then
  sleep 45; log "stage A: $(cat "$RUN/A.preflight" 2>/dev/null || echo 'no preflight yet: check logs/expansion2/A.log')"
else
  log "could not start stage A over ssh. On gpu01: cd $REPO && nohup setsid bash scripts/launchers/launch_expansion2_gpu01.sh > logs/expansion2/A.log 2>&1 < /dev/null &"
fi
nohup setsid bash scripts/launchers/launch_expansion2_orthofinder.sh > "$RUN/B.watch.log" 2>&1 < /dev/null &
nohup setsid bash scripts/launchers/launch_expansion2_compleasm.sh > "$RUN/C.log" 2>&1 < /dev/null &
log "stage B (waits for A1.ok) and stage C started; status: bash scripts/launchers/expansion2_status.sh"
