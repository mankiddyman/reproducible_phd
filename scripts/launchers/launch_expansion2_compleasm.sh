#!/usr/bin/env bash
# launch_expansion2_compleasm.sh -- stage C of the 2026-12 expansion (batch 2) of the holocentricity gene scan:
# compleasm on the frozen chromosome FASTA of every species in config/annotation.csv (rule compleasm_frozen, qc.smk),
# through Slurm. With the final gene models it measures the genes that are in a genome but missing from its annotation.
# One lineage for every species: embryophyta_odb12, fetched into mb_downloads here (hpc09 has internet; compute nodes
# may not); if that download fails, eudicotyledons_odb12, which is there already.
# Runs on hpc09 next to stages A and B: its outputs overlap neither, so Snakemake's locks do not collide.
# Markers in logs/expansion2/: C.lineage, C.ok | C.failed.
#   nohup setsid bash scripts/launchers/launch_expansion2_compleasm.sh > logs/expansion2/C.log 2>&1 < /dev/null &

REPO=/netscratch/dep_mercier/grp_marques/Aaryan/reproducible_phd
RUN=$REPO/logs/expansion2
SMK=/netscratch/dep_mercier/grp_marques/Aaryan/micromamba_envs/smk

cd "$REPO" || exit 1
mkdir -p "$RUN"
export PATH="$SMK/bin:$PATH"   # conda/mamba for the compleasm env come from the shell that started this
rm -f "$RUN/C.ok" "$RUN/C.failed"
log() { echo "[$(date '+%F %T')] $*"; }

# ---- lineage: download with the workflow's own compleasm (it reads mb_downloads), else the micromamba env's ----
CL=$(ls -d .snakemake/conda/*/bin/compleasm 2>/dev/null | head -n 1)
[ -n "$CL" ] || CL=/netscratch/dep_mercier/grp_marques/Aaryan/micromamba_envs/compleasm/bin/compleasm
LIN=embryophyta_odb12
if [ ! -d "mb_downloads/$LIN" ]; then
  log "downloading $LIN into mb_downloads with $CL"
  "$CL" download embryophyta --odb odb12 -L mb_downloads > "$RUN/C.download.log" 2>&1 \
    || "$CL" download "$LIN" -L mb_downloads >> "$RUN/C.download.log" 2>&1
fi
[ -d "mb_downloads/$LIN" ] || { log "no $LIN after the download attempt (see $RUN/C.download.log); using eudicotyledons_odb12"; LIN=eudicotyledons_odb12; }
echo "$LIN" > "$RUN/C.lineage"

# ---- targets: every species of annotation.csv whose frozen chromosome FASTA exists ----
T=$(awk -F, 'NR > 1 && $1 != "" { print $1 "," $7 }' config/annotation.csv | while IFS=, read -r sp stage; do
      [ -s "results/$sp/assembly_final/$stage/${sp}_chr.fa" ] && echo "results/$sp/qc/compleasm/frozen/$LIN/summary.txt"
    done)
NT=$(echo $T | wc -w)
log "compleasm ($LIN) on $NT species, at most 10 Slurm jobs at a time"
snakemake $T --profile profiles/slurm --jobs 10 --restart-times 1 --allowed-rules compleasm_frozen > "$RUN/C.snakemake.log" 2>&1
rc=$?
miss=$(for t in $T; do [ -s "$t" ] || echo "$t" | cut -d/ -f2; done | tr '\n' ' ')
if [ -z "$miss" ]; then echo "snakemake exit $rc; compleasm ($LIN) done for $NT species $(date '+%F %T')" > "$RUN/C.ok"
else echo "snakemake exit $rc; no compleasm summary for: $miss(see $RUN/C.snakemake.log and logs/compleasm_frozen/)" > "$RUN/C.failed"; fi
log "stage C finished (snakemake exit $rc)"
