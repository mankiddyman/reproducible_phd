#!/usr/bin/env bash
# run_scan_synteny.sh -- plan step 6 for the panel genes (workflow/scripts/comparative/scan_synteny.py) on hpc09: one
# Slurm job (16 cores, 64 GB, up to 12 h), after scan_panel.py call. For every gene x genome the panel calls absent or
# a remnant: the gene's place in that genome, found from the genes around it in up to 3 relatives that have it,
# searched with miniprot and DIAMOND blastx -> <out>/synteny/summary_synteny.txt, cases.tsv, slots.tsv, synteny.png
# miniprot from the phylo env (envs/phylo.yaml), DIAMOND from the OrthoFinder env, python from the smk env.
#   bash scripts/launchers/run_scan_synteny.sh        (prints the job id; the job runs on)
#   AFTER=<job id> bash scripts/launchers/run_scan_synteny.sh   (starts after that job, e.g. the panel's call)
# Check:  squeue -u "$USER" -n pn_syn ; cat <out>/synteny/summary_synteny.txt

REPO=${REPO:-/netscratch/dep_mercier/grp_marques/Aaryan/reproducible_phd}
SMK=${SMK:-/netscratch/dep_mercier/grp_marques/Aaryan/micromamba_envs/smk}
PHYLO=${PHYLO:-/netscratch/dep_mercier/grp_marques/Aaryan/micromamba_envs/phylo}
CFG=config/gene_scan_analysis.yaml

cd "$REPO" || exit 1
PY=$SMK/bin/python3
MP=$PHYLO/bin/miniprot
[ -x "$MP" ] || { echo "no miniprot at $MP: create the env from envs/phylo.yaml"; exit 1; }
DM=$(readlink -f "$(ls -d .snakemake/conda/*/bin/diamond 2> /dev/null | head -n 1)")
[ -x "$DM" ] || { echo "no diamond in .snakemake/conda/*/bin"; exit 1; }
OUT=$(sed -n 's/^out: *//p' "$CFG" | sed 's/ *#.*//')
[ -s "$OUT/panel/calls.tsv" ] || { echo "no $OUT/panel/calls.tsv: run the panel's calls first"; exit 1; }
mkdir -p "$OUT/synteny/logs"
DEP=""                                            # AFTER=<job id>: start once that job has ended well
if [ -n "${AFTER:-}" ]; then DEP="-d afterok:$AFTER --kill-on-invalid-dep=yes"; fi
J=$(sbatch --parsable -A grp_marques -p normal --exclude=hpc15 -J pn_syn -c 16 --mem=64G -t 12:00:00 $DEP \
      -o "$OUT/synteny/logs/%x_%j.out" \
      --wrap "$PY workflow/scripts/comparative/scan_synteny.py --config $CFG --miniprot $MP --diamond $DM --threads 16") \
  || exit 1
echo "[$(date '+%F %T')] synteny: job $J${AFTER:+ (after job $AFTER)}; then cat $OUT/synteny/summary_synteny.txt"
