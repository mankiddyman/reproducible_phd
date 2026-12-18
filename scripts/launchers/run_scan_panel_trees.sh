#!/usr/bin/env bash
# run_scan_panel_trees.sh -- gene trees for panel genes with paralogs (workflow/scripts/comparative/scan_panel_trees.py)
# on hpc09, for the user's request of 2026-12-18 (BUB3.3 in the sedges, SGO in Luzula):
#   1) prepare, one Slurm job (8 cores) that this script waits for: per set, the panel's members, their 3 best DIAMOND
#      hits in every genome and the Arabidopsis proteins -> <out>/gene_trees/panel_<set>/input.faa, labels.tsv
#   2) tree, a Slurm array, one set per task (8 cores): scan_gene_trees.py tree (MAFFT L-INS-i, trimAl -automated1,
#      IQ-TREE 3)
#   3) read, once every tree has ended -> <out>/gene_trees/summary_panel_trees.txt and panel_tree_calls.tsv
# Sets: SETS (space-separated NAME=GENE+GENE), default "BUB3=BUB3.3+BUB3.1/2 SGO=SGO".
#   nohup setsid bash scripts/launchers/run_scan_panel_trees.sh > logs/gene_scan/panel_trees.log 2>&1 < /dev/null &
# Check:  squeue -u "$USER" -n pt_prep,pt_tree,pt_read ; cat <out>/gene_trees/summary_panel_trees.txt

REPO=${REPO:-/netscratch/dep_mercier/grp_marques/Aaryan/reproducible_phd}
SMK=${SMK:-/netscratch/dep_mercier/grp_marques/Aaryan/micromamba_envs/smk}
PHYLO=${PHYLO:-/netscratch/dep_mercier/grp_marques/Aaryan/micromamba_envs/phylo}
SETS=${SETS:-BUB3=BUB3.3+BUB3.1/2 SGO=SGO}
CFG=config/gene_scan_analysis.yaml
trap 'echo "=== run_scan_panel_trees.sh ended (exit $?) $(date "+%F %T")"' EXIT

cd "$REPO" || exit 1
PY=$SMK/bin/python3
DM=$(readlink -f "$(ls -d .snakemake/conda/*/bin/diamond 2> /dev/null | head -n 1)")
[ -x "$DM" ] || { echo "no diamond in .snakemake/conda/*/bin"; exit 1; }
for t in mafft trimal iqtree3; do
  [ -x "$PHYLO/bin/$t" ] || { echo "no $t in $PHYLO/bin: create the env from envs/phylo.yaml"; exit 1; }
done
OUT=$(sed -n 's/^out: *//p' "$CFG" | sed 's/ *#.*//')/gene_trees
mkdir -p "$OUT/logs"
SB="sbatch --parsable -A grp_marques -p normal --exclude=hpc15"
P=workflow/scripts/comparative/scan_panel_trees.py
G=workflow/scripts/comparative/scan_gene_trees.py
ARGS=""
for s in $SETS; do ARGS="$ARGS --set $s"; done
echo "[$(date '+%F %T')] prepare:$ARGS (Slurm; waited for)"
J0=$($SB --wait -J pt_prep -c 8 --mem=16G -t 01:00:00 -o "$OUT/logs/%x_%j.out" \
     --wrap "$PY $P prepare --config $CFG --diamond $DM --threads 8$ARGS")
rc=$?
cat "$OUT/logs/pt_prep_${J0}.out" 2> /dev/null
[ "$rc" -eq 0 ] || { echo "prepare failed (exit $rc): nothing else started"; exit 1; }
N=$(grep -c . "$OUT/panel_families.txt" 2> /dev/null)
[ "${N:-0}" -gt 0 ] || { echo "no set with at least 4 proteins: nothing else started"; exit 1; }
J1=$($SB -J pt_tree -c 8 --mem=16G -t 06:00:00 --array=1-"$N" -o "$OUT/logs/%x_%A_%a.out" \
     --wrap "F=\$(sed -n \"\${SLURM_ARRAY_TASK_ID}p\" $OUT/panel_families.txt); $PY $G tree --config $CFG --family \$F --phylo-bin $PHYLO/bin --threads 8") || exit 1
echo "[$(date '+%F %T')] trees: array job $J1, $N sets"
J2=$($SB -J pt_read -c 1 --mem=4G -t 00:20:00 -d afterany:"$J1" -o "$OUT/logs/%x_%j.out" \
     --wrap "$PY $P read --config $CFG") || exit 1
echo "[$(date '+%F %T')] reading: job $J2, after the trees; then cat $OUT/summary_panel_trees.txt"
