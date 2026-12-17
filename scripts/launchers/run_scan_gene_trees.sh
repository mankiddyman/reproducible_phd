#!/usr/bin/env bash
# run_scan_gene_trees.sh -- plan step 4, last part (workflow/scripts/comparative/scan_gene_trees.py) on hpc09:
#   1) prepare, one Slurm job (8 cores) that this script waits for: a DIAMOND database of all proteomes, then each
#      family's members and their 3 best hits in every genome -> <out>/gene_trees/<family>/input.faa, labels.tsv
#   2) tree, a Slurm array, one family per task (8 cores): MAFFT L-INS-i, trimAl -automated1, IQ-TREE 3, the recipe
#      of tpx2_tree_v2.sh
#   3) summarize once every tree has ended -> <out>/gene_trees/summary_gene_trees.txt and calls_tree.tsv
# Families: those in FAMILIES (comma-separated), plus those with gene-tree calls still open after reciprocal best hits
# (calls_rbh.tsv). MAFFT, trimAl and IQ-TREE 3 from the phylo env (envs/phylo.yaml), DIAMOND from the OrthoFinder
# env, python from the smk env.
#   FAMILIES=OG0012075,OG0002523,OG0013421 nohup setsid bash scripts/launchers/run_scan_gene_trees.sh \
#     > logs/gene_scan/gene_trees.log 2>&1 < /dev/null &
# Check:  squeue -u "$USER" -n gt_prep,gt_tree,gt_sum ; cat <out>/gene_trees/summary_gene_trees.txt

REPO=${REPO:-/netscratch/dep_mercier/grp_marques/Aaryan/reproducible_phd}
SMK=${SMK:-/netscratch/dep_mercier/grp_marques/Aaryan/micromamba_envs/smk}
PHYLO=${PHYLO:-/netscratch/dep_mercier/grp_marques/Aaryan/micromamba_envs/phylo}
CFG=config/gene_scan_analysis.yaml
trap 'echo "=== run_scan_gene_trees.sh ended (exit $?) $(date "+%F %T")"' EXIT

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
G=workflow/scripts/comparative/scan_gene_trees.py
echo "[$(date '+%F %T')] prepare: families ${FAMILIES:-none named} plus those of the open gene-tree calls (Slurm; waited for)"
J0=$($SB --wait -J gt_prep -c 8 --mem=32G -t 02:00:00 -o "$OUT/logs/%x_%j.out" \
     --wrap "$PY $G prepare --config $CFG --diamond $DM --threads 8 --families=${FAMILIES:-} --open-calls")
rc=$?
cat "$OUT/logs/gt_prep_${J0}.out" 2> /dev/null
[ "$rc" -eq 0 ] || { echo "prepare failed (exit $rc): nothing else started"; exit 1; }
N=$(grep -c . "$OUT/families.txt" 2> /dev/null)
[ "${N:-0}" -gt 0 ] || { echo "no family with at least 4 proteins: nothing else started"; exit 1; }
J1=$($SB -J gt_tree -c 8 --mem=32G -t 12:00:00 --array=1-"$N" -o "$OUT/logs/%x_%A_%a.out" \
     --wrap "F=\$(sed -n \"\${SLURM_ARRAY_TASK_ID}p\" $OUT/families.txt); $PY $G tree --config $CFG --family \$F --phylo-bin $PHYLO/bin --threads 8") || exit 1
echo "[$(date '+%F %T')] trees: array job $J1, $N families"
J2=$($SB -J gt_sum -c 1 --mem=8G -t 00:30:00 -d afterany:"$J1" -o "$OUT/logs/%x_%j.out" \
     --wrap "$PY $G summarize --config $CFG") || exit 1
echo "[$(date '+%F %T')] summary: job $J2, after the trees; then cat $OUT/summary_gene_trees.txt"
