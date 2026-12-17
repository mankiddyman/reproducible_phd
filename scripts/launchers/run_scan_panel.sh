#!/usr/bin/env bash
# run_scan_panel.sh -- plan step 5 (workflow/scripts/comparative/scan_panel.py) on hpc09:
#   1) prepare, one Slurm job (8 cores) that this script waits for: DIAMOND databases of the 21 proteomes and the
#      Arabidopsis proteome, the panel genes' members (two rounds of region-aware reciprocal best hits), the
#      references and miniprot queries per genome -> <out>/panel/members.tsv, references.tsv, queries/, genomes.tsv
#   2) search, a Slurm array, one genome per task (8 cores, 64 GB): miniprot --trans with intron windows of 200, 10 and
#      2 kb on _chr.fa and, unless it is a copy of _chr.fa, the unplaced/debris file
#   3) call once every search has ended (8 cores): owners of the alignments (DIAMOND), loci, chimeric N-termini,
#      calls, the positive controls, the figure -> <out>/panel/summary_panel.txt, calls.tsv, panel.png
# The panel and the expected published calls are config/gene_scan_panel.csv and config/gene_scan_panel_controls.csv,
# committed before this runs. miniprot from the phylo env (envs/phylo.yaml), DIAMOND from the OrthoFinder env, python
# from the smk env.
#   nohup setsid bash scripts/launchers/run_scan_panel.sh > logs/gene_scan/panel.log 2>&1 < /dev/null &
#   CALL_ONLY=1 bash scripts/launchers/run_scan_panel.sh    (step 3 only, on the searches already there)
# Check:  squeue -u "$USER" -n pn_prep,pn_search,pn_call ; cat <out>/panel/summary_panel.txt

REPO=${REPO:-/netscratch/dep_mercier/grp_marques/Aaryan/reproducible_phd}
SMK=${SMK:-/netscratch/dep_mercier/grp_marques/Aaryan/micromamba_envs/smk}
PHYLO=${PHYLO:-/netscratch/dep_mercier/grp_marques/Aaryan/micromamba_envs/phylo}
CFG=config/gene_scan_analysis.yaml
trap 'echo "=== run_scan_panel.sh ended (exit $?) $(date "+%F %T")"' EXIT

cd "$REPO" || exit 1
PY=$SMK/bin/python3
MP=$PHYLO/bin/miniprot
[ -x "$MP" ] || { echo "no miniprot at $MP: create the env from envs/phylo.yaml"; exit 1; }
DM=$(readlink -f "$(ls -d .snakemake/conda/*/bin/diamond 2> /dev/null | head -n 1)")
[ -x "$DM" ] || { echo "no diamond in .snakemake/conda/*/bin"; exit 1; }
OUT=$(sed -n 's/^out: *//p' "$CFG" | sed 's/ *#.*//')/panel
mkdir -p "$OUT/logs"
SB="sbatch --parsable -A grp_marques -p normal --exclude=hpc15"
P=workflow/scripts/comparative/scan_panel.py
if [ "${CALL_ONLY:-0}" = "1" ]; then             # CALL_ONLY=1: the calls again, on the last run's searches
  J2=$($SB -J pn_call -c 8 --mem=32G -t 04:00:00 -o "$OUT/logs/%x_%j.out" \
       --wrap "$PY $P call --config $CFG --diamond $DM --threads 8") || exit 1
  echo "[$(date '+%F %T')] call only: job $J2 (the searches of the last run are reused); then cat $OUT/summary_panel.txt"
  exit 0
fi
echo "[$(date '+%F %T')] prepare: members, references and queries (Slurm; waited for)"
J0=$($SB --wait -J pn_prep -c 8 --mem=32G -t 02:00:00 -o "$OUT/logs/%x_%j.out" \
     --wrap "$PY $P prepare --config $CFG --diamond $DM --threads 8")
rc=$?
cat "$OUT/logs/pn_prep_${J0}.out" 2> /dev/null
[ "$rc" -eq 0 ] || { echo "prepare failed (exit $rc): nothing else started"; exit 1; }
# genomes with a _chr.fa and at least one query, smallest first
awk -F'\t' 'NR > 1 && $2 != "" && $4 > 0 { print $5 "\t" $1 }' "$OUT/genomes.tsv" | sort -n | cut -f2 \
  > "$OUT/search_order.txt"
N=$(grep -c . "$OUT/search_order.txt")
[ "${N:-0}" -gt 0 ] || { echo "no genome to search"; exit 1; }
J1=$($SB -J pn_search -c 8 --mem=64G -t 06:00:00 --array=1-"$N" -o "$OUT/logs/%x_%A_%a.out" \
     --wrap "SP=\$(sed -n \"\${SLURM_ARRAY_TASK_ID}p\" $OUT/search_order.txt); $PY $P search --config $CFG --species \$SP --threads 8 --miniprot $MP") || exit 1
echo "[$(date '+%F %T')] search: array job $J1, $N genomes"
J2=$($SB -J pn_call -c 8 --mem=32G -t 04:00:00 -d afterany:"$J1" -o "$OUT/logs/%x_%j.out" \
     --wrap "$PY $P call --config $CFG --diamond $DM --threads 8") || exit 1
echo "[$(date '+%F %T')] call: job $J2, after the searches; then cat $OUT/summary_panel.txt"
