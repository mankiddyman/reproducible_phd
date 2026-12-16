#!/usr/bin/env bash
# run_scan_genome_check.sh -- plan step 4 (workflow/scripts/comparative/scan_genome_check.py) on hpc09, once steps 2-3
# have written the candidates (results/comparative/gene_scan/analysis/main/candidates.tsv):
#   1) prepare: the miniprot queries for each genome (login node, about a minute)
#   2) search: miniprot on each genome through Slurm, the smallest genome first as the timing run; the others start
#      when it has finished cleanly (if it fails, they are cancelled)
#   3) call: the verdicts once the last search has ended (calls.tsv, families.tsv, controls.tsv and
#      summary_genome_check.txt in <out>/genome_check/)
# miniprot from the phylo env (as tpxl6_miniprot.sh), python from the smk env. Each search job: 8 cores, 64 GB, at
# most 6 h (miniprot's index needs about 5.5 bytes per base: about 17 GB for a 3 Gb assembly; it runs three times per
# sequence file, with intron windows of 200, 10 and 2 kb).
# Run from anywhere on hpc09:  bash scripts/launchers/run_scan_genome_check.sh
# With --after-rerun it first waits (in the background) for rerun_scan_orthofinder.sh to finish steps 2-3:
#   nohup setsid bash scripts/launchers/run_scan_genome_check.sh --after-rerun > logs/gene_scan/genome_check.log 2>&1 < /dev/null &
# It starts on logs/gene_scan/R.ok, gives up on R.failed or after 3 days.
# Check:  squeue -u "$USER" -n gc_first,gc_search,gc_call ; cat <out>/genome_check/summary_genome_check.txt

REPO=${REPO:-/netscratch/dep_mercier/grp_marques/Aaryan/reproducible_phd}
SMK=${SMK:-/netscratch/dep_mercier/grp_marques/Aaryan/micromamba_envs/smk}
PHYLO=${PHYLO:-/netscratch/dep_mercier/grp_marques/Aaryan/micromamba_envs/phylo}
CFG=config/gene_scan_analysis.yaml
trap 'echo "=== run_scan_genome_check.sh ended (exit $?) $(date "+%F %T")"' EXIT

cd "$REPO" || exit 1
if [ "${1:-}" = "--after-rerun" ]; then
  G=logs/gene_scan
  echo "[$(date '+%F %T')] waiting for $G/R.ok (the OrthoFinder rerun, then steps 2-3); checking every ${POLL_S:-120} s"
  waited=0
  until [ -e "$G/R.ok" ]; do
    [ -e "$G/R.failed" ] && { echo "[$(date '+%F %T')] the rerun failed, step 4 not started: $(cat "$G/R.failed")"; exit 1; }
    [ "$waited" -ge 259200 ] && { echo "[$(date '+%F %T')] no R.ok after 3 days: step 4 not started"; exit 1; }
    sleep "${POLL_S:-120}"; waited=$((waited + ${POLL_S:-120}))
  done
  echo "[$(date '+%F %T')] $(cat "$G/R.ok")"
  echo "[$(date '+%F %T')] starting step 4"
fi
PY=$SMK/bin/python3
MP=$PHYLO/bin/miniprot
[ -x "$MP" ] || { echo "no miniprot at $MP: create the env from envs/phylo.yaml"; exit 1; }
OUT=$(sed -n 's/^out: *//p' "$CFG" | sed 's/ *#.*//')/genome_check
"$PY" workflow/scripts/comparative/scan_genome_check.py prepare --config "$CFG" || exit 1
mkdir -p "$OUT/logs"

# genomes with a _chr.fa and at least one query, smallest first
awk -F'\t' 'NR > 1 && $2 != "" && $4 > 0 { print $5 "\t" $1 }' "$OUT/genomes.tsv" | sort -n | cut -f2 \
  > "$OUT/search_order.txt"
N=$(wc -l < "$OUT/search_order.txt")
[ "$N" -gt 0 ] || { echo "no genome to search"; exit 1; }
SB="sbatch --parsable -A grp_marques -p normal --exclude=hpc15"
SEARCH="$PY workflow/scripts/comparative/scan_genome_check.py search --config $CFG --threads 8 --miniprot $MP"
FIRST=$(head -n 1 "$OUT/search_order.txt")
J1=$($SB -J gc_first -c 8 --mem=64G -t 06:00:00 -o "$OUT/logs/%x_%j.out" --wrap "$SEARCH --species $FIRST") || exit 1
echo "timing run: $FIRST, job $J1"
DEP=$J1
if [ "$N" -gt 1 ]; then
  J2=$($SB -J gc_search -c 8 --mem=64G -t 06:00:00 --array=2-"$N" -d afterok:"$J1" --kill-on-invalid-dep=yes \
       -o "$OUT/logs/%x_%A_%a.out" \
       --wrap "SP=\$(sed -n \"\${SLURM_ARRAY_TASK_ID}p\" $OUT/search_order.txt); $SEARCH --species \$SP") || exit 1
  echo "the other $((N - 1)) genomes: array job $J2, started once $FIRST has finished cleanly"
  DEP=$J2
fi
J3=$($SB -J gc_call -c 1 --mem=16G -t 01:00:00 -d afterany:"$DEP" -o "$OUT/logs/%x_%j.out" \
     --wrap "$PY workflow/scripts/comparative/scan_genome_check.py call --config $CFG") || exit 1
echo "calls: job $J3, after the last search; then cat $OUT/summary_genome_check.txt"
