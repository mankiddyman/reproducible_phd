#!/usr/bin/env bash
# rerun_scan_orthofinder.sh -- OrthoFinder's second job of the gene scan again (rule scan_orthofinder in
# workflow/rules/gene_scan.smk: -fst with the declared species tree, then a clade check), then plan steps 2 and 3 on
# its output (scan_events.py, scan_tiers.py). The first run's HOGs were built on OrthoFinder's own unrooted tree:
# OrthoFinder 3.1.5 ignored -s with -fgt (found 2026-12-16). The gene trees (Results_scan_trees, the 120-thread job)
# are reused; a dry run checks that scan_orthofinder is the only rule that will run.
# A running gene scan watcher (launch_gene_scan.sh, GENESPACE) or a waiting relaunch_gene_scan.sh finishes first,
# so the two never run Snakemake on the same outputs at once. Started in the background on hpc09:
#   nohup setsid bash scripts/launchers/rerun_scan_orthofinder.sh > logs/gene_scan/rerun_of.log 2>&1 < /dev/null &
# Markers in logs/gene_scan/: rerun_of.pid while it runs, then R.ok (where the outputs are) or R.failed (why).
# Before the old results are replaced, their species tree, Log.txt and job log go to logs/gene_scan/fgt_ignored_tree/.

REPO=${REPO:-/netscratch/dep_mercier/grp_marques/Aaryan/reproducible_phd}
SMK=${SMK:-/netscratch/dep_mercier/grp_marques/Aaryan/micromamba_envs/smk}
POLL_S=${POLL_S:-120}
G=logs/gene_scan
RES=results/comparative/gene_scan/orthofinder/Results_scan
T_OF=$RES/Orthogroups/Orthogroups.tsv
CFG=config/gene_scan_analysis.yaml
SMK_ARGS="--profile profiles/slurm --forcerun scan_orthofinder --allowed-rules scan_orthofinder"

cd "$REPO" || exit 1
mkdir -p "$G"
export PATH="$SMK/bin:$PATH"   # conda/mamba for the orthofinder env come from the shell that started this
echo $$ > "$G/rerun_of.pid"
rm -f "$G/R.ok" "$G/R.failed"
log() { echo "[$(date '+%F %T')] $*"; }
fail() { echo "$*" > "$G/R.failed"; rm -f "$G/rerun_of.pid"; log "R.failed: $*"; exit 1; }
busy() {
  local f p
  for f in watch.pid relaunch.pid; do
    p=$(cat "$G/$f" 2> /dev/null)
    if [ -n "$p" ] && kill -0 "$p" 2> /dev/null; then echo "$f: pid $p"; return 0; fi
  done
  return 1
}

# ---- 1) the gene scan watcher (GENESPACE) and any waiting relaunch finish first ----
if b=$(busy); then
  log "waiting for the gene scan watcher to finish ($b); checking every ${POLL_S} s"
  while busy > /dev/null; do sleep "$POLL_S"; done
  log "the watcher has finished: $(head -n 1 "$G/S.ok" 2> /dev/null || head -n 1 "$G/S.failed" 2> /dev/null)"
fi

# ---- 2) keep the record of the run that ignored the declared tree, and how long that job took ----
if [ -d "$RES" ] && ! grep -q "clades checked" "$G/orthofinder.log" 2> /dev/null; then
  mkdir -p "$G/fgt_ignored_tree"
  cp -p "$RES/Species_Tree/SpeciesTree_rooted_node_labels.txt" "$RES/Log.txt" "$G/fgt_ignored_tree/" 2> /dev/null
  cp -p "$G/orthofinder.log" "$G/fgt_ignored_tree/orthofinder.log" 2> /dev/null
  log "kept the old run's species tree, Log.txt and job log in $G/fgt_ignored_tree/"
  T=$(sed 's/\x1b\[[0-9;]*m//g' "$G/orthofinder.log" 2> /dev/null | grep -oE '^[0-9]{4}-[0-9]{2}-[0-9]{2} [0-9]{2}:[0-9]{2}:[0-9]{2}')
  [ -n "$T" ] && log "that job ran from $(echo "$T" | head -n 1) to $(echo "$T" | tail -n 1); the rerun should take about as long"
fi

# ---- 3) dry run: scan_orthofinder and nothing else ----
snakemake "$T_OF" $SMK_ARGS -n > "$G/R.dryrun.txt" 2>&1
rc=$?
planned=$(awk '/^(local)?rule [A-Za-z0-9_]+:/ { r = $2; sub(/:$/, "", r); n[r]++ } END { for (r in n) print r }' \
          "$G/R.dryrun.txt" | sort | tr '\n' ' ')
[ "$rc" -eq 0 ] && [ "$planned" = "scan_orthofinder " ] \
  || fail "not started: the dry run (exit $rc) planned '${planned:-nothing}' instead of scan_orthofinder alone; see $G/R.dryrun.txt"

# ---- 4) OrthoFinder's second job through Slurm (whole node, as in the profile) ----
log "submitting scan_orthofinder through Slurm (-fst with the declared tree, then the clade check)"
snakemake "$T_OF" $SMK_ARGS --restart-times 0 > "$G/R.snakemake.log" 2>&1
rc=$?
if [ "$rc" -ne 0 ] || [ ! -s "$T_OF" ] || ! grep -q "clades checked" "$G/orthofinder.log" 2> /dev/null; then
  fail "OrthoFinder's job failed (snakemake exit $rc): see $G/R.snakemake.log and the end of $G/orthofinder.log"
fi
log "$(grep -m 1 '^species tree OK' "$G/orthofinder.log")"

# ---- 5) plan steps 2 and 3 on the new HOGs (about a minute on the login node) ----
PY=$SMK/bin/python3
log "plan step 2: scan_events.py"
"$PY" workflow/scripts/comparative/scan_events.py --config "$CFG" > "$G/R.scan_events.txt" 2>&1 \
  || fail "scan_events.py failed: see $G/R.scan_events.txt"
log "plan step 3: scan_tiers.py"
"$PY" workflow/scripts/comparative/scan_tiers.py --config "$CFG" > "$G/R.scan_tiers.txt" 2>&1 \
  || fail "scan_tiers.py failed: see $G/R.scan_tiers.txt"
OUT=$(sed -n 's/^out: *//p' "$CFG" | sed 's/ *#.*//')
echo "finished $(date '+%F %T'): $G/R.scan_events.txt, $G/R.scan_tiers.txt; figure $OUT/main/tiers.png" > "$G/R.ok"
rm -f "$G/rerun_of.pid"
log "R.ok: $(cat "$G/R.ok")"
