#!/usr/bin/env bash
# relaunch_gene_scan.sh -- starts the gene scan watcher (launch_gene_scan.sh) again once the current one has finished,
# so whatever is left (GENESPACE after the 2026-12-15 module failure; any job that failed) is submitted again with
# the code as it is now. Finished jobs are not redone. Started in the background on hpc09:
#   nohup setsid bash scripts/launchers/relaunch_gene_scan.sh > logs/gene_scan/relaunch.log 2>&1 < /dev/null &
# While it waits, logs/gene_scan/relaunch.pid holds its pid (gene_scan_status.sh reports it). Before the new round
# overwrites them, the finished round's logs and markers are kept as logs/gene_scan/round<N>.<file>.
# If the current round finished everything (S.ok), nothing is started.

REPO=${REPO:-/netscratch/dep_mercier/grp_marques/Aaryan/reproducible_phd}
cd "$REPO" || exit 1
G=logs/gene_scan
log() { echo "[$(date '+%F %T')] $*"; }
echo $$ > "$G/relaunch.pid"
OLD=$(cat "$G/watch.pid" 2> /dev/null)
if [ -n "$OLD" ] && kill -0 "$OLD" 2> /dev/null; then
  log "waiting for the current watcher (pid $OLD) to finish; checking every ${POLL_S:-120} s"
  while kill -0 "$OLD" 2> /dev/null; do sleep "${POLL_S:-120}"; done
fi
log "the current watcher has finished"
N=1; while ls "$G"/round$N.* > /dev/null 2>&1; do N=$((N + 1)); done
for f in S.snakemake.log S.dryrun.txt watch.log S.ok S.failed S.blocked genespace.log orthofinder.log orthofinder_trees.log; do
  [ -e "$G/$f" ] && cp -p "$G/$f" "$G/round$N.$f"
done
log "logs of that round kept as $G/round$N.*"
if [ -e "$G/S.ok" ]; then
  log "it finished everything (S.ok): nothing to start"
  rm -f "$G/relaunch.pid"
  exit 0
fi
log "starting the watcher again (round $((N + 1)))"
rm -f "$G/relaunch.pid"
exec bash scripts/launchers/launch_gene_scan.sh
