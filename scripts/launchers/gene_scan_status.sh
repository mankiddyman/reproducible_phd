#!/usr/bin/env bash
# gene_scan_status.sh -- where the gene scan run stands: OrthoFinder v3 + GENESPACE on the 21 genomes (gene_scan.smk),
# submitted through Slurm by launch_gene_scan.sh (the "watcher") on hpc09.
#   bash scripts/launchers/gene_scan_status.sh        (a few seconds; reads only, changes nothing)
# Shows the watcher and its Snakemake, a waiting relaunch_gene_scan.sh, the markers (S.waiting, S.blocked, S.ok,
# S.failed), progress, failed job attempts with their logs, the outputs so far, the last line of the OrthoFinder and
# GENESPACE logs, the run's Slurm jobs (rule in the last column), and a VERDICT line.
# Use this rather than "cat logs/gene_scan/S.*", the line gene_scan_setup.sh prints: that also prints
# S.dryrun.txt and S.snakemake.log in full.

REPO=${REPO:-/netscratch/dep_mercier/grp_marques/Aaryan/reproducible_phd}
cd "$REPO" || exit 1
G=logs/gene_scan
LOG=$G/S.snakemake.log
OUT=results/comparative/gene_scan
ME=${USER:-$(id -un)}
NSP=$(awk -F, 'NR > 1 && length($1) > 0' config/gene_scan.csv | wc -l)

# the watcher's processes can only be seen from the login node it was started on
HOST=$(grep -m 1 '^host: ' "$LOG" 2> /dev/null | cut -d' ' -f2); HOST=${HOST%%.*}
if [ -n "$HOST" ] && [ "$HOST" != "$(hostname -s)" ]; then
  echo "VERDICT: the watcher runs on $HOST and this is $(hostname -s): run this on $HOST"; exit 0
fi
alive() { [ -n "$1" ] && ps -p "$1" > /dev/null 2>&1; }
P=$(cat "$G/watch.pid" 2> /dev/null)
if alive "$P"; then W="running (pid $P)"; else W="not running"; fi
RL=$(cat "$G/relaunch.pid" 2> /dev/null)
RLS=""; alive "$RL" && RLS="waiting (pid $RL): starts the watcher again once the current round ends"
S=$(pgrep -u "$ME" -f 'snakemake results/comparative/gene_scan' | head -n 1)
RID=$(grep -o 'SLURM run ID: [0-9a-f-]*' "$LOG" 2> /dev/null | tail -n 1 | cut -d' ' -f4)
NQ=0; [ -n "$RID" ] && NQ=$(squeue -u "$ME" -h -n "$RID" 2> /dev/null | wc -l)
SN="not running"; [ -n "$S" ] && SN="running (pid $S)"
echo "== watcher: $W; its Snakemake: $SN; Slurm jobs of this round: $NQ"
[ -n "$RLS" ] && echo "== relaunch: $RLS"
for m in S.waiting S.blocked S.ok S.failed; do
  [ -e "$G/$m" ] && { echo "== $m"; sed 's/^/   /' "$G/$m"; }
done
echo "== progress of this round: $(grep -E 'of [0-9]+ steps \(' "$LOG" 2> /dev/null | tail -n 1 | sed 's/^ *//')"
NE=$(grep -c '^Error in rule' "$LOG" 2> /dev/null); NE=${NE:-0}
echo "== failed job attempts in this round: $NE (each job is retried once)"
awk '/^Error in rule/ { r = $4; sub(/:$/, "", r) } /^ *log: / && r { l = $2; sub(/,$/, "", l); print "   " r ": " l; r = "" }' "$LOG" 2> /dev/null | sort -u | head -n 10
cnt() { ls "$1" 2> /dev/null | grep -c "$2"; }
# a step is done when its rule wrote its closing line (OrthoFinder writes Orthogroups.tsv long before it ends)
step() { if grep -q "$2" "$G/$1.log" 2> /dev/null; then echo done; elif [ -e "$3" ]; then echo "started"; else echo "not yet"; fi; }
echo "== outputs: OrthoFinder inputs $(cnt $OUT/orthofinder_input '\.fa$')/$NSP; GENESPACE beds $(cnt $OUT/genespace/bed '\.bed$')/$NSP, peptides $(cnt $OUT/genespace/peptide '\.fa$')/$NSP"
# GENESPACE: genespace.done holds its completion line, with the steps it skipped (run_genespace_scan.R)
GSD="not done"; [ -e $OUT/genespace/genespace.done ] && GSD="done $(sed 's/^=== genespace complete === *//' $OUT/genespace/genespace.done)"
NSK=$(grep -c 'SKIPPED' "$G/genespace.log" 2> /dev/null); NSK=${NSK:-0}
[ "$NSK" -gt 0 ] && [ "$GSD" = "not done" ] && GSD="not done; $NSK step(s) skipped so far (grep SKIPPED $G/genespace.log)"
echo "   OrthoFinder gene trees: $(step orthofinder_trees '=== orthofinder trees done' $OUT/orthofinder/Results_scan_trees); OrthoFinder from the trees: $(step orthofinder '=== orthofinder done' $OUT/orthofinder/Results_scan); GENESPACE: $GSD"
for l in orthofinder_trees orthofinder genespace; do
  [ -s "$G/$l.log" ] && echo "   last line of $G/$l.log: $(tail -n 1 "$G/$l.log" | cut -c1-150)"
done
echo "== Slurm jobs of this round (rule in the last column):"
if [ "$NQ" -gt 0 ]; then squeue -u "$ME" -n "$RID" -o '%.10i %.8T %.11M %.22R  %k' | head -n 25; else echo "   none"; fi
# a pending job is normal while it waits for Resources or Priority (the big jobs each need a whole free node)
ODD=""; [ "$NQ" -gt 0 ] && ODD=$(squeue -u "$ME" -h -n "$RID" -t PD -o '%R' | grep -v -E '^\((Resources|Priority|None|Dependency|BeginTime)\)$' | sort -u | tr '\n' ' ')

if [ -e "$G/S.ok" ]; then V="finished (S.ok above)"
elif [ -n "$RLS" ]; then V="running properly: leave it (this round carries on; the relaunch then resubmits what is left)"
elif [ -e "$G/S.failed" ] || [ -e "$G/S.blocked" ]; then V="stopped (marker above): paste me this output"
elif [ -n "$S" ] || [ "$W" != "not running" ]; then
  if [ "$NE" -gt 0 ]; then V="running; $NE job attempt(s) failed (above), the rest carries on: paste me this output when convenient"
  else V="running properly: leave it"; fi
  [ "$W" = "not running" ] && V="$V (but the watcher itself is gone, so no S.ok or S.failed will be written at the end)"
elif [ ! -e "$LOG" ]; then V="nothing has been submitted yet (no $LOG): run scripts/launchers/gene_scan_setup.sh"
else V="neither the watcher nor its Snakemake is running and there is no marker ($NQ Slurm jobs of the run left): paste me this output"; fi
[ -n "$ODD" ] && V="$V; a job is pending for an unusual reason: $ODD"
echo "VERDICT: $V"
