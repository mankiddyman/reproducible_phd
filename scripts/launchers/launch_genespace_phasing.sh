#!/usr/bin/env bash
# launch_genespace_phasing.sh -- the phasing's GENESPACE from scratch, through Slurm (config/genespace.csv,
# workflow/rules/synteny.smk). First use: D. paradoxa on chr1_hap2 + chr2_hap1 + chr3-6_hap1 instead of hap1, so
# that every chromosome arm goes in once (hap1 alone holds arm P twice and arm Q not at all; DR/DR00b_doubled_arms.R).
#   1. stops if DR00b found an arm in twice in any other species: one run should fix them all
#   2. moves the August run aside, whole, as OLD: nothing is deleted. The new run needs a clean folder, because
#      GENESPACE reuses an existing OrthoFinder run whenever the genome names match, whatever chromosomes it holds
#   3. dry run: only genespace_prep and genespace_run may be planned
#   4. runs them and checks what went in: paradoxa's six chromosomes, and the other species' genes against OLD
# Markers in logs/genespace/: pid while it runs, then ok or failed (one line each, with the reason).
# Start: nohup setsid bash scripts/launchers/launch_genespace_phasing.sh > logs/genespace/launch.log 2>&1 < /dev/null &
# Starting it again after a failure continues where it stopped. To go back to the old run instead: delete
# results/comparative/genespace, move OLD there and revert the commit that changed config/genespace.csv.
REPO=${REPO:-/netscratch/dep_mercier/grp_marques/Aaryan/reproducible_phd}
SMK=/netscratch/dep_mercier/grp_marques/Aaryan/micromamba_envs/smk
GS=results/comparative/genespace
OLD=results/comparative/genespace_2026-08_paradoxa_hap1
TWICE=results/comparative/subgenome_prototype/DR/out/DR00b_doubled_arms.csv
WANT="chr1_hap2 chr2_hap1 chr3_hap1 chr4_hap1 chr5_hap1 chr6_hap1"
RULES="genespace_prep genespace_run"
RUN=logs/genespace

cd "$REPO" || exit 1
mkdir -p "$RUN"
export PATH="$SMK/bin:$PATH"
log() { echo "[$(date '+%F %T')] $*"; }
stop() { log "STOPPED: $*"; echo "$*" > "$RUN/failed"; rm -f "$RUN/pid"; exit 1; }
moved=""
back() { if [ -n "$moved" ] && [ ! -e "$GS/results" ]; then rm -rf "$GS"; mv "$OLD" "$GS" && log "August run moved back"; fi; }
if [ -s "$RUN/pid" ] && kill -0 "$(cat "$RUN/pid")" 2> /dev/null; then log "already running (pid $(cat "$RUN/pid"))"; exit 1; fi
echo $$ > "$RUN/pid"; rm -f "$RUN/ok" "$RUN/failed"

# 1. is paradoxa the only species with an arm in twice?
[ -s "$TWICE" ] || stop "no $TWICE: run DR/DR00b_doubled_arms.R first"
other=$(awk -F, 'NR > 1 && $1 != "paradoxa" { print $1 }' "$TWICE" | sort -u | tr '\n' ' ')
[ -z "$other" ] || stop "DR00b found an arm in twice in: $other-> choose their chromosomes in config/genespace.csv first"

# 2. the August run aside
if [ -d "$GS" ] && [ ! -e "$OLD" ]; then
  mv "$GS" "$OLD" || stop "could not move $GS to $OLD"
  moved=yes
  log "August run moved to $OLD"
elif [ -d "$GS" ]; then
  log "restart: $OLD is there already, $GS is continued"
fi

# 3. dry run
snakemake "$GS/results" --profile profiles/slurm --allowed-rules $RULES -n > "$RUN/dryrun.txt" 2>&1
rc=$?
planned=$(awk '/^(local)?rule [A-Za-z0-9_]+:/ { r = $2; sub(/:$/, "", r); n[r]++ } END { for (r in n) print r " x" n[r] }' "$RUN/dryrun.txt" | sort | tr '\n' ' ')
[ "$rc" -eq 0 ] || { tail -n 25 "$RUN/dryrun.txt"; back; stop "the dry run failed (exit $rc), nothing submitted: $RUN/dryrun.txt"; }
for r in $(echo "$planned" | tr ' ' '\n' | grep -v '^x'); do
  case " $RULES " in *" $r "*) ;; *) back; stop "the dry run plans $r, nothing submitted: $RUN/dryrun.txt" ;; esac
done
log "planned: ${planned:-nothing, the outputs exist}"

# 4. run and check
log "submitting; progress in $RUN/snakemake.log and $RUN/run.log"
snakemake "$GS/results" --profile profiles/slurm --restart-times 1 --allowed-rules $RULES > "$RUN/snakemake.log" 2>&1
rc=$?
CB=$GS/results/combBed.txt
[ "$rc" -eq 0 ] && [ -s "$CB" ] || stop "GENESPACE did not finish (snakemake exit $rc): $RUN/run.log, $RUN/snakemake.log"
got=$(awk -F'\t' 'NR > 1 && $8 == "Drosera_paradoxa" { print $1 }' "$CB" | sort -u | tr '\n' ' ')
[ "$got" = "$WANT " ] || stop "paradoxa went in with: $got(expected: $WANT)"
same=0; changed=""
for f in "$OLD"/bed/*.bed; do
  sp=$(basename "$f" .bed); [ "$sp" = Drosera_paradoxa ] && continue
  if cmp -s "$f" "$GS/bed/$sp.bed" && cmp -s "$OLD/peptide/$sp.fa" "$GS/peptide/$sp.fa"; then same=$((same + 1)); else changed="$changed $sp"; fi
done
n_old=$(wc -l < "$OLD/bed/Drosera_paradoxa.bed"); n_new=$(wc -l < "$GS/bed/Drosera_paradoxa.bed")
msg="finished $(date '+%F %T'): paradoxa on $got($n_new transcripts, $n_old before); input of $same other species identical to August${changed:+; CHANGED:$changed}"
echo "$msg" > "$RUN/ok"; rm -f "$RUN/pid"
log "$msg"
