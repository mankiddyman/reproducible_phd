#!/usr/bin/env bash
# launch_gene_scan.sh -- OrthoFinder v3 and GENESPACE on the gene scan's genomes (config/gene_scan.csv,
# workflow/rules/gene_scan.smk) through Slurm, once batch 3 has annotated its two genomes on gpu01
# (logs/expansion3/A1.ok: Ipomoea_cairica, Fragaria_vesca_T2T). Started in the background on hpc09 by
# gene_scan_setup.sh. Only the gene scan's rules may run (--allowed-rules), and a dry run checks that first, so a
# species whose annotation Snakemake would redo stops everything before any job is submitted.
#   OrthoFinder v3  results/comparative/gene_scan/orthofinder/Results_scan/   two whole-node jobs
#   GENESPACE       results/comparative/gene_scan/genespace/                  one whole-node job
# Both run at the same time; one failing does not stop the other.
# Markers in logs/gene_scan/: S.waiting, S.blocked (nothing started), S.ok | S.failed (a line per run).
# Start by hand: nohup setsid bash scripts/launchers/launch_gene_scan.sh > logs/gene_scan/watch.log 2>&1 < /dev/null &
# Finished jobs are not redone, so a restart continues where it stopped.

REPO=${REPO:-/netscratch/dep_mercier/grp_marques/Aaryan/reproducible_phd}
SMK=/netscratch/dep_mercier/grp_marques/Aaryan/micromamba_envs/smk
RUN=$REPO/logs/gene_scan
B3=$REPO/logs/expansion3
T_OF=results/comparative/gene_scan/orthofinder/Results_scan/Orthogroups/Orthogroups.tsv
T_GS=results/comparative/gene_scan/genespace/genespace.done
RULES="scan_proteome scan_orthofinder_trees scan_orthofinder scan_genespace_prep scan_genespace_run"
WAIT_S=${WAIT_S:-600}

cd "$REPO" || exit 1
mkdir -p "$RUN"
echo $$ > "$RUN/watch.pid"
export PATH="$SMK/bin:$PATH"   # conda/mamba for the orthofinder env come from the shell that started this
rm -f "$RUN/S.waiting" "$RUN/S.blocked" "$RUN/S.ok" "$RUN/S.failed"
log() { echo "[$(date '+%F %T')] $*"; }
stop() { echo "$2" > "$RUN/$1"; rm -f "$RUN/S.waiting" "$RUN/watch.pid"; log "$1: $2"; exit 1; }
SPECIES=$(awk -F, 'NR > 1 && length($1) > 0 { print $1 }' config/gene_scan.csv)
N_SP=$(echo $SPECIES | wc -w)

# ---- wait for batch 3's annotation (checked every 10 minutes, for at most 7 days) ----
log "waiting for $B3/A1.ok"
echo "since $(date '+%F %T'): waiting for $B3/A1.ok (Ipomoea_cairica and Fragaria_vesca_T2T annotated on gpu01)" > "$RUN/S.waiting"
waited=0
until [ -e "$B3/A1.ok" ]; do
  [ -e "$B3/A1.failed" ] && stop S.failed "not started: batch 3's annotation failed ($(cat "$B3/A1.failed")). Fix it on gpu01, then restart this watcher."
  grep -q '^FAIL' "$B3/A.preflight" 2> /dev/null \
    && stop S.failed "not started: the gpu01 preflight failed ($(head -n 1 "$B3/A.preflight")). Start launch_batch_gpu01.sh again, then this watcher."
  [ "$waited" -ge 604800 ] && stop S.failed "gave up after 7 days without $B3/A1.ok"
  sleep "$WAIT_S"; waited=$((waited + WAIT_S))
done
rm -f "$RUN/S.waiting"
miss=$(for s in $SPECIES; do for f in results/$s/annotation/final/$s.final.proteins.fa results/$s/annotation/final/$s.final.gff3; do
         [ -s "$f" ] || echo "$s"; done; done | sort -u | tr '\n' ' ')
[ -z "$miss" ] || stop S.blocked "not started: no final proteome or GFF3 for: $miss"

# ---- dry run: the gene scan's rules and nothing else ----
snakemake "$T_OF" "$T_GS" --profile profiles/slurm --allowed-rules $RULES -n > "$RUN/S.dryrun.txt" 2>&1
rc=$?
planned=$(awk '/^(local)?rule [A-Za-z0-9_]+:/ { r = $2; sub(/:$/, "", r); n[r]++ } END { for (r in n) print r }' "$RUN/S.dryrun.txt" | sort | tr '\n' ' ')
unexpected=$(for r in $planned; do case " $RULES " in *" $r "*) ;; *) echo "$r" ;; esac; done)
if [ "$rc" -ne 0 ] || [ -n "$unexpected" ]; then
  stop S.blocked "$(echo "not started: the dry run (exit $rc) planned: ${planned:-nothing}; allowed: $RULES"
                    echo "last lines of $RUN/S.dryrun.txt:"; tail -n 25 "$RUN/S.dryrun.txt")"
fi

# ---- both runs through Slurm ----
log "$N_SP genomes; submitting through Slurm: ${planned:-nothing, the outputs exist}"
# one retry, not the profile's three: a deterministic failure would otherwise cost up to 4 x 4 days
snakemake "$T_OF" "$T_GS" --profile profiles/slurm --restart-times 1 --allowed-rules $RULES > "$RUN/S.snakemake.log" 2>&1
rc=$?

if [ -s "$T_OF" ]; then
  n_col=$(head -n 1 "$T_OF" | awk -F'\t' '{ print NF - 1 }')
  if grep -q 'WITHOUT the declared species tree' logs/gene_scan/orthofinder.log 2> /dev/null; then
    tree="OrthoFinder's own STRIDE-rooted tree: it did not complete with -s (logs/gene_scan/orthofinder.log)"
  else
    tree="the declared tree, config/gene_scan_species_tree.txt"
  fi
  of="OrthoFinder: $(($(wc -l < "$T_OF") - 1)) orthogroups, $n_col of $N_SP species, species tree: $tree. $T_OF"
else
  n_col=0; of="OrthoFinder: no Orthogroups.tsv (logs/gene_scan/orthofinder_trees.log, logs/gene_scan/orthofinder.log)"
fi
if [ -e "$T_GS" ]; then
  gs="GENESPACE: done. results/comparative/gene_scan/genespace/ (syntenicHits/, results/, riparian/, riparian_plot_white.pdf)"
else
  gs="GENESPACE: not done (logs/gene_scan/genespace.log)"
fi
if [ "$rc" -eq 0 ] && [ "$n_col" = "$N_SP" ] && [ -e "$T_GS" ]; then
  printf '%s\n%s\n%s\n' "finished $(date '+%F %T')" "$of" "$gs" > "$RUN/S.ok"
else
  printf '%s\n%s\n%s\n' "snakemake exit $rc, $(date '+%F %T') ($RUN/S.snakemake.log)" "$of" "$gs" > "$RUN/S.failed"
fi
rm -f "$RUN/watch.pid"
log "finished (snakemake exit $rc)"
