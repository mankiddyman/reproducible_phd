#!/usr/bin/env bash
# expansion2_status.sh -- where the 2026-12 expansion (batch 2) stands: stage A on gpu01 (annotation + FANTASIA),
# stage B on hpc09/Slurm (OrthoFinder on every species of annotation.csv), stage C on hpc09/Slurm (compleasm on the
# frozen genomes). Reads logs/expansion2/ and results/ only; takes a few seconds.
#   bash scripts/launchers/expansion2_status.sh
REPO=/netscratch/dep_mercier/grp_marques/Aaryan/reproducible_phd
RUN=$REPO/logs/expansion2
cd "$REPO" || exit 1
NEW=$(tr -s ' \n' ' ' < "$RUN/new_species.txt" 2>/dev/null)

echo "== markers"
for m in A.preflight A1.ok A1.failed A2.ok A2.failed B.blocked B.ok B.failed C.lineage C.ok C.failed; do
  [ -e "$RUN/$m" ] && { echo "-- $m ($(date -r "$RUN/$m" '+%F %T'))"; sed 's/^/   /' "$RUN/$m" | head -n 8; }
done
echo "== progress (last 'steps done' line of each Snakemake run)"
for l in A1 A2 B C; do
  f=$RUN/$l.snakemake.log
  [ -s "$f" ] && echo "   $l: $(grep -E '[0-9]+ of [0-9]+ steps' "$f" | tail -n 1)   errors: $(grep -c '^Error' "$f")   (updated $(date -r "$f" '+%F %T'))"
done
echo "== new species: frozen genome / final proteome / FANTASIA"
for s in $NEW; do
  c=results/$s/assembly_final/external_collapsed/${s}_chr.fa
  p=results/$s/annotation/final/$s.final.proteins.fa
  g=results/$s/annotation/function/fantasia/$s.results.csv
  printf "   %-26s %-16s %-16s %s\n" "$s" "$([ -s "$c" ] && echo "chr $(grep -c '^>' "$c")" || echo 'chr -')" \
    "$([ -s "$p" ] && echo "proteins $(grep -c '^>' "$p")" || echo 'proteins -')" "$([ -s "$g" ] && echo 'FANTASIA done' || echo 'FANTASIA -')"
done
LIN=$(cat "$RUN/C.lineage" 2>/dev/null)
[ -n "$LIN" ] && echo "== compleasm ($LIN): $(ls results/*/qc/compleasm/frozen/$LIN/summary.txt 2>/dev/null | wc -l) of $(awk -F, 'NR > 1 && $1 != ""' config/annotation.csv | wc -l) species done"
echo "== Slurm"
squeue -u "$USER" -h -o '   %i %k %T %M %R' 2> /dev/null | grep -i -E 'orthofinder|compleasm' || echo "   no OrthoFinder or compleasm job in the queue"
for l in trees run; do
  [ -s logs/orthofinder/$l.log ] && echo "   OrthoFinder $l.log: $(grep -v '^\s*$' logs/orthofinder/$l.log | tail -n 1 | cut -c1-150)"
done
