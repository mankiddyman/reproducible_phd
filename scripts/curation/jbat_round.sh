#!/usr/bin/env bash
# jbat_round.sh -- one round of the Juicebox curation loop on D. scorpioides (pass2_hf):
#   edited .assembly -> juicer post, the same command rule scaffold_haphic_pass2_hf_post_juicebox runs
#   -> GENESPACE plot_contigs PDF + telomere table (scripts/curation/plot_contigs.R) -> scp line.
# Each round gets its own folder, results/<species>/scaffolding/pass2_hf/curation/round_NN;
# 04.build/, step4_post_juicebox/ and the frozen assembly are only read, never written.
#
# Usage, on hpc09:
#   scripts/curation/jbat_round.sh                  the newest .assembly in curation/inbox/
#   scripts/curation/jbat_round.sh FILE.assembly    that file
# The laptop puts Juicebox's export in the inbox with scp (the line is printed at the end).
#
# Per round ~6-8 min: juicer post ~2.5 min and 14 GB (its Aug 2026 run), plot_contigs.R ~3-5 min.
# Only the newest round keeps its 7.4 GB FASTA; older rounds keep their .assembly, AGP, PDF and table.
# Overrides: MINCHR (default 5e7 bp), KMER (default CCCTAAA), RSCRIPT (an Rscript to use as is).

RP=${RP:-/netscratch/dep_mercier/grp_marques/Aaryan/reproducible_phd}
SP=${SP:-Drosera_scorpioides}
S=$RP/results/$SP/scaffolding/pass2_hf
B=$S/step3_haphic/04.build
CUR=$S/curation
INBOX=$CUR/inbox
JUICER=${JUICER:-$RP/methods/HapHiC/utils/juicer}
LIFT=$B/out_JBAT.liftover.agp
REF=$S/step3_haphic/work/$SP.ragtag.fa
NAMING=$RP/config/naming/$SP.csv
PLOTR=$RP/scripts/curation/plot_contigs.R
MINCHR=${MINCHR:-50000000}
KMER=${KMER:-CCCTAAA}
LAPTOP='~/scorpioides_jbat'

mkdir -p "$INBOX"
ASM=${1:-$(ls -t "$INBOX"/*.assembly 2> /dev/null | head -1)}
if [ ! -s "$ASM" ]; then echo "no .assembly given, and none in $INBOX"; exit 1; fi
for f in "$JUICER" "$LIFT" "$REF" "$PLOTR"; do
  if [ ! -s "$f" ]; then echo "missing: $f"; exit 1; fi
done

PREV=$(ls -d "$CUR"/round_[0-9][0-9] 2> /dev/null | sort | tail -1)
N=0; [ -n "$PREV" ] && N=$((10#${PREV##*_} + 1))
R=$(printf 'round_%02d' "$N")
RD=$CUR/$R
mkdir -p "$RD"
cp "$ASM" "$RD/input.assembly"
LOG=$RD/round.log
fail() {
  echo "FAILED: $*" | tee -a "$LOG"
  local keep=$RD.failed_$(date +%H%M%S)
  mv "$RD" "$keep" && echo "(kept as $keep; the next run is $R again)"
  exit 1
}

{
  echo "=== $SP $R   $(date '+%F %T')   $(hostname)"
  echo "  input: $ASM  (md5 $(md5sum < "$ASM" | cut -c1-8))"
  echo "  units $(grep -c '^>' "$RD/input.assembly"), scaffolds $(grep -v '^>' "$RD/input.assembly" | grep -c .), flipped units $(grep -v '^>' "$RD/input.assembly" | grep -oE -- '-[0-9]+' | wc -l)"
} | tee "$LOG"

if [ -n "$PREV" ]; then
  echo "--- changes against $(basename "$PREV")" | tee -a "$LOG"
  awk 'FNR == 1 { f++; s = 0 }
       /^>/ { nm[f, $2] = substr($1, 2); hd[f] = hd[f] $0 "|"; next }
       NF { s++; ln[f, s] = $0; ns[f] = s
            for (i = 1; i <= NF; i++) { t = $i + 0; u = t < 0 ? -t : t; sg[f, u] = t < 0 ? "-" : "+"; sc[f, u] = s; if (u > mx) mx = u } }
       END {
         print "  unit list: " (hd[1] == hd[2] ? "identical" : "DIFFERENT (units split or merged in Juicebox)")
         m = ns[1] > ns[2] ? ns[1] : ns[2]
         for (s = 1; s <= m; s++) if (ln[1, s] != ln[2, s]) { nc++; if (nc <= 15) cl = cl " " s }
         printf "  scaffold lines changed: %d%s\n", nc, (nc ? " (line" cl (nc > 15 ? " ..." : "") ")" : "")
         for (u = 1; u <= mx; u++) {
           if (sg[1, u] == "" || sg[2, u] == "") continue
           if (sg[1, u] != sg[2, u]) { nf++; if (nf <= 12) fl = fl " " nm[2, u] }
           if (sc[1, u] != sc[2, u]) { nv++; if (nv <= 12) mv = mv " " nm[2, u] "(line " sc[1, u] "->" sc[2, u] ")" }
         }
         printf "  units flipped: %d%s\n", nf, (nf > 12 ? fl " ..." : fl)
         printf "  units moved to another scaffold line: %d%s\n", nv, (nv > 12 ? mv " ..." : mv)
       }' "$PREV/input.assembly" "$RD/input.assembly" | tee -a "$LOG"
fi

# juicer post needs ~14 GB; the nodes run strict overcommit, where other users' processes hold commit room
read CL CA < <(awk '/^CommitLimit:/ {c = $2} /^Committed_AS:/ {a = $2} END {print c, a}' /proc/meminfo)
ROOM=$(( (CL - CA) / 1048576 ))
echo "  $(hostname): $ROOM GB of commit room" | tee -a "$LOG"
if [ "$(cat /proc/sys/vm/overcommit_memory)" = 2 ] && [ "$ROOM" -lt 40 ]; then
  fail "under 40 GB of commit room on $(hostname): open a shell elsewhere (srun -p normal -c 2 --mem=60G -t 01:00:00 --pty bash) and rerun"
fi

echo "--- juicer post (~2.5 min)" | tee -a "$LOG"
( cd "$RD" && "$JUICER" post -o out_JBAT input.assembly "$LIFT" "$REF" ) > "$RD/juicer_post.log" 2>&1
rc=$?
tail -2 "$RD/juicer_post.log" | sed 's/^/  /' | tee -a "$LOG"
if [ $rc -ne 0 ] || [ ! -s "$RD/out_JBAT.FINAL.fa" ] || [ ! -s "$RD/out_JBAT.FINAL.agp" ]; then
  fail "juicer post exit $rc, see $RD/juicer_post.log"
fi
if cmp -s "$RD/input.assembly" "$B/out_JBAT.review.assembly" && [ -s "$S/step4_post_juicebox/out_JBAT.FINAL.agp" ]; then
  if cmp -s "$RD/out_JBAT.FINAL.agp" "$S/step4_post_juicebox/out_JBAT.FINAL.agp"; then
    echo "  input is 04.build/out_JBAT.review.assembly, and the AGP is identical to step4_post_juicebox's: the loop rebuilds the frozen scaffolds exactly"
  else
    echo "  WARNING: input is 04.build/out_JBAT.review.assembly, but the AGP differs from step4_post_juicebox's"
  fi | tee -a "$LOG"
fi

# R with GENESPACE and GenomicRanges: the genespace module first
modinit() {
  type module > /dev/null 2>&1 && return 0
  local f
  for f in /etc/profile.d/modules.sh /usr/share/Modules/init/bash "${MODULESHOME:-/none}/init/bash"; do
    [ -r "$f" ] && . "$f" > /dev/null 2>&1 && type module > /dev/null 2>&1 && return 0
  done
  return 1
}
r_custom()    { "$RSCRIPT" "$@"; }
r_genespace() { ( modinit; module load genespace > /dev/null 2>&1; Rscript "$@" ); }
r_system()    { /opt/share/software/bin/Rscript "$@"; }
r_smk()       { /netscratch/dep_mercier/grp_marques/Aaryan/micromamba_envs/smk/bin/Rscript "$@"; }
PROBE='p <- c("GENESPACE", "Biostrings", "GenomicRanges", "GenomeInfoDb", "XVector", "data.table", "ggplot2"); m <- p[!vapply(p, requireNamespace, logical(1), quietly = TRUE)]; cat(if (length(m)) paste("lacks", paste(m, collapse = " ")) else "ok", "\n", sep = "")'
RUNR=""
CANDS="r_genespace r_system r_smk"; [ -n "$RSCRIPT" ] && CANDS=r_custom
for c in $CANDS; do
  o=$($c -e "$PROBE" 2> /dev/null | tail -1)
  echo "  R via ${c#r_}: ${o:-does not run}" | tee -a "$LOG"
  if [ "$o" = ok ]; then RUNR=$c; break; fi
done
[ -n "$RUNR" ] || fail "no R found with GENESPACE + GenomicRanges (lines above)"

echo "--- plot_contigs.R (~3-5 min)" | tee -a "$LOG"
$RUNR "$PLOTR" "$RD/out_JBAT.FINAL.fa" "$RD/input.assembly" "$RD/out_JBAT.FINAL.agp" "$NAMING" \
  "$RD/contigs_$R" "${SP:0:1}. ${SP#*_}  $R  ($(basename "$ASM"))" "$MINCHR" "$KMER" 2>&1 \
  | tee "$RD/plot_contigs.log" | tee -a "$LOG"
if [ ! -s "$RD/contigs_$R.pdf" ] || [ ! -s "$RD/contigs_${R}_telomeres.tsv" ]; then
  fail "plot_contigs.R wrote no PDF or table, see $RD/plot_contigs.log"
fi

for d in "$CUR"/round_[0-9][0-9]; do [ "$d" != "$RD" ] && rm -f "$d/out_JBAT.FINAL.fa"; done
ln -sfn "$RD" "$CUR/latest"
echo "=== $R done in $((SECONDS / 60)) min $((SECONDS % 60)) s; folder $RD" | tee -a "$LOG"
echo
echo "laptop, fetch and open:"
echo "  scp abhatia@hpc09-node:$RD/contigs_$R.pdf abhatia@hpc09-node:$RD/contigs_${R}_telomeres.tsv $LAPTOP/ && xdg-open $LAPTOP/contigs_$R.pdf"
echo "laptop, after the next Juicebox export (sends the newest .assembly in $LAPTOP):"
echo "  scp \"\$(ls -t $LAPTOP/*.assembly | head -1)\" abhatia@hpc09-node:$INBOX/"
echo "then here: $RP/scripts/curation/jbat_round.sh"
