#!/usr/bin/env bash
# run_phasing.sh -- from GENESPACE to an A/B label for every Drosera gene, in one command
#
#   bash DR/run_phasing.sh [cores]
#
# Results of an earlier run are moved, whole, to DR/before_<date>, so that no old file can be mistaken for a new one.
# Each finished step leaves a mark and its log in DR/steps/. After a failure, the same command continues there.
# To start over: rm -r DR/steps
J=${1:-64}
ROOT=${REPO:-/netscratch/dep_mercier/grp_marques/Aaryan/reproducible_phd}
export SUBG_BASE=$ROOT/results/comparative/subgenome_prototype
GS=$ROOT/results/comparative/genespace/results
AUG=$ROOT/results/comparative/genespace_2026-08_paradoxa_hap1/results
cd "$SUBG_BASE" || exit 1
mkdir -p DR/steps
T0=$SECONDS

die() { echo "  *** STOPPED: $* ***"; exit 1; }
step() {                                                      # name, what to print from the log, function
  if [ -e "DR/steps/$1.ok" ]; then echo "-- $1: done before"; return; fi
  printf '\n== %s  [%s]\n' "$1" "$(date +%H:%M:%S)"
  local t=$SECONDS
  if "$3" > "DR/steps/$1.log" 2>&1; then
    grep -E "$2" "DR/steps/$1.log"
    touch "DR/steps/$1.ok"
    echo "   ($((SECONDS - t)) s)"
  else
    tail -n 15 "DR/steps/$1.log"
    die "$1 failed, full log in DR/steps/$1.log"
  fi
}

# ---- everything this needs, before anything is touched
for t in samtools gffread seqkit mafft parallel python3 Rscript; do
  command -v "$t" > /dev/null || module load "$t" > /dev/null 2>&1
  command -v "$t" > /dev/null || die "$t is not on the PATH (is the smk environment active?)"
done
for f in /usr/bin/pal2nal.pl /usr/bin/yn00 /opt/share/software/bin/iqtree2; do [ -x "$f" ] || die "not found: $f"; done
for f in "$GS/combBed.txt" "$GS/allInBlkOgHits.txt.gz"; do [ -s "$f" ] || die "GENESPACE is not finished: no $f"; done

genespace() {                                                 # what went in, and is it the same as in August for the others?
  echo "  paradoxa: $(awk -F'\t' '$8 == "Drosera_paradoxa" { print $1 }' "$GS/combBed.txt" | sort -u | paste -sd' ')"
  [ -s "$AUG/combBed.txt" ] || { echo "  no August run to compare with"; return 0; }
  local s same=0 diff=""
  for s in $(awk -F'\t' 'NR > 1 { print $8 }' "$GS/combBed.txt" | sort -u); do
    if cmp -s <(awk -F'\t' -v s="$s" '$8 == s { print $1, $2, $3, $4 }' "$GS/combBed.txt" | sort) <(awk -F'\t' -v s="$s" '$8 == s { print $1, $2, $3, $4 }' "$AUG/combBed.txt" | sort); then same=$((same + 1)); else diff="$diff $s"; fi
  done
  echo "  same genes as in August: $same species; different:${diff:- none}"
  [ "$diff" = " Drosera_paradoxa" ] || echo "  NOTE: only paradoxa was meant to change"
}
aside() {                                                     # the previous results out of the way, nothing deleted
  local b=DR/before_$(date +%F) x
  [ ! -e "$b" ] || b=${b}_$(date +%H%M)
  mkdir -p "$b"
  for x in out fig ids fa cdsfa aln codon scratch tree locus_meta.tsv anchorlist.txt buildlist.txt; do [ ! -e "DR/$x" ] || mv "DR/$x" "$b/" || return 1; done
  [ ! -e presentation_figures ] || mv presentation_figures "$b/" || return 1
  for x in fractionation_by_chrpair.csv synteny_ortho_hits.csv; do [ ! -e "$x" ] || cp "$x" "$b/" || return 1; done
  ln -sfn "$(basename "$b")" DR/before
  mkdir -p DR/{out,fig,ids,fa,cdsfa,aln,codon,scratch,tree} presentation_figures
  echo "  earlier results are now in $b"
}
loci() {                                                      # which genes belong together, and which Dionaea chromosome of a pair is A
  Rscript synteny_orthosets.R || [ synteny_ortho_hits.csv -nt DR/steps/2_aside.ok ] || return 1   # its last lines only print a check
  Rscript fractionation.R || return 1
  local a b
  a=$(tail -n +2 fractionation_by_chrpair.csv | cut -d, -f1,10 | sort | paste -sd' ')
  b=$(tail -n +2 DR/before/fractionation_by_chrpair.csv 2> /dev/null | cut -d, -f1,10 | sort | paste -sd' ')
  if [ -z "$b" ]; then echo "  A in the 8 Dionaea pairs: $a"; elif [ "$a" = "$b" ]; then echo "  A side of the 8 Dionaea pairs: as before"; else echo "  A SIDE CHANGED. before: $b | now: $a"; return 1; fi
}
sequences() { bash make_cds.sh && Rscript DR/DR00_prep.R; }
align() {
  parallel --will-cite -j "$J" bash DR/DR00_build.sh :::: DR/anchorlist.txt
  local n; n=$(find DR/codon -name '*.fna' | wc -l)
  echo "  codon alignments: $n of $(wc -l < DR/anchorlist.txt) loci (the others have fewer than 3 genes)"
  [ "$n" -gt 0 ]
}
distances() {                                                 # dS between all copies: not for Delta, but for the independent check across species
  rm -rf DR/scratch/*
  split -n "r/$J" -d -a 3 DR/anchorlist.txt DR/scratch/chunk_
  parallel --will-cite -j "$J" 'python3 ks/run_chunk.py {} {}.ks DR/scratch/wd_{#}' ::: DR/scratch/chunk_??? || return 1
  { head -n 1 DR/scratch/chunk_000.ks; tail -q -n +2 DR/scratch/chunk_*.ks; } > DR/out/pairwise_ks.csv
  rm -rf DR/scratch/*
  echo "  pairs with a dS: $(($(wc -l < DR/out/pairwise_ks.csv) - 1))"
}
trees() { python3 DR/DR02a_small_trees.py "$J"; }
label() { Rscript DR/DR02_label.R; }
rules() { Rscript DR/DRtest_phasing.R; }

echo "phasing on $J cores"
step 1_genespace 'paradoxa|same genes|NOTE|August' genespace
step 2_aside     'now in' aside
step 3_loci      'A side|A SIDE|A in the' loci
step 4_sequences 'without a CDS|CDS,|loci: [0-9]+ \| tips' sequences
step 5_align     'codon alignments' align
step 6_distances 'pairs with' distances
step 7_trees     '^  ' trees
step 8_label     '^  |^ *[a-z]+ +[0-9]' label
step 9_rules     'PASS|FAIL|same|CHANGED|rule' rules
printf '\nphasing done in %d min. Labels: DR/out/DR02_propagated_blocks.csv\n' $(((SECONDS - T0 + 30) / 60))
