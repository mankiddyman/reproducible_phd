#!/usr/bin/env bash
# make_cds.sh -- one CDS and one peptide for every gene that went into GENESPACE, named species@gene
#   cds/all_cds_tagged.fa   from each species' genome and gene models, on the chromosomes of config/genespace.csv
#   wgd/all_pep.fa          GENESPACE's own peptides
# Stops if a chromosome GENESPACE saw is missing from the genome, or if over 5% of a species' genes have no CDS.
# (The chromosome check used to read the wrong column of combBed.txt and could never fire.)
set -uo pipefail
ROOT=${REPO:-/netscratch/dep_mercier/grp_marques/Aaryan/reproducible_phd}
GS=$ROOT/results/comparative/genespace
cd "$ROOT/results/comparative/subgenome_prototype" || exit 1
mkdir -p cds wgd

one() {                                                       # species, stage, chromosome pattern
  local sp=$1 gen=$ROOT/results/$1/assembly_final/$2/$1_chr.fa gff=$ROOT/results/$1/annotation/final/$1.final.gff3 pep=$GS/peptide/$1.fa f gone n miss
  for f in "$gen" "$gff" "$pep"; do [ -s "$f" ] || { echo "  $sp: not found: $f"; return 1; }; done
  [ -s "$gen.fai" ] || samtools faidx "$gen" || return 1
  gone=$(comm -13 <(cut -f1 "$gen.fai" | sort -u) <(awk -F'\t' -v s="$sp" '$8 == s { print $1 }' "$GS/results/combBed.txt" | sort -u) | head -3 | tr '\n' ' ')
  [ -z "$gone" ] || { echo "  $sp: in combBed.txt but not in the genome: $gone"; return 1; }
  awk -F'\t' -v re="$3" '/^#/ || $1 ~ re' "$gff" > "cds/$sp.subset.gff3"
  gffread "cds/$sp.subset.gff3" -g "$gen" -x - 2> /dev/null | sed "s/^>/>$sp@/" > "cds/$sp.cds.tagged.fa"
  sed "s/^>/>$sp@/" "$pep" > "cds/$sp.pep.tagged.fa"
  n=$(grep -c '^>' "cds/$sp.pep.tagged.fa")
  miss=$(comm -23 <(grep '^>' "cds/$sp.pep.tagged.fa" | cut -d' ' -f1 | sort) <(grep '^>' "cds/$sp.cds.tagged.fa" | cut -d' ' -f1 | sort) | wc -l)
  echo "  $sp: $n genes, $miss without a CDS"
  [ $((miss * 20)) -le "$n" ]
}

pids=()
while IFS=, read -r sp stage re _; do
  [ -n "$sp" ] || continue
  one "$sp" "$stage" "$re" & pids+=($!)
done < <(tail -n +2 "$ROOT/config/genespace.csv" | tr -d '\r')
bad=0
for p in "${pids[@]}"; do wait "$p" || bad=1; done
[ "$bad" -eq 0 ] || { echo "  *** stopped: see above ***"; exit 1; }
cat cds/*.cds.tagged.fa > cds/all_cds_tagged.fa
cat cds/*.pep.tagged.fa > wgd/all_pep.fa
rm -f cds/*.pep.tagged.fa
echo "  $(grep -c '^>' cds/all_cds_tagged.fa) CDS, $(grep -c '^>' wgd/all_pep.fa) peptides"
