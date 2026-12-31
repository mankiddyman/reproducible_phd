#!/usr/bin/env bash
# run_trees.sh -- from the finished labels to A against A', the trees, the made-up plants, regia's origin and the dates
#
#   bash DR/run_trees.sh start [cores]    as a Slurm job (120 cores). Watch it with squeue; it continues where the last run stopped
#   bash DR/run_trees.sh run [cores]      here and now: the prompt comes back when everything is done
#   bash DR/run_trees.sh status [step]    what is done, and the results; with a number, only from that step on
#   bash DR/run_trees.sh figures          draws the figures of the paper again and puts all of them, numbered, into DR/fig/final (two minutes)
#   bash DR/run_trees.sh collect          only puts them there, as they are
#
# Marks and logs are in DR/steps_trees. To repeat a step, delete its mark (.ok) and the marks of the steps after it.
# When it is done, every printed table is in one file: DR/RESULTS.txt
ROOT=${REPO:-/netscratch/dep_mercier/grp_marques/Aaryan/reproducible_phd}
export SUBG_BASE=$ROOT/results/comparative/subgenome_prototype
cd "$SUBG_BASE" || exit 1
S=DR/steps_trees; mkdir -p "$S"; J=${2:-120}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1            # or every R process opens a thread per core
STEPS="1_labels 2_gene_trees 3_two_A 4_super_tree 5_made_up_plants 6_regia 7_phasing_figures 8_dating 9_tree_figures"
queued() { local j; j=$(cat "$S/job" 2> /dev/null) && [ -n "$j" ] && squeue -h -j "$j" -o "Slurm job %i: %T %N, %M" 2> /dev/null | grep .; }      # PENDING or RUNNING, where, how long
by_hand() { local p h; read -r p h 2> /dev/null < "$S/pid" && [ "$h" = "$(hostname)" ] && kill -0 "$p" 2> /dev/null && echo "running on $h without Slurm (process $p)"; }
alive() { queued || by_hand; }

do_1_labels() { Rscript DR/DR02_label.R; }
do_2_gene_trees() { python3 DR/DR34_gene_trees.py "$J"; }
do_3_two_A() { local s; Rscript DR/DR35_two_A.R && for s in DR39_is_it_real DR40_shared_joins DR46_names_control DR49_riparian DR56_older_duplicates DR55_two_kinds_of_A DR57_blocks_against_blocks DR58_two_As_told_apart; do Rscript "DR/$s.R" || echo "  *** $s failed ***"; done; }
do_4_super_tree() { python3 DR/DR36_super_tree.py "$J" && { python3 DR/DR61_joined_genes.py "$J" || echo "  *** DR61 failed ***"; Rscript DR/DR62_tree_with_pies.R || echo "  *** DR62 failed ***"; }; }
do_5_made_up_plants() { python3 DR/DR45_made_up_plants.py "$J" && python3 DR/DR59_three_histories.py "$J"; }
do_6_regia() { Rscript DR/DR44_regia_figures.R && Rscript DR/DR48_regia_relatives.R && { Rscript DR/DR60_is_regia_a_hybrid.R || echo "  *** DR60 failed ***"; Rscript DR/DR65_rearrangements.R || echo "  *** DR65 failed ***"; Rscript DR/DR66_what_lies_there.R || echo "  *** DR66 failed ***"; Rscript DR/DR67_where_gene_order_breaks.R || echo "  *** DR67 failed ***"; }; }
do_7_phasing_figures() {
  local s; for s in DRtest_phasing DR33_each_stretch_decides DR21_copynumber DR21c_three_copy DR21f_abc_capensis DR21h_no_C_figure DR28_figures DR50_dionaea DR51_what_delta_measures DR52_genes_scored DR53_without_the_stretches DR54_count_the_copies DR56_older_duplicates; do echo "== $s"; Rscript "DR/$s.R" || return 1; done
  cp DR/fig/DR21h_no_C.png DR/fig/paper/6_no_third_subgenome.png
}
do_8_dating() { python3 DR/DR37_dating.py "$J"; }
do_9_tree_figures() { Rscript DR/DR38_tree_figures.R && Rscript DR/DR47_time_network.R && Rscript DR/DR63_full_time_tree.R; }
final() {                                                                    # the figures of the paper under their numbers
  local to=DR/fig/final n=0 a b; rm -rf "$to.new"; mkdir -p "$to.new"
  while read -r b a; do if [ -s "DR/fig/$a" ]; then cp "DR/fig/$a" "$to.new/$b.png"; n=$((n + 1)); else echo "  *** missing: DR/fig/$a ($b) ***"; fi; done <<'LIST'
Fig0a_dionaea_A_and_B paper/0a_dionaea_A_and_B.png
Fig0b_what_delta_measures paper/0b_what_delta_measures.png
Fig0c_genes_scored paper/0c_genes_scored.png
Fig1_how_a_gene_gets_its_label paper/1_how_a_gene_gets_its_label.png
Fig2_two_parts_A_one_part_B paper/4_all_copies_kept.png
Fig3_how_A_and_A2_are_told_apart paper/how_A_and_A2_are_told_apart.png
Fig3b_tree_of_all_subgenomes trees/13_tree_with_pies.png
Fig3c_riparian trees/12_riparian.png
R1_same_subgenomes_meet trees/15_same_subgenomes_meet.png
R2_other_subgenomes_meet trees/16_other_subgenomes_meet.png
R3_what_lies_there trees/17_what_lies_there.png
R4_where_gene_order_breaks trees/18_where_gene_order_breaks.png
Fig4_closest_relatives_of_regia trees/10_regia_closest_relatives.png
Fig5_time_tree trees/4_time_tree.png
Fig5b_full_time_tree trees/14_full_time_tree.png
S0_dionaea_along_the_chromosomes paper/S0_dionaea_along_the_chromosomes.png
S0b_count_the_copies paper/S0b_count_the_copies.png
S1_every_measured_gene paper/2_genes_and_segments.png
S2_other_species_agree paper/3_other_species_agree.png
S3_edges_of_the_blocks paper/5_edges.png
S4_every_combination_of_copies paper/S4_every_combination.png
S5_no_third_subgenome paper/6_no_third_subgenome.png
S6_is_regia_a_hybrid paper/is_regia_a_hybrid.png
S7_which_history_gives_regias_B trees/11_which_history.png
S8_regia_gene_by_gene trees/7_regia_along_the_chromosomes.png
S9_three_clocks trees/5_three_clocks.png
LIST
  cp DR/tables/T*.csv "$to.new/" || echo "  *** missing: DR/tables ***"    # LaTeX reads the tables from there
  rm -rf "$to"; mv "$to.new" "$to"; echo "  $n of 26 pictures and $(ls "$to"/T*.csv 2> /dev/null | wc -l) tables in $to"
  echo "  on the laptop:  scp 'abhatia@hpc09-node:$PWD/$to/*' ~/TAC/papers/phasing/figures/"
}
needs() { case $1 in 1* | 5*) ;; 2* | 7*) echo 1_labels ;; 3*) echo 2_gene_trees ;; 4* | 6*) echo 3_two_A ;; *) echo 4_super_tree ;; esac; }
results() {                                                                  # everything that was printed, in one file
  echo "Printed results, $(date '+%d %B %Y, %H:%M'), code: commit $(git -C "$ROOT" log -1 --format=%h 2> /dev/null)"
  local s; for s in $STEPS; do [ -e "$S/$s.ok" ] || { printf '\n\n######## %s: not finished\n' "$s"; continue; }; printf '\n\n######## %s\n' "$s"; cat "$S/$s.log"; done
  for s in 3_loci 4_sequences 5_align 7_trees; do [ -s "DR/steps/$s.log" ] && { printf '\n\n######## before that: DR/steps/%s.log, the end\n' "$s"; tail -n 40 "DR/steps/$s.log"; }; done
}
short() {                                                                    # what of a log goes into the report
  case $1 in
    1*) grep -E 'stretches:|blocks:|without a label:' ;;
    2*) grep 'trees:' ;;
    7*) sed -n '/FAIL/p; /all rules/p; /^== DR28_figures/,$p' ;;
    *) cat ;;
  esac < "$S/$1.log"
}
tools() {                                                                    # is everything there on this machine? A compute node can lack what the login node has
  local bad="" t f
  for t in python3 Rscript astral-pro; do command -v $t > /dev/null || bad="$bad $t"; done
  for f in /usr/bin/mcmctree /usr/bin/baseml /usr/bin/yn00 /opt/share/software/bin/iqtree2; do [ -x $f ] || bad="$bad $f"; done
  for f in DR/out/DR02a_small_trees.csv DR/locus_meta.tsv ../genespace/results/combBed.txt fractionation_by_chrpair.csv; do [ -s $f ] || bad="$bad $f"; done
  Rscript -e 'for (p in c("dplyr","readr","tidyr")) stopifnot(requireNamespace(p, quietly=TRUE)); stopifnot(capabilities("cairo"))' > /dev/null 2>&1 || bad="$bad R-packages"
  [ -z "$bad" ] || { echo "  *** missing on $(hostname):$bad (is the smk environment active?) ***"; return 1; }
}

case ${1:-} in
  start)
    if a=$(alive); then echo "Nothing started: $a"; exit 0; fi
    tools || exit 1
    id=$(sbatch --parsable --account=grp_marques --partition=normal --exclude=hpc15 --job-name=trees --cpus-per-task="$J" --mem=150G --time=12:00:00 --output="$S/slurm_%j.log" --wrap "bash DR/run_trees.sh run $J") || exit 1
    id=${id%%;*}; echo "$id" > "$S/job"
    printf 'Slurm job %s (trees, %s cores)\n  watch it:    watch -n 30 squeue -j %s\n  results:     bash DR/run_trees.sh status\n' "$id" "$J" "$id" ;;
  run)
    if [ -z "${SLURM_JOB_ID:-}" ] && a=$(alive); then echo "Nothing started: $a"; exit 0; fi
    tools || exit 1
    python3 DR/DR37_dating.py test > "$S/paml_test.log" 2>&1 || { echo "  *** MCMCtree fails its test on $(hostname): there will be no dates. All else runs. Send me this:"; cat "$S/paml_test.log"; }
    rm -f "$S"/*.failed "$S"/*.started; [ -n "${SLURM_JOB_ID:-}" ] || { echo "$$ $(hostname)" > "$S/pid"; trap 'rm -f "$S/pid"' EXIT; }
    for s in $STEPS; do
      [ -e "$S/$s.ok" ] && continue
      n=$(needs "$s"); if [ -n "$n" ] && [ ! -e "$S/$n.ok" ]; then echo "$s left out: $n did not finish"; continue; fi
      t=$SECONDS; date +%s > "$S/$s.started"; echo "$(date '+%d %b %H:%M') $s"
      if "do_$s" > "$S/$s.log" 2>&1; then echo $(((SECONDS - t + 30) / 60)) > "$S/$s.ok"; else touch "$S/$s.failed"; echo "  *** $s failed ***"; fi
      rm -f "$S/$s.started"
    done
    final; results > DR/RESULTS.txt; echo "$(date '+%d %b %H:%M') end. Every printed table: DR/RESULTS.txt" ;;
  status)
    a=$(alive); from=${2:-1}
    for s in $STEPS; do
      if [ -e "$S/$s.ok" ]; then printf '  %-20s done, %s min\n' "$s" "$(cat "$S/$s.ok")"
      elif [ -e "$S/$s.failed" ]; then printf '  %-20s FAILED\n' "$s"
      elif [ -e "$S/$s.started" ] && [ -n "$a" ]; then printf '  %-20s running for %s min\n' "$s" $((($(date +%s) - $(cat "$S/$s.started")) / 60))
      else printf '  %-20s -\n' "$s"; fi
    done
    echo "  ${a:-nothing is running}"
    for s in $STEPS; do
      [ "${s%%_*}" -ge "$from" ] || continue
      if [ -e "$S/$s.ok" ]; then printf '\n######## %s\n' "$s"; short "$s"
      elif [ -e "$S/$s.failed" ]; then printf '\n######## %s FAILED, end of %s:\n' "$s" "$S/$s.log"; tail -n 15 "$S/$s.log"
      elif [ -e "$S/$s.started" ]; then printf '\n######## %s so far\n' "$s"; tail -n 4 "$S/$s.log"; fi
    done ;;
  figures)
    for s in DR50_dionaea DR51_what_delta_measures DR52_genes_scored DR54_count_the_copies DR28_figures "DR38_tree_figures pictures" DR46_names_control DR48_regia_relatives DR60_is_regia_a_hybrid DR47_time_network DR49_riparian DR65_rearrangements DR66_what_lies_there DR67_where_gene_order_breaks DR62_tree_with_pies DR63_full_time_tree DR57_blocks_against_blocks DR58_two_As_told_apart; do set -- $s; Rscript "DR/$1.R" $2 || echo "  *** $1 failed ***"; done; final ;;
  collect) final ;;
  *) sed -n '2,11s/^# \{0,1\}//p' DR/run_trees.sh ;;
esac
