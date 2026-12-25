#!/usr/bin/env bash
# run_trees.sh -- from the finished labels to A against A', the species tree, the super tree and the time tree
#
#   bash DR/run_trees.sh start [cores]    in the background; goes on when you log out, and continues where it stopped
#   bash DR/run_trees.sh status           what is done, and all results so far
#
# Marks and logs are in DR/steps_trees. To repeat a step, delete its mark (.ok) and the marks of the steps after it.
ROOT=${REPO:-/netscratch/dep_mercier/grp_marques/Aaryan/reproducible_phd}
export SUBG_BASE=$ROOT/results/comparative/subgenome_prototype
cd "$SUBG_BASE" || exit 1
S=DR/steps_trees; mkdir -p "$S"; J=${2:-64}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1            # or every R process opens a thread per core
STEPS="1_labels 2_gene_trees 3_two_A 4_super_tree 5_dating 6_tree_figures 7_phasing_figures"
alive() { local p h; read -r p h 2> /dev/null < "$S/pid" && [ "$h" = "$(hostname)" ] && kill -0 "$p" 2> /dev/null; }
other() { local p h; read -r p h 2> /dev/null < "$S/pid" && [ "$h" != "$(hostname)" ] && echo "$h"; }     # started on another node?

do_1_labels() { Rscript DR/DR02_label.R; }
do_2_gene_trees() { python3 DR/DR34_gene_trees.py "$J"; }
do_3_two_A() { local s; Rscript DR/DR35_two_A.R && for s in DR39_is_it_real DR40_shared_joins; do Rscript "DR/$s.R" || echo "  *** $s failed ***"; done; }
do_4_super_tree() { python3 DR/DR36_super_tree.py "$J"; }
do_5_dating() { python3 DR/DR37_dating.py "$J"; }
do_6_tree_figures() { Rscript DR/DR38_tree_figures.R; }
do_7_phasing_figures() {
  local s; for s in DRtest_phasing DR33_each_stretch_decides DR21_copynumber DR21c_three_copy DR21f_abc_capensis DR21h_no_C_figure DR28_figures; do echo "== $s"; Rscript "DR/$s.R" || return 1; done
  cp DR/fig/DR21h_no_C.png DR/fig/paper/6_no_third_subgenome.png
}
needs() { case $1 in 1*) ;; 2* | 7*) echo 1_labels ;; 3*) echo 2_gene_trees ;; 4*) echo 3_two_A ;; *) echo 4_super_tree ;; esac; }
short() {                                                                    # what of a log goes into the report
  case $1 in
    1*) grep -E 'stretches:|blocks:|without a label:' ;;
    2*) grep 'trees:' ;;
    7*) sed -n '/FAIL/p; /all rules/p; /^== DR28_figures/,$p' ;;
    *) cat ;;
  esac < "$S/$1.log"
}

case ${1:-} in
  start)
    if alive; then echo "It is running already. Look with: bash DR/run_trees.sh status"; exit 0; fi
    if h=$(other); then echo "It was started on $h. Go there, or delete $S/pid if it is dead"; exit 0; fi
    bad=""
    for t in python3 Rscript astral-pro; do command -v $t > /dev/null || bad="$bad $t"; done
    for f in /usr/bin/mcmctree /usr/bin/baseml /opt/share/software/bin/iqtree2; do [ -x $f ] || bad="$bad $f"; done
    for f in DR/out/DR02a_small_trees.csv DR/locus_meta.tsv ../genespace/results/combBed.txt fractionation_by_chrpair.csv; do [ -s $f ] || bad="$bad $f"; done
    Rscript -e 'for (p in c("dplyr","readr","tidyr")) stopifnot(requireNamespace(p, quietly=TRUE)); stopifnot(capabilities("cairo"))' > /dev/null 2>&1 || bad="$bad R-packages"
    if [ -n "$bad" ]; then echo "  *** not started, missing:$bad (is the smk environment active?) ***"; exit 1; fi
    python3 DR/DR37_dating.py test > "$S/paml_test.log" 2>&1 || { echo "  *** MCMCtree fails its test on this machine: there will be no dates. All else runs. Send me this:"; cat "$S/paml_test.log"; }
    rm -f "$S"/*.failed
    nohup setsid bash DR/run_trees.sh run "$J" > "$S/run.log" 2>&1 < /dev/null &
    echo "$! $(hostname)" > "$S/pid"; sleep 1
    echo "Started on $J cores. Look with: bash DR/run_trees.sh status" ;;
  run)
    echo "$$ $(hostname)" > "$S/pid"
    for s in $STEPS; do
      [ -e "$S/$s.ok" ] && continue
      n=$(needs "$s"); if [ -n "$n" ] && [ ! -e "$S/$n.ok" ]; then echo "$s left out: $n did not finish"; continue; fi
      t=$SECONDS; date +%s > "$S/$s.started"; echo "$(date '+%d %b %H:%M') $s"
      if "do_$s" > "$S/$s.log" 2>&1; then echo $(((SECONDS - t + 30) / 60)) > "$S/$s.ok"; else touch "$S/$s.failed"; echo "  *** $s failed ***"; fi
      rm -f "$S/$s.started"
    done
    echo "$(date '+%d %b %H:%M') end"; rm -f "$S/pid" ;;
  status)
    for s in $STEPS; do
      if [ -e "$S/$s.ok" ]; then printf '  %-20s done, %s min\n' "$s" "$(cat "$S/$s.ok")"
      elif [ -e "$S/$s.failed" ]; then printf '  %-20s FAILED\n' "$s"
      elif [ -e "$S/$s.started" ] && alive; then printf '  %-20s running for %s min\n' "$s" $((($(date +%s) - $(cat "$S/$s.started")) / 60))
      else printf '  %-20s -\n' "$s"; fi
    done
    alive || { h=$(other) && echo "  started on $h: only there can I see whether it is still running"; } || echo "  nothing is running"
    for s in $STEPS; do
      if [ -e "$S/$s.ok" ]; then printf '\n######## %s\n' "$s"; short "$s"
      elif [ -e "$S/$s.failed" ]; then printf '\n######## %s FAILED, end of %s:\n' "$s" "$S/$s.log"; tail -n 15 "$S/$s.log"
      elif [ -e "$S/$s.started" ]; then printf '\n######## %s so far\n' "$s"; tail -n 4 "$S/$s.log"; fi
    done ;;
  *) sed -n '2,8s/^# \{0,1\}//p' DR/run_trees.sh ;;
esac
