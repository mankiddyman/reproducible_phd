#!/usr/bin/env bash
# run_scan_profile.sh -- plan "KNL2 absence tested by profile and synteny; one tree for all kleisins" (2026-12-21),
# steps 3 to 5, on hpc09: four Slurm jobs, none waited for here.
#   pf_syn     workflow/scripts/comparative/scan_synteny.py for KNL2 in the six Droseraceae genomes (16 cores, up to
#              6 h): the gene's slot, found from the genes around it in the nearest relatives that have the gene; an
#              annotation-only member (Nepenthes' KNL2) now counts as such a relative -> <out>/synteny_knl2/
#   pf_build   workflow/scripts/comparative/scan_profile.py build (4 cores): alpha- and beta-KNL2 profile HMMs from
#              the panel's members and their Arabidopsis proteins, and for each control with members one more
#              without that control's own members
#   pf_search  scan_profile.py search, a Slurm array over every genome of <out>/panel/genomes.tsv with an assembly
#              (8 cores, up to 12 h each, after pf_build): 6-frame ORFs of every sequence, debris included, and the
#              proteome, searched with the profiles (hmmsearch)
#   pf_tree    scan_profile.py read, then tree (2 cores, after pf_search and pf_syn): loci and candidates, one tree
#              with the non-plant SANTA proteins of config/gene_scan_knl2_outgroups.faa, the controls' gate and a
#              verdict per genome, its synteny from the slots found from SOURCE alone (the plan's rule)
#              -> <out>/profile/KNL2/summary.txt, verdict.tsv, placements.tsv, tree/
# RERUN=1: no synteny and no profiles (both kept); search only the genomes without a hits/<genome>.done file, then
#   read and tree. SYNTENY=0: keep <out>/synteny_knl2 as it is (no pf_syn job); profiles, every search (old hits
#   removed first), read and tree as usual.
# Controls (CONTROLS, comma-separated): genomes known to have KNL2, most of them missed by the panel's genome search;
# one without an annotated member (Chionographis) is recovered by a locus on its known model (CTRL_MODELS, a CSV).
#   bash scripts/launchers/run_scan_profile.sh        (prints the job ids; the jobs run on)
#   RERUN=1 bash scripts/launchers/run_scan_profile.sh
# Check:  squeue -u "$USER" -n pf_syn,pf_build,pf_search,pf_tree ; cat <out>/profile/KNL2/summary.txt

REPO=${REPO:-/netscratch/dep_mercier/grp_marques/Aaryan/reproducible_phd}
SMK=${SMK:-/netscratch/dep_mercier/grp_marques/Aaryan/micromamba_envs/smk}
PHYLO=${PHYLO:-/netscratch/dep_mercier/grp_marques/Aaryan/micromamba_envs/phylo}
UNIT=${UNIT:-KNL2}
CONTROLS=${CONTROLS:-Nepenthes_gracilis,Chionographis_japonica,Oryza_sativa,Luzula_sylvatica,Carex_sylvatica,Ipomoea_cairica,Cuscuta_campestris}
CASES=${CASES:-Dionaea_muscipula Drosera_regia Drosera_capensis Drosera_binata Drosera_paradoxa Drosera_scorpioides}
SOURCE=${SOURCE:-Nepenthes_gracilis}
CTRL_MODELS=${CTRL_MODELS:-config/gene_scan_knl2_control_models.csv}   # known models of controls without members
RERUN=${RERUN:-0}
SYNTENY=${SYNTENY:-1}
CFG=config/gene_scan_analysis.yaml
OG=config/gene_scan_knl2_outgroups.faa

cd "$REPO" || exit 1
PY=$SMK/bin/python3
S=workflow/scripts/comparative
for t in hmmbuild hmmsearch esl-translate mafft trimal iqtree3 miniprot; do
  [ -x "$PHYLO/bin/$t" ] || { echo "no $t in $PHYLO/bin: update the env from envs/phylo.yaml"; exit 1; }
done
DM=$(readlink -f "$(ls -d .snakemake/conda/*/bin/diamond 2> /dev/null | head -n 1)")
[ -x "$DM" ] || { echo "no diamond in .snakemake/conda/*/bin"; exit 1; }
[ -s "$OG" ] || { echo "no $OG"; exit 1; }
OUT=$(sed -n 's/^out: *//p' "$CFG" | sed 's/ *#.*//')
[ -s "$OUT/panel/members.tsv" ] && [ -s "$OUT/panel/genomes.tsv" ] || { echo "no panel tables in $OUT/panel"; exit 1; }
P=$OUT/profile/$UNIT
mkdir -p "$P/logs" "$OUT/synteny_knl2/logs"
awk -F'\t' 'NR > 1 && $2 != "" {print $1}' "$OUT/panel/genomes.tsv" > "$P/species.txt"
L=$P/species.txt
if [ "$RERUN" = 1 ]; then
  [ -s "$P/profiles/all.hmm" ] || { echo "no profiles in $P/profiles: run without RERUN=1"; exit 1; }
  L=$P/species_rerun.txt
  : > "$L"
  while read s; do [ -e "$P/hits/$s.done" ] || echo "$s" >> "$L"; done < "$P/species.txt"
fi
N=$(grep -c . "$L")
[ "$N" -gt 0 ] || [ "$RERUN" = 1 ] || { echo "no genome with an assembly in $OUT/panel/genomes.tsv"; exit 1; }
C=""
for c in $CASES; do C="$C${C:+,}$c:$UNIT"; done
SB="sbatch --parsable -A grp_marques -p normal --exclude=hpc15"
DEPS=""
if [ "$RERUN" = 1 ]; then
  echo "[$(date '+%F %T')] RERUN=1: synteny and profiles kept; $N genomes to search again: $(tr '\n' ' ' < "$L")"
  B1=""
else
  rm -rf "$P/hits" "$P/species_rerun.txt"          # a full run starts from no hits
  if [ "$SYNTENY" = 1 ]; then
    J0=$($SB -J pf_syn -c 16 --mem=32G -t 06:00:00 -o "$OUT/synteny_knl2/logs/%x_%j.out" \
         --wrap "$PY $S/scan_synteny.py --config $CFG --cases $C --out-dir synteny_knl2 --miniprot $PHYLO/bin/miniprot --diamond $DM --threads 16") \
      || exit 1
    echo "[$(date '+%F %T')] synteny of $UNIT in $(echo $CASES | wc -w) genomes: job $J0"
    DEPS=":$J0"
  else
    echo "[$(date '+%F %T')] SYNTENY=0: $OUT/synteny_knl2 kept as it is"
  fi
  J1=$($SB -J pf_build -c 4 --mem=8G -t 02:00:00 -o "$P/logs/%x_%j.out" \
       --wrap "$PY $S/scan_profile.py build --config $CFG --unit $UNIT --leave-out $CONTROLS --phylo-bin $PHYLO/bin --threads 4") \
    || exit 1
  echo "[$(date '+%F %T')] profiles: job $J1"
  B1="-d afterok:$J1 --kill-on-invalid-dep=yes"
fi
if [ "$N" -gt 0 ]; then
  J2=$($SB -J pf_search -c 8 --mem=16G -t 12:00:00 --array=1-"$N" $B1 -o "$P/logs/%x_%A_%a.out" \
       --wrap "SP=\$(sed -n \"\${SLURM_ARRAY_TASK_ID}p\" $L); $PY $S/scan_profile.py search --config $CFG --unit $UNIT --species \$SP --phylo-bin $PHYLO/bin --threads 8") \
    || exit 1
  echo "[$(date '+%F %T')] search: array job $J2, $N genomes${B1:+, after the profiles}"
  DEPS=":$J2$DEPS"
fi
D3=""
[ -n "$DEPS" ] && D3="-d afterany$DEPS"
J3=$($SB -J pf_tree -c 2 --mem=8G -t 06:00:00 $D3 -o "$P/logs/%x_%j.out" \
     --wrap "$PY $S/scan_profile.py read --config $CFG --unit $UNIT --controls $CONTROLS && $PY $S/scan_profile.py tree --config $CFG --unit $UNIT --controls $CONTROLS --outgroups $OG --synteny-dir $OUT/synteny_knl2 --synteny-source $SOURCE --control-models $CTRL_MODELS --phylo-bin $PHYLO/bin --threads 8") \
  || exit 1
echo "[$(date '+%F %T')] read and tree: job $J3${D3:+, after the jobs above}; then cat $P/summary.txt"
