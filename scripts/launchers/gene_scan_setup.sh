#!/usr/bin/env bash
# gene_scan_setup.sh -- sets up and starts OrthoFinder v3 and GENESPACE on the gene scan's 21 genomes
# (config/gene_scan.csv, config/gene_scan_species_tree.txt, workflow/rules/gene_scan.smk). Run on hpc09 once
# batch 3 (Ipomoea_cairica, Fragaria_vesca_T2T; expansion3_setup.sh) is annotated. Re-running is safe.
#   1  code: include gene_scan.smk in the Snakefile; Slurm resources for its three whole-node jobs
#   2  checks: the rows against annotation.csv; the species tree (tips = the scan's genomes, two children at every
#      node, root between rice and Drosera); each of_regex and gs_regex against the frozen genome's sequence names
#   3  does each final annotation belong to the genome file that is there now? check_annotation_genome.py
#      translates every transcript's CDS from the frozen genome and compares it with the final proteome
#      (table: logs/gene_scan/annotation_check.tsv). Then the dry run exactly as the watcher will submit it
#      (Slurm profile, which reruns on file dates only; gene scan rules only, so nothing upstream can be redone).
#      A species that fails the check, or a dry run that fails, holds the watcher.
#      (Until 2026-12-15 this step was a dry run of the whole workflow with Snakemake's default rerun triggers.
#      It held the watcher over 15 species whose files were fine: 12 because the import rule's code changed in
#      batch 2 (the debris step only), 3 because config/species.csv is newer than their BlobToolKit samplesheets.)
#   4  commit + push
#   5  the watcher, launch_gene_scan.sh: waits for batch 3's annotation (logs/expansion3/A1.ok), then submits both
#      runs through Slurm. Markers in logs/gene_scan/: S.waiting, S.blocked, S.ok, S.failed.
# Log: logs/gene_scan/setup.log.

REPO=${REPO:-/netscratch/dep_mercier/grp_marques/Aaryan/reproducible_phd}
SMK=/netscratch/dep_mercier/grp_marques/Aaryan/micromamba_envs/smk
RUN=$REPO/logs/gene_scan
T_OF=results/comparative/gene_scan/orthofinder/Results_scan/Orthogroups/Orthogroups.tsv
T_GS=results/comparative/gene_scan/genespace/genespace.done
RULES="scan_proteome scan_orthofinder_trees scan_orthofinder scan_genespace_prep scan_genespace_run"
export PATH="$SMK/bin:/opt/share/software/bin:$PATH"
cd "$REPO" || exit 1
mkdir -p "$RUN"
log() { echo "[$(date '+%F %T')] $*"; }

log "== 1. code (idempotent)"
python3 - <<'PYEOF'
import pathlib, sys
p = pathlib.Path("workflow/Snakefile"); s = p.read_text()
line, anchor = 'include: "rules/gene_scan.smk"\n', 'include: "rules/synteny.smk"\n'
if line in s:
    print("Snakefile: gene_scan.smk already included")
elif anchor in s:
    p.write_text(s.replace(anchor, anchor + line, 1)); print("Snakefile: gene_scan.smk included")
else:
    sys.exit("Snakefile: the synteny.smk include was not found; nothing changed")
p = pathlib.Path("profiles/slurm/config.yaml"); s = p.read_text()
block = (
    "  # gene scan (gene_scan.smk): OrthoFinder as orthofinder_trees / orthofinder above. GENESPACE's own OrthoFinder\n"
    "  # forks up to nCores (24) copies of its main process, so it too gets a whole big-memory node.\n"
    "  scan_orthofinder_trees:\n"
    "    cpus_per_task: 120\n"
    "    mem_mb: 900000\n"
    "    slurm_extra: \"'--time=4-00:00:00 --exclusive --exclude=hpc04,hpc07,hpc08,hpc09,hpc15'\"\n"
    "  scan_orthofinder:\n"
    "    cpus_per_task: 4\n"
    "    mem_mb: 900000\n"
    "    slurm_extra: \"'--time=2-00:00:00 --exclusive --exclude=hpc04,hpc07,hpc08,hpc09,hpc15'\"\n"
    "  scan_genespace_run:\n"
    "    cpus_per_task: 24\n"
    "    mem_mb: 900000\n"
    "    slurm_extra: \"'--time=4-00:00:00 --exclusive --exclude=hpc04,hpc07,hpc08,hpc09,hpc15'\"\n")
if "  scan_genespace_run:" in s:
    print("profile: gene scan resources already in")
elif "\nscheduler: greedy" in s:
    p.write_text(s.replace("\nscheduler: greedy", "\n" + block + "scheduler: greedy", 1)); print("profile: gene scan resources added")
else:
    sys.exit("profile: the 'scheduler: greedy' line was not found; nothing changed")
PYEOF
[ $? -eq 0 ] || { log "code edits failed: stopping before anything else"; exit 1; }

log "== 2. checks"
python3 - <<'PYEOF'
import csv, os, re, subprocess, sys

problems = []
ann = {r["species_id"]: r for r in csv.DictReader(open("config/annotation.csv"))}
rows = list(csv.DictReader(open("config/gene_scan.csv")))
species = [r["species_id"] for r in rows]
if len(set(species)) < len(species):
    problems.append("config/gene_scan.csv lists a species twice")

def parse(s):
    """Newick -> nested lists (tips as strings); branch lengths and internal labels are skipped."""
    s = s.strip().rstrip(";")
    pos = 0
    def node():
        nonlocal pos
        if s[pos] == "(":
            pos += 1
            kids = [node()]
            while s[pos] == ",":
                pos += 1
                kids.append(node())
            if s[pos] == ")":
                pos += 1
            else:
                raise ValueError(f"')' expected at character {pos}")
            while pos < len(s) and s[pos] not in ",)":
                pos += 1
            return kids
        m = re.match(r"[^,():;]+", s[pos:])
        pos += len(m.group(0))
        return m.group(0).split(":")[0].strip()
    t = node()
    if pos < len(s):
        raise ValueError(f"text after the tree at character {pos}")
    return t

def tips(t):
    return [t] if isinstance(t, str) else [x for k in t for x in tips(k)]

def binary(t):
    return isinstance(t, str) or (len(t) == 2 and all(binary(k) for k in t))

try:
    tree = parse(open("config/gene_scan_species_tree.txt").read())
    tt = tips(tree)
    if sorted(tt) != sorted(species):
        problems.append(f"tree tips and config rows differ: only in tree {sorted(set(tt) - set(species))}, "
                        f"only in config {sorted(set(species) - set(tt))}")
    if not binary(tree):
        problems.append("the tree is not rooted and bifurcating (a node without exactly two children)")
    else:
        sides = [set(tips(k)) for k in tree]
        if not any("Oryza_sativa" in a and "Drosera_paradoxa" in b for a, b in (sides, sides[::-1])):
            problems.append("the root does not separate Oryza_sativa (monocots) from Drosera_paradoxa (eudicots)")
        print(f"tree: {len(tt)} tips, rooted, bifurcating; root splits {len(sides[0])} | {len(sides[1])}")
except Exception as e:
    problems.append(f"species tree: {e}")

print(f"{'species':26} {'frozen':>6} {'of_regex':>8} {'gs_regex':>8}  ploidy")
for r in rows:
    sp = r["species_id"]
    if sp not in ann:
        problems.append(f"{sp}: not in config/annotation.csv"); continue
    try:
        of_re, gs_re = re.compile(r["of_regex"]), re.compile(r["gs_regex"])
        ploidy = int(r["gs_ploidy"]); assert ploidy >= 1
    except Exception as e:
        problems.append(f"{sp}: bad regex or ploidy ({e})"); continue
    fa = f"results/{sp}/assembly_final/{ann[sp]['frozen_stage'].strip()}/{sp}_chr.fa"
    if not os.path.exists(fa):
        problems.append(f"{sp}: no frozen genome {fa} (batch 3 must import it first)"); continue
    fai = fa + ".fai"
    if os.path.exists(fai) and os.path.getmtime(fai) >= os.path.getmtime(fa):
        names = [l.split("\t")[0] for l in open(fai)]
    else:
        out = subprocess.run(["grep", "^>", fa], capture_output=True, text=True).stdout
        names = [l[1:].split()[0] for l in out.splitlines()]
    n_of = sum(1 for n in names if of_re.search(n))
    n_gs = sum(1 for n in names if gs_re.search(n))
    print(f"{sp:26} {len(names):>6} {n_of:>8} {n_gs:>8}  {ploidy}")
    if n_of == 0 or n_gs == 0:
        problems.append(f"{sp}: a regex keeps none of the {len(names)} frozen sequences")

if problems:
    print("PROBLEMS:"); [print("  " + p) for p in problems]; sys.exit(1)
print("checks passed")
PYEOF
[ $? -eq 0 ] || { log "checks failed: nothing committed, nothing started"; exit 1; }

log "== 3. does each final annotation belong to the genome file that is there now? (every transcript; a few minutes)"
HOLD=""
SPECIES=$(awk -F, 'NR > 1 && length($1) > 0 { print $1 }' config/gene_scan.csv)
rm -f "$RUN/setup_redo.tsv"
python3 workflow/scripts/check_annotation_genome.py --tsv "$RUN/annotation_check.tsv" $SPECIES
if [ $? -eq 0 ]; then
  log "all $(echo $SPECIES | wc -w) annotations match their genome files"
else
  HOLD=yes
  log "WARNING: the species marked MISMATCH or MISSING above hold the watcher (table: $RUN/annotation_check.tsv)"
fi
log "dry run as the watcher will submit it (Slurm profile, gene scan rules only)"
snakemake "$T_OF" "$T_GS" --profile profiles/slurm --allowed-rules $RULES -n > "$RUN/setup_dryrun.txt" 2>&1
rc=$?
log "dry run exit $rc; jobs: $(awk '/^(local)?rule [A-Za-z0-9_]+:/ { r = $2; sub(/:$/, "", r); n[r]++ } END { for (r in n) printf "%s %d, ", r, n[r] }' "$RUN/setup_dryrun.txt")"
if [ "$rc" -ne 0 ]; then
  HOLD=yes
  tail -n 20 "$RUN/setup_dryrun.txt" | sed 's/^/   /'
  log "WARNING: the dry run failed (above): the watcher would stop at the same point"
fi

log "== 4. commit + push (these paths only)"
PATHS="workflow/rules/gene_scan.smk workflow/scripts/comparative/scan_proteome.py workflow/Snakefile profiles/slurm/config.yaml
  config/gene_scan.csv config/gene_scan_species_tree.txt scripts/launchers/gene_scan_setup.sh scripts/launchers/launch_gene_scan.sh
  workflow/scripts/check_annotation_genome.py"
git add $PATHS
git commit -m "gene scan setup: check each final annotation against its frozen genome (check_annotation_genome.py, every transcript) and dry-run as the watcher submits, in place of a whole-workflow dry run with default rerun triggers" -- $PATHS \
  && { git push || log "push failed: commit is local"; } || log "nothing to commit"

log "== 5. watcher"
if [ -n "$HOLD" ]; then
  log "watcher NOT started: see the WARNING above (and $RUN/annotation_check.tsv); once settled, run this script again"
elif [ -s "$RUN/watch.pid" ] && kill -0 "$(cat "$RUN/watch.pid")" 2> /dev/null; then
  log "the watcher is already running (pid $(cat "$RUN/watch.pid")): not started again"
else
  nohup setsid bash scripts/launchers/launch_gene_scan.sh > "$RUN/watch.log" 2>&1 < /dev/null &
  WPID=$!
  sleep 2
  if [ -e logs/expansion3/A1.ok ]; then
    log "watcher started (pid $WPID): batch 3 is annotated, so it submits within a few minutes"
  else
    log "watcher started (pid $WPID): it submits once logs/expansion3/A1.ok exists"
  fi
fi
log "follow it from hpc09 any time:"
echo "   cd $REPO; cat logs/gene_scan/S.* 2>/dev/null; tail -n 3 logs/gene_scan/watch.log; squeue -u \$USER -o '%i %j %T %M %R'"
