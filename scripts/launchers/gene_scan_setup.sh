#!/usr/bin/env bash
# gene_scan_setup.sh -- sets up and starts OrthoFinder v3 and GENESPACE on the gene scan's 21 genomes
# (config/gene_scan.csv, config/gene_scan_species_tree.txt, workflow/rules/gene_scan.smk). Run on hpc09 after
# expansion3_setup.sh (batch 3: Ipomoea_cairica, Fragaria_vesca_T2T). Re-running is safe.
#   1  code: include gene_scan.smk in the Snakefile; Slurm resources for its three whole-node jobs
#   2  checks: the rows against annotation.csv; the species tree (tips = the scan's genomes, two children at every
#      node, root between rice and Drosera); each of_regex and gs_regex against the frozen genome's sequence names
#   3  dry run of both targets (until batch 3 is done it also lists that annotation, which runs on gpu01)
#   4  commit + push
#   5  the watcher, launch_gene_scan.sh: waits for batch 3's annotation (logs/expansion3/A1.ok), then submits both
#      runs through Slurm. Markers in logs/gene_scan/: S.waiting, S.blocked, S.ok, S.failed.
# Log: logs/gene_scan/setup.log.

REPO=${REPO:-/netscratch/dep_mercier/grp_marques/Aaryan/reproducible_phd}
SMK=/netscratch/dep_mercier/grp_marques/Aaryan/micromamba_envs/smk
RUN=$REPO/logs/gene_scan
T_OF=results/comparative/gene_scan/orthofinder/Results_scan/Orthogroups/Orthogroups.tsv
T_GS=results/comparative/gene_scan/genespace/genespace.done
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

log "== 3. dry run (both targets)"
snakemake "$T_OF" "$T_GS" -n > "$RUN/setup_dryrun.txt" 2>&1
rc=$?
log "dry run exit $rc; jobs: $(awk '/^(local)?rule [A-Za-z0-9_]+:/ { r = $2; sub(/:$/, "", r); n[r]++ } END { for (r in n) printf "%s %d, ", r, n[r] }' "$RUN/setup_dryrun.txt")"
[ "$rc" -eq 0 ] || { tail -n 20 "$RUN/setup_dryrun.txt" | sed 's/^/   /'; log "dry run failed: nothing committed, nothing started"; exit 1; }
# annotation planned for a species other than batch 3's means its final annotation is older than its inputs
# (e.g. a re-curated genome): the scan would use it as it is, so the watcher is not started until that is settled
awk '/^(local)?rule / { reason = "" } /^ *reason: / { reason = $0; sub(/^ *reason: /, "", reason) }
     /^ *wildcards: species=/ { s = $2; sub(/^species=/, "", s); sub(/,$/, "", s); if (length(first[s]) == 0) first[s] = reason }
     END { for (s in first) print s "\t" first[s] }' "$RUN/setup_dryrun.txt" \
  | grep -v -E '^(Ipomoea_cairica|Fragaria_vesca_T2T)\b' > "$RUN/setup_redo.tsv"
HOLD=""
if [ -s "$RUN/setup_redo.tsv" ]; then
  HOLD=yes
  log "WARNING: the dry run would also redo the annotation of $(wc -l < "$RUN/setup_redo.tsv") species already annotated:"
  sed 's/^/   /' "$RUN/setup_redo.tsv" | cut -c1-220
fi

log "== 4. commit + push (these paths only)"
PATHS="workflow/rules/gene_scan.smk workflow/scripts/comparative/scan_proteome.py workflow/Snakefile profiles/slurm/config.yaml
  config/gene_scan.csv config/gene_scan_species_tree.txt scripts/launchers/gene_scan_setup.sh scripts/launchers/launch_gene_scan.sh"
git add $PATHS
git commit -m "holocentricity gene scan: OrthoFinder v3 (declared species tree, one haplotype per species) and GENESPACE on 21 genomes (gene_scan.smk, config/gene_scan.csv)" -- $PATHS \
  && { git push || log "push failed: commit is local"; } || log "nothing to commit"

log "== 5. watcher"
if [ -n "$HOLD" ]; then
  log "watcher NOT started: settle the species above first (re-annotate them, or tell Claude why their inputs are newer), then run this script again"
elif [ -s "$RUN/watch.pid" ] && kill -0 "$(cat "$RUN/watch.pid")" 2> /dev/null; then
  log "the watcher is already running (pid $(cat "$RUN/watch.pid")): not started again"
else
  nohup setsid bash scripts/launchers/launch_gene_scan.sh > "$RUN/watch.log" 2>&1 < /dev/null &
  sleep 2
  log "watcher started (pid $(cat "$RUN/watch.pid" 2> /dev/null)): $(cat "$RUN/S.waiting" "$RUN/S.blocked" 2> /dev/null | head -n 1)"
fi
log "follow it from hpc09 any time:"
echo "   cd $REPO; cat logs/gene_scan/S.* 2>/dev/null; tail -n 3 logs/gene_scan/watch.log; squeue -u \$USER -o '%i %j %T %M %R'"
