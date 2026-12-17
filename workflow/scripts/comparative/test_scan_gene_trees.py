#!/usr/bin/env python3
"""test_scan_gene_trees.py -- scan_gene_trees.py on a small synthetic repository with planted cases (plan step
"Test each script on planted events"), through the real DIAMOND, MAFFT, trimAl and IQ-TREE 3 runs.

Eight genomes (four monocots, four eudicots), each protein evolved down a two-clade tree. Families F and X are copies
of one old duplication, as are F2 and X2; X and X2 are in every genome, plus 15 unrelated families.
  F   missing from Luzula and Carex. Luzula has an ortholog of F that OrthoFinder put alone in Z1; a call points at it
      (gene tree): the tree must put it inside F's clade -> loss rejected. Carex has only X; a call points at its X
      protein (gene tree): outside F's clade, sister group X -> loss holds.
  F2  missing from Luzula and Carex, both calls "loss holds" (no hit). Carex has an ortholog of F2 alone in Z2, which
      no call pointed at: the tree must find it inside F2's clade -> loss rejected; Luzula keeps "loss holds".
  F3  missing from Luzula, which has an ortholog of F3 alone in Z3 that a call points at (gene tree); F3 has no
      paralog anywhere, so its tree has no outgroup: the call must stay "check gene tree".
  F5  missing from Carex. Its main clade is complete but for one Ipomoea member that is really a copy of a sister
      lineage of X5; Carex's protein from that lineage (alone in Z5, pointed at by a gene-tree call) is sister to that
      member: the call must stay "check gene tree" (a member of F5 in its sister group), not become "loss holds".
F, F3 and F5 are picked up by --open-calls (their gene-tree calls), F2 by --families. Also checks the tree parser, the
family-clade rule (a whole tree of members is the family's clade) and sister groups on a hand-written newick.

usage: python3 test_scan_gene_trees.py --diamond PATH --phylo-bin DIR [--keep DIR] [--seed N]
Prints one line per check and "ALL PASS" (exit 0), or the failures (exit 1). Takes 2-3 minutes (four IQ-TREE runs).
"""
import argparse
import csv
import os
import random
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "scan_gene_trees.py")
sys.path.insert(0, HERE)
AA = "ACDEFGHIKLMNPQRSTVWY"
MONO = ["Juncus_effusus", "Oryza_sativa", "Luzula_sylvatica", "Carex_sylvatica"]
EUD = ["Fragaria_vesca_T2T", "Morus_alba", "Ipomoea_cairica", "Nepenthes_gracilis"]
SP = MONO + EUD
HEADER = ["family", "transition", "holo_species", "verdict", "reason", "yardstick_species", "query_species",
          "identity", "yardstick", "delta", "qcov", "call", "place", "locus", "gene", "gene_family",
          "sister_q_identity", "sister_q_qcov", "sister_q_call", "sister_q_place"]


def mutate(rng, prot, rate):
    p = list(prot)
    for i in range(1, len(p)):
        if rng.random() < rate:
            p[i] = rng.choice([x for x in AA if x != p[i]])
    return "".join(p)


def build(root, seed):
    rng = random.Random(seed)
    fam = {}

    def add(f, sp, g, p):
        fam.setdefault(f, {}).setdefault(sp, []).append((g, p))

    def clade_copies(anc, skip=()):
        """one copy per genome down ((monocots), (eudicots)) -> {species: protein}"""
        m, e = mutate(rng, anc, 0.08), mutate(rng, anc, 0.08)
        return {sp: mutate(rng, m if sp in MONO else e, 0.06) for sp in SP if sp not in skip}, m

    for tag, fid, xid, zid, holder in (("f1", "OG0000001", "OG0000002", "OG0000099", "Luzula_sylvatica"),
                                       ("f2", "OG0000003", "OG0000004", "OG0000098", "Carex_sylvatica")):
        a0 = "M" + "".join(rng.choice(AA) for _ in range(299))
        fa, xa = mutate(rng, a0, 0.35), mutate(rng, a0, 0.35)
        fc, fm = clade_copies(fa, skip=("Luzula_sylvatica", "Carex_sylvatica"))
        xc, _ = clade_copies(xa)
        for sp, p in fc.items():
            add(fid, sp, f"{sp[:2].lower()}_{tag}", p)
        for sp, p in xc.items():
            add(xid, sp, f"{sp[:2].lower()}_{tag}x", p)
        add(zid, holder, f"{holder[:2].lower()}_{tag}orth", mutate(rng, fm, 0.15))
    a3 = "M" + "".join(rng.choice(AA) for _ in range(279))
    f3c, f3m = clade_copies(a3, skip=("Luzula_sylvatica", "Carex_sylvatica"))
    for sp, p in f3c.items():
        add("OG0000005", sp, f"{sp[:2].lower()}_f3", p)
    add("OG0000097", "Luzula_sylvatica", "lu_f3orth", mutate(rng, f3m, 0.15))
    a5 = "M" + "".join(rng.choice(AA) for _ in range(289))
    f5a, x5a = mutate(rng, a5, 0.35), mutate(rng, a5, 0.35)
    b5 = mutate(rng, x5a, 0.15)
    f5c, _ = clade_copies(f5a, skip=("Luzula_sylvatica", "Carex_sylvatica"))
    for sp, p in f5c.items():
        add("OG0000006", sp, f"{sp[:2].lower()}_f5", p)
    x5c, _ = clade_copies(x5a)
    for sp, p in x5c.items():
        add("OG0000007", sp, f"{sp[:2].lower()}_f5x", p)
    add("OG0000006", "Ipomoea_cairica", "ip_f5b", mutate(rng, b5, 0.08))
    add("OG0000096", "Carex_sylvatica", "ca_f5orth", mutate(rng, b5, 0.08))
    for i in range(15):
        bc, _ = clade_copies("M" + "".join(rng.choice(AA) for _ in range(rng.randint(150, 400))))
        for sp, p in bc.items():
            add(f"OG00001{i:02d}", sp, f"{sp[:2].lower()}_b{i:02d}", p)

    og = os.path.join(root, "results", "comparative", "gene_scan", "orthofinder", "Results_scan", "Orthogroups")
    os.makedirs(og, exist_ok=True)
    with open(os.path.join(og, "Orthogroups.tsv"), "w") as fh:
        fh.write("\t".join(["Orthogroup"] + SP) + "\n")
        for f in sorted(fam):
            fh.write("\t".join([f] + [", ".join(g for g, _ in fam[f].get(sp, [])) for sp in SP]) + "\n")
    pd = os.path.join(root, "results", "comparative", "gene_scan", "orthofinder_input")
    os.makedirs(pd, exist_ok=True)
    for sp in SP:
        with open(os.path.join(pd, f"{sp}.fa"), "w") as fh:
            for f in sorted(fam):
                for g, p in fam[f].get(sp, []):
                    fh.write(f">{g}\n{p}*\n")
    os.makedirs(os.path.join(root, "config"), exist_ok=True)
    with open(os.path.join(root, "config", "gene_scan_analysis.yaml"), "w") as fh:
        fh.write("orthofinder: results/comparative/gene_scan/orthofinder/Results_scan\nout: analysis\n"
                 "candidate_tier: {min_holo_losses: 1, max_mono_losses: 1}\n")
    gc = os.path.join(root, "analysis", "genome_check")
    os.makedirs(gc, exist_ok=True)

    def row(f, t, h, v, why, g="", x=""):
        return [f, t, h, v, why, "Juncus_effusus", "Oryza_sativa", "", "", "", "", "", "", "", g, x, "", "", "", ""]
    with open(os.path.join(gc, "calls_rbh.tsv"), "w") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(HEADER)
        w.writerow(row("OG0000001", "T3", "Luzula_sylvatica", "check gene tree",
                       "ortholog-like hit on lu_f1orth of OG0000099", "lu_f1orth", "OG0000099"))
        w.writerow(row("OG0000001", "T4", "Carex_sylvatica", "check gene tree",
                       "ortholog-like hit on ca_f1x of OG0000002", "ca_f1x", "OG0000002"))
        w.writerow(row("OG0000003", "T3", "Luzula_sylvatica", "loss holds", "no hit"))
        w.writerow(row("OG0000003", "T4", "Carex_sylvatica", "loss holds", "no hit"))
        w.writerow(row("OG0000005", "T3", "Luzula_sylvatica", "check gene tree",
                       "ortholog-like hit on lu_f3orth of OG0000097", "lu_f3orth", "OG0000097"))
        w.writerow(row("OG0000006", "T4", "Carex_sylvatica", "check gene tree",
                       "ortholog-like hit on ca_f5orth of OG0000096", "ca_f5orth", "OG0000096"))
        w.writerow(row("OG0000105", "T3", "Luzula_sylvatica", "loss holds", "no hit"))
    os.makedirs(os.path.join(root, "analysis", "main"), exist_ok=True)
    with open(os.path.join(root, "analysis", "main", "candidates.tsv"), "w") as fh:
        fh.write("family\tk_holo\tholo_lost_in\tk_mono\tmono_lost_in\tn_informative\tconserved_in_mono\tmembers\n"
                 "OG0000001\t2\tT3,T4\t0\t\t2\t1\t\nOG0000003\t2\tT3,T4\t0\t\t2\t0\t\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--diamond", default=shutil.which("diamond"))
    ap.add_argument("--phylo-bin", required=True)
    ap.add_argument("--keep")
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    root = a.keep or tempfile.mkdtemp(prefix="scan_gene_trees_test_")
    if a.keep:
        shutil.rmtree(root, ignore_errors=True)
        os.makedirs(root)
    fails = []

    def check(ok, msg):
        print(("PASS  " if ok else "FAIL  ") + msg, flush=True)
        if not ok:
            fails.append(msg)

    # the tree parser, the family-clade rule and sister groups, on a hand-written tree
    from scan_gene_trees import family_clade, parse_newick, sister_of, support
    r0, order = parse_newick("((a:1,b:1)90/99:1,(c:1,(d:1,e:1)70/80:1)85/97:1,(f:1,g:1)60/50:1);")
    side, edge = family_clade(r0, order, frozenset("ab"))
    check(side == frozenset("ab") and support(edge.name) == (90.0, 99.0), "hand tree: clade {a,b}, support 90/99")
    side, edge = family_clade(r0, order, frozenset("abc"))
    check(side == frozenset("ab"), "hand tree: members a, b, c -> clade {a,b}: taking c would bring d and e")
    side, edge = family_clade(r0, order, frozenset("abde"))
    check(side == frozenset("abcde") and support(edge.name) == (60.0, 50.0),
          "hand tree: members a, b, d, e -> clade {a,b,c,d,e} with c inside, support of its branch 60/50")
    leaf = {n.name: n for n in order if not n.children}
    side, edge = family_clade(r0, order, frozenset("ab"))
    s, lab = sister_of(leaf["d"], edge)
    check(s == frozenset("e") and lab == "70/80", "hand tree: sister of d is e, support 70/80")
    s, lab = sister_of(leaf["c"], edge)
    check(s == frozenset("de") and lab == "85/97", "hand tree: sister of c is {d,e}, support 85/97")
    side, edge = family_clade(r0, order, frozenset("abcdefg"))
    check(side == frozenset("abcdefg") and edge is None, "hand tree: all leaves members -> the whole tree")

    build(root, a.seed)
    base = [sys.executable, SCRIPT]
    cfg = ["--config", "config/gene_scan_analysis.yaml"]
    steps = [base + ["prepare"] + cfg + ["--diamond", a.diamond, "--families=OG0000003", "--open-calls",
                                         "--threads", "2"]]
    for f in ("OG0000001", "OG0000003", "OG0000005", "OG0000006"):
        steps.append(base + ["tree"] + cfg + ["--family", f, "--phylo-bin", a.phylo_bin, "--threads", "2"])
    steps.append(base + ["summarize"] + cfg)
    for cmd in steps:
        p = subprocess.run(cmd, cwd=root, capture_output=True, text=True)
        print("\n".join("      " + x for x in p.stdout.splitlines()))
        if p.returncode != 0:
            print(p.stderr[-3000:])
            sys.exit(f"FAIL: {' '.join(cmd[2:4])} exited {p.returncode}")
    gt = os.path.join(root, "analysis", "gene_trees")
    fams = [x.strip() for x in open(os.path.join(gt, "families.txt")) if x.strip()]
    check(fams == ["OG0000003", "OG0000001", "OG0000005", "OG0000006"],
          f"families: OG0000003 by name, the others from their open calls ({fams})")
    lab1 = {r["gene"]: r for r in csv.DictReader(open(os.path.join(gt, "OG0000001", "labels.tsv")), delimiter="\t")}
    check(lab1.get("lu_f1orth", {}).get("role") == "flagged" and lab1.get("ca_f1x", {}).get("role") == "flagged",
          "OG0000001's input holds both proteins the calls pointed at")
    lab3 = {r["gene"]: r for r in csv.DictReader(open(os.path.join(gt, "OG0000003", "labels.tsv")), delimiter="\t")}
    check(lab3.get("ca_f2orth", {}).get("role") == "neighbour", "OG0000003's input holds Carex's Z2 protein "
          "as a neighbour (found by DIAMOND, not by a call)")
    tv = {(r["family"], r["transition"]): r for r in
          csv.DictReader(open(os.path.join(gt, "calls_tree.tsv")), delimiter="\t")}
    want = {("OG0000001", "T3"): "loss rejected", ("OG0000001", "T4"): "loss holds",
            ("OG0000003", "T3"): "loss holds", ("OG0000003", "T4"): "loss rejected",
            ("OG0000005", "T3"): "check gene tree", ("OG0000006", "T4"): "check gene tree"}
    for k, v in want.items():
        got = tv.get(k, {})
        check(got.get("verdict_tree") == v, f"{k[0]} {k[1]}: {v} (got {got.get('verdict_tree')}: "
              f"{got.get('reason_tree', '')[:120]})")
    check("no outgroup" in tv.get(("OG0000005", "T3"), {}).get("reason_tree", ""),
          "OG0000005: no outgroup, the gene-tree call stays open")
    check("members of the family in its sister group" in tv.get(("OG0000006", "T4"), {}).get("reason_tree", ""),
          "OG0000006: Carex's protein has a member of the family in its sister group, the call stays open")
    check(("OG0000105", "T3") not in tv, "a family without a tree is left alone")
    summ = open(os.path.join(gt, "summary_gene_trees.txt")).read()
    check("ca_f1x (OG0000002), the protein the call pointed at: outside the family's clade; sister group OG0000002"
          in summ, "Carex's X protein: outside F's clade, sister group X")
    check("lu_f1orth (OG0000099), the protein the call pointed at: inside the family's clade" in summ,
          "Luzula's misplaced ortholog: inside F's clade")
    print(f"synthetic repository in {root}" + ("" if a.keep else " (temporary)"))
    if not a.keep:
        shutil.rmtree(root, ignore_errors=True)
    if fails:
        print(f"{len(fails)} FAILED")
        sys.exit(1)
    print("ALL PASS")


if __name__ == "__main__":
    main()
