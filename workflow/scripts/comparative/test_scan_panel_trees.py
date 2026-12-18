#!/usr/bin/env python3
"""test_scan_panel_trees.py -- scan_panel_trees.py on a small synthetic repository with planted cases (plan step
"Test each script on planted events"), through the real DIAMOND, MAFFT, trimAl and IQ-TREE 3 runs.

Ten genomes (six monocots, four eudicots), each protein evolved down a two-clade tree, with the scan's real
config/gene_scan.csv (roles) and panel; Arabidopsis references copied from the eudicot ancestors.
  BUB3 set (BUB3.3 + BUB3.1/2)  BUB3.3 and BUB3.1/2 are copies of one old duplication. BUB3.3 is missing from Carex and
                                Rhynchospora (the final calls: lost at T4), which keep BUB3.1/2 -> T4 loss holds: their
                                proteins sit outside BUB3.3's clade, which has BUB3.1/2 as outgroup
  SGO set (SGO)                 SGO1 and SGO2 split from one copy that had split from a third family Y; SGO1 in every
                                genome but Luzula, SGO2 in eudicots, and L. sylvatica keeps an SGO2 copy that the
                                panel missed (alone in its own family) while the final calls say SGO is lost from both
                                Luzula (T3) -> T3 loss rejected; Arabidopsis SGO1 sits with SGO1 copies, SGO2 with SGO2
  TPXL6 set (TPXL6-short)       missing from both Luzula, no paralog anywhere -> T3 loss holds: DIAMOND finds no Luzula
                                protein of the family
Also: labels and roles in labels.tsv, Arabidopsis proteins in each input, the panel's families list.
usage: python3 test_scan_panel_trees.py --diamond PATH --phylo-bin DIR [--keep DIR] [--seed N]
Prints one line per check and "ALL PASS" (exit 0), or the failures (exit 1). Takes a few minutes (three IQ-TREE runs).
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
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
SCRIPT = os.path.join(HERE, "scan_panel_trees.py")
TREES = os.path.join(HERE, "scan_gene_trees.py")
AA = "ACDEFGHIKLMNPQRSTVWY"
MONO = ["Juncus_effusus", "Oryza_sativa", "Luzula_sylvatica", "Luzula_pallescens", "Carex_sylvatica",
        "Rhynchospora_breviuscula"]
EUD = ["Fragaria_vesca_T2T", "Morus_alba", "Ipomoea_cairica", "Nepenthes_gracilis"]
SP = MONO + EUD
UNITS = ["BUB3.3", "BUB3.1/2", "SGO", "TPXL6-short"]
LOST = {("Carex_sylvatica", "BUB3.3"), ("Rhynchospora_breviuscula", "BUB3.3"), ("Luzula_sylvatica", "SGO"),
        ("Luzula_pallescens", "SGO"), ("Luzula_sylvatica", "TPXL6-short"), ("Luzula_pallescens", "TPXL6-short")}


def mutate(rng, prot, rate):
    p = list(prot)
    for i in range(1, len(p)):
        if rng.random() < rate:
            p[i] = rng.choice([x for x in AA if x != p[i]])
    return "".join(p)


def write_tsv(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def build(root, seed):
    rng = random.Random(seed)
    fam, members, at = {}, [], {}

    def add(f, sp, g, p, unit=""):
        fam.setdefault(f, {}).setdefault(sp, []).append((g, p))
        if unit:
            members.append([sp, g, unit, 1, "AT|x", 300, len(p), f])

    def clade_copies(anc, skip=()):
        """one copy per genome down ((monocots), (eudicots)) -> ({species: protein}, eudicot ancestor)"""
        m, e = mutate(rng, anc, 0.08), mutate(rng, anc, 0.08)
        return {sp: mutate(rng, m if sp in MONO else e, 0.06) for sp in SP if sp not in skip}, e

    def tag(sp):
        return sp.split("_")[0][:3].lower() + sp.split("_")[1][:3]

    # BUB3: an old duplication into BUB3.3 (U) and BUB3.1/2 (V)
    a0 = "M" + "".join(rng.choice(AA) for _ in range(339))
    ua, va = mutate(rng, a0, 0.35), mutate(rng, a0, 0.35)
    uc, ue = clade_copies(ua, skip=("Carex_sylvatica", "Rhynchospora_breviuscula"))
    vc, ve = clade_copies(va)
    for sp, p in uc.items():
        add("OGU", sp, f"{tag(sp)}_bub33", p, "BUB3.3")
    for sp, p in vc.items():
        add("OGV", sp, f"{tag(sp)}_bub312", p, "BUB3.1/2")
    at["AT1G69400"] = mutate(rng, ue, 0.06)
    v_at = mutate(rng, ve, 0.06)
    at["AT3G19590"], at["AT1G49910"] = mutate(rng, v_at, 0.03), mutate(rng, v_at, 0.03)
    # SGO: b0 -> Y and c0; c0 -> SGO1 (W1) and SGO2 (W2)
    b0 = "M" + "".join(rng.choice(AA) for _ in range(359))
    ya, c0 = mutate(rng, b0, 0.40), mutate(rng, b0, 0.15)
    w1a, w2a = mutate(rng, c0, 0.30), mutate(rng, c0, 0.30)
    yc, _ = clade_copies(ya)
    for sp, p in yc.items():
        add("OGY", sp, f"{tag(sp)}_ylike", p)
    w1c, w1e = clade_copies(w1a, skip=("Luzula_sylvatica", "Luzula_pallescens"))
    for sp, p in w1c.items():
        add("OGW1", sp, f"{tag(sp)}_sgo1", p, "SGO")
    w2c, w2e = clade_copies(w2a)
    for sp, p in w2c.items():
        if sp in EUD:
            add("OGW2", sp, f"{tag(sp)}_sgo2", p, "SGO")
    add("OGZ1", "Luzula_sylvatica", "lusyl_sgo2orth", w2c["Luzula_sylvatica"])     # not a member: the panel missed it
    at["AT3G10440"], at["AT5G04320"] = mutate(rng, w1e, 0.06), mutate(rng, w2e, 0.06)
    # TPXL6-short: no paralog, missing from both Luzula
    t0 = "M" + "".join(rng.choice(AA) for _ in range(249))
    tc, te = clade_copies(t0, skip=("Luzula_sylvatica", "Luzula_pallescens"))
    for sp, p in tc.items():
        add("OGT", sp, f"{tag(sp)}_tpxl6", p, "TPXL6-short")
    at["AT5G37478"] = mutate(rng, te, 0.06)
    for i in range(15):
        bc, _ = clade_copies("M" + "".join(rng.choice(AA) for _ in range(rng.randint(150, 400))))
        for sp, p in bc.items():
            add(f"OGB{i:02d}", sp, f"{tag(sp)}_b{i:02d}", p)

    og = os.path.join(root, "results", "comparative", "gene_scan", "orthofinder", "Results_scan", "Orthogroups")
    os.makedirs(og, exist_ok=True)
    with open(os.path.join(og, "Orthogroups.tsv"), "w") as fh:
        fh.write("\t".join(["Orthogroup"] + SP) + "\n")
        for f in sorted(fam):
            fh.write("\t".join([f] + [", ".join(g for g, _ in fam[f].get(sp, [])) for sp in SP]) + "\n")
    pdir = os.path.join(root, "results", "comparative", "gene_scan", "orthofinder_input")
    os.makedirs(pdir, exist_ok=True)
    for sp in SP:
        with open(os.path.join(pdir, f"{sp}.fa"), "w") as fh:
            for f in sorted(fam):
                for g, p in fam[f].get(sp, []):
                    fh.write(f">{g}\n{p}*\n")
    os.makedirs(os.path.join(root, "config"), exist_ok=True)
    for fn in ("gene_scan.csv", "gene_scan_panel.csv"):
        shutil.copy(os.path.join(REPO, "config", fn), os.path.join(root, "config", fn))
    with open(os.path.join(root, "config", "gene_scan_analysis.yaml"), "w") as fh:
        fh.write("orthofinder: results/comparative/gene_scan/orthofinder/Results_scan\nroles: config/gene_scan.csv\n"
                 "out: analysis\n")
    P = os.path.join(root, "analysis", "panel")
    os.makedirs(P, exist_ok=True)
    write_tsv(os.path.join(P, "members.tsv"), ["species", "gene", "unit", "round", "best_hit", "bitscore", "length",
                                               "family"], members)
    with open(os.path.join(P, "at_panel.faa"), "w") as fh:
        for agi, p in sorted(at.items()):
            fh.write(f">AT|{agi}\n{p}\n")
    S = os.path.join(root, "analysis", "sets")
    os.makedirs(S, exist_ok=True)
    write_tsv(os.path.join(S, "final_calls.tsv"), ["species", "unit", "complex", "panel_call", "synteny", "published",
                                                   "final", "evidence"],
              [[sp, u, "x", "absent" if (sp, u) in LOST else "intact", "", "",
                "lost" if (sp, u) in LOST else "present", ""] for sp in SP for u in UNITS])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--diamond", default=shutil.which("diamond"))
    ap.add_argument("--phylo-bin", required=True)
    ap.add_argument("--keep")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    root = a.keep or tempfile.mkdtemp(prefix="scan_panel_trees_test_")
    if a.keep:
        shutil.rmtree(root, ignore_errors=True)
        os.makedirs(root)
    fails = []

    def check(ok, msg):
        print(("PASS  " if ok else "FAIL  ") + msg, flush=True)
        if not ok:
            fails.append(msg)

    build(root, a.seed)
    cfg = ["--config", "config/gene_scan_analysis.yaml"]
    steps = [[sys.executable, SCRIPT, "prepare"] + cfg + ["--diamond", a.diamond, "--threads", "2",
                                                          "--set", "BUB3=BUB3.3+BUB3.1/2", "--set", "SGO=SGO",
                                                          "--set", "TPXL6=TPXL6-short"]]
    for f in ("panel_BUB3", "panel_SGO", "panel_TPXL6"):
        steps.append([sys.executable, TREES, "tree"] + cfg + ["--family", f, "--phylo-bin", a.phylo_bin,
                                                              "--threads", "2"])
    steps.append([sys.executable, SCRIPT, "read"] + cfg)
    for cmd in steps:
        p = subprocess.run(cmd, cwd=root, capture_output=True, text=True)
        print("\n".join("      " + x for x in p.stdout.splitlines()))
        if p.returncode != 0:
            print(p.stderr[-3000:])
            sys.exit(f"FAIL: {os.path.basename(cmd[1])} {cmd[2]} exited {p.returncode}")
    gt = os.path.join(root, "analysis", "gene_trees")
    fams = [x.strip() for x in open(os.path.join(gt, "panel_families.txt")) if x.strip()]
    check(fams == ["panel_BUB3", "panel_SGO", "panel_TPXL6"], f"three trees listed ({fams})")
    lab = {r["gene"]: r for r in csv.DictReader(open(os.path.join(gt, "panel_SGO", "labels.tsv")), delimiter="\t")}
    check(lab.get("lusyl_sgo2orth", {}).get("role") == "neighbour",
          "SGO input: L. sylvatica's missed SGO2 copy found by DIAMOND as a neighbour")
    check(lab.get("AT3G10440", {}).get("role") == "arabidopsis" and lab.get("AT5G04320", {}).get("role") == "arabidopsis",
          "SGO input: both Arabidopsis references (SGO1, SGO2)")
    lb = {r["gene"]: r for r in csv.DictReader(open(os.path.join(gt, "panel_BUB3", "labels.tsv")), delimiter="\t")}
    check(lb.get("carsyl_bub312", {}).get("role") == "member" and lb["carsyl_bub312"]["unit"] == "BUB3.1/2",
          "BUB3 input: Carex's BUB3.1/2 a member of BUB3.1/2")
    calls = {(r["gene"], r["transition"]): r for r in
             csv.DictReader(open(os.path.join(gt, "panel_tree_calls.tsv")), delimiter="\t")}
    want = {("BUB3.3", "T4"): "loss holds", ("SGO", "T3"): "loss rejected", ("TPXL6-short", "T3"): "loss holds"}
    for k, v in want.items():
        got = calls.get(k, {})
        check(got.get("verdict") == v, f"{k[0]} {k[1]}: {v} (got {got.get('verdict')}: {got.get('reason', '')[:140]})")
    check("lusyl_sgo2orth" in calls.get(("SGO", "T3"), {}).get("reason", ""),
          "SGO T3: the reason names L. sylvatica's protein")
    check("DIAMOND hit" in calls.get(("TPXL6-short", "T3"), {}).get("reason", ""),
          "TPXL6-short T3: no Luzula protein among the DIAMOND hits")
    check(("BUB3.1/2", "T4") not in calls, "BUB3.1/2: no holo loss, no call")
    summ = open(os.path.join(gt, "summary_panel_trees.txt")).read()
    s1 = next((x for x in summ.splitlines() if "Arabidopsis SGO1:" in x), "")
    s2 = next((x for x in summ.splitlines() if "Arabidopsis SGO2:" in x), "")
    check("OGW1" in s1 and "OGW2" not in s1, f"Arabidopsis SGO1's sister group: SGO1 copies ({s1.strip()[:120]})")
    check("OGW2" in s2 and "OGW1" not in s2, f"Arabidopsis SGO2's sister group: SGO2 copies ({s2.strip()[:120]})")
    print(f"synthetic repository in {root}" + ("" if a.keep else " (temporary)"))
    if not a.keep:
        shutil.rmtree(root, ignore_errors=True)
    if fails:
        print(f"{len(fails)} FAILED")
        sys.exit(1)
    print("ALL PASS")


if __name__ == "__main__":
    main()
