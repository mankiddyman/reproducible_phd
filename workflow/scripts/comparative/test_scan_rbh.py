#!/usr/bin/env python3
"""test_scan_rbh.py -- scan_rbh.py on a small synthetic repository with planted cases (plan step "Test each script on
planted events").

Two species, M. notabilis (holo, H) and M. alba (mono sister, S), 60 background families and the planted cases, each
a "check gene tree" call in a hand-written calls.tsv (the hit gene g and its family X as scan_genome_check.py writes
them):
  F08  g = an ortholog of F08 (10% from F08's ancestor, as is M. alba's F08) that OrthoFinder put in its own family
       S08: A and B hold                                                                         -> loss rejected
  F12  g = M. notabilis' gene of the paralog family P12 (P12 is 30% from F12; M. alba has both): g's best hit in M. alba
       is P12's gene                                                                             -> loss holds
  F13  g (family X13) is 35% from F13's ancestor; M. notabilis also has g4 (X14), 10% from it: g's best hit in
       M. alba is F13's gene, but F13's best hit in M. notabilis is g4                           -> check gene tree
  F14  g is M. notabilis' gene of F14 itself: a paralog question, not tested                     -> check gene tree
  F15  M. alba has two identical proteins, one in F15 and one in Y15, and g (X15) is 10% from them: g's best hits
       tie between F15 and another family                                                       -> check gene tree
  F16  g (X16) passes both tests, but X16 also has a gene in Fragaria and none in M. alba: H and S may have lost
       different copies of an old duplication                                                    -> check gene tree
  F09  a "loss holds" call, passed through unchanged
With min_holo_losses 1, the family table must then show F08 rejected, F12 and F09 verified and F13-F16 to check.

usage: python3 test_scan_rbh.py --diamond PATH [--keep DIR]
Prints one line per check and "ALL PASS" (exit 0), or the failures (exit 1). Takes a few seconds.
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
SCRIPT = os.path.join(HERE, "scan_rbh.py")
AA = "ACDEFGHIKLMNPQRSTVWY"
SP = ["Morus_notabilis", "Morus_alba", "Fragaria_vesca_T2T"]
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
    rnd = lambda n: "M" + "".join(rng.choice(AA) for _ in range(n - 1))   # noqa: E731
    fam = {}                                     # family -> {species: [(gene, protein)]}

    def add(f, sp, g, p):
        fam.setdefault(f, {}).setdefault(sp, []).append((g, p))

    for i in range(60):
        anc = rnd(rng.randint(200, 500))
        for sp in SP:
            add(f"B{i:02d}", sp, f"{sp[:3]}{sp.split('_')[1][:3]}_b{i:02d}", mutate(rng, anc, 0.10))
    a08 = rnd(380)
    add("F08", "Morus_alba", "Moralb_F08", mutate(rng, a08, 0.10))
    add("S08", "Morus_notabilis", "Mornot_split08", mutate(rng, a08, 0.10))
    a12 = rnd(350)
    p12 = mutate(rng, a12, 0.30)
    add("F12", "Morus_alba", "Moralb_F12", mutate(rng, a12, 0.10))
    add("P12", "Morus_alba", "Moralb_P12", mutate(rng, p12, 0.10))
    add("P12", "Morus_notabilis", "Mornot_P12", mutate(rng, p12, 0.10))
    a13 = rnd(330)
    add("F13", "Morus_alba", "Moralb_F13", a13)
    add("X13", "Morus_notabilis", "Mornot_g3", mutate(rng, a13, 0.35))
    add("X14", "Morus_notabilis", "Mornot_g4", mutate(rng, a13, 0.10))
    a14 = rnd(300)
    add("F14", "Morus_alba", "Moralb_F14", mutate(rng, a14, 0.10))
    add("F14", "Morus_notabilis", "Mornot_F14x", mutate(rng, a14, 0.30))
    a15 = rnd(320)
    add("F15", "Morus_alba", "Moralb_F15", a15)
    add("Y15", "Morus_alba", "Moralb_Y15", a15)
    add("X15", "Morus_notabilis", "Mornot_g15", mutate(rng, a15, 0.10))
    a16 = rnd(310)
    add("F16", "Morus_alba", "Moralb_F16", mutate(rng, a16, 0.10))
    add("X16", "Morus_notabilis", "Mornot_g16", mutate(rng, a16, 0.15))
    add("X16", "Fragaria_vesca_T2T", "Fravesca_x16", mutate(rng, a16, 0.40))
    add("F09", "Morus_alba", "Moralb_F09", rnd(300))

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
                    fh.write(f">{g}\n{p}\n")
    os.makedirs(os.path.join(root, "config"), exist_ok=True)
    with open(os.path.join(root, "config", "gene_scan_analysis.yaml"), "w") as fh:
        fh.write("orthofinder: results/comparative/gene_scan/orthofinder/Results_scan\nout: analysis\n"
                 "candidate_tier: {min_holo_losses: 1, max_mono_losses: 1}\n")
    gc = os.path.join(root, "analysis", "genome_check")
    os.makedirs(gc, exist_ok=True)
    row = lambda f, v, why, g="", x="": [f, "T5", "Morus_notabilis", v, why, "Morus_alba", "Fragaria_vesca_T2T",  # noqa: E731
                                          "0.80", "0.82", "0.10", "0.98", "intact", "other family" if g else "",
                                          "chr1:1-2" if g else "", g, x, "", "", "", ""]
    with open(os.path.join(gc, "calls.tsv"), "w") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(HEADER)
        w.writerow(row("F08", "check gene tree", "ortholog-like hit on Mornot_split08 of S08", "Mornot_split08", "S08"))
        w.writerow(row("F12", "check gene tree", "ortholog-like hit on Mornot_P12 of P12", "Mornot_P12", "P12"))
        w.writerow(row("F13", "check gene tree", "ortholog-like hit on Mornot_g3 of X13", "Mornot_g3", "X13"))
        w.writerow(row("F14", "check gene tree", "ortholog-like hit on Mornot_F14x of F14", "Mornot_F14x", "F14"))
        w.writerow(row("F15", "check gene tree", "ortholog-like hit on Mornot_g15 of X15", "Mornot_g15", "X15"))
        w.writerow(row("F16", "check gene tree", "ortholog-like hit on Mornot_g16 of X16", "Mornot_g16", "X16"))
        w.writerow(row("F09", "loss holds", "no hit"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--diamond", default=shutil.which("diamond"))
    ap.add_argument("--keep")
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    if not a.diamond:
        sys.exit("no diamond: give --diamond")
    root = a.keep or tempfile.mkdtemp(prefix="scan_rbh_test_")
    if a.keep:
        shutil.rmtree(root, ignore_errors=True)
        os.makedirs(root)
    build(root, a.seed)
    p = subprocess.run([sys.executable, SCRIPT, "--config", "config/gene_scan_analysis.yaml", "--diamond", a.diamond,
                        "--threads", "2"], cwd=root, capture_output=True, text=True)
    print("\n".join("      " + x for x in p.stdout.splitlines()))
    if p.returncode != 0:
        print(p.stderr[-3000:])
        sys.exit(f"FAIL: scan_rbh.py exited {p.returncode}")
    fails = []

    def check(ok, msg):
        print(("PASS  " if ok else "FAIL  ") + msg, flush=True)
        if not ok:
            fails.append(msg)

    gc = os.path.join(root, "analysis", "genome_check")
    calls = {r["family"]: r for r in csv.DictReader(open(os.path.join(gc, "calls_rbh.tsv")), delimiter="\t")}
    want = {"F08": "loss rejected", "F12": "loss holds", "F13": "check gene tree", "F14": "check gene tree",
            "F15": "check gene tree", "F16": "check gene tree", "F09": "loss holds"}
    for f, v in want.items():
        check(calls[f]["verdict"] == v, f"{f}: {v} (got {calls[f]['verdict']}: {calls[f]['reason']})")
    check("in the family itself" in calls["F14"]["reason"], "F14: not tested, a hit in the family itself")
    check("tie between" in calls["F15"]["reason"], "F15: tied best hits leave the call open")
    check("old duplication" in calls["F16"]["reason"], "F16: agreeing best hits left open when the hit's family "
          "has genes outside the holo species and none in the sister")
    check(calls["F09"]["reason"] == "no hit", "a call that was not 'check gene tree' passes through unchanged")
    fam = {r["family"]: r for r in csv.DictReader(open(os.path.join(gc, "families_rbh.tsv")), delimiter="\t")}
    check(fam["F08"]["rejected_in"] == "T5" and fam["F12"]["verified_in"] == "T5" and fam["F09"]["verified_in"] == "T5"
          and all(fam[f]["check_tree_in"] == "T5" for f in ("F13", "F14", "F15", "F16")),
          "family table: F08 rejected, F12 and F09 verified, F13-F16 to check")
    print(f"synthetic repository in {root}" + ("" if a.keep else " (temporary)"))
    if not a.keep:
        shutil.rmtree(root, ignore_errors=True)
    if fails:
        print(f"{len(fails)} FAILED")
        sys.exit(1)
    print("ALL PASS")


if __name__ == "__main__":
    main()
