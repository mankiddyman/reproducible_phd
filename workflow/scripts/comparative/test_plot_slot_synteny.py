#!/usr/bin/env python3
"""test_plot_slot_synteny.py -- plot_slot_synteny.py on the synthetic genomes of test_scan_synteny.py (which it runs
first, keeping its files), for the plan "KNL2 absence tested by profile and synteny; one tree for all kleisins"
(2026-12-21).

Data: test_scan_synteny.py's slots.json, KNL2 found from Oryza (its copy Ory00402), plus slots planted here: a second
Oryza copy ("OryFAKE") whose slots are those of the first, C. epithymum's over a gap of 2 N-runs, 600 bp, and none in
Ipomoea; and a second, smaller block of the first copy in C. campestris (6 anchors, on chr2).
Checks
  1. the figure is written
  2. one table line per genome and copy: 5 genomes x 2 copies
  3. Chamaelirium's slot holds a fragment (its planted remnant), Chionographis' is empty
  4. C. epithymum's planted-copy slot: the assembly gap with its 2 N-runs and 600 bp
  5. Ipomoea, planted copy: no block found
  6. C. campestris: the block with the most anchors drawn, the 6-anchor block listed under it
  7. one column, no --source: per genome its most telling slot (Chamaelirium: the fragment, found from Oryza); a
     member planted in C. epithymum's slot is named; with --profile-loci, Chionographis "profile: 1 locus" and the
     others "profile: no hit"
usage: python3 test_plot_slot_synteny.py --miniprot PATH --diamond PATH [--seed N] [--keep DIR]
Prints one line per check and "ALL PASS" (exit 0), or the failures (exit 1). Takes about 20 s.
"""
import argparse
import copy
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--miniprot", default=shutil.which("miniprot") or "miniprot")
    ap.add_argument("--diamond", default=shutil.which("diamond") or "diamond")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--keep", default="")
    a = ap.parse_args()
    root = a.keep or tempfile.mkdtemp(prefix="test_plot_slot_synteny_")
    if a.keep:
        shutil.rmtree(root, ignore_errors=True)
    p = subprocess.run([sys.executable, os.path.join(HERE, "test_scan_synteny.py"), "--miniprot", a.miniprot,
                        "--diamond", a.diamond, "--seed", str(a.seed), "--keep", root], capture_output=True, text=True)
    fails = []

    def check(ok, what):
        print(("PASS " if ok else "FAIL ") + what, flush=True)
        if not ok:
            fails.append(what)

    sdir = os.path.join(root, "results/comparative/gene_scan/analysis/synteny")
    if p.returncode != 0 or not os.path.exists(os.path.join(sdir, "slots.json")):
        print(p.stdout[-3000:] + p.stderr[-2000:])
        sys.exit("test_scan_synteny.py did not give its slots.json: nothing to plot")
    sj = json.load(open(os.path.join(sdir, "slots.json")))
    first = [r for r in sj if r["unit"] == "KNL2" and r["slot"]["source"] == "Oryza_sativa"]
    extra = []
    for r in first:
        if r["species"] == "Ipomoea_cairica":
            continue
        c = copy.deepcopy(r)
        c["slot"]["source_genes"], c["slot"]["source_locus"] = "OryFAKE(KNL2)", "chr3:1-1000"
        if r["species"] == "Cuscuta_epithymum":
            c["slot"]["flags"], c["slot"]["gap_runs"], c["slot"]["gap_bp"] = ["gap"], 2, 600
        extra.append(c)
    for r in sj:
        if r["unit"] == "KNL2" and r["species"] == "Cuscuta_epithymum":
            r["slot"]["slot_genes"] = [dict(gene="Cep_g1", length=71, member="KNL2", of_the_gene=True, coverage=0.07)]
    for r in first:
        if r["species"] == "Cuscuta_campestris":
            c = copy.deepcopy(r)
            c["slot"]["n_anchors"], c["slot"]["contig"] = 6, "chr2"
            extra.append(c)
    pdir = os.path.join(root, "plotdata")
    os.makedirs(pdir, exist_ok=True)
    json.dump(sj + extra, open(os.path.join(pdir, "slots.json"), "w"))
    png = os.path.join(pdir, "knl2.png")
    q = subprocess.run([sys.executable, os.path.join(HERE, "plot_slot_synteny.py"), "--config",
                        "config/gene_scan_analysis.yaml", "--synteny-dir", pdir, "--unit", "KNL2", "--source",
                        "Oryza_sativa", "--labels", "Ory00402=first copy (Ory00402),OryFAKE=planted copy",
                        "--out-png", png], cwd=root, capture_output=True, text=True)
    out = q.stdout + q.stderr
    check(q.returncode == 0 and os.path.exists(png) and os.path.getsize(png) > 10_000,
          f"the figure is written (exit {q.returncode}, {os.path.getsize(png) if os.path.exists(png) else 0} B)")
    lines = [x for x in out.splitlines() if re.match(r"  \S", x)]
    check(len(lines) == 10, f"one table line per genome and copy: {len(lines)} of 10")
    row = {(x.split()[0], x.split()[1]): x for x in lines}
    check("a fragment is there" in row.get(("Chamaelirium_luteum", "Ory00402"), "")
          and "empty" in row.get(("Chionographis_japonica", "Ory00402"), ""),
          "Chamaelirium's slot holds a fragment, Chionographis' is empty")
    check("assembly gap: 2 N-run(s), 600 bp" in row.get(("Cuscuta_epithymum", "OryFAKE"), ""),
          f"C. epithymum's planted-copy slot shows its gap ({row.get(('Cuscuta_epithymum', 'OryFAKE'), '')[-70:]})")
    check("no block found" in row.get(("Ipomoea_cairica", "OryFAKE"), ""), "Ipomoea, planted copy: no block found")
    cc = [x for x in out.splitlines() if "also chr2:" in x]
    check(len(cc) == 1 and "6 anchors" in cc[0] and "chr2:" not in row.get(("Cuscuta_campestris", "Ory00402"), "x"),
          "C. campestris: the block with the most anchors drawn, the 6-anchor block listed under it")
    loci = os.path.join(pdir, "loci.tsv")
    with open(loci, "w") as fh:
        fh.write("species\tprofile\tsequence\n" + "Chionographis_japonica\tall\tchr1\n"
                 + "Chionographis_japonica\tminus_x\tchr1\n")
    png2 = os.path.join(pdir, "knl2_any.png")
    q2 = subprocess.run([sys.executable, os.path.join(HERE, "plot_slot_synteny.py"), "--config",
                         "config/gene_scan_analysis.yaml", "--synteny-dir", pdir, "--unit", "KNL2", "--labels",
                         "any=nearest relative with KNL2", "--profile-loci", loci, "--out-png", png2], cwd=root,
                        capture_output=True, text=True)
    out2 = q2.stdout + q2.stderr
    lines2 = [x for x in out2.splitlines() if re.match(r"  \S", x)]
    row2 = {x.split()[0]: x for x in lines2}
    check(q2.returncode == 0 and os.path.exists(png2) and len(lines2) == 5
          and "from Oryza_sativa" in row2.get("Chamaelirium_luteum", "") and "a fragment is there" in
          row2.get("Chamaelirium_luteum", "") and "in the slot: Cep_g1 71 aa (KNL2 member)" in
          row2.get("Cuscuta_epithymum", "") and "[profile: 1 locus]" in row2.get("Chionographis_japonica", "")
          and "[profile: no hit]" in row2.get("Chamaelirium_luteum", ""),
          f"one column: Chamaelirium's fragment from Oryza, C. epithymum's member named "
          f"({row2.get('Cuscuta_epithymum', '')[-60:]})")
    print(("ALL PASS" if not fails else f"{len(fails)} FAILED") + f" (seed {a.seed}; files in {root})")
    if fails:
        print(out[-3000:] + out2[-3000:])
    elif not a.keep:
        shutil.rmtree(root, ignore_errors=True)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
