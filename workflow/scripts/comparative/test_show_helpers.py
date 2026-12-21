#!/usr/bin/env python3
"""test_show_helpers.py -- show_units.py and show_go.py on small synthetic tables with planted answers.

Checks:
  1. show_units: each genome's call, copies and loci, with the annotated gene and the * of OrthoFinder's input
  2. show_units: --genomes prints only those genomes, in config order
  3. show_units: step 8's per-transition rows for a gene that has them
  4. show_go: the counts of the category (tested, raw p <= 0.05, at 1/128)
  5. show_go: the top terms by raw p, then p_term, and only the category asked for
  6. show_go: the keyword terms with their ranks
usage: python3 test_show_helpers.py [--keep DIR]
"""
import argparse
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
results = []


def check(ok, msg):
    results.append(bool(ok))
    print(("PASS  " if ok else "FAIL  ") + msg, flush=True)


def write(path, header, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")


def build(root):
    os.makedirs(os.path.join(root, "config"), exist_ok=True)
    with open(os.path.join(root, "config", "gene_scan.csv"), "w") as fh:
        fh.write("species_id,transition,role,centromere,of_regex,gs_regex,gs_ploidy\n")
        for sp, cen in (("Juncus_effusus", "monocentric"), ("Nepenthes_gracilis", "monocentric"),
                        ("Drosera_binata", "monocentric"), ("Luzula_sylvatica", "holocentric")):
            fh.write(f"{sp},T1,x,{cen},,,\n")
    A = os.path.join(root, "results", "comparative", "gene_scan", "analysis")
    write(os.path.join(A, "panel", "calls.tsv"),
          ["species", "unit", "complex", "call", "call_whole_reference", "copies_input", "copies_all",
           "copies_baseline", "extra_copies", "n_members", "members", "note"],
          [["Nepenthes_gracilis", "KNL2", "CENH3 loading", "intact", "intact", 1, 1, 1, 0, 1, "g11", ""],
           ["Drosera_binata", "KNL2", "CENH3 loading", "absent", "absent", 0, 0, 1, 0, 0, "", "no hit"],
           ["Juncus_effusus", "KNL2", "CENH3 loading", "absent", "absent", 0, 0, 1, 0, 0, "", ""],
           ["Luzula_sylvatica", "SGO", "shugoshin", "absent", "absent", 0, 0, 1, 0, 0, "", ""],
           ["Drosera_binata", "BUB3.3", "SAC", "intact", "intact", 0, 1, 1, 0, 0, "", "locus not in the input"]])
    write(os.path.join(A, "panel", "loci.tsv"),
          ["species", "unit", "status", "contig", "start", "end", "in_orthofinder_input", "annotated_genes"],
          [["Nepenthes_gracilis", "KNL2", "intact", "chr4_dom", 2240000, 2245000, "True", "g11"],
           ["Luzula_sylvatica", "SGO", "fragment", "chr3", 43430000, 43431000, "True", "chr3-g1323"],
           ["Drosera_binata", "BUB3.3", "intact", "chr9_hap2", 5100000, 5104000, "False", ""]])
    write(os.path.join(A, "copies", "unit_copies.tsv"),
          ["unit", "complex", "transition", "holo_copies", "sister_copies", "outgroup_copies", "event"],
          [["BUB3.3", "SAC", "T6", "1", "1", "2,1", "holo_decrease"], ["BUB3.3", "SAC", "T7", "1,1", "1", "2", "kept"]])
    rows = []
    for i, (cat, name, praw, pterm) in enumerate([
            ("C", "kinetochore", 0.5, 0.2), ("C", "cohesin complex", 0.25, 0.9), ("C", "nucleus", 0.031, 0.01),
            ("C", "chloroplast", 0.031, 0.002), ("C", "condensed chromosome, centromeric region", 1.0, 1.0),
            ("C", "spindle", 0.0078125, 0.3), ("P", "cell morphogenesis", 0.001, 0.001),
            ("F", "peroxidase activity", 0.062, 0.04)]):
        rows.append([f"GO:{i:07d}", cat, name, 10 + i, 10 + i, 2, 1.5, praw, 0.5, pterm, "T3,T4"])
    write(os.path.join(A, "sets", "go_terms.tsv"),
          ["go_id", "category", "name", "families", "informative", "transitions_with_holo_loss", "expected", "p_raw",
           "p_rate_adjusted", "p_term", "holo_loss_in"], rows)


def run(root, *args):
    p = subprocess.run([sys.executable, *args], cwd=root, capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--keep", default="")
    a = ap.parse_args()
    root = a.keep or tempfile.mkdtemp(prefix="test_show_helpers_")
    os.makedirs(root, exist_ok=True)
    build(root)
    su, sg = os.path.join(HERE, "show_units.py"), os.path.join(HERE, "show_go.py")

    rc, out = run(root, su, "KNL2", "SGO", "BUB3.3")
    nep = [x for x in out.splitlines() if x.strip().startswith("Nepenthes_gracilis")]
    check(rc == 0 and nep and "intact" in nep[0] and "chr4_dom:2.24Mb intact* [g11]" in nep[0]
          and any("Luzula_sylvatica" in x and "chr3:43.43Mb fragment* [chr3-g1323]" in x for x in out.splitlines())
          and any("Drosera_binata" in x and "chr9_hap2:5.10Mb intact" in x and "note: locus not in the input" in x
                  for x in out.splitlines()),
          "show_units: calls, copies and loci with their annotated genes, the input's * and the call's note")
    rc2, out2 = run(root, su, "KNL2", "--genomes", "Drosera_binata,Nepenthes_gracilis")
    names = [x.split()[0] for x in out2.splitlines() if x.startswith("  ") and not x.startswith("   ")]
    check(rc2 == 0 and names == ["Nepenthes_gracilis", "Drosera_binata"],
          f"show_units --genomes: only those genomes, in config order ({names})")
    check("T6  1 | 1 | 2,1; holo_decrease" in out and "T7  1,1 | 1 | 2; kept" in out,
          "show_units: step 8's rows per transition")

    rc, out = run(root, sg, "--category", "C", "--top", "3")
    first = out.splitlines()[0] if out else ""
    check(rc == 0 and "6 tested of 8" in first and "raw swap p <= 0.05: 3" in first and "at 1/128: 1" in first,
          f"show_go: counts of the category ({first[:110]})")
    top = [x.split()[1] for x in out.splitlines() if x.startswith("    GO:")]
    check(top == ["spindle", "chloroplast", "nucleus"], f"show_go: top terms by raw p, then p_term, C only ({top})")
    ranks = [x.split()[1] for x in out.splitlines() if x.strip().startswith("rank ")]
    check(ranks == ["1", "4", "5", "6"], f"show_go: keyword terms at their ranks ({ranks}; spindle, cohesin, "
          "kinetochore, centromeric region planted at 1, 4, 5, 6)")
    n_fail = results.count(False)
    print(f"{len(results) - n_fail} checks passed, {n_fail} failed; " + ("ALL PASS" if not n_fail else "FAILURES")
          + f" (files in {root})")
    if not a.keep and not n_fail:
        shutil.rmtree(root, ignore_errors=True)
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
