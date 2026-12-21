#!/usr/bin/env python3
"""test_scan_syn4_slots.py -- scan_syn4_slots.py on synthetic Droseraceae genomes with planted copies (plan step
"Test each script on planted events").

A small repository is written to a temporary directory with the scan's real config/gene_scan.csv and declared tree:
seven genomes of 600 single-copy gene families in one ancestral order on 3 chromosomes (local swaps of neighbouring
genes in each genome), GFF3, OrthoFinder's Orthogroups.tsv, the panel's tables (loci, calls, members, genomes),
scan_copies.py's copies.tsv and unit_copies.tsv, and an A/B block table. The two SYN4 places of the reference: slot 1
between families 100 and 101 (chromosome 1), slot 2 between 300 and 301 (chromosome 2).

Planted (genome: what the panel found -> expected)
  D. binata (reference)   a copy at each slot
  D. regia                slot 1 copy; slot 2 a remnant (not annotated)   -> slot 1 copy, slot 2 remnant
  D. paradoxa             slot 2 copy in an inverted stretch (rho < 0); slot 1 empty; a copy on chr2_hap2, off
                          OrthoFinder's sequences                          -> slot 2; slot 1 empty; hap2 not placed
  D. scorpioides          slot 2 copy; 400 N where slot 1's copy was      -> slot 1 empty (gap), slot 2 copy
  D. capensis             a doubled gene set: two homeologous chromosomes each with both copies (4 copies)
                                                                           -> two blocks per slot, all copies placed
  Dionaea                 two subgenomes, each with the slot 1 copy only  -> both copies in slot 1; slot 2 empty
  Nepenthes               slot 1 copy; families 250-350 each on a small contig of its own (an assembly in
                          pieces there)                                    -> slot 2 no block
So the holocentric genomes keep different copies (regia slot 1; paradoxa and scorpioides slot 2).
A/B: slot 1's chromosomes labelled A and slot 2's B for binata, regia and paradoxa; Dionaea not in the file. Again
from a table with one row per gene (DR02_propagated_blocks.csv's layout), one gene in seven carrying the other label.
Background: 5 families planted with a holo decrease at exactly T6 and T7 plus SYN4's own family, 2 more at T3, T6
and T7, and 300 others with decreases elsewhere only -> 8 at all of T6 and T7, 6 at exactly those.
usage: python3 test_scan_syn4_slots.py [--seed N] [--keep DIR]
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
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
SCRIPT = os.path.join(HERE, "scan_syn4_slots.py")
N_FAM, PER_CHR = 600, 200
S1, S2 = 100, 300              # a copy sits after family S1 (slot 1) and after family S2 (slot 2)
GEN = ["Nepenthes_gracilis", "Dionaea_muscipula", "Drosera_regia", "Drosera_capensis", "Drosera_binata",
       "Drosera_paradoxa", "Drosera_scorpioides"]
BASE = {"Drosera_capensis": 2, "Drosera_regia": 2}
TRANS = ["T2", "T3", "T4", "T5", "T6", "T7", "T8"]


def write_tsv(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def chrom_items(rng, c, copy_at=(), remnant_at=(), gap_at=(), drop=(), invert=None):
    """families of ancestral chromosome c in order, with local swaps; SYN4 items after the given families"""
    fams = [f for f in range(c * PER_CHR, (c + 1) * PER_CHR) if f not in drop]
    for _ in range(12):
        i = rng.randrange(len(fams) - 1)
        if {fams[i], fams[i + 1]} & {S1, S1 + 1, S2, S2 + 1}:
            continue
        fams[i], fams[i + 1] = fams[i + 1], fams[i]
    items = []
    for f in fams:
        items.append(("fam", f))
        if f in copy_at:
            items.append(("syn4", "intact"))
        if f in remnant_at:
            items.append(("syn4", "remnant"))
        if f in gap_at:
            items.append(("gap", 400))
    if invert:
        lo = next(i for i, x in enumerate(items) if x == ("fam", invert[0]))
        hi = next(i for i, x in enumerate(items) if x == ("fam", invert[1]))
        items[lo:hi + 1] = items[lo:hi + 1][::-1]
    return items


def build(root, rng):
    for d in ("config", "results/comparative/gene_scan/analysis/panel", "results/comparative/gene_scan/analysis/copies",
              "results/comparative/gene_scan/orthofinder/Results_scan/Orthogroups"):
        os.makedirs(os.path.join(root, d), exist_ok=True)
    for fn in ("gene_scan.csv", "gene_scan_species_tree.txt"):
        shutil.copy(os.path.join(REPO, "config", fn), os.path.join(root, "config", fn))
    with open(os.path.join(root, "config", "gene_scan_analysis.yaml"), "w") as fh:
        fh.write("orthofinder: results/comparative/gene_scan/orthofinder/Results_scan\nroles: config/gene_scan.csv\n"
                 "species_tree: config/gene_scan_species_tree.txt\nout: results/comparative/gene_scan/analysis\n"
                 "candidate_tier: {min_holo_losses: 3, max_mono_losses: 1}\n")
    plan = {}
    plan["Drosera_binata"] = [("chr1_hap1", chrom_items(rng, 0, copy_at={S1})),
                              ("chr2_hap1", chrom_items(rng, 1, copy_at={S2})), ("chr3_hap1", chrom_items(rng, 2))]
    plan["Drosera_regia"] = [("chr1_collapsed", chrom_items(rng, 0, copy_at={S1})),
                             ("chr2_collapsed", chrom_items(rng, 1, remnant_at={S2})),
                             ("chr3_collapsed", chrom_items(rng, 2))]
    plan["Drosera_paradoxa"] = [("chr1_hap1", chrom_items(rng, 0)),
                                ("chr2_hap1", chrom_items(rng, 1, copy_at={S2}, invert=(S2 - 20, S2 + 20))),
                                ("chr3_hap1", chrom_items(rng, 2))]
    plan["Drosera_scorpioides"] = [("chr1_hap1", chrom_items(rng, 0, gap_at={S1})),
                                   ("chr2_hap1", chrom_items(rng, 1, copy_at={S2})), ("chr3_hap1", chrom_items(rng, 2))]
    plan["Drosera_capensis"] = [(f"chr{c + 1}{h}_collapsed", chrom_items(rng, c, copy_at={S1, S2} if c < 2 else ()))
                                for c in range(3) for h in "ab"]
    plan["Dionaea_muscipula"] = [(f"chr{c + 1}_sg{h}", chrom_items(rng, c, copy_at={S1} if c == 0 else ()))
                                 for c in range(3) for h in "12"]
    plan["Nepenthes_gracilis"] = [("chr1", chrom_items(rng, 0, copy_at={S1})),
                                  ("chr2", chrom_items(rng, 1, drop=set(range(S2 - 50, S2 + 51)))),
                                  ("chr3", chrom_items(rng, 2))]
    plan["Nepenthes_gracilis"] += [(f"ctg{f}", [("fam", f)]) for f in range(S2 - 50, S2 + 51)]
    ogs = {sp: {} for sp in GEN}
    loci, members = [], []
    for sp in GEN:
        gff, fa, n = ["##gff-version 3"], [], 0
        for name, items in plan[sp]:
            parts, pos = [], 0
            for kind, x in items:
                filler = "".join(rng.choices("ACGT", k=rng.randint(500, 1500)))
                parts.append(filler)
                pos += len(filler)
                if kind == "gap":
                    parts.append("N" * x)
                    pos += x
                    continue
                seg = "".join(rng.choices("ACGT", k=600))
                parts.append(seg)
                start, end = pos + 1, pos + 600
                pos += 600
                if kind == "syn4" and x == "remnant":
                    loci.append([sp, "SYN4", "remnant", name, start, end, "True", ""])
                    continue
                n += 1
                gid = f"{sp[:3]}{sp.split('_')[1][:3]}{n:05d}"
                gff += [f"{name}\tsim\tgene\t{start}\t{end}\t.\t+\t.\tID={gid}",
                        f"{name}\tsim\tmRNA\t{start}\t{end}\t.\t+\t.\tID={gid}.t1;Parent={gid}"]
                og = f"OG{x:07d}" if kind == "fam" else "OG_SYN4"
                ogs[sp].setdefault(og, []).append(f"{gid}.t1")
                if kind == "syn4":
                    loci.append([sp, "SYN4", "intact", name, start, end, "True", f"{gid}(SYN4)"])
                    members.append([sp, f"{gid}.t1", "SYN4", 1, "AT|AT5G16270", 500, 1100, "OG_SYN4"])
            parts.append("".join(rng.choices("ACGT", k=3000)))
            fa.append((name, "".join(parts)))
        if sp == "Drosera_paradoxa":                     # a copy on the second haplotype, off OrthoFinder's input
            fa.append(("chr2_hap2", "".join(rng.choices("ACGT", k=4000)) + "".join(rng.choices("ACGT", k=600))
                       + "".join(rng.choices("ACGT", k=4000))))
            loci.append([sp, "SYN4", "intact", "chr2_hap2", 4001, 4600, "False", ""])
        d = os.path.join(root, "results", sp, "assembly_final")
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, f"{sp}_chr.fa"), "w") as fh:
            for nm, s in fa:
                fh.write(f">{nm}\n" + "\n".join(s[k:k + 80] for k in range(0, len(s), 80)) + "\n")
        a = os.path.join(root, "results", sp, "annotation", "final")
        os.makedirs(a, exist_ok=True)
        with open(os.path.join(a, f"{sp}.final.gff3"), "w") as fh:
            fh.write("\n".join(gff) + "\n")
    all_ogs = sorted({og for sp in GEN for og in ogs[sp]})
    with open(os.path.join(root, "results/comparative/gene_scan/orthofinder/Results_scan/Orthogroups/"
                                 "Orthogroups.tsv"), "w") as fh:
        fh.write("Orthogroup\t" + "\t".join(GEN) + "\n")
        for og in all_ogs:
            fh.write(og + "\t" + "\t".join(", ".join(ogs[sp].get(og, [])) for sp in GEN) + "\n")
    P = os.path.join(root, "results/comparative/gene_scan/analysis/panel")
    write_tsv(os.path.join(P, "genomes.tsv"), ["species", "chr_fa", "extra_fa", "n_queries", "chr_bytes",
                                               "extra_bytes", "of_regex"],
              [[sp, f"results/{sp}/assembly_final/{sp}_chr.fa", "", 1, 1, 0, "^.+$"] for sp in GEN])
    write_tsv(os.path.join(P, "calls.tsv"), ["species", "unit", "complex", "call", "call_whole_reference",
                                             "copies_input", "copies_all", "copies_baseline", "extra_copies",
                                             "n_members", "members", "note"],
              [[sp, "SYN4", "cohesin", "intact", "intact", 1, 1, BASE.get(sp, 1), 0, 1, "", ""] for sp in GEN])
    lh = ["species", "unit", "status", "evidence", "measured_on", "coverage", "missing", "status_whole_reference",
          "coverage_whole_reference", "genome_status", "genome_clean", "junction_frameshifts", "annotation_status",
          "annotation_coverage", "identity", "reference", "file", "contig", "start", "end", "strand",
          "in_orthofinder_input", "annotated_genes", "n_alignments", "n_chained"]
    write_tsv(os.path.join(P, "loci.tsv"), lh,
              [[sp, u, st, "genome", "core", "0.98" if st == "intact" else "0.2", "", st, "0.98", st, "True", 0, "",
                "", "0.9", "x|y", "chr" if inp == "True" else "extra", c, s, e, "+", inp, ann, 1, 0]
               for sp, u, st, c, s, e, inp, ann in loci])
    write_tsv(os.path.join(P, "members.tsv"), ["species", "gene", "unit", "round", "best_hit", "bitscore", "length",
                                               "family"], members)
    # background tables
    C = os.path.join(root, "results/comparative/gene_scan/analysis/copies")
    rows = []
    shape_fams = [f"OGB{i:05d}" for i in range(5)] + ["OG_SYN4"]
    plus_fams = [f"OGP{i:05d}" for i in range(2)]
    other = [f"OGR{i:05d}" for i in range(300)]
    for f in shape_fams + plus_fams + other:
        for t in TRANS:
            if f in shape_fams:
                ev = "holo_decrease" if t in ("T6", "T7") else "kept"
            elif f in plus_fams:
                ev = "holo_decrease" if t in ("T3", "T6", "T7") else "kept"
            else:
                ev = "holo_decrease" if t not in ("T6", "T7") and rng.random() < 0.05 else (
                    "sister_gain" if rng.random() < 0.05 else "kept")
            rows.append([f, t, "-1.0" if "holo_decrease" in ev else "0.0", "0.0", "0.0", ev])
    write_tsv(os.path.join(C, "copies.tsv"), ["family", "transition", "holo_log2", "sister_log2", "outgroup_log2",
                                              "event"], rows)
    write_tsv(os.path.join(C, "unit_copies.tsv"), ["unit", "complex", "transition", "holo_copies", "sister_copies",
                                                   "outgroup_copies", "holo_log2", "sister_log2", "outgroup_log2",
                                                   "event"],
              [["SYN4", "cohesin", t, "", "", "", "", "", "", "holo_decrease" if t in ("T6", "T7") else "kept"]
               for t in TRANS])
    # A/B blocks: chromosome 1 A, chromosome 2 B, for three genomes named by their epithet
    ab = os.path.join(root, "DR02_propagated_blocks.csv")
    with open(ab, "w") as fh:
        fh.write("genome,chr,start,end,label,block_id\n")
        for sp, (c1, c2) in (("binata", ("chr1_hap1", "chr2_hap1")), ("regia", ("chr1_collapsed", "chr2_collapsed")),
                             ("paradoxa", ("chr1_hap1", "chr2_hap1"))):
            fh.write(f"{sp},{c1},1,99999999,A,{sp}_1\n{sp},{c2},1,99999999,B,{sp}_2\n")
    return ab


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--keep")
    a = ap.parse_args()
    root = a.keep or tempfile.mkdtemp(prefix="scan_syn4_slots_test_")
    if a.keep:
        shutil.rmtree(root, ignore_errors=True)
        os.makedirs(root)
    rng = random.Random(a.seed)
    ab = build(root, rng)
    fails = []

    def check(ok, msg):
        print(("PASS  " if ok else "FAIL  ") + msg, flush=True)
        if not ok:
            fails.append(msg)

    p = subprocess.run([sys.executable, SCRIPT, "--config", "config/gene_scan_analysis.yaml", "--ab-blocks", ab],
                       cwd=root, capture_output=True, text=True)
    print("\n".join("      " + x for x in p.stdout.splitlines()))
    if p.returncode != 0:
        print(p.stderr[-3000:])
        sys.exit(f"FAIL: scan_syn4_slots.py exited {p.returncode}")
    O = os.path.join(root, "results/comparative/gene_scan/analysis/syn4_slots")
    S = list(csv.DictReader(open(os.path.join(O, "slots.tsv")), delimiter="\t"))
    L = list(csv.DictReader(open(os.path.join(O, "loci.tsv")), delimiter="\t"))

    def holds(sp, slot):
        return sorted(r["holds"] for r in S if r["species"] == sp and r["slot"] == slot)

    check(holds("Drosera_regia", "slot 1") == ["copy"] and holds("Drosera_regia", "slot 2") == ["remnant"],
          f"regia: slot 1 copy, slot 2 remnant ({holds('Drosera_regia', 'slot 1')}, {holds('Drosera_regia', 'slot 2')})")
    check(holds("Drosera_paradoxa", "slot 1") == ["empty"] and holds("Drosera_paradoxa", "slot 2") == ["copy"],
          f"paradoxa: slot 1 empty, slot 2 copy ({holds('Drosera_paradoxa', 'slot 1')}, "
          f"{holds('Drosera_paradoxa', 'slot 2')})")
    inv = [float(r["rho"]) for r in S if r["species"] == "Drosera_paradoxa" and r["slot"] == "slot 2"]
    check(inv and inv[0] < 0, f"paradoxa: the inverted stretch reads rho < 0 ({inv})")
    sc1 = [r for r in S if r["species"] == "Drosera_scorpioides" and r["slot"] == "slot 1"]
    check(len(sc1) == 1 and sc1[0]["holds"].startswith("empty") and "gap" in sc1[0]["flags"],
          f"scorpioides: slot 1 empty with a gap ({[(r['holds'], r['flags']) for r in sc1]})")
    check(holds("Drosera_scorpioides", "slot 2") == ["copy"], "scorpioides: slot 2 copy")
    check(holds("Drosera_capensis", "slot 1") == ["copy", "copy"] and holds("Drosera_capensis", "slot 2") ==
          ["copy", "copy"], f"capensis: two blocks per slot, each with a copy ({holds('Drosera_capensis', 'slot 1')}, "
          f"{holds('Drosera_capensis', 'slot 2')})")
    check(holds("Dionaea_muscipula", "slot 1") == ["copy", "copy"] and holds("Dionaea_muscipula", "slot 2") ==
          ["empty", "empty"], f"Dionaea: both subgenomes' slot 1 hold a copy, slot 2 empty "
          f"({holds('Dionaea_muscipula', 'slot 1')}, {holds('Dionaea_muscipula', 'slot 2')})")
    check(holds("Nepenthes_gracilis", "slot 1") == ["copy"] and holds("Nepenthes_gracilis", "slot 2") == ["no block"],
          f"Nepenthes: slot 1 copy, slot 2 no block ({holds('Nepenthes_gracilis', 'slot 2')})")

    def slot_of_loci(sp):
        return sorted(r["slot"] for r in L if r["species"] == sp and r["status"] == "intact")
    check(slot_of_loci("Drosera_capensis") == ["slot 1"] * 2 + ["slot 2"] * 2, "capensis: 4 copies, 2 in each slot")
    check(slot_of_loci("Dionaea_muscipula") == ["slot 1", "slot 1"], "Dionaea: both copies in slot 1")
    par = {r["contig"]: r["slot"] for r in L if r["species"] == "Drosera_paradoxa"}
    check(par.get("chr2_hap1") == "slot 2" and par.get("chr2_hap2", "").startswith("not placed"),
          f"paradoxa: the hap1 copy in slot 2, the hap2 copy not placed ({par})")
    summ = open(os.path.join(O, "summary.txt")).read()
    check("-> different copies" in summ, "holocentric genomes read as keeping different copies")
    lab = {(r["species"], r["contig"]): (r["ab_label"], r["ab_match"]) for r in L}
    check(lab.get(("Drosera_binata", "chr1_hap1"), ("",))[0] == "A" and
          lab.get(("Drosera_binata", "chr2_hap1"), ("",))[0] == "B", "A/B: binata's slot 1 copy A, slot 2 copy B")
    check(lab.get(("Drosera_regia", "chr1_collapsed"), ("",))[0] == "A" and
          lab.get(("Drosera_paradoxa", "chr2_hap1"), ("",))[0] == "B", "A/B: regia's copy A, paradoxa's copy B")
    check(lab.get(("Dionaea_muscipula", "chr1_sg1"), ("", ""))[1] == "genome not in the A/B file",
          "A/B: a genome the file does not name is reported")
    check("a holo decrease at all of them: 8" in summ and "at exactly those and no other: 6" in summ,
          "background: 8 families at all of T6 and T7, 6 at exactly those")
    check("SYN4's family OG_SYN4: holo decreases at T6, T7 (the shape)" in summ, "background: SYN4's own family marked")

    # A/B from a table with one row per gene and a single position (DR02_propagated_blocks.csv's layout):
    # chromosome 1 genes A and chromosome 2 genes B, one gene in seven carrying the other label
    pt = os.path.join(root, "DR02_genes.csv")
    with open(pt, "w") as fh:
        fh.write("genome,gene,chr,mb,region,label,mid\n")
        for sp, (c1, c2) in (("Drosera_binata", ("chr1_hap1", "chr2_hap1")),
                             ("Drosera_regia", ("chr1_collapsed", "chr2_collapsed")),
                             ("Drosera_paradoxa", ("chr1_hap1", "chr2_hap1"))):
            for c, lab0 in ((c1, "A"), (c2, "B")):
                for k in range(0, 40000000, 100000):
                    lab1 = lab0 if (k // 100000) % 7 else ("B" if lab0 == "A" else "A")
                    fh.write(f"{sp},both_agree_g{k}_{c}.t1,{c},{k / 1e6:.6f},{c}_dom,{lab1},{k}\n")
    p2 = subprocess.run([sys.executable, SCRIPT, "--config", "config/gene_scan_analysis.yaml", "--ab-blocks", pt],
                        cwd=root, capture_output=True, text=True)
    L2 = list(csv.DictReader(open(os.path.join(O, "loci.tsv")), delimiter="\t")) if p2.returncode == 0 else []
    lab2 = {(r["species"], r["contig"]): (r["ab_label"], r["ab_match"]) for r in L2}
    b1 = lab2.get(("Drosera_binata", "chr1_hap1"), ("", ""))
    ok2 = (b1[0] == "A" and lab2.get(("Drosera_binata", "chr2_hap1"), ("",))[0] == "B"
           and lab2.get(("Drosera_regia", "chr1_collapsed"), ("",))[0] == "A"
           and lab2.get(("Drosera_paradoxa", "chr2_hap1"), ("",))[0] == "B"
           and "labelled genes within 300 kb" in b1[1] and "A " in b1[1])
    check(ok2, "A/B from a table of genes (DR02's layout): the majority label of the genes within 300 kb, with counts"
          + ("" if ok2 else f" (exit {p2.returncode}; binata chr1_hap1 {b1}; {p2.stderr[-300:]})"))
    print(f"synthetic repository in {root}" + ("" if a.keep else " (temporary)"))
    if not a.keep:
        shutil.rmtree(root, ignore_errors=True)
    if fails:
        print(f"{len(fails)} FAILED")
        sys.exit(1)
    print("ALL PASS")


if __name__ == "__main__":
    main()
