#!/usr/bin/env python3
"""test_show_evidence.py -- show_evidence.py on small synthetic panel tables and GFF3s with planted answers
(the plan "KNL2 absence tested by profile and synteny; one tree for all kleisins", step "Test, then gate on the
controls").

Planted
  Nepenthes_gracilis KNL2   annotation only: member g105 (612 aa, nearest AT5G02520) on chr39_nondom; two set-aside
                            alignments, one over the member (nearest: other protein), one elsewhere
  Oryza_sativa KNL2         annotation only: member chr4-g313, and nothing aligned anywhere
  Drosera_binata KNL2       absent, no member, no alignment: queries from Nepenthes and Arabidopsis aimed at it
  Fragaria_vesca_T2T KNL2   two kept loci
  Drosera_scorpioides SYN4  a member (g52201, 402 aa, its own family) in a region with a set-aside alignment
                            (chained into a neighbour) and a second annotated gene that is no member; a kept locus
                            elsewhere (g11173)
Checks
  1. a member's length, nearest Arabidopsis locus and position from the GFF3 (transcript id -> gene)
  2. the set-aside alignment over the member is counted, shown first, tagged, with its reason
  3. a member with no alignment anywhere is reported as "miniprot did not reach it" / "aligned none"
  4. the queries aimed at a genome, Arabidopsis and near proteins named
  5. kept loci with their annotated genes
  6. --region: kept loci, set-aside alignments and annotated genes there, members marked with length and family
  7. --lengths: members longest first, with the Arabidopsis length in the header
  8. --genomes keeps only those genomes, in config order; a missing aside.tsv is noted, not fatal
  9. a genome the search did not run on (not searched, detection gate) says so
usage: python3 test_show_evidence.py [--keep DIR]
"""
import argparse
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "show_evidence.py")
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


def gff(root, sp, genes):
    """genes: [(sequence, start, end, gene id, transcript id)]"""
    d = os.path.join(root, "results", sp, "annotation", "final")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, f"{sp}.final.gff3"), "w") as fh:
        fh.write("##gff-version 3\n")
        for c, s, e, g, t in genes:
            fh.write(f"{c}\tsyn\tgene\t{s}\t{e}\t.\t+\t.\tID={g}\n")
            fh.write(f"{c}\tsyn\tmRNA\t{s}\t{e}\t.\t+\t.\tID={t};Parent={g}\n")
            fh.write(f"{c}\tsyn\tCDS\t{s}\t{e}\t.\t+\t0\tID={t}.cds;Parent={t}\n")


def build(root, with_aside=True):
    os.makedirs(os.path.join(root, "config"), exist_ok=True)
    with open(os.path.join(root, "config", "gene_scan.csv"), "w") as fh:
        fh.write("species_id,transition,role,centromere,of_regex,gs_regex,gs_ploidy\n")
        for sp, cen in (("Juncus_effusus", "monocentric"), ("Oryza_sativa", "monocentric"),
                        ("Fragaria_vesca_T2T", "monocentric"),
                        ("Nepenthes_gracilis", "monocentric"), ("Drosera_binata", "monocentric"),
                        ("Drosera_scorpioides", "holocentric")):
            fh.write(f"{sp},T7,x,{cen},,,\n")
    P = os.path.join(root, "results", "comparative", "gene_scan", "analysis", "panel")
    write(os.path.join(P, "calls.tsv"),
          ["species", "unit", "complex", "call", "call_whole_reference", "copies_input", "copies_all",
           "copies_baseline", "extra_copies", "n_members", "members", "note"],
          [["Juncus_effusus", "KNL2", "CENH3 loading", "not searched", "not searched", 0, 0, 1, 0, 0, "", ""],
           ["Oryza_sativa", "KNL2", "CENH3 loading", "intact", "intact", 0, 0, 1, 0, 1, "chr4-g313",
            "annotation only (1.00 of Oryza_sativa|chr4-g313)"],
           ["Fragaria_vesca_T2T", "KNL2", "CENH3 loading", "intact", "intact", 2, 2, 1, 1, 2, "chr6-g661,chr6-g3488", ""],
           ["Nepenthes_gracilis", "KNL2", "CENH3 loading", "intact", "intact", 0, 0, 1, 0, 1, "chr39_nondom-g105",
            "annotation only (1.00 of Nepenthes_gracilis|chr39_nondom-g105)"],
           ["Drosera_binata", "KNL2", "CENH3 loading", "absent", "absent", 0, 0, 1, 0, 0, "", ""],
           ["Drosera_scorpioides", "SYN4", "cohesin", "intact", "intact", 1, 4, 1, 0, 2, "g11173_rnasupp,g52201_rnasupp",
            ""]])
    write(os.path.join(P, "loci.tsv"),
          ["species", "unit", "status", "coverage", "contig", "start", "end", "in_orthofinder_input", "annotated_genes"],
          [["Fragaria_vesca_T2T", "KNL2", "intact", "0.97", "chr6", 8650000, 8654000, "True", "chr6-g661(KNL2)"],
           ["Fragaria_vesca_T2T", "KNL2", "intact", "0.95", "chr6", 19130000, 19134000, "True", "chr6-g3488(KNL2)"],
           ["Drosera_scorpioides", "SYN4", "intact", "0.99", "chr1_hap1", 465310000, 465316000, "True",
            "g11173_rnasupp(SYN4)"]])
    write(os.path.join(P, "members.tsv"),
          ["species", "gene", "unit", "round", "best_hit", "bitscore", "length", "family"],
          [["Oryza_sativa", "chr4-g313", "KNL2", 1, "AT|AT5G02520", 210, 590, "OG0000001"],
           ["Fragaria_vesca_T2T", "chr6-g661", "KNL2", 1, "AT|AT5G02520", 300, 601, "OG0000001"],
           ["Fragaria_vesca_T2T", "chr6-g3488", "KNL2", 1, "AT|AT1G58210", 150, 288, "OG0000002"],
           ["Nepenthes_gracilis", "chr39_nondom-g105", "KNL2", 2, "Fragaria_vesca_T2T|chr6-g661", 250, 612,
            "OG0000001"],
           ["Drosera_scorpioides", "g11173_rnasupp", "SYN4", 1, "AT|AT5G16270", 600, 811, "OG0001639"],
           ["Drosera_scorpioides", "g52201_rnasupp", "SYN4", 2, "Drosera_binata|g12239_rnasupp", 180, 402,
            "OG0014585"]])
    write(os.path.join(P, "queries.tsv"),
          ["query", "kind", "name", "role", "species", "gene", "length", "targets"],
          [["q00001", "gene", "KNL2", "arabidopsis", "Arabidopsis_thaliana", "AT5G02520", 598,
            "Oryza_sativa,Fragaria_vesca_T2T,Nepenthes_gracilis,Drosera_binata"],
           ["q00002", "gene", "KNL2", "arabidopsis", "Arabidopsis_thaliana", "AT1G58210", 281,
            "Oryza_sativa,Fragaria_vesca_T2T,Nepenthes_gracilis,Drosera_binata"],
           ["q00003", "gene", "KNL2", "near", "Nepenthes_gracilis", "chr39_nondom-g105", 612, "Drosera_binata"],
           ["q00004", "gene", "KNL2", "near", "Fragaria_vesca_T2T", "chr6-g661", 601, "Nepenthes_gracilis"],
           ["q00005", "gene", "SYN4", "arabidopsis", "Arabidopsis_thaliana", "AT5G16270", 693, "Drosera_scorpioides"],
           ["q00006", "control", "OG0099999", "near", "Oryza_sativa", "chr1-g1", 300, "Drosera_binata"]])
    if with_aside:
        write(os.path.join(P, "aside.tsv"),
              ["species", "unit", "query", "file", "contig", "start", "end", "coverage", "frameshifts", "stops",
               "nearest_outside_genome", "nearest_is"],
              [["Nepenthes_gracilis", "KNL2", "Fragaria_vesca_T2T|chr6-g661", "chr", "chr39_nondom", 1050000, 1056000,
                "0.41", 2, 1, "Morus_alba|chr4-g10", "other protein"],
               ["Nepenthes_gracilis", "KNL2", "Arabidopsis_thaliana|AT5G02520", "chr", "chr7_dom", 500000, 502000,
                "0.12", 0, 0, "none (no hit, or a translation under 30 aa)", ""],
               ["Drosera_scorpioides", "SYN4", "Arabidopsis_thaliana|AT5G16270", "chr", "chr2_hap1", 127118000,
                127140000, "0.62", 1, 0, "Drosera_paradoxa|g99_rnasupp", "panel gene SCC3"]])
    gff(root, "Nepenthes_gracilis", [("chr39_nondom", 1040000, 1060000, "chr39_nondom-g105", "chr39_nondom-g105.t1"),
                                     ("chr7_dom", 400000, 410000, "chr7_dom-g20", "chr7_dom-g20.t1")])
    gff(root, "Oryza_sativa", [("chr4", 12340000, 12350000, "chr4-g313", "chr4-g313.t1")])
    gff(root, "Drosera_scorpioides", [("chr2_hap1", 127100000, 127125000, "g52201_rnasupp", "g52201_rnasupp.t1"),
                                      ("chr2_hap1", 127130000, 127150000, "g52202_rnasupp", "g52202_rnasupp.t1"),
                                      ("chr1_hap1", 465310000, 465316000, "g11173_rnasupp", "g11173_rnasupp.t1")])


def run(root, *args):
    p = subprocess.run([sys.executable, SCRIPT] + list(args), cwd=root, capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def block(out, sp):
    """the lines of one genome's block"""
    lines, keep = [], False
    for x in out.splitlines():
        if x.startswith("  ") and not x.startswith("   ") and x.split()[0] in (
                "Juncus_effusus", "Oryza_sativa", "Fragaria_vesca_T2T", "Nepenthes_gracilis", "Drosera_binata", "Drosera_scorpioides"):
            keep = x.split()[0] == sp
        elif x.startswith("=="):
            keep = False
        if keep:
            lines.append(x)
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--keep", default="")
    a = ap.parse_args()
    root = a.keep or tempfile.mkdtemp(prefix="test_show_evidence_")
    os.makedirs(root, exist_ok=True)
    build(root)
    rc, out = run(root, "--unit", "KNL2")
    nep, ory, bin_, fra, jun = (block(out, s) for s in ("Nepenthes_gracilis", "Oryza_sativa", "Drosera_binata",
                                                          "Fragaria_vesca_T2T", "Juncus_effusus"))
    check(rc == 0 and "chr39_nondom-g105 612 aa, nearest Fragaria_vesca_T2T|chr6-g661 (round 2) at "
          "chr39_nondom:1.04-1.06 Mb" in nep,
          "member length, nearest protein and position from the GFF3")
    lines = [x for x in nep.splitlines() if x.startswith("      ")]
    check("over a member's gene: 1" in nep and lines and "[over a member]" in lines[0] and "other protein" in lines[0]
          and "cover 0.41" in lines[0], "the alignment over the member counted, shown first, tagged, with its reason")
    check("miniprot did not reach it" not in nep and "set aside: none" in ory and "aligned none of the queries" in ory,
          "a member with nothing aligned anywhere is reported so")
    check("Arabidopsis AT5G02520 (598 aa)" in bin_ and "Nepenthes_gracilis|chr39_nondom-g105 (612 aa)" in bin_
          and "OG0099999" not in bin_ and "members: none" in bin_,
          "the queries aimed at a genome (no control-family queries), and no members")
    check("kept: chr6:8.65Mb intact (cover 0.97, chr6-g661(KNL2))" in fra and "chr6:19.13Mb" in fra,
          "kept loci with their annotated genes")
    check("did not run here" in jun and "aligned none" not in jun, "a genome the search did not run on says so")
    rc2, out2 = run(root, "--unit", "SYN4", "--genomes", "Drosera_scorpioides",
                    "--region", "Drosera_scorpioides:chr2_hap1:127000000-127300000", "--lengths")
    reg = out2.split("== SYN4 in Drosera_scorpioides", 1)[-1]
    check(rc2 == 0 and "kept loci: none" in reg and "set aside here: 1" in reg and "panel gene SCC3" in reg
          and "g52201_rnasupp  127.100-127.125 Mb  member of SYN4: g52201_rnasupp, 402 aa" in reg
          and "family OG0014585" in reg and "g52202_rnasupp  127.130-127.150 Mb" in reg
          and "g52202_rnasupp  127.130-127.150 Mb  member" not in reg,
          "--region: set-aside alignment and annotated genes there, members marked")
    ln = [x for x in out2.splitlines() if x.startswith("  Drosera_scorpioides") and "g11173_rnasupp 811" in x]
    check("member lengths (aa)" in out2 and "AT5G16270 693 aa" in out2 and ln
          and ln[0].index("g11173_rnasupp 811") < ln[0].index("g52201_rnasupp 402"),
          "--lengths: members longest first, Arabidopsis length in the header")
    gen = [x.split()[0] for x in out2.splitlines() if x.startswith("  ") and not x.startswith("   ")
           and x.split()[0].count("_") >= 1 and "call" in x]
    os.remove(os.path.join(root, "results", "comparative", "gene_scan", "analysis", "panel", "aside.tsv"))
    rc3, out3 = run(root, "--unit", "KNL2", "--genomes", "Drosera_binata,Oryza_sativa")
    gen3 = [x.split()[0] for x in out3.splitlines() if x.startswith("  ") and not x.startswith("   ") and "call" in x]
    check(gen == ["Drosera_scorpioides"] and rc3 == 0 and gen3 == ["Oryza_sativa", "Drosera_binata"]
          and "aside.tsv missing" in out3 and "set aside: unknown" in out3 and "aligned none" not in out3,
          f"--genomes keeps only those, in config order ({gen3}); a missing aside.tsv is noted")
    n_fail = results.count(False)
    print(f"{len(results) - n_fail} checks passed, {n_fail} failed; " + ("ALL PASS" if not n_fail else "FAILURES")
          + f" (files in {root})")
    if n_fail:
        print(out)
        print(out2)
    if not a.keep and not n_fail:
        shutil.rmtree(root, ignore_errors=True)
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
