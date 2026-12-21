#!/usr/bin/env python3
"""test_scan_synteny.py -- scan_synteny.py (plan step 6, for the panel's absences and remnants) on synthetic genomes
with planted cases (plan step "Test each script on planted events").

A small repository is written to a temporary directory with the scan's real config/gene_scan.csv, declared tree and
panel; six genomes (Chamaelirium, Chionographis, Oryza; Cuscuta campestris, C. epithymum, Ipomoea cairica) of 1500
single-copy gene families in one ancestral order on 3 chromosomes, each genome with local swaps of neighbouring genes;
GFF3 and OrthoFinder tables (families = orthogroups); and the panel's tables as scan_panel.py call writes them
(calls, loci, members, queries, genomes, at_all.faa, controls_check). Proteins are random sequences with background
amino-acid frequencies; each species' copy differs from the family's ancestor at 10% of sites; genes are written as
codons with one GT..AG intron, 2-6 kb apart. Panel genes sit between two families.

Planted (holo genome; panel call; expected verdict)
  Chionographis CENH3     absent   gene in its slot: an intact copy, not annotated, with an H3 gene 4 kb away in the
                                   same slot (the CENH3 fold is 25% from H3's, so the CENH3 queries reach it; its
                                   translation is nearer to the Arabidopsis H3, so it is set aside, and so is the H3
                                   gene's own annotated protein)
  Chionographis KNL2      absent   slot empty: the gene deleted, its neighbours in place; the slot comes from
                                   Chamaelirium's remnant of KNL2 (its C-terminal 30%, not annotated: the sister's
                                   remnant is a source, nearer than Oryza's intact copy)
  Chamaelirium KNL2       remnant  fragment in its slot: that remnant, found from Oryza
  Chionographis Borealin  remnant  fragment in its slot: the C-terminal 30% only, not annotated
  Chionographis MPS1      absent   gap or sequence end: 300 N where the gene was
  C. epithymum MPS1       absent   slot empty: the gene's block inverted relative to C. campestris
  C. epithymum Survivin   absent   no syntenic block: the 40 genes around the gene each on a small contig of its own
                                   (an assembly in pieces there)
  C. epithymum KNL2       absent   slot empty: found from a distant ring (Oryza intact, Chamaelirium's remnant)
  C. epithymum NNF1       absent   not tested: no genome has NNF1 (no source)
  slots.json: every slot's block; the Chionographis MPS1 slot's 300 N counted (gap_runs, gap_bp)
  C. campestris MPS1      intact   listed with --cases (any call) and --sources Ipomoea_cairica: gene in its slot,
                                   only Ipomoea as source, its annotated gene among the slot's genes
  Chamaelirium Borealin   intact   annotation only: annotated (a member) but no locus in loci.tsv; Chionographis
                                   Borealin must still take its slot from it, the sister (added 2026-12-21, after
                                   Nepenthes' annotated KNL2 had no panel locus and the Droseraceae took Fragaria)
Sources: Chamaelirium's CENH3 copy is not annotated (no member), so its source protein comes from the panel's alignment
there (hits/<sp>.chr.gff); C. campestris' MPS1 is annotated, its member protein is used. Oryza is a second, more
distant source for the T2 cases.
Also: the figure is drawn and --draw-only redraws it from blocks.json, the inverted block reads rho < 0, every case
is in cases.tsv; --out-dir with --cases writes a second run apart and leaves the first one's cases.tsv as it was.
usage: python3 test_scan_synteny.py [--miniprot PATH] [--diamond PATH] [--seed N] [--keep DIR]
Prints one line per check and "ALL PASS" (exit 0), or the failures (exit 1). Takes about a minute.
"""
import argparse
import csv
import json
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
SCRIPT = os.path.join(HERE, "scan_synteny.py")
sys.path.insert(0, HERE)
from test_scan_genome_check import CODONS  # noqa: E402
from test_scan_panel import mutate  # noqa: E402

BG = dict(A=7.8, R=5.1, N=4.5, D=5.4, C=1.9, Q=4.3, E=6.3, G=7.4, H=2.6, I=6.8, L=9.9, K=5.8, M=2.5, F=4.7, P=3.9,
          S=6.8, T=5.4, W=1.3, Y=3.2, V=7.3)
GEN = ["Chamaelirium_luteum", "Chionographis_japonica", "Oryza_sativa", "Ipomoea_cairica", "Cuscuta_campestris",
       "Cuscuta_epithymum"]
N_FAM, N_CHR = 1500, 3
# panel genes: unit, Arabidopsis locus, position (between family k-1 and k)
PG = [("CENH3", "AT1G01370", 150), ("KNL2", "AT5G02520", 400), ("Borealin", "AT4G39630", 650),
      ("MPS1", "AT1G77720", 900), ("NNF1", "AT4G19350", 1150), ("Survivin-like", "AT3G02400", 1300)]
H3_AGI = "AT5G65360"                    # an Arabidopsis H3, not on the panel


def rnd_prot(rng, n):
    return "M" + "".join(rng.choices(list(BG), list(BG.values()), k=n - 1))


def fast_dna(rng, n):
    return "".join(rng.choices("AATTGCAT", k=n))       # AT-rich, like plant genomes


def gene_dna(rng, prot):
    cds = "".join(rng.choice(CODONS[a]) for a in prot) + "TAA"
    k = rng.randrange(60, len(cds) - 60)
    return cds[:k] + "GTAAGT" + fast_dna(rng, rng.randint(100, 400)) + "TTTTTGCAG" + cds[k:]


def revcomp(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def write_tsv(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def build(root, rng, mp):
    for d in ("config", "results/comparative/gene_scan/analysis/panel/queries",
              "results/comparative/gene_scan/analysis/panel/hits",
              "results/comparative/gene_scan/orthofinder/Results_scan/Orthogroups",
              "results/comparative/gene_scan/orthofinder_input"):
        os.makedirs(os.path.join(root, d), exist_ok=True)
    for fn in ("gene_scan.csv", "gene_scan_species_tree.txt", "gene_scan_panel.csv"):
        shutil.copy(os.path.join(REPO, "config", fn), os.path.join(root, "config", fn))
    with open(os.path.join(root, "config", "gene_scan_analysis.yaml"), "w") as fh:
        fh.write("orthofinder: results/comparative/gene_scan/orthofinder/Results_scan\nroles: config/gene_scan.csv\n"
                 "species_tree: config/gene_scan_species_tree.txt\nout: results/comparative/gene_scan/analysis\n"
                 "candidate_tier: {min_holo_losses: 3, max_mono_losses: 1}\n"
                 "figure_note: 'SYNTHETIC TEST DATA (test_scan_synteny.py), not real genomes'\n")
    anc = {f"OG{i:07d}": rnd_prot(rng, rng.randint(120, 380)) for i in range(N_FAM)}
    pan = {u: rnd_prot(rng, rng.randint(160, 420)) for u, _, _ in PG}
    h3 = rnd_prot(rng, 136)
    pan["CENH3"] = rnd_prot(rng, 40) + mutate(rng, h3, 0.25)[1:]       # a tail of its own, a fold 25% from H3's
    fams = list(anc)
    plan = {}                                       # genome -> chromosomes, each a list of items
    for sp in GEN:
        order = fams[:]
        for _ in range(40):                         # local swaps of neighbouring genes
            i = rng.randrange(len(order) - 1)
            order[i], order[i + 1] = order[i + 1], order[i]
        items = [("fam", f) for f in order]
        for u, _, pos in sorted(PG, key=lambda x: -x[2]):
            items.insert(pos, ("panel", u))
        per = len(items) // N_CHR + 1
        plan[sp] = [items[c * per:(c + 1) * per] for c in range(N_CHR)]
    # planted changes in C. epithymum: the MPS1 block inverted; Survivin's neighbourhood in pieces, each on its own
    # small contig (no two anchors on one sequence)
    moved = []
    for chrom in plan["Cuscuta_epithymum"]:
        if ("panel", "MPS1") in chrom:
            i = chrom.index(("panel", "MPS1"))
            chrom[i - 25:i + 26] = [("inv", x) for x in chrom[i - 25:i + 26][::-1]]
        if ("panel", "Survivin-like") in chrom:
            j = chrom.index(("panel", "Survivin-like"))
            moved = chrom[j - 20:j + 21]
            del chrom[j - 20:j + 21]
    plan["Cuscuta_epithymum"] += [[x] for x in moved]
    genomes, prot_of, ogs = {}, {}, {sp: {} for sp in GEN}
    at_rows = [(f"AT|{agi}", mutate(rng, pan[u], 0.3)) for u, agi, _ in PG] + [(f"AT|{H3_AGI}", mutate(rng, h3, 0.02))]
    at_rows += [(f"AT|AT9G{i:05d}", mutate(rng, anc[f], 0.3)) for i, f in enumerate(fams[:60])]
    locs = {}
    for sp in GEN:
        gff, fa, gid_n = ["##gff-version 3"], [], 0
        for c, chrom in enumerate(plan[sp]):
            name, parts, pos = (f"chr{c + 1}" if c < N_CHR else f"ctg{c - N_CHR + 1}"), [], 0
            for kind, x in chrom:
                inverted = kind == "inv"
                if inverted:
                    kind, x = x
                filler = fast_dna(rng, rng.randint(1000, 3000))
                parts.append(filler)
                pos += len(filler)
                annotated, dna, p = True, "", ""
                if kind == "fam":
                    p = mutate(rng, anc[x], 0.1)
                else:
                    u = x
                    p = mutate(rng, pan[u], 0.1)
                    if sp == "Chionographis_japonica" and u == "CENH3":
                        annotated = False
                    elif sp == "Chionographis_japonica" and u == "KNL2":
                        continue
                    elif sp == "Chionographis_japonica" and u == "Borealin":
                        p, annotated = "M" + p[int(len(p) * 0.7):], False
                    elif sp == "Chionographis_japonica" and u == "MPS1":
                        parts.append("N" * 300)
                        pos += 300
                        continue
                    elif sp == "Cuscuta_epithymum" and u in ("MPS1", "Survivin-like", "KNL2"):
                        continue
                    elif u == "NNF1":
                        continue                                        # in no genome: no source
                    elif sp == "Chamaelirium_luteum" and u == "KNL2":
                        p, annotated = "M" + p[int(len(p) * 0.7):], False    # a remnant: the C-terminal 30%
                    elif u == "KNL2" and sp != "Oryza_sativa":
                        continue                                        # KNL2 only in Oryza (a distant source)
                    elif sp == "Chamaelirium_luteum" and u == "CENH3":
                        annotated = False
                dna = gene_dna(rng, p)
                strand = rng.choice("+-")
                if inverted:
                    strand = "-" if strand == "+" else "+"
                s = dna if strand == "+" else revcomp(dna)
                parts.append(s)
                start, end = pos + 1, pos + len(s)
                pos += len(s)
                if kind == "panel":
                    locs[(sp, x)] = (name, start, end, strand, annotated)
                if sp == "Chionographis_japonica" and kind == "panel" and x == "CENH3":
                    gap = fast_dna(rng, 4000)                           # an H3 gene 4 kb away, annotated
                    h = gene_dna(rng, mutate(rng, h3, 0.02))
                    parts += [gap, h]
                    hs, he = pos + len(gap) + 1, pos + len(gap) + len(h)
                    pos += len(gap) + len(h)
                    locs[(sp, "H3 gene")] = (name, hs, he, "+", True)
                    gid_n += 1
                    gid = f"{sp[:3]}{gid_n:05d}"
                    gff += [f"{name}\tsim\tgene\t{hs}\t{he}\t.\t+\t.\tID={gid}",
                            f"{name}\tsim\tmRNA\t{hs}\t{he}\t.\t+\t.\tID={gid}.t1;Parent={gid}"]
                    prot_of[(sp, gid)] = mutate(rng, h3, 0.02)
                    ogs[sp].setdefault("OGH3", []).append(gid)
                if annotated:
                    gid_n += 1
                    gid = f"{sp[:3]}{gid_n:05d}"
                    gff += [f"{name}\tsim\tgene\t{start}\t{end}\t.\t{strand}\t.\tID={gid}",
                            f"{name}\tsim\tmRNA\t{start}\t{end}\t.\t{strand}\t.\tID={gid}.t1;Parent={gid}"]
                    prot_of[(sp, gid)] = p
                    og = x if kind == "fam" else f"OGP_{x}"
                    ogs[sp].setdefault(og, []).append(gid)
                    if kind == "panel":
                        locs[(sp, x)] = (name, start, end, strand, gid)
            parts.append(fast_dna(rng, 3000))
            fa.append((name, "".join(parts)))
        d = os.path.join(root, "results", sp, "assembly_final", "external_collapsed")
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, f"{sp}_chr.fa"), "w") as fh:
            for n, s in fa:
                fh.write(f">{n}\n" + "\n".join(s[k:k + 80] for k in range(0, len(s), 80)) + "\n")
        a = os.path.join(root, "results", sp, "annotation", "final")
        os.makedirs(a, exist_ok=True)
        with open(os.path.join(a, f"{sp}.final.gff3"), "w") as fh:
            fh.write("\n".join(gff) + "\n")
        with open(os.path.join(root, PROTEINS.format(sp=sp)), "w") as fh:
            for (s2, g), p in prot_of.items():
                if s2 == sp:
                    fh.write(f">{g}\n{p}\n")
        genomes[sp] = os.path.join("results", sp, "assembly_final", "external_collapsed", f"{sp}_chr.fa")
    # OrthoFinder tables
    all_ogs = sorted({og for sp in GEN for og in ogs[sp]})
    with open(os.path.join(root, "results/comparative/gene_scan/orthofinder/Results_scan/Orthogroups/Orthogroups.tsv"),
              "w") as fh:
        fh.write("Orthogroup\t" + "\t".join(GEN) + "\n")
        for og in all_ogs:
            fh.write(og + "\t" + "\t".join(", ".join(ogs[sp].get(og, [])) for sp in GEN) + "\n")
    # panel tables
    P = os.path.join(root, "results/comparative/gene_scan/analysis/panel")
    with open(os.path.join(P, "at_all.faa"), "w") as fh:
        for k, s in at_rows:
            fh.write(f">{k}\n{s}\n")
    with open(os.path.join(P, "arabidopsis_descriptions.tsv"), "w") as fh:
        fh.write(f"{H3_AGI}\thistone H3.3\n")
    write_tsv(os.path.join(P, "genomes.tsv"), ["species", "chr_fa", "extra_fa", "n_queries", "chr_bytes",
                                               "extra_bytes", "of_regex"],
              [[sp, genomes[sp], "", 5, 1, 0, "^.+$"] for sp in GEN])
    members, qrows, qfa = [], [], {sp: [] for sp in GEN}
    for (sp, u), v in sorted(locs.items()):
        if isinstance(v[4], str):
            members.append([sp, v[4], u, 1, "AT|x", 100, len(prot_of[(sp, v[4])]), f"OGP_{u}"])
    n = 0
    for sp in GEN:
        for u, agi, _ in PG:
            n += 1
            qid = f"q{n:05d}"
            qrows.append([qid, "gene", u, "arabidopsis", "Arabidopsis_thaliana", agi, 0, sp])
            qfa[sp].append((qid, dict(at_rows)[f"AT|{agi}"]))
            for src in GEN:                                 # one near member as a query, where annotated
                v = locs.get((src, u))
                if src != sp and v and isinstance(v[4], str) and len([r for r in qrows if r[2] == u and
                                                                      r[7] == sp]) < 2:
                    n += 1
                    q2 = f"q{n:05d}"
                    qrows.append([q2, "gene", u, "near", src, v[4], 0, sp])
                    qfa[sp].append((q2, prot_of[(src, v[4])]))
    for sp in GEN:
        with open(os.path.join(P, "queries", f"{sp}.faa"), "w") as fh:
            for q, s in qfa[sp]:
                fh.write(f">{q}\n{s}\n")
    write_tsv(os.path.join(P, "queries.tsv"), ["query", "kind", "name", "role", "species", "gene", "length",
                                               "targets"], qrows)
    write_tsv(os.path.join(P, "members.tsv"), ["species", "gene", "unit", "round", "best_hit", "bitscore", "length",
                                               "family"], members)
    # the panel's alignments in Chamaelirium (its CENH3 is not annotated: the source protein comes from them)
    for sp in ("Chamaelirium_luteum",):
        subprocess.run([mp, "--gff", "--trans", "--outs=0.3", "-p", "0.3", os.path.join(root, genomes[sp]),
                        os.path.join(P, "queries", f"{sp}.faa")],
                       stdout=open(os.path.join(P, "hits", f"{sp}.chr.gff"), "w"), stderr=subprocess.DEVNULL)
    lrows, crows, cc = [], [], []
    expected = {("Chionographis_japonica", "CENH3"): "absent", ("Chionographis_japonica", "KNL2"): "absent",
                ("Chionographis_japonica", "Borealin"): "remnant", ("Chionographis_japonica", "MPS1"): "absent",
                ("Cuscuta_epithymum", "MPS1"): "absent", ("Cuscuta_epithymum", "Survivin-like"): "absent",
                ("Cuscuta_epithymum", "KNL2"): "absent", ("Cuscuta_epithymum", "NNF1"): "absent",
                ("Chamaelirium_luteum", "KNL2"): "remnant"}
    annotation_only = {("Chamaelirium_luteum", "Borealin")}
    for sp in GEN:
        for u, _, _ in PG:
            call = expected.get((sp, u), "intact" if (sp, u) in locs else "absent")
            v = locs.get((sp, u))
            if (sp, u) in annotation_only:
                crows.append([sp, u, "x", call, call, 0, 0, 1, 0, 1, v[4], "annotation only (1.00 of test)"])
                continue
            if call in ("intact", "remnant") and v:
                ann = f"{v[4]}({u})" if isinstance(v[4], str) else ""
                cov = "0.98" if call == "intact" else "0.20"
                lrows.append([sp, u, call, "genome", "core", cov, "", call, cov, call, "True", 0,
                              "", "", "0.9", "x|y", "chr", v[0], v[1], v[2], v[3], "True", ann, 1, 0])
            crows.append([sp, u, "x", call, call, 1, 1, 1, 0, 1, "", ""])
    for (sp, u), call in expected.items():
        if (sp, u) == ("Chamaelirium_luteum", "KNL2"):
            cc.append([sp, u, "remnant", call, 0, "", "match", "test"])
            continue
        cc.append([sp, u, "present", call, 0, "", "MISMATCH" if u in ("CENH3", "MPS1") else "match", "test"])
    write_tsv(os.path.join(P, "loci.tsv"),
              ["species", "unit", "status", "evidence", "measured_on", "coverage", "missing",
               "status_whole_reference", "coverage_whole_reference", "genome_status", "genome_clean",
               "junction_frameshifts", "annotation_status", "annotation_coverage", "identity", "reference", "file",
               "contig", "start", "end", "strand", "in_orthofinder_input", "annotated_genes", "n_alignments",
               "n_chained"], lrows)
    write_tsv(os.path.join(P, "calls.tsv"),
              ["species", "unit", "complex", "call", "call_whole_reference", "copies_input", "copies_all",
               "copies_baseline", "extra_copies", "n_members", "members", "note"], crows)
    write_tsv(os.path.join(P, "controls_check.tsv"),
              ["species", "unit", "expected", "call", "copies_all", "note", "verdict", "source"], cc)
    return locs


PROTEINS = "results/comparative/gene_scan/orthofinder_input/{sp}.fa"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--miniprot", default=shutil.which("miniprot") or "miniprot")
    ap.add_argument("--diamond", default=shutil.which("diamond") or "diamond")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--keep")
    a = ap.parse_args()
    rng = random.Random(a.seed)
    root = a.keep or tempfile.mkdtemp(prefix="test_scan_synteny_")
    if a.keep:
        shutil.rmtree(root, ignore_errors=True)
        os.makedirs(root)
    locs = build(root, rng, a.miniprot)
    p = subprocess.run([sys.executable, SCRIPT, "--config", "config/gene_scan_analysis.yaml", "--miniprot",
                        a.miniprot, "--diamond", a.diamond, "--threads", "2"], cwd=root, capture_output=True,
                       text=True)
    out = p.stdout + p.stderr
    fails = []

    def check(ok, what):
        print(("PASS " if ok else "FAIL ") + what)
        if not ok:
            fails.append(what)

    check(p.returncode == 0, f"scan_synteny.py ran (exit {p.returncode})")
    if p.returncode != 0:
        print(out[-3000:])
        sys.exit(1)
    rows = {(r["species"], r["unit"]): r for r in csv.DictReader(
        open(os.path.join(root, "results/comparative/gene_scan/analysis/synteny/cases.tsv")), delimiter="\t")}
    want = {("Chionographis_japonica", "CENH3"): "gene in its slot",
            ("Chionographis_japonica", "KNL2"): "slot empty",
            ("Chionographis_japonica", "Borealin"): "fragment in its slot",
            ("Chionographis_japonica", "MPS1"): "gap or sequence end",
            ("Cuscuta_epithymum", "MPS1"): "slot empty",
            ("Cuscuta_epithymum", "Survivin-like"): "no syntenic block",
            ("Cuscuta_epithymum", "KNL2"): "slot empty",
            ("Cuscuta_epithymum", "NNF1"): "not tested",
            ("Chamaelirium_luteum", "KNL2"): "fragment in its slot"}
    for k, v in want.items():
        got = rows.get(k, {}).get("verdict", "missing")
        check(got == v, f"{k[0]} {k[1]}: {v} (got {got})")
    slots = list(csv.DictReader(open(os.path.join(root, "results/comparative/gene_scan/analysis/synteny/slots.tsv")),
                                delimiter="\t"))
    inv = [s for s in slots if s["species"] == "Cuscuta_epithymum" and s["unit"] == "MPS1"]
    check(bool(inv) and all(float(s["rho"]) < 0 for s in inv), "the inverted MPS1 block reads rho < 0")
    ce = [s for s in slots if s["species"] == "Chionographis_japonica" and s["unit"] == "CENH3"
          and s["source"] == "Chamaelirium_luteum"]
    v = locs[("Chionographis_japonica", "CENH3")]
    check(bool(ce) and any(s["contig"] == v[0] and int(s["start"]) <= v[1] and int(s["end"]) >= v[2] for s in ce),
          "the CENH3 slot from Chamaelirium (an unannotated source copy) holds the planted gene")
    ev = list(csv.DictReader(open(os.path.join(root, "results/comparative/gene_scan/analysis/synteny/"
                                               "slot_evidence.tsv")), delimiter="\t"))
    h3 = [e for e in ev if e["species"] == "Chionographis_japonica" and e["unit"] == "CENH3"
          and e["of_the_gene"] == "False" and e["tool"] == "miniprot" and "H3" in e["nearest_protein"]]
    gene = [e for e in ev if e["species"] == "Chionographis_japonica" and e["unit"] == "CENH3"
            and e["of_the_gene"] == "True"]
    hv = locs[("Chionographis_japonica", "H3 gene")]
    check(any(e["tool"] == "miniprot" and int(e["start"]) >= v[1] - 50 and int(e["end"]) <= v[2] + 50 for e in gene),
          "an alignment of CENH3 lies on the planted CENH3 gene")
    check(not any(int(e["start"]) >= hv[1] - 50 for e in gene if e["contig"] == hv[0] and int(e["end"]) <= hv[2] + 50),
          "no evidence for CENH3 lies on the H3 gene alone")
    print(f"note: alignments on the H3 gene set aside as nearer the Arabidopsis H3: {len(h3)} (miniprot can also "
          f"join it to CENH3 across the 4 kb between them)")
    sg = list(csv.DictReader(open(os.path.join(root, "results/comparative/gene_scan/analysis/synteny/"
                                               "slot_genes.tsv")), delimiter="\t"))
    h3g = [g for g in sg if g["species"] == "Chionographis_japonica" and g["unit"] == "CENH3"
           and "H3" in g["nearest_protein"]]
    check(bool(h3g) and all(g["of_the_gene"] == "False" for g in h3g),
          "the annotated H3 gene in CENH3's slot is listed and not taken for CENH3")
    bo = rows.get(("Chionographis_japonica", "Borealin"), {})
    check("Chamaelirium_luteum" in bo.get("sources", "") and "annotation only" in bo.get("sources", "")
          and "(from Chamaelirium_luteum)" in bo.get("deciding_slot", ""),
          "Chionographis Borealin takes its slot from the sister's annotated copy with no panel locus (sources: "
          f"{bo.get('sources', '')[:120]}; deciding: {bo.get('deciding_slot', '')[:60]})")
    kn = rows.get(("Chionographis_japonica", "KNL2"), {})
    check("Chamaelirium_luteum" in kn.get("sources", "") and "remnant" in kn.get("sources", "")
          and "(from Chamaelirium_luteum)" in kn.get("deciding_slot", ""),
          "Chionographis KNL2 takes its slot from the sister's remnant (sources: "
          f"{kn.get('sources', '')[:120]}; deciding: {kn.get('deciding_slot', '')[:60]})")
    sdir = os.path.join(root, "results/comparative/gene_scan/analysis/synteny")
    fig = os.path.join(sdir, "synteny.png")
    check(os.path.exists(fig), "figure drawn")
    bj = json.load(open(os.path.join(sdir, "blocks.json"))) if os.path.exists(os.path.join(sdir, "blocks.json")) \
        else []
    check(len(bj) == len(rows) and all(c["best"] is None or c["best"]["anchors"] for c in bj),
          f"blocks.json holds every case ({len(bj)} of {len(rows)}) with its deciding block")
    sj = json.load(open(os.path.join(sdir, "slots.json"))) if os.path.exists(os.path.join(sdir, "slots.json")) \
        else []
    mps = [r["slot"] for r in sj if r["species"] == "Chionographis_japonica" and r["unit"] == "MPS1"]
    borea = [r["slot"] for r in sj if r["species"] == "Chionographis_japonica" and r["unit"] == "Borealin"
             and r["slot"]["source"] == "Chamaelirium_luteum"]
    check(len(sj) == len(slots) and all(r["slot"]["anchors"] for r in sj)
          and any("gap" in b["flags"] and b["gap_runs"] >= 1 and b["gap_bp"] >= 300 for b in mps)
          and all(int(x["gap_bp"] or 0) == 0 for x in slots if "gap" not in x["flags"] and x["gap_bp"] != "")
          and any(b["source_genes"] for b in borea),
          f"slots.json holds every slot ({len(sj)} of {len(slots)}) with its block; the MPS1 gap is counted "
          f"({[(b['gap_runs'], b['gap_bp']) for b in mps]}); the annotation-only source names its gene "
          f"({[b['source_genes'] for b in borea]})")
    t_before = os.path.getmtime(fig) if os.path.exists(fig) else 0
    shutil.copy(fig, fig + ".first.png") if os.path.exists(fig) else None
    time.sleep(1.1)
    d = subprocess.run([sys.executable, SCRIPT, "--config", "config/gene_scan_analysis.yaml", "--draw-only"],
                       cwd=root, capture_output=True, text=True)
    check(d.returncode == 0 and os.path.getmtime(fig) > t_before and "figure:" in d.stdout,
          f"--draw-only redraws the figure from blocks.json (exit {d.returncode}: {(d.stdout + d.stderr)[-200:]})")
    m1 = re.search(r"micro-synteny of (\d+), (\d+) anchor links", out)
    m2 = re.search(r"micro-synteny of (\d+), (\d+) anchor links", d.stdout)
    check(bool(m1 and m2) and int(m1.group(2)) > 0 and m1.groups() == m2.groups(),
          f"the figure joins anchors to their matches, the same in the run and in --draw-only "
          f"({m1.groups() if m1 else None} / {m2.groups() if m2 else None})")
    check(len(rows) == len([r for r in csv.DictReader(open(os.path.join(
        root, "results/comparative/gene_scan/analysis/panel/calls.tsv")), delimiter="\t")
        if r["call"] in ("absent", "remnant")]), "every absent or remnant call is a case")
    first = os.path.join(sdir, "cases.tsv")
    t_first = os.path.getmtime(first)
    time.sleep(1.1)
    o = subprocess.run([sys.executable, SCRIPT, "--config", "config/gene_scan_analysis.yaml", "--miniprot",
                        a.miniprot, "--diamond", a.diamond, "--threads", "2", "--out-dir", "synteny_alt",
                        "--cases", "Chionographis_japonica:Borealin"], cwd=root, capture_output=True, text=True)
    alt = os.path.join(root, "results/comparative/gene_scan/analysis/synteny_alt/cases.tsv")
    arow = list(csv.DictReader(open(alt), delimiter="\t")) if os.path.exists(alt) else []
    check(o.returncode == 0 and len(arow) == 1 and arow[0]["verdict"] == "fragment in its slot"
          and os.path.getmtime(first) == t_first,
          f"--out-dir with --cases writes apart and leaves synteny/cases.tsv alone (exit {o.returncode}, "
          f"{[r['verdict'] for r in arow]})")
    o2 = subprocess.run([sys.executable, SCRIPT, "--config", "config/gene_scan_analysis.yaml", "--miniprot",
                         a.miniprot, "--diamond", a.diamond, "--threads", "2", "--out-dir", "synteny_src",
                         "--cases", "Cuscuta_campestris:MPS1", "--sources", "Ipomoea_cairica"], cwd=root,
                        capture_output=True, text=True)
    sdir2 = os.path.join(root, "results/comparative/gene_scan/analysis/synteny_src")
    srow = list(csv.DictReader(open(os.path.join(sdir2, "cases.tsv")), delimiter="\t")) \
        if os.path.exists(os.path.join(sdir2, "cases.tsv")) else []
    sj2 = json.load(open(os.path.join(sdir2, "slots.json"))) if os.path.exists(os.path.join(sdir2, "slots.json")) \
        else []
    check(o2.returncode == 0 and len(srow) == 1 and srow[0]["verdict"] == "gene in its slot"
          and sj2 and all(r["slot"]["source"] == "Ipomoea_cairica" for r in sj2)
          and any(g["member"] == "MPS1" for r in sj2 for g in r["slot"]["slot_genes"]),
          f"an intact gene listed with --cases, sources from --sources only: C. campestris MPS1 found in its slot "
          f"from Ipomoea, its annotated gene among the slot's genes ({[r['verdict'] for r in srow]}, "
          f"{sorted({r['slot']['source'] for r in sj2})})")
    print(("ALL PASS" if not fails else f"{len(fails)} FAILED") + f" (seed {a.seed}; files in {root})")
    if fails:
        print(out[-4000:])
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
