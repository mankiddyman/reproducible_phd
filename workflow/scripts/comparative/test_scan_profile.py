#!/usr/bin/env python3
"""test_scan_profile.py -- scan_profile.py (build, search, read, tree) on synthetic genomes with planted answers: the
plan "KNL2 absence tested by profile and synteny; one tree for all kleisins", step "Test, then gate on the controls".

A small repository is written to a temporary directory: the scan's real config/gene_scan_panel.csv (KNL2 = alpha-KNL2
AT5G02520 + beta-KNL2 AT1G58210), panel tables as scan_panel.py writes them (members.tsv, genomes.tsv, at_panel.faa),
proteomes, GFF3s and genomes of about 60 kb. Proteins are random with background amino-acid frequencies; genes are
written as codons with 3 introns. alpha and beta share a SANTA-like block (beta's 35% from alpha's); a fungal SANTA
family shares only that block (30% from alpha's) and has one intron. Members differ from their family's ancestor at 15% of sites.

Planted
  Ctl_A .. Ctl_E   controls: annotated alpha members (Ctl_A, Ctl_B, Ctl_C, Ctl_D, Ctl_E; Ctl_E's is a round-2 member
                   whose best hit is Ctl_A's) and beta members (Ctl_A, Ctl_B, Ctl_C); protein ids are transcript ids
                   (.t1), the GFF3 gene ids are not; Ctl_D's proteome holds "-", "." and a digit, which hmmsearch
                   refuses; Ctl_C's debris file is empty (0 bytes), which esl-translate refuses
  Dro_X            a divergent alpha copy (50% from the ancestor), not annotated, on the minus strand
  Dro_Y            nothing; its chromosome holds "-----", which esl-translate refuses; its debris file (extra
                   file) holds no ORF of 20 aa
  Dro_Z            nothing on its chromosomes; a fungal SANTA gene on a debris contig (its extra file)
  synteny_knl2     slots.tsv from Ctl_A (the plan's Nepenthes): Dro_X empty, Dro_Y empty, Dro_Z empty but over a
                   gap; from Ctl_B: Dro_Y over a gap. cases.tsv, every source together: Dro_X "gene in its slot", Dro_Y
                   and Dro_Z "gap or sequence end"
Checks
  1. build: alpha and beta models in all.hmm, from every member of their class plus Arabidopsis; the round-2 member
     classed through the member it hit; minus_Ctl_A leaves Ctl_A's proteins out
  2. read: every control recovered, with the full profile and without its own copy; Ctl_D's proteome and Dro_Y's
     chromosome searched as cleaned copies; Ctl_C's empty debris file skipped
  3. Dro_X: a new locus over the planted gene, on the minus strand, i-Evalue <= 1e-3
  4. miniprot, with the panel's settings and the members as queries, finds less than half of the Dro_X gene: the
     profile sees what the panel's search cannot
  5. Dro_Y: searched, both files, and no locus; Dro_Z: a new locus on the debris file at the fungal gene
  6. tree: the Dro_X candidate inside the plant KNL2 clade in >= 95% of the UFBoot trees, confirmed, its best model
     alpha; the Dro_Z candidate outside it, beside the fungal outgroups; the same input gives the same alignment and
     tree (the two tree runs below)
  7. verdicts with --synteny-source Ctl_A: Dro_X present, Dro_Y absent (Ctl_A's slot empty, though another source's
     has a gap), Dro_Z not settled (its Ctl_A slot over a gap); from cases.tsv, with a control that was never
     searched: Dro_Y and Dro_Z "not settled"; Ctl_E, left out of the controls, present by its annotated member
  8. verdict alone (no tree), Dro_X a control without members: recovered by a locus on its known model
     (--control-models), so every control is and Dro_Y is absent; with the model placed elsewhere, Dro_X is not
     recovered and Dro_Y is not settled
usage: python3 test_scan_profile.py --phylo-bin DIR [--seed N] [--keep DIR]
Prints one line per check and "ALL PASS" (exit 0), or the failures (exit 1). Takes about 4 min.
"""
import argparse
import csv
import hashlib
import os
import random
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
SCRIPT = os.path.join(HERE, "scan_profile.py")
sys.path.insert(0, HERE)
from test_scan_genome_check import CODONS  # noqa: E402
from test_scan_panel import mutate  # noqa: E402

BG = dict(A=7.8, R=5.1, N=4.5, D=5.4, C=1.9, Q=4.3, E=6.3, G=7.4, H=2.6, I=6.8, L=9.9, K=5.8, M=2.5, F=4.7, P=3.9,
          S=6.8, T=5.4, W=1.3, Y=3.2, V=7.3)
CTL = ["Ctl_A", "Ctl_B", "Ctl_C", "Ctl_D", "Ctl_E"]
DRO = ["Dro_X", "Dro_Y", "Dro_Z"]
OUT = "results/comparative/gene_scan/analysis"


def rnd_prot(rng, n):
    return "M" + "".join(rng.choices(list(BG), list(BG.values()), k=n - 1))


def dna(rng, n):
    return "".join(rng.choices("AATTGCAT", k=n))


def gene_dna(rng, prot, n_introns=3):
    """codons with GT..AG introns; -> (genomic string, exon boundaries are not needed)"""
    cds = "".join(rng.choice(CODONS[a]) for a in prot) + "TAA"
    cuts = sorted(rng.sample(range(60, len(cds) - 60), n_introns))
    out, prev = [], 0
    for c in cuts:
        out.append(cds[prev:c])
        out.append("GTAAGT" + dna(rng, rng.randint(150, 400)) + "TTTTTGCAG")
        prev = c
    out.append(cds[prev:])
    return "".join(out)


def revcomp(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def write_tsv(path, header, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def write_fa(path, items):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        for k, s in items:
            fh.write(f">{k}\n" + "\n".join(s[i:i + 80] for i in range(0, len(s), 80)) + "\n")


def build(root, rng):
    os.makedirs(os.path.join(root, "config"), exist_ok=True)
    shutil.copy(os.path.join(REPO, "config", "gene_scan_panel.csv"), os.path.join(root, "config"))
    with open(os.path.join(root, "config", "gene_scan.csv"), "w") as fh:
        fh.write("species_id,transition,role,centromere,of_regex,gs_regex,gs_ploidy\n")
        for sp in CTL + DRO:
            fh.write(f"{sp},T7,x,{'holocentric' if sp.startswith('Dro') else 'monocentric'},,,\n")
    with open(os.path.join(root, "config", "gene_scan_analysis.yaml"), "w") as fh:
        fh.write(f"orthofinder: x\nroles: config/gene_scan.csv\nspecies_tree: x\nout: {OUT}\n"
                 "candidate_tier: {min_holo_losses: 3, max_mono_losses: 1}\n")
    santa = rnd_prot(rng, 90)
    alpha = rnd_prot(rng, 40) + santa[1:] + rnd_prot(rng, 230)
    beta = rnd_prot(rng, 30) + mutate(rng, santa, 0.35)[1:] + rnd_prot(rng, 60)
    fung = rnd_prot(rng, 50) + mutate(rng, santa, 0.3)[1:] + rnd_prot(rng, 110)
    at = {"AT5G02520": mutate(rng, alpha, 0.2), "AT1G58210": mutate(rng, beta, 0.2)}
    P = os.path.join(root, OUT, "panel")
    write_fa(os.path.join(P, "at_panel.faa"), [(f"AT|{k}", v) for k, v in at.items()])
    write_fa(os.path.join(root, "outgroups.faa"), [(f"fungus{i}", mutate(rng, fung, 0.15)) for i in range(3)])
    members, grows, planted = [], [], {}
    for sp in CTL + DRO:
        genes = []
        if sp in CTL:
            genes.append(("alpha", mutate(rng, alpha, 0.15), True))
            if sp in ("Ctl_A", "Ctl_B", "Ctl_C"):
                genes.append(("beta", mutate(rng, beta, 0.15), True))
        elif sp == "Dro_X":
            genes.append(("alpha_divergent", mutate(rng, alpha, 0.5), False))
        decoys = [rnd_prot(rng, rng.randint(150, 400)) for _ in range(12)]
        parts, gff, prot, pos, gid = [], ["##gff-version 3"], [], 0, 0
        for k, d in enumerate(decoys):
            filler = dna(rng, rng.randint(1500, 3500))
            parts.append(filler)
            pos += len(filler)
            if k in (4, 8) and genes:
                kind, p, annotated = genes.pop(0)
                g = gene_dna(rng, p)
                strand = "-" if kind == "alpha_divergent" else rng.choice("+-")
                s = g if strand == "+" else revcomp(g)
                parts.append(s)
                st, en = pos + 1, pos + len(s)
                pos += len(s)
                planted[(sp, kind)] = ("chr1", st, en, strand)
                if annotated:
                    gid += 1
                    name = f"{sp.lower()}_g{gid}"
                    gff += [f"chr1\tsim\tgene\t{st}\t{en}\t.\t{strand}\t.\tID={name}",
                            f"chr1\tsim\tmRNA\t{st}\t{en}\t.\t{strand}\t.\tID={name}.t1;Parent={name}"]
                    prot.append((f"{name}.t1", p))
                    members.append([sp, f"{name}.t1", "KNL2", 1,
                                    "AT|AT5G02520" if kind == "alpha" else "AT|AT1G58210", 300, len(p), "OG0000001"])
                filler = dna(rng, 1500)
                parts.append(filler)
                pos += len(filler)
            g = gene_dna(rng, d, 1)
            parts.append(g)
            gid += 1
            name = f"{sp.lower()}_g{gid}"
            gff += [f"chr1\tsim\tgene\t{pos + 1}\t{pos + len(g)}\t.\t+\t.\tID={name}",
                    f"chr1\tsim\tmRNA\t{pos + 1}\t{pos + len(g)}\t.\t+\t.\tID={name}.t1;Parent={name}"]
            prot.append((f"{name}.t1", d))
            pos += len(g)
        tail = dna(rng, 2000)
        if sp == "Dro_Y":                              # characters esl-translate refuses, length unchanged
            tail = tail[:1000] + "-----" + tail[1005:]
        parts.append(tail)
        if sp == "Ctl_D":                              # characters hmmsearch refuses, in a decoy protein
            prot[0] = (prot[0][0], prot[0][1][:50] + "-7." + prot[0][1][50:])
        chr_fa = os.path.join("results", sp, "assembly_final", f"{sp}_chr.fa")
        write_fa(os.path.join(root, chr_fa), [("chr1", "".join(parts))])
        extra = ""
        if sp == "Dro_Z":
            f = mutate(rng, fung, 0.15)
            g = dna(rng, 3000) + gene_dna(rng, f, 1) + dna(rng, 3000)
            extra = os.path.join("results", sp, "assembly_final", f"{sp}_unplaced.fa")
            write_fa(os.path.join(root, extra), [("debris_1", g), ("debris_2", dna(rng, 9000))])
            planted[(sp, "fungal")] = ("debris_1", 3001, len(g) - 3000, "+")
        elif sp == "Ctl_C":                            # an empty debris file
            extra = os.path.join("results", sp, "assembly_final", f"{sp}_unplaced.fa")
            os.makedirs(os.path.dirname(os.path.join(root, extra)), exist_ok=True)
            open(os.path.join(root, extra), "w").close()
        elif sp == "Dro_Y":
            extra = os.path.join("results", sp, "assembly_final", f"{sp}_unplaced.fa")
            write_fa(os.path.join(root, extra), [("tiny_1", "ACGTACGTACGTAC"), ("tiny_2", "ACG")])
        a = os.path.join(root, "results", sp, "annotation", "final")
        os.makedirs(a, exist_ok=True)
        with open(os.path.join(a, f"{sp}.final.gff3"), "w") as fh:
            fh.write("\n".join(gff) + "\n")
        write_fa(os.path.join(root, "results/comparative/gene_scan/orthofinder_input", f"{sp}.fa"), prot)
        grows.append([sp, chr_fa, extra, 2, 1, 1, "^.+$"])
    for r in members:
        if r[0] == "Ctl_E" and r[4] == "AT|AT5G02520":
            r[3], r[4] = 2, "Ctl_A|" + next(m[1] for m in members if m[0] == "Ctl_A" and m[4] == "AT|AT5G02520")
    write_tsv(os.path.join(P, "members.tsv"), ["species", "gene", "unit", "round", "best_hit", "bitscore", "length",
                                               "family"], members)
    write_tsv(os.path.join(P, "genomes.tsv"), ["species", "chr_fa", "extra_fa", "n_queries", "chr_bytes",
                                               "extra_bytes", "of_regex"], grows)
    write_tsv(os.path.join(root, OUT, "synteny_knl2", "cases.tsv"), ["species", "unit", "verdict"],
              [["Dro_X", "KNL2", "gene in its slot"], ["Dro_Y", "KNL2", "gap or sequence end"],
               ["Dro_Z", "KNL2", "gap or sequence end"]])
    write_tsv(os.path.join(root, OUT, "synteny_knl2", "slots.tsv"),
              ["slot", "species", "unit", "source", "source_locus", "contig", "start", "end", "flags", "verdict",
               "anchors"],
              [[1, "Dro_X", "KNL2", "Ctl_A", "chr1:0.01 Mb", "chr1", 9000, 30000, "", "empty", 12],
               [2, "Dro_Y", "KNL2", "Ctl_A", "chr1:0.01 Mb", "chr1", 9000, 30000, "", "empty", 12],
               [3, "Dro_Y", "KNL2", "Ctl_B", "chr1:0.01 Mb", "chr1", 5000, 40000, "gap", "empty", 5],
               [4, "Dro_Z", "KNL2", "Ctl_A", "chr1:0.01 Mb", "chr1", 9000, 30000, "gap", "empty", 12]])
    return planted, members


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--phylo-bin", required=True)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--keep", default="")
    a = ap.parse_args()
    rng = random.Random(a.seed)
    root = a.keep or tempfile.mkdtemp(prefix="test_scan_profile_")
    if a.keep:
        shutil.rmtree(root, ignore_errors=True)
        os.makedirs(root)
    planted, members = build(root, rng)
    fails = []

    def check(ok, what):
        print(("PASS " if ok else "FAIL ") + what, flush=True)
        if not ok:
            fails.append(what)

    def sp_run(*args):
        p = subprocess.run([sys.executable, SCRIPT] + list(args) + ["--config", "config/gene_scan_analysis.yaml"],
                           cwd=root, capture_output=True, text=True)
        return p.returncode, p.stdout + p.stderr

    log = []
    rc, out = sp_run("build", "--phylo-bin", a.phylo_bin, "--leave-out", ",".join(CTL), "--threads", "2")
    log.append(out)
    prof = os.path.join(root, OUT, "profile", "KNL2", "profiles")

    def nseq(path):
        out, name = {}, None
        for line in open(path):
            if line.startswith("NAME"):
                name = line.split()[1]
            elif line.startswith("NSEQ"):
                out[name] = int(line.split()[1])
        return out

    n_all = nseq(os.path.join(prof, "all.hmm")) if rc == 0 else {}
    n_min = nseq(os.path.join(prof, "minus_Ctl_A.hmm")) if rc == 0 else {}
    cls = {(r["species"], r["gene"]): r["class"] for r in csv.DictReader(open(os.path.join(prof, "classes.tsv")),
                                                                           delimiter="\t")} if rc == 0 else {}
    ce = [c for (sp, g), c in cls.items() if sp == "Ctl_E"]
    check(rc == 0 and n_all == {"KNL2_AT5G02520": 6, "KNL2_AT1G58210": 4} and ce == ["AT5G02520"]
          and n_min == {"KNL2_AT5G02520": 5, "KNL2_AT1G58210": 3},
          f"build: alpha and beta models from their members plus Arabidopsis ({n_all}); the round-2 member classed "
          f"alpha ({ce}); minus_Ctl_A leaves Ctl_A out ({n_min})")
    for sp in CTL + DRO:
        rc, out = sp_run("search", "--species", sp, "--phylo-bin", a.phylo_bin, "--threads", "2")
        log.append(out)
        if rc != 0:
            check(False, f"search {sp} (exit {rc})")
    searched = "\n".join(log)
    rc, out = sp_run("read", "--controls", ",".join(CTL))
    log.append(out)
    check(rc == 0 and out.count("control: recovered with the full profile: yes; without its own copy (minus_") == 5
          and "NO" not in out and "Dro_Y: esl-translate refused" in searched and "Ctl_D: hmmsearch refused" in searched
          and "holds no FASTA record (an empty file): skipped" in searched
          and "ctl_d_g5.t1" in out.split("Ctl_D (control")[1].split("\n  Ctl_E")[0],
          "read: every control recovered, with the full profile and without its own copy; Dro_Y's chromosome and "
          "Ctl_D's proteome searched as cleaned copies; Ctl_C's empty debris file skipped")
    loci = list(csv.DictReader(open(os.path.join(root, OUT, "profile", "KNL2", "loci.tsv")), delimiter="\t")) \
        if rc == 0 else []
    pv = planted[("Dro_X", "alpha_divergent")]
    lx = [r for r in loci if r["species"] == "Dro_X" and r["profile"] == "all"]
    hit = [r for r in lx if r["sequence"] == pv[0] and int(r["start"]) <= pv[2] and int(r["end"]) >= pv[1]]
    check(bool(hit) and hit[0]["strand"] == "-" and not hit[0]["members"] and float(hit[0]["best_i_evalue"]) <= 1e-3
          and len(lx) == 1,
          f"Dro_X: one new locus over the planted gene, minus strand ({[(r['start'], r['end'], r['strand'], r['best_i_evalue']) for r in lx]}; "
          f"planted {pv})")
    # what the panel's search sees: miniprot with the members as queries, the panel's settings
    q = os.path.join(root, "queries_x.faa")
    seqs = {}
    for sp in CTL:
        for k, v in (x.split("\n", 1) for x in open(os.path.join(
                root, "results/comparative/gene_scan/orthofinder_input", f"{sp}.fa")).read().split(">")[1:]):
            seqs[(sp, k.strip())] = v.replace("\n", "")
    with open(q, "w") as fh:
        for r in members:
            fh.write(f">{r[0]}|{r[1]}\n{seqs[(r[0], r[1])]}\n")
    mp = subprocess.run([os.path.join(a.phylo_bin, "miniprot"), "--outs=0.3", "-p", "0.3",
                         os.path.join(root, "results", "Dro_X", "assembly_final", "Dro_X_chr.fa"), q],
                        capture_output=True, text=True)
    best = 0.0
    for line in mp.stdout.splitlines():
        f = line.split("\t")
        if len(f) > 12 and f[5] == pv[0] and int(f[7]) <= pv[2] and int(f[8]) >= pv[1]:
            best = max(best, (int(f[3]) - int(f[2])) / max(1, int(f[1])))
    check(mp.returncode == 0 and best < 0.5,
          f"miniprot (the panel's settings, members as queries) covers {best:.2f} of a query at the Dro_X gene: "
          "less than half")
    ly = [r for r in loci if r["species"] == "Dro_Y"]
    lz = [r for r in loci if r["species"] == "Dro_Z" and r["profile"] == "all"]
    fz = planted[("Dro_Z", "fungal")]
    done_y = open(os.path.join(root, OUT, "profile", "KNL2", "hits", "Dro_Y.done")).read() \
        if os.path.exists(os.path.join(root, OUT, "profile", "KNL2", "hits", "Dro_Y.done")) else ""
    check("files\tchr,extra" in done_y and not ly and len(lz) == 1 and lz[0]["file"] == "extra"
          and lz[0]["sequence"] == "debris_1"
          and int(lz[0]["start"]) <= fz[2] and int(lz[0]["end"]) >= fz[1],
          f"Dro_Y: searched ({done_y.split(chr(10))[2:3]}), no locus ({len(ly)}); Dro_Z: one locus on the debris "
          f"file at the fungal gene "
          f"({[(r['file'], r['sequence'], r['start']) for r in lz]})")
    rc, out = sp_run("tree", "--controls", ",".join(CTL), "--phylo-bin", a.phylo_bin, "--outgroups",
                     os.path.join(root, "outgroups.faa"), "--synteny-dir", os.path.join(OUT, "synteny_knl2"),
                     "--synteny-source", "Ctl_A", "--threads", "2")
    log.append(out)
    pl = {r["species"]: r for r in csv.DictReader(open(os.path.join(root, OUT, "profile", "KNL2", "placements.tsv")),
                                                   delimiter="\t")} if rc == 0 else {}
    td = os.path.join(root, OUT, "profile", "KNL2", "tree")
    digest = lambda: [hashlib.md5(open(os.path.join(td, f), "rb").read()).hexdigest() if os.path.exists(
        os.path.join(td, f)) else "" for f in ("aln.faa", "tree.treefile", "tree.ufboot")]
    first = digest()
    cand = {r["species"]: r for r in csv.DictReader(open(os.path.join(root, OUT, "profile", "KNL2",
                                                                      "candidates.tsv")), delimiter="\t")} \
        if rc == 0 else {}
    check(pl.get("Dro_X", {}).get("confirmed") == "True" and cand.get("Dro_X", {}).get("best_model") == "KNL2_AT5G02520"
          and float(pl.get("Dro_X", {}).get("inside_share_ufboot", 0)) >= 95
          and float(pl.get("Dro_Z", {}).get("inside_share_ufboot", 100)) < 95
          and pl.get("Dro_Z", {}).get("inside_plant_clade") == "False"
          and "fungus" in pl.get("Dro_Z", {}).get("sister_group", ""),
          f"tree: Dro_X inside the plant clade (alpha) in {pl.get('Dro_X', {}).get('inside_share_ufboot')}% of "
          f"UFBoot trees, confirmed; Dro_Z outside ({pl.get('Dro_Z', {}).get('inside_share_ufboot')}%), beside the "
          f"fungi "
          f"({ {k: (v['inside_plant_clade'], v['classes'], v['confirmed'], v['sister_group'][:40]) for k, v in pl.items()} })")
    vrow = {r["species"]: r for r in csv.DictReader(open(os.path.join(root, OUT, "profile", "KNL2", "verdict.tsv")),
                                                    delimiter="\t")} if rc == 0 else {}
    vd = {k: v["verdict"] for k, v in vrow.items()}
    rc2, out2 = sp_run("tree", "--controls", ",".join(CTL[:4] + ["Ctl_Q"]), "--phylo-bin", a.phylo_bin, "--outgroups",
                       os.path.join(root, "outgroups.faa"), "--synteny-dir", os.path.join(OUT, "synteny_knl2"),
                       "--threads", "2")
    log.append(out2)
    vrow2 = {r["species"]: r for r in csv.DictReader(open(os.path.join(root, OUT, "profile", "KNL2", "verdict.tsv")),
                                                     delimiter="\t")}
    vd2 = {k: v["verdict"] for k, v in vrow2.items()}
    second = digest()
    check(all(first) and first == second, f"the same input, the same alignment, tree and UFBoot trees in two runs "
          f"({[x[:8] for x in first]} / {[x[:8] for x in second]})")
    check(vd == {"Dro_X": "present", "Dro_Y": "absent", "Dro_Z": "not settled"}
          and "gap" in vrow.get("Dro_Z", {}).get("synteny", "")
          and vd2 == {"Ctl_E": "present", "Dro_X": "present", "Dro_Y": "not settled", "Dro_Z": "not settled"}
          and "Ctl_Q not searched" in out2 and vrow2["Dro_Y"]["synteny"] == "gap or sequence end",
          f"verdicts from Ctl_A's slots {vd} (Dro_Z: {vrow.get('Dro_Z', {}).get('synteny')}); from cases.tsv, with an "
          f"unsearched control, Ctl_E no control: {vd2}")
    known = os.path.join(root, "known_models.csv")
    vout = []
    for lo, hi, tag in ((pv[1], pv[2], "right"), (1, 100, "wrong")):
        with open(known, "w") as fh:
            fh.write(f"species,sequence,start,end,source\nDro_X,{pv[0]},{lo},{hi},planted ({tag} place)\n")
        rc3, out3 = sp_run("verdict", "--controls", ",".join(CTL + ["Dro_X"]), "--control-models", known,
                           "--synteny-dir", os.path.join(OUT, "synteny_knl2"), "--synteny-source", "Ctl_A")
        log.append(out3)
        v3 = {r["species"]: r["verdict"] for r in csv.DictReader(open(os.path.join(
            root, OUT, "profile", "KNL2", "verdict.tsv")), delimiter="\t")} if rc3 == 0 else {}
        vout.append((rc3, out3, v3))
    (r1, o1, v1), (r2, o2, v2) = vout
    check(r1 == 0 and "controls: every one recovered" in o1 and "control Dro_X: a locus at chr1" in o1
          and v1 == {"Dro_Y": "absent", "Dro_Z": "not settled"}
          and r2 == 0 and "Dro_X not recovered" in o2 and v2 == {"Dro_Y": "not settled", "Dro_Z": "not settled"},
          f"verdict alone: Dro_X recovered on its known model ({v1}); on a wrong place not recovered ({v2})")
    print(("ALL PASS" if not fails else f"{len(fails)} FAILED") + f" (seed {a.seed}; files in {root})")
    if fails:
        print("\n".join(log)[-6000:])
    elif not a.keep:
        shutil.rmtree(root, ignore_errors=True)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
