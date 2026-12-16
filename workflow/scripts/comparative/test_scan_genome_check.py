#!/usr/bin/env python3
"""test_scan_genome_check.py -- scan_genome_check.py (plan step 4) on synthetic genomes with planted cases
(plan step "Test each script on planted events").

A small repository is written to a temporary directory with the scan's real config (config/gene_scan.csv, the
declared tree, config/annotation.csv), OrthoFinder tables, proteomes for all 21 species, and genomes with GFF3
annotation for the five genomes of transitions T5 (holo Morus notabilis, sister M. alba) and T7 (holo D. paradoxa
and D. scorpioides, sister D. binata). Proteins are random sequences; each species' copy differs from the family's
ancestor at 10% of sites; genes are written as codons with one or two GT..AG introns on either strand.

Planted (holo genome; expected verdict; figure case):
  F01 lost in T5 and T7, nothing in the holo genomes                              loss holds            1
  F02 Mnot: intact copy on a chromosome, not annotated                            loss rejected         8
  F03 Mnot: intact copy on an unplaced contig (_debris.fa)                        loss rejected        10
  F04 paradoxa: intact copy annotated on hap2, which OrthoFinder did not use      loss rejected        10
      scorpioides: nothing (so the family's T7 loss is rejected)                  loss holds
  F05 Mnot: copy with a 1-nt frameshift, not annotated                            remnant               6
  F06 Mnot: C-terminal 45% of the gene only, not annotated                        remnant               4
  F07 Mnot: only a paralog (50% of sites changed), annotated in another family     loss holds            1
  F08 Mnot: ortholog-like gene annotated in another family                        check gene tree       9
  F09 scorpioides: copy with an in-frame stop on hap1; paradoxa: nothing         remnant / loss holds  6
  F10 Mnot: intact copy, not annotated; every copy outside the Morus pair is far  loss rejected         8
      (75% of sites changed), so no outgroup query finds M. alba's gene: decided by the sister route
  F11 as F10, nothing in Mnot                                                     loss holds            1
D. binata's proteome is named by transcript (gene id + .t1), as a proteome can be: its genes must still be matched.
Named controls: a synthetic Arabidopsis download (protein.faa + genomic.gff) holds CENH3 (AT1G01370), NDC80
(AT3G54630, two isoforms, one tagged only by its TAIR cross-reference), two identical H3.1 genes, one H3.3 and 25
other proteins; CENH3's histone fold is 90% identical to H3's (more than in plants, so that the CENH3 query
always reaches the H3 genes and the competition is exercised). Every genome gets NDC80 (25% of sites changed), two H3
genes and, except D. scorpioides, a CENH3 (tail 35%, fold 5% changed). CENH3 must be found at the planted CENH3
gene, never at an H3 gene; in D. scorpioides its hits fall on the H3 genes, so it is flagged as not found. Named
controls are reported, not a gate: with both removed from D. paradoxa, its calls must stand.
Each CENH3 lies 3-8 kb from an H3 gene: with an intron window wider than that, miniprot can report the H3 alone
(seeds 28 and 12 of earlier versions), so the search also runs with 10-kb and 2-kb windows; the test says how often
each pass found the planted CENH3. The F06 copy also checks that hits are placed by their coding segments (seed 21 of that version:
a stray 64-nt exon 24 kb away made the hit's span cover a control gene).
Known limitation (seed 20 of this version, 40 of seeds 1-40 pass): when the 200-kb pass joins CENH3's first exons
to an H3 gene 5 kb away, that joined hit can outscore the H3 query and be reported as CENH3's locus. Found/not found
stays right there; telling the two apart would need scores per base from the alignment strings. CENH3 and NDC80 are
reported, not a gate, and step 5 calls CENH3 by gene trees.
Also: 20 control families (one gene in every genome) must be found in all five genomes; M. alba's _debris.fa is a
copy of its _chr.fa and must be skipped (as it was before the import fix of 2026-12-15), while M. notabilis'
_debris.fa, larger than its _chr.fa (a second haplotype, chr1_h2, beside F03's scaffold), must be searched, as
Chionographis' second haplotype must be on hpc09; the outgroup queries must
come from the nearest outside species with the family (T5: Fragaria, Nepenthes; T7: D. capensis, Dionaea).

usage: python3 test_scan_genome_check.py [--miniprot PATH] [--keep DIR]
Prints one line per check and "ALL PASS" (exit 0), or the failures (exit 1). Takes about a minute.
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
SCRIPT = os.path.join(HERE, "scan_genome_check.py")
AA = "ACDEFGHIKLMNPQRSTVWY"
CODE = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODONS = {}
_i = 0
for _a in "TCAG":
    for _b in "TCAG":
        for _c in "TCAG":
            CODONS.setdefault(CODE[_i], []).append(_a + _b + _c)
            _i += 1
GENOMES = {"Morus_notabilis": "^.+$", "Morus_alba": "^.+$", "Drosera_paradoxa": "^chr[0-9]+_hap1$",
           "Drosera_scorpioides": "^chr[0-9]+_hap1$", "Drosera_binata": "^chr[0-9]+_hap1$"}


def rnd_dna(rng, n):
    return "".join(rng.choice("AATTGCAT") for _ in range(n))       # AT-rich, like plant genomes


def revcomp(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def mutate(rng, prot, rate):
    p = list(prot)
    for i in range(1, len(p)):
        if rng.random() < rate:
            p[i] = rng.choice([x for x in AA if x != p[i]])
    return "".join(p)


def gene_dna(rng, prot, frameshift=False, stop=False, start_frac=0.0):
    """protein -> genomic sequence with 1-2 introns; optionally a 1-nt insertion, an in-frame stop or a 5' truncation.
    Introns stay >= 45 nt from an insertion or stop: next to an intron, miniprot can explain a 1-nt insertion by a
    splice site moved by one base (seen with seed 4), which is a fair reading of such a copy, not a frameshift"""
    cds = "".join(rng.choice(CODONS[a]) for a in prot) + "TAA"
    if start_frac:
        cds = cds[3 * int(len(prot) * start_frac):]
    clear = []
    if stop:
        k = 3 * (len(cds) // 6)
        cds = cds[:k] + "TAG" + cds[k + 3:]
        clear.append(k)
    if frameshift:
        k = len(cds) // 2 + 1
        cds = cds[:k] + "A" + cds[k:]
        clear.append(k)
    n_ex = rng.choice([2, 3])
    cuts = sorted(rng.sample([i for i in range(60, len(cds) - 60) if all(abs(i - k) > 45 for k in clear)], n_ex - 1))
    ex = [cds[i:j] for i, j in zip([0] + cuts, cuts + [len(cds)])]
    out = ex[0]
    for e in ex[1:]:            # plant-like intron ends; with bare GT..AG in AT-rich sequence miniprot sometimes
        #                         moves a splice site and adds a frameshift to make up for it (seed 7)
        out += "GTAAGT" + rnd_dna(rng, rng.randint(80, 400)) + "TTTTTGCAG" + e
    return out


def write_genome(rng, sp, contigs, extra, root):
    """contigs: {name: [(dna, strand, gene_id or None)]}; extra: same for the unplaced file ({} or 'copy')"""
    stage = {"Morus_notabilis": "external_collapsed", "Morus_alba": "external_collapsed", "Drosera_paradoxa": "pass2",
             "Drosera_scorpioides": "pass2_hf", "Drosera_binata": "pass1"}[sp]
    d = os.path.join(root, "results", sp, "assembly_final", stage)
    os.makedirs(d, exist_ok=True)
    gff = ["##gff-version 3"]
    chr_text = []
    for name, items in contigs.items():
        parts, pos = [], 0
        for dna, strand, gid in items:
            filler = rnd_dna(rng, rng.randint(3000, 8000))
            parts.append(filler)
            pos += len(filler)
            s = dna if strand == "+" else revcomp(dna)
            parts.append(s)
            if gid:
                gff.append(f"{name}\tsim\tgene\t{pos + 1}\t{pos + len(s)}\t.\t{strand}\t.\tID={gid}")
                gff.append(f"{name}\tsim\tmRNA\t{pos + 1}\t{pos + len(s)}\t.\t{strand}\t.\tID={gid}.t1;Parent={gid}")
            pos += len(s)
        parts.append(rnd_dna(rng, 5000))
        chr_text.append(f">{name}\n" + "".join(parts) + "\n")
    with open(os.path.join(d, f"{sp}_chr.fa"), "w") as fh:
        fh.write("".join(chr_text))
    xname = "debris" if stage == "external_collapsed" else "unplaced"
    if extra == "copy":
        with open(os.path.join(d, f"{sp}_{xname}.fa"), "w") as fh:
            fh.write("".join(chr_text).replace(">", ">copy_"))
    elif extra:
        with open(os.path.join(d, f"{sp}_{xname}.fa"), "w") as fh:
            for name, items in extra.items():
                if isinstance(items, int):                   # a random sequence of that length
                    fh.write(f">{name}\n" + rnd_dna(rng, items) + "\n")
                    continue
                fh.write(f">{name}\n" + rnd_dna(rng, 4000) + "".join(dna if st == "+" else revcomp(dna)
                                                                     for dna, st, _ in items) + rnd_dna(rng, 4000) + "\n")
    gd = os.path.join(root, "results", sp, "annotation", "final")
    os.makedirs(gd, exist_ok=True)
    with open(os.path.join(gd, f"{sp}.final.gff3"), "w") as fh:
        fh.write("\n".join(gff) + "\n")


def arabidopsis(rng, root):
    """synthetic NCBI datasets download -> its folder and the named-control proteins (for planting)"""
    rnd = lambda n: "".join(rng.choice(AA) for _ in range(n))   # noqa: E731
    hfd = rnd(95)                                               # the histone fold, shared by H3 and CENH3
    h31 = "MARTKQTARKST" + rnd(29) + hfd                        # 136 aa
    h33 = "".join(("W" if a != "W" else "Y") if i in (31, 87, 89, 90) else a for i, a in enumerate(h31))
    cenh3 = "M" + rnd(79) + mutate(rng, "M" + hfd, 0.10)[1:]    # 175 aa; its fold 90% like H3's, so the CENH3
    #                                                             query also aligns at H3 genes (the competition)
    ndc80 = "M" + rnd(567)
    prots = [("NP_100001.1", "AT1G01370", "locus_tag", cenh3), ("NP_100002.1", "AT3G54630", "locus_tag", ndc80),
             ("NP_100003.1", "AT3G54630", "TAIR", ndc80[:500]), ("NP_100004.1", "AT1G09200", "locus_tag", h31),
             ("NP_100005.1", "AT3G27360", "locus_tag", h31), ("NP_100006.1", "AT4G40030", "locus_tag", h33)]
    prots += [(f"NP_2{i:05d}.1", f"AT2G{10010 + 10 * i:05d}", "locus_tag", "M" + rnd(rng.randint(100, 600)))
              for i in range(25)]
    d = os.path.join(root, "external_genomes", "_queries", "Arabidopsis_thaliana_GCF_000001735.4")
    dd = os.path.join(d, "ncbi_dataset", "data", "GCF_000001735.4")
    os.makedirs(dd, exist_ok=True)
    with open(os.path.join(dd, "protein.faa"), "w") as fh:
        for pid, _, _, s in prots:
            fh.write(f">{pid} synthetic protein [Arabidopsis thaliana]\n" + "\n".join(s[i:i + 80] for i in
                                                                                    range(0, len(s), 80)) + "\n")
    with open(os.path.join(dd, "genomic.gff"), "w") as fh:
        fh.write("##gff-version 3\n")
        for i, (pid, agi, how, s) in enumerate(prots):
            tag = f"locus_tag={agi};" if how == "locus_tag" else ""
            fh.write(f"NC_00307{i % 5}.1\tRefSeq\tgene\t{1000 * i + 1}\t{1000 * i + 900}\t.\t+\t.\t"
                     f"ID=gene-{agi};{tag}gene_biotype=protein_coding\n")
            fh.write(f"NC_00307{i % 5}.1\tRefSeq\tCDS\t{1000 * i + 1}\t{1000 * i + 900}\t.\t+\t0\t"
                     f"ID=cds-{pid};Parent=rna-NM_{i};Dbxref=TAIR:{agi},GenBank:{pid};Name={pid};gbkey=CDS;{tag}"
                     f"product=synthetic;protein_id={pid}\n")
    return d, dict(h31=h31, cenh3=cenh3, ndc80=ndc80, hfd_start=80)


def build(root, seed):
    rng = random.Random(seed)
    adir, ap = arabidopsis(rng, root)
    for fn in ("gene_scan.csv", "gene_scan_species_tree.txt", "annotation.csv"):
        os.makedirs(os.path.join(root, "config"), exist_ok=True)
        shutil.copy(os.path.join(REPO, "config", fn), os.path.join(root, "config", fn))
    with open(os.path.join(root, "config", "gene_scan.csv"), newline="") as fh:
        species = [r["species_id"] for r in csv.DictReader(fh) if r["species_id"].strip()]
    anc, members, prot = {}, {}, {}           # family -> ancestor; family -> {sp: [gene]}; (sp, gene) -> protein
    holo5, holo7 = {"Morus_notabilis"}, {"Drosera_paradoxa", "Drosera_scorpioides"}

    def add(fam, sp, p, gid=None):
        gid = gid or f"{sp[:3]}{sp.split('_')[1][:3]}_{fam}" + (".t1" if sp == "Drosera_binata" else "")
        members.setdefault(fam, {}).setdefault(sp, []).append(gid)
        prot[(sp, gid)] = p
        return gid

    controls = [f"C{i:02d}" for i in range(1, 21)]
    for c in controls:
        anc[c] = "M" + "".join(rng.choice(AA) for _ in range(rng.randint(250, 450)))
        for sp in species:
            add(c, sp, mutate(rng, anc[c], 0.10))
    lost = {"F01": holo5 | holo7, "F02": holo5, "F03": holo5, "F04": holo7, "F05": holo5, "F06": holo5,
            "F07": holo5, "F08": holo5, "F09": holo7}
    for f, gone in lost.items():
        anc[f] = "M" + "".join(rng.choice(AA) for _ in range(rng.randint(300, 420)))
        for sp in species:
            if sp not in gone:
                add(f, sp, mutate(rng, anc[f], 0.10))
    far = {"F10": holo5, "F11": holo5}                            # outgroup copies too far for miniprot
    for f in sorted(far):
        anc[f] = "M" + "".join(rng.choice(AA) for _ in range(rng.randint(300, 420)))
        for sp in species:
            if sp == "Morus_alba":
                add(f, sp, mutate(rng, anc[f], 0.10))
            elif sp != "Morus_notabilis":
                add(f, sp, mutate(rng, anc[f], 0.75))
    anc["P07"] = mutate(rng, anc["F07"], 0.50)                    # F07's paralog family (not in rice, so it
    for sp in species:                                             # cannot be drawn as a control family)
        if sp != "Oryza_sativa":
            add("P07", sp, mutate(rng, anc["P07"], 0.10))
    split_gene = add("S08", "Morus_notabilis", mutate(rng, anc["F08"], 0.10), "Mornot_split08")  # case 9

    # OrthoFinder tables and proteomes
    res = os.path.join(root, "results", "comparative", "gene_scan", "orthofinder", "Results_scan", "Orthogroups")
    os.makedirs(res, exist_ok=True)
    fams = sorted(f for f in members if f != "S08")
    with open(os.path.join(res, "Orthogroups.tsv"), "w") as fh:
        fh.write("\t".join(["Orthogroup"] + species) + "\n")
        for f in fams:
            fh.write("\t".join([f] + [", ".join(members[f].get(sp, [])) for sp in species]) + "\n")
    with open(os.path.join(res, "Orthogroups_UnassignedGenes.tsv"), "w") as fh:
        fh.write("\t".join(["Orthogroup"] + species) + "\n")
        fh.write("\t".join(["S08"] + [split_gene if sp == "Morus_notabilis" else "" for sp in species]) + "\n")
    pd = os.path.join(root, "results", "comparative", "gene_scan", "orthofinder_input")
    os.makedirs(pd, exist_ok=True)
    for sp in species:
        with open(os.path.join(pd, f"{sp}.fa"), "w") as fh:
            for (s, g), p in prot.items():
                if s == sp:
                    fh.write(f">{g}\n{p}\n")

    # scan_events-style tables
    an = os.path.join(root, "analysis", "main")
    os.makedirs(an, exist_ok=True)
    with open(os.path.join(an, "transitions.tsv"), "w") as fh:
        fh.write("transition\tholo\tsister\tpair_node\tstem_sister\n")
        fh.write("T5\tMorus_notabilis\tMorus_alba\tN9\tFragaria_vesca_T2T\n")
        fh.write("T7\tDrosera_paradoxa,Drosera_scorpioides\tDrosera_binata\tN2\tDrosera_capensis\n")
    with open(os.path.join(an, "candidates.tsv"), "w") as fh:
        fh.write("family\tk_holo\tholo_lost_in\tk_mono\tmono_lost_in\tn_informative\tconserved_in_mono\tmembers\n")
        for f, gone in list(lost.items()) + list(far.items()):
            ts = ",".join(t for t, h in (("T5", holo5), ("T7", holo7)) if h <= gone)
            fh.write(f"{f}\t{len(ts.split(','))}\t{ts}\t0\t\t7\t1\t\n")
    with open(os.path.join(an, "genes.tsv"), "w") as fh:
        fh.write("\t".join(["family", "n_genes", "n_species"] + [f"n_{sp}" for sp in species]) + "\n")
        for f in fams:
            n = [len(members[f].get(sp, [])) for sp in species]
            fh.write("\t".join([f, str(sum(n)), str(sum(1 for x in n if x))] + [str(x) for x in n]) + "\n")
    with open(os.path.join(root, "config", "gene_scan_analysis.yaml"), "w") as fh:
        fh.write("orthofinder: results/comparative/gene_scan/orthofinder/Results_scan\nroles: config/gene_scan.csv\n"
                 "species_tree: config/gene_scan_species_tree.txt\nout: analysis\n"
                 "candidate_tier: {min_holo_losses: 3, max_mono_losses: 1}\n")

    # genomes: annotated genes carry their OrthoFinder ids; planted copies as listed in the docstring
    def own(sp, f, strand=None):                       # GFF3 gene id; D. binata's proteome uses its .t1 transcript
        g = members[f][sp][0]
        return (gene_dna(rng, prot[(sp, g)]), strand or rng.choice("+-"), g[:-3] if g.endswith(".t1") else g)

    def hap2(sp, f):                                   # the other haplotype's copy: annotated, not in OrthoFinder
        g = members[f][sp][0]
        return (gene_dna(rng, prot[(sp, g)]), rng.choice("+-"), g.replace("_", "_h2_").replace(".t1", ""))

    def copy_of(f, **kw):                              # a holo copy of family f at the usual 10% from the ancestor
        return gene_dna(rng, mutate(rng, anc[f], 0.10), **kw)

    def layout(sp, items):                             # + NDC80 and two H3 genes; CENH3 (not in D. scorpioides)
        pre = f"{sp[:3]}{sp.split('_')[1][:3]}"          # placed right before H3a, 3-8 kb away
        h3 = [(gene_dna(rng, "MARTKQTARKST" + mutate(rng, "M" + ap["h31"][12:], 0.02)[1:]), rng.choice("+-"),
               f"{pre}_H3{x}") for x in "ab"]
        items = items + [(gene_dna(rng, mutate(rng, ap["ndc80"], 0.25)), rng.choice("+-"), f"{pre}_NDC80"), h3[1]]
        pair = [h3[0]]
        if sp != "Drosera_scorpioides":
            c = ap["cenh3"]
            pair.insert(0, (gene_dna(rng, mutate(rng, c[:ap["hfd_start"]], 0.35) +
                                     mutate(rng, "M" + c[ap["hfd_start"]:], 0.05)[1:]), rng.choice("+-"),
                            f"{pre}_CENH3"))   # closer than an Arabidopsis query to most plants: at ~68% identity
            #                                    miniprot missed this 176-aa gene once its introns were in (seed 24)
        rng.shuffle(items)
        return items[:3] + pair + items[3:]

    ctl = lambda sp: [own(sp, c) for c in controls]   # noqa: E731
    mnot = layout("Morus_notabilis", ctl("Morus_notabilis") + [
        (copy_of("F02"), "+", None), (copy_of("F05", frameshift=True), "-", None),
        (copy_of("F06", start_frac=0.55), "+", None), own("Morus_notabilis", "P07"), (copy_of("F10"), "-", None),
        (gene_dna(rng, prot[("Morus_notabilis", split_gene)]), "-", split_gene)])
    k = len(mnot) // 2
    write_genome(rng, "Morus_notabilis", {"chr1_collapsed": mnot[:k], "chr2_collapsed": mnot[k:]},
                 {"scaffold_9001": [(copy_of("F03"), "+", None)], "chr1_h2": 400000}, root)
    malba = layout("Morus_alba", ctl("Morus_alba") + [own("Morus_alba", f) for f in ("F01", "F02", "F03", "F05",
                                                                                      "F06", "F07", "F08", "P07",
                                                                                      "F10", "F11")])
    k = len(malba) // 2
    write_genome(rng, "Morus_alba", {"chr1_collapsed": malba[:k], "chr2_collapsed": malba[k:]}, "copy", root)
    for sp, extra_items in (("Drosera_paradoxa", [(copy_of("F04"), "+", "Dpa_h2_F04")]),
                            ("Drosera_scorpioides", [(copy_of("F09", stop=True), "+", None)]),
                            ("Drosera_binata", [own("Drosera_binata", f) for f in ("F01", "F04", "F09")])):
        h1 = layout(sp, ctl(sp) + (extra_items if sp != "Drosera_paradoxa" else []))
        h2 = [hap2(sp, c) for c in controls[:10]] + (extra_items if sp == "Drosera_paradoxa" else [])
        write_genome(rng, sp, {"chr1_hap1": h1[: len(h1) // 2], "chr2_hap1": h1[len(h1) // 2:], "chr1_hap2": h2},
                     {"ptg000123l": []}, root)
    return adir


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--miniprot", default=shutil.which("miniprot"))
    ap.add_argument("--keep")
    ap.add_argument("--seed", type=int, default=11)
    a = ap.parse_args()
    if not a.miniprot:
        sys.exit("no miniprot: give --miniprot")
    root = a.keep or tempfile.mkdtemp(prefix="scan_genome_check_test_")
    if a.keep:
        shutil.rmtree(root, ignore_errors=True)
        os.makedirs(root)
    adir = build(root, a.seed)
    fails = []

    def check(ok, msg):
        print(("PASS  " if ok else "FAIL  ") + msg, flush=True)
        if not ok:
            fails.append(msg)

    def run(*args):
        p = subprocess.run([sys.executable, SCRIPT] + list(args) + ["--config", "config/gene_scan_analysis.yaml"],
                           cwd=root, capture_output=True, text=True)
        if p.returncode != 0:
            print(p.stdout[-3000:], p.stderr[-3000:])
            sys.exit(f"FAIL: scan_genome_check.py {args[0]} exited {p.returncode}")
        return p.stdout

    out = run("prepare", "--arabidopsis", adir)
    check("checked for being a copy" in out, "prepare notes the extra files larger than half of _chr.fa")
    q = list(csv.DictReader(open(os.path.join(root, "analysis", "genome_check", "queries.tsv")), delimiter="\t"))
    nq = {(r["kind"], r["family"]): r["gene"] for r in q if r["kind"] in ("named", "competitor")}
    n_comp = sum(1 for r in q if r["kind"] == "competitor")
    check(nq.get(("named", "CENH3")) == "NP_100001.1" and nq.get(("named", "NDC80")) == "NP_100002.1" and n_comp == 2
          and all(len(r["targets"].split(",")) == 5 for r in q if r["kind"] in ("named", "competitor")),
          f"named controls: CENH3 by locus tag, NDC80's longer isoform, 2 distinct H3s, all 5 genomes ({nq}, {n_comp})")
    og = {t: [r["species"] for r in q if r["transition"] == t and r["role"] == "outgroup" and r["family"] == "F01"]
          for t in ("T5", "T7")}
    check(og["T5"] == ["Fragaria_vesca_T2T", "Nepenthes_gracilis"] and og["T7"] == ["Drosera_capensis",
                                                                                      "Dionaea_muscipula"],
          f"outgroup queries from the nearest outside species with the family ({og})")
    for sp in GENOMES:
        run("search", "--species", sp, "--threads", "2", "--miniprot", a.miniprot)
    done = open(os.path.join(root, "analysis", "genome_check", "hits", "Morus_alba.done")).read()
    check("skipped" in done and "a copy" in done, f"search skips M. alba's copied _debris.fa ({done.split(chr(9))[-1].strip()})")
    done = open(os.path.join(root, "analysis", "genome_check", "hits", "Morus_notabilis.done")).read()
    check("searched" in done, f"search keeps M. notabilis' _debris.fa, larger than _chr.fa but no copy "
                              f"({done.split(chr(9))[-1].strip()})")
    out = run("call")
    print("\n".join("      " + x for x in out.splitlines()))
    calls = {(r["family"], r["holo_species"]): r for r in
             csv.DictReader(open(os.path.join(root, "analysis", "genome_check", "calls.tsv")), delimiter="\t")}
    want = {("F01", "Morus_notabilis"): "loss holds", ("F01", "Drosera_paradoxa"): "loss holds",
            ("F01", "Drosera_scorpioides"): "loss holds", ("F02", "Morus_notabilis"): "loss rejected",
            ("F03", "Morus_notabilis"): "loss rejected", ("F04", "Drosera_paradoxa"): "loss rejected",
            ("F04", "Drosera_scorpioides"): "loss holds", ("F05", "Morus_notabilis"): "remnant",
            ("F06", "Morus_notabilis"): "remnant", ("F07", "Morus_notabilis"): "loss holds",
            ("F08", "Morus_notabilis"): "check gene tree", ("F09", "Drosera_paradoxa"): "loss holds",
            ("F09", "Drosera_scorpioides"): "remnant", ("F10", "Morus_notabilis"): "loss rejected",
            ("F11", "Morus_notabilis"): "loss holds"}
    for key, v in want.items():
        r = calls.get(key, {})
        check(r.get("verdict") == v, f"{key[0]} in {key[1]}: {v} (got {r.get('verdict')}: {r.get('reason')}; "
                                     f"identity {r.get('identity')} vs yardstick {r.get('yardstick')})")
    places = {k: calls[k]["place"] for k in [("F02", "Morus_notabilis"), ("F03", "Morus_notabilis"),
                                             ("F04", "Drosera_paradoxa")] if k in calls}
    check(places == {("F02", "Morus_notabilis"): "not annotated",
                     ("F03", "Morus_notabilis"): "not in input (unplaced)",
                     ("F04", "Drosera_paradoxa"): "not in input (annotated, not used)"},
          f"rejected copies placed as cases 8, 10, 10 ({list(places.values())})")
    sis = {k: calls[k]["reason"] for k in [("F10", "Morus_notabilis"), ("F11", "Morus_notabilis")] if k in calls}
    oth = [r["reason"] for k, r in calls.items() if k[0] not in ("F10", "F11") and r["reason"].startswith("sister")]
    check(len(sis) == 2 and all(x.startswith("sister query: ") for x in sis.values()) and not oth,
          f"F10 and F11 decided by the sister route, no other call ({list(sis.values())}, {len(oth)} others)")
    check(calls[("F05", "Morus_notabilis")]["call"] == "disrupted" and calls[("F06", "Morus_notabilis")]["call"]
          == "partial", "remnants called disrupted (frameshift) and partial (truncated)")
    fam = {r["family"]: r for r in
           csv.DictReader(open(os.path.join(root, "analysis", "genome_check", "families.tsv")), delimiter="\t")}
    check(fam["F01"]["verified_in"] == "T5,T7" and fam["F04"]["rejected_in"] == "T7" and fam["F09"]["verified_in"]
          == "T7" and fam["F08"]["check_tree_in"] == "T5", "family level: F01 verified twice, F04 rejected in T7 (one "
                                                           "holo species keeps it), F09 verified, F08 to check")
    ctl = list(csv.DictReader(open(os.path.join(root, "analysis", "genome_check", "controls.tsv")), delimiter="\t"))
    per = {}
    for r in ctl:
        per.setdefault(r["genome"], []).append(int(r["found"]))
    check(len(per) == 5 and all(sum(v) == len(v) for v in per.values()),
          f"controls found at their own gene in all five genomes ({ {k: f'{sum(v)}/{len(v)}' for k, v in per.items()} })")
    nc = {(r["genome"], r["control"]): r for r in
          csv.DictReader(open(os.path.join(root, "analysis", "genome_check", "named_controls.tsv")), delimiter="\t")}
    pre = lambda sp: f"{sp[:3]}{sp.split('_')[1][:3]}"   # noqa: E731
    got = {k: (r["found"], r["gene"]) for k, r in nc.items()}
    exp = {(sp, n): ("1", f"{pre(sp)}_{n}") for sp in GENOMES for n in ("CENH3", "NDC80")}
    exp[("Drosera_scorpioides", "CENH3")] = ("0", "")
    check(got == exp, "CENH3 and NDC80 found at the planted genes; no CENH3 in D. scorpioides " +
          str({k: v for k, v in got.items() if exp.get(k) != v} or "(all as planted)"))
    hd = os.path.join(root, "analysis", "genome_check", "hits")
    cq = next(r["query"] for r in q if r["kind"] == "named" and r["family"] == "CENH3")
    per_pass = {}
    for suffix, label in (("", "200 kb"), (".g10k", "10 kb"), (".g2k", "2 kb")):
        n = 0
        for sp in GENOMES:
            if sp == "Drosera_scorpioides":
                continue
            g3 = os.path.join(root, "results", sp, "annotation", "final", f"{sp}.final.gff3")
            gs, ge = next((int(x.split("\t")[3]), int(x.split("\t")[4])) for x in open(g3)
                          if "\tgene\t" in x and x.rstrip().endswith("_CENH3"))
            ids, hit = set(), False
            for x in open(os.path.join(hd, f"{sp}.chr{suffix}.gff")):
                f = x.rstrip("\n").split("\t")
                if len(f) < 9:
                    continue
                if f[2] == "mRNA" and f"Target={cq} " in f[8]:
                    ids.add(f[8].split("ID=")[1].split(";")[0])
                elif f[2] == "CDS" and f[8].split("Parent=")[-1].split(";")[0] in ids:
                    hit = hit or (gs <= int(f[4]) and int(f[3]) <= ge)
            n += hit
        per_pass[label] = n
    print("      planted CENH3 aligned, of 4 genomes: " + ", ".join(f"{v} by the {k} pass" for k, v in per_pass.items()))
    sc = nc[("Drosera_scorpioides", "CENH3")]
    check(int(sc["h3_loci_set_aside"]) >= 1, f"D. scorpioides: CENH3-query hits on H3 genes set aside "
                                             f"({sc['h3_loci_set_aside']}), so H3 is not taken for CENH3")
    check("too far from Arabidopsis" in out and calls[("F09", "Drosera_scorpioides")]["verdict"] == "remnant",
          "D. scorpioides: CENH3 flagged as not found; its calls stand")
    before_dp = {k: r["verdict"] for k, r in calls.items() if k[1] == "Drosera_paradoxa"}

    # the same calls with M. notabilis' control alignments removed: its calls must turn undetermined
    ctl_q = {r["query"] for r in q if r["kind"] == "control"}
    for fn in ("Morus_notabilis.chr.gff", "Morus_notabilis.chr.g10k.gff", "Morus_notabilis.chr.g2k.gff"):
        hits = os.path.join(root, "analysis", "genome_check", "hits", fn)
        keep = [x for x in open(hits) if not (x.split("\t")[2:3] == ["mRNA"] and
                                              x.split("Target=")[-1].split()[0] in ctl_q)]
        with open(hits, "w") as fh:
            fh.writelines(keep)
    run("call")
    calls = {(r["family"], r["holo_species"]): r for r in
             csv.DictReader(open(os.path.join(root, "analysis", "genome_check", "calls.tsv")), delimiter="\t")}
    mn = {r["verdict"] for k, r in calls.items() if k[1] == "Morus_notabilis"}
    dr = calls[("F04", "Drosera_paradoxa")]["verdict"]
    check(mn == {"undetermined"} and dr == "loss rejected",
          f"without its detection controls, every M. notabilis call is undetermined; other genomes unchanged ({mn}, {dr})")

    # and with D. paradoxa's named-control alignments removed: it is flagged, its calls stand
    nam_q = {r["query"] for r in q if r["kind"] == "named"}
    for fn in ("Drosera_paradoxa.chr.gff", "Drosera_paradoxa.chr.g10k.gff", "Drosera_paradoxa.chr.g2k.gff"):
        hits = os.path.join(root, "analysis", "genome_check", "hits", fn)
        keep = [x for x in open(hits) if not (x.split("\t")[2:3] == ["mRNA"] and
                                              x.split("Target=")[-1].split()[0] in nam_q)]
        with open(hits, "w") as fh:
            fh.writelines(keep)
    out = run("call")
    calls = {(r["family"], r["holo_species"]): r for r in
             csv.DictReader(open(os.path.join(root, "analysis", "genome_check", "calls.tsv")), delimiter="\t")}
    dp = {k: r["verdict"] for k, r in calls.items() if k[1] == "Drosera_paradoxa"}
    flagged = [x for x in out.splitlines() if x.strip().startswith("Drosera_paradoxa") and "CENH3 NOT FOUND" in x
               and "NDC80 NOT FOUND" in x]
    check(dp == before_dp and len(flagged) == 1, f"without CENH3 and NDC80, D. paradoxa is flagged and its calls stand "
                                                 f"({sorted(set(dp.values()))})")
    print(f"synthetic repository in {root}" + ("" if a.keep else " (temporary)"))
    if not a.keep:
        shutil.rmtree(root, ignore_errors=True)
    if fails:
        print(f"{len(fails)} FAILED")
        sys.exit(1)
    print("ALL PASS")


if __name__ == "__main__":
    main()
