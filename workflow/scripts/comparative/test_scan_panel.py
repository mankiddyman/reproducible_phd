#!/usr/bin/env python3
"""test_scan_panel.py -- scan_panel.py (plan step 5) on synthetic proteomes and genomes with the published kinetochore
changes planted (plan step "Test each script on planted events").

A small repository is written to a temporary directory with the scan's real config/gene_scan.csv, declared tree and
config/annotation.csv; proteomes for all 21 species; OrthoFinder tables; a synthetic Arabidopsis download; and genomes
with GFF3 for seven species: Ipomoea cairica, Cuscuta campestris and C. epithymum (T8), Chamaelirium luteum and
Chionographis japonica (T2), Oryza sativa, Juncus effusus. A test panel of 11 genes (14 Arabidopsis loci) and a test
copy of the positive controls are written to config/. Proteins are random sequences; each species' copy differs from
its ancestor at 10% of sites (RPS17 5%); genes are written as codons with one or two GT..AG introns.

Planted
  C. epithymum   KNL2 alpha and beta gone; BMF2, BMF3 gone; BMF1 only a C-terminal 30% fragment, not annotated;
                 MAD2 gone while its paralog REV7 (50% of sites changed, not on the panel) stays; CENP-C with an
                 internal deletion of 25%; KNL1 without its N-terminal 30%; MAD1 without its C-terminal 35% (the
                 three annotated as such); a second CENH3 copy, not annotated, 4-6 kb before the annotated one
  C. campestris  CENP-C with an internal deletion of 8% (still intact at the 90% threshold)
  Chamaelirium   KNL2 only as its C-terminal 30%, not annotated; NSL1 whose N-terminal 60% is a piece of BORCS6
                 (annotated as one protein); Borealin whose N-terminal 20% is a piece of RPS17
  Chionographis  Borealin with the same RPS17-derived N-terminus
  Ipomoea        NDC80 intact but not annotated (no member); CENP-C with a 5-kb intron (one locus, not two pieces)
  Oryza          NDC80 only as a copy with a frameshift, not annotated; the SPC25 gene model begins with the first
                 80 aa of another annotated protein (an extension or fused model: noted, not a chimera)
  Ipomoea (2)    CENH3's first 60 aa replaced by sequence found nowhere else (a fast-evolving tail: intact, noted)
  Juncus         10 of the 20 control families: fails the detection gate
  KNL2           the Arabidopsis alpha and beta copies differ from the ancestor at 70% of sites (fast-evolving), the
                 monocot KNL2 diverged from the eudicot alpha type at 45% before its own 10%: from Arabidopsis the
                 monocot copies are near the limit of detection, so round 2 (from eudicot members) is needed
  everywhere     CENH3 3-8 kb from an H3 gene whose fold is 90% like CENH3's; two Arabidopsis NSL1 loci (90% alike)
                 scored as one gene; SPC25 plain
Expected: every planted call; the positive controls pass; species without a genome are "not searched"; the figure is
drawn.
usage: python3 test_scan_panel.py [--miniprot PATH] [--diamond PATH] [--seed N] [--keep DIR]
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
SCRIPT = os.path.join(HERE, "scan_panel.py")
sys.path.insert(0, HERE)
from test_scan_genome_check import CODONS, revcomp, rnd_dna  # noqa: E402

# amino-acid background frequencies (%, Robinson & Robinson 1991, as used by BLAST): random sequences with uniform
# composition align by chance far more often than real proteins, so local alignments run on into unrelated parts
BG = dict(A=7.8, R=5.1, N=4.5, D=5.4, C=1.9, Q=4.3, E=6.3, G=7.4, H=2.6, I=6.8, L=9.9, K=5.8, M=2.5, F=4.7, P=3.9,
          S=6.8, T=5.4, W=1.3, Y=3.2, V=7.3)
_AAS, _W = list(BG), [BG[a] for a in BG]


def mutate(rng, prot, rate):
    """each residue but the first replaced with probability rate, by a residue drawn from the background"""
    p = list(prot)
    for i in range(1, len(p)):
        if rng.random() < rate:
            x = p[i]
            while x == p[i]:
                x = rng.choices(_AAS, _W)[0]
            p[i] = x
    return "".join(p)

GEN = ["Ipomoea_cairica", "Cuscuta_campestris", "Cuscuta_epithymum", "Chamaelirium_luteum", "Chionographis_japonica",
       "Oryza_sativa", "Juncus_effusus", "Luzula_sylvatica", "Carex_sylvatica", "Fragaria_vesca_T2T", "Morus_alba",
       "Nepenthes_gracilis"]
MONOCOTS = {"Chionographis_japonica", "Chamaelirium_luteum", "Oryza_sativa", "Juncus_effusus", "Luzula_sylvatica",
            "Luzula_pallescens", "Carex_sylvatica", "Rhynchospora_breviuscula"}
PANEL = [("CENH3", "AT1G01370", "CENH3 loading"), ("KNL2", "AT5G02520", "CENH3 loading"),
         ("KNL2", "AT1G58210", "CENH3 loading"), ("BMF1", "AT2G20635", "SAC"), ("BMF2", "AT2G33560", "SAC"),
         ("BMF3", "AT5G05510", "SAC"), ("MAD2", "AT3G25980", "SAC"), ("CENP-C", "AT1G15660", "CCAN"),
         ("KNL1", "AT2G04235", "KMN"), ("MAD1", "AT5G49880", "SAC"), ("NSL1", "AT4G00525", "KMN"),
         ("NSL1", "AT1G01715", "KMN"), ("Borealin", "AT4G39630", "CPC"), ("NDC80", "AT3G54630", "KMN"),
         ("SPC25", "AT3G48210", "KMN")]
EXPECTED = """species,unit,expected,source,note
Cuscuta_epithymum,KNL2,absent,test,
Cuscuta_epithymum,BMF1,remnant,test,
Cuscuta_epithymum,BMF2,absent,test,
Cuscuta_epithymum,BMF3,absent,test,
Cuscuta_epithymum,MAD2,absent,test,
Cuscuta_epithymum,CENP-C,truncated,test,
Cuscuta_epithymum,KNL1,truncated,test,
Cuscuta_epithymum,MAD1,truncated,test,
Cuscuta_epithymum,CENH3,copies>=2,test,
Cuscuta_epithymum,NDC80,not tested,test,not in the paper: no expectation and left out of *core
Cuscuta_epithymum,*core,present,test,
Cuscuta_campestris,*core,present,test,
Chamaelirium_luteum,KNL2,remnant,test,
Chamaelirium_luteum,NSL1,chimeric N-terminus,test,
Chamaelirium_luteum,Borealin,chimeric N-terminus,test,
Chamaelirium_luteum,*core,present,test,
Chionographis_japonica,Borealin,chimeric N-terminus,test,
Chionographis_japonica,*core,present,test,
"""


def gene_dna(rng, prot, frameshift=False, intron=None):
    """protein -> genomic sequence with 1-2 plant-like introns (or one of the given length); optionally a 1-nt
    insertion half-way (introns kept >= 45 nt from it, as in test_scan_genome_check.py)"""
    cds = "".join(rng.choice(CODONS[a]) for a in prot) + "TAA"
    clear = []
    if frameshift:
        k = len(cds) // 2 + 1
        cds = cds[:k] + "A" + cds[k:]
        clear.append(k)
    n_ex = 2 if intron else rng.choice([2, 3])
    cuts = sorted(rng.sample([i for i in range(60, len(cds) - 60) if all(abs(i - k) > 45 for k in clear)], n_ex - 1))
    ex = [cds[i:j] for i, j in zip([0] + cuts, cuts + [len(cds)])]
    out = ex[0]
    for e in ex[1:]:
        out += "GTAAGT" + rnd_dna(rng, (intron or rng.randint(80, 400)) - 15) + "TTTTTGCAG" + e
    return out


def write_genome(rng, sp, items, root):
    """items: [(dna, strand, gene id or None, [tight])]; a tight item follows the previous one after 3-6 kb"""
    d = os.path.join(root, "results", sp, "assembly_final", "external_collapsed")
    os.makedirs(d, exist_ok=True)
    half = len(items) // 2
    while half < len(items) and len(items[half]) > 3:              # do not split a tight pair
        half += 1
    gff, text = ["##gff-version 3"], []
    for name, chunk in (("chr1", items[:half]), ("chr2", items[half:])):
        parts, pos = [], 0
        for it in chunk:
            dna, strand, gid = it[:3]
            filler = rnd_dna(rng, rng.randint(3000, 6000) if len(it) > 3 else rng.randint(9000, 14000))
            parts.append(filler)
            pos += len(filler)
            s = dna if strand == "+" else revcomp(dna)
            parts.append(s)
            if gid:
                gff.append(f"{name}\tsim\tgene\t{pos + 1}\t{pos + len(s)}\t.\t{strand}\t.\tID={gid}")
                gff.append(f"{name}\tsim\tmRNA\t{pos + 1}\t{pos + len(s)}\t.\t{strand}\t.\tID={gid}.t1;Parent={gid}")
            pos += len(s)
        parts.append(rnd_dna(rng, 5000))
        text.append(f">{name}\n" + "".join(parts) + "\n")
    with open(os.path.join(d, f"{sp}_chr.fa"), "w") as fh:
        fh.write("".join(text))
    gd = os.path.join(root, "results", sp, "annotation", "final")
    os.makedirs(gd, exist_ok=True)
    with open(os.path.join(gd, f"{sp}.final.gff3"), "w") as fh:
        fh.write("\n".join(gff) + "\n")


def build(root, seed):
    rng = random.Random(seed)
    rnd = lambda n: "".join(rng.choices(_AAS, _W, k=n))   # noqa: E731
    for fn in ("gene_scan.csv", "gene_scan_species_tree.txt", "annotation.csv"):
        os.makedirs(os.path.join(root, "config"), exist_ok=True)
        shutil.copy(os.path.join(REPO, "config", fn), os.path.join(root, "config", fn))
    with open(os.path.join(root, "config", "gene_scan.csv"), newline="") as fh:
        species = [r["species_id"] for r in csv.DictReader(fh) if r["species_id"].strip()]
    with open(os.path.join(root, "config", "gene_scan_panel.csv"), "w") as fh:
        fh.write("unit,agi,arabidopsis_name,complex,set,note\n")
        fh.write("".join(f"{u},{a},{u},{c},core,\n" for u, a, c in PANEL))
    with open(os.path.join(root, "config", "gene_scan_panel_controls.csv"), "w") as fh:
        fh.write(EXPECTED)

    # ancestors
    A, B = rnd(300), rnd(300)
    hfd = rnd(95)
    # CENH3's histone fold clearly apart from H3's, as in plants, yet close enough for the H3 genes to compete for its
    # queries
    anc = dict(cenh3="M" + rnd(79) + mutate(rng, "M" + hfd, 0.30)[1:], h31="MARTKQTARKST" + rnd(29) + hfd,
               knl2a="M" + A[1:] + B, knl2b=mutate(rng, "M" + A[1:] + B, 0.5),
               mad2="M" + rnd(209), cenpc="M" + rnd(699), knl1="M" + rnd(899), mad1="M" + rnd(599),
               nsl1="M" + rnd(139), borealin="M" + rnd(239), ndc80="M" + rnd(559), spc25="M" + rnd(229),
               rps17="M" + rnd(139), borcs6="M" + rnd(199))
    anc["knl2m"] = mutate(rng, anc["knl2a"], 0.45)
    bmf = "M" + rnd(449)
    for x in ("bmf1", "bmf2", "bmf3"):
        anc[x] = mutate(rng, bmf, 0.45)
    anc["rev7"] = mutate(rng, anc["mad2"], 0.50)
    anc["h33"] = "".join(("W" if c != "W" else "Y") if i in (31, 87, 89, 90) else c for i, c in enumerate(anc["h31"]))
    controls = {f"C{i:02d}": "M" + rnd(rng.randint(249, 449)) for i in range(1, 21)}

    # Arabidopsis
    at = {"AT1G01370": mutate(rng, anc["cenh3"], 0.10), "AT5G02520": mutate(rng, anc["knl2a"], 0.70),
          "AT1G58210": mutate(rng, anc["knl2b"], 0.70), "AT2G20635": mutate(rng, anc["bmf1"], 0.10),
          "AT2G33560": mutate(rng, anc["bmf2"], 0.10), "AT5G05510": mutate(rng, anc["bmf3"], 0.10),
          "AT3G25980": mutate(rng, anc["mad2"], 0.10), "AT1G15660": mutate(rng, anc["cenpc"], 0.10),
          "AT2G04235": mutate(rng, anc["knl1"], 0.10), "AT5G49880": mutate(rng, anc["mad1"], 0.10),
          "AT4G00525": mutate(rng, anc["nsl1"], 0.10), "AT4G39630": mutate(rng, anc["borealin"], 0.10),
          "AT3G54630": mutate(rng, anc["ndc80"], 0.10), "AT3G48210": mutate(rng, anc["spc25"], 0.10),
          "AT1G09200": anc["h31"], "AT3G27360": anc["h31"], "AT4G40030": anc["h33"],
          "AT1G16590": mutate(rng, anc["rev7"], 0.10), "AT3G10610": mutate(rng, anc["rps17"], 0.05),
          "AT2G37950": mutate(rng, anc["borcs6"], 0.10)}
    at["AT1G01715"] = mutate(rng, at["AT4G00525"], 0.08)
    for i in range(30):
        at[f"AT5G{11010 + 10 * i:05d}"] = "M" + rnd(rng.randint(150, 600))
    names = {"AT3G10610": "40S ribosomal protein S17-like", "AT2G37950": "BLOC-1-related complex subunit 6-like"}
    adir = os.path.join(root, "external_genomes", "_queries", "Arabidopsis_thaliana_GCF_000001735.4")
    dd = os.path.join(adir, "ncbi_dataset", "data", "GCF_000001735.4")
    os.makedirs(dd, exist_ok=True)
    prots = [(f"NP_{i + 100001}.1", agi, s) for i, (agi, s) in enumerate(sorted(at.items()))]
    prots.append(("NP_199999.1", "AT3G54630", at["AT3G54630"][:400]))          # a shorter isoform of NDC80
    with open(os.path.join(dd, "protein.faa"), "w") as fh:
        for pid, agi, s in prots:
            fh.write(f">{pid} {names.get(agi, 'synthetic protein')} [Arabidopsis thaliana]\n" +
                     "\n".join(s[i:i + 80] for i in range(0, len(s), 80)) + "\n")
    with open(os.path.join(dd, "genomic.gff"), "w") as fh:
        fh.write("##gff-version 3\n")
        for i, (pid, agi, s) in enumerate(prots):
            fh.write(f"NC_00307{i % 5}.1\tRefSeq\tCDS\t{1000 * i + 1}\t{1000 * i + 900}\t.\t+\t0\t"
                     f"ID=cds-{pid};Parent=rna-NM_{i};Dbxref=TAIR:{agi},GenBank:{pid};gbkey=CDS;locus_tag={agi};"
                     f"protein_id={pid}\n")

    # species copies
    members, prot, fam_of = {}, {}, {}                 # family -> {sp: [gene]}; (sp, gene) -> protein

    def add(fam, sp, p, gid):
        members.setdefault(fam, {}).setdefault(sp, []).append(gid)
        prot[(sp, gid)] = p
        return gid

    copies = {}                                         # (sp, key) -> protein copy (also for unannotated genes)
    for sp in species:
        code = sp[:3] + sp.split("_")[1][:3]
        mono = sp in MONOCOTS
        cp = {k: mutate(rng, v, 0.05 if k == "rps17" else 0.10) for k, v in anc.items()
              if k not in ("knl2a", "knl2b", "knl2m", "h31", "h33")}
        if mono:
            cp["knl2"] = mutate(rng, anc["knl2m"], 0.10)
            # each monocot's CENH3 tail is its own (hypervariable, as in real CENH3s); the histone fold is shared
            cp["cenh3"] = "M" + rnd(rng.randint(50, 90)) + mutate(rng, "M" + anc["cenh3"][80:], 0.05)[1:]
            # monocot KNL1 without the eudicot N-terminal extension: naturally a third shorter, not truncated (on the
            # first real run a length yardstick from 8 eudicots and 3 monocots measured monocots against eudicots)
            cp["knl1"] = "M" + cp["knl1"][281:]
        else:
            cp["knl2"], cp["knl2b"] = mutate(rng, anc["knl2a"], 0.10), mutate(rng, anc["knl2b"], 0.10)
        if sp == "Cuscuta_epithymum":
            for k in ("knl2", "knl2b", "bmf2", "bmf3", "mad2"):
                cp.pop(k)
            copies[(sp, "bmf1_fragment")] = cp.pop("bmf1")[-135:]
            cp["cenpc"] = cp["cenpc"][:350] + cp["cenpc"][525:]
            cp["knl1"] = "M" + cp["knl1"][270:]
            cp["mad1"] = cp["mad1"][:390]
            copies[(sp, "cenh3_2")] = mutate(rng, cp["cenh3"], 0.05)
        if sp == "Cuscuta_campestris":
            cp["cenpc"] = cp["cenpc"][:400] + cp["cenpc"][456:]
        if sp == "Chamaelirium_luteum":
            copies[(sp, "knl2_fragment")] = cp.pop("knl2")[-180:]
            copies[(sp, "knl1_genome")] = cp.pop("knl1")        # KNL1 there but not annotated (as on the real run)
            cp["nsl1"] = cp["borcs6"][:84] + cp["nsl1"][84:]
        if sp in ("Chamaelirium_luteum", "Chionographis_japonica"):        # Kuo's donor: 50 aa; 60 here, as a chance
            cp["borealin"] = cp["rps17"][:60] + cp["borealin"][60:]       # extension can eat up to ~20 of them
        if sp in ("Ipomoea_cairica", "Oryza_sativa"):
            copies[(sp, "ndc80_genome")] = cp.pop("ndc80")
        if sp == "Ipomoea_cairica":                      # a fast-evolving tail: no donor, not a chimera
            cp["cenh3"] = "M" + rnd(59) + cp["cenh3"][60:]
        if sp == "Oryza_sativa":                         # a gene model fused to the start of another protein
            extra = "M" + rnd(79)
            add("fused_partner", sp, extra + rnd(150), f"{code}_partner")
            cp["spc25"] = extra + cp["spc25"]
        for k, p in cp.items():
            # the monocots' CENH3s form an orthogroup of their own (as on the real run, where none was a member)
            fam = "cenh3_mono" if k == "cenh3" and mono else {"knl2b": "knl2"}.get(k, k)
            add(fam, sp, p, f"{code}_{k}")
            copies[(sp, k)] = p
        add("h3", sp, "MARTKQTARKST" + mutate(rng, "M" + anc["h31"][12:], 0.02)[1:], f"{code}_H3a")
        add("h3", sp, "MARTKQTARKST" + mutate(rng, "M" + anc["h33"][12:], 0.02)[1:], f"{code}_H3b")
        for c, s in controls.items():
            add(c, sp, mutate(rng, s, 0.10), f"{code}_{c}")
        for i in range(30):
            add(f"single_{sp}_{i}", sp, "M" + rnd(rng.randint(150, 500)), f"{code}_rand{i}")

    # OrthoFinder tables and proteomes (random proteins unassigned)
    res = os.path.join(root, "results", "comparative", "gene_scan", "orthofinder", "Results_scan", "Orthogroups")
    os.makedirs(res, exist_ok=True)
    fams = [f for f in members if not f.startswith("single_")]
    with open(os.path.join(res, "Orthogroups.tsv"), "w") as fh:
        fh.write("\t".join(["Orthogroup"] + species) + "\n")
        for i, f in enumerate(fams):
            og = f"OG{i:07d}"
            fam_of[f] = og
            fh.write("\t".join([og] + [", ".join(members[f].get(sp, [])) for sp in species]) + "\n")
    with open(os.path.join(res, "Orthogroups_UnassignedGenes.tsv"), "w") as fh:
        fh.write("\t".join(["Orthogroup"] + species) + "\n")
        for i, f in enumerate(f for f in members if f.startswith("single_")):
            sp = next(iter(members[f]))
            fh.write("\t".join([f"OG{9000000 + i:07d}"] + [members[f][sp][0] if x == sp else "" for x in species])
                     + "\n")
    pd = os.path.join(root, "results", "comparative", "gene_scan", "orthofinder_input")
    os.makedirs(pd, exist_ok=True)
    for sp in species:
        with open(os.path.join(pd, f"{sp}.fa"), "w") as fh:
            for (s, g), p in prot.items():
                if s == sp:
                    fh.write(f">{g}\n{p}\n")

    # genomes
    for sp in GEN:
        code = sp[:3] + sp.split("_")[1][:3]
        items = []
        for (s, g), p in prot.items():
            if s != sp or "_rand" in g or g.endswith(("_cenh3", "_H3a")):
                continue
            if sp == "Juncus_effusus" and any(g.endswith(f"_C{i:02d}") for i in range(11, 21)):
                continue
            intron = 5000 if (sp == "Ipomoea_cairica" and g.endswith("_cenpc")) else None
            items.append((gene_dna(rng, p, intron=intron), rng.choice("+-"), g))
        rng.shuffle(items)
        tight = []
        if sp == "Cuscuta_epithymum":
            tight.append((gene_dna(rng, copies[(sp, "cenh3_2")]), "+", None))
            items.append((gene_dna(rng, copies[(sp, "bmf1_fragment")]), "-", None))
        tight += [(gene_dna(rng, prot[(sp, f"{code}_cenh3")]), "+", f"{code}_cenh3", "tight"),
                  (gene_dna(rng, prot[(sp, f"{code}_H3a")]), rng.choice("+-"), f"{code}_H3a", "tight")]
        if sp == "Chamaelirium_luteum":
            items.append((gene_dna(rng, copies[(sp, "knl2_fragment")]), "+", None))
            items.append((gene_dna(rng, copies[(sp, "knl1_genome")]), "-", None))
        if sp == "Ipomoea_cairica":
            items.append((gene_dna(rng, copies[(sp, "ndc80_genome")]), "-", None))
        if sp == "Oryza_sativa":
            items.append((gene_dna(rng, copies[(sp, "ndc80_genome")], frameshift=True), "+", None))
        k = len(items) // 3
        write_genome(rng, sp, items[:k] + tight + items[k:], root)

    # transitions (step 2's table) and the analysis config
    an = os.path.join(root, "analysis", "main")
    os.makedirs(an, exist_ok=True)
    with open(os.path.join(an, "transitions.tsv"), "w") as fh:
        fh.write("transition\tholo\tsister\tpair_node\tstem_sister\n")
        fh.write("T2\tChionographis_japonica\tChamaelirium_luteum\tN1\tOryza_sativa\n")
        fh.write("T3\tLuzula_sylvatica,Luzula_pallescens\tJuncus_effusus\tN2\tOryza_sativa\n")
        fh.write("T8\tCuscuta_epithymum\tCuscuta_campestris\tN3\tIpomoea_cairica\n")
    with open(os.path.join(root, "config", "gene_scan_analysis.yaml"), "w") as fh:
        fh.write("orthofinder: results/comparative/gene_scan/orthofinder/Results_scan\nroles: config/gene_scan.csv\n"
                 "species_tree: config/gene_scan_species_tree.txt\nout: analysis\n"
                 "candidate_tier: {min_holo_losses: 3, max_mono_losses: 1}\n"
                 "figure_note: 'SYNTHETIC TEST DATA (test_scan_panel.py), not real genomes'\n")
    return adir


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--miniprot", default=shutil.which("miniprot"))
    ap.add_argument("--diamond", default=shutil.which("diamond"))
    ap.add_argument("--keep")
    ap.add_argument("--seed", type=int, default=11)
    a = ap.parse_args()
    if not a.miniprot or not a.diamond:
        sys.exit("give --miniprot and --diamond")
    root = a.keep or tempfile.mkdtemp(prefix="scan_panel_test_")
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
            sys.exit(f"FAIL: scan_panel.py {args[0]} exited {p.returncode}")
        return p.stdout

    pdir = os.path.join(root, "analysis", "panel")
    rd = lambda fn: list(csv.DictReader(open(os.path.join(pdir, fn)), delimiter="\t"))  # noqa: E731
    run("prepare", "--arabidopsis", adir, "--diamond", a.diamond, "--threads", "2")
    mem = rd("members.tsv")
    mono_knl2 = [r for r in mem if r["unit"] == "KNL2" and r["species"] in MONOCOTS]
    check(len(mono_knl2) == 7 and any(r["round"] == "2" for r in mono_knl2),
          f"monocot KNL2 (too far from the fast-evolving Arabidopsis KNL2s) is a member in the 7 monocots that keep "
          f"it, through round 2 from eudicot members (got {len(mono_knl2)}, rounds "
          f"{sorted(r['round'] for r in mono_knl2)})")
    chim_nsl1 = [r for r in mem if r["species"] == "Chamaelirium_luteum" and r["unit"] == "NSL1"]
    check(len(chim_nsl1) == 1, "Chamaelirium's chimeric NSL1 (60% BORCS6) is a member of NSL1, judged by its NSL1 part")
    rev7 = [r for r in mem if r["gene"].endswith("_rev7") or r["gene"].endswith(("_H3a", "_H3b"))]
    check(not rev7, "no REV7 or H3 protein is a member of MAD2 or CENH3")
    nsl = {r["species"] for r in mem if r["unit"] == "NSL1"}
    check(len(nsl) == 21, f"NSL1 (two Arabidopsis loci, one gene) has a member in all 21 species (got {len(nsl)})")
    q = rd("queries.tsv")
    near = [r for r in q if r["kind"] == "gene" and r["name"] == "MAD2" and r["role"] == "near"
            and "Cuscuta_epithymum" in r["targets"].split(",")]
    check(sorted(r["species"] for r in near) == ["Cuscuta_campestris", "Ipomoea_cairica"],
          f"C. epithymum's MAD2 references come from the 2 nearest species ({[r['species'] for r in near]})")
    kref = {r["species"] for r in rd("references.tsv") if r["target"] in ("Oryza_sativa", "Chionographis_japonica")
            and r["unit"] == "KNL1" and r["role"] == "near"}
    check(kref and kref <= MONOCOTS, f"monocot KNL1 (a third shorter than in eudicots) is full-length among "
                                     f"monocots: Oryza's and Chionographis' references are monocots ({sorted(kref)})")
    ref = [r for r in rd("references.tsv") if r["target"] == "Chionographis_japonica" and r["unit"] == "Borealin"
           and r["role"] == "outside"]
    check(ref and "Chamaelirium_luteum" not in [r["species"] for r in ref],
          "Chionographis' outside references skip its sister Chamaelirium (which shares the chimera)")

    for sp in GEN:
        run("search", "--species", sp, "--miniprot", a.miniprot, "--threads", "2")
    # copies the member search missed, as on the real runs: no monocot CENH3 is a member, and their orthogroup has
    # no member either (on the first run each copy vetoed its own locus; on the second, the CENH3 loci were outbid
    # by other monocots' unassigned CENH3s)
    mfile = os.path.join(pdir, "members.tsv")
    mrows = open(mfile).read().splitlines(True)
    with open(mfile, "w") as fh:
        fh.write("".join(x for x in mrows if not (x.split("\t")[0] in MONOCOTS and x.split("\t")[2] == "CENH3")))
    out = run("call", "--diamond", a.diamond, "--threads", "2")
    calls = {(r["species"], r["unit"]): r for r in rd("calls.tsv")}
    c = lambda sp, u: calls[(sp, u)]["call"]  # noqa: E731
    ep, cam, cha, chi = "Cuscuta_epithymum", "Cuscuta_campestris", "Chamaelirium_luteum", "Chionographis_japonica"
    check(c(ep, "KNL2") == "absent" and c(ep, "BMF2") == "absent" and c(ep, "BMF3") == "absent",
          f"C. epithymum: KNL2, BMF2, BMF3 absent ({c(ep, 'KNL2')}, {c(ep, 'BMF2')}, {c(ep, 'BMF3')})")
    check(c(ep, "BMF1") == "remnant", f"C. epithymum: the unannotated BMF1 fragment is a remnant ({c(ep, 'BMF1')})")
    check(c(ep, "MAD2") == "absent", f"C. epithymum: MAD2 absent although REV7 is found by its queries "
                                     f"({c(ep, 'MAD2')})")
    check(c(ep, "CENP-C") == "truncated" and "internal" in calls[(ep, "CENP-C")]["note"],
          f"C. epithymum: CENP-C truncated, internal ({c(ep, 'CENP-C')}: {calls[(ep, 'CENP-C')]['note']})")
    check(c(ep, "KNL1") == "truncated" and "N-terminal" in calls[(ep, "KNL1")]["note"],
          f"C. epithymum: KNL1 truncated, N-terminal ({calls[(ep, 'KNL1')]['note']})")
    check(c(ep, "MAD1") == "truncated" and "C-terminal" in calls[(ep, "MAD1")]["note"],
          f"C. epithymum: MAD1 truncated, C-terminal ({calls[(ep, 'MAD1')]['note']})")
    n_cenh3 = {sp: int(calls[(sp, "CENH3")]["copies_all"]) for sp in GEN if sp != "Juncus_effusus"}
    check(n_cenh3[ep] == 2 and all(v == 1 for k, v in n_cenh3.items() if k != ep),
          f"CENH3: 2 copies in C. epithymum (one not annotated), 1 elsewhere; H3 genes never counted ({n_cenh3})")
    check(c(cam, "CENP-C") == "intact", f"C. campestris: CENP-C with an 8% deletion is intact ({c(cam, 'CENP-C')})")
    mono_cenh3 = {sp: (c(sp, "CENH3"), calls[(sp, "CENH3")]["call_whole_reference"],
                       sorted({r["evidence"] for r in rd("loci.tsv") if r["species"] == sp and r["unit"] == "CENH3"}))
                  for sp in (chi, cha, "Oryza_sativa")}
    check(all(v[0] in ("intact", "truncated") and "genome" in v[2] for v in mono_cenh3.values()),
          f"monocot CENH3s that no member search found (their orthogroup has no member) are found at their genome "
          f"loci: neither their own copy nor another monocot's unassigned CENH3 decides the locus ({mono_cenh3})")
    rank = {"intact": 0, "truncated": 1, "remnant": 2, "absent": 3}
    lc = [r for r in rd("loci.tsv") if r["unit"] == "CENH3" and r["species"] in MONOCOTS]
    on_core = [(r["species"], r["status"], r["status_whole_reference"]) for r in lc if r["measured_on"] == "core"]
    n_ok = sum(st == "intact" for _, st, _ in on_core)
    check((not on_core or n_ok >= len(on_core) / 2)
          and all(rank[r["status"]] <= rank[r["status_whole_reference"]] for r in lc),
          f"monocot CENH3 loci measured on the conserved core are mostly intact (their tails are each species' own; "
          f"with 3 relatives a few tail residues can enter a core by chance), and none reads worse than on its whole "
          f"reference ({n_ok} of {len(on_core)} on a core intact: {on_core[:4]})")
    kc = calls[(cha, "KNL1")]
    check(kc["call"] == "intact" and kc["n_members"] == "0",
          f"Chamaelirium: KNL1 not annotated is found intact from the genome ({kc['call']})")
    sys.path.insert(0, HERE)
    import scan_panel as SP                       # the coverage of a core, and where its missing part lies
    h = dict(mseg=[(1, 100), (201, 300)], fs=0, st=0, aligned=200, qlen=300, qs=1, qe=300, ins=100)
    r1 = SP.struct_of(h, set(range(1, 101)) | set(range(201, 301)))
    r2 = SP.struct_of(h, set(range(1, 301)))
    r3 = SP.struct_of(dict(h, mseg=[(151, 300)]), set(range(1, 301)))
    check(r1[0] == 1.0 and r1[2] == [] and abs(r2[0] - 2 / 3) < 1e-9 and r2[2] == ["internal"]
          and r3[0] == 0.5 and r3[2] == ["N-terminal"],
          f"core coverage: a gap outside the core costs nothing, one inside it is internal, a late start N-terminal "
          f"({r1[:3:2]}, {r2[0]:.2f} {r2[2]}, {r3[0]:.2f} {r3[2]})")
    k1 = {sp: c(sp, "KNL1") for sp in (cha, chi, "Oryza_sativa")}
    check(all(v == "intact" for v in k1.values()), f"monocot KNL1, naturally shorter, is intact ({k1})")
    extra = {(r["species"], r["unit"]): int(r["extra_copies"]) for r in rd("calls.tsv") if r["extra_copies"] not in
             ("", "0")}
    base = {r["species"]: r["copies_baseline"] for r in rd("gate.tsv")}
    knl2_ab = {(sp, "KNL2"): 1 for sp in GEN if sp not in MONOCOTS and sp != ep}   # alpha- and beta-KNL2: one gene
    check(extra.get((ep, "CENH3")) == 1 and all(k == (ep, "CENH3") or extra[k] == knl2_ab.get(k) for k in extra)
          and set(base.values()) == {"1"},
          f"extra copies beyond the usual copies per gene (1 in every genome, from orthogroups present in all): C. "
          f"epithymum CENH3 +1, and nothing else but a eudicot's second KNL2 (beta) ({extra}, baselines "
          f"{sorted(set(base.values()))})")
    aside = rd("aside.tsv")
    self_hit = [r for r in aside if any(x.startswith(r["species"] + "|")
                                        for x in r["nearest_outside_genome"].split(","))]
    check(not self_hit, f"set-aside alignments are listed with their nearest protein outside their genome "
                        f"({len(aside)} rows, {len(self_hit)} naming their own genome)")
    unknown = sorted({x for r in aside for x in r["nearest_outside_genome"].split(",")
                      if x.split("|")[0] in MONOCOTS and x.endswith("_cenh3")})
    check(not unknown, f"no unassigned monocot CENH3 is anyone's nearest protein: only proteins of known identity "
                       f"(Arabidopsis, members, control families) decide a locus ({unknown[:3]})")
    check(c(cha, "KNL2") == "remnant", f"Chamaelirium: KNL2 3' fragment is a remnant ({c(cha, 'KNL2')})")
    check(c(cha, "NSL1") == "chimeric N-terminus" and "AT2G37950" in calls[(cha, "NSL1")]["note"],
          f"Chamaelirium: NSL1 chimeric, donor the BORCS6-like AT2G37950 ({calls[(cha, 'NSL1')]['note']})")
    for sp in (cha, chi):
        check(c(sp, "Borealin") == "chimeric N-terminus" and "AT3G10610" in calls[(sp, "Borealin")]["note"],
              f"{sp}: Borealin chimeric, donor the RPS17-like AT3G10610 ({calls[(sp, 'Borealin')]['note']})")
    check(c("Ipomoea_cairica", "NDC80") == "intact" and calls[("Ipomoea_cairica", "NDC80")]["n_members"] == "0",
          f"Ipomoea: unannotated NDC80 found intact ({c('Ipomoea_cairica', 'NDC80')})")
    loci = [r for r in rd("loci.tsv") if r["species"] == "Ipomoea_cairica" and r["unit"] == "CENP-C"]
    check(len(loci) == 1 and loci[0]["status"] == "intact",
          f"Ipomoea: CENP-C with a 5-kb intron is one intact locus ({[(r['status'], r['coverage']) for r in loci]})")
    check(c("Oryza_sativa", "NDC80") == "remnant", f"Oryza: frameshifted NDC80 is a remnant "
                                                   f"({c('Oryza_sativa', 'NDC80')})")
    ipo = calls[("Ipomoea_cairica", "CENH3")]
    check(ipo["call"] == "intact" and "align to no reference" in ipo["note"],
          f"Ipomoea: CENH3 with a divergent 60-aa tail and no donor is intact, noted ({ipo['call']}: {ipo['note']})")
    ory = calls[("Oryza_sativa", "SPC25")]
    check(ory["call"] == "intact" and "extension or fused gene model" in ory["note"],
          f"Oryza: SPC25 model fused behind another protein's start is no chimera ({ory['call']}: {ory['note']})")
    check(all(c("Juncus_effusus", u) == "undetermined" for _, u in {(0, x[0]) for x in PANEL}),
          "Juncus (10 of 20 control families) fails the gate: all calls undetermined")
    check(all(c("Drosera_regia", u) == "not searched" for _, u in {(0, x[0]) for x in PANEL}),
          "a species without a genome is not searched")
    intact_ok = all(c(sp, u) == "intact" for sp in ("Ipomoea_cairica", cam, chi, "Oryza_sativa")
                    for u in ("SPC25", "MAD2", "BMF1", "BMF2", "BMF3", "KNL1", "MAD1", "NSL1", "KNL2"))
    check(intact_ok, "unchanged genes are intact in the other searched genomes")
    cc = rd("controls_check.tsv")
    bad = [(r["species"], r["unit"], r["expected"], r["call"], r["verdict"]) for r in cc
           if not r["verdict"].startswith("match")]
    check(not bad and "PANEL PASSES" in out, f"the positive controls pass ({len(cc)} expectations; not matched: {bad})")
    ce = {r["unit"] for r in cc if r["species"] == "Cuscuta_epithymum"}
    check("NDC80" not in ce and "SPC25" in ce,
          f"a gene the paper did not test is neither expected nor checked, and *core leaves it out (C. epithymum: {sorted(ce)})")
    tp = {(r["transition"], r["unit"]): r["class"] for r in rd("transitions_panel.tsv")}
    check(tp[("T8", "MAD2")] == "holo, all species" and tp[("T2", "KNL2")] == "sister" and
          tp[("T2", "Borealin")] == "both" and tp[("T3", "KNL2")] == "not tested",
          f"transition classes: T8 MAD2 {tp[('T8', 'MAD2')]}, T2 KNL2 {tp[('T2', 'KNL2')]}, "
          f"T2 Borealin {tp[('T2', 'Borealin')]}, T3 KNL2 {tp[('T3', 'KNL2')]}")
    check(os.path.exists(os.path.join(pdir, "panel.png")) and os.path.exists(os.path.join(pdir, "panel.pdf"))
          and "figure not drawn" not in out, "the figure (calls on the species tree) is drawn")
    if fails:
        print(f"{len(fails)} FAILED (files kept in {root})")
        sys.exit(1)
    if not a.keep:
        shutil.rmtree(root, ignore_errors=True)
    print("ALL PASS")


if __name__ == "__main__":
    main()
