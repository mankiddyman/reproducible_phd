#!/usr/bin/env python3
"""test_scan_copies.py -- scan_copies.py (plan step 8, genome-wide copy number, gains and decreases) on synthetic
family counts with planted events (plan step "Test each script on planted events").

A small repository is written to a temporary directory with the scan's real config/gene_scan.csv and declared tree,
and scan_events.py's tables for the main run (genes.tsv, transitions.tsv with the declared tree's 7 transitions).
4000 families in the 21 genomes: one to four copies per gene, each genome's count off by one copy in 10% of
families, absent in 2%, and in 3% of families one genome with three times its copies (gains on single branches, the
noise a swap keeps); C. campestris holds every gene twice (two subgenomes).
Planted
  15 families      three times the copies in the holo species of 5 of the 7 transitions (clean otherwise): gains
  15 families      two copies everywhere, one in the holo species of 5 of the 7 transitions: decreases
  20 families      two copies everywhere but Juncus, which has one: a loss in Juncus, no gain in Luzula (T3) or the
                   Cyperaceae (T4), since the outgroup (Oryza) has two, and no decrease either: a sister decrease
  the panel's calls.tsv: SYN4 at half its copies in the holo species of T2, T6 and T7; SYN3 (the same OrthoFinder
                   family) at three times in Luzula (T3); CENH3 not searched in Juncus
Checks (the genome-wide test at p_family <= 0.001 or <= 0.0001): T4's sister side is Juncus alone (Luzula is holocentric), its outgroup Oryza; T3's outgroup Oryza (the
Cyperaceae are holocentric); C. campestris's usual copies read 2 and give no excess of sister gains at T8;
gains: the 15 gain families lead the ranking, each with its 5 holo gains (T3 and T4 count apart), and the genome-wide
test reaches p = 1/128; decreases: the same for the 15 decrease families; neither planted set has an event of the
other direction; either direction: p = 1/128; the Juncus families are sister decreases at T3 and T4, no holo event,
although their holo side has twice the copies of Juncus; the panel's SYN4 family (a planted gain family) is listed
with its 5 gains; per panel gene: SYN4 decreases at T2, T6 and T7, SYN3 gains at T3, CENH3 skipped where Juncus is
needed; the top gain family is named by its planted Arabidopsis protein (DIAMOND); the figure is drawn;
--one-species-per-side, --leave-out and --out-name do what they say. A second data
set without the planted families: no direction reaches p = 1/128.
usage: python3 test_scan_copies.py [--diamond PATH] [--seed N] [--keep DIR]
Prints one line per check and "ALL PASS" (exit 0), or the failures (exit 1). Takes about a minute.
"""
import argparse
import csv
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
SCRIPT = os.path.join(HERE, "scan_copies.py")
TRANS = [("T2", "Chionographis_japonica", "Chamaelirium_luteum"),
         ("T3", "Luzula_sylvatica,Luzula_pallescens", "Juncus_effusus"),
         ("T4", "Carex_sylvatica,Rhynchospora_breviuscula", "Juncus_effusus,Luzula_sylvatica,Luzula_pallescens"),
         ("T5", "Morus_notabilis", "Morus_alba"), ("T6", "Drosera_regia", "Dionaea_muscipula"),
         ("T7", "Drosera_paradoxa,Drosera_scorpioides", "Drosera_binata"),
         ("T8", "Cuscuta_epithymum", "Cuscuta_campestris")]
AAS = "ACDEFGHIKLMNPQRSTVWY"


def build(root, rng, planted):
    os.makedirs(os.path.join(root, "config"), exist_ok=True)
    for fn in ("gene_scan.csv", "gene_scan_species_tree.txt"):
        shutil.copy(os.path.join(REPO, "config", fn), os.path.join(root, "config", fn))
    out = "results/comparative/gene_scan/analysis"
    of = "results/comparative/gene_scan/orthofinder/Results_scan"
    with open(os.path.join(root, "config", "gene_scan_analysis.yaml"), "w") as fh:
        fh.write(f"orthofinder: {of}\nroles: config/gene_scan.csv\nspecies_tree: config/gene_scan_species_tree.txt\n"
                 f"out: {out}\ncandidate_tier: {{min_holo_losses: 3, max_mono_losses: 1}}\n"
                 "conserved_in_mono: {max_absent: 1}\nfamily_alpha: [0.001, 0.0001]\n"
                 "figure_note: 'SYNTHETIC TEST DATA (test_scan_copies.py), not real genomes'\n")
    with open(os.path.join(root, "config", "gene_scan.csv"), newline="") as fh:
        species = [r["species_id"].strip() for r in csv.DictReader(fh) if r["species_id"].strip()]
    b = {sp: 2 if sp == "Cuscuta_campestris" else 1 for sp in species}
    fams, counts = [], []
    planted_ids, decrease_ids, juncus_ids = [], [], []
    n_fam = 4000
    for i in range(n_fam):
        fam = f"OG{i:07d}"
        fams.append(fam)
        if planted and i < 15:
            c = {sp: 1 for sp in species}
            for t, H, S in rng.sample(TRANS, 5):
                for x in H.split(","):
                    c[x] = 3
            planted_ids.append(fam)
        elif planted and 15 <= i < 30:
            c = {sp: 2 for sp in species}
            for t, H, S in rng.sample(TRANS, 5):
                for x in H.split(","):
                    c[x] = 1
            decrease_ids.append(fam)
        elif 100 <= i < 120:
            c = {sp: 2 for sp in species}
            c["Juncus_effusus"] = 1
            juncus_ids.append(fam)
        else:
            base = rng.choices([1, 2, 3, 4], [75, 17, 6, 2])[0]
            c = {}
            for sp in species:
                n = base
                if rng.random() < 0.10:
                    n = max(1, n + rng.choice([-1, 1]))
                if rng.random() < 0.02:
                    n = 0
                c[sp] = n
            if rng.random() < 0.03:
                c[rng.choice(species)] *= 3
        counts.append([c[sp] * b[sp] for sp in species])
    d = os.path.join(root, out, "main")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "genes.tsv"), "w") as fh:
        fh.write("\t".join(["family", "n_genes", "n_species"] + [f"n_{sp}" for sp in species]) + "\n")
        for fam, row in zip(fams, counts):
            fh.write("\t".join([fam, str(sum(row)), str(sum(1 for x in row if x))] + [str(x) for x in row]) + "\n")
    with open(os.path.join(d, "transitions.tsv"), "w") as fh:
        fh.write("transition\tholo\tsister\n" + "".join(f"{t}\t{H}\t{S}\n" for t, H, S in TRANS))
    # names: Orthogroups.tsv, proteomes and Arabidopsis proteins for the planted families; the panel's members
    os.makedirs(os.path.join(root, of, "Orthogroups"), exist_ok=True)
    os.makedirs(os.path.join(root, "results/comparative/gene_scan/orthofinder_input"), exist_ok=True)
    pdir = os.path.join(root, out, "panel")
    os.makedirs(pdir, exist_ok=True)
    prot = {fam: "M" + "".join(rng.choices(AAS, k=300)) for fam in planted_ids}

    def mutate(p, rate):
        return p[0] + "".join(rng.choice(AAS) if rng.random() < rate else x for x in p[1:])
    with open(os.path.join(root, of, "Orthogroups", "Orthogroups.tsv"), "w") as fh:
        fh.write("Orthogroup\t" + "\t".join(species) + "\n")
        for fam in planted_ids:
            fh.write(fam + "\t" + "\t".join(f"{sp[:6]}_{fam}_1" for sp in species) + "\n")
    for sp in species:
        with open(os.path.join(root, "results/comparative/gene_scan/orthofinder_input", f"{sp}.fa"), "w") as fh:
            for fam in planted_ids:
                fh.write(f">{sp[:6]}_{fam}_1\n{mutate(prot[fam], 0.05)}\n")
    with open(os.path.join(pdir, "at_all.faa"), "w") as fh, \
            open(os.path.join(pdir, "arabidopsis_descriptions.tsv"), "w") as fd:
        for k, fam in enumerate(planted_ids):
            fh.write(f">AT|AT9G{k:05d}\n{mutate(prot[fam], 0.25)}\n")
            fd.write(f"AT9G{k:05d}\tplanted protein of {fam}\n")
        for k in range(30):
            fh.write(f">AT|AT8G{k:05d}\nM{''.join(rng.choices(AAS, k=300))}\n")
    with open(os.path.join(pdir, "members.tsv"), "w") as fh:
        fh.write("species\tgene\tunit\tround\tbest_hit\tbitscore\tlength\tfamily\n")
        if planted_ids:
            fh.write(f"Cuscuta_epithymum\tx1\tSYN4\t1\tAT|x\t100\t300\t{planted_ids[0]}\n")
            fh.write(f"Cuscuta_epithymum\tx3\tSYN3\t1\tAT|x\t100\t300\t{planted_ids[0]}\n")
        fh.write(f"Cuscuta_epithymum\tx2\tCENH3\t1\tAT|x\t100\t150\t{fams[500]}\n")
    # the panel's calls: copies per gene and genome
    syn4 = {sp: 2 * b[sp] for sp in species}
    for t, H, S in TRANS:
        if t in ("T2", "T6", "T7"):
            for x in H.split(","):
                syn4[x] = 1 * b[x]
    syn3 = {sp: 1 * b[sp] for sp in species}
    for x in ("Luzula_sylvatica", "Luzula_pallescens"):
        syn3[x] = 3
    with open(os.path.join(pdir, "calls.tsv"), "w") as fh:
        fh.write("species\tunit\tcomplex\tcall\tcall_whole_reference\tcopies_input\tcopies_all\tcopies_baseline\t"
                 "extra_copies\tn_members\tmembers\tnote\n")
        for sp in species:
            fh.write(f"{sp}\tSYN4\tcohesin\tintact\tintact\t{syn4[sp]}\t{syn4[sp]}\t1\t0\t1\tx\t\n")
            fh.write(f"{sp}\tSYN3\tcohesin\tintact\tintact\t{syn3[sp]}\t{syn3[sp]}\t1\t0\t1\tx\t\n")
            cl, n = ("not searched", "") if sp == "Juncus_effusus" else ("intact", str(b[sp]))
            fh.write(f"{sp}\tCENH3\tCENH3 loading\t{cl}\t{cl}\t{n}\t{n}\t1\t0\t1\tx\t\n")
    return planted_ids, decrease_ids, juncus_ids


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--diamond", default=shutil.which("diamond") or "diamond")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--keep")
    a = ap.parse_args()
    root = a.keep or tempfile.mkdtemp(prefix="test_scan_copies_")
    if a.keep:
        shutil.rmtree(root, ignore_errors=True)
    os.makedirs(root, exist_ok=True)
    fails = []

    def check(ok, what):
        print(("PASS " if ok else "FAIL ") + what)
        if not ok:
            fails.append(what)

    rng = random.Random(a.seed)
    planted, decreased, juncus = build(os.path.join(root, "planted"), rng, True)
    p = subprocess.run([sys.executable, SCRIPT, "--config", "config/gene_scan_analysis.yaml", "--diamond", a.diamond,
                        "--threads", "2"], cwd=os.path.join(root, "planted"), capture_output=True, text=True)
    out = p.stdout + p.stderr
    check(p.returncode == 0, f"scan_copies.py ran on the planted data (exit {p.returncode})")
    if p.returncode != 0:
        print(out[-3000:])
        sys.exit(1)
    cdir = os.path.join(root, "planted", "results/comparative/gene_scan/analysis/copies")
    check(re.search(r"T4: holo \S+ \| sister Juncus_effusus \| outgroup Oryza_sativa:", out) is not None and
          re.search(r"T3: holo \S+ \| sister Juncus_effusus \| outgroup Oryza_sativa:", out) is not None,
          "T4's sister side is Juncus alone; T3 and T4 are polarised by Oryza")
    m = re.search(r"T8: .*sister gains (\d+) \(([0-9.]+)%\)", out)
    check("Cuscuta_campestris 2" in out and m is not None and float(m.group(2)) < 5.0,
          f"C. campestris's usual copies read 2, and T8 has no excess of sister gains ({m.group(0)[-60:] if m else None})")
    rk_all = list(csv.DictReader(open(os.path.join(cdir, "ranked_copies.tsv")), delimiter="\t"))
    tiers = list(csv.DictReader(open(os.path.join(cdir, "copy_tiers.tsv")), delimiter="\t"))

    def gw_p(rows, direction):
        """the genome-wide test's p for all informative families, the smaller of its two thresholds"""
        r = [float(x["p_swaps"]) for x in rows if x["direction"] == direction and x["set"] == "all"
             and x["test"] == "genome_wide"]
        return min(r) if r else None

    for direction, fams, word in (("gain", planted, "gains"), ("decrease", decreased, "decreases")):
        rk = [r for r in rk_all if r["direction"] == direction]
        top = [r["family"] for r in rk[:15]]
        check(sum(f in fams for f in top) >= 13, f"{word}: the planted families lead the ranking "
              f"({sum(f in fams for f in top)} of the top 15)")
        kp = {r["family"]: int(r["k_holo"]) for r in rk if r["family"] in fams}
        check(len(kp) == 15 and all(v == 5 for v in kp.values()),
              f"{word}: each planted family has its 5 holo {word}, T3 and T4 counted apart ({sorted(kp.values())})")
        pv = gw_p(tiers, direction)
        check(pv is not None and pv <= 1 / 128 + 1e-9, f"{word}: the genome-wide test reaches p = 1/128 at p_family <= 0.001 or 0.0001 ({pv})")
    pv = gw_p(tiers, "either")
    check(pv is not None and pv <= 1 / 128 + 1e-9, f"either direction: the genome-wide test reaches p = 1/128 ({pv})")
    cp = list(csv.DictReader(open(os.path.join(cdir, "copies.tsv")), delimiter="\t"))
    wrong = [r for r in cp if (r["family"] in planted and "holo_decrease" in r["event"])
             or (r["family"] in decreased and "holo_gain" in r["event"])]
    check(not wrong, f"no planted family has a holo event of the other direction ({len(wrong)} rows)")
    jr = [r for r in cp if r["family"] in juncus and r["transition"] in ("T3", "T4")]
    check(bool(jr) and all(r["event"] == "sister_decrease" for r in jr) and
          all(float(r["holo_log2"]) - float(r["sister_log2"]) >= 1 for r in jr),
          f"a copy lost in Juncus alone is a sister decrease at T3 and T4, no holo gain, though the holo side has "
          f"twice Juncus's copies ({len(jr)} rows; events {sorted(set(r['event'] for r in jr))})")
    nm = list(csv.DictReader(open(os.path.join(cdir, "named_copies.tsv")), delimiter="\t"))
    kg = {r["family"]: int(r["k_holo"]) for r in rk_all if r["direction"] == "gain"}
    syn = [r for r in nm if "SYN4" in r["units"]]
    check(bool(syn) and syn[0]["holo_gains"] == str(kg.get(planted[0], -1)),
          f"the panel's SYN4 family is listed with its holo gains ({syn})")
    uc = list(csv.DictReader(open(os.path.join(cdir, "unit_copies.tsv")), delimiter="\t"))
    s4 = {r["transition"]: r["event"] for r in uc if r["unit"] == "SYN4"}
    s3 = {r["transition"]: r["event"] for r in uc if r["unit"] == "SYN3"}
    ce = {r["transition"] for r in uc if r["unit"] == "CENH3"}
    check(all(s4.get(t) == "holo_decrease" for t in ("T2", "T6", "T7"))
          and all(v == "kept" for t, v in s4.items() if t not in ("T2", "T6", "T7")) and len(s4) == 7,
          f"per panel gene: SYN4 decreases at T2, T6 and T7 and nowhere else ({s4})")
    check(s3.get("T3") == "holo_gain" and all(v == "kept" for t, v in s3.items() if t != "T3"),
          f"per panel gene: SYN3, in SYN4's OrthoFinder family, gains at T3 alone ({s3})")
    check(not ce & {"T2", "T3", "T4"} and ce == {"T5", "T6", "T7", "T8"},
          f"per panel gene: CENH3 left out where Juncus (not searched) is a side or the outgroup ({sorted(ce)})")
    first = [r for r in rk_all if r["direction"] == "gain"][0]
    want = f"AT9G{planted.index(first['family']):05d}" if first["family"] in planted else "?"
    check(first["arabidopsis_nearest"].startswith(want),
          f"the top gain family is named by its planted Arabidopsis protein ({first['family']}: "
          f"{first['arabidopsis_nearest']}, want {want})")
    check(os.path.exists(os.path.join(cdir, "copies.png")) and "figure not drawn" not in out, "figure drawn")
    v = subprocess.run([sys.executable, SCRIPT, "--config", "config/gene_scan_analysis.yaml", "--one-species-per-side",
                        "--leave-out", "T5", "--out-name", "copies_check"], cwd=os.path.join(root, "planted"),
                       capture_output=True, text=True)
    vt = list(csv.DictReader(open(os.path.join(root, "planted", "results/comparative/gene_scan/analysis/copies_check/"
                                               "copy_tiers.tsv")), delimiter="\t")) if v.returncode == 0 else []
    check(v.returncode == 0 and re.search(r"T3: holo Luzula_sylvatica \| sister Juncus_effusus", v.stdout) is not None
          and "T5: left out" in v.stdout and bool(vt) and vt[0]["n_labellings"] == "64"
          and os.path.exists(os.path.join(cdir, "copy_tiers.tsv")),
          "--one-species-per-side measures T3 on one Luzula, --leave-out T5 leaves 64 labellings, --out-name writes "
          f"apart from the main run ({v.returncode}; {v.stderr[-200:]})")
    rng0 = random.Random(a.seed + 1000)
    build(os.path.join(root, "null"), rng0, False)
    q = subprocess.run([sys.executable, SCRIPT, "--config", "config/gene_scan_analysis.yaml"],
                       cwd=os.path.join(root, "null"), capture_output=True, text=True)
    t0 = list(csv.DictReader(open(os.path.join(root, "null", "results/comparative/gene_scan/analysis/copies/"
                                               "copy_tiers.tsv")), delimiter="\t")) if q.returncode == 0 else []
    ps = {d_: gw_p(t0, d_) for d_ in ("gain", "decrease", "either")}
    check(q.returncode == 0 and all(v is not None and v > 1 / 128 + 1e-9 for v in ps.values()),
          f"without planted families no direction reaches p = 1/128 ({ps if q.returncode == 0 else q.stderr[-300:]})")
    print(("ALL PASS" if not fails else f"{len(fails)} FAILED") + f" (seed {a.seed}; files in {root})")
    if fails:
        print(out[-3000:])
    if not fails and not a.keep:
        shutil.rmtree(root, ignore_errors=True)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
