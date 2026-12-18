#!/usr/bin/env python3
"""test_scan_sets.py -- scan_sets.py (plan step 7: complexes and GO terms against the label swaps) on synthetic data
with planted events (plan step "Test each script on planted events").

A small repository in a temporary directory: the scan's real config/gene_scan.csv and declared tree; step 2's
tables for the main run (genes.tsv with events per family and transition, transitions.tsv; 3000 families, each
informative at a transition with chance 0.9, lost on the holo branch at 2% (T8, the parasite: 8%) and on the mono
branch at 2%); OrthoFinder's Orthogroups.tsv (one gene per genome per family); per genome a final proteome (headers
'>gene.t1 gene=gene'), OrthoFinder's input (headers '>gene') and FANTASIA's results.csv (query_accession = gene.t1);
the panel's calls.tsv, the synteny cases.tsv and the published evidence.
Planted
  GO           10 terms of 7 families each, family j of a term lost on the holo branch at transition j (a different
               gene at each origin, the case this step is for);
               300 terms of 5-60 random families; 450 families lose genes six times as often on every branch, and 10
               terms are made of them only (fast turnover, which the swaps must absorb); each family's term given to its genes with 10% left out; one term
               given to one gene of a family only (below the 30% a family needs); one genome without FANTASIA results;
               one genome without a final proteome (its ids resolved by dropping .t1)
  complexes    'planted': 7 genes, gene i lost in the holo species of transition i; 'both': genes lost on the holo
               and on the mono side; 'control': nothing lost
  evidence     panel absent + synteny gene in its slot -> present; panel absent + gap or sequence end -> unknown;
               panel remnant + slot empty -> lost; panel absent + a published protein found whole -> present (one from
               published_check.tsv, one from kuo_vs_ours/curated.tsv, Chionographis KNL2 from knl2.tsv)
Checks: the final calls follow the evidence; with holo branches losing fewer genes than mono branches (a null data
set: holo 1%, mono 4%), a complex with no loss stays at p = 1 and terms at raw p = 1/128 stay near chance; the planted complex has holo losses at all 7 transitions, p = 1/128 raw
and rate-adjusted, 'both' and 'control' p > 0.1; GO coverage reports the genome without results and resolves the
genome without a proteome; the 10 planted terms lead go_terms.tsv (9 of the top 10 at least) and the genome-wide GO test reaches p = 2/128
at least (the labelling that swaps only T8 can tie the real one: a loss on Cuscuta's branch, which loses genes of
every kind at 4 times the others' rate, adds little evidence); the
term held by one gene of a family does not reach that family; a second data set without planted terms: the GO test
does not reach p = 1/128.
usage: python3 test_scan_sets.py [--seed N] [--keep DIR]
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
SCRIPT = os.path.join(HERE, "scan_sets.py")
TRANS = [("T2", "Chionographis_japonica", "Chamaelirium_luteum"),
         ("T3", "Luzula_sylvatica,Luzula_pallescens", "Juncus_effusus"),
         ("T4", "Carex_sylvatica,Rhynchospora_breviuscula", "Juncus_effusus,Luzula_sylvatica,Luzula_pallescens"),
         ("T5", "Morus_notabilis", "Morus_alba"), ("T6", "Drosera_regia", "Dionaea_muscipula"),
         ("T7", "Drosera_paradoxa,Drosera_scorpioides", "Drosera_binata"),
         ("T8", "Cuscuta_epithymum", "Cuscuta_campestris")]
NO_FANTASIA, NO_PROTEOME = "Fragaria_vesca_T2T", "Ipomoea_cairica"


def build(root, rng, planted, holo_rate=0.02, mono_rate=0.02):
    os.makedirs(os.path.join(root, "config"), exist_ok=True)
    for fn in ("gene_scan.csv", "gene_scan_species_tree.txt"):
        shutil.copy(os.path.join(REPO, "config", fn), os.path.join(root, "config", fn))
    out = "results/comparative/gene_scan/analysis"
    of = "results/comparative/gene_scan/orthofinder/Results_scan"
    with open(os.path.join(root, "config", "gene_scan_analysis.yaml"), "w") as fh:
        fh.write(f"orthofinder: {of}\nroles: config/gene_scan.csv\nspecies_tree: config/gene_scan_species_tree.txt\n"
                 f"out: {out}\ncandidate_tier: {{min_holo_losses: 3, max_mono_losses: 1}}\n"
                 "conserved_in_mono: {max_absent: 1}\nfamily_alpha: [0.001, 0.0001]\n")
    with open(os.path.join(root, "config", "gene_scan.csv"), newline="") as fh:
        species = [r["species_id"].strip() for r in csv.DictReader(fh) if r["species_id"].strip()]
    T = [t for t, _, _ in TRANS]
    F = 3000
    fams = [f"OG{i:07d}" for i in range(F)]
    ev = {f: {} for f in fams}
    fast = set(rng.sample(fams, 450))             # fast-turnover families: six times the loss rate on every branch
    for f in fams:
        w = 6.0 if f in fast else 1.0
        for t in T:
            if rng.random() < 0.1:
                ev[f][t] = "not_under_p"
                continue
            x = rng.random()
            rh = (4 * holo_rate if t == "T8" else holo_rate) * w
            ev[f][t] = "holo_loss" if x < rh else "mono_loss" if x < rh + mono_rate * w else "kept"
    terms = {}                                   # term -> families
    planted_terms = []
    if planted:
        pool = list(range(F))
        rng.shuffle(pool)
        for k in range(10):
            go = f"GO:99{k:05d}"
            members = [fams[i] for i in pool[k * 7:(k + 1) * 7]]
            for f in members:
                for t in T:
                    ev[f][t] = "kept"
            for j, t in enumerate(T):
                ev[members[j]][t] = "holo_loss"
            terms[go] = members
            planted_terms.append(go)
    for k in range(300):
        terms[f"GO:00{k:05d}"] = rng.sample(fams, rng.randint(5, 60))
    fast_l = sorted(fast)
    for k in range(10):                            # terms of fast-turnover families: losses on every kind of branch
        terms[f"GO:01{k:05d}"] = rng.sample(fast_l, rng.randint(8, 20))
    fam_terms = {f: [] for f in fams}
    for go, fs in terms.items():
        for f in fs:
            fam_terms[f].append(go)
    d = os.path.join(root, out, "main")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "genes.tsv"), "w") as fh:
        fh.write("\t".join(["family", "n_genes", "n_species"] + [f"n_{sp}" for sp in species]
                           + [f"ev_{t}" for t in T]) + "\n")
        for f in fams:
            fh.write("\t".join([f, str(len(species)), str(len(species))] + ["1"] * len(species)
                               + [ev[f][t] for t in T]) + "\n")
    with open(os.path.join(d, "transitions.tsv"), "w") as fh:
        fh.write("transition\tholo\tsister\n" + "".join(f"{t}\t{H}\t{S}\n" for t, H, S in TRANS))
    os.makedirs(os.path.join(root, of, "Orthogroups"), exist_ok=True)
    with open(os.path.join(root, of, "Orthogroups", "Orthogroups.tsv"), "w") as fh:
        fh.write("Orthogroup\t" + "\t".join(species) + "\n")
        for f in fams:
            fh.write(f + "\t" + "\t".join(f"{sp[:4]}_{f}" for sp in species) + "\n")
    lone = (fams[2999], "GO:0000999")              # held by one gene of this family only
    for sp in species:
        gdir = os.path.join(root, f"results/{sp}/annotation")
        os.makedirs(os.path.join(gdir, "final"), exist_ok=True)
        os.makedirs(os.path.join(root, "results/comparative/gene_scan/orthofinder_input"), exist_ok=True)
        with open(os.path.join(root, f"results/comparative/gene_scan/orthofinder_input/{sp}.fa"), "w") as fh:
            fh.write("".join(f">{sp[:4]}_{f}\nMA\n" for f in fams))
        if sp != NO_PROTEOME:
            with open(os.path.join(gdir, "final", f"{sp}.final.proteins.fa"), "w") as fh:
                fh.write("".join(f">{sp[:4]}_{f}.t1 gene={sp[:4]}_{f} seq_id=chr1 type=cds\nMA\n" for f in fams))
        if sp == NO_FANTASIA:
            continue
        os.makedirs(os.path.join(gdir, "function", "fantasia"), exist_ok=True)
        with open(os.path.join(gdir, "function", "fantasia", f"{sp}.results.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["query_accession", "go_id", "category", "go_description", "reliability_index"])
            for f in fams:
                for go in fam_terms[f]:
                    if rng.random() < 0.9:
                        w.writerow([f"{sp[:4]}_{f}.t1", go, "P", f"term {go}", "0.9"])
                if rng.random() < 0.2:
                    w.writerow([f"{sp[:4]}_{f}.t1", f"GO:00{rng.randint(0, 299):05d}", "P", "noise", "0.5"])
            if sp == species[0]:
                w.writerow([f"{sp[:4]}_{lone[0]}.t1", lone[1], "F", "lone term", "0.9"])
    # the panel: calls, synteny, published evidence
    pdir = os.path.join(root, out, "panel")
    os.makedirs(pdir, exist_ok=True)
    cx = {"planted": [f"PL{i}" for i in range(7)], "both": ["BO0", "BO1", "BO2", "BO3"], "control": ["CO0", "CO1"],
          "kinetochore": ["KNL1", "KNL2", "MPS1", "CENH3", "SGO"]}
    call = {(sp, u): "intact" for sp in species for us in cx.values() for u in us}
    hs = {t: H.split(",") for t, H, S in TRANS}
    ss = {t: S.split(",") for t, H, S in TRANS}
    for i, t in enumerate(T):
        for x in hs[t]:
            call[(x, f"PL{i}")] = "absent"
    for x in hs["T2"]:
        call[(x, "BO0")] = "absent"
    for x in ss["T2"]:
        call[(x, "BO1")] = "absent"
    for x in hs["T5"]:
        call[(x, "BO2")] = "absent"
    for x in ss["T6"]:
        call[(x, "BO3")] = "absent"
    call[("Chionographis_japonica", "CENH3")] = "absent"         # synteny: gene in its slot -> present
    call[("Juncus_effusus", "SGO")] = "absent"                   # synteny: gap -> unknown
    call[("Carex_sylvatica", "SGO")] = "remnant"                 # synteny: slot empty -> lost
    call[("Cuscuta_epithymum", "MPS1")] = "absent"               # published_check found whole -> present
    call[("Chamaelirium_luteum", "KNL1")] = "remnant"            # kuo_vs_ours curated -> present
    call[("Chionographis_japonica", "KNL2")] = "absent"          # kuo_vs_ours knl2 -> present
    call[("Juncus_effusus", "KNL2")] = "absent"                  # nothing else -> lost
    unit_cx = {u: c for c, us in cx.items() for u in us}
    with open(os.path.join(pdir, "calls.tsv"), "w") as fh:
        fh.write("species\tunit\tcomplex\tcall\tcall_whole_reference\tcopies_input\tcopies_all\tcopies_baseline\t"
                 "extra_copies\tn_members\tmembers\tnote\n")
        for (sp, u), c in sorted(call.items()):
            n = "0" if c == "absent" else "1"
            fh.write(f"{sp}\t{u}\t{unit_cx[u]}\t{c}\t{c}\t{n}\t{n}\t1\t0\t1\tx\t\n")
    sdir = os.path.join(root, out, "synteny")
    os.makedirs(sdir, exist_ok=True)
    with open(os.path.join(sdir, "cases.tsv"), "w") as fh:
        fh.write("species\tunit\tcomplex\tpanel_call\tpublished\tpublished_verdict\tverdict\tn_sources\tn_slots\t"
                 "deciding_slot\tsources\tnote\n")
        for sp, u, v in (("Chionographis_japonica", "CENH3", "gene in its slot"),
                         ("Juncus_effusus", "SGO", "gap or sequence end"),
                         ("Carex_sylvatica", "SGO", "slot empty"),
                         ("Cuscuta_epithymum", "MPS1", "slot empty"),
                         ("Juncus_effusus", "KNL2", "slot empty")):
            fh.write(f"{sp}\t{u}\t{unit_cx[u]}\t{call[(sp, u)]}\t\t\t{v}\t1\t1\tx\tx\t\n")
    pub = os.path.join(root, "logs", "gene_scan", "published")
    os.makedirs(os.path.join(pub, "kuo_vs_ours"), exist_ok=True)
    with open(os.path.join(pub, "published_check.tsv"), "w") as fh:
        fh.write("species\tunit\tpublished_protein\tlength\tverdict\tcoverage\tidentity\tframeshifts\tstops\t"
                 "best_place\tplaces_over_half\tpanel_call\tpanel_at_that_place\n")
        fh.write("Cuscuta_epithymum\tMPS1\tNeumann:MPS1-CEPIT\t378\tfound whole\t0.98\t0.995\t0\t0\tchr4:47494040\t1\t"
                 "absent\tnothing\n")
        fh.write("Cuscuta_epithymum\tKNL1\tNeumann:KNL1-CEPIT\t900\tfound in part\t0.40\t0.99\t0\t0\tchr2:1\t1\t"
                 "intact\tlocus\n")
    with open(os.path.join(pub, "kuo_vs_ours", "curated.tsv"), "w") as fh:
        fh.write("gene\tset\ttheir_place\tour_places\tchamaelirium\n")
        fh.write("KNL1_Clu_scaffold_5_32848252-32785769.m1\tcurated Chamaelirium\tClu_scaffold_5:32785769-\t"
                 "Clu_scaffold_5:32785954 id 1.000 cov 1.00\tsame place\n")
        fh.write("MAD1_Chio_11528\tcurated Chionographis\tchr3:23745000-\tchr3_h2:24042152 id 0.700 cov 1.00\t\n")
    with open(os.path.join(pub, "kuo_vs_ours", "knl2.tsv"), "w") as fh:
        fh.write("model\tour_seq\tstart\tend\tstrand\tidentity\tcoverage\tframeshifts\tstops\tseq_length\n")
        fh.write("KNL2_Chio_scaffold_281_255016-245535.m1.p1\tchr1_h2\t143543648\t143549932\t+\t1.0000\t1.00\t0\t0\t"
                 "154777815\n")
    return planted_terms, lone


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--keep")
    a = ap.parse_args()
    root = a.keep or tempfile.mkdtemp(prefix="test_scan_sets_")
    if a.keep:
        shutil.rmtree(root, ignore_errors=True)
    os.makedirs(root, exist_ok=True)
    fails = []

    def check(ok, what):
        print(("PASS " if ok else "FAIL ") + what)
        if not ok:
            fails.append(what)

    rng = random.Random(a.seed)
    planted_terms, lone = build(os.path.join(root, "planted"), rng, True)
    p = subprocess.run([sys.executable, SCRIPT, "--config", "config/gene_scan_analysis.yaml"],
                       cwd=os.path.join(root, "planted"), capture_output=True, text=True)
    out = p.stdout + p.stderr
    check(p.returncode == 0, f"scan_sets.py ran on the planted data (exit {p.returncode})")
    if p.returncode != 0:
        print(out[-3000:])
        sys.exit(1)
    sdir = os.path.join(root, "planted", "results/comparative/gene_scan/analysis/sets")
    fin = {(r["species"], r["unit"]): r for r in csv.DictReader(open(os.path.join(sdir, "final_calls.tsv")),
                                                                    delimiter="\t")}
    want = {("Chionographis_japonica", "CENH3"): "present", ("Juncus_effusus", "SGO"): "unknown",
            ("Carex_sylvatica", "SGO"): "lost", ("Cuscuta_epithymum", "MPS1"): "present",
            ("Chamaelirium_luteum", "KNL1"): "present", ("Chionographis_japonica", "KNL2"): "present",
            ("Juncus_effusus", "KNL2"): "lost", ("Chionographis_japonica", "MAD1"): None,
            ("Cuscuta_epithymum", "KNL1"): "present", ("Luzula_sylvatica", "PL1"): "lost"}
    got = {k: (fin[k]["final"] if k in fin else None) for k in want}
    check(got == want, f"the final calls follow panel, synteny and published evidence ({got})")
    ct = {r["complex"]: r for r in csv.DictReader(open(os.path.join(sdir, "complex_tests.tsv")), delimiter="\t")}
    pl = ct.get("planted", {})
    check(pl.get("transitions_with_holo_loss") == "7" and float(pl.get("p_raw", 1)) <= 1 / 128 + 1e-9
          and float(pl.get("p_rate_adjusted", 1)) <= 1 / 128 + 1e-9,
          f"the planted complex: holo losses at all 7 transitions, p = 1/128 raw and rate-adjusted "
          f"({pl.get('transitions_with_holo_loss')}, {pl.get('p_raw')}, {pl.get('p_rate_adjusted')})")
    check(all(float(ct[c]["p_raw"]) > 0.1 and float(ct[c]["p_rate_adjusted"]) > 0.1 for c in ("both", "control")),
          f"'both' and 'control' stay above p = 0.1 ({[(c, ct[c]['p_raw'], ct[c]['p_rate_adjusted']) for c in ('both', 'control')]})")
    tr = list(csv.DictReader(open(os.path.join(sdir, "complex_transitions.tsv")), delimiter="\t"))
    t2 = [r for r in tr if r["complex"] == "both" and r["transition"] == "T2"]
    check(bool(t2) and t2[0]["holo_loss"] == "BO0" and t2[0]["mono_loss"] == "BO1",
          f"a holo and a mono loss in one complex at one transition are both recorded ({t2})")
    cov = {r["species"]: r for r in csv.DictReader(open(os.path.join(sdir, "go_coverage.tsv")), delimiter="\t")}
    check(cov["Fragaria_vesca_T2T"]["note"] == "no FANTASIA results" and float(
        cov["Ipomoea_cairica"]["share"].rstrip("%")) > 50,
          f"GO coverage: the genome without results is reported, the genome without a proteome is resolved by its "
          f"ids ({cov['Fragaria_vesca_T2T']['note']}; {cov['Ipomoea_cairica']['share']})")
    gt = list(csv.DictReader(open(os.path.join(sdir, "go_terms.tsv")), delimiter="\t"))
    top = [r["go_id"] for r in gt[:10]]
    check(sum(x in planted_terms for x in top) >= 9, f"the 10 planted terms lead go_terms.tsv "
          f"({sum(x in planted_terms for x in top)} of the top 10)")
    lone_rows = [r for r in gt if r["go_id"] == lone[1]]
    check(not lone_rows, f"a term held by one gene of a family does not reach the family ({len(lone_rows)} rows)")
    gtest = list(csv.DictReader(open(os.path.join(sdir, "go_tests.tsv")), delimiter="\t"))
    check(bool(gtest) and min(float(r["p_swaps"]) for r in gtest) <= 2 / 128 + 1e-9,
          f"the genome-wide GO test reaches p = 2/128 at least ({[(r['test'], r['observed'], r['p_swaps']) for r in gtest]}"
          f"; the labelling that swaps T8 alone can tie the real one: a loss on Cuscuta's branch, which loses genes "
          f"of every kind, adds little)")
    build(os.path.join(root, "null"), random.Random(a.seed + 1000), False, holo_rate=0.01, mono_rate=0.04)
    q = subprocess.run([sys.executable, SCRIPT, "--config", "config/gene_scan_analysis.yaml"],
                       cwd=os.path.join(root, "null"), capture_output=True, text=True)
    c0 = {r["complex"]: r for r in csv.DictReader(open(os.path.join(
        root, "null", "results/comparative/gene_scan/analysis/sets/complex_tests.tsv")), delimiter="\t")} \
        if q.returncode == 0 else {}
    check(bool(c0) and float(c0["control"]["p_rate_adjusted"]) == 1.0 and float(c0["control"]["p_raw"]) == 1.0,
          f"where holo branches lose fewer genes than mono branches, a complex with no loss anywhere stays at p = 1 "
          f"({c0.get('control', {}).get('p_raw')}, {c0.get('control', {}).get('p_rate_adjusted')})")
    g0t = list(csv.DictReader(open(os.path.join(root, "null", "results/comparative/gene_scan/analysis/sets/"
                                                "go_terms.tsv")), delimiter="\t")) if q.returncode == 0 else []
    n1 = sum(1 for r in g0t if float(r["p_raw"]) <= 1 / 128 + 1e-9)
    check(bool(g0t) and n1 <= max(6, 3 * len(g0t) / 128),
          f"there, terms at raw p = 1/128 stay near chance ({n1} of {len(g0t)}, about {len(g0t) / 128:.1f} by chance)")
    g0 = list(csv.DictReader(open(os.path.join(root, "null", "results/comparative/gene_scan/analysis/sets/"
                                               "go_tests.tsv")), delimiter="\t")) if q.returncode == 0 else []
    check(bool(g0) and all(float(r["p_swaps"]) > 1 / 128 + 1e-9 for r in g0),
          f"without planted terms the GO test does not reach p = 1/128 "
          f"({[(r['test'], r['observed'], r['p_swaps']) for r in g0] if g0 else q.stderr[-300:]})")
    print(("ALL PASS" if not fails else f"{len(fails)} FAILED") + f" (seed {a.seed}; files in {root})")
    if fails:
        print(out[-3000:])
    if not fails and not a.keep:
        shutil.rmtree(root, ignore_errors=True)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
