#!/usr/bin/env python3
"""scan_sets.py -- do holocentric branches lose members of the same complexes or GO terms more often than chance,
even when each origin loses a different gene?
Step 7 of the plan "Branch-level loss scan over seven origins, verified on genomes" (2026-12-18). Reads step 2's
events (<out>/main/genes.tsv and transitions.tsv), the panel's calls (step 5, <out>/panel/calls.tsv), the synteny
verdicts (step 6, <out>/synteny/cases.tsv), the published proteins on our assemblies where they were aligned
(logs/gene_scan/published/published_check.tsv: Neumann 2023 and Kuo 2025; logs/gene_scan/published/kuo_vs_ours/
curated.tsv and knl2.tsv: Kuo 2025), FANTASIA's GO terms (results/<sp>/annotation/function/fantasia/<sp>.results.csv)
and OrthoFinder's families (Orthogroups.tsv and Orthogroups_UnassignedGenes.tsv).

1) Final calls for the panel genes, one per gene and genome, from three kinds of evidence:
   panel        intact, truncated, chimeric N-terminus: present; absent, remnant: lost; otherwise unknown
   synteny      (only where the panel calls absent or remnant) gene in its slot: present (the panel missed it);
                fragment in its slot, slot empty: lost; gap or sequence end: unknown (no telling); no syntenic block,
                not tested: the panel's call stands
   published    a published protein of that species aligns whole to our assembly (published_check.tsv "found
                whole"; kuo_vs_ours identity >= 0.95 over >= 90% of the protein): present, whatever came before
2) Complexes (the panel's complex column). Per gene and transition, as step 2 for families: holo loss = lost in every
   holo species and present in some species of the sister clade; mono loss the reverse; a gene whose calls leave it
   open (unknown) is not informative there. Per complex and transition: a holo loss = some gene of it lost on the holo
   branch. Raw statistic per complex: transitions with a holo loss (K), against the 2^n label swaps as step 3 (128 for
   7, so p >= 1/128). Rate-adjusted statistic: the chance of at least K such transitions if each informative gene were
   lost at its branch's genome-wide rate (step 2's family loss rate of that branch under the labelling; per transition
   1 - (1 - rate)^genes; Poisson-binomial), the real labelling's chance against each swap's (a smaller chance ranks
   higher). The rate takes out branches that lose many genes of every kind (Cuscuta, a parasite). (Until 2026-12-18
   the rate-adjusted statistic was K minus its expectation; where K was 0 in every labelling it ranked labellings by
   their expected losses alone, and the real labelling, whose two-species holo clades lose fewest, came out ahead:
   CCAN, with no loss anywhere, read p = 0.062. A chance of 1 ties every labelling instead.) Per complex, and for all
   complexes together (all complex x transition cells in one Poisson-binomial). Nine complexes: read a single
   complex's p of 1/128 against nine tries; the sum is the one test.
3) GO terms (FANTASIA, by species; a protein's transcript id goes to its gene through the gene= field of the final
   proteome's headers). A family carries a term when at least 30% of its members with any term have it (FANTASIA
   transfers terms from nearest neighbours in embedding space; one member's term is weak evidence). Terms with 5-500
   informative families. Per term and transition: some family of it lost on the holo branch (step 2's events); per
   term, p_term = the chance of at least that many such transitions, each at 1 - (1 - rate)^families (Poisson-
   binomial). Genome-wide test: terms with p_term <= alpha, the real labelling against the swaps, as step 3's
   families. Per term, also its own swap tests: raw (p_raw: share of labellings with at least as many holo-loss
   transitions) and rate-adjusted (p_rate_adjusted: share whose p_term is as small). Terms are listed by p_raw, then
   by p_term, so that terms of fast-turnover families, lost on every kind of branch, do not head the list (about one
   term in 2^n reaches 1/2^n by chance). The rate-adjusted swap test leans towards the real labelling where its holo
   branches lose fewer genes than its mono branches and families differ in turnover: a small rate makes the same
   excess look rarer (synthetic data, holo 1% and mono 4%: 8-15 of 310 terms at 1/128 against 2.4 by chance; the raw
   test stayed near chance), and the complexes' rate-adjusted p leans the same way. Read rate-adjusted p only beside
   the raw one. Terms are not propagated up the GO graph unless --obo is given (a go-basic.obo file).
Outputs in <out>/sets/: final_calls.tsv, complex_transitions.tsv, complex_tests.tsv, go_terms.tsv, go_tests.tsv,
go_coverage.tsv (per genome: genes of OrthoFinder's input with a term), summary_sets.txt.
usage: python3 scan_sets.py --config config/gene_scan_analysis.yaml [--obo go-basic.obo] [--min-share 0.3]
       [--published-dir logs/gene_scan/published]
Run from the repository root after steps 2, 5 and 6. numpy, pandas, PyYAML.
"""
import argparse
import collections
import csv
import math
import os
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from scan_genome_check import load_cfg  # noqa: E402
from scan_tiers import fmt_p, load_run  # noqa: E402

PRESENT = ("intact", "truncated", "chimeric N-terminus")
LOST = ("absent", "remnant")
SYNTENY = {"gene in its slot": "present", "fragment in its slot": "lost", "slot empty": "lost",
           "gap or sequence end": "unknown"}
FANTASIA = "results/{sp}/annotation/function/fantasia/{sp}.results.csv"
FINAL_FAA = "results/{sp}/annotation/final/{sp}.final.proteins.fa"
OF_INPUT = "results/comparative/gene_scan/orthofinder_input/{sp}.fa"
GO_RE = re.compile(r"GO:\d{7}")
# Kuo 2025 Supplementary Table 5 (as in logs/gene_scan/published_check.py): their gene names -> the panel's genes.
# Aurora is left out (they do not tell alpha from beta); BUB3 of Chionographis by id.
KUO_PREFIX = {"CENH3": "CENH3", "CENPC": "CENP-C", "CENPS": "CENP-S", "CENPX": "CENP-X", "CENPO": "CENP-O",
              "KNL1": "KNL1", "ZWINT1": "ZWINT1", "DSN1": "DSN1", "MIS12": "MIS12", "NNF1": "NNF1", "NSL1": "NSL1",
              "NDC80": "NDC80", "NUF2": "NUF2", "SPC24": "SPC24", "SPC25": "SPC25", "NASP": "NASP", "BMF1": "BMF1",
              "BMF2": "BMF2", "BMF3": "BMF3", "MAD1": "MAD1", "MAD2": "MAD2", "MPS1": "MPS1", "BOREALIN": "Borealin",
              "INCENP": "INCENP", "SURVIVIN": "Survivin-like", "BUB3-1": "BUB3.1/2", "BUB3-3": "BUB3.3"}
KUO_ID = {"BUB3_Chio_24588": "BUB3.1/2", "BUB3_Chio_14034": "BUB3.3"}
MIN_ID, MIN_COV = 0.95, 0.90


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def poisson_binomial_tail(P):
    """P [rows, n] -> tail [rows, n + 1], tail[:, k] = P(K >= k) for K = sum of independent Bernoulli(P[:, t])"""
    R, n = P.shape
    dist = np.zeros((R, n + 1))
    dist[:, 0] = 1.0
    for t in range(n):
        q = P[:, t][:, None]
        new = dist * (1 - q)
        new[:, 1:] += dist[:, :-1] * q
        dist = new
    return np.cumsum(dist[:, ::-1], axis=1)[:, ::-1]


def branch_rates(hs, INF):
    den = INF.sum(0)
    return np.where(den > 0, (hs & INF).sum(0) / np.maximum(den, 1), 0.0)


def kuo_unit(gid):
    g = re.sub(r"\.(\d+|p\d+)$", "", gid)
    if g in KUO_ID:
        return KUO_ID[g]
    if g.startswith("Chio_scaffold_281") or g.startswith("KNL2_Chio_scaffold_281"):
        return "KNL2"
    return KUO_PREFIX.get(g.split("_")[0])


def parse_places(text):
    """'chr3_h2:24042152 id 1.000 cov 1.00; ...' -> [(place, identity, coverage)]"""
    out = []
    for part in str(text).split(";"):
        m = re.search(r"(\S+)\s+id\s+([0-9.]+)\s+cov\s+([0-9.]+)", part)
        if m:
            out.append((m.group(1), float(m.group(2)), float(m.group(3))))
    return out


def published_evidence(pub_dir, units):
    """(species, unit) -> text, for published proteins found whole in our assembly"""
    ev = {}
    pc = os.path.join(pub_dir, "published_check.tsv")
    if os.path.exists(pc):
        for r in read_tsv(pc):
            if r.get("verdict") != "found whole":
                continue
            names = [r["unit"]] if r["unit"] in units else [x.strip() for x in re.split(r"[,/]", r["unit"])
                                                            if x.strip() in units]
            for u in names:
                ev.setdefault((r["species"], u), f"published protein {r['published_protein']} whole at "
                                                 f"{r.get('best_place', '')} (published_check)")
    kd = os.path.join(pub_dir, "kuo_vs_ours")
    cur = os.path.join(kd, "curated.tsv")
    if os.path.exists(cur):
        for r in read_tsv(cur):
            u = kuo_unit(r["gene"])
            sp = "Chamaelirium_luteum" if "Chamaelirium" in r.get("set", "") or "_Clu_" in r["gene"] \
                else "Chionographis_japonica"
            pl = parse_places(r.get("our_places", ""))
            if u in units and pl and pl[0][1] >= MIN_ID and pl[0][2] >= MIN_COV:
                ev.setdefault((sp, u), f"Kuo 2025 {r['gene']} at {pl[0][0]}, identity {pl[0][1]:.3f}, coverage "
                                       f"{pl[0][2]:.2f} (kuo_vs_ours)")
    kn = os.path.join(kd, "knl2.tsv")
    if os.path.exists(kn) and "KNL2" in units:
        for r in read_tsv(kn):
            try:
                ok = float(r["identity"]) >= MIN_ID and float(r["coverage"]) >= MIN_COV and \
                    int(r.get("frameshifts") or 0) == 0 and int(r.get("stops") or 0) == 0
            except ValueError:
                ok = False
            if ok:
                ev.setdefault(("Chionographis_japonica", "KNL2"),
                              f"Kuo 2025 {r['model']} at {r['our_seq']}:{r['start']}, identity "
                              f"{float(r['identity']):.3f} (kuo_vs_ours)")
    return ev


def final_calls(calls, cases, pub):
    rows = []
    syn = {(r["species"], r["unit"]): r["verdict"] for r in cases}
    for r in calls:
        sp, u, c = r["species"], r["unit"], r["call"]
        state = "present" if c in PRESENT else "lost" if c in LOST else "unknown"
        ev = [f"panel {c or 'no call'}"]
        v = syn.get((sp, u), "")
        if v in SYNTENY:
            state = SYNTENY[v]
            ev.append(f"synteny: {v}")
        elif v:
            ev.append(f"synteny: {v} (panel stands)")
        if (sp, u) in pub:
            if state != "present":
                ev.append("published protein whole in our assembly: " + pub[(sp, u)])
            state = "present"
        rows.append(dict(species=sp, unit=u, complex=r.get("complex", ""), panel_call=c, synteny=v,
                         published=pub.get((sp, u), ""), final=state, evidence="; ".join(ev)))
    return rows


def all_lost(states):
    """True if every species lost it, False if any has it, None if that cannot be told"""
    if any(s == "present" for s in states):
        return False
    if states and all(s == "lost" for s in states):
        return True
    return None


def unit_events(fin, T, H, S):
    """(unit, transition) -> holo_loss, mono_loss, kept, stem_loss or open"""
    st = {(r["species"], r["unit"]): r["final"] for r in fin}
    units = list(dict.fromkeys(r["unit"] for r in fin))
    ev = {}
    for i, t in enumerate(T):
        for u in units:
            hs = [st.get((x, u), "unknown") for x in sorted(H[i])]
            ss = [st.get((x, u), "unknown") for x in sorted(S[i])]
            hl, sl = all_lost(hs), all_lost(ss)
            if hl is True and sl is False:
                ev[(u, t)] = "holo_loss"
            elif sl is True and hl is False:
                ev[(u, t)] = "mono_loss"
            elif hl is False and sl is False:
                ev[(u, t)] = "kept"
            elif hl is True and sl is True:
                ev[(u, t)] = "stem_loss"
            else:
                ev[(u, t)] = "open"
    return ev


def complex_scores(cx_units, uev, T, rates_by_lab, L):
    """per labelling: K (transitions with a holo-side loss) and expected, per complex"""
    names = list(cx_units)
    n = len(T)
    holo = np.zeros((len(names), n), dtype=bool)
    mono = np.zeros((len(names), n), dtype=bool)
    m = np.zeros((len(names), n), dtype=int)
    for ci, c in enumerate(names):
        for j, t in enumerate(T):
            es = [uev[(u, t)] for u in cx_units[c]]
            holo[ci, j] = any(e == "holo_loss" for e in es)
            mono[ci, j] = any(e == "mono_loss" for e in es)
            m[ci, j] = sum(e in ("holo_loss", "mono_loss", "kept") for e in es)
    K, EX, PS = np.zeros((L, len(names))), np.zeros((L, len(names))), np.ones((L, len(names)))
    PA = np.ones(L)
    for lab in range(L):
        swap = np.array([(lab >> i) & 1 for i in range(n)], dtype=bool)
        hs = (holo & ~swap) | (mono & swap)
        r = rates_by_lab[lab]
        P = np.where(m > 0, 1 - (1 - r[None, :]) ** m, 0.0)
        K[lab] = hs.sum(1)
        EX[lab] = P.sum(1)
        tail = poisson_binomial_tail(P)
        PS[lab] = tail[np.arange(len(names)), K[lab].astype(int)]
        PA[lab] = poisson_binomial_tail(P.reshape(1, -1))[0, int(K[lab].sum())]
    return names, holo, mono, m, K, EX, PS, PA


def read_fasta_headers(path):
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                yield line[1:].rstrip("\n")


def gene_go(species, obo_parents):
    """(species, gene) -> set of GO ids; term names and categories; coverage rows (per genome)"""
    g2go, names, cats, cov = {}, {}, {}, []
    for sp in species:
        fn = FANTASIA.format(sp=sp)
        ofa = OF_INPUT.format(sp=sp)
        of_genes = {h.split()[0] for h in read_fasta_headers(ofa)} if os.path.exists(ofa) else set()
        if not os.path.exists(fn):
            cov.append([sp, len(of_genes), 0, "", "no FANTASIA results"])
            continue
        tx2g = {}
        faa = FINAL_FAA.format(sp=sp)
        if os.path.exists(faa):
            for h in read_fasta_headers(faa):
                m = re.search(r"gene=(\S+)", h)
                if m:
                    tx2g[h.split()[0]] = m.group(1)
        want = {"query_accession", "accession", "go_id", "category", "go_description"}
        df = pd.read_csv(fn, usecols=lambda c: c in want, dtype=str).fillna("")
        qcol = "query_accession" if "query_accession" in df else "accession"
        if qcol not in df or "go_id" not in df:
            cov.append([sp, len(of_genes), 0, "", f"no query_accession or go_id column in {fn}"])
            continue
        df = df[df["go_id"].str.contains("GO:", regex=False)]
        uq = df[qcol].str.strip().unique()
        q2g = {}
        for q in uq:
            q2g[q] = tx2g.get(q) or (q if q in of_genes else None) or re.sub(r"\.(t|p|mRNA)?\d+$", "", q)
        df = df.assign(gene=df[qcol].str.strip().map(q2g))
        got = collections.defaultdict(set)
        for gname, gos in zip(df["gene"], df["go_id"]):
            for go in GO_RE.findall(gos):
                got[gname].add(sys.intern(go))
        if "go_description" in df:
            for go, nm in zip(df["go_id"], df["go_description"]):
                if nm and go not in names and GO_RE.fullmatch(go.strip()):
                    names[go.strip()] = nm
        if "category" in df:
            for go, c in zip(df["go_id"], df["category"]):
                if c and go not in cats and GO_RE.fullmatch(go.strip()):
                    cats[go.strip()] = c
        hit = sum(1 for x in of_genes if x in got)
        cov.append([sp, len(of_genes), hit, f"{hit / max(len(of_genes), 1):.1%}", ""])
        for gname, terms in got.items():
            if obo_parents:
                stack = list(terms)
                while stack:
                    x = stack.pop()
                    for par in obo_parents.get(x, ()):
                        if par not in terms:
                            terms.add(par)
                            stack.append(par)
            g2go[(sp, gname)] = terms
    return g2go, names, cats, cov


def read_obo(path):
    parents, names, cats, cur = collections.defaultdict(set), {}, {}, None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line == "[Term]":
                cur = None
            elif line.startswith("id: GO:"):
                cur = line[4:]
            elif cur and line.startswith("name: "):
                names[cur] = line[6:]
            elif cur and line.startswith("namespace: "):
                cats[cur] = line[11:]
            elif cur and line.startswith("is_a: GO:"):
                parents[cur].add(line[6:16])
            elif cur and line.startswith("relationship: part_of GO:"):
                parents[cur].add(line[22:32])
    return parents, names, cats


def family_members(res_dir):
    fam = collections.defaultdict(list)
    for fn in ("Orthogroups.tsv", "Orthogroups_UnassignedGenes.tsv"):
        p = os.path.join(res_dir, "Orthogroups", fn)
        if not os.path.exists(p):
            continue
        with open(p) as fh:
            head = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                f = line.rstrip("\n").split("\t")
                for sp, cell in zip(head[1:], f[1:]):
                    fam[f[0]] += [(sp, x.strip()) for x in cell.split(",") if x.strip()]
    return fam


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", required=True)
    ap.add_argument("--obo", help="go-basic.obo: propagate terms to their is_a and part_of ancestors")
    ap.add_argument("--min-share", type=float, default=0.3, help="share of a family's annotated members (0.3)")
    ap.add_argument("--min-families", type=int, default=5)
    ap.add_argument("--max-families", type=int, default=500)
    ap.add_argument("--published-dir", default="logs/gene_scan/published")
    a = ap.parse_args()
    cfg = load_cfg(a.config)
    out = cfg["out"]
    sdir = os.path.join(out, "sets")
    os.makedirs(sdir, exist_ok=True)
    alphas = [float(x) for x in cfg.get("family_alpha", [0.001, 0.0001])]
    lines = []

    def say(s=""):
        print(s, flush=True)
        lines.append(s)

    d = load_run(out, "main")
    T, HL, ML, INF = d["T"], d["HL"], d["ML"], d["INF"]
    n, L = len(T), 2 ** len(T)
    rates = []
    for lab in range(L):
        swap = np.array([(lab >> i) & 1 for i in range(n)], dtype=bool)
        rates.append(branch_rates((HL & ~swap) | (ML & swap), INF))
    say(f"plan step 7, gene sets against the {L} labellings (scan_sets.py): {d['n']} families, {n} transitions "
        f"({', '.join(T)})")
    say("  genome-wide family loss rate of each holo branch (step 2): "
        + ", ".join(f"{t} {r:.2%}" for t, r in zip(T, rates[0])))

    # 1) final calls of the panel genes
    pdir = os.path.join(out, "panel")
    cfn = os.path.join(pdir, "calls.tsv")
    if not os.path.exists(cfn):
        sys.exit(f"{cfn} missing: run scan_panel.py (step 5) first")
    calls = read_tsv(cfn)
    sfn = os.path.join(out, "synteny", "cases.tsv")
    cases = read_tsv(sfn) if os.path.exists(sfn) else []
    units = set(r["unit"] for r in calls)
    pub = published_evidence(a.published_dir, units)
    fin = final_calls(calls, cases, pub)
    pd.DataFrame(fin).to_csv(os.path.join(sdir, "final_calls.tsv"), sep="\t", index=False)
    changed = [r for r in fin if (r["panel_call"] in PRESENT) != (r["final"] == "present")
               or (r["panel_call"] in LOST and r["final"] == "unknown")]
    say()
    say(f"1) final calls of the panel genes: {len(fin)} gene x genome calls; synteny verdicts for {len(cases)}; "
        f"published proteins whole in our assembly for {len(pub)}")
    tally = collections.Counter(r["final"] for r in fin)
    say("   " + ", ".join(f"{k} {v}" for k, v in sorted(tally.items())))
    say(f"   calls the evidence changed ({len(changed)}):")
    for r in sorted(changed, key=lambda x: (x["species"], x["unit"])):
        say(f"     {r['species']:<26} {r['unit']:<14} panel {r['panel_call']:<10} -> {r['final']:<8} "
            f"({r['evidence'].split('; ', 1)[1] if '; ' in r['evidence'] else ''})"[:200])

    # 2) complexes
    uev = unit_events(fin, T, d["H"], d["S"])
    cx_units = collections.OrderedDict()
    for r in calls:
        if r.get("complex"):
            cx_units.setdefault(r["complex"], [])
            if r["unit"] not in cx_units[r["complex"]]:
                cx_units[r["complex"]].append(r["unit"])
    names, holo, mono, m, K, EX, PS, PA = complex_scores(cx_units, uev, T, rates, L)
    crow = []
    for ci, c in enumerate(names):
        for j, t in enumerate(T):
            crow.append([c, t, m[ci, j], ",".join(u for u in cx_units[c] if uev[(u, t)] == "holo_loss"),
                         ",".join(u for u in cx_units[c] if uev[(u, t)] == "mono_loss"),
                         ",".join(u for u in cx_units[c] if uev[(u, t)] == "stem_loss"),
                         ",".join(u for u in cx_units[c] if uev[(u, t)] == "open")])
    pd.DataFrame(crow, columns=["complex", "transition", "informative_genes", "holo_loss", "mono_loss", "stem_loss",
                                "open"]).to_csv(os.path.join(sdir, "complex_transitions.tsv"), sep="\t", index=False)
    trow = []
    for ci, c in enumerate(names):
        v = PS[:, ci]
        trow.append([c, len(cx_units[c]), int(K[0, ci]), round(float(EX[0, ci]), 2),
                     ",".join(T[j] for j in np.where(holo[ci])[0]), ",".join(T[j] for j in np.where(mono[ci])[0]),
                     float((K[:, ci] >= K[0, ci] - 1e-12).mean()), float((v <= v[0] + 1e-12).mean())])
    tot_raw = K.sum(1)
    trow.append(["all complexes", sum(len(v) for v in cx_units.values()), int(tot_raw[0]),
                 round(float(EX[0].sum()), 2), "", "", float((tot_raw >= tot_raw[0] - 1e-12).mean()),
                 float((PA <= PA[0] + 1e-12).mean())])
    tdf = pd.DataFrame(trow, columns=["complex", "genes", "transitions_with_holo_loss", "expected_from_rates",
                                      "holo_loss_in", "mono_loss_in", "p_raw", "p_rate_adjusted"])
    tdf.to_csv(os.path.join(sdir, "complex_tests.tsv"), sep="\t", index=False)
    say()
    say(f"2) complexes: transitions with a holo-branch loss of some gene of the complex, against the {L - 1} swaps "
        "(raw; and rate-adjusted: the chance of that many at each branch's genome-wide loss rate, smaller ranks "
        "higher); per transition the genes lost on the holo branch, on the mono branch, and on the stem (both)")
    by_cx = collections.defaultdict(list)
    for c, t, mi, hl, ml, sl, op in crow:
        by_cx[c].append((t, hl, ml, sl, op))
    for _, r in tdf.iterrows():
        say(f"   {r['complex']:<14} genes {r['genes']:>3}  holo-loss transitions {r['transitions_with_holo_loss']} "
            f"(expected {r['expected_from_rates']:.2f})  raw {fmt_p(r['p_raw'], L)}, rate-adjusted "
            f"{fmt_p(r['p_rate_adjusted'], L)}")
        if r["complex"] in by_cx:
            parts = [f"{kind} {t} {genes}" for t, hl, ml, sl, op in by_cx[r["complex"]]
                     for kind, genes in (("holo", hl), ("mono", ml), ("stem", sl)) if genes]
            say("      " + ("; ".join(parts) if parts else "no loss on either side"))

    # 3) GO terms
    say()
    obo = read_obo(a.obo) if a.obo else ({}, {}, {})
    g2go, gnames, gcats, cov = gene_go(d["species"], obo[0])
    pd.DataFrame(cov, columns=["species", "genes_in_orthofinder_input", "genes_with_go", "share", "note"]).to_csv(
        os.path.join(sdir, "go_coverage.tsv"), sep="\t", index=False)
    say("3) GO terms (FANTASIA): genes of OrthoFinder's input with a term, per genome: "
        + ", ".join(f"{r[0]} {r[3] or 'none'}" for r in cov))
    if not g2go:
        say("   no FANTASIA results found: GO part skipped")
    else:
        fam = family_members(cfg["orthofinder"])
        fidx = {f: i for i, f in enumerate(d["genes"]["family"])}
        term_fams = collections.defaultdict(list)
        n_ann = 0
        for f, mem in fam.items():
            if f not in fidx:
                continue
            ann = [g2go[x] for x in mem if x in g2go]
            if not ann:
                continue
            n_ann += 1
            need = max(1, math.ceil(a.min_share * len(ann)))
            cnt = collections.Counter(go for s in ann for go in s)
            for go, c in cnt.items():
                if c >= need:
                    term_fams[go].append(fidx[f])
        any_inf = INF.any(1)
        terms = [go for go, fs in term_fams.items()
                 if a.min_families <= int(any_inf[fs].sum()) <= a.max_families]
        terms.sort()
        say(f"   {n_ann} families with a term; {len(term_fams)} terms, {len(terms)} with {a.min_families}-"
            f"{a.max_families} informative families")
        if terms:
            idx = np.concatenate([np.array(sorted(term_fams[go]), dtype=int) for go in terms])
            sizes = np.array([len(term_fams[go]) for go in terms])
            starts = np.concatenate([[0], np.cumsum(sizes)[:-1]])
            mt = np.add.reduceat(INF[idx].astype(np.int32), starts, axis=0)
            G = np.zeros((L, len(alphas)), dtype=int)
            PT, KR = np.ones((L, len(terms))), np.zeros((L, len(terms)))
            p_real = k_real = e_real = obs_real = None
            for lab in range(L):
                swap = np.array([(lab >> i) & 1 for i in range(n)], dtype=bool)
                hs = ((HL & ~swap) | (ML & swap)) & INF
                obs = np.add.reduceat(hs[idx].astype(np.int32), starts, axis=0) > 0
                P = np.where(mt > 0, 1 - (1 - rates[lab][None, :]) ** mt, 0.0)
                k = obs.sum(1)
                tail = poisson_binomial_tail(P)
                pt = np.where(k > 0, tail[np.arange(len(terms)), k], 1.0)
                for j, al in enumerate(alphas):
                    G[lab, j] = int((pt <= al).sum())
                PT[lab], KR[lab] = pt, k
                if lab == 0:
                    p_real, k_real, e_real, obs_real = pt, k, P.sum(1), obs
            gt = pd.DataFrame(dict(go_id=terms, category=[gcats.get(x, obo[2].get(x, "")) for x in terms],
                                   name=[gnames.get(x, obo[1].get(x, "")) for x in terms],
                                   families=sizes, informative=[int(any_inf[term_fams[x]].sum()) for x in terms],
                                   transitions_with_holo_loss=k_real, expected=np.round(e_real, 2),
                                   p_raw=(KR >= KR[0][None, :] - 1e-12).mean(0),
                                   p_rate_adjusted=(PT <= PT[0][None, :] + 1e-12).mean(0), p_term=p_real,
                                   holo_loss_in=[",".join(T[j] for j in np.where(obs_real[i])[0])
                                                 for i in range(len(terms))]))
            gt = gt.sort_values(["p_raw", "p_term", "transitions_with_holo_loss"], ascending=[True, True, False])
            gt.to_csv(os.path.join(sdir, "go_terms.tsv"), sep="\t", index=False, float_format="%.3g")
            grow = [[f"terms with p_term <= {al:g}", int(G[0, j]), float(np.median(G[1:, j])), int(G[1:, j].max()),
                     float((G[:, j] >= G[0, j]).mean())] for j, al in enumerate(alphas)]
            pd.DataFrame(grow, columns=["test", "observed", "swaps_median", "swaps_max", "p_swaps"]).to_csv(
                os.path.join(sdir, "go_tests.tsv"), sep="\t", index=False)
            say("   genome-wide GO test (terms whose holo-branch losses fall at more transitions than their branch "
                "rates make likely), the real labelling against the swaps:")
            for r in grow:
                say(f"     {r[0]:<24} observed {r[1]:>4}  swaps median {r[2]:>6.1f}, max {r[3]:>4}  {fmt_p(r[4], L)}")
            say(f"   the 12 terms first by their own raw swap test (p_raw: share of labellings with as many holo-loss "
                f"transitions; {int((gt.p_raw <= 1 / L + 1e-12).sum())} of {len(terms)} terms at 1/{L}, about "
                f"{len(terms) / L:.1f} by chance), then by p_term:")
            for _, r in gt.head(12).iterrows():
                say(f"     {r['go_id']} {str(r['name'])[:44]:<44} {r['category'][:1] if r['category'] else ' '} "
                    f"families {r['families']:>4}  holo-loss transitions {r['transitions_with_holo_loss']} "
                    f"({r['holo_loss_in']}), expected {r['expected']:.2f}, raw {fmt_p(r['p_raw'], L)}, "
                    f"p_term {r['p_term']:.1e}")
    with open(os.path.join(sdir, "summary_sets.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    say(f"written: {sdir}/final_calls.tsv, complex_transitions.tsv, complex_tests.tsv, go_terms.tsv, go_tests.tsv, "
        "go_coverage.tsv, summary_sets.txt")


if __name__ == "__main__":
    main()
