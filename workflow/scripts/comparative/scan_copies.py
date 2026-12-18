#!/usr/bin/env python3
"""scan_copies.py -- do holocentric branches gain copies of the same gene families more often than chance?
Step 8 of the plan "Branch-level loss scan over seven origins, verified on genomes", genome-wide (2026-12-18: every
family, not only CENH3, SYN4 and the other panel genes; T3 and T4 count as two origins). Reads what scan_events.py
wrote for the main run: <out>/main/genes.tsv (genes per species per family: OrthoFinder's root HOGs on OrthoFinder's
input, one haplotype or collapsed set per genome) and transitions.tsv; the roles (config/gene_scan.csv) and the
declared tree.

Copy number
  usual copies   b = a genome's median gene count over the families with genes in every genome (2 where the gene
                 set holds two subgenomes or haplotypes, as in C. campestris)
  relative copies  log2(genes / b) per family and genome
  per transition holo = mean over the holo species; sister = mean over the monocentric species of the sister clade
                 (T4: Juncus, because Luzula made its own transition, T3: with Luzula on the sister side a gain in
                 Luzula reads as a sister gain at T4); outgroup = mean over the monocentric species of the nearest
                 ring of the tree outside both that has any (T3: Oryza, because the Cyperaceae are holocentric).
                 Juncus is the sister of both T3 and T4 (two origins, the user's decision of 2026-12-18): a copy that
                 Juncus alone gained is a sister gain at both, so with no sister gain allowed (below) it cannot make a
                 family count; and under a labelling that swaps both, Juncus is the holo side of both, so there the
                 two count as one transition (one branch, one event; otherwise each Juncus gain counts twice and the
                 swaps outscore a planted signal: synthetic data, p 0.02-0.12)
  informative    the family has genes in every one of those species (whether it is there at all is step 2's question)
  holo gain      holo >= sister + 1 and holo >= outgroup + 1 (at least twice the copies of both); sister gain: the
                 same with holo and sister exchanged. The outgroup says on which side a difference arose: a copy lost
                 in Juncus alone is no gain in Luzula or in the Cyperaceae
Test (as step 3, gains in place of losses; scan_tiers.labellings): the 2^n labellings that exchange the holo and the
sister side of any subset of transitions (128 for 7), the real one among them; tiers (families gained on >= k holo
branches) against the swaps and against branch rates; the rate-adjusted genome-wide test (p_family = chance of at
least as many holo gains at each branch's own gain rate; families with p_family <= alpha and no sister gain); the
smallest possible p is 1/2^n. No sister gain, where step 3 allows one mono loss: copy numbers are noisier than
presence, and with one sister gain allowed a swap of a single transition keeps nearly every planted family (4 holo
gains and 1 sister gain), so the real labelling could not stand out (synthetic data: p 0.02-0.05 for 15 planted
families gained on 5 of 7 branches; with none allowed, p = 1/128). --max-sister-gains changes it.
Outputs in <out>/copies/: copies.tsv (family x transition: relative copies of holo, sister and outgroup, event),
copy_tiers.tsv, ranked_copies.tsv (families with >= 2 holo gains, by p_family; with --diamond each named by the
Arabidopsis protein nearest its longest member), named_copies.tsv (the families of the panel genes), copies.png,
summary_copies.txt.
usage: python3 scan_copies.py --config config/gene_scan_analysis.yaml [--diamond PATH] [--min-log2 1] [--threads 8]
       [--note TEXT]    (TEXT is written on the figure; the synthetic test writes that its data are synthetic)
Run from the repository root after scan_events.py. numpy, pandas, PyYAML; matplotlib for the figure; DIAMOND only
for the names.
"""
import argparse
import collections
import os
import sys
import warnings

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from scan_genome_check import PROTEINS, load_cfg, outgroup_rings, parse_newick, read_fasta  # noqa: E402
from scan_tiers import fmt_p, tail_probs, tier_table  # noqa: E402

N_NAMED = 40                  # families named by their nearest Arabidopsis protein


def labellings(d, max_abs, kmin, mmax, alphas, groups):
    """scan_tiers.labellings for gains, where transitions with the same sister species (groups: lists of column
    indices) become one when a labelling swaps all of them: their holo side is then one branch. Scores of every
    labelling (0 = real): O, E [L, set, k]; C [L, set]; G [L, set, alpha]; N [L, set]; p_family under the real one"""
    T, HL, ML, INF, PRES = d["T"], d["HL"], d["ML"], d["INF"], d["PRES"]
    n = len(T)
    L = 2 ** n
    O, E = np.zeros((L, 2, n + 1)), np.zeros((L, 2, n + 1))
    C, N = np.zeros((L, 2), dtype=int), np.zeros((L, 2), dtype=int)
    G = np.zeros((L, 2, len(alphas)), dtype=int)
    any_inf = INF.any(axis=1)
    p_real = np.full(d["n"], np.nan)
    for lab in range(L):
        swap = np.array([(lab >> i) & 1 for i in range(n)], dtype=bool)
        hs = (HL & ~swap) | (ML & swap)
        ms = (ML & ~swap) | (HL & swap)
        inf = INF.copy()
        keep = list(range(n))
        for grp in groups:
            if len(grp) > 1 and all(swap[i] for i in grp):
                j = grp[0]
                hs[:, j] = hs[:, grp].any(1)
                ms[:, j] = ms[:, grp].any(1)
                inf[:, j] = inf[:, grp].any(1)
                keep = [i for i in keep if i not in grp[1:]]
        hs, ms, inf = hs[:, keep], ms[:, keep], inf[:, keep]
        KH, KM = hs.sum(1), ms.sum(1)
        holo_sp = set()
        for i in range(n):
            holo_sp |= d["S"][i] if swap[i] else d["H"][i]
        mono_idx = [j for j, sp in enumerate(d["species"]) if sp not in holo_sp]
        conserved = PRES[:, mono_idx].sum(1) >= len(mono_idx) - max_abs
        for s_, m in enumerate((any_inf, any_inf & conserved)):
            N[lab, s_] = m.sum()
            if not m.any():
                continue
            inf_m = inf[m]
            den = inf_m.sum(0)
            p = np.where(den > 0, (hs[m] & inf_m).sum(0) / np.maximum(den, 1), 0.0)
            tail = tail_probs(p, inf_m)
            E[lab, s_, :tail.shape[1]] = tail.sum(0)
            kh, km = KH[m], KM[m]
            O[lab, s_] = [(kh >= k).sum() for k in range(n + 1)]
            C[lab, s_] = ((kh >= kmin) & (km <= mmax)).sum()
            pf = np.where(kh > 0, tail[np.arange(m.sum()), np.minimum(kh, tail.shape[1] - 1)], 1.0)
            for j, a_ in enumerate(alphas):
                G[lab, s_, j] = ((pf <= a_) & (km <= mmax)).sum()
            if lab == 0 and s_ == 0:
                p_real[np.where(m)[0]] = pf
    return O, E, C, G, N, p_real


def roles_table(path):
    import csv
    with open(path, newline="") as fh:
        return {r["species_id"].strip(): (r.get("centromere") or "").strip() for r in csv.DictReader(fh)
                if (r.get("species_id") or "").strip()}


def plot(d, O, E, G, alphas, mmax, path, note=""):
    """Row 1: families gained on >= k holo branches: the real labelling (purple), each swapped labelling (grey), the
    expectation from branch rates (dashes). Row 2: the rate-adjusted genome-wide test. Columns: all informative
    families, families conserved in monocentric genomes."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    n, L = len(d["T"]), O.shape[0]
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.6))
    for s, title in enumerate(("all informative families", "conserved in monocentric genomes")):
        ax = axes[0, s]
        ks = np.arange(1, n + 1)
        for lab in range(1, L):
            ax.plot(ks, O[lab, s, 1:], color="#c9c9c9", lw=0.6, zorder=1)
        ax.plot(ks, E[0, s, 1:], color="black", lw=1, ls="--", zorder=2, label="expected from branch rates")
        ax.plot(ks, O[0, s, 1:], color="#6a3d9a", lw=1.8, marker="o", ms=3.5, zorder=3, label="real labelling")
        ax.plot([], [], color="#c9c9c9", lw=0.8, label=f"{L - 1} swapped labellings")
        ax.set_yscale("symlog", linthresh=1)
        ax.set_xticks(ks)
        ax.set_xlabel("holo branches with a gain, at least", fontsize=8)
        ax.set_ylabel("families", fontsize=8)
        ax.set_title(title, fontsize=8.5, loc="left")
        ax.tick_params(labelsize=7)
        for sp_ in ("top", "right"):
            ax.spines[sp_].set_visible(False)
        ax2 = axes[1, s]
        for j, a in enumerate(alphas):
            v = G[:, s, j]
            ax2.scatter(np.full(L - 1, j) + np.linspace(-0.18, 0.18, L - 1), v[1:], s=6, color="#9a9a9a", zorder=1)
            ax2.scatter([j], [v[0]], s=40, marker="D", color="#6a3d9a", zorder=3)
            p = float((v >= v[0] - 1e-12).mean())
            ax2.text(j + 0.25, v[0], fmt_p(p, L), fontsize=7, va="center")
        ax2.set_xticks(range(len(alphas)))
        ax2.set_xticklabels([f"p_family \u2264 {a:g}\n\u2264 {mmax} sister gain" for a in alphas], fontsize=7)
        ax2.set_xlim(-0.6, len(alphas) - 0.3)
        ax2.set_ylabel("families", fontsize=8)
        ax2.tick_params(labelsize=7)
        for sp_ in ("top", "right"):
            ax2.spines[sp_].set_visible(False)
    axes[0, 0].legend(fontsize=6.5, frameon=False, loc="upper right")
    axes[1, 0].set_title("rate-adjusted test: real labelling (diamond) against the swaps (grey)", fontsize=8.5,
                         loc="left")
    if note:
        fig.suptitle(note, fontsize=9, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.95 if note else 1))
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", required=True)
    ap.add_argument("--diamond", help="names the top families by their nearest Arabidopsis protein")
    ap.add_argument("--min-log2", type=float, default=1.0, help="a gain: at least this many doublings (default 1)")
    ap.add_argument("--max-sister-gains", type=int, default=0, help="sister gains a family may have (default 0)")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--note", default="")
    a = ap.parse_args()
    cfg = load_cfg(a.config)
    out = cfg["out"]
    run = os.path.join(out, "main")
    cdir = os.path.join(out, "copies")
    os.makedirs(cdir, exist_ok=True)
    lines = []

    def say(s=""):
        print(s, flush=True)
        lines.append(s)

    for fn in ("genes.tsv", "transitions.tsv"):
        if not os.path.exists(os.path.join(run, fn)):
            sys.exit(f"{run}/{fn} missing: run scan_events.py first")
    g = pd.read_csv(os.path.join(run, "genes.tsv"), sep="\t", dtype={"family": str}, low_memory=False)
    tr = pd.read_csv(os.path.join(run, "transitions.tsv"), sep="\t", dtype=str)
    sp_cols = [c for c in g.columns if c.startswith("n_") and c not in ("n_genes", "n_species", "n_informative")]
    species = [c[2:] for c in sp_cols]
    col = {sp: i for i, sp in enumerate(species)}
    N = g[sp_cols].to_numpy().astype(float)
    F = len(g)
    cen = roles_table(cfg["roles"])
    root = parse_newick(open(cfg["species_tree"]).read())
    every = (N > 0).all(axis=1)
    base = np.array([max(1.0, float(np.median(N[every, j]))) if every.any() else 1.0 for j in range(len(species))])
    with np.errstate(divide="ignore"):
        X = np.where(N > 0, np.log2(np.maximum(N, 1e-9) / base), np.nan)
    thr = a.min_log2
    say(f"plan step 8, genome-wide copy number (scan_copies.py): {F} families, {len(species)} genomes, "
        f"{len(tr)} transitions; a gain = at least {2 ** thr:g}x the copies of both the sister and the outgroup")
    odd = [f"{sp} {int(b)}" for sp, b in zip(species, base) if b != 1]
    say(f"usual copies per gene (median over the {int(every.sum())} families with genes in every genome): "
        + ((", ".join(odd) + (" (all others 1)" if (base == 1).any() else "")) if odd else "1 in every genome"))
    T, HG, SG, INF, Hs, Ss, rows_t = [], [], [], [], [], [], []
    for _, r in tr.iterrows():
        t = r["transition"]
        H = [x for x in str(r["holo"]).split(",") if x in col]
        S_all = [x for x in str(r["sister"]).split(",") if x in col]
        S = [x for x in S_all if cen.get(x) == "monocentric"]
        try:
            rings = outgroup_rings(root, set(H) | set(S_all))
        except SystemExit:
            rings = []
        O_ = next(([x for x in ring if cen.get(x) == "monocentric" and x in col] for ring in rings
                   if any(cen.get(x) == "monocentric" and x in col for x in ring)), [])
        if not H or not S or not O_:
            say(f"  {t}: skipped (holo {H}, monocentric sister {S}, monocentric outgroup {O_})")
            continue
        hi, si, oi = [col[x] for x in H], [col[x] for x in S], [col[x] for x in O_]
        inf = (N[:, hi + si + oi] > 0).all(axis=1)
        with warnings.catch_warnings():         # families absent from a whole side are not informative anyway
            warnings.simplefilter("ignore", RuntimeWarning)
            h, s, o = (np.nanmean(X[:, idx], axis=1) if len(idx) > 1 else X[:, idx[0]] for idx in (hi, si, oi))
        hg = inf & (h - s >= thr) & (h - o >= thr)
        sg = inf & (s - h >= thr) & (s - o >= thr)
        T.append(t)
        HG.append(hg)
        SG.append(sg)
        INF.append(inf)
        Hs.append(set(H))
        Ss.append(set(S_all))
        rows_t.append((t, H, S, O_, h, s, o, inf, hg, sg))
        say(f"  {t}: holo {','.join(H)} | sister {','.join(S)} | outgroup {','.join(O_)}: {int(inf.sum())} "
            f"informative families, holo gains {int(hg.sum())} ({hg.sum() / max(inf.sum(), 1):.1%}), sister gains "
            f"{int(sg.sum())} ({sg.sum() / max(inf.sum(), 1):.1%})")
    if not T:
        sys.exit("no transition with holo, monocentric sister and monocentric outgroup species")
    HG, SG, INF = np.column_stack(HG), np.column_stack(SG), np.column_stack(INF)
    d = dict(T=T, HL=HG, ML=SG, INF=INF, PRES=N > 0, species=species, H=Hs, S=Ss, n=F, genes=g)
    max_abs = int(cfg["conserved_in_mono"]["max_absent"])
    kmin = int(cfg["candidate_tier"]["min_holo_losses"])
    mmax = a.max_sister_gains
    alphas = [float(x) for x in cfg.get("family_alpha", [0.001, 0.0001])]
    sis = collections.defaultdict(list)
    for j, (t, H, S, O_, *_rest) in enumerate(rows_t):
        sis[tuple(sorted(S))].append(j)
    groups = [v for v in sis.values() if len(v) > 1]
    if groups:
        say("  transitions with the same sister, one transition when a labelling swaps all of them: "
            + "; ".join("+".join(T[j] for j in grp) for grp in groups))
    O, E, C, G, NN, p_real = labellings(d, max_abs, kmin, mmax, alphas, groups)
    tab = tier_table("main", d, O, E, C, G, NN, kmin, mmax, alphas)
    tab["k"] = (tab["k"].str.replace("holo losses", "holo gains").str.replace("mono", "sister gains")
                .str.replace(" holo,", " holo gains,"))
    tab.to_csv(os.path.join(cdir, "copy_tiers.tsv"), sep="\t", index=False)
    L = O.shape[0]
    say()
    say(f"tiers and the genome-wide test against {L - 1} swapped labellings (p = share of labellings scoring at least "
        "as high as the real one):")
    for _, r in tab.iterrows():
        say(f"  {r['set']:<18} {r['test']:<12} {r['k']:<34} observed {r['observed']:>5}  swaps median "
            f"{r['swaps_median']:>6.1f}, max {r['swaps_max']:>5}  {fmt_p(r['p_swaps'], L)}"
            + (f"  (expected from branch rates {r['expected_branch_rates']:.1f})"
               if r["test"] == "tier" and not np.isnan(r["expected_branch_rates"]) else ""))
    # per family x transition
    recs = []
    for t, H, S, O_, h, s, o, inf, hg, sg in rows_t:
        ev = np.where(~inf, "not informative", np.where(hg, "holo_gain", np.where(sg, "sister_gain", "kept")))
        for i in np.where(inf | hg | sg)[0]:
            recs.append((g["family"].iat[i], t, round(float(h[i]), 3), round(float(s[i]), 3), round(float(o[i]), 3),
                         ev[i]))
    pd.DataFrame(recs, columns=["family", "transition", "holo_log2", "sister_log2", "outgroup_log2", "event"]).to_csv(
        os.path.join(cdir, "copies.tsv"), sep="\t", index=False)
    kh, ks = HG.sum(1), SG.sum(1)
    rk = pd.DataFrame(dict(family=g["family"], p_family=p_real, k_holo=kh,
                           holo_gain_in=[",".join(T[j] for j in np.where(HG[i])[0]) for i in range(F)],
                           k_sister=ks, sister_gain_in=[",".join(T[j] for j in np.where(SG[i])[0]) for i in range(F)],
                           n_informative=INF.sum(1), n_genes=g["n_genes"] if "n_genes" in g else N.sum(1)))
    rk = rk[rk.k_holo >= 2].sort_values(["p_family", "k_holo"], ascending=[True, False])
    # names of the top families: the Arabidopsis protein nearest the longest member
    names = {}
    pdir = os.path.join(out, "panel")
    ogt = os.path.join(cfg["orthofinder"], "Orthogroups", "Orthogroups.tsv")
    if a.diamond and len(rk) and os.path.exists(ogt) and os.path.exists(os.path.join(pdir, "at_all.faa")):
        from scan_panel import blastp, makedb
        want = set(rk.family.head(N_NAMED))
        members = collections.defaultdict(list)
        with open(ogt) as fh:
            head = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                f_ = line.rstrip("\n").split("\t")
                if f_[0] in want:
                    for sp, cell in zip(head[1:], f_[1:]):
                        members[f_[0]] += [(sp, x.strip()) for x in cell.split(",") if x.strip()]
        need = collections.defaultdict(set)
        for fam, lst in members.items():
            for sp, gid in lst:
                need[sp].add(gid)
        seqs = {}
        for sp, ids in need.items():
            fn = PROTEINS.format(sp=sp)
            if os.path.exists(fn):
                for k, v in read_fasta(fn, ids).items():
                    seqs[(sp, k)] = v.replace("*", "")
        qfa = os.path.join(cdir, "top_families.faa")
        with open(qfa, "w") as fh:
            for fam, lst in members.items():
                best = max(((seqs.get(m, ""), m) for m in lst), key=lambda x: len(x[0]), default=("", None))
                if best[0]:
                    fh.write(f">{fam}\n{best[0]}\n")
        log = open(os.path.join(cdir, "diamond.log"), "w")
        db = os.path.join(cdir, "at_all")
        makedb(a.diamond, os.path.join(pdir, "at_all.faa"), db, log)
        desc = {}
        dfn = os.path.join(pdir, "arabidopsis_descriptions.tsv")
        if os.path.exists(dfn):
            with open(dfn) as fh:
                for line in fh:
                    k, _, v = line.rstrip("\n").partition("\t")
                    desc[k] = v
        for r in blastp(a.diamond, qfa, db, os.path.join(cdir, "top_vs_arabidopsis.tsv"), a.threads, "1e-5", 1,
                        log, mode="--sensitive"):
            if r["q"] not in names:
                agi = r["s"].split("|")[-1]
                names[r["q"]] = f"{agi} {desc.get(agi, '')}".strip()
    rk.insert(1, "arabidopsis_nearest", [names.get(f, "") for f in rk.family])
    rk.to_csv(os.path.join(cdir, "ranked_copies.tsv"), sep="\t", index=False)
    say()
    say(f"families with holo gains on >= 2 branches: {len(rk)}; the 25 with the smallest p_family "
        "(chance of that many holo gains at the branches' own gain rates):")
    for _, r in rk.head(25).iterrows():
        say(f"  {r['family']:<12} p {r['p_family']:.1e}  holo gains {r['k_holo']} ({r['holo_gain_in']}), sister "
            f"gains {r['k_sister']}{' (' + r['sister_gain_in'] + ')' if r['sister_gain_in'] else ''}, informative "
            f"{r['n_informative']}  {str(r['arabidopsis_nearest'])[:70]}")
    # the panel genes' families
    mfn = os.path.join(pdir, "members.tsv")
    if os.path.exists(mfn):
        mem = pd.read_csv(mfn, sep="\t", dtype=str)
        fam_units = mem.dropna(subset=["family"]).groupby("family")["unit"].apply(lambda x: ",".join(sorted(set(x))))
        idx = {f: i for i, f in enumerate(g["family"])}
        nrows = []
        for fam, units in fam_units.items():
            if fam not in idx:
                continue
            i = idx[fam]
            parts = []
            for j, (t, H, S, O_, h, s, o, inf, hg, sg) in enumerate(rows_t):
                if inf[i]:
                    parts.append(f"{t} {h[i] - s[i]:+.1f}" + ("*" if hg[i] else "~" if sg[i] else ""))
            nrows.append((units, fam, int(kh[i]), int(ks[i]), float(p_real[i]) if not np.isnan(p_real[i]) else "",
                          " ".join(parts)))
        nrows.sort()
        pd.DataFrame(nrows, columns=["units", "family", "k_holo", "k_sister", "p_family",
                                     "holo_minus_sister_log2"]).to_csv(os.path.join(cdir, "named_copies.tsv"),
                                                                       sep="\t", index=False)
        say()
        say("the panel genes' families (holo minus sister, log2 of relative copies, per informative transition; "
            "* holo gain, ~ sister gain):")
        for units, fam, k1, k2, p, parts in nrows:
            if k1 or k2:
                say(f"  {units[:28]:<28} {fam:<12} holo gains {k1}, sister gains {k2}: {parts}")
        say(f"  ({sum(1 for x in nrows if not (x[2] or x[3]))} other panel families: no gain on either side)")
    try:
        plot(d, O, E, G, alphas, mmax, os.path.join(cdir, "copies.png"), a.note or cfg.get("figure_note", ""))
        say(f"figure: {cdir}/copies.png")
    except Exception as ex:  # the tables stand without the figure
        say(f"figure not drawn: {ex}")
    with open(os.path.join(cdir, "summary_copies.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    say(f"written: {cdir}/copies.tsv, copy_tiers.tsv, ranked_copies.tsv, named_copies.tsv, summary_copies.txt")


if __name__ == "__main__":
    main()
