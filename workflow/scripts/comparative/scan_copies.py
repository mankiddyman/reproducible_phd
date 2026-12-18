#!/usr/bin/env python3
"""scan_copies.py -- do holocentric branches change the copy number of the same gene families, up or down, more often
than chance?
Step 8 of the plan "Branch-level loss scan over seven origins, verified on genomes", genome-wide (2026-12-18: every
family, not only CENH3, SYN4 and the other panel genes; T3 and T4 count as two origins; gains and decreases both, the
user's request of the same day). Reads what scan_events.py wrote for the main run: <out>/main/genes.tsv (genes per
species per family: OrthoFinder's root HOGs on OrthoFinder's input, one haplotype or collapsed set per genome) and
transitions.tsv; the roles (config/gene_scan.csv) and the declared tree; the panel's calls.tsv for the panel genes.

Copy number
  usual copies   b = a genome's median gene count over the families with genes in every genome (2 where the gene
                 set holds two subgenomes or haplotypes, as in C. campestris)
  relative copies  log2(genes / b) per family and genome
  per transition holo = mean over the holo species; sister = mean over the monocentric species of the sister clade
                 (T4: Juncus, because Luzula made its own transition, T3: with Luzula on the sister side a gain in
                 Luzula reads as a sister gain at T4); outgroup = mean over the monocentric species of the nearest
                 ring of the tree outside both that has any (T3: Oryza, because the Cyperaceae are holocentric).
                 Juncus is the sister of both T3 and T4 (two origins, the user's decision of 2026-12-18): a change
                 that Juncus alone made is a sister event at both, so with no sister event allowed (below) it cannot
                 make a family count; under a labelling that swaps both, Juncus is the holo side of both, so there the
                 two count as one branch (one event, one rate; otherwise each Juncus event counts twice and the swaps
                 outscore a planted signal: synthetic data, p 0.02-0.12); under a labelling that swaps neither,
                 Juncus's events count once against a family
  informative    the family has genes in every one of those species (whether it is there at all is step 2's question,
                 so a decrease never reaches zero copies)
  holo gain      holo >= sister + 1 and holo >= outgroup + 1 (at least twice the copies of both)
  holo decrease  holo <= sister - 1 and holo <= outgroup - 1 (at most half the copies of both)
  sister gain, sister decrease: the same with holo and sister exchanged. The outgroup says on which side a difference
                 arose: a copy lost in Juncus alone is no gain in Luzula or in the Cyperaceae, and a copy Juncus
                 gained is no decrease there
  directions     gain, decrease, and either (an event is a gain or a decrease: does copy number move on holo branches
                 at all, whichever way). Three tests: read a p of 1/128 in one of them against three tries
Test, per direction (as step 3, events in place of losses; scan_tiers.labellings): the 2^n labellings that exchange
the holo and the sister side of any subset of transitions (128 for 7), the real one among them; tiers (families with
an event on >= k holo branches) against the swaps and against branch rates; the rate-adjusted genome-wide test
(p_family = chance of at least as many holo events at each branch's own rate; families with p_family <= alpha and no
sister event); the smallest possible p is 1/2^n. No sister event, where step 3 allows one mono loss: copy numbers are
noisier than presence, and with one sister event allowed a swap of a single transition keeps nearly every planted
family (4 holo events and 1 sister event), so the real labelling could not stand out (synthetic data: p 0.02-0.05 for
15 planted families on 5 of 7 branches; with none allowed, p = 1/128). --max-sister-events changes it.
--one-species-per-side measures each side on its first species only, so that no side is a two-species mean: a
check of the tilt below (on 100 synthetic data sets without planted events, decreases then gave median p 0.33, but
p <= 0.05 in 7 and p = 1/128 in 1: single genomes are noisier). --leave-out drops transitions (e.g. T3,T4: the pair
that shares Juncus as sister and Oryza as outgroup), with 2^(n-k) labellings.
Read p only at 1/2^n. The real labelling is not a typical one: it alone puts every two-species clade (T3, T4, T7) on
the holo side, and a clade's mean changes less often than one genome's count, so its holo rates are the lowest; with
families that differ in how often their copy number moves at all, that tilts the real labelling upwards. On 100
synthetic data sets without planted events no direction reached p = 1/128; p <= 0.05 came up 0-5 times per direction
and threshold (decreases: median p 0.19 at p_family <= 0.001). With 15 planted families on 5 of 7 branches, gains and
decreases reach 1/128 (decreases in 2 of 24 seeds only at p_family <= 0.0001).
The panel genes, per gene: the panel's own copies (calls.tsv copies_input: intact or truncated loci in OrthoFinder's
input), against the same usual copies, the same sides and the same rules; SYN3 and SYN4, one OrthoFinder family, are
apart here. Descriptive: no test.
Outputs in <out>/copies/: copies.tsv (family x transition: relative copies of holo, sister and outgroup, event),
copy_tiers.tsv (per direction), ranked_copies.tsv (per direction, families with >= 2 holo events, by p_family; with
--diamond each named by the Arabidopsis protein nearest its longest member), unit_copies.tsv (panel gene x transition),
named_copies.tsv (the panel genes' families), copies.png, summary_copies.txt.
usage: python3 scan_copies.py --config config/gene_scan_analysis.yaml [--diamond PATH] [--min-log2 1] [--threads 8]
       [--note TEXT]    (TEXT is written on the figure; the synthetic test writes that its data are synthetic)
Run from the repository root after scan_events.py (and scan_panel.py for the panel genes). numpy, pandas, PyYAML;
matplotlib for the figure; DIAMOND only for the names.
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

N_NAMED = 40                  # families named per direction by their nearest Arabidopsis protein
DIRECTIONS = (("gain", "gains", "Gains: holo \u2265 2\u00d7 sister and outgroup"),
              ("decrease", "decreases", "Decreases: holo \u2264 \u00bd sister and outgroup"),
              ("either", "changes", "Either direction"))
REAL_C, SWAP_C = "#6a3d9a", "#c9c9c9"


def labellings(d, max_abs, kmin, mmax, alphas, groups):
    """scan_tiers.labellings for copy-number events. Transitions with the same sister species (groups: lists of
    column indices) share that species: when a labelling swaps all of them it is their one holo branch (events and
    informative flags merged, one rate); when it swaps none it is their one sister branch (its events count once
    against a family). Scores of every labelling (0 = real): O, E [L, set, k]; C [L, set]; G [L, set, alpha];
    N [L, set]; p_family under the real one"""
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
        h_keep, m_keep = list(range(n)), list(range(n))
        for grp in groups:
            if len(grp) < 2:
                continue
            j = grp[0]
            if all(swap[i] for i in grp):
                hs[:, j] = hs[:, grp].any(1)
                inf[:, j] = inf[:, grp].any(1)
                h_keep = [i for i in h_keep if i not in grp[1:]]
            elif not any(swap[i] for i in grp):
                ms[:, j] = ms[:, grp].any(1)
                m_keep = [i for i in m_keep if i not in grp[1:]]
        hs, inf, ms = hs[:, h_keep], inf[:, h_keep], ms[:, m_keep]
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


def rename_k(s, word):
    """scan_tiers' labels (losses, mono) in this scan's words"""
    return (s.replace("holo losses", f"holo {word}").replace("mono", f"sister {word}")
            .replace(" holo,", f" holo {word},"))


def events(h, s, o, inf, thr):
    """holo gain, sister gain, holo decrease, sister decrease (boolean arrays)"""
    with np.errstate(invalid="ignore"):
        hg = inf & (h - s >= thr) & (h - o >= thr)
        sg = inf & (s - h >= thr) & (s - o >= thr)
        hd = inf & (s - h >= thr) & (o - h >= thr)
        sd = inf & (h - s >= thr) & (o - s >= thr)
    return hg, sg, hd, sd


def event_word(hg, sg, hd, sd):
    w = [x for x, f in (("holo_gain", hg), ("holo_decrease", hd), ("sister_gain", sg), ("sister_decrease", sd)) if f]
    return ",".join(w) if w else "kept"


def plot(T, res, alphas, mmax, path, note=""):
    """Rows: gains, decreases, either direction. Column 1: families with an event on >= k holo branches, all
    informative families (real labelling purple, each swapped labelling grey, dashes: expected from branch rates).
    Columns 2-3: the rate-adjusted genome-wide test (real labelling, diamond, against the swaps, grey), for all
    informative families and for families conserved in monocentric genomes."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator
    n = len(T)
    fig, axes = plt.subplots(3, 3, figsize=(7.2, 7.8), gridspec_kw={"width_ratios": [1.3, 1, 1]})
    rng = np.random.default_rng(1)
    ks = np.arange(1, n + 1)
    for r, (dname, word, title) in enumerate(DIRECTIONS):
        O, E, G = res[dname]["O"], res[dname]["E"], res[dname]["G"]
        L = O.shape[0]
        ax = axes[r, 0]
        for lab in range(1, L):
            ax.plot(ks, O[lab, 0, 1:], color=SWAP_C, lw=0.6, zorder=1)
        ax.plot(ks, E[0, 0, 1:], color="black", lw=1, ls="--", zorder=2)
        ax.plot(ks, O[0, 0, 1:], color=REAL_C, lw=1.6, marker="o", ms=3.2, zorder=3)
        ax.set_yscale("symlog", linthresh=1)
        ax.set_xticks(ks)
        ax.set_xlabel(f"holo branches with a {word[:-1]}, at least", fontsize=7.5)
        ax.set_ylabel("families", fontsize=7.5)
        ax.set_title(title, fontsize=8.5, loc="left", fontweight="bold")
        ax.tick_params(labelsize=7)
        for c, s in ((1, 0), (2, 1)):
            ax2 = axes[r, c]
            for j, a in enumerate(alphas):
                v = G[:, s, j]
                ax2.scatter(j + rng.uniform(-0.18, 0.18, L - 1), v[1:], s=6, color="#9a9a9a", zorder=1)
                ax2.scatter([j], [v[0]], s=36, marker="D", color=REAL_C, zorder=3)
                p = float((v >= v[0] - 1e-12).mean())
                ax2.annotate(fmt_p(p, L), (j, v[0]), xytext=(8, 0), textcoords="offset points", va="center",
                             fontsize=7, color=REAL_C)
            ax2.set_xticks(range(len(alphas)))
            ax2.set_xticklabels([f"\u2264 {a:g}" for a in alphas], fontsize=7)
            ax2.set_xlabel("p_family threshold", fontsize=7.5)
            ax2.set_xlim(-0.6, len(alphas) - 0.2)
            ax2.set_ylim(bottom=-0.5)
            ax2.margins(y=0.15)
            ax2.yaxis.set_major_locator(MaxNLocator(integer=True))
            ax2.set_ylabel(f"families, no sister {word[:-1]}" if mmax == 0 else
                           f"families, \u2264 {mmax} sister {word}", fontsize=7.5)
            ax2.tick_params(labelsize=7)
            if r == 0:
                ax2.set_title("Test: all families" if s == 0 else "Test: conserved in mono", fontsize=8, loc="left")
        for a_ in axes[r]:
            for sp_ in ("top", "right"):
                a_.spines[sp_].set_visible(False)
    L = res[DIRECTIONS[0][0]]["O"].shape[0]
    handles = [Line2D([], [], color=REAL_C, lw=1.6, marker="o", ms=4, label="real labelling"),
               Line2D([], [], color=SWAP_C, lw=0.8, marker="o", ms=3, markerfacecolor="#9a9a9a",
                      label=f"swapped labellings ({L - 1})"),
               Line2D([], [], color="black", lw=1, ls="--", label="expected from branch rates")]
    fig.tight_layout(rect=(0, 0.04, 1, 0.97 if note else 1))
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=7.5)
    if note:
        fig.suptitle(note, fontsize=9, fontweight="bold")
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", required=True)
    ap.add_argument("--diamond", help="names the top families by their nearest Arabidopsis protein")
    ap.add_argument("--min-log2", type=float, default=1.0, help="an event: at least this many doublings (default 1)")
    ap.add_argument("--max-sister-events", "--max-sister-gains", dest="max_sister", type=int, default=0,
                    help="sister events a family may have (default 0)")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--note", default="")
    ap.add_argument("--one-species-per-side", action="store_true",
                    help="measure the holo and the sister side on their first species only (a check of the tilt that "
                         "two-species clades give the real labelling)")
    ap.add_argument("--out-name", default="copies", help="output folder under <out> (default copies)")
    ap.add_argument("--leave-out", default="", help="transitions to leave out, comma-separated (e.g. T3,T4)")
    a = ap.parse_args()
    cfg = load_cfg(a.config)
    out = cfg["out"]
    run = os.path.join(out, "main")
    cdir = os.path.join(out, a.out_name)
    pdir = os.path.join(out, "panel")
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
        f"{len(tr)} transitions; a gain = at least {2 ** thr:g}x the copies of both the sister and the outgroup, "
        f"a decrease = at most 1/{2 ** thr:g} of both"
        + ("; ONE SPECIES PER SIDE (each side measured on its first species only)" if a.one_species_per_side else ""))
    odd = [f"{sp} {int(b)}" for sp, b in zip(species, base) if b != 1]
    say(f"usual copies per gene (median over the {int(every.sum())} families with genes in every genome): "
        + ((", ".join(odd) + (" (all others 1)" if (base == 1).any() else "")) if odd else "1 in every genome"))
    T, HG, SG, HD, SD, INF, Hs, Ss, rows_t = [], [], [], [], [], [], [], [], []
    left_out = {x.strip() for x in a.leave_out.split(",") if x.strip()}
    for _, r in tr.iterrows():
        t = r["transition"]
        if t in left_out:
            say(f"  {t}: left out (--leave-out)")
            continue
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
        Hs.append(set(H))
        Ss.append(set(S_all))
        if a.one_species_per_side:
            H, S = H[:1], S[:1]
        hi, si, oi = [col[x] for x in H], [col[x] for x in S], [col[x] for x in O_]
        inf = (N[:, hi + si + oi] > 0).all(axis=1)
        with warnings.catch_warnings():         # families absent from a whole side are not informative anyway
            warnings.simplefilter("ignore", RuntimeWarning)
            h, s, o = (np.nanmean(X[:, idx], axis=1) if len(idx) > 1 else X[:, idx[0]] for idx in (hi, si, oi))
        hg, sg, hd, sd = events(h, s, o, inf, thr)
        T.append(t)
        for lst, v in ((HG, hg), (SG, sg), (HD, hd), (SD, sd), (INF, inf)):
            lst.append(v)
        rows_t.append((t, H, S, O_, h, s, o, inf, hg, sg, hd, sd))
        ni = max(int(inf.sum()), 1)
        say(f"  {t}: holo {','.join(H)} | sister {','.join(S)} | outgroup {','.join(O_)}: {int(inf.sum())} "
            f"informative families; holo gains {int(hg.sum())} ({hg.sum() / ni:.1%}), decreases {int(hd.sum())} "
            f"({hd.sum() / ni:.1%}); sister gains {int(sg.sum())} ({sg.sum() / ni:.1%}), decreases {int(sd.sum())} "
            f"({sd.sum() / ni:.1%})")
    if not T:
        sys.exit("no transition with holo, monocentric sister and monocentric outgroup species")
    HG, SG, HD, SD, INF = (np.column_stack(v) for v in (HG, SG, HD, SD, INF))
    EV = {"gain": (HG, SG), "decrease": (HD, SD), "either": (HG | HD, SG | SD)}
    max_abs = int(cfg["conserved_in_mono"]["max_absent"])
    kmin = int(cfg["candidate_tier"]["min_holo_losses"])
    mmax = a.max_sister
    alphas = [float(x) for x in cfg.get("family_alpha", [0.001, 0.0001])]
    sis = collections.defaultdict(list)
    for j, (t, H, S, O_, *_rest) in enumerate(rows_t):
        sis[tuple(sorted(S))].append(j)
    groups = [v for v in sis.values() if len(v) > 1]
    if groups:
        say("  transitions with the same sister: one holo branch when a labelling swaps all of them, one sister "
            "branch when it swaps none: " + "; ".join("+".join(T[j] for j in grp) for grp in groups))
    res, tabs = {}, []
    for dname, word, _title in DIRECTIONS:
        HL, ML = EV[dname]
        d = dict(T=T, HL=HL, ML=ML, INF=INF, PRES=N > 0, species=species, H=Hs, S=Ss, n=F, genes=g)
        O, E, C, G, NN, p_real = labellings(d, max_abs, kmin, mmax, alphas, groups)
        tab = tier_table("main", d, O, E, C, G, NN, kmin, mmax, alphas)
        tab["k"] = [rename_k(x, word) for x in tab["k"]]
        tab.insert(0, "direction", dname)
        tabs.append(tab)
        res[dname] = dict(O=O, E=E, G=G, p=p_real)
    tab = pd.concat(tabs, ignore_index=True)
    tab.to_csv(os.path.join(cdir, "copy_tiers.tsv"), sep="\t", index=False)
    L = res["gain"]["O"].shape[0]
    say()
    say(f"tiers and the genome-wide test against {L - 1} swapped labellings (p = share of labellings scoring at least "
        "as high as the real one; tiers past the last count above 0 left out):")
    for dname, word, _title in DIRECTIONS:
        say(f" {word}:")
        for _, r in tab[tab.direction == dname].iterrows():
            if r["test"] == "tier" and r["observed"] == 0 and r["swaps_max"] == 0:
                continue
            say(f"  {r['set']:<18} {r['test']:<12} {r['k']:<40} observed {r['observed']:>5}  swaps median "
                f"{r['swaps_median']:>6.1f}, max {r['swaps_max']:>5}  {fmt_p(r['p_swaps'], L)}"
                + (f"  (expected from branch rates {r['expected_branch_rates']:.1f})"
                   if r["test"] == "tier" and not np.isnan(r["expected_branch_rates"]) else ""))
    # per family x transition
    recs = []
    for t, H, S, O_, h, s, o, inf, hg, sg, hd, sd in rows_t:
        for i in np.where(inf)[0]:
            recs.append((g["family"].iat[i], t, round(float(h[i]), 3), round(float(s[i]), 3), round(float(o[i]), 3),
                         event_word(hg[i], sg[i], hd[i], sd[i])))
    pd.DataFrame(recs, columns=["family", "transition", "holo_log2", "sister_log2", "outgroup_log2", "event"]).to_csv(
        os.path.join(cdir, "copies.tsv"), sep="\t", index=False)
    n_genes = g["n_genes"].to_numpy() if "n_genes" in g else N.sum(1)
    rks = {}
    for dname, word, _title in DIRECTIONS:
        HL, ML = EV[dname]
        kh, ks = HL.sum(1), ML.sum(1)
        idx = np.where(kh >= 2)[0]
        rk = pd.DataFrame(dict(direction=dname, family=g["family"].to_numpy()[idx], p_family=res[dname]["p"][idx],
                               k_holo=kh[idx], holo_in=[",".join(T[j] for j in np.where(HL[i])[0]) for i in idx],
                               k_sister=ks[idx], sister_in=[",".join(T[j] for j in np.where(ML[i])[0]) for i in idx],
                               n_informative=INF.sum(1)[idx], n_genes=n_genes[idx]))
        rks[dname] = rk.sort_values(["p_family", "k_holo"], ascending=[True, False])
    # names of the top families: the Arabidopsis protein nearest the longest member
    names = {}
    ogt = os.path.join(cfg["orthofinder"], "Orthogroups", "Orthogroups.tsv")
    want = set()
    for rk in rks.values():
        want |= set(rk.family.head(N_NAMED))
    if a.diamond and want and os.path.exists(ogt) and os.path.exists(os.path.join(pdir, "at_all.faa")):
        from scan_panel import blastp, makedb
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
    for dname in rks:
        rks[dname].insert(2, "arabidopsis_nearest", [names.get(f, "") for f in rks[dname].family])
    pd.concat(rks.values(), ignore_index=True).to_csv(os.path.join(cdir, "ranked_copies.tsv"), sep="\t", index=False)
    for dname, word, _title in DIRECTIONS:
        rk = rks[dname]
        say()
        say(f"families with holo {word} on >= 2 branches: {len(rk)}; the 10 with the smallest p_family (chance of "
            f"that many holo {word} at the branches' own rates):")
        for _, r in rk.head(10).iterrows():
            say(f"  {r['family']:<12} p {r['p_family']:.1e}  holo {r['k_holo']} ({r['holo_in']}), sister "
                f"{r['k_sister']}{' (' + r['sister_in'] + ')' if r['sister_in'] else ''}, informative "
                f"{r['n_informative']}  {str(r['arabidopsis_nearest'])[:62]}")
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
            for t, H, S, O_, h, s, o, inf, hg, sg, hd, sd in rows_t:
                if inf[i]:
                    parts.append(f"{t} {h[i] - s[i]:+.1f}" + ("*" if hg[i] else "-" if hd[i] else "~" if sg[i] else
                                                              "_" if sd[i] else ""))
            nrows.append((units, fam, int(HG[i].sum()), int(HD[i].sum()), int(SG[i].sum()), int(SD[i].sum()),
                          " ".join(parts)))
        nrows.sort()
        pd.DataFrame(nrows, columns=["units", "family", "holo_gains", "holo_decreases", "sister_gains",
                                     "sister_decreases", "holo_minus_sister_log2"]).to_csv(
            os.path.join(cdir, "named_copies.tsv"), sep="\t", index=False)
    # the panel genes, per gene (the panel's copies)
    cfn = os.path.join(pdir, "calls.tsv")
    if os.path.exists(cfn):
        calls = pd.read_csv(cfn, sep="\t", dtype=str).fillna("")
        cnt, cx = {}, {}
        for r in calls.itertuples(index=False):
            cx.setdefault(r.unit, r.complex)
            try:
                cnt[(r.species, r.unit)] = int(float(r.copies_input))
            except ValueError:
                pass
        bsp = dict(zip(species, base))
        urows, shown = [], []
        for u in dict.fromkeys(calls["unit"]):
            for t, H, S, O_, *_rest in rows_t:
                sps = H + S + O_
                vals = [cnt.get((x, u)) for x in sps]
                if any(v is None for v in vals):
                    continue                                    # not searched or not called in one of them
                rel = {x: float(np.log2(v / bsp.get(x, 1.0))) if v > 0 else np.nan for x, v in zip(sps, vals)}
                informative = all(v > 0 for v in vals)
                hv, sv, ov = (float(np.mean([rel[x] for x in grp])) for grp in (H, S, O_))
                if informative:
                    ev_ = event_word(*(bool(x[0]) for x in events(np.array([hv]), np.array([sv]), np.array([ov]),
                                                                    np.array([True]), thr)))
                else:
                    ev_ = "not informative (no copy in " + ",".join(x for x, v in zip(sps, vals) if v == 0) + ")"
                fmt = (lambda grp: ",".join(f"{x} {cnt[(x, u)]}" for x in grp))
                urows.append([u, cx.get(u, ""), t, fmt(H), fmt(S), fmt(O_),
                              *(round(v, 2) if not np.isnan(v) else "" for v in (hv, sv, ov)), ev_])
                if ev_.startswith("holo"):
                    shown.append((cx.get(u, ""), u, t, ev_.split(",")[0].replace("_", " "), fmt(H), fmt(S), fmt(O_)))
        pd.DataFrame(urows, columns=["unit", "complex", "transition", "holo_copies", "sister_copies",
                                     "outgroup_copies", "holo_log2", "sister_log2", "outgroup_log2", "event"]).to_csv(
            os.path.join(cdir, "unit_copies.tsv"), sep="\t", index=False)
        say()
        say("the panel genes, per gene (the panel's intact or truncated loci in OrthoFinder's input; the same sides "
            "and rules; descriptive): holo gains and decreases")
        for c, u, t, e, hs_, ss_, os_ in sorted(shown):
            say(f"  {c[:14]:<14} {u:<14} {t} {e:<14} holo {hs_} | sister {ss_} | outgroup {os_}")
        say(f"  ({len(set(x[0] for x in urows) - set(x[1] for x in shown))} other panel genes: no holo gain or "
            "decrease where informative)")
    try:
        plot(T, res, alphas, mmax, os.path.join(cdir, "copies.png"), a.note or cfg.get("figure_note", ""))
        say(f"figure: {cdir}/copies.png")
    except Exception as ex:  # the tables stand without the figure
        say(f"figure not drawn: {ex}")
    with open(os.path.join(cdir, "summary_copies.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    say(f"written: {cdir}/copies.tsv, copy_tiers.tsv, ranked_copies.tsv, unit_copies.tsv, named_copies.tsv, "
        "summary_copies.txt")


if __name__ == "__main__":
    main()
