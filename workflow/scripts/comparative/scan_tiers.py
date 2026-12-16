#!/usr/bin/env python3
"""scan_tiers.py -- do holocentric branches lose the same gene families together more often than chance?
Step 3 of the plan "Branch-level loss scan over seven origins, verified on genomes" (2026-12-16). Reads what
scan_events.py wrote (<out>/<run>/genes.tsv and transitions.tsv).

Two sets of families: all informative families, and families conserved in monocentric genomes (present in all but at
most max_absent of them).

Label swaps: exchange the holo and the mono branch of any subset of transitions. That gives 2^n labellings (128 for
n = 7) with the real labelling among them. p = share of labellings that score at least as high as the real one, so the
smallest possible p is 1/2^n. A swap keeps every family's own turnover: a family that is lost everywhere scores under
the swaps too. The conserved set is recomputed for every labelling from that labelling's monocentric genomes (a swap
moves the sister clade to the holo side), so the comparison stays fair.

1. Tiers (your "all 7, all but one, ..." ranking), per k = 1 .. n:
   observed     families lost on >= k holo branches
   expected     the same count if every branch lost families independently at its own genome-wide rate (a
                Poisson-binomial sum over the transitions where each family is informative)
   swaps        median and maximum of the same count over the other labellings, and p
   Raw counts can single out the real labelling for a dull reason: holo branches may lose more genes overall
   (ploidy, a two-species clade, annotation). The test below removes that.
2. Genome-wide test, adjusted for branch rates. For every family, p_family = the chance of at least as many holo-branch
   losses as observed if each branch lost families at its own rate (each labelling gets its own rates). Statistic:
   families with p_family <= alpha and <= max_mono_losses mono-branch losses, for each alpha in family_alpha; the
   real labelling against the swaps. A family lost on many branches of every kind (fast turnover) passes in the swaps
   as well, so it cannot make the real labelling stand out.
3. Candidates (>= min_holo_losses holo-branch losses, <= max_mono_losses mono): count under every labelling, same p.

Writes <out>/<run>/tiers.tsv and ranked.tsv (families with >= 2 holo-branch losses, ranked by p_family under the real
labelling: the weighted ranking, where a loss on a branch that rarely loses genes counts more), <out>/summary_tiers.txt,
and for the run "main" <out>/main/tiers.png and tiers.pdf (skipped with a message if matplotlib is missing or fails).
numpy and pandas; matplotlib for the figure.

usage: python3 scan_tiers.py --config config/gene_scan_analysis.yaml [--out DIR] [--note TEXT]
  --note writes TEXT on the figure (the synthetic test writes "Synthetic test data, not real results")
"""
import argparse
import os

import numpy as np
import pandas as pd
import yaml


def load_run(out, run):
    g = pd.read_csv(os.path.join(out, run, "genes.tsv"), sep="\t", dtype={"family": str}, low_memory=False)
    tr = pd.read_csv(os.path.join(out, run, "transitions.tsv"), sep="\t", dtype=str)
    T = list(tr["transition"])
    ev = g[[f"ev_{t}" for t in T]].to_numpy()
    sp_cols = [c for c in g.columns if c.startswith("n_") and c not in ("n_genes", "n_species", "n_informative")]
    return dict(T=T, HL=(ev == "holo_loss"), ML=(ev == "mono_loss"),
                INF=np.isin(ev, ["holo_loss", "mono_loss", "kept"]), PRES=g[sp_cols].to_numpy() > 0,
                species=[c[2:] for c in sp_cols], H=[set(x.split(",")) for x in tr["holo"]],
                S=[set(x.split(",")) for x in tr["sister"]], n=len(g), genes=g)


def tail_probs(p, inf):
    """[:, k] = P(K >= k), k = 0..n, for K = sum of independent Bernoulli(p_t) over the transitions where inf is True."""
    F, n = inf.shape
    dist = np.zeros((F, n + 1))
    dist[:, 0] = 1.0
    for t in range(n):
        q = (p[t] * inf[:, t])[:, None]
        new = dist * (1 - q)
        new[:, 1:] += dist[:, :-1] * q
        dist = new
    return np.cumsum(dist[:, ::-1], axis=1)[:, ::-1]


def labellings(d, max_abs, kmin, mmax, alphas):
    """Scores of every labelling (0 = real): O, E [L, set, k]; C [L, set]; G [L, set, alpha]; N [L, set];
    and p_family under the real labelling (all families; NaN where not informative)."""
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
        KH, KM = hs.sum(1), ms.sum(1)
        holo_sp = set()
        for i in range(n):
            holo_sp |= d["S"][i] if swap[i] else d["H"][i]
        mono_idx = [j for j, sp in enumerate(d["species"]) if sp not in holo_sp]
        conserved = PRES[:, mono_idx].sum(1) >= len(mono_idx) - max_abs
        for s, m in enumerate((any_inf, any_inf & conserved)):
            N[lab, s] = m.sum()
            if not m.any():
                continue
            inf_m = INF[m]
            den = inf_m.sum(0)
            p = np.where(den > 0, (hs[m] & inf_m).sum(0) / np.maximum(den, 1), 0.0)
            tail = tail_probs(p, inf_m)
            E[lab, s] = tail.sum(0)
            kh, km = KH[m], KM[m]
            O[lab, s] = [(kh >= k).sum() for k in range(n + 1)]
            C[lab, s] = ((kh >= kmin) & (km <= mmax)).sum()
            pf = np.where(kh > 0, tail[np.arange(m.sum()), kh], 1.0)
            for j, a in enumerate(alphas):
                G[lab, s, j] = ((pf <= a) & (km <= mmax)).sum()
            if lab == 0 and s == 0:
                p_real[np.where(m)[0]] = pf
    return O, E, C, G, N, p_real


def p_at_least(values, real):
    return float((np.asarray(values, dtype=float) >= real - 1e-12).mean())


def fmt_p(p, L):
    if p <= 1.0 / L + 1e-12:
        return f"p=1/{L}"
    return f"p={p:.2f}" if p >= 0.1 else f"p={p:.3f}"


def tier_table(run, d, O, E, C, G, N, kmin, mmax, alphas):
    n, L = len(d["T"]), O.shape[0]
    rows = []
    for s, sname in enumerate(("all", "conserved_in_mono")):
        base = dict(run=run, set=sname, n_families=int(N[0, s]), n_labellings=L)
        for k in range(1, n + 1):
            o = O[:, s, k]
            rows.append(dict(base, test="tier", k=f">={k} holo losses", observed=int(o[0]),
                             expected_branch_rates=round(float(E[0, s, k]), 3),
                             swaps_median=float(np.median(o[1:])), swaps_max=int(o[1:].max()),
                             p_swaps=p_at_least(o, o[0])))
        for j, a in enumerate(alphas):
            v = G[:, s, j]
            rows.append(dict(base, test="genome_wide", k=f"p_family<={a:g}, <={mmax} mono", observed=int(v[0]),
                             expected_branch_rates=np.nan, swaps_median=float(np.median(v[1:])),
                             swaps_max=int(v[1:].max()), p_swaps=p_at_least(v, v[0])))
        c = C[:, s]
        rows.append(dict(base, test="candidates", k=f">={kmin} holo, <={mmax} mono", observed=int(c[0]),
                         expected_branch_rates=np.nan, swaps_median=float(np.median(c[1:])), swaps_max=int(c[1:].max()),
                         p_swaps=p_at_least(c, c[0])))
    return pd.DataFrame(rows)


def ranked(d, p_real):
    g = d["genes"]
    keep = (g["k_holo"] >= 2).to_numpy()
    cols = ["family", "k_holo", "holo_lost_in", "k_mono", "mono_lost_in", "n_informative", "k_holo_paralog",
            "conserved_in_mono", "candidate", "n_species", "n_genes"]
    r = g.loc[keep, cols].copy()
    r.insert(1, "p_family", p_real[keep])
    return r.sort_values(["p_family", "k_holo"], ascending=[True, False])


def plot_tiers(d, O, E, G, N, alphas, mmax, out_base, note=None):
    """Row 1: families lost on >= k holo branches: real labelling (purple), each swapped labelling (grey), expected
    from branch rates (black dashes); symlog axis, so 0 sits at the bottom and counts below 1 are linear. Row 2: the
    rate-adjusted genome-wide test, the real labelling's count against the swapped ones. Columns: all families,
    families conserved in monocentric genomes. One legend under the panels."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "legend.fontsize": 7, "axes.spines.top": False,
                         "axes.spines.right": False, "pdf.fonttype": 42, "savefig.dpi": 300})
    n, L = len(d["T"]), O.shape[0]
    ks = np.arange(1, n + 1)
    real_c, swap_c = "#534AB7", "#B3B3B3"
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.2), gridspec_kw={"height_ratios": [1.2, 1]})
    titles = (f"All informative families (n = {N[0, 0]:,})", f"Conserved in monocentric genomes (n = {N[0, 1]:,})")
    rng = np.random.default_rng(1)
    for s in range(2):
        ax = axes[0, s]
        vals = O[:, s, 1:].astype(float)
        for lab in range(1, L):
            ax.plot(ks, vals[lab], color=swap_c, lw=0.6, alpha=0.7, zorder=1)
        ax.plot(ks, E[0, s, 1:], color="black", lw=1.0, ls=(0, (4, 3)), zorder=2)
        ok = vals[0] > 0
        ax.plot(ks, vals[0], color=real_c, lw=1.6, zorder=3)
        ax.scatter(ks[ok], vals[0][ok], color=real_c, s=18, zorder=4)
        if (~ok).any():
            ax.scatter(ks[~ok], vals[0][~ok], facecolor="white", edgecolor=real_c, s=18, zorder=4)
        top = max(vals.max(), E[0, s, 1:].max(), 1.0)
        ax.set_yscale("symlog", linthresh=1, linscale=0.6)
        ticks = [0, 1] + [10 ** e for e in range(1, int(np.ceil(np.log10(top))) + 1)]
        ax.set_yticks(ticks)
        ax.set_yticklabels([f"{t:,}" for t in ticks])
        ax.set_ylim(0, ticks[-1] * 1.2)
        ax.set_title(titles[s], loc="left")
        ax.set_ylabel("Families lost on \u2265 k holo branches")
        ax.set_xticks(ks)
        ax.set_xticklabels([f"\u2265{k}\n{fmt_p(p_at_least(vals[:, j], vals[0, j]), L)}" for j, k in enumerate(ks)])
        ax.set_xlabel("k holo branches (p: raw counts against the swaps)")
        ax.margins(x=0.05)
        ax = axes[1, s]
        for j, a in enumerate(alphas):
            v = G[:, s, j]
            ax.scatter(j + rng.uniform(-0.18, 0.18, L - 1), v[1:], s=8, color=swap_c, zorder=1)
            ax.scatter([j], [v[0]], s=46, color=real_c, marker="D", zorder=3)
            ax.annotate(fmt_p(p_at_least(v, v[0]), L), (j, v[0]), xytext=(9, 0), textcoords="offset points",
                        va="center", fontsize=7, color=real_c)
        ax.set_xticks(range(len(alphas)))
        ax.set_xticklabels([f"p_family \u2264 {a:g}" for a in alphas])
        ax.set_xlim(-0.6, len(alphas) - 0.4)
        ax.margins(y=0.12)
        ax.set_ylim(bottom=-0.5)
        ax.set_ylabel(f"Families (\u2264 {mmax} mono loss)")
        ax.set_xlabel("rate-adjusted genome-wide test")
    handles = [Line2D([], [], color=real_c, lw=1.6, marker="o", ms=4, label="real labelling"),
               Line2D([], [], color=swap_c, lw=0.8, marker="o", ms=3, label=f"swapped labellings ({L - 1})"),
               Line2D([], [], color="black", lw=1.0, ls=(0, (4, 3)), label="expected from branch rates (row 1)")]
    fig.tight_layout(rect=(0, 0.07 if note else 0.05, 1, 1))
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 0.025 if note else 0.0))
    if note:
        fig.text(0.01, 0.006, note, fontsize=8, color="#A32D2D", va="bottom")
    for ext in ("png", "pdf"):
        fig.savefig(f"{out_base}.{ext}", bbox_inches="tight")
    return fig


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", required=True)
    ap.add_argument("--out", help="override the config's output directory")
    ap.add_argument("--note", help="text written on the figure (e.g. that the data are synthetic)")
    a = ap.parse_args()
    with open(a.config) as fh:
        cfg = yaml.safe_load(fh)
    out = a.out or cfg["out"]
    max_abs = int(cfg["conserved_in_mono"]["max_absent"])
    kmin = int(cfg["candidate_tier"]["min_holo_losses"])
    mmax = int(cfg["candidate_tier"]["max_mono_losses"])
    alphas = [float(x) for x in cfg.get("family_alpha", [0.001, 0.0001])]
    lines, tables = [], []

    def say(s=""):
        print(s, flush=True)
        lines.append(s)

    for run in cfg["runs"]:
        if not os.path.exists(os.path.join(out, run, "genes.tsv")):
            say(f"[{run}] no genes.tsv: run scan_events.py first")
            continue
        d = load_run(out, run)
        O, E, C, G, N, p_real = labellings(d, max_abs, kmin, mmax, alphas)
        tab = tier_table(run, d, O, E, C, G, N, kmin, mmax, alphas)
        tab.to_csv(os.path.join(out, run, "tiers.tsv"), sep="\t", index=False)
        rk = ranked(d, p_real)
        rk.to_csv(os.path.join(out, run, "ranked.tsv"), sep="\t", index=False, float_format="%.3g")
        tables.append(tab)
        say(f"[{run}] {len(d['T'])} transitions ({', '.join(d['T'])}), {2 ** len(d['T'])} labellings, "
            f"{d['n']} families")
        show = tab[["set", "test", "k", "n_families", "observed", "expected_branch_rates", "swaps_median",
                    "swaps_max", "p_swaps"]]
        for ln in show.to_string(index=False).splitlines():
            say(f"[{run}]   {ln}")
        top = rk.head(10)
        say(f"[{run}] top families by p_family (ranked.tsv has all {len(rk)} with >= 2 holo-branch losses):")
        for ln in top[["family", "p_family", "k_holo", "holo_lost_in", "k_mono", "n_informative",
                       "conserved_in_mono"]].to_string(index=False).splitlines():
            say(f"[{run}]   {ln}")
        if run == "main":
            try:
                fig = plot_tiers(d, O, E, G, N, alphas, mmax, os.path.join(out, run, "tiers"), note=a.note)
                import matplotlib.pyplot as plt
                plt.close(fig)
                say(f"[{run}] figure: {os.path.abspath(os.path.join(out, run, 'tiers.png'))} (and .pdf)")
            except Exception as err:            # no matplotlib, or an old one: the tables are written already
                say(f"[{run}] figure skipped ({type(err).__name__}: {err}); the tables are complete")
    if tables:
        pd.concat(tables).to_csv(os.path.join(out, "tiers_all_runs.tsv"), sep="\t", index=False)
    with open(os.path.join(out, "summary_tiers.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    say(f"written: {out}/<run>/tiers.tsv, ranked.tsv; {out}/tiers_all_runs.tsv; {out}/summary_tiers.txt")


if __name__ == "__main__":
    main()
