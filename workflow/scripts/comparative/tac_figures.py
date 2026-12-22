#!/usr/bin/env python3
"""tac_figures.py -- the four gene-scan figures of the January 2027 TAC report, drawn from the scan's own result tables.

Plan "Four TAC report figures: design, null result, lineage grid, Droseraceae" (approved 2026-12-21), redrawn on
2026-12-22 after review. Draws only: every number on a figure is read from a result table of the plan "Branch-level
loss scan over seven origins, verified on genomes" or recomputed with that scan's own functions (scan_tiers.py,
scan_copies.py, scan_sets.py), whose scores and p-values are checked against the tables before anything is drawn.

  Figure 1  fig1_design.png        seven origins of holocentricity (T2-T8) on the declared tree of the 21 genomes
  Figure 2  fig2_no_signature.png  a: how the label-swap test works (schematic); b-e: the real labelling among the
                                   127 swaps for gene losses, copy gains, copy decreases and kinetochore complexes
  Figure 3  fig3_lineages.png      the panel genes in the 21 genomes under the declared tree (TPXL6-short left out,
                                   22 Dec): present, fragment or absent, N where an assembly gap sits at the place
  Figure 4  fig4_droseraceae.png   a: KNL2, profile hits and the blocks syntenic to Nepenthes' two KNL2 places, their
                                   kept neighbours and KNL2's empty place (N where a gap); b: SYN4, the 20 genes
                                   either side of every copy, joined by GENESPACE orthogroup, its two loci coloured

Inputs, relative to --repo (the repository, or an unpacked bundle with the same layout), A = results/comparative/
gene_scan/analysis:
  Figure 1  config/gene_scan_species_tree.txt, config/gene_scan.csv, config/species.csv
  Figure 2  config/gene_scan_analysis.yaml; A/main/genes.tsv, transitions.tsv, tiers.tsv; A/copies*/copy_tiers.tsv;
            A/sets/final_calls.tsv, complex_tests.tsv; A/panel/calls.tsv. The scores of all 128 labellings are
            recomputed by importing scan_tiers.py and scan_sets.py and running scan_copies.py (its own outputs go to
            <out>/fig2_work); every real score and p must equal the stored tables, else the script stops.
  Figure 3  A/sets/final_calls.tsv (the calls of 18 Dec); A/profile/KNL2/verdict.tsv (KNL2 in the six Droseraceae);
            A/gene_trees/panel_tree_calls_BUB3_SGO.tsv (SGO in Luzula); A/panel/calls.tsv (CENH3 copies);
            A/gene_trees/panel_SYN/labels.tsv, panel_tree_KLE.txt and A/panel/members.tsv (SYN4 copies);
            A/panel/controls_check.tsv (the published calls, facts sheet only)
  Figure 4  A/profile/KNL2/loci.tsv; A/synteny_knl2/slots.json; A/synteny_syn4/slots.json; A/riparian/genes.tsv.gz,
            blocks.tsv, syn4_genes.tsv (written by tac_riparian_data.py from the gene scan's GENESPACE run);
            SYN4 copies as Figure 3
  Each figure names its files at its foot; tac_facts.md lists every number on the figures with its file.

Colours: holocentric purple, monocentric grey; SYN4's two loci blue and red; green and orange are kept for the A/B
subgenomes of the phasing chapter and appear in none of these figures.

usage: python3 tac_figures.py --repo DIR --out DIR [--figs 1,2,3,4] [--commit TEXT] [--code DIR]
  --code  the repository whose scan scripts Figure 2 imports (default --repo)
Writes fig1_design.png, fig2_no_signature.png (+ fig2_swap_scores.tsv), fig3_lineages.png (+ fig3_cells.tsv),
fig4_droseraceae.png (+ fig4_syn4_loci.tsv) and, with figures 2-4, tac_facts.md. numpy, pandas, matplotlib, pyyaml.
"""
import argparse
import json
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

HOLO = "#762a83"        # holocentric: tips, branches, origin labels
MONO_EDGE = "#7a7a7a"   # monocentric tips (open circles)
BRANCH = "#4d4d4d"      # monocentric branches
META = "#6b6b6b"        # notes, family names, source lines (4.9:1 on white)
WIDTH_IN = 6.5          # A4 report text width, 16.5 cm


def style():
    """The house style for these figures: 9/8/7 pt, thin axes, outward ticks, frameless legends, 400 dpi, tight box."""
    plt.rcParams.update({
        "font.family": "sans-serif", "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
        "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.linewidth": 0.6, "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.size": 3, "ytick.major.size": 3, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False, "legend.frameon": False,
        "axes.titleweight": "normal", "axes.titlelocation": "left",
        "figure.dpi": 200, "savefig.dpi": 400, "savefig.bbox": "tight", "savefig.pad_inches": 0.03,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def display_name(sp):
    """Drosera_binata -> Drosera binata; Fragaria_vesca_T2T -> Fragaria vesca."""
    return sp.replace("_T2T", "").replace("_", " ")


# ---------------------------------------------------------------- trees
def parse_newick(text):
    """A newick string -> nested lists of tip names (labels and branch lengths are read past)."""
    s = re.sub(r"\s+", "", text).rstrip(";")
    pos = 0

    def node():
        nonlocal pos
        if s[pos] == "(":
            pos += 1
            kids = [node()]
            while s[pos] == ",":
                pos += 1
                kids.append(node())
            if s[pos] != ")":
                raise ValueError(f"newick: ')' expected at {pos}")
            pos += 1
            pos += re.match(r"[^,();]*", s[pos:]).end()
            return kids
        m = re.match(r"[^,();:]+", s[pos:])
        pos += m.end()
        pos += re.match(r"(:[^,();]*)?", s[pos:]).end()
        return m.group(0)

    tree = node()
    if pos != len(s):
        raise ValueError(f"newick: text left after the root at {pos}")
    return tree


def tips_of(n):
    return [n] if isinstance(n, str) else [t for k in n for t in tips_of(k)]


def height(n):
    return 0 if isinstance(n, str) else 1 + max(height(k) for k in n)


def layout(tree):
    """Cladogram coordinates: tips at x = root height, top to bottom in newick order; a node's x = root height minus
    its own height, its y the middle of its first and last child."""
    H = height(tree)
    order = tips_of(tree)
    pos = {}

    def place(n):
        if isinstance(n, str):
            pos[id(n), n] = (H, -order.index(n))
            return pos[id(n), n]
        ys = [place(k)[1] for k in n]
        pos[id(n), None] = (H - height(n), (ys[0] + ys[-1]) / 2)
        return pos[id(n), None]

    place(tree)
    return H, order, lambda n: pos[(id(n), n if isinstance(n, str) else None)]


# ---------------------------------------------------------------- Figure 1
FAMILIES = [  # (family, genus prefixes): the botanical families of the 21 genomes, for orientation only
    ("Melanthiaceae", ("Chionographis", "Chamaelirium")), ("Poaceae", ("Oryza",)),
    ("Juncaceae", ("Juncus", "Luzula")), ("Cyperaceae", ("Carex", "Rhynchospora")), ("Rosaceae", ("Fragaria",)),
    ("Moraceae", ("Morus",)), ("Nepenthaceae", ("Nepenthes",)), ("Droseraceae", ("Dionaea", "Drosera")),
    ("Convolvulaceae", ("Ipomoea", "Cuscuta")),
]


def fig1(repo, out_png, commit=""):
    tree = parse_newick(open(os.path.join(repo, "config", "gene_scan_species_tree.txt")).read())
    roles = pd.read_csv(os.path.join(repo, "config", "gene_scan.csv"))
    own = set(pd.read_csv(os.path.join(repo, "config", "species.csv"))["species_id"])
    holo = set(roles.loc[roles["centromere"] == "holocentric", "species_id"])
    hr = roles[roles["role"] == "holo"]
    trans = dict(zip(hr["species_id"], hr["transition"]))
    H, order, P = layout(tree)
    missing = set(order) ^ set(roles["species_id"])
    if missing:
        raise SystemExit(f"Figure 1: the tree and config/gene_scan.csv differ in {sorted(missing)}")

    n = len(order)
    fig = plt.figure(figsize=(WIDTH_IN, 0.185 * n + 0.85))
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    ax.set_axis_off()
    xmax = (H + 0.45) / 0.40          # the tree takes 40% of the width, names and families the rest
    ax.set_xlim(-0.1, xmax)
    ax.set_ylim(-(n - 1) - 3.3, 0.6)  # room below the last tip for the legend row and the source lines
    lw = 1.1
    origins = []

    def all_holo(node):
        return all(t in holo for t in tips_of(node))

    def draw(node):
        if isinstance(node, str):
            return
        x, _ = P(node)
        ys = [P(k)[1] for k in node]
        ax.plot([x, x], [min(ys), max(ys)], color=HOLO if all_holo(node) else BRANCH, lw=lw * (1.6 if all_holo(node) else 1),
                solid_capstyle="butt", zorder=2)
        for k in node:
            xk, yk = P(k)
            h = all_holo(k)
            ax.plot([x, xk], [yk, yk], color=HOLO if h else BRANCH, lw=lw * (1.6 if h else 1), solid_capstyle="butt",
                    zorder=2)
            if h and not all_holo(node):
                origins.append(("/".join(sorted({trans[t] for t in tips_of(k)})), (x + xk) / 2, yk))
            draw(k)

    draw(tree)
    box = dict(boxstyle="round,pad=0.18,rounding_size=0.25", fc=HOLO, ec="none")
    for label, xm, ym in origins:
        ax.text(xm, ym, label, ha="center", va="center", color="white", fontsize=7, fontweight="bold", zorder=4, bbox=box)

    r = fig.canvas.get_renderer()
    inv = ax.transData.inverted()

    def right_edge(t):
        return inv.transform(t.get_window_extent(r).get_points())[1][0]

    name_x = H + 0.45
    names = {}
    for t in order:
        x, y = P(t)
        if t in holo:
            ax.plot(x + 0.2, y, "o", ms=5.2, mfc=HOLO, mec=HOLO, mew=0.8, zorder=5)
        else:
            ax.plot(x + 0.2, y, "o", ms=5.2, mfc="white", mec=MONO_EDGE, mew=0.9, zorder=5)
        names[t] = ax.text(name_x, y, display_name(t), ha="left", va="center", fontsize=9, style="italic")
    tags = []
    for t in order:
        if t in own:
            tags.append(ax.text(right_edge(names[t]) + 0.15, P(t)[1], "this thesis", ha="left", va="center",
                                fontsize=7, color=META))
    fam_x = max(right_edge(x) for x in list(names.values()) + tags) + 0.35
    fams = []
    for fam, prefixes in FAMILIES:
        ys = [P(t)[1] for t in order if t.split("_")[0] in prefixes]
        if not ys:
            continue
        top, bot = max(ys), min(ys)
        ax.plot([fam_x, fam_x], [bot - 0.3, top + 0.3], color=META, lw=0.8, solid_capstyle="butt")
        fams.append(ax.text(fam_x + 0.15, (top + bot) / 2, fam, ha="left", va="center", fontsize=8, color=META))
    over = max(right_edge(x) for x in fams) - xmax
    if over > 0:
        raise SystemExit(f"Figure 1: the family names run {over:.2f} units past the right edge")

    # legend row under the tree
    ly = -(n - 1) - 1.25
    x = 0.1
    ax.plot(x, ly, "o", ms=5.2, mfc=HOLO, mec=HOLO)
    t1 = ax.text(x + 0.3, ly, "holocentric", va="center", fontsize=8)
    x = right_edge(t1) + 0.9
    ax.plot(x, ly, "o", ms=5.2, mfc="white", mec=MONO_EDGE, mew=0.9)
    t2 = ax.text(x + 0.3, ly, "monocentric", va="center", fontsize=8)
    x = right_edge(t2) + 1.0
    ax.text(x, ly, "T2", ha="center", va="center", color="white", fontsize=7, fontweight="bold", bbox=box)
    ax.text(x + 0.45, ly, "one origin of holocentricity (T2-T8)", va="center", fontsize=8)
    src = ("Real data: the declared tree, config/gene_scan_species_tree.txt (branch lengths not drawn);\n"
           "config/gene_scan.csv; config/species.csv" + (f"; commit {commit}" if commit else ""))
    ax.text(-0.1, -(n - 1) - 2.15, src, fontsize=7, color=META, ha="left", va="top", linespacing=1.3)
    fig.savefig(out_png)
    return fig


# ---------------------------------------------------------------- Figure 2
SCRIPTS = os.path.join("workflow", "scripts", "comparative")
SWAP = "#b4b4b4"        # the 127 label swaps


def scan_module(code, name):
    """Import one of the scan's own scripts (scan_tiers, scan_copies, scan_sets) from the repository at `code`."""
    import importlib
    import sys
    d = os.path.join(code, SCRIPTS)
    if d not in sys.path:
        sys.path.insert(0, d)
    return importlib.import_module(name)


class InDir:
    """Run a block with the working directory at `d` (the scan's configs hold paths relative to the repository)."""
    def __init__(self, d):
        self.d = d

    def __enter__(self):
        self.old = os.getcwd()
        os.chdir(self.d)

    def __exit__(self, *exc):
        os.chdir(self.old)


def swap_values(repo, code, scratch):
    """Every labelling's score (labelling 0 = the real one), recomputed with the scan's own functions from the stored
    inputs; every real score and p is checked against the stored tables and the script stops if one differs.
      loss                          families lost on >= 3 holo and <= 1 mono branches (scan_tiers.labellings, C)
      gain, decrease                families whose copy number changed so on >= 3 holo and no sister branch
                                    (scan_copies.labellings, C)
      complexes                     origins with a gene of a complex lost on the holo side, summed over the
                                    complexes (scan_sets.complex_scores, K)
      loss|set|alpha, <dir>|set|alpha|run   the rate-adjusted genome-wide counts (G), runs all7 and noT3T4
    -> (scores: dict key -> array of 128; stored: dict key -> (p, extra); checks: list of str)"""
    import collections
    import contextlib
    import io
    import sys
    import numpy as np
    import yaml
    st = scan_module(code, "scan_tiers")
    cfg = yaml.safe_load(open(os.path.join(repo, "config", "gene_scan_analysis.yaml")))
    out = os.path.join(repo, cfg["out"])
    max_abs = int(cfg["conserved_in_mono"]["max_absent"])
    kmin, mmax = int(cfg["candidate_tier"]["min_holo_losses"]), int(cfg["candidate_tier"]["max_mono_losses"])
    alphas = [float(x) for x in cfg.get("family_alpha", [0.001, 0.0001])]
    checks, scores, stored = [], {}, {}

    def check(key, name, vals, observed, p_ref):
        p = st.p_at_least(vals, vals[0])
        ok = int(observed) == int(vals[0]) and abs(float(p_ref) - p) < 1e-9
        checks.append(f"{'ok' if ok else 'DIFFERS'}  {name}: real {int(vals[0])}, p {p:.4f} "
                      f"(stored {int(observed)}, {float(p_ref):.4f}), {len(vals)} labellings")
        if not ok:
            raise SystemExit("Figure 2: a recomputed score differs from the stored table:\n" + checks[-1])
        scores[key] = np.asarray(vals)
        stored[key] = p

    d = st.load_run(out, "main")
    O, E, C, G, N, _ = st.labellings(d, max_abs, kmin, mmax, alphas)
    tt = pd.read_csv(os.path.join(out, "main", "tiers.tsv"), sep="\t")
    ref = tt[(tt["set"] == "all") & (tt["test"] == "candidates")].iloc[0]
    check("loss", f"families lost on >= {kmin} holo and <= {mmax} mono branches", C[:, 0], ref["observed"],
          ref["p_swaps"])
    for s, sname in enumerate(("all", "conserved_in_mono")):
        sel = tt[(tt["set"] == sname) & (tt["test"] == "genome_wide")]
        for j, a in enumerate(alphas):
            check(f"loss|{sname}|{a:g}", f"loss, {sname}, p_family <= {a:g}", G[:, s, j], sel.iloc[j]["observed"],
                  sel.iloc[j]["p_swaps"])

    sc = scan_module(code, "scan_copies")
    captured = []
    orig = sc.labellings

    def recording(*args, **kw):
        r = orig(*args, **kw)
        captured.append(r)
        return r

    sc.labellings = recording
    try:
        for leave, stored_dir, tag in (("", "copies", "all7"), ("T3,T4", "copies_noT3T4", "noT3T4")):
            captured.clear()
            argv = ["scan_copies.py", "--config", os.path.join("config", "gene_scan_analysis.yaml"),
                    "--out-name", os.path.join(scratch, f"tac_{stored_dir}")]
            if leave:
                argv += ["--leave-out", leave]
            old_argv = sys.argv
            sys.argv = argv
            try:
                with InDir(repo), contextlib.redirect_stdout(io.StringIO()):
                    sc.main()
            finally:
                sys.argv = old_argv
            ct = pd.read_csv(os.path.join(out, stored_dir, "copy_tiers.tsv"), sep="\t")
            for (dname, _w, _t), res in zip(sc.DIRECTIONS, captured):
                Cc, Gc = res[2], res[3]
                if tag == "all7":
                    ref = ct[(ct["direction"] == dname) & (ct["set"] == "all") & (ct["test"] == "candidates")].iloc[0]
                    check(dname, f"copy {dname}, candidates, all families", Cc[:, 0], ref["observed"], ref["p_swaps"])
                for s, sname in enumerate(("all", "conserved_in_mono")):
                    sel = ct[(ct["direction"] == dname) & (ct["set"] == sname) & (ct["test"] == "genome_wide")]
                    for j, a in enumerate(alphas):
                        check(f"{dname}|{sname}|{a:g}|{tag}", f"copy {dname}, {sname}, p_family <= {a:g}, {tag}",
                              Gc[:, s, j], sel.iloc[j]["observed"], sel.iloc[j]["p_swaps"])
    finally:
        sc.labellings = orig

    ss = scan_module(code, "scan_sets")
    fin = pd.read_csv(os.path.join(out, "sets", "final_calls.tsv"), sep="\t").to_dict("records")
    calls = pd.read_csv(os.path.join(out, "panel", "calls.tsv"), sep="\t").to_dict("records")
    T = d["T"]
    n, L = len(T), 2 ** len(T)
    rates = []
    for lab in range(L):
        swap = np.array([(lab >> i) & 1 for i in range(n)], dtype=bool)
        rates.append(ss.branch_rates((d["HL"] & ~swap) | (d["ML"] & swap), d["INF"]))
    uev = ss.unit_events(fin, T, d["H"], d["S"])
    cx_units = collections.OrderedDict()
    for r in calls:
        if isinstance(r.get("complex"), str) and r["complex"]:
            cx_units.setdefault(r["complex"], [])
            if r["unit"] not in cx_units[r["complex"]]:
                cx_units[r["complex"]].append(r["unit"])
    names, _holo, _mono, _m, K, EX, PS, PA = ss.complex_scores(cx_units, uev, T, rates, L)
    cxt = pd.read_csv(os.path.join(out, "sets", "complex_tests.tsv"), sep="\t")
    allc = cxt[cxt["complex"] == "all complexes"].iloc[0]
    check("complexes", "origins with a holo-side loss, summed over the complexes", K.sum(1),
          allc["transitions_with_holo_loss"], allc["p_raw"])
    pa = float((PA <= PA[0] + 1e-12).mean())
    if abs(pa - float(allc["p_rate_adjusted"])) > 1e-9:
        raise SystemExit(f"Figure 2: complexes, rate-adjusted p {pa} differs from the stored {allc['p_rate_adjusted']}")
    stored["complexes|rate"] = pa
    stored["complexes|expected"] = float(EX[0].sum())
    for ci, c in enumerate(names):
        v = PS[:, ci]
        stored[f"complex|{c}|rate"] = float((v <= v[0] + 1e-12).mean())
        stored[f"complex|{c}|observed"] = int(K[0, ci])
    checks.append(f"ok  complexes, rate-adjusted: p {pa:.4f} (stored {float(allc['p_rate_adjusted']):.4f})")
    return scores, stored, checks


def cherries(ax, x0, y0, w, swapped=(), losses=()):
    """Schematic: the seven origins T2-T8 as cherries, holocentric branch on the left (purple, filled tip) and its
    monocentric sister on the right (grey, open tip); in `swapped` origins the two labels are exchanged (marked by a
    double arrow); `losses` = (origin, 'L' or 'R') pairs, an x on that branch."""
    step = w / 7
    for i in range(7):
        cx = x0 + (i + 0.5) * step
        holo_left = i not in swapped
        for side, dx in (("L", -1), ("R", 1)):
            holo = (side == "L") == holo_left
            xt = cx + dx * step * 0.27
            ax.plot([cx, xt], [y0, y0 + 0.28], color=HOLO if holo else BRANCH, lw=1.6 if holo else 1.0,
                    solid_capstyle="butt", zorder=2)
            ax.plot(xt, y0 + 0.32, "o", ms=4.0, mfc=HOLO if holo else "white", mec=HOLO if holo else MONO_EDGE,
                    mew=0.9, zorder=3)
            if (i, side) in losses:
                ax.plot((cx + xt) / 2, y0 + 0.14, marker="x", ms=5.0, mew=1.4, color="black", zorder=4)
        ax.text(cx, y0 - 0.05, f"T{i + 2}", ha="center", va="top", fontsize=7, color=META)
        if i in swapped:
            ax.text(cx, y0 + 0.43, "\u21c4", ha="center", va="bottom", fontsize=8, color="black")


def fmt_p(p):
    """p as printed on the figures: two decimals from 0.1 up, else two significant digits (rounded half up)."""
    from decimal import ROUND_HALF_UP, Decimal
    if p >= 0.1:
        return str(Decimal(repr(p)).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))
    q = Decimal(repr(p))
    return str(q.quantize(Decimal(1).scaleb(q.adjusted() - 1), rounding=ROUND_HALF_UP))


def null_panel(ax, vals, p, title, sub, xlabel, expected=None):
    """The 127 swapped labellings as a histogram (grey) and the real one (purple line), with its count and p."""
    import numpy as np
    vals = np.asarray(vals)
    real, swaps = int(vals[0]), vals[1:]
    hi = int(max(vals.max(), 1))
    bw = max(1, int(np.ceil((hi + 1) / 24)))
    edges = np.arange(0, hi + 2 * bw, bw) - 0.5 * (bw == 1)
    cnt, _e, _p = ax.hist(swaps, bins=edges, color=SWAP, edgecolor="white", linewidth=0.3, zorder=1)
    top = cnt.max()
    ax.set_ylim(0, top * 1.45)
    ax.axvline(real, color=HOLO, lw=1.8, zorder=3)
    if expected is not None:
        ax.axvline(expected, color="black", lw=0.9, ls=(0, (3, 2)), zorder=2)
        ax.text(expected - 0.4, top * 0.62, f"expected\n{expected:.1f}", ha="right", va="top", fontsize=7,
                linespacing=1.15)
    right = max(edges[-1] + bw * 0.5, (expected + 1.5 * bw) if expected is not None else 0)
    ax.set_xlim(edges[0] - bw * 0.5, right)
    on_right = (real - edges[0]) / (right - edges[0]) > 0.55
    tx_ = 0.42 if expected is not None else 0.03 if on_right else 0.97
    ax.text(tx_, 0.97, f"real {real}\np = {fmt_p(p)}", transform=ax.transAxes,
            ha="left" if (on_right or expected is not None) else "right", va="top", fontsize=8, color=HOLO,
            linespacing=1.2)
    ax.set_xlabel(xlabel, labelpad=2)
    ax.text(0.0, 1.17, title, transform=ax.transAxes, ha="left", va="bottom", fontsize=8)
    ax.text(0.0, 1.04, sub, transform=ax.transAxes, ha="left", va="bottom", fontsize=7, color=META)
    ax.tick_params(axis="both", length=2, pad=1.5)
    ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(nbins=3, integer=True))
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(nbins=4, integer=True))


def fig2(repo, code, out_png, scratch, commit="", sw=None):
    import numpy as np
    if sw is None:
        sw = swap_values(repo, code, scratch)
    scores, stored, checks = sw
    W, Hf = WIDTH_IN, 5.3
    fig = plt.figure(figsize=(W, Hf))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, Hf)
    ax.set_axis_off()

    def axes_in(x, y, w, h):
        return fig.add_axes([x / W, y / Hf, w / W, h / Hf])

    # a: the schematic
    ya = Hf - 0.22
    ax.text(0.0, ya, "a", fontsize=10, fontweight="bold", va="baseline")
    ax.text(0.16, ya, "How the label-swap test works", fontsize=9, va="baseline")
    ax.text(W, ya, "schematic, not data", fontsize=7, color=META, ha="right", va="baseline")
    ax.plot([0.0, W], [ya - 0.1, ya - 0.1], color=META, lw=0.6)
    fam = [(1, "L"), (3, "L"), (6, "L"), (4, "R")]       # one family: lost on the holo branch of T3, T5, T8, mono T6
    yc = Hf - 1.12
    cw_ = 1.95
    for k, (x0, head, sw_, txt) in enumerate((
            (0.02, "1  The real labelling", (),
             "One gene family, lost (\u00d7) on 3 holocentric and 1 monocentric branch: it passes the rule "
             "(\u2265 3 holocentric, \u2264 1 monocentric). The score is the number of families that pass."),
            (2.25, "2  A label swap", (0, 3),
             "Exchange holocentric and monocentric (\u21c4) in some origins, here T2 and T5: the same losses now fall "
             "on 2 + 2 branches and the family fails. 2\u2077 = 128 labellings, the real one among them."))):
        ax.text(x0, yc + 0.62, head, fontsize=8, fontweight="bold", va="bottom")
        cherries(ax, x0 + 0.02, yc, cw_, swapped=sw_, losses=fam)
        import textwrap
        ax.text(x0, yc - 0.2, "\n".join(textwrap.wrap(txt, 39)), fontsize=7, va="top", linespacing=1.25)
    # 3: what a signature would look like, and what no signature looks like (invented shapes)
    x3 = 4.48
    ax.text(x3, yc + 0.62, "3  Score all 128, compare", fontsize=8, fontweight="bold", va="bottom")
    shape = np.array([1, 3, 7, 13, 19, 21, 18, 13, 8, 4, 2, 1], dtype=float)
    for j, (lab, rx) in enumerate((("shared signature", 13.2), ("no signature", 5.0))):
        sa = axes_in(x3 + 0.05 + j * 1.02, yc - 0.02, 0.9, 0.5)
        sa.bar(np.arange(len(shape)), shape, width=0.9, color=SWAP, lw=0)
        sa.axvline(rx, color=HOLO, lw=1.6)
        sa.set_xlim(-0.8, 14.0)
        sa.set_ylim(0, 27)
        sa.set_xticks([])
        sa.set_yticks([])
        sa.spines["left"].set_visible(False)
        sa.text(0.5, 1.03, lab, transform=sa.transAxes, ha="center", va="bottom", fontsize=7)
    ax.text(x3, yc - 0.2, "\n".join(textwrap.wrap(
        "p = share of the 128 labellings scoring at least as high as the real one. A shared signature puts the real "
        "labelling above all 127 swaps: p = 1/128 = 0.008, the bar fixed before the counts.", 38)),
        fontsize=7, va="top", linespacing=1.25)

    # b-e: the data
    yb = Hf - 2.42
    ax.text(0.0, yb, "b\u2013e", fontsize=10, fontweight="bold", va="baseline")
    ax.text(0.4, yb, "The real labelling (purple) among the 127 swaps (grey)", fontsize=9, va="baseline")
    ax.plot([0.0, W], [yb - 0.1, yb - 0.1], color=META, lw=0.6)
    panels = [
        ("loss", "b  Families lost", "\u2265 3 holo, \u2264 1 mono branches", "families"),
        ("gain", "c  Copy gains", "\u2265 3 holo, no sister branch", "families"),
        ("decrease", "d  Copy decreases", "\u2265 3 holo, no sister branch", "families"),
        ("complexes", "e  Complexes lost", "origins with a loss", "origins"),
    ]
    x_left, gap_x, w_ax, h_ax = 0.42, 0.34, 1.2, 1.1
    y_ax = yb - 0.55 - h_ax
    axs = []
    for i, (key, title, sub, xl) in enumerate(panels):
        a_ = axes_in(x_left + i * (w_ax + gap_x), y_ax, w_ax, h_ax)
        null_panel(a_, scores[key], stored[key], title, sub, xl,
                   expected=stored["complexes|expected"] if key == "complexes" else None)
        axs.append(a_)
    axs[0].set_ylabel("labellings", labelpad=2)
    rate = {k: stored[k] for k in ("loss|all|0.001", "gain|all|0.001|all7", "decrease|all|0.001|all7")}
    sac = stored.get("complex|SAC|rate")
    notes = (
        "e: dashed, the count expected from each branch's own genome-wide loss rate "
        f"({stored['complexes|expected']:.1f}); the one shugoshin loss counted at T3 was later rejected by the SGO "
        "gene tree. Rate-adjusted versions, counting a family only where its holocentric losses are unlikely "
        "(p_family \u2264 0.001) at each branch's own rate: losses p = "
        f"{fmt_p(rate['loss|all|0.001'])}, copy gains {fmt_p(rate['gain|all|0.001|all7'])}, decreases "
        f"{fmt_p(rate['decrease|all|0.001|all7'])}, complexes {fmt_p(stored['complexes|rate'])} (closest: the "
        f"spindle checkpoint, p = {fmt_p(sac)}); none reaches 1/128. Real data: main/genes.tsv and transitions.tsv "
        "rescored with "
        "scan_tiers.py, scan_copies.py and scan_sets.py; every real score and p equals tiers.tsv, copy_tiers.tsv and "
        "complex_tests.tsv" + (f"; commit {commit}." if commit else "."))
    import textwrap
    ax.text(0.0, y_ax - 0.42, "\n".join(textwrap.wrap(notes, 118)), fontsize=7, color=META, va="top",
            linespacing=1.3)
    fig.savefig(out_png)
    return fig, sw


# ---------------------------------------------------------------- Figure 3
COMPLEX_ORDER = ["CENH3 loading", "CCAN", "KMN", "SAC", "CPC", "shugoshin", "cohesin", "condensin", "spindle"]
COMPLEX_LABEL = {"SAC": "checkpoint (SAC)", "CPC": "passenger (CPC)"}
COUNTED = ("CENH3", "SYN4")      # units whose present cells print their number of intact copies
LEFT_OUT = ("TPXL6-short",)     # tested, but left out of Figure 3 (22 Dec); the facts sheet keeps its cells
DROSERACEAE = ("Dionaea_muscipula", "Drosera_regia", "Drosera_capensis", "Drosera_binata", "Drosera_paradoxa",
               "Drosera_scorpioides")
AN = "results/comparative/gene_scan/analysis"
PRES, FRAG, BAND = "#46627f", "#b3c2d1", "#f3ebf6"   # present, fragment, holocentric band


def syn4_copies(repo):
    """Intact SYN4 copies and fragments per genome: the members inside SYN4's clade of the kleisin tree
    (gene_trees/panel_SYN/labels.tsv, less those panel_tree_KLE.txt places outside the clade), their protein lengths
    (panel/members.tsv); models next to each other on one sequence are one gene split by the annotation (summed);
    a copy is intact at >= 50% of the median length, else a fragment. -> {species: (intact, fragments, lengths)}"""
    lab = pd.read_csv(os.path.join(repo, AN, "gene_trees", "panel_SYN", "labels.tsv"), sep="\t")
    lab = lab[(lab["unit"] == "SYN4") & (lab["role"] == "member")]
    mem = pd.read_csv(os.path.join(repo, AN, "panel", "members.tsv"), sep="\t")
    mem = mem[mem["unit"] == "SYN4"][["species", "gene", "length"]]
    outside = set()
    for line in open(os.path.join(repo, AN, "gene_trees", "panel_tree_KLE.txt")):
        m = re.match(r"\s+(\S+) (\S+) \S+ \(SYN4, family \S+\): outside", line)
        if m:
            outside.add((m.group(1), m.group(2)))
    df = lab.merge(mem, on=["species", "gene"], how="left")
    df = df[[(s, g) not in outside for s, g in zip(df["species"], df["gene"])]]
    if df["length"].isna().any():
        raise SystemExit(f"Figure 3: SYN4 members without a length: {df[df['length'].isna()]['gene'].tolist()}")

    def place(g):  # chr2_dom-g1366 -> ("chr2_dom", 1366); g15504_rnasupp -> ("", 15504)
        m = re.match(r"(?:(.+)-)?g(\d+)", g)
        return (m.group(1) or "", int(m.group(2))) if m else (g, -10)

    med = float(df["length"].median())
    out = {}
    for sp, d in df.groupby("species"):
        d = d.assign(seq=[place(g)[0] for g in d["gene"]], num=[place(g)[1] for g in d["gene"]])
        d = d.sort_values(["seq", "num"])
        runs, prev = [], None
        for _, r in d.iterrows():       # runs of models next to each other on one sequence
            if prev is not None and r["seq"] and r["seq"] == prev["seq"] and r["num"] == prev["num"] + 1:
                runs[-1].append((int(r["length"]), r["gene"]))
            else:
                runs.append([(int(r["length"]), r["gene"])])
            prev = r
        genes = []
        for run in runs:
            total = sum(L for L, _ in run)
            # one gene split by the annotation: some pieces are partial and together they make one protein's length;
            # neighbours that are each whole (a tandem pair, as in Ipomoea) stay apart
            if len(run) > 1 and any(L < 0.5 * med for L, _ in run) and total <= 1.5 * med:
                genes.append((total, [x for _, x in run]))
            else:
                genes += [(L, [x]) for L, x in run]
        out[sp] = genes
    res = {}
    for sp, gl in out.items():
        intact = [L for L, _ in gl if L >= 0.5 * med]
        frag = [L for L, _ in gl if L < 0.5 * med]
        res[sp] = (len(intact), len(frag), sorted(intact, reverse=True) + sorted(frag, reverse=True), gl)
    return res, med


def profile_states(repo):
    """Every genome x panel gene of Figure 3, with no open state: present (an intact gene), fragment (only a remnant:
    the panel's 'remnant', or a fragment in the gene's synteny slot) or absent; `gap` marks a fragment or absence where
    the synteny check found an assembly gap or a sequence end in the gene's slot (drawn as N). The calls are those of
    18 Dec (sets/final_calls.tsv), with three later checks: KNL2 in the six Droseraceae from the profile search (its
    verdict's synteny gives the N), SGO in Luzula from its gene tree, SYN4 intact copies from the kleisin tree.
    -> (DataFrame species, unit, complex, state, gap, copies, set_by, published, agrees; syn4; median SYN4 length)"""
    fc = pd.read_csv(os.path.join(repo, AN, "sets", "final_calls.tsv"), sep="\t")
    pc = pd.read_csv(os.path.join(repo, AN, "panel", "calls.tsv"), sep="\t")
    vd = pd.read_csv(os.path.join(repo, AN, "profile", "KNL2", "verdict.tsv"), sep="\t")
    tc = pd.read_csv(os.path.join(repo, AN, "gene_trees", "panel_tree_calls_BUB3_SGO.tsv"), sep="\t")
    cc = pd.read_csv(os.path.join(repo, AN, "panel", "controls_check.tsv"), sep="\t")
    syn4, med = syn4_copies(repo)
    rows = []
    for _, r in fc.iterrows():
        syn = "" if pd.isna(r["synteny"]) else str(r["synteny"])
        if r["final"] == "present":
            st = "present"
        elif r["panel_call"] == "remnant" or syn == "fragment in its slot":
            st = "fragment"
        else:
            st = "absent"
        rows.append(dict(species=r["species"], unit=r["unit"], complex=r["complex"], state=st,
                         gap=bool(st != "present" and syn == "gap or sequence end"), copies=None,
                         set_by=f"sets/final_calls.tsv: {r['final']} (panel {r['panel_call']}"
                                + (f"; synteny {syn})" if syn else ")")))
    g = pd.DataFrame(rows).set_index(["species", "unit"])
    if g.index.duplicated().any():
        raise SystemExit("Figure 3: final_calls.tsv has a genome x unit twice")
    for _, r in vd[vd["species"].isin(DROSERACEAE)].iterrows():
        v = str(r["verdict"])
        st = "present" if v.startswith("present") else "absent"
        gap = bool(st == "absent" and str(r["synteny"]) == "gap or sequence end")
        g.loc[(r["species"], "KNL2"), ["state", "gap", "set_by"]] = [
            st, gap, f"profile/KNL2/verdict.tsv: {v} ({r['reason']})"]
    for _, r in tc.iterrows():
        if r["verdict"] == "loss rejected":
            for sp in str(r["holo_species"]).split(","):
                g.loc[(sp, r["gene"]), ["state", "gap", "set_by"]] = [
                    "present", False, f"gene_trees/panel_tree_calls_BUB3_SGO.tsv: loss rejected ({r['reason']})"]
    for _, r in pc[pc["unit"] == "CENH3"].iterrows():
        if g.loc[(r["species"], "CENH3"), "state"] == "present":
            # copies in the scan's input; a gene found only in its synteny slot (unannotated) is one copy
            g.loc[(r["species"], "CENH3"), "copies"] = max(int(r["copies_input"]), 1)
    for sp, (n_int, n_frag, _lens, _gl) in syn4.items():
        g.loc[(sp, "SYN4"), "copies"] = n_int
        if n_int == 0:
            g.loc[(sp, "SYN4"), "state"] = "fragment" if n_frag else "absent"
    g["published"] = ""
    g["agrees"] = ""
    for _, r in cc.iterrows():
        if (r["species"], r["unit"]) not in g.index:
            continue
        ours = g.loc[(r["species"], r["unit"]), "state"]
        exp = str(r["expected"])
        g.loc[(r["species"], r["unit"]), ["published", "agrees"]] = [
            f"{exp} ({str(r['source']).split(' ')[0]} {str(r['source']).split(' ')[1]})",
            "yes" if (exp in ("absent", "remnant")) == (ours != "present") else "no"]
    missing = set(g["complex"]) - set(COMPLEX_ORDER)
    if missing:
        raise SystemExit(f"Figure 3: complexes without a place in COMPLEX_ORDER: {sorted(missing)}")
    return g.reset_index(), syn4, med


def text_width_in(texts, **kw):
    """Widest of `texts` in inches, as drawn with the given text properties."""
    f = plt.figure()
    r = f.canvas.get_renderer()
    w = max(f.text(0, 0, t, **kw).get_window_extent(r).width for t in texts) / f.dpi
    plt.close(f)
    return w


def fig3(repo, out_png, commit=""):
    import textwrap
    from matplotlib.patches import Rectangle
    g, syn4, med = profile_states(repo)
    tree = parse_newick(open(os.path.join(repo, "config", "gene_scan_species_tree.txt")).read())
    roles = pd.read_csv(os.path.join(repo, "config", "gene_scan.csv"))
    holo = set(roles.loc[roles["centromere"] == "holocentric", "species_id"])
    hr = roles[roles["role"] == "holo"]
    trans = dict(zip(hr["species_id"], hr["transition"]))
    H_, order, P = layout(tree)
    if set(order) != set(g["species"]):
        raise SystemExit("Figure 3: the tree and final_calls.tsv hold different genomes")
    G = g.set_index(["species", "unit"])
    shown = g[~g["unit"].isin(LEFT_OUT)]
    groups = [(c, list(dict.fromkeys(shown.loc[shown["complex"] == c, "unit"]))) for c in COMPLEX_ORDER]
    groups = [(c, us) for c, us in groups if us]
    n = len(order)
    # geometry in inches (the axes' data units are inches of the figure)
    x_cx, x_br, x_gn, x_g0, x_g1 = 0.92, 0.98, 1.60, 1.68, 6.46
    cw = (x_g1 - x_g0) / n
    bw, bh, rh, ggap = 0.17, 0.084, 0.114, 0.05
    n_rows = sum(len(us) for _, us in groups)
    grid_h = n_rows * rh + (len(groups) - 1) * ggap
    name_h = text_width_in([display_name(s) for s in order], fontsize=7, style="italic")
    top_pad, tree_h, pill_h, bottom_h = 0.04, 0.50, 0.20, 0.98
    H = top_pad + tree_h + 0.12 + name_h + 0.05 + pill_h + grid_h + bottom_h
    fig = plt.figure(figsize=(WIDTH_IN, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, WIDTH_IN)
    ax.set_ylim(0, H)
    ax.set_axis_off()
    y_root = H - top_pad
    y_tip = y_root - tree_h
    y_pill = y_tip - 0.12 - name_h - 0.05 - pill_h / 2
    y_g = y_pill - pill_h / 2          # top of the grid

    def colx(i):
        return x_g0 + (i + 0.5) * cw

    def nx(node):
        return x_g0 + (-P(node)[1] + 0.5) * cw

    def ny(node):
        return y_root - P(node)[0] / H_ * tree_h

    def all_holo(node):
        return all(t in holo for t in tips_of(node))

    # the declared tree, root at the top; holocentric lineages purple
    clades = []

    def draw(node):
        if isinstance(node, str):
            return
        xs = [nx(k) for k in node]
        ax.plot([min(xs), max(xs)], [ny(node)] * 2, color=HOLO if all_holo(node) else BRANCH,
                lw=1.6 if all_holo(node) else 1.0, solid_capstyle="butt")
        for k in node:
            h = all_holo(k)
            ax.plot([nx(k)] * 2, [ny(node), ny(k)], color=HOLO if h else BRANCH, lw=1.6 if h else 1.0,
                    solid_capstyle="butt")
            if h and not all_holo(node):
                clades.append(k)
            draw(k)

    draw(tree)
    for i, sp in enumerate(order):
        x = colx(i)
        ax.plot(x, y_tip - 0.055, "o", ms=4.2, mfc=HOLO if sp in holo else "white",
                mec=HOLO if sp in holo else MONO_EDGE, mew=0.9, zorder=3)
        ax.text(x, y_tip - 0.12, display_name(sp), ha="right", va="center", rotation=90, rotation_mode="anchor",
                fontsize=7, style="italic")
    # one label per origin, over its holocentric columns
    for k in clades:
        idx = [order.index(t) for t in tips_of(k)]
        a, b = colx(min(idx)), colx(max(idx))
        lab = "/".join(sorted({trans[t] for t in tips_of(k)}))
        ax.text((a + b) / 2, y_pill, lab, ha="center", va="center", color="white", fontsize=7, fontweight="bold",
                zorder=4, bbox=dict(boxstyle="round,pad=0.15,rounding_size=0.2", fc=HOLO, ec="none"))
    # rows
    y_bottom = y_g - grid_h
    for i, sp in enumerate(order):
        if sp in holo:
            ax.add_patch(Rectangle((colx(i) - cw / 2, y_bottom - 0.03), cw, y_g - y_bottom + 0.03 + pill_h,
                                   fc=BAND, ec="none", zorder=0))
    y = y_g
    for c, us in groups:
        y0 = y
        for u in us:
            yc = y - rh / 2
            ax.text(x_gn, yc, u, ha="right", va="center", fontsize=7)
            for i, sp in enumerate(order):
                r = G.loc[(sp, u)]
                x = colx(i)
                st = r["state"]
                fc_ = PRES if st == "present" else FRAG if st == "fragment" else "white"
                ax.add_patch(Rectangle((x - bw / 2, yc - bh / 2), bw, bh, fc=fc_, ec=PRES,
                                       lw=0.5 if st == "present" else 0.7, zorder=2))
                if st != "present" and r["gap"]:
                    ax.text(x, yc - 0.002, "N", ha="center", va="center", fontsize=7, fontweight="bold",
                            color="black", zorder=3)
                if st == "present" and u in COUNTED and r["copies"] is not None and r["copies"] == r["copies"]:
                    ax.text(x, yc - 0.002, str(int(r["copies"])), ha="center", va="center", fontsize=7,
                            fontweight="bold", color="white", zorder=3)
            y -= rh
        y1 = y
        ax.plot([x_br, x_br], [y1 + 0.02, y0 - 0.02], color=META, lw=0.8, solid_capstyle="butt")
        ax.text(x_cx, (y0 + y1) / 2, COMPLEX_LABEL.get(c, c), ha="right", va="center", fontsize=7, color=META)
        y -= ggap
    # legend
    ly = y_bottom - 0.2
    lx = 0.05
    r_ = fig.canvas.get_renderer()

    def right_of(t):
        return ax.transData.inverted().transform(t.get_window_extent(r_).get_points())[1][0]

    for label, st, nmark in (("present", "present", False), ("fragment", "fragment", False),
                             ("absent", "absent", False), ("absent, assembly gap at its place", "absent", True)):
        ax.add_patch(Rectangle((lx, ly - bh / 2), bw, bh, fc=PRES if st == "present" else FRAG if st == "fragment"
                               else "white", ec=PRES, lw=0.5 if st == "present" else 0.7))
        if nmark:
            ax.text(lx + bw / 2, ly - 0.002, "N", ha="center", va="center", fontsize=7, fontweight="bold")
        t = ax.text(lx + bw + 0.06, ly, label, va="center", fontsize=7)
        lx = right_of(t) + 0.2
    ax.add_patch(Rectangle((lx, ly - bh / 2), bw, bh, fc=PRES, ec=PRES, lw=0.5))
    ax.text(lx + bw / 2, ly - 0.002, "2", ha="center", va="center", fontsize=7, fontweight="bold", color="white")
    ax.text(lx + bw + 0.06, ly, "intact copies (CENH3, SYN4)", va="center", fontsize=7)
    n_gap = int((shown["gap"] & (shown["state"] != "present")).sum())
    notes = (
        "Fragment: only a remnant of the gene (the panel's 'remnant', or a fragment in its synteny slot). N: no intact "
        f"gene, and the synteny check met a run of N or a sequence end where it would sit ({n_gap} cells). Calls of "
        "18 Dec with three later checks: KNL2 in the Droseraceae from the profile search (no locus in any of the six), "
        "SGO in Luzula from its gene tree (present), SYN4 copies from the kleisin tree (intact at \u2265 50% of the "
        f"median length, {med:,.0f} aa; split models joined). Real data: sets/final_calls.tsv, profile/KNL2/"
        "verdict.tsv, gene_trees/, panel/calls.tsv and members.tsv" + (f"; commit {commit}." if commit else "."))
    ax.text(0.05, ly - 0.17, "\n".join(textwrap.wrap(notes, 118)), va="top", ha="left", fontsize=7, color=META,
            linespacing=1.3)
    fig.savefig(out_png)
    return fig, g


# ---------------------------------------------------------------- Figure 4
DROS7 = ("Nepenthes_gracilis",) + DROSERACEAE
RIP = os.path.join(AN, "riparian")
LOCUS_COL = {1: "#2166ac", 2: "#b2182b", 0: "#5a5a5a"}   # SYN4 locus 1, locus 2, neither or both
SEED_ORIGIN = "T7"      # the origin whose holocentrics define the two SYN4 loci


def prune(node, keep):
    """The declared tree cut down to the tips in `keep` (single-child nodes removed)."""
    if isinstance(node, str):
        return node if node in keep else None
    kids = [k for k in (prune(c, keep) for c in node) if k is not None]
    if not kids:
        return None
    return kids[0] if len(kids) == 1 else kids


def knl2_sources(repo):
    """Nepenthes' KNL2 members and their class: alpha where the profile's AT5G02520 part covers more, else beta."""
    loci = pd.read_csv(os.path.join(repo, AN, "profile", "KNL2", "loci.tsv"), sep="\t")
    ne = loci[(loci["species"] == "Nepenthes_gracilis") & (loci["profile"] == "all")]
    out = {}
    for _, r in ne.iterrows():
        cov = dict(x.split(":") for x in str(r["model_cover"]).split(";"))
        a = float(cov.get("KNL2_AT5G02520", 0))
        b = float(cov.get("KNL2_AT1G58210", 0))
        out[str(r["members"]).split(",")[0]] = "\u03b1KNL2" if a > b else "\u03b2KNL2"
    return out, loci


def knl2_blocks(repo, srcs):
    """Per Droseraceae genome and Nepenthes KNL2 slot: every block syntenic to that slot (synteny_knl2/slots.json),
    most anchors first, with its runs of N at the gene's place. -> {(species, class): [slot dicts]}"""
    sj = json.load(open(os.path.join(repo, AN, "synteny_knl2", "slots.json")))
    out = {}
    for rec in sj:
        s = rec["slot"]
        if rec["species"] not in DROSERACEAE or not s or s.get("source") != "Nepenthes_gracilis":
            continue
        gene = s["source_genes"].split("(")[0]
        if gene not in srcs:
            raise SystemExit(f"Figure 4: KNL2 slot from {gene}, which is no Nepenthes KNL2 member of the profile")
        out.setdefault((rec["species"], srcs[gene]), []).append(s)
    for k in out:
        out[k].sort(key=lambda s: -s["n_anchors"])
    return out


def natural_key(s):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", str(s))]


def syn4_loci(repo, syn4, med):
    """Every SYN4 copy and fragment of the seven genomes with its place in GENESPACE's gene table: the members of
    syn4_copies() (split models joined), placed by riparian/syn4_genes.tsv, and the fragments found only by alignment in
    synteny_syn4 (slots whose verdict is a fragment and that hold no annotated member), placed by their alignment.
    -> DataFrame species, gene, length, intact, chr, start, end, in_gs"""
    sg = pd.read_csv(os.path.join(repo, RIP, "syn4_genes.tsv"), sep="\t")
    rows = []
    for sp in DROS7:
        for L, gl in syn4[sp][3]:
            d = sg[(sg["species"] == sp) & sg["gene"].isin(gl) & sg["chr"].notna()]
            rows.append(dict(species=sp, gene="+".join(gl), length=L, intact=L >= 0.5 * med,
                             chr=d["chr"].iloc[0] if len(d) else "", start=d["start"].min() if len(d) else None,
                             end=d["end"].max() if len(d) else None, in_gs=bool(len(d)), how="annotated"))
            if len(d) and d["chr"].nunique() > 1:
                raise SystemExit(f"Figure 4: SYN4 models {gl} of {sp} lie on more than one sequence")
    sj = json.load(open(os.path.join(repo, AN, "synteny_syn4", "slots.json")))
    seen = set()
    for rec in sj:
        s = rec["slot"]
        if rec["species"] not in DROS7 or not s["verdict"].startswith("fragment"):
            continue
        if [x for x in s.get("slot_genes", []) if x.get("member") == "SYN4"]:
            continue
        m = re.search(r"at (\S+):(\d+)-(\d+)", s["evidence"])
        if not m:
            raise SystemExit(f"Figure 4: a SYN4 fragment of {rec['species']} without a place: {s['evidence']}")
        key = (rec["species"], m.group(1), int(m.group(2)))
        if key in seen:
            continue
        seen.add(key)
        rows.append(dict(species=rec["species"], gene="alignment only", length=None, intact=False, chr=m.group(1),
                         start=int(m.group(2)), end=int(m.group(3)), in_gs=True, how=s["evidence"]))
    return pd.DataFrame(rows)


def syn4_two_loci(repo, drawn, seed_species):
    """Each drawn SYN4 copy or fragment put in one of two loci by the GENESPACE blocks between all pairs of the
    seven genomes: locus 1 holds the intact copies of `seed_species` (the T7 holocentrics), locus 2 their fragments;
    any other copy joins the locus whose members share more block hits with it (0: no block joins it to either).
    -> (Series locus by drawn index; DataFrame of hits to locus 1 and locus 2; hit matrix between the drawn loci)"""
    b = pd.read_csv(os.path.join(repo, RIP, "blocks.tsv"), sep="\t")
    b["lo1"], b["hi1"] = b[["startBp1", "endBp1"]].min(axis=1), b[["startBp1", "endBp1"]].max(axis=1)
    b["lo2"], b["hi2"] = b[["startBp2", "endBp2"]].min(axis=1), b[["startBp2", "endBp2"]].max(axis=1)
    idx = list(drawn.index)
    M = pd.DataFrame(0, index=idx, columns=idx)
    for i in idx:
        a = drawn.loc[i]
        d = b[(b["genome1"] == a["species"]) & (b["chr1"] == a["chr"]) & (b["lo1"] <= a["end"]) & (b["hi1"] >= a["start"])]
        for j in idx:
            o = drawn.loc[j]
            if o["species"] == a["species"]:
                continue
            e = d[(d["genome2"] == o["species"]) & (d["chr2"] == o["chr"]) & (d["lo2"] <= o["end"]) & (d["hi2"] >= o["start"])]
            M.loc[i, j] = int(e["nHits1"].sum())
    seeds = drawn[drawn["species"].isin(seed_species)]
    s1 = [i for i in seeds.index if seeds.loc[i, "intact"] and M.loc[i].sum() > 0]
    s2 = [i for i in seeds.index if not seeds.loc[i, "intact"] and M.loc[i].sum() > 0]
    if not s1 or not s2:
        raise SystemExit(f"Figure 4: the two SYN4 loci need intact copies and fragments of {seed_species} in blocks")
    h = pd.DataFrame({"hits_1": M[s1].sum(axis=1), "hits_2": M[s2].sum(axis=1)})
    loc = pd.Series(0, index=idx)
    loc[s1], loc[s2] = 1, 2
    for i in idx:
        if i in s1 or i in s2:
            continue
        h1, h2 = h.loc[i, "hits_1"], h.loc[i, "hits_2"]
        loc[i] = 1 if h1 > h2 else 2 if h2 > h1 else 0
    return loc, h, M


def syn4_windows(repo, drawn, W=20):
    """The 2W+1 genes around every drawn SYN4 copy or fragment, in GENESPACE's gene order (combBed `ord`, ranked
    within the chromosome); a fragment found only by alignment sits between the genes on either side.
    -> (win: {drawn index: DataFrame genome, chr, id, og, rank, is_syn4}; centre: {drawn index: rank})"""
    import numpy as np
    g = pd.read_csv(os.path.join(repo, RIP, "genes.tsv.gz"), sep="\t",
                    usecols=["genome", "chr", "start", "end", "id", "ord", "og"])
    g = g.sort_values(["genome", "ord"])
    g["rank"] = g.groupby(["genome", "chr"]).cumcount()
    win, centre = {}, {}
    for i, r in drawn.iterrows():
        d = g[(g["genome"] == r["species"]) & (g["chr"] == r["chr"])]
        ins = d[(d["start"] <= r["end"]) & (d["end"] >= r["start"])]
        c = float(ins["rank"].mean()) if len(ins) else float(np.searchsorted(d["start"].to_numpy(), r["start"])) - 0.5
        w = d[(d["rank"] >= int(np.floor(c)) - W) & (d["rank"] <= int(np.ceil(c)) + W)].copy()
        w["is_syn4"] = w["rank"].isin(ins["rank"])
        win[i], centre[i] = w, c
    return win, centre


def window_links(win, drawn, order, min_shared):
    """Genes of one GENESPACE orthogroup (og) in the windows of neighbouring rows, SYN4's own orthogroup left out.
    A pair of windows is joined where they share at least `min_shared` orthogroups.
    -> (pairs: DataFrame up, dn, shared; links: list of (up index, up rank, down index, down rank))"""
    syn_og = set(pd.concat([w.loc[w["is_syn4"], "og"] for w in win.values()]))
    pairs, links = [], []
    for up, dn in zip(order[:-1], order[1:]):
        for i in drawn.index[drawn["species"] == up]:
            for j in drawn.index[drawn["species"] == dn]:
                a, b = win[i], win[j]
                shared = (set(a["og"].dropna()) & set(b["og"].dropna())) - syn_og
                pairs.append(dict(up=i, dn=j, shared=len(shared)))
                if len(shared) >= min_shared:
                    for og in shared:
                        for ra in a.loc[a["og"] == og, "rank"]:
                            for rb in b.loc[b["og"] == og, "rank"]:
                                links.append((i, int(ra), j, int(rb)))
    return pd.DataFrame(pairs), links


def chr_label(c):
    """chr1_sg1_s5 -> chr1 sg1; chr2_collapsed, chr6_hap1, chr2_dom -> chr2, chr6."""
    m = re.match(r"(chr\d+)_(sg\d+)_s\d+$", c)
    return f"{m.group(1)} {m.group(2)}" if m else re.sub(r"_(collapsed|hap\d|dom|nondom)$", "", c)


def draw_tree(ax, tree, P, H_, holo, trans, tx0, tx1, rowy, stem_cross=False):
    """The pruned declared tree, tips at their rows (rowy(i)), holocentric lineages purple with their origin."""
    def tx(node):
        return tx0 + (tx1 - tx0) * P(node)[0] / H_

    def ty(node):
        return rowy(-P(node)[1])

    def all_holo(node):
        return all(t in holo for t in tips_of(node))

    def draw(node):
        if isinstance(node, str):
            return
        ys = [ty(k) for k in node]
        ax.plot([tx(node)] * 2, [min(ys), max(ys)], color=HOLO if all_holo(node) else BRANCH, lw=1.0)
        for k in node:
            h = all_holo(k)
            ax.plot([tx(node), tx(k)], [ty(k)] * 2, color=HOLO if h else BRANCH, lw=1.6 if h else 1.0,
                    solid_capstyle="butt")
            if h and not all_holo(node):
                lab = "/".join(sorted({trans[t] for t in tips_of(k)}))
                ax.text((tx(node) + tx(k)) / 2, ty(k), lab, ha="center", va="center", color="white", fontsize=7,
                        fontweight="bold", zorder=4,
                        bbox=dict(boxstyle="round,pad=0.15,rounding_size=0.2", fc=HOLO, ec="none"))
            draw(k)

    draw(tree)
    if stem_cross:
        dro = [k for k in tree if not (isinstance(k, str) and k == "Nepenthes_gracilis")][0]
        ax.plot([(tx(tree) + tx(dro)) / 2], [ty(dro)], marker="x", ms=6, mew=1.6, color="black", zorder=5)


def knl2_track(ax, x0, y, pitch, cb, found, centre, h=0.07):
    """One block syntenic to a Nepenthes KNL2 place: the 15 neighbours of KNL2 in Nepenthes on either side, filled
    where the block keeps them, and KNL2's place between them: 'gene' (Nepenthes' own KNL2), 'N' (a run of N or a
    sequence end there) or 'empty'."""
    from matplotlib.patches import Rectangle
    ax.plot([x0, x0 + 30 * pitch + cb], [y, y], color="#b0b0b0", lw=0.6, zorder=1, solid_capstyle="butt")
    for off in list(range(-15, 0)) + list(range(1, 16)):
        xl = x0 + (off + 15) * pitch if off < 0 else x0 + 15 * pitch + cb + (off - 1) * pitch
        kept = off in found
        ax.add_patch(Rectangle((xl + 0.15 * pitch, y - h / 2), 0.7 * pitch, h, fc=PRES if kept else "white",
                               ec=PRES if kept else "#c8c8c8", lw=0.3, zorder=2))
    xc = x0 + 15 * pitch
    if centre == "gene":
        ax.add_patch(Rectangle((xc + 0.1 * pitch, y - 0.6 * h), cb - 0.2 * pitch, 1.2 * h, fc="black", ec="black",
                               lw=0.6, zorder=3))
    else:
        ax.add_patch(Rectangle((xc + 0.1 * pitch, y - 0.65 * h), cb - 0.2 * pitch, 1.3 * h, fc="white", ec="black",
                               lw=0.7, ls=(0, (2, 1)), zorder=3))
        if centre == "N":
            ax.text(xc + cb / 2, y - 0.004, "N", ha="center", va="center", fontsize=7, fontweight="bold", zorder=4)


def fig4(repo, out_png, commit=""):
    import textwrap
    import numpy as np
    from matplotlib.collections import LineCollection
    from matplotlib.patches import Rectangle
    tree = prune(parse_newick(open(os.path.join(repo, "config", "gene_scan_species_tree.txt")).read()), set(DROS7))
    roles = pd.read_csv(os.path.join(repo, "config", "gene_scan.csv"))
    holo = set(roles.loc[roles["centromere"] == "holocentric", "species_id"])
    hr = roles[roles["role"] == "holo"]
    trans = dict(zip(hr["species_id"], hr["transition"]))
    srcs, loci = knl2_sources(repo)
    hits = loci[loci["profile"] == "all"].groupby("species").size().to_dict()
    kb = knl2_blocks(repo, srcs)
    syn4, med = syn4_copies(repo)
    H_, order, P = layout(tree)
    n = len(order)
    rh_a, rh_b = 0.42, 0.52
    head_a, head_b, notes_h = 0.62, 0.7, 0.85
    Hfig = head_a + n * rh_a + head_b + n * rh_b + notes_h
    fig = plt.figure(figsize=(WIDTH_IN, Hfig))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, WIDTH_IN)
    ax.set_ylim(0, Hfig)
    ax.set_axis_off()
    top_a = Hfig - head_a
    top_b = top_a - n * rh_a - head_b

    def rowy_a(i):
        return top_a - (i + 0.5) * rh_a

    def rowy_b(i):
        return top_b - (i + 0.5) * rh_b

    def names(rowy, rh):
        x_name = 0.58
        for i, sp in enumerate(order):
            y = rowy(i)
            if sp in holo:
                ax.add_patch(Rectangle((x_name - 0.02, y - rh / 2), WIDTH_IN - x_name + 0.02, rh, fc=BAND, ec="none",
                                       zorder=0))
            ax.plot(x_name + 0.04, y, "o", ms=4.6, mfc=HOLO if sp in holo else "white",
                    mec=HOLO if sp in holo else MONO_EDGE, mew=0.9, zorder=3)
            nm = display_name(sp).replace("Drosera ", "D. ").replace("Nepenthes ", "N. ")
            ax.text(x_name + 0.12, y, nm, ha="left", va="center", fontsize=8, style="italic")

    def header(y, letter, title, x0, x1):
        ax.text(x0, y, letter, fontsize=10, fontweight="bold", va="baseline")
        ax.text(x0 + 0.16, y, title, fontsize=9, va="baseline")
        ax.plot([x0, x1], [y - 0.1, y - 0.1], color=META, lw=0.6)

    # ---- a: KNL2, the preserved neighbours of Nepenthes' two KNL2 places
    draw_tree(ax, tree, P, H_, holo, trans, 0.05, 0.55, rowy_a, stem_cross=True)
    names(rowy_a, rh_a)
    header(top_a + 0.42, "a", "KNL2: no copy in the six Droseraceae; its neighbours are kept", 0.05, 6.45)
    xh, pitch, cb = 1.88, 0.034, 0.1
    gx = {"\u03b1KNL2": 2.12, "\u03b2KNL2": 3.47}
    gw = 30 * pitch + cb
    for i, sp in enumerate(order):
        y = rowy_a(i)
        k = int(hits.get(sp, 0))
        ax.text(xh, y, str(k), ha="center", va="center", fontsize=9, fontweight="bold", color=PRES if k else "black")
        for cls, x0 in gx.items():
            if sp == "Nepenthes_gracilis":
                knl2_track(ax, x0, y, pitch, cb, set(range(-15, 16)), "gene")
                continue
            blks = kb.get((sp, cls), [])[:3]
            if not blks:
                ax.text(x0, y, "no syntenic block", ha="left", va="center", fontsize=7, color=META)
            dy = 0.115
            for j, s in enumerate(blks):
                yy = y + (len(blks) - 1) * dy / 2 - j * dy
                gap = bool(s["gap_runs"]) or "sequence end" in s["flags"]
                knl2_track(ax, x0, yy, pitch, cb, {int(o) for o in s["per"]}, "N" if gap else "empty")
    yh = top_a + 0.05
    ax.text(xh, yh, "profile\nhits", ha="center", va="bottom", fontsize=7, linespacing=1.1)
    for cls, x0 in gx.items():
        src = [g for g, c in srcs.items() if c == cls][0].split("-")[0]
        ax.text(x0 + gw / 2, yh, f"{cls} place\n(Nepenthes {chr_label(src)})", ha="center", va="bottom",
                fontsize=7, linespacing=1.1)
    lx, ly = 4.82, rowy_a(1) + 0.12
    knl2_track(ax, lx, ly, 0.022, 0.07, {-3, -2, 1, 3}, "empty", h=0.06)
    ax.text(lx, ly - 0.13, "filled: a neighbour of KNL2 in\nNepenthes, kept in this block\ndashed: KNL2's place, empty",
            ha="left", va="top", fontsize=7, linespacing=1.2)
    knl2_track(ax, lx, rowy_a(3) + 0.06, 0.022, 0.07, {-3, -2, 1, 3}, "N", h=0.06)
    ax.text(lx, rowy_a(3) - 0.07, "N: a run of N (assembly gap)\nat KNL2's place", ha="left", va="top", fontsize=7,
            linespacing=1.2)
    ax.text(lx, rowy_a(5) + 0.06, "one line per syntenic block\n(homeologous copies of the\nregion), up to three",
            ha="left", va="top", fontsize=7, linespacing=1.2)

    # ---- b: SYN4, 20 genes either side of every copy, joined by orthogroup to the next genome's windows
    draw_tree(ax, tree, P, H_, holo, trans, 0.05, 0.55, rowy_b)
    names(rowy_b, rh_b)
    header(top_b + 0.5, "b", "SYN4: one intact copy left in each holocentric lineage, at different loci", 0.05, 6.45)
    sl = syn4_loci(repo, syn4, med)
    drawn = sl[sl["in_gs"]].copy()
    seed_sp = list(hr.loc[hr["transition"] == SEED_ORIGIN, "species_id"])
    locus, lhits, lmat = syn4_two_loci(repo, drawn, seed_sp)
    drawn["locus"] = locus
    W, MIN_SHARED = 20, 5
    win, centre = syn4_windows(repo, drawn, W)
    pairs, links = window_links(win, drawn, order, MIN_SHARED)
    rows = {sp: list(drawn.index[drawn["species"] == sp]) for sp in order}
    maxw = max(len(v) for v in rows.values())
    bx0, bx1, wgap = 1.86, 6.02, 0.16
    p = (bx1 - bx0 - wgap * (maxw - 1)) / (maxw * (2 * W + 2))
    span, flip, wx = {}, {}, {}
    for i, w in win.items():
        span[i] = (int(w["rank"].min()), int(w["rank"].max()))

    def gx_of(i, rank):          # x of a gene of window i
        lo, hi = span[i]
        k = (hi - rank) if flip[i] else (rank - lo)
        return wx[i] + (k + 0.5) * p

    for r, sp in enumerate(order):
        idx = rows[sp]
        if r > 0:                # order the windows by where their linked genes sit in the row above, and flip a
            up = order[r - 1]    # window whose genes run against those of its best-linked window above
            bary = {}
            for j in idx:
                xs = [gx_of(i, ra) for (i, ra, jj, rb) in links if jj == j and i in rows[up]]
                bary[j] = float(np.mean(xs)) if xs else 1e9
            idx.sort(key=lambda j: (bary[j], natural_key(drawn.loc[j, "chr"])))
        widths = [(span[i][1] - span[i][0] + 1) * p for i in idx]
        x = (bx0 + bx1) / 2 - (sum(widths) + wgap * (len(idx) - 1)) / 2
        for i, wdt in zip(idx, widths):
            wx[i] = x
            flip[i] = False
            x += wdt + wgap
        if r > 0:
            for j in idx:
                cand = pairs[(pairs["dn"] == j) & (pairs["up"].isin(rows[order[r - 1]]))]
                if cand.empty or cand["shared"].max() < MIN_SHARED:
                    continue
                best = int(cand.loc[cand["shared"].idxmax(), "up"])
                pts = [(gx_of(best, ra), rb) for (i, ra, jj, rb) in links if i == best and jj == j]
                if len(pts) >= 3 and np.corrcoef([a for a, _ in pts], [b for _, b in pts])[0, 1] < 0:
                    flip[j] = True
    yrow = {sp: rowy_b(r) for r, sp in enumerate(order)}
    hb = 0.06
    linked = {(i, ra) for (i, ra, j, rb) in links} | {(j, rb) for (i, ra, j, rb) in links}
    seg = [[(gx_of(i, ra), yrow[drawn.loc[i, "species"]] - hb / 2), (gx_of(j, rb), yrow[drawn.loc[j, "species"]] + hb / 2)]
           for (i, ra, j, rb) in links]
    same = [drawn.loc[i, "locus"] == drawn.loc[j, "locus"] != 0 for (i, ra, j, rb) in links]
    for tinted in (False, True):    # links between windows of one locus tinted in its colour, drawn over the rest
        sel = [k for k, s in enumerate(same) if s == tinted]
        cols = [LOCUS_COL[int(drawn.loc[links[k][0], "locus"])] if tinted else "#9a9a9a" for k in sel]
        ax.add_collection(LineCollection([seg[k] for k in sel], colors=cols, linewidths=0.4,
                                         alpha=0.4 if tinted else 0.35, zorder=1.5 if tinted else 1,
                                         antialiaseds=False))
    for i, w in win.items():
        y = yrow[drawn.loc[i, "species"]]
        lo, hi = span[i]
        ax.plot([wx[i], wx[i] + (hi - lo + 1) * p], [y, y], color="#b0b0b0", lw=0.6, zorder=2, solid_capstyle="butt")
        for rk, is_s in zip(w["rank"], w["is_syn4"]):
            if is_s:
                continue
            on = (i, int(rk)) in linked
            ax.add_patch(Rectangle((gx_of(i, rk) - 0.35 * p, y - hb / 2), 0.7 * p, hb, fc="#5a5a5a" if on else "white",
                                   ec="#5a5a5a" if on else "#c8c8c8", lw=0.3, zorder=3))
        lab = chr_label(drawn.loc[i, "chr"]) + (", reversed" if flip[i] else "")
        ax.text(wx[i] + (hi - lo + 1) * p / 2, y - 0.075, lab, ha="center", va="top", fontsize=7, color=META, zorder=6,
                bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none", alpha=0.85))
    def cx_of(i):                # x of the SYN4 copy at the centre of window i
        return wx[i] + ((span[i][1] - centre[i]) if flip[i] else (centre[i] - span[i][0]) + 0.0) * p + 0.5 * p

    for _, pr in pairs[pairs["shared"] >= MIN_SHARED].iterrows():   # SYN4 to SYN4 where both windows share a locus
        i, j = int(pr["up"]), int(pr["dn"])
        if drawn.loc[i, "locus"] == drawn.loc[j, "locus"] != 0:
            c = LOCUS_COL[int(drawn.loc[i, "locus"])]
            ax.plot([cx_of(i), cx_of(j)], [yrow[drawn.loc[i, "species"]], yrow[drawn.loc[j, "species"]]], color=c,
                    lw=1.8, alpha=0.95, zorder=4, solid_capstyle="round")
    for i in win:
        c = LOCUS_COL[int(drawn.loc[i, "locus"])]
        ax.plot(cx_of(i), yrow[drawn.loc[i, "species"]], "o", ms=6.0, mfc=c if drawn.loc[i, "intact"] else "white",
                mec=c, mew=1.3, zorder=5)
    xc_col = 6.25
    for r, sp in enumerate(order):
        off = int((~sl[(sl["species"] == sp)]["in_gs"]).sum())
        ax.text(xc_col, rowy_b(r), f"{syn4[sp][0]}" + ("\u2020" if off else ""), ha="center", va="center",
                fontsize=9, fontweight="bold", color=PRES)
    ax.text(xc_col, top_b + 0.05, "intact\ncopies", ha="center", va="bottom", fontsize=7, linespacing=1.1)
    for k, (yy, lab) in enumerate(((top_b + 0.25, "locus 1: the copy T7 kept intact"),
                                   (top_b + 0.08, "locus 2: the copy T6 kept intact")), 1):
        ax.plot(1.93, yy, "o", ms=6.0, mfc=LOCUS_COL[k], mec=LOCUS_COL[k], mew=1.3)
        ax.text(2.03, yy, lab, ha="left", va="center", fontsize=7, color=LOCUS_COL[k])
    for xx, fill, lab in ((3.95, True, "intact copy"), (4.75, False, "fragment"),):
        ax.plot(xx, top_b + 0.25, "o", ms=6.0, mfc="black" if fill else "white", mec="black", mew=1.3)
        ax.text(xx + 0.1, top_b + 0.25, lab, ha="left", va="center", fontsize=7)
    ax.plot(3.95, top_b + 0.08, "o", ms=6.0, mfc="white", mec=LOCUS_COL[0], mew=1.3)
    ax.text(4.05, top_b + 0.08, "grey: on neither locus", ha="left", va="center", fontsize=7, color=META)

    notes = (
        "\u00d7: KNL2 lost on the Droseraceae stem. a: profile hits = KNL2 loci the HMMER profile finds in each whole "
        "assembly (it finds all 7 control genomes' KNL2). b: the 20 genes either side of every SYN4 copy (\u25cf) or "
        f"fragment (\u25cb, < 50% of the median, {med:,.0f} aa); grey lines join genes of one orthogroup in windows "
        f"of neighbouring rows sharing \u2265 {MIN_SHARED} (tinted where both windows hold copies of one locus; "
        "dark boxes: genes so joined); thick lines join copies of one locus. Loci from the GENESPACE blocks between "
        "all seven genomes: locus 1 holds the T7 holocentrics' intact copies, locus 2 their fragments, any other "
        "copy the locus it shares more block anchors with (grey: none). \u2020 Nepenthes' second copy, on "
        "chr11_nondom, is outside "
        "GENESPACE. Real data: profile/KNL2/, synteny_knl2/slots.json, riparian/ (the gene scan's GENESPACE), "
        "synteny_syn4/slots.json, gene_trees/panel_SYN/, panel/members.tsv" + (f"; commit {commit}." if commit else "."))
    ax.text(0.05, top_b - n * rh_b - 0.12, "\n".join(textwrap.wrap(notes, 118)), va="top", ha="left", fontsize=7,
            color=META, linespacing=1.3)
    fig.savefig(out_png)
    pairs["up_gene"] = [drawn.loc[i, "gene"] for i in pairs["up"]]
    pairs["dn_gene"] = [drawn.loc[j, "gene"] for j in pairs["dn"]]
    drawn["window_flipped"] = [flip[i] for i in drawn.index]
    return fig, dict(loci=sl, drawn=drawn, knl2=kb, pairs=pairs, lhits=lhits, lmat=lmat, seed_species=seed_sp,
                     med=med, syn4=syn4, hits=hits, srcs=srcs, n_links=len(links), W=W, min_shared=MIN_SHARED)


# ---------------------------------------------------------------- facts sheet
def write_facts(repo, out_md, sw, grid, info, commit=""):
    """tac_facts.md: every number on the four figures, with the file it comes from, for writing the legends."""
    import numpy as np
    roles = pd.read_csv(os.path.join(repo, "config", "gene_scan.csv"))
    own = set(pd.read_csv(os.path.join(repo, "config", "species.csv"))["species_id"]) & set(roles["species_id"])
    cx = pd.read_csv(os.path.join(repo, AN, "sets", "complex_tests.tsv"), sep="\t")
    cc = pd.read_csv(os.path.join(repo, AN, "panel", "controls_check.tsv"), sep="\t")
    fc = pd.read_csv(os.path.join(repo, AN, "sets", "final_calls.tsv"), sep="\t").set_index(["species", "unit"])
    vd = pd.read_csv(os.path.join(repo, AN, "profile", "KNL2", "verdict.tsv"), sep="\t")
    scores, stored, checks = sw
    L = []
    w = L.append
    w("# TAC gene-scan figures: the facts behind them")
    w("")
    w("Generated by workflow/scripts/comparative/tac_figures.py from the scan's tables" +
      (f" (commit {commit})" if commit else "") + ". Every number below is read or recomputed from the file named.")
    w("Write the legends from these; nothing here is phrased for the report.")
    w("")
    w("## Figure 1, design (config/gene_scan.csv, config/gene_scan_species_tree.txt)")

    def role_at(r, t):  # "mono sister (T6); outgroup (T7)" -> the part for transition t
        parts = [p.strip() for p in str(r).split(";")]
        hit = [p for p in parts if f"({t})" in p]
        return re.sub(r"\s*\(T\d\)", "", (hit or parts)[0])

    for t in sorted({x for v in roles["transition"] for x in str(v).split()}):
        sub = roles[roles["transition"].astype(str).str.split().map(lambda v: t in v)]
        parts = []
        for role in ("holo", "mono sister", "outgroup"):
            sp = [display_name(s) for s, r in zip(sub["species_id"], sub["role"]) if role_at(r, t) == role]
            if sp:
                parts.append(f"{role}: {', '.join(sp)}")
        w(f"- {t}: " + "; ".join(parts))
    w(f"- {len(roles)} genomes, {int((roles['centromere'] == 'holocentric').sum())} holocentric; assembled in this "
      f"thesis: {', '.join(display_name(s) for s in sorted(own))}")
    w("- Dionaea's role differs by transition: mono sister at T6, outgroup at T7 (config/gene_scan.csv).")
    w("")

    w("## Figure 2, the label-swap test")
    w("The test: in every subset of the 7 transitions, swap which branch is called holocentric and which "
      "monocentric; with the real labelling that makes 2^7 = 128 labellings. Score each the same way. "
      "p = share of the 128 that score at least as high as the real one. A result needed p = 1/128 (the real "
      "labelling above all 127 swaps), fixed before the counts. Panel a is a schematic (one invented family).")
    w(f"- Recomputed with the scan's own functions (scan_tiers.labellings, scan_copies.labellings, "
      f"scan_sets.complex_scores): {sum(c.startswith('ok') for c in checks)} of {len(checks)} real scores and p equal "
      "main/tiers.tsv, copies/copy_tiers.tsv, copies_noT3T4/copy_tiers.tsv and sets/complex_tests.tsv")
    w("")
    w("Panels b-e (score = families with the change on >= 3 holocentric and <= 1 monocentric branches; for copy "
      "number, no change on the sister branch; e: transitions with a gene of a complex lost on the holocentric "
      "side, summed over the complexes):")
    w("")
    w("| panel | score | real | swaps median | swaps max | p | source |")
    w("|---|---|---|---|---|---|---|")
    for panel, key, name, srcf in (("b", "loss", "families lost", "main/tiers.tsv, candidates"),
                                   ("c", "gain", "copy-number gains", "copies/copy_tiers.tsv, candidates"),
                                   ("d", "decrease", "copy-number decreases", "copies/copy_tiers.tsv, candidates"),
                                   ("e", "complexes", "complex losses", "sets/complex_tests.tsv, p_raw")):
        v = scores[key]
        w(f"| {panel} | {name} | {int(v[0])} | {np.median(v[1:]):.0f} | {int(v[1:].max())} | {fmt_p(stored[key])} | "
          f"{srcf} |")
    w(f"- e: expected from each branch's own genome-wide loss rate {stored['complexes|expected']:.2f} (dashed line); "
      "the T3 shugoshin loss in the count was later rejected by the SGO gene tree "
      "(gene_trees/panel_tree_calls_BUB3_SGO.tsv).")
    w("")
    w("Rate-adjusted versions (in the figure's notes): a family counts only where its holocentric losses are unlikely "
      "at each branch's own genome-wide loss rate (p_family below the threshold):")
    w("")
    w("| test | families | threshold | labellings | real | swaps median | swaps max | p |")
    w("|---|---|---|---|---|---|---|---|")
    for key in sorted(k for k in scores if "|" in k):
        v = scores[key]
        parts = key.split("|")
        run = "" if len(parts) < 4 or parts[3] == "all7" else " (without T3 and T4; not on the figure)"
        w(f"| {parts[0]}{run} | {parts[1]} | p_family \u2264 {parts[2]} | {len(v)} | {int(v[0])} | "
          f"{np.median(v[1:]):.0f} | {int(v[1:].max())} | {fmt_p(stored[key])} |")
    w("- The lowest p of any test: copy decreases in families kept by all monocentrics, p = "
      f"{fmt_p(stored['decrease|conserved_in_mono|0.001|all7'])}; it rests on T3 and T4 "
      f"(p = {fmt_p(stored['decrease|conserved_in_mono|0.001|noT3T4'])} over the 32 labellings without them).")
    w("")
    w("Complexes one by one (sets/complex_tests.tsv; holocentric-side losses):")
    w("")
    w("| complex | genes | observed | expected | lost at | p (swaps) | p (rate-adjusted) |")
    w("|---|---|---|---|---|---|---|")
    for _, r in cx.iterrows():
        lost = r["holo_loss_in"] if pd.notna(r["holo_loss_in"]) else ""
        w(f"| {r['complex']} | {int(r['genes'])} | {int(r['transitions_with_holo_loss'])} | "
          f"{r['expected_from_rates']:.2f} | {lost} | {fmt_p(r['p_raw'])} | {fmt_p(r['p_rate_adjusted'])} |")
    w("")

    w(f"## Figure 3, the panel genes in the 21 genomes ({grid['unit'].nunique() - len(LEFT_OUT)} drawn; "
      f"left out of the figure: {', '.join(LEFT_OUT)}, whose cells are listed here)")
    w("- Columns: the declared species tree (config/gene_scan_species_tree.txt); rows: the panel's genes by complex.")
    w("- A cell is present if the calls of 18 Dec (sets/final_calls.tsv) say present; else fragment if the panel "
      "found only a remnant or the synteny check found a fragment in the gene's slot; else absent. N: a fragment or "
      "absence where the synteny check met a run of N or a sequence end in the slot. No cell is left open.")
    n_gap = int((grid["gap"] & (grid["state"] != "present")).sum())
    counts = grid["state"].value_counts().to_dict()
    w(f"- {len(grid)} cells: present {counts.get('present', 0)}, fragment {counts.get('fragment', 0)}, absent "
      f"{counts.get('absent', 0)}; with N {n_gap}")
    sh = grid[~grid["unit"].isin(LEFT_OUT)]
    sc = sh["state"].value_counts().to_dict()
    w(f"- On the figure ({', '.join(LEFT_OUT)} left out): {len(sh)} cells: present {sc.get('present', 0)}, fragment "
      f"{sc.get('fragment', 0)}, absent {sc.get('absent', 0)}; with N "
      f"{int((sh['gap'] & (sh['state'] != 'present')).sum())}")
    w("- Later checks applied over the calls of 18 Dec: KNL2 in the six Droseraceae from the profile search "
      "(profile/KNL2/verdict.tsv: no KNL2 locus in any of the six); SGO in both Luzula from its gene tree (loss "
      "rejected: present); SYN4 intact copies from the kleisin tree.")
    w("- Departure from the rule set before the results: the profile verdict calls KNL2 'not settled' in five "
      "Droseraceae (a gap or sequence end in a slot); the figure draws them absent with N (decision of 22 Dec). "
      "Only D. capensis is absent by the rule.")
    w("")
    w("Cells other than present:")
    w("")
    w("| genome | gene | complex | cell | N | set by |")
    w("|---|---|---|---|---|---|")
    for _, r in grid[grid["state"] != "present"].iterrows():
        w(f"| {display_name(r['species'])} | {r['unit']} | {r['complex']} | {r['state']} | "
          f"{'N' if r['gap'] else ''} | {r['set_by']} |")
    for _, r in grid[(grid["state"] == "present") & ~grid["set_by"].str.startswith("sets/final_calls")].iterrows():
        old = fc.loc[(r["species"], r["unit"]), "final"] if (r["species"], r["unit"]) in fc.index else ""
        w(f"- Set present by a later check: {display_name(r['species'])} {r['unit']} (was {old}): {r['set_by']}")
    for u in COUNTED:
        sub = grid[(grid["unit"] == u) & grid["copies"].notna()]
        w(f"- {u} intact copies: " + ", ".join(f"{display_name(s)} {int(c)}" for s, c in zip(sub["species"],
                                                                                          sub["copies"])))
    pub = grid[grid["published"] != ""]
    w(f"- Cells also scored by Neumann 2023 (Cuscuta) or Kuo 2025 (Melanthiaceae): {len(pub)}; the cell agrees on "
      f"present or not: {int((pub['agrees'] == 'yes').sum())}" + "".join(
          f"; not: {display_name(s)} {u} (published {p}, cell {st})"
          for s, u, p, st, m in zip(pub["species"], pub["unit"], pub["published"], pub["state"], pub["agrees"])
          if m != "yes"))
    nmatch = int(cc["verdict"].str.startswith("match").sum())
    w(f"- Method check (panel/controls_check.tsv): {nmatch} of {len(cc)} published calls reproduced by the panel; "
      "the others: " + "; ".join(f"{display_name(s)} {u} (published {e}, panel {c}; final call now "
                                 f"{fc.loc[(s, u), 'final'] if (s, u) in fc.index else 'n/a'})"
                                 for s, u, e, c, v in zip(cc["species"], cc["unit"], cc["expected"], cc["call"],
                                                          cc["verdict"]) if not str(v).startswith("match")))
    w("")

    w("## Figure 4, the Droseraceae")
    hits, srcs, kb = info["hits"], info["srcs"], info["knl2"]
    w("- KNL2 profile loci (profile/KNL2/loci.tsv, profile all): " + ", ".join(
        f"{display_name(s)} {int(hits.get(s, 0))}" for s in DROS7))
    w("- Verdicts (profile/KNL2/verdict.tsv): " + "; ".join(f"{display_name(r['species'])} {r['verdict']} "
                                                         f"({r['reason']})" for _, r in vd.iterrows()
                                                         if r["species"] in DROSERACEAE))
    w("- Nepenthes' KNL2: " + ", ".join(f"{c} {g}" for g, c in sorted(srcs.items(), key=lambda kv: kv[1])))
    w("")
    w("KNL2 tracks: every block syntenic to Nepenthes' alpha or beta KNL2 locus (synteny_knl2/slots.json), most "
      "kept neighbours first, at most three drawn; the gene's place in each is empty (N: a run of N or a sequence "
      "end there):")
    w("")
    w("| genome | place | block | neighbours found | N runs (bp) | sequence end | drawn |")
    w("|---|---|---|---|---|---|---|")
    for sp in DROSERACEAE:
        for cls in sorted({c for c in srcs.values()}):
            blks = kb.get((sp, cls), [])
            for j, s in enumerate(blks):
                w(f"| {display_name(sp)} | {cls} | {s['contig']}:{s['lo'] / 1e6:.2f}-{s['hi'] / 1e6:.2f} Mb | "
                  f"{s['n_anchors']}/{s['n_anchor_total']} | {s['gap_runs']} ({s['gap_bp']}) | "
                  f"{'yes' if 'sequence end' in s['flags'] else ''} | {'yes' if j < 3 else 'no'} |")
    w("")
    drawn, lh, med, pairs = info["drawn"], info["lhits"], info["med"], info["pairs"]
    w(f"SYN4 windows (riparian/: the gene scan's GENESPACE run): the {info['W']} genes either side of every copy in "
      "GENESPACE's gene order; genes of one GENESPACE orthogroup (combBed og, SYN4's own left out) joined between "
      f"windows of neighbouring rows that share >= {info['min_shared']} ({info['n_links']} lines). "
      "Copies: members of SYN4's clade in the kleisin tree "
      "(gene_trees/panel_SYN/labels.tsv, panel_tree_KLE.txt), split models joined, intact at >= 50% of the median "
      f"length ({med:,.0f} aa); fragments found only by alignment from synteny_syn4/slots.json.")
    w(f"- Two loci: locus 1 = the intact copies of the {SEED_ORIGIN} holocentrics "
      f"({', '.join(display_name(s) for s in info['seed_species'])}), locus 2 = their fragments; every other copy "
      "goes to the locus whose members share more anchors of GENESPACE blocks with it (blocks between all pairs of "
      "the seven genomes); 0 = no block joins it to either.")
    w("")
    w("| genome | copy | place | length (aa) | intact | locus | anchors to locus 1 | anchors to locus 2 | window "
      "drawn reversed |")
    w("|---|---|---|---|---|---|---|---|---|")
    for i, r in drawn.iterrows():
        ln = "" if pd.isna(r["length"]) else f"{int(r['length'])}"
        w(f"| {display_name(r['species'])} | {r['gene']} | {r['chr']}:{r['start'] / 1e6:.2f}-{r['end'] / 1e6:.2f} Mb "
          f"| {ln} | {'yes' if r['intact'] else 'no'} | {int(r['locus'])} | {int(lh.loc[i, 'hits_1'])} | "
          f"{int(lh.loc[i, 'hits_2'])} | {'yes' if r['window_flipped'] else ''} |")
    nd = info["loci"][~info["loci"]["in_gs"]]
    for _, r in nd.iterrows():
        w(f"- Not drawn: {display_name(r['species'])} {r['gene']} ({int(r['length'])} aa, intact): its sequence is not "
          "in GENESPACE, which holds Nepenthes' dominant subgenome only (the dagger on the count).")
    w("- Intact copies (the count column): " + ", ".join(f"{display_name(s)} {info['syn4'][s][0]}" for s in DROS7))
    w("")
    w("Orthogroups shared by the windows of neighbouring rows (SYN4's own left out; joined on the figure at >= "
      f"{info['min_shared']}):")
    w("")
    w("| upper row | copy | lower row | copy | shared orthogroups | same locus |")
    w("|---|---|---|---|---|---|")
    for _, pr in pairs.sort_values("shared", ascending=False).iterrows():
        a, b = drawn.loc[pr["up"]], drawn.loc[pr["dn"]]
        w(f"| {display_name(a['species'])} | {a['gene']} ({a['chr']}) | {display_name(b['species'])} | "
          f"{b['gene']} ({b['chr']}) | {int(pr['shared'])} | {'yes' if a['locus'] == b['locus'] != 0 else ''} |")
    w("")
    lm = info["lmat"]
    tags = [f"{display_name(r['species']).replace('Drosera ', 'D. ')} {r['chr'].split('_')[0]} "
            f"{'' if r['intact'] else '(frag) '}L{int(r['locus'])}" for _, r in drawn.iterrows()]
    w("Anchors of GENESPACE blocks joining two SYN4 loci, all pairs of the seven genomes (row genome as genome1):")
    w("")
    w("| | " + " | ".join(tags) + " |")
    w("|" + "---|" * (len(tags) + 1))
    for t, i in zip(tags, drawn.index):
        w(f"| {t} | " + " | ".join(str(int(lm.loc[i, j])) for j in drawn.index) + " |")
    with open(out_md, "w") as fh:
        fh.write("\n".join(L) + "\n")
    return out_md


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--repo", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--figs", default="1,2,3,4")
    ap.add_argument("--commit", default="")
    ap.add_argument("--code", help="the repository whose scan scripts Figure 2 imports (default: --repo)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    style()
    figs = {x.strip() for x in a.figs.split(",")}
    made = {}
    if "1" in figs:
        f = fig1(a.repo, os.path.join(a.out, "fig1_design.png"), a.commit)
        plt.close(f)
        print(f"written: {os.path.join(a.out, 'fig1_design.png')}")
    if "2" in figs:
        scratch = os.path.join(a.out, "fig2_work")
        os.makedirs(scratch, exist_ok=True)
        f, sw = fig2(a.repo, a.code or a.repo, os.path.join(a.out, "fig2_no_signature.png"), scratch, a.commit)
        plt.close(f)
        scores = sw[0]
        pd.DataFrame([dict(test=k, labelling=i, value=int(v)) for k, arr in scores.items()
                      for i, v in enumerate(arr)]).to_csv(os.path.join(a.out, "fig2_swap_scores.tsv"), sep="\t",
                                                          index=False)
        print("\n".join("  " + c for c in sw[2]))
        print(f"written: {os.path.join(a.out, 'fig2_no_signature.png')}, fig2_swap_scores.tsv")
        made["2"] = sw
    if "3" in figs:
        f, grid = fig3(a.repo, os.path.join(a.out, "fig3_lineages.png"), a.commit)
        plt.close(f)
        grid.to_csv(os.path.join(a.out, "fig3_cells.tsv"), sep="\t", index=False)
        print(f"written: {os.path.join(a.out, 'fig3_lineages.png')}, fig3_cells.tsv")
        made["3"] = grid
    if "4" in figs:
        f, info = fig4(a.repo, os.path.join(a.out, "fig4_droseraceae.png"), a.commit)
        plt.close(f)
        info["drawn"].drop(columns=["how"]).to_csv(os.path.join(a.out, "fig4_syn4_loci.tsv"), sep="\t", index=False)
        print(f"written: {os.path.join(a.out, 'fig4_droseraceae.png')}, fig4_syn4_loci.tsv")
        made["4"] = info
    if {"2", "3", "4"} <= set(made):
        md = write_facts(a.repo, os.path.join(a.out, "tac_facts.md"), made["2"], made["3"], made["4"], a.commit)
        print(f"written: {md}")


if __name__ == "__main__":
    main()
