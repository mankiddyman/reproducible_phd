#!/usr/bin/env python3
"""tac_figures.py -- the gene-scan figures of the January 2027 TAC report, drawn from the scan's own result tables.

Plan "Four TAC report figures: design, null result, lineage grid, Droseraceae" (approved 2026-12-21), redrawn on
2026-12-22 after review; Figures 2 and 3 again on 2027-01-01, with Figures S and T. Draws only: every number on a figure is
read from a result table of the plan "Branch-level loss scan over seven origins, verified on genomes" or recomputed
with that scan's own functions (scan_tiers.py, scan_copies.py, scan_sets.py), whose scores and p-values are checked
against the tables before anything is drawn.

  Figure 1  fig1_design.png        seven origins of holocentricity (T2-T8) on the declared tree of the 21 genomes
  Figure 2  fig2_no_signature.png  a: five genome-wide tests, the score with the real labels among those with swapped
                                   labels (one dot each), on the counts that the text gives; b: a family that
                                   counts as 'fewer copies' at T3 and T4 because both are compared with Juncus and
                                   rice; c: per origin, the centromere genes missing on either side
  Figure 3  fig3_lineages.png      47 centromere genes in the 21 genomes beside the declared tree, by complex: the
                                   genes of the text as large coloured dots (CENH3, KNL2, the checkpoint, Survivin-
                                   like, SYN4), the others as ticks; every loss as a coloured tick on its branch
  Figure S  figS_profile_check.png a: what became of the genes that the protein search did not find; b: the search
                                   against the published calls; c: shortened C. epithymum genes against the
                                   published proteins; d: the missing genes in published protein sets
  Figure 4  fig4_droseraceae.png   a: KNL2, profile hits and the blocks syntenic to Nepenthes' two KNL2 places, their
                                   kept neighbours and KNL2's empty place (N where a gap); b: SYN4, the 20 genes
                                   either side of every copy, joined by GENESPACE orthogroup, its two loci coloured
  Figure T  figT_syn4_tree.png     a: the dodder part of SYN4's gene tree beside a drawing of what a lost copy would
                                   look like; b: the whole SYN4 tree, with the two loci of Figure 4b

One rule, panel_calls(), says for every gene and genome whether it is present, missing or unclear; Figures 2c, 3 and S
use it.

Inputs, relative to --repo (the repository, or an unpacked bundle with the same layout), A = results/comparative/
gene_scan/analysis:
  Figure 1  config/gene_scan_species_tree.txt, config/gene_scan.csv, config/species.csv
  Figure 2  config/gene_scan_analysis.yaml; A/main/genes.tsv, transitions.tsv, tiers.tsv; A/copies*/copy_tiers.tsv;
            A/sets/final_calls.tsv, complex_tests.tsv; A/panel/calls.tsv; the calls as Figure 3. The scores of all 128
            labellings are recomputed by importing scan_tiers.py and scan_sets.py and running scan_copies.py (its own
            outputs go to <out>/fig2_work). The script stops if a real score or p differs from the stored tables.
  Figure 3  A/sets/final_calls.tsv (the protein search and the synteny of every absent or broken gene, 18 Dec);
            A/panel/calls.tsv, gate.tsv; A/profile/KNL2/loci.tsv, verdict.tsv, species.txt; A/gene_trees/
            panel_tree_calls_BUB3_SGO.tsv (SGO in Luzula); A/gene_trees/panel_SYN/labels.tsv, panel_SYN.treefile,
            panel_tree_KLE.txt and A/panel/members.tsv (SYN4 copies); config/gene_scan_panel_controls.csv (the
            papers' calls) and gene_scan_protein_evidence.csv (KNL1 shown by antibody, Oliveira 2024)
  Figure S  as Figure 3, with A/panel/controls_check.tsv, config/gene_scan_published_lengths.csv and
            config/gene_scan_outside_check.csv, gene_scan_outside_present.csv (UniProt protein sets, 1 January 2027)
  Figure 4  A/profile/KNL2/loci.tsv; A/synteny_knl2/slots.json; A/synteny_syn4/slots.json; A/riparian/genes.tsv.gz,
            blocks.tsv, syn4_genes.tsv (written by tac_riparian_data.py from the gene scan's GENESPACE run);
            SYN4 copies as Figure 3
  Figure T  A/gene_trees/panel_SYN/ (labels.tsv, panel_SYN.treefile), A/panel/loci.tsv and members.tsv; the loci as
            Figure 4
  Each figure names its files at its foot; tac_facts.md lists every number on the figures with its file.

Colours: holocentric purple, monocentric grey. Figure 3: KNL2 crimson, the checkpoint yellow, SYN4 blue. Figure 4:
SYN4's two loci blue and red. Green and orange are kept for the A/B subgenomes of the phasing chapter.

usage: python3 tac_figures.py --repo DIR --out DIR [--figs 1,2,3,4,S,T] [--commit TEXT] [--code DIR]
  --code  the repository whose scan scripts Figure 2 imports (default --repo)
Writes fig1_design.png, fig2_no_signature.png (+ fig2_swap_scores.tsv), fig3_lineages.png (+ fig3_cells.tsv),
figS_profile_check.png, fig4_droseraceae.png (+ fig4_syn4_loci.tsv), figT_syn4_tree.png and, with figures 2-4 and S,
tac_facts.md. numpy, pandas, matplotlib, pyyaml.
"""
import argparse
import json
import os
import re
import textwrap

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


# ---------------------------------------------------------------- the calls: one rule for Figures 2c, 3 and S
COMPLEX_ORDER = ["CENH3 loading", "CCAN", "KMN", "SAC", "CPC", "shugoshin", "cohesin", "condensin", "spindle"]
COMPLEX_IN_TEXT = {"SAC": "checkpoint", "CPC": "passenger complex"}     # the same, in Figure 2's note
LEFT_OUT = ("TPXL6-short",)     # tested, but left out of Figure 3 (22 Dec); the facts sheet keeps its cells
DROSERACEAE = ("Dionaea_muscipula", "Drosera_regia", "Drosera_capensis", "Drosera_binata", "Drosera_paradoxa",
               "Drosera_scorpioides")
AN = "results/comparative/gene_scan/analysis"
FORM = {"intact": "whole", "truncated": "shortened", "chimeric N-terminus": "new start"}


def panel_calls(repo):
    """Every genome x panel gene -> present, missing or unclear.
      present   the protein search found it, or its place between its neighbours holds it, or a gene tree, a published
                protein or an antibody signal shows it. form: whole; shortened (50-90% of the relatives' protein); new
                start (the N-terminus comes from another gene)
      missing   no copy, or only a dead fragment, and a second, independent method agrees: its place between its
                neighbours is empty and free of gaps, or the paper on that species reports the loss, or (KNL2) the
                family profile hits no sequence of the genome
      unclear   the rest: nothing found but an assembly gap at its place, or the gene is there with a frameshift or a
                stop codon in it (3 of 117 published proteins look so in their own species' assembly: no sign of loss)
    A published protein counts only if the paper tested the same gene: config/gene_scan_panel_controls.csv says 'not
    tested' where it did not (MPS1: the papers' protein is MULTIPOLAR SPINDLE 1, AT5G57880, the panel's the checkpoint
    kinase AT1G77720). The rule was made on 1 January 2027, after the results were known; it replaces the calls of 18
    December (sets/final_calls.tsv: lost, unknown, present).
    gap: an assembly gap or a sequence end at the gene's place. copies: intact CENH3 copies (search) and SYN4 copies
    (kleisin tree). -> (DataFrame species, unit, complex, state, form, gap, copies, step, why; syn4; median length)"""
    def p(*x):
        return os.path.join(repo, AN, *x)

    def cite(text):
        return " ".join(str(text).split()[:2])

    fc = pd.read_csv(p("sets", "final_calls.tsv"), sep="\t").fillna("")
    pc = pd.read_csv(p("panel", "calls.tsv"), sep="\t").fillna("").set_index(["species", "unit"])
    tc = pd.read_csv(p("gene_trees", "panel_tree_calls_BUB3_SGO.tsv"), sep="\t")
    lo = pd.read_csv(p("profile", "KNL2", "loci.tsv"), sep="\t")
    vd = pd.read_csv(p("profile", "KNL2", "verdict.tsv"), sep="\t").set_index("species")
    searched = {x.strip() for x in open(p("profile", "KNL2", "species.txt")) if x.strip()}
    pub = pd.read_csv(os.path.join(repo, "config", "gene_scan_panel_controls.csv")).fillna("")
    ev = pd.read_csv(os.path.join(repo, "config", "gene_scan_protein_evidence.csv"))
    hits = set(lo.loc[lo["profile"] == "all", "species"])
    rejected = {(s, r["gene"]) for _, r in tc[tc["verdict"] == "loss rejected"].iterrows()
                for s in str(r["holo_species"]).split(",")}
    published = {(r["species"], r["unit"]): (r["expected"], cite(r["source"])) for _, r in pub.iterrows()
                 if r["expected"] != "not tested"}
    untested = {(r["species"], r["unit"]) for _, r in pub.iterrows() if r["expected"] == "not tested"}
    seen = {(r["species_id"], r["unit"]): (r["evidence"], cite(r["source"])) for _, r in ev.iterrows()
            if r["state"] == "present"}
    syn4, med = syn4_copies(repo)
    rows = []
    for _, r in fc.iterrows():
        k, call, syn = (r["species"], r["unit"]), r["panel_call"], r["synteny"]
        gap = syn == "gap or sequence end"
        note = pc.loc[k, "note"]
        form = FORM.get(call, "")
        pb = published.get(k)
        pub_id = " ".join(str(r["published"]).split(",")[0].split()[:5])
        if k in rejected:
            st, step, why = "present", "gene tree", "its gene tree rejects the loss"
        elif k[1] == "KNL2" and k[0] in searched and k[0] not in hits:
            gap = vd.loc[k[0], "synteny"] == "gap or sequence end" if k[0] in DROSERACEAE else gap
            st, step, why = "missing", "profile", ("no locus in the search, and the KNL2 profile hits no sequence of "
                                                   "the genome" + (f"; {pb[1]}: {pb[0]}" if pb else ""))
        elif call in FORM:
            st, step, why = "present", "protein search", call + (f" ({note})" if call != "intact" else "")
        elif syn == "gene in its slot":
            st, step, why = "present", "synteny", "found between its neighbours"
        elif r["final"] == "present" and k not in untested:
            st, step, why = "present", "published", f"the published protein lies whole in our assembly ({pub_id})"
        elif k in seen:
            st, step, why = "present", "published", f"{seen[k][0]} ({seen[k][1]}); in our assembly {note or call}"
        elif pb and pb[0] not in ("absent", "remnant"):
            st, step, why = "present", "published", f"{pb[1]}: {pb[0]}; our assembly has a gap there ({note or call})"
            form = FORM.get(pb[0], "")
        elif pb:
            st, step, why = "missing", "published", f"{pb[1]}: {pb[0]}; ours: {syn}" + (f" ({note})" if note else "")
        elif call == "absent" and syn == "slot empty":
            st, step, why = "missing", "synteny", "nothing found, and its place is empty and free of gaps"
        else:
            st, step, why = "unclear", "", (note or "nothing found") + (f"; {syn}" if syn else "")
        rows.append(dict(species=k[0], unit=k[1], complex=r["complex"], state=st,
                         form=(form or "whole") if st == "present" else "", gap=bool(gap and st != "present"),
                         copies=None, step=step, why=why, called_18dec=r["final"]))
    g = pd.DataFrame(rows).set_index(["species", "unit"])
    if g.index.duplicated().any():
        raise SystemExit("final_calls.tsv has a genome x gene twice")
    for s in g.index.get_level_values(0).unique():
        if g.loc[(s, "CENH3"), "state"] == "present":
            # copies in the scan's input; a gene found only in its synteny slot (unannotated) is one copy
            g.loc[(s, "CENH3"), "copies"] = max(int(pc.loc[(s, "CENH3"), "copies_input"] or 0), 1)
        g.loc[(s, "SYN4"), "copies"] = syn4[s][0]
    missing = set(g["complex"]) - set(COMPLEX_ORDER)
    if missing:
        raise SystemExit(f"complexes without a place in COMPLEX_ORDER: {sorted(missing)}")
    return g.reset_index(), syn4, med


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


# ---------------------------------------------------------------- Figure 2
SCRIPTS = os.path.join("workflow", "scripts", "comparative")
DOT = "#a9a9a9"         # one label swap
BAND = "#f3ebf6"        # holocentric rows (Figures 3 and 4)
ZONE = "#efe4f3"        # beyond every swap: where a signal would lie
BOTH = "#dcdcdc"        # a gene missing on both sides of an origin
FIG2_ROWS = [   # key in the scores, label, rule, axis ticks, height in inches, indented
    ("loss", "Gene families lost", "on \u2265 3 holocentric and\n\u2264 1 monocentric branches", (0, 100, 200), 0.66,
     False),
    ("gain", "Families with more copies", "\u2265 2\u00d7 on \u2265 3 holocentric,\nno monocentric branch",
     (0, 20, 40, 60), 0.55, False),
    ("decrease", "Families with fewer copies", "\u2264 \u00bd on \u2265 3 holocentric,\nno monocentric branch",
     (0, 10, 20, 30, 40), 0.68, False),
    ("decrease_noT3T4", "the same without T3 and T4", "five origins, 31 swaps", (0, 2, 4, 6, 8), 0.55, True),
    ("complexes_final", "Centromere complexes hit", "a gene lost on the holocentric\nside of an origin (see c)",
     (0, 2, 4, 6), 0.55, False),
]
FIG2_FAMILY = "OG0007949"       # panel b's example: fewer copies at T3 and at T4
FIG2_TIPS = {   # panel b's rows, top to bottom -> their genomes (the same copy number in both, else the script stops)
    "Chionographis": ("Chionographis_japonica",), "Chamaelirium": ("Chamaelirium_luteum",), "rice": ("Oryza_sativa",),
    "Juncus": ("Juncus_effusus",), "Luzula": ("Luzula_sylvatica", "Luzula_pallescens"),
    "Carex, Rhynchospora": ("Carex_sylvatica", "Rhynchospora_breviuscula")}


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


def short_names(units):
    """BMF1, BMF2, BMF3, MAD2 -> BMF1\u20133, MAD2"""
    out, i = [], 0
    while i < len(units):
        m = re.match(r"^([A-Z]+)(\d+)$", units[i])
        j = i
        while m and j + 1 < len(units):
            q = re.match(r"^([A-Z]+)(\d+)$", units[j + 1])
            if not q or q.group(1) != m.group(1) or int(q.group(2)) != int(m.group(2)) + (j + 1 - i):
                break
            j += 1
        out.append(f"{units[i]}\u2013{units[j][len(m.group(1)):]}" if j - i >= 2 else units[i])
        i = j + 1 if j - i >= 2 else i + 1
    return ", ".join(out)


def one_sided_losses(calls, cx_units, T, H, S, leave_out=()):
    """Panel c: per origin and side, the centromere genes with no copy in any genome of that side.
      hit      the other side has the gene, and it is missing in every genome of this side; one entry per complex
      unclear  the other side has the gene; here at least one genome is unclear (an assembly gap, or a broken reading
               frame): not counted
      both     no genome of either side has it: no difference between the sides
    -> dict(origins, holo {t: [(genes, kind, complex)]}, mono {...})"""
    kinds = ("hit", "unclear", "both")
    out = dict(origins=list(T), holo={}, mono={})
    for i, t in enumerate(T):
        got = {"holo": [], "mono": []}
        for cx, units in cx_units.items():
            bag = {(s, k): [] for s in ("holo", "mono") for k in kinds}
            for u in units:
                if u in leave_out:
                    continue
                h = [calls[(x, u)] for x in sorted(H[i])]
                m = [calls[(x, u)] for x in sorted(S[i])]
                mh, mm = "present" not in h, "present" not in m
                if mh and mm:
                    bag[("holo", "both")].append(u)
                    bag[("mono", "both")].append(u)
                elif mh:
                    bag[("holo", "hit" if all(x == "lost" for x in h) else "unclear")].append(u)
                elif mm:
                    bag[("mono", "hit" if all(x == "lost" for x in m) else "unclear")].append(u)
            for (side, kind), us in bag.items():
                if us:
                    got[side].append((short_names(us), kind, cx))
        for side in got:
            out[side][t] = sorted(got[side], key=lambda q: kinds.index(q[1]))
    return out


def wrong_calls(calls, cx_units, T, H, S, all_lost, leave_out=()):
    """How far wrong calls could move the complexes test.
      single    lowest and highest p after changing any one call to present or to lost
      unclear   (real, expected, p) with every unclear call counted as lost
      needed    {origin: fewest calls to change until more complexes are hit on its holocentric than on its monocentric
                side}. The real labels beat every swap only if that holds at all origins, since swapping one origin
                alone trades its two counts
      at_least  the sum of these, origins that share genomes counted once (their largest number)"""
    import itertools
    import numpy as np
    n = len(T)
    swaps = np.array([[(lab >> i) & 1 for i in range(n)] for lab in range(2 ** n)], dtype=bool)

    def event(c, u, i):
        h, m = (all_lost([c[(x, u)] for x in sorted(side[i])]) for side in (H, S))
        return "holo" if h is True and m is False else "mono" if m is True and h is False else ""

    def hits(c, i):
        ev = [{event(c, u, i) for u in us} for us in cx_units.values()]
        return sum("holo" in e for e in ev), sum("mono" in e for e in ev)

    def test(ab):
        a, b = np.array(ab).T
        k = np.where(swaps, b, a).sum(1)
        return int(k[0]), float(np.median(k[1:])), float((k >= k[0]).mean())

    both = [set(H[i]) | set(S[i]) for i in range(n)]
    now = [hits(calls, i) for i in range(n)]
    single = []
    for (sp, u), v in calls.items():
        for new in ("present", "lost"):
            if new != v and u not in leave_out:
                c = {**calls, (sp, u): new}
                single.append(test([hits(c, i) if sp in both[i] else now[i] for i in range(n)])[2])
    lost = {k: "lost" if v == "unknown" and k[1] not in leave_out else v for k, v in calls.items()}
    needed = {}
    for i, t in enumerate(T):
        cost = {0: 0}       # complexes hit on the holocentric side minus the monocentric side -> fewest changes
        for us in cx_units.values():
            state = {(False, False): 0}
            for u in us:
                cells, by = [(x, u) for x in sorted(both[i])], {}
                for new in itertools.product(("present", "lost", "unknown"), repeat=len(cells)):
                    e = event(dict(zip(cells, new)), u, i)
                    by[e] = min(by.get(e, 999), sum(calls[k] != x for k, x in zip(cells, new)))
                nxt = {}
                for (h, m), x in state.items():
                    for e, y in by.items():
                        k = (h or e == "holo", m or e == "mono")
                        nxt[k] = min(nxt.get(k, 999), x + y)
                state = nxt
            nxt = {}
            for diff, x in cost.items():
                for (h, m), y in state.items():
                    nxt[diff + h - m] = min(nxt.get(diff + h - m, 999), x + y)
            cost = nxt
        needed[t] = min(x for diff, x in cost.items() if diff >= 1)
    groups = []         # origins that share genomes
    for i in range(n):
        joined = [g for g in groups if any(both[i] & both[j] for j in g)]
        groups = [g for g in groups if g not in joined] + [sum(joined, []) + [i]]
    return dict(single=(min(single), max(single), len(single)), now=test(now), unclear=test([hits(lost, i) for i in range(n)]),
                needed=needed, at_least=sum(max(needed[T[j]] for j in g) for g in groups))


def candidate_families(d, kmin, mmax, groups):
    """The families behind a 'candidates' count of scan_copies.labellings with the real labels: the event on >= kmin
    holo and <= mmax sister branches, transitions with the same sister counting it once -> [(family, origins)]"""
    T, hs, ms = d["T"], d["HL"], d["ML"].copy()
    keep = list(range(len(T)))
    for grp in groups:
        if len(grp) > 1:
            ms[:, grp[0]] = ms[:, grp].any(1)
            keep = [i for i in keep if i not in grp[1:]]
    sel = d["INF"].any(1) & (hs.sum(1) >= kmin) & (ms[:, keep].sum(1) <= mmax)
    fam = list(d["genes"]["family"])
    return [(fam[i], tuple(t for t, x in zip(T, hs[i]) if x)) for i in sel.nonzero()[0]]


def shared_comparison(genes, families):
    """T3 and T4 are both compared with Juncus and rice. For each of the families that count at both: is the copy
    number of Chionographis and Chamaelirium, which branched off before rice, nearer to that of the holocentrics of T3
    and T4 (then the simplest reading is an extra copy in Juncus and rice) or to that of Juncus and rice? From gene
    counts, no gene trees -> dict(holo, compared, even, absent: number of families)"""
    g = genes.set_index("family")
    n = dict(holo=0, compared=0, even=0, absent=0)
    for f in families:
        def mean(tips, row=g.loc[f]):
            sp = [s for t in tips for s in FIG2_TIPS[t]]
            return sum(float(row["n_" + s]) for s in sp) / len(sp)
        m = mean(("Chionographis", "Chamaelirium"))
        a, b = abs(m - mean(("Luzula", "Carex, Rhynchospora"))), abs(m - mean(("rice", "Juncus")))
        n["absent" if m == 0 else "holo" if a < b else "compared" if b < a else "even"] += 1
    return n


def swap_values(repo, code, scratch):
    """Every labelling's score (labelling 0 = the real labels, the last = all origins swapped), recomputed with the
    scan's own functions from the stored inputs; every real score and p is checked against the stored tables and the
    script stops if one differs.
      loss                          families lost on >= 3 holo and <= 1 mono branches (scan_tiers.labellings, C)
      gain, decrease, either        families whose copy number changed so on >= 3 holo and no sister branch
                                    (scan_copies.labellings, C); *_noT3T4: the five other origins, 32 labellings
      complexes                     complex x origin pairs with a gene lost on the holo side (scan_sets.
                                    complex_scores, K), from the calls as stored
      complexes_final               the same from panel_calls(), the calls of Figure 3: Figure 2
      loss|set|alpha, <dir>|set|alpha|run   the rate-adjusted genome-wide counts (G), runs all7 and noT3T4
    stored holds the p of each, and
      decrease|families             the origins of each family behind decrease|conserved_in_mono|0.001|all7
      fewer|families, fewer|shared  (family, origins) behind `decrease`, and shared_comparison() of those at T3 and T4
      family, losses                panel b's example and panel c
    -> (scores: dict key -> array of 128 or 32; stored; checks: list of str)"""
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

    def keep_score(key, vals):
        scores[key] = np.asarray(vals).astype(int)
        stored[key] = st.p_at_least(scores[key], scores[key][0])

    def check(key, name, vals, observed, p_ref):
        keep_score(key, vals)
        p = stored[key]
        ok = int(observed) == int(vals[0]) and abs(float(p_ref) - p) < 1e-9
        checks.append(f"{'ok' if ok else 'DIFFERS'}  {name}: real {int(vals[0])}, p {p:.4f} "
                      f"(stored {int(observed)}, {float(p_ref):.4f}), {len(vals)} labellings")
        if not ok:
            raise SystemExit("Figure 2: a recomputed score differs from the stored table:\n" + checks[-1])

    d = st.load_run(out, "main")
    _O, _E, C, G, _N, _ = st.labellings(d, max_abs, kmin, mmax, alphas)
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
        captured.append((args, r))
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
            for (dname, _w, _t), (args_, res) in zip(sc.DIRECTIONS, captured):
                Cc, Gc = res[2], res[3]
                if tag == "all7" and dname == "decrease":
                    stored["decrease|families"] = decrease_families(st, *args_, alpha=alphas[0])
                    cd, _a, ck, cm, _al, groups = args_
                    stored["fewer|families"] = candidate_families(cd, ck, cm, groups)
                    stored["fewer|shared"] = shared_comparison(
                        cd["genes"], [f for f, o in stored["fewer|families"] if "T3" in o and "T4" in o])
                    row = cd["genes"].set_index("family").loc[FIG2_FAMILY]
                    n = {tip: {int(row["n_" + s]) for s in sp} for tip, sp in FIG2_TIPS.items()}
                    at = dict(stored["fewer|families"]).get(FIG2_FAMILY, ())
                    if any(len(v) != 1 for v in n.values()) or not {"T3", "T4"} <= set(at):
                        raise SystemExit(f"Figure 2b: {FIG2_FAMILY} does not count at T3 and T4, or its copies differ "
                                         f"within a row: {n}, {at}")
                    stored["family"] = dict(name=FIG2_FAMILY, copies={k: min(v) for k, v in n.items()}, origins=at)
                ref = ct[(ct["direction"] == dname) & (ct["set"] == "all") & (ct["test"] == "candidates")].iloc[0]
                check(dname + ("" if tag == "all7" else f"_{tag}"), f"copy {dname}, candidates, all families, {tag}",
                      Cc[:, 0], ref["observed"], ref["p_swaps"])
                for s, sname in enumerate(("all", "conserved_in_mono")):
                    sel = ct[(ct["direction"] == dname) & (ct["set"] == sname) & (ct["test"] == "genome_wide")]
                    for j, a in enumerate(alphas):
                        check(f"{dname}|{sname}|{a:g}|{tag}", f"copy {dname}, {sname}, p_family <= {a:g}, {tag}",
                              Gc[:, s, j], sel.iloc[j]["observed"], sel.iloc[j]["p_swaps"])
    finally:
        sc.labellings = orig
    for key, found in ((f"decrease|conserved_in_mono|{alphas[0]:g}|all7", stored["decrease|families"]),
                       ("decrease", stored["fewer|families"])):
        if len(found) != int(scores[key][0]):
            raise SystemExit(f"Figure 2: the families found for {key} do not add up to its count {int(scores[key][0])}")

    ss = scan_module(code, "scan_sets")
    fin = pd.read_csv(os.path.join(out, "sets", "final_calls.tsv"), sep="\t")
    panel = pd.read_csv(os.path.join(out, "panel", "calls.tsv"), sep="\t").to_dict("records")
    T = d["T"]
    n, L = len(T), 2 ** len(T)
    rates = []
    for lab in range(L):
        swap = np.array([(lab >> i) & 1 for i in range(n)], dtype=bool)
        rates.append(ss.branch_rates((d["HL"] & ~swap) | (d["ML"] & swap), d["INF"]))
    cx_units = collections.OrderedDict()
    for r in panel:
        if isinstance(r.get("complex"), str) and r["complex"]:
            cx_units.setdefault(r["complex"], [])
            if r["unit"] not in cx_units[r["complex"]]:
                cx_units[r["complex"]].append(r["unit"])

    def complex_run(calls_):
        uev = ss.unit_events([dict(species=a, unit=b, final=c) for (a, b), c in calls_.items()], T, d["H"], d["S"])
        return ss.complex_scores(cx_units, uev, T, rates, L)

    names, _h, _m, _k, K, EX, PS, PA = complex_run({(r["species"], r["unit"]): r["final"] for _, r in fin.iterrows()})
    cxt = pd.read_csv(os.path.join(out, "sets", "complex_tests.tsv"), sep="\t")
    allc = cxt[cxt["complex"] == "all complexes"].iloc[0]
    check("complexes", "complexes hit on the holo side, as stored", K.sum(1), allc["transitions_with_holo_loss"],
          allc["p_raw"])
    pa = float((PA <= PA[0] + 1e-12).mean())
    if abs(pa - float(allc["p_rate_adjusted"])) > 1e-9:
        raise SystemExit(f"Figure 2: complexes, rate-adjusted p {pa} differs from the stored {allc['p_rate_adjusted']}")
    checks.append(f"ok  complexes, rate-adjusted: p {pa:.4f} (stored {float(allc['p_rate_adjusted']):.4f})")
    stored["complexes|expected"] = float(EX[0].sum())

    word = {"present": "present", "missing": "lost", "unclear": "unknown"}      # in scan_sets.py's words
    calls = {(r["species"], r["unit"]): word[r["state"]] for _, r in panel_calls(repo)[0].iterrows()}
    keep_score("complexes_final", complex_run(calls)[4].sum(1))
    losses = one_sided_losses(calls, cx_units, T, d["H"], d["S"], LEFT_OUT)
    hits = [sum(k == "hit" for t in T for _g, k, _c in losses[side][t]) for side in ("holo", "mono")]
    want = [int(scores["complexes_final"][0]), int(scores["complexes_final"][-1])]
    if hits != want:
        raise SystemExit(f"Figure 2c: {hits} hits drawn (holocentric, monocentric side), the test counts {want}")
    stored["losses"] = losses
    stored["wrong"] = wrong_calls(calls, cx_units, T, d["H"], d["S"], ss.all_lost, LEFT_OUT)
    if (stored["wrong"]["now"][0], stored["wrong"]["now"][2]) != (want[0], stored["complexes_final"]):
        raise SystemExit(f"wrong_calls() scores {stored['wrong']['now']}, the test {want[0]}, {stored['complexes_final']}")
    checks.append(f"ok  panel c: {hits[0]} and {hits[1]} hits drawn, as the complexes test counts them for the real "
                  "and the all-swapped labels")
    return scores, stored, checks


def fmt_p(p):
    """p as printed on the figures: two decimals from 0.1 up, else two significant digits (rounded half up)."""
    from decimal import ROUND_HALF_UP, Decimal
    if p >= 0.1:
        return str(Decimal(repr(p)).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))
    q = Decimal(repr(p))
    return str(q.quantize(Decimal(1).scaleb(q.adjusted() - 1), rounding=ROUND_HALF_UP))


def decrease_families(st, d, max_abs, kmin, mmax, alphas, groups, alpha=0.001):
    """The families that 'copy decreases, rate-adjusted, conserved families' counts in the real labelling, found as
    scan_copies.labellings finds them (branch rates within the conserved set; transitions that share a sister count
    that sister branch once), with the origins where each decreased. -> list of tuples of origin names"""
    import numpy as np
    T, n = d["T"], len(d["T"])
    hs, ms = d["HL"].copy(), d["ML"].copy()
    keep = list(range(n))
    for grp in groups:
        if len(grp) > 1:
            ms[:, grp[0]] = ms[:, grp].any(1)
            keep = [i for i in keep if i not in grp[1:]]
    ms = ms[:, keep]
    holo_sp = set().union(*d["H"])
    mono_idx = [j for j, sp in enumerate(d["species"]) if sp not in holo_sp]
    m = d["INF"].any(1) & (d["PRES"][:, mono_idx].sum(1) >= len(mono_idx) - max_abs)
    inf_m = d["INF"][m]
    p = (hs[m] & inf_m).sum(0) / np.maximum(inf_m.sum(0), 1)
    tail = st.tail_probs(p, inf_m)
    kh, km = hs[m].sum(1), ms[m].sum(1)
    pf = np.where(kh > 0, tail[np.arange(m.sum()), np.minimum(kh, tail.shape[1] - 1)], 1.0)
    sel = (pf <= alpha) & (km <= mmax)
    return [tuple(t for t, x in zip(T, row) if x) for row in hs[m][sel]]


def rank_of(v, i):
    """How many labellings score at least as high as labelling i, itself included: 1 = above all; p = rank / n."""
    import numpy as np
    v = np.asarray(v)
    return int((v >= v[i]).sum())


def stack(vals, to_x, step, unit_in):
    """Dot positions (value, x, row): columns `step` wide; where one count is wider than two columns, a block centred
    on it."""
    import numpy as np
    out = []
    vals = np.sort(np.asarray(vals))
    if unit_in >= 2 * step:
        ncol = max(1, int(unit_in * 0.78 // step))
        for v in np.unique(vals):
            n = int((vals == v).sum())
            for i in range(n):
                row, col = divmod(i, ncol)
                in_row = min(ncol, n - row * ncol)
                out.append((v, to_x(v) + (col - (in_row - 1) / 2) * step, row))
    else:
        height = {}
        for v in vals:
            c = round(to_x(v) / step)
            out.append((v, c * step, height.get(c, 0)))
            height[c] = height.get(c, 0) + 1
    return out


def fig2(repo, code, out_png, scratch, commit="", sw=None):
    """The genome-wide tests. a: each test's score with the real labels among its scores with swapped labels (every dot
    one swap), on the counts that the text gives; b: why 'fewer copies' came closest: one family that counts at T3 and
    at T4 because both are compared with Juncus and rice; c: per origin, the centromere genes missing on the
    holocentric side and on the monocentric side."""
    import numpy as np
    from matplotlib.patches import FancyBboxPatch, Rectangle
    if sw is None:
        sw = swap_values(repo, code, scratch)
    scores, stored, _checks = sw
    losses = stored["losses"]
    shown = {}
    for t in losses["origins"]:
        for side in ("holo", "mono"):
            for genes, _kind, cx in losses[side][t]:
                shown.setdefault(cx, [])
                shown[cx] += [g for g in genes.split(", ") if g not in shown[cx]]
    notes = ("Real data, 21 genomes, seven origins (T2\u2013T8). Copies: compared with the monocentric sister and the "
             "outgroup, relative to each genome\u2019s usual number. Filled circle: holocentric. c: one filled box = one "
             "complex: " + ", ".join(f"{COMPLEX_IN_TEXT.get(c, c)} ({', '.join(shown[c])})" for c in COMPLEX_ORDER
                                     if c in shown)
             + "; calls as in Figure 3. main/, copies/, copies_noT3T4/, sets/"
             + (f"; commit {commit}." if commit else "."))
    notes = textwrap.wrap(notes, 128)
    W = WIDTH_IN
    row_h = [r[4] for r in FIG2_ROWS]
    head, low, notes_h = 0.78, 2.66, 0.14 + 0.122 * len(notes)
    H = head + sum(row_h) + low + notes_h
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.set_axis_off()

    def title(x, y, letter, text):
        ax.text(x, y, letter, fontsize=10, fontweight="bold", va="baseline")
        ax.text(x + 0.17, y, text, fontsize=9, va="baseline")

    # a: every test against its swaps
    title(0.03, H - 0.17, "a", "No test beats the label swaps")
    y = H - 0.37
    x = 0.08
    for kind, lab, w in (("dot", "one label swap", 1.02), ("exp", "expected: middle of the swaps", 1.72),
                         ("real", "real labels", 0.86), ("ring", "all seven origins swapped", 1.5),
                         ("zone", "beyond every swap", 1.0)):
        if kind == "dot":
            ax.plot(x, y, "o", ms=3.0, mfc=DOT, mec="none")
        elif kind == "exp":
            ax.plot([x, x], [y - 0.06, y + 0.06], color="black", lw=1.1)
        elif kind == "real":
            ax.plot([x, x], [y - 0.07, y + 0.07], color=HOLO, lw=2.2)
        elif kind == "ring":
            ax.plot(x, y, "o", ms=4.4, mfc="white", mec="black", mew=0.9)
        else:
            ax.add_patch(Rectangle((x - 0.05, y - 0.05), 0.14, 0.1, fc=ZONE, ec="none"))
            x += 0.06
        ax.text(x + 0.08, y, lab, fontsize=7, va="center")
        x += w
    sx0, sx1 = 2.28, 5.02
    cols = {"real": 5.38, "expected": 5.86, "p": 6.3}
    for k, xc in cols.items():
        ax.text(xc, H - 0.66, k, ha="center", va="center", fontsize=7.5, color=HOLO if k == "real" else "black",
                fontweight="bold" if k == "real" else "normal", style="italic" if k == "p" else "normal")
    ytop = H - head
    step, vstep = 0.036, 0.034
    for i, (key, label, rule, ticks, h, sub) in enumerate(FIG2_ROWS):
        v = np.asarray(scores[key])
        real, swaps, rev = int(v[0]), v[1:], int(v[-1])
        med = float(np.median(swaps))
        hi = int(swaps.max())
        full = hi * 1.15 if hi > 12 else hi + 1.0
        lo = -0.02 * full if hi > 12 else -0.5
        base = ytop - h + 0.2

        def to_x(q, lo=lo, full=full):
            return sx0 + (sx1 - sx0) * (q - lo) / (full - lo)

        edge = to_x(hi + (0.5 if hi <= 12 else 0.008 * hi))
        ax.add_patch(Rectangle((edge, base), sx1 - edge, h - 0.24, fc=ZONE, ec="none", zorder=0))
        pos = stack(swaps, to_x, step, (sx1 - sx0) / (full - lo))
        ring = max((q for q in pos if q[0] == rev), key=lambda q: q[2])     # all origins swapped: top of its stack
        for q in pos:
            if q is not ring:
                ax.plot(q[1], base + 0.03 + q[2] * vstep, "o", ms=2.3, mfc=DOT, mec="none", zorder=2)
        ax.plot(ring[1], base + 0.03 + ring[2] * vstep, "o", ms=4.0, mfc="white", mec="black", mew=0.9, zorder=5)
        ax.plot([sx0, sx1], [base, base], color="black", lw=0.6, zorder=3)
        for t in ticks:
            ax.plot([to_x(t)] * 2, [base, base - 0.03], color="black", lw=0.6)
            ax.text(to_x(t), base - 0.045, str(t), ha="center", va="top", fontsize=7)
        off = 0.022 if real == med else 0.0        # side by side where the two agree
        ax.plot([to_x(med) + off] * 2, [base, base + h - 0.3], color="black", lw=1.1, zorder=4)
        ax.plot([to_x(real) - off] * 2, [base, base + h - 0.3], color=HOLO, lw=2.2, zorder=4, solid_capstyle="butt")
        if i == 0:
            ax.text(to_x(real) - 0.05, base + h - 0.3, f"real {real}", ha="right", va="top", fontsize=7.5,
                    color=HOLO, fontweight="bold")
            ax.text(to_x(med) + 0.05, base + h - 0.3, f"expected {med:.0f}", ha="left", va="top", fontsize=7.5)
            ax.text((edge + sx1) / 2, base + h - 0.3, "signal", ha="center", va="top", fontsize=7, color=HOLO)
        ym = base + (h - 0.24) / 2
        ind = 0.14 if sub else 0.0
        ax.text(0.05 + ind, ym + 0.1, label, ha="left", va="center", fontsize=8, color=META if sub else "black")
        ax.text(0.05 + ind, ym + 0.01, rule, ha="left", va="top", fontsize=7, color=META, linespacing=1.15)
        for k, s in (("real", str(real)), ("expected", f"{med:.0f}"), ("p", fmt_p(stored[key]))):
            ax.text(cols[k], ym, s, ha="center", va="center", fontsize=8.5, color=HOLO if k == "real" else "black",
                    fontweight="bold" if k == "real" else "normal")
        ytop -= h

    # b: one family, counted at T3 and at T4
    family = stored["family"]
    holo_tip = {"Chionographis": True, "Luzula": True, "Carex, Rhynchospora": True}
    yt = ytop - 0.22
    title(0.03, yt, "b", "Why fewer copies came closest")
    yr = {n: yt - 0.42 - k * 0.185 for k, n in enumerate(FIG2_TIPS)}
    xt = [0.12, 0.3, 0.48, 0.66, 0.84]       # depths: root, rice split, cyperid split, Juncaceae split, tips
    tip = xt[-1]

    def hl(x_a, x_b, yy, holo=False):
        ax.plot([x_a, x_b], [yy, yy], color=HOLO if holo else BRANCH, lw=1.6 if holo else 1.0, solid_capstyle="butt")

    def vl(xx, y_a, y_b):
        ax.plot([xx, xx], [y_a, y_b], color=BRANCH, lw=1.0)

    m_ = (yr["Chionographis"] + yr["Chamaelirium"]) / 2
    j_ = (yr["Juncus"] + yr["Luzula"]) / 2
    c_ = (j_ + yr["Carex, Rhynchospora"]) / 2
    r_ = (yr["rice"] + c_) / 2
    vl(xt[3], yr["Chionographis"], yr["Chamaelirium"])
    hl(xt[3], tip, yr["Chionographis"], True)
    hl(xt[3], tip, yr["Chamaelirium"])
    hl(xt[0], xt[3], m_)
    vl(xt[0], m_, r_)
    hl(xt[0], xt[1], r_)
    vl(xt[1], yr["rice"], c_)
    hl(xt[1], tip, yr["rice"])
    hl(xt[1], xt[2], c_)
    vl(xt[2], j_, yr["Carex, Rhynchospora"])
    hl(xt[2], tip, yr["Carex, Rhynchospora"], True)
    hl(xt[2], xt[3], j_)
    vl(xt[3], yr["Juncus"], yr["Luzula"])
    hl(xt[3], tip, yr["Juncus"])
    hl(xt[3], tip, yr["Luzula"], True)
    xn, xs = 0.97, 2.14
    ax.text(xs + 0.07, yt - 0.2, "gene\ncopies", ha="center", va="center", fontsize=7, linespacing=1.05)
    for n in FIG2_TIPS:
        holo = holo_tip.get(n, False)
        ax.plot(tip + 0.03, yr[n], "o", ms=4.2, mfc=HOLO if holo else "white", mec=HOLO if holo else MONO_EDGE,
                mew=0.9, zorder=3)
        ax.text(xn, yr[n], n, ha="left", va="center", fontsize=7.5, style="normal" if n == "rice" else "italic")
        k = family["copies"][n]
        for q in range(k):
            ax.add_patch(Rectangle((xs + q * 0.13 - (0.0 if k == 2 else -0.065), yr[n] - 0.045), 0.09, 0.09,
                                   fc="#3d3d3d", ec="none"))
    for q, (t, holo_row) in enumerate((("T3", "Luzula"), ("T4", "Carex, Rhynchospora"))):
        xc = 2.68 + q * 0.38
        ax.text(xc, yt - 0.2, t, ha="center", va="center", color="white", fontsize=7, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.18,rounding_size=0.2", fc=HOLO, ec="none"))
        ax.plot([xc, xc], [yr["rice"], yr[holo_row]], color=BRANCH, lw=0.9, zorder=1)
        for n in ("rice", "Juncus"):
            ax.plot(xc, yr[n], "o", ms=5.2, mfc="white", mec=BRANCH, mew=1.0, zorder=3)
        ax.plot(xc, yr[holo_row], "o", ms=5.2, mfc=HOLO, mec=HOLO, zorder=3)
        ax.text(xc, yr["Carex, Rhynchospora"] - 0.15,
                f"{family['copies'][holo_row]} vs {family['copies']['Juncus']}", ha="center", va="top", fontsize=7)
    ax.text(0.05, yr["Carex, Rhynchospora"] - 0.15, f"real family {family['name']}", ha="left", va="top", fontsize=7,
            color=META)

    # c: which side lost a centromere gene, origin by origin
    rend = fig.canvas.get_renderer()
    xl, xm, xr = 4.8, 4.96, 5.12          # inner edge of the left boxes, origin labels, inner edge of the right boxes
    room = {"holo": xl - 3.42, "mono": 6.47 - xr}
    title(3.42, yt, "c", "Both sides lose centromere genes")
    ax.text(xl, yt - 0.2, "holocentric side", ha="right", va="center", fontsize=7.5, color=HOLO, fontweight="bold")
    ax.text(xr, yt - 0.2, "monocentric sister", ha="left", va="center", fontsize=7.5, color=BRANCH, fontweight="bold")

    def width(txt):
        t = ax.text(0, 0, txt, fontsize=7)
        w = t.get_window_extent(rend).width / fig.dpi
        t.remove()
        return w + 0.09

    def chip(x, yy, txt, side, kind, w=None):
        w = w or width(txt)
        col = HOLO if side == "holo" else BRANCH
        ax.add_patch(FancyBboxPatch((x, yy - 0.06), w, 0.12, boxstyle="round,pad=0,rounding_size=0.025",
                                    fc={"hit": col, "unclear": "white", "both": BOTH}[kind],
                                    ec=col if kind != "both" else "none", lw=0.8 if kind != "both" else 0,
                                    ls=(0, (2.2, 1.4)) if kind == "unclear" else "-", zorder=3))
        ax.text(x + w / 2, yy - 0.004, txt, ha="center", va="center", fontsize=7, zorder=4,
                color={"hit": "white", "unclear": col, "both": "#333333"}[kind])
        return w

    gap_x, line_h, yy = 0.05, 0.155, yt - 0.38
    for t in losses["origins"]:
        packed = {}
        for side in ("holo", "mono"):
            lines_, used = [[]], 0.0
            for txt, kind, _cx in losses[side][t]:
                w = width(txt)
                if used and used + gap_x + w > room[side]:
                    lines_.append([])
                    used = 0.0
                lines_[-1].append((txt, kind, w))
                used += w + (gap_x if used else 0.0)
            packed[side] = lines_
        nl = max(len(x) for x in packed.values())
        ax.text(xm, yy - (nl - 1) * line_h / 2, t, ha="center", va="center", fontsize=7.5)
        for side in ("holo", "mono"):
            shift = (nl - len(packed[side])) * line_h / 2
            for q, ln in enumerate(packed[side]):
                x = xl if side == "holo" else xr
                for txt, kind, w in ln:
                    if side == "holo":
                        x -= w
                        chip(x, yy - shift - q * line_h, txt, side, kind, w)
                        x -= gap_x
                    else:
                        chip(x, yy - shift - q * line_h, txt, side, kind, w)
                        x += w + gap_x
        yy -= (nl - 1) * line_h + 0.165
    yy -= 0.01
    ax.plot([3.45, 6.45], [yy + 0.085, yy + 0.085], color="#b0b0b0", lw=0.5)
    v = scores["complexes_final"]
    ax.text(xl, yy, f"{int(v[0])} hits", ha="right", va="center", fontsize=8, color=HOLO, fontweight="bold")
    ax.text(xr, yy, f"{int(v[-1])} hits", ha="left", va="center", fontsize=8, color=BRANCH, fontweight="bold")
    for x, yk, kind, lab in ((3.5, yy - 0.2, "hit", "a hit"), (4.3, yy - 0.2, "unclear", "unclear: not counted"),
                             (4.3, yy - 0.365, "both", "missing on both sides: no difference")):
        w = chip(x, yk, "gene", "mono", kind)
        ax.text(x + w + 0.05, yk, lab, ha="left", va="center", fontsize=7)

    ax.text(0.05, notes_h - 0.08, "\n".join(notes), va="top", ha="left", fontsize=7, color=META, linespacing=1.25)
    fig.savefig(out_png)
    return fig, sw


# ---------------------------------------------------------------- Figure 3
KNL2_C, SAC_C, SAC_E, SYN4_C, LOSS_C = "#c9184a", "#ecc81a", "#8a6d00", "#2166ac", "#4d4d4d"
FOCUS = ("CENH3", "KNL2", "BUB3.3", "BMF1", "BMF2", "BMF3", "MAD2", "MPS1", "Survivin-like", "SYN4")   # drawn large
COPY_DX, TWIN_DX = 0.108, 0.052     # separate copies; twins, drawn overlapping
WIDE = {"CENH3": 0.335, "KNL2": 0.37, "SYN4": 0.4}


def colour_of(u, cx):
    """(fill, edge) of a focus gene"""
    if u == "KNL2":
        return KNL2_C, KNL2_C
    if u == "SYN4":
        return SYN4_C, SYN4_C
    if cx == "SAC":
        return SAC_C, SAC_E
    return LOSS_C, LOSS_C


def knl2_kinds(repo, tree):
    """Which KNL2 copies a genome has: alpha and beta (eudicots) by the better-covered of the two profile models at
    each KNL2 locus; gamma and delta in rice (the grasses' own duplication); one undivided copy in the other monocots
    (Zuo 2022). -> {genome: tuple of labels}; the labels of a lost KNL2 are those its lineage had"""
    lo = pd.read_csv(os.path.join(repo, AN, "profile", "KNL2", "loci.tsv"), sep="\t")
    lo = lo[lo["profile"] == "all"]
    monocots = set(tips_of(tree[0]))
    out = {}
    for sp in tips_of(tree):
        if sp in monocots:
            out[sp] = ("\u03b3", "\u03b4") if sp == "Oryza_sativa" else ("",)
            continue
        kinds = set()
        for cov in lo.loc[lo["species"] == sp, "model_cover"]:
            c = {k: float(v) for k, v in (x.rsplit(":", 1) for x in cov.split(";"))}
            kinds.add("\u03b1" if c.get("KNL2_AT5G02520", 0) > c.get("KNL2_AT1G58210", 0) else "\u03b2")
        if kinds and kinds != {"\u03b1", "\u03b2"}:
            raise SystemExit(f"Figure 3: {sp} has KNL2 {kinds}, not both alpha and beta")
        out[sp] = ("\u03b1", "\u03b2")
    return out


def copy_groups(repo, g, syn4):
    """CENH3 and SYN4 copies per genome as groups of twins: {(genome, unit): [group sizes]}. Two SYN4 copies are twins
    when the smallest clade of the kleisin tree that holds both has no other genome in it (the species' own doubling),
    or when they are neighbours on one sequence (a tandem pair). CENH3 copies are twins in the genomes that carry most
    genes twice (the panel's usual copies per gene)."""
    from collections import Counter
    tree = parse_newick(re.sub(r"\)[^,():;]*", ")", re.sub(r":[0-9.eE+-]+", "", open(os.path.join(
        repo, AN, "gene_trees", "panel_SYN", "panel_SYN.treefile")).read())))
    lab = pd.read_csv(os.path.join(repo, AN, "gene_trees", "panel_SYN", "labels.tsv"), sep="\t")
    name = {(r["species"], r["gene"]): r["label"] for _, r in lab.iterrows()}
    code = {r["label"]: r["species"] for _, r in lab.iterrows()}
    clades = []

    def walk(n):
        if not isinstance(n, str):
            clades.append(set(tips_of(n)))
            for k in n:
                walk(k)

    walk(tree)
    usual = pd.read_csv(os.path.join(repo, AN, "panel", "gate.tsv"), sep="\t").set_index("species")["copies_baseline"]
    out = {}
    for sp, (_n, _f, lengths, models) in syn4.items():
        whole = [[name[(sp, x)] for x in genes] + list(genes) for L, genes in models if L in lengths[:_n]][:_n]
        root = list(range(len(whole)))
        for i in range(len(whole)):
            for j in range(i):
                a, b = whole[i], whole[j]
                la, lb = [x for x in a if x in code], [x for x in b if x in code]
                own = any(all(code.get(t) == sp for t in min((c for c in clades if x in c and y in c), key=len))
                          for x in la for y in lb)
                ga, gb = ([re.match(r"(.+)-g(\d+)$", x) for x in k if x not in code] for k in (a, b))
                near = any(m and n and m.group(1) == n.group(1) and abs(int(m.group(2)) - int(n.group(2))) == 1
                           for m in ga for n in gb)
                if own or near:
                    root = [root[j] if r == root[i] else r for r in root]
        out[(sp, "SYN4")] = sorted(Counter(root).values(), reverse=True)
    for _, r in g[g["unit"] == "CENH3"].iterrows():
        n, k = int(r["copies"]), int(usual[r["species"]])
        out[(r["species"], "CENH3")] = [k] * (n // k) + [1] * (n % k)
    return out


def fig3(repo, out_png, commit="", states=None):
    """The 47 panel genes in the 21 genomes, one row per genome beside the declared tree. The genes of FOCUS as large
    coloured dots (filled: present, open: missing, dashed: unclear), the others as thin ticks; every loss as a tick in
    the gene's colour on the branch whose genomes all lack it. Three states only: a shortened copy is present, and how
    many there are is in the notes (a half-filled mark read as a lost copy). -> (figure, the calls)"""
    from matplotlib.patches import Circle, Rectangle
    g, syn4, _med = states or panel_calls(repo)
    roles = pd.read_csv(os.path.join(repo, "config", "gene_scan.csv"))
    holo = set(roles.loc[roles["centromere"] == "holocentric", "species_id"])
    trans = {r["species_id"]: str(r["transition"]).split()[0] for _, r in roles.iterrows() if r["species_id"] in holo}
    tree = parse_newick(open(os.path.join(repo, "config", "gene_scan_species_tree.txt")).read())
    _h, order, _p = layout(tree)
    cell = {(r["species"], r["unit"]): r for _, r in g.iterrows()}
    units = {}
    for _, r in g.iterrows():
        if r["unit"] not in LEFT_OUT:
            units.setdefault(r["complex"], [])
            if r["unit"] not in units[r["complex"]]:
                units[r["complex"]].append(r["unit"])
    kinds = knl2_kinds(repo, tree)
    groups = copy_groups(repo, g, syn4)

    # columns: the complexes side by side, each with its focus genes first, then a thin tick per other gene
    x0, gap, thin, dotw = 2.645, 0.05, 0.0413, 0.118
    cols, blocks, x = {}, [], x0
    for cx in COMPLEX_ORDER:
        if cx not in units:
            continue
        a = x
        for u in [u for u in FOCUS if u in units[cx]] + [u for u in units[cx] if u not in FOCUS]:
            w = WIDE.get(u, dotw) if u in FOCUS else thin
            cols[u] = (x, w)
            x += w
        blocks.append((cx, a, x))
        x += gap
    W = WIDTH_IN
    drawn = g[~g["unit"].isin(LEFT_OUT)]
    short = {h: int(((drawn["form"] == "shortened") & (drawn["species"].isin(holo) == h)).sum()) for h in (True, False)}
    notes = (
        f"Real data: {sum(len(v) for v in units.values())} centromere genes in 21 genomes, by complex. Missing: two "
        "independent methods agree. Unclear: an assembly gap at its place, or the gene is there with a broken reading "
        f"frame. Shortened copies count as present ({short[True]} in the {len(holo)} holocentric genomes, "
        f"{short[False]} in the {len(order) - len(holo)} monocentric). CENH3, SYN4: one dot per copy; overlapping "
        "= a pair that the genome\u2019s doubling explains, or a tandem pair; open = a lost SYN4 copy. KNL2: \u03b1 "
        "and \u03b2 in eudicots, \u03b3 and \u03b4 only in grasses, one kind in other monocots; N = a gap at its "
        "place. MPS1: the checkpoint kinase, AT1G77720. "
        "sets/final_calls.tsv, profile/KNL2/, "
        "gene_trees/"
        + (f"; commit {commit}." if commit else "."))
    notes = textwrap.wrap(notes, 128)
    rh, head, foot = 0.147, 1.06, 0.36 + 0.115 * len(notes)
    H = head + rh * len(order) + foot
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.set_axis_off()
    y_of = {sp: H - head - (i + 0.5) * rh for i, sp in enumerate(order)}
    right = blocks[-1][2]

    ax.text(0.03, H - 0.15, "Losses differ between lineages; KNL2 is lost four times, also in monocentrics", fontsize=9,
            va="center")
    for sp in order:
        if sp in holo:
            ax.add_patch(Rectangle((1.26, y_of[sp] - rh / 2), right - 1.26 + 0.03, rh, fc=BAND, ec="none", zorder=0))

    # the tree, with every loss on the branch where all its genomes lack the gene
    xmap = {8: 0.05, 7: 0.13, 6: 0.21, 5: 0.3, 4: 0.48, 3: 0.59, 2: 0.69, 1: 1.0, 0: 1.21}
    own_x = {("Cuscuta_campestris", "Cuscuta_epithymum"): 0.6,
             ("Cuscuta_campestris", "Cuscuta_epithymum", "Ipomoea_cairica"): 0.42,
             ("Dionaea_muscipula", "Drosera_regia"): 0.8}

    def nx(n):
        return own_x.get(tuple(sorted(tips_of(n))), xmap[0 if isinstance(n, str) else height(n)])

    def ny(n):
        if isinstance(n, str):
            return y_of[n]
        ys = [ny(k) for k in n]
        return (ys[0] + ys[-1]) / 2

    def all_in(n, s):
        return all(t in s for t in tips_of(n))

    lost = {}
    for u in FOCUS:
        gone = {sp for sp in order if cell[(sp, u)]["state"] == "missing"}
        if u == "SYN4":         # one of the family's two SYN4 loci lost: the Droseraceae with a single intact copy
            gone = {sp for sp in DROSERACEAE if syn4[sp][0] == 1}
        lost[u] = gone

    def ticks_on(n, parent):
        out = []
        for u in FOCUS:
            if lost[u] and all_in(n, lost[u]) and not (parent is not None and all_in(parent, lost[u])):
                k = len(kinds[tips_of(n)[0]]) if u == "KNL2" else 1
                out += [colour_of(u, cell[(order[0], u)]["complex"])] * k
        return out

    def draw(n, parent=None):
        if isinstance(n, str):
            return
        ys = [ny(k) for k in n]
        ax.plot([nx(n)] * 2, [min(ys), max(ys)], color=HOLO if all_in(n, holo) else BRANCH, lw=1.0,
                solid_capstyle="projecting")
        for k in n:
            h = all_in(k, holo)
            xa, xb, yy = nx(n), nx(k), ny(k)
            ax.plot([xa, xb], [yy] * 2, color=HOLO if h else BRANCH, lw=1.7 if h else 1.0, solid_capstyle="butt",
                    zorder=2)
            tk = ticks_on(k, n)
            start = xa
            if h and not all_in(n, holo):
                ax.text(xa + 0.115, yy, "/".join(sorted({trans[t] for t in tips_of(k)})), ha="center", va="center",
                        color="white", fontsize=7, fontweight="bold", zorder=4,
                        bbox=dict(boxstyle="round,pad=0.14,rounding_size=0.2", fc=HOLO, ec="none"))
                start = xa + 0.2
            dx = 0.05 if len(tk) < 8 else 0.046
            mid = (start + xb) / 2 - (len(tk) - 1) * dx / 2
            for i, (fc, ec) in enumerate(tk):
                ax.add_patch(Rectangle((mid + i * dx - 0.0165, yy - 0.055), 0.033, 0.11, fc=fc, ec=ec, lw=0.5,
                                       zorder=5))
            draw(k, n)

    draw(tree)
    for sp in order:
        h = sp in holo
        ax.plot(1.25, y_of[sp], "o", ms=4.2, mfc=HOLO if h else "white", mec=HOLO if h else MONO_EDGE, mew=0.9,
                zorder=4)
        ax.text(1.32, y_of[sp], display_name(sp), ha="left", va="center", fontsize=7, style="italic")

    # headers: the complex over its columns, the focus genes upright
    yb = H - head + 0.04
    two = {"CENH3 loading": "CENH3\nloading", "SAC": "checkpoint"}
    for cx, a, b in blocks:
        ax.plot([a + 0.005, b - 0.005], [H - 0.5] * 2, color="#8c8c8c", lw=0.8)
        xc, ha = {"CPC": (a, "left"), "cohesin": (a, "left"), "condensin": (b, "right")}.get(
            cx, ((a + b) / 2, "center"))
        if cx == "shugoshin":       # a single gene: named like one
            ax.text(xc, yb, "SGO", rotation=90, ha="center", va="bottom", fontsize=7, color=META)
            continue
        ax.text(xc, H - 0.47, two.get(cx, cx), ha=ha, va="bottom", fontsize=7, linespacing=0.95)
        for u in units[cx]:
            if u in FOCUS:
                xu, w = cols[u]
                fc, ec = colour_of(u, cx)
                c = ec if cx == "SAC" else fc
                ax.text(xu + (w / 2 if u not in WIDE else 0.055 if u != "KNL2" else 0.12), yb,
                        u.replace("Survivin-like", "Survivin-\nlike"), rotation=90, ha="center", va="bottom",
                        fontsize=7, color=c, fontweight="bold", linespacing=0.9)

    def dot(xc, yc, kind, fc, ec, r=0.046, text=""):
        if kind == "present":
            ax.add_patch(Circle((xc, yc), r, fc=fc, ec=ec, lw=0.6, zorder=3))
        elif kind == "missing":
            ax.add_patch(Circle((xc, yc), r, fc="white", ec=ec, lw=1.1, zorder=3))
        else:
            ax.add_patch(Circle((xc, yc), r, fc="white", ec="#6b6b6b", lw=0.8, ls=(0, (1.6, 1.2)), zorder=3))
        if text:
            ax.text(xc, yc - 0.005, text, ha="center", va="center", fontsize=7, zorder=4, fontweight="bold",
                    color="white" if kind == "present" else ec)

    def tick(xc, yc, kind):
        if kind == "present":
            ax.add_patch(Rectangle((xc - 0.0135, yc - 0.046), 0.027, 0.092, fc="#c2c2c2", ec="none", zorder=2))
        else:
            ax.add_patch(Rectangle((xc - 0.0125, yc - 0.045), 0.025, 0.09, fc="white", ec="#333333", lw=0.7, zorder=2))

    for sp in order:
        yy = y_of[sp]
        for u, (xu, w) in cols.items():
            r = cell[(sp, u)]
            state = r["state"]
            if u not in FOCUS:
                if state == "missing":
                    raise SystemExit(f"Figure 3: {u} is missing in {sp} but drawn as a thin column")
                tick(xu + w / 2, yy, state)
                continue
            fc, ec = colour_of(u, r["complex"])
            if u == "KNL2":
                ks = kinds[sp]
                for i, k in enumerate(ks):
                    dot(xu + 0.06 + (i if len(ks) > 1 else 0.5) * 0.122, yy, state, fc, ec, 0.056, k)
                if r["gap"]:
                    ax.text(xu + 0.3, yy - 0.003, "N", ha="center", va="center", fontsize=7, fontweight="bold")
            elif u in ("CENH3", "SYN4"):
                if sum(groups[(sp, u)]) != int(r["copies"]):
                    raise SystemExit(f"Figure 3: {sp} {u}: {groups[(sp, u)]} against {r['copies']} copies")
                xd = xu + 0.055
                for k in groups[(sp, u)]:
                    for i in range(k):
                        dot(xd + i * TWIN_DX, yy, state, fc, "white" if k > 1 else ec)
                    xd += (k - 1) * TWIN_DX + COPY_DX
                if u == "SYN4" and sp in lost["SYN4"]:
                    dot(xd, yy, "missing", fc, ec)
            else:
                dot(xu + w / 2, yy, state, fc, ec)

    # key
    yk = foot - 0.16
    x = 0.1
    ax.add_patch(Rectangle((x - 0.0165, yk - 0.055), 0.033, 0.11, fc=KNL2_C, ec=KNL2_C, lw=0.5))
    ax.plot([x - 0.07, x + 0.07], [yk] * 2, color=BRANCH, lw=1.0, zorder=0)
    ax.text(x + 0.11, yk, "lost on this branch", va="center", fontsize=7)
    for x, kind in ((1.6, "present"), (2.4, "missing"), (3.2, "unclear")):
        dot(x, yk, kind, LOSS_C, LOSS_C)
        ax.text(x + 0.085, yk, kind, va="center", fontsize=7)
    ax.text(4.2, yk, "other genes:", va="center", fontsize=7)
    for x, kind in ((4.95, "present"), (5.6, "unclear")):
        tick(x, yk, kind)
        ax.text(x + 0.06, yk, kind, va="center", fontsize=7)
    ax.text(0.03, foot - 0.3, "\n".join(notes), va="top", ha="left", fontsize=7, color=META, linespacing=1.2)
    fig.savefig(out_png)
    return fig, g


# ---------------------------------------------------------------- Figure S: how the calls were made, and the check
def published_controls(repo):
    """The published calls that the protein search is measured on (panel/controls_check.tsv, 18 December), without the
    rows that config/gene_scan_panel_controls.csv marks 'not tested': the paper did not test the panel's gene"""
    cc = pd.read_csv(os.path.join(repo, AN, "panel", "controls_check.tsv"), sep="\t")
    pub = pd.read_csv(os.path.join(repo, "config", "gene_scan_panel_controls.csv"))
    out = {(r["species"], r["unit"]) for _, r in pub.iterrows() if r["expected"] == "not tested"}
    return cc[[k not in out for k in zip(cc["species"], cc["unit"])]].reset_index(drop=True)


def fig_s(repo, out_png, commit="", states=None):
    """How the calls of Figure 3 were made and how well they hold. a: the genome x gene pairs that the protein search
    did not find, one square each, by what a later step made of them; b: the search alone against the published calls,
    without the genes that a paper did not test (MPS1: another gene of that name); c: how much of each shortened C.
    epithymum protein is left, ours against Neumann 2023's own proteins (config/gene_scan_published_lengths.csv: the
    share of the C. campestris or C. australis protein's residues with a counterpart in the C. epithymum protein, in
    the alignments of their Dataset S1, best pair); d: the genes called missing outside KNL2, and Survivin-like, in
    published protein sets (config/gene_scan_outside_check.csv: found = the closest Arabidopsis relative of one of
    its proteins, within the gene's Pfam family, is that gene). -> (figure, dict of its numbers)"""
    from matplotlib.patches import Circle, Rectangle
    g, _s, _m = states or panel_calls(repo)
    g = g[~g["unit"].isin(LEFT_OUT)]
    cc = published_controls(repo)
    pl = pd.read_csv(os.path.join(repo, "config", "gene_scan_published_lengths.csv"))
    neumann = dict(zip(pl["unit"], pl["share_left"]))
    pc = pd.read_csv(os.path.join(repo, AN, "panel", "calls.tsv"), sep="\t").fillna("")
    od = pd.read_csv(os.path.join(repo, "config", "gene_scan_outside_check.csv"))
    W, H = WIDTH_IN, 4.72
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.set_axis_off()

    def title(x, y, letter, text):
        ax.text(x, y, letter, fontsize=10, fontweight="bold", va="baseline")
        ax.text(x + 0.17, y, text, fontsize=9, va="baseline")

    def square(x, y, fill, edge, s=0.088, ls="-", lw=0.9):
        ax.add_patch(Rectangle((x, y), s, s, fc=fill, ec=edge, lw=lw, ls=ls))

    found = int((g["step"] == "protein search").sum())
    rest = g[g["step"] != "protein search"]
    title(0.03, H - 0.17, "a", f"The protein search found {found} of {len(g)}; what became of the other {len(rest)}")
    y, pitch = H - 0.5, 0.106
    x = 0.08
    groups = []
    for step, lab in (("synteny", "found between\ntheir neighbours"), ("gene tree", "by gene\ntree"),
                      ("published", "published\nproteins")):
        sub = rest[(rest["state"] == "present") & (rest["step"] == step)]
        a = x
        for _ in range(len(sub)):
            square(x, y, "#8c8c8c", "#8c8c8c")
            x += pitch
        groups.append((a, x - (pitch - 0.088), f"{len(sub)}", lab))
        x += 0.24
    n_there = int((rest["state"] == "present").sum())
    spans = [(0.08, x - 0.24 - (pitch - 0.088), f"{n_there} are there after all")]
    x += 0.0
    a0 = x
    miss = rest[rest["state"] == "missing"]
    for u_set, lab in ((("KNL2",), "KNL2\n(4 losses)"), (("BUB3.3",), "BUB3.3"),
                       (("BMF1", "BMF2", "BMF3", "MAD2", "MPS1"), "BMF1\u20133,\nMAD2, MPS1"),
                       (("Survivin-like",), "Survivin-\nlike")):
        sub = miss[miss["unit"].isin(u_set)]
        if sub.empty:
            continue
        x += 0.1 if u_set[0] == "Survivin-like" else 0
        fc, ec = colour_of(u_set[0], sub["complex"].iloc[0])
        a = x
        for _ in range(len(sub)):
            square(x, y, "white", ec, lw=1.2)
            x += pitch
        groups.append((a, x - (pitch - 0.088), f"{len(sub)}", lab))
        x += 0.22
    if sum(len(miss[miss["unit"] == u]) for u in FOCUS) != len(miss):
        raise SystemExit("Figure S: a missing gene has no group")
    spans.append((a0, x - 0.22 - (pitch - 0.088), f"{len(miss)} missing: two methods agree"))
    x += 0.08
    a0 = x
    unc = rest[rest["state"] == "unclear"]
    for _ in range(len(unc)):
        square(x, y, "white", "#555555", ls=(0, (1.5, 1.1)), lw=0.8)
        x += pitch
    spans.append((a0, x - (pitch - 0.088), f"{len(unc)} unclear"))
    groups.append((a0, x - (pitch - 0.088), "", "gap or broken\nreading frame"))
    for a, b, lab in spans:
        ax.plot([a, b], [y + 0.125] * 2, color="#8c8c8c", lw=0.7)
        ax.text(a, y + 0.145, lab, ha="left", va="bottom", fontsize=7.5)
    for a, b, n, lab in groups:
        ax.text((a + b) / 2, y - 0.035, f"{n} {lab}".strip(), ha="center", va="top", fontsize=7, color=META,
                linespacing=1.05)

    # b: the search alone against the papers
    yb = H - 1.1
    title(0.03, yb, "b", "The search alone against the papers")
    change = cc[~cc["expected"].isin(["present", "not tested"])]
    there = cc[cc["expected"] == "present"]
    ok = {k: int((~v["verdict"].str.startswith("MISMATCH")).sum()) for k, v in (("change", change), ("there", there))}
    y = yb - 0.33
    ax.text(0.08, y + 0.125, f"Genes the papers report as changed: {ok['change']} of {len(change)} found", fontsize=7.5,
            va="bottom")
    for i in range(len(change)):
        hit = i < ok["change"]
        square(0.08 + i * pitch, y, "#8c8c8c" if hit else "white", "#8c8c8c" if hit else "#b00020",
               lw=0.9 if hit else 1.3)
    ax.text(0.08 + len(change) * pitch + 0.05, y + 0.04, "missed: Borealin (assembly gap)", fontsize=7, va="center",
            color=META)
    y -= 0.34
    ax.text(0.08, y + 0.125, f"Genes the papers report as present: {ok['there']} of {len(there)} found", fontsize=7.5,
            va="bottom")
    per = 27
    for i in range(len(there)):
        r, c = divmod(i, per)
        hit = i < ok["there"]
        square(0.08 + c * pitch, y - r * pitch, "#8c8c8c" if hit else "white", "#8c8c8c" if hit else "#b00020",
               lw=0.9 if hit else 1.3)
    y -= ((len(there) - 1) // per) * pitch
    bad = there.loc[there["verdict"].str.startswith("MISMATCH"), "unit"].tolist()
    ax.text(0.08, y - 0.05, "missed: " + ", ".join(sorted(bad)) + " (there, but not recognised)", fontsize=7, va="top",
            color=META)

    # c: shortened genes, ours against the published proteins
    x0c = 3.72
    title(x0c, yb, "c", "Shortened genes: ours and published")
    ce = pc[(pc["species"] == "Cuscuta_epithymum") & (pc["call"] == "truncated")]
    ours = {r["unit"]: float(r["note"].split("(")[1].split(" of ")[0]) for _, r in ce.iterrows() if r["unit"] in neumann}
    genes = sorted(ours, key=lambda u: neumann[u])
    other = min(v for k, v in neumann.items() if k not in ours)
    ax0, ax1, lo = 4.42, 6.3, 0.6

    def px(v):
        return ax0 + (ax1 - ax0) * (v - lo) / (1 - lo)

    top = yb - 0.36
    dy = 0.142
    for i, u in enumerate(genes):
        yy = top - i * dy
        ax.plot([ax0, ax1], [yy] * 2, color="#e3e3e3", lw=0.6, zorder=0)
        ax.plot([px(ours[u]), px(neumann[u])], [yy] * 2, color="#8c8c8c", lw=1.0, zorder=1)
        ax.plot(px(neumann[u]), yy, "o", ms=5.0, mfc="white", mec="black", mew=1.0, zorder=2)
        ax.plot(px(ours[u]), yy, "o", ms=3.0, mfc="black", mec="black", zorder=3)
        ax.text(ax0 - 0.06, yy, u, ha="right", va="center", fontsize=7)
    base = top - len(genes) * dy + 0.03
    ax.plot([ax0, ax1], [base] * 2, color="black", lw=0.6)
    for v in (0.6, 0.7, 0.8, 0.9, 1.0):
        ax.plot([px(v)] * 2, [base, base - 0.03], color="black", lw=0.6)
        ax.text(px(v), base - 0.045, f"{v * 100:.0f}%", ha="center", va="top", fontsize=7)
    ax.text((ax0 + ax1) / 2, base - 0.17, "of the relatives\u2019 protein left in $\\it{C. epithymum}$", ha="center",
            va="top", fontsize=7)
    yk = yb - 0.19
    ax.plot(x0c + 0.24, yk, "o", ms=3.0, mfc="black", mec="black")
    ax.text(x0c + 0.31, yk, "our search of the genome", fontsize=7, va="center")
    ax.plot(x0c + 1.68, yk, "o", ms=5.0, mfc="white", mec="black", mew=1.0)
    ax.text(x0c + 1.75, yk, "published protein", fontsize=7, va="center")
    # d: the missing genes in published protein sets
    yd = H - 2.87
    title(0.03, yd, "d", "The missing genes in published protein sets, and the call that this check corrected")
    ynames = yd - 0.24

    def mark(x, yy, there_, cx, u):
        fc, ec = colour_of(u, cx)
        ax.add_patch(Circle((x, yy), 0.046, fc=fc if there_ else "white", ec=ec, lw=0.6 if there_ else 1.1, zorder=3))

    cx_of = dict(zip(g["unit"], g["complex"]))
    left = [u for u in ("BMF1", "BMF2", "BMF3", "MAD2", "MPS1", "Survivin-like") if u in set(od["unit"])]
    drawn_ = 0
    for units_, x_name, x_col, dx in ((left, 0.08, 1.5, 0.37), (["BUB3.3"], 4.25, 5.95, 0.37)):
        sub_ = od[od["unit"].isin(units_) & (od["species"] != "Oryza sativa")]
        for j, u in enumerate(units_):
            ax.text(x_col + j * dx + (0.22 if u == "Survivin-like" else 0), ynames, u, ha="center", va="center", fontsize=7,
                    fontweight="bold", color=colour_of(u, cx_of[u])[1] if cx_of[u] == "SAC" else "black")
        for i, sp in enumerate(dict.fromkeys(sub_["species"])):
            yy = ynames - 0.17 - i * 0.14
            h = sub_.loc[sub_["species"] == sp, "centromere"].iloc[0] == "holocentric"
            ax.plot(x_name + 0.03, yy, "o", ms=4.2, mfc=HOLO if h else "white", mec=HOLO if h else MONO_EDGE, mew=0.9)
            ax.text(x_name + 0.1, yy - 0.004, sp, fontsize=7, style="italic", va="center")
            for j, u in enumerate(units_):
                v = sub_[(sub_["species"] == sp) & (sub_["unit"] == u)]
                if len(v) != 1:
                    raise SystemExit(f"Figure S: {sp} {u} is {len(v)} times in gene_scan_outside_check.csv")
                mark(x_col + j * dx + (0.22 if u == "Survivin-like" else 0), yy, int(v["found"].iloc[0]) > 0, cx_of[u], u)
                drawn_ += 1
    yk = ynames - 0.17 - 5 * 0.14
    for x, there_, lab in ((1.95, True, "found"), (2.55, False, "not found")):
        ax.add_patch(Circle((x, yk), 0.046, fc=LOSS_C if there_ else "white", ec=LOSS_C, lw=0.6 if there_ else 1.1))
        ax.text(x + 0.09, yk, lab, fontsize=7, va="center")
    for x, h, lab in ((0.11, True, "holocentric"), (0.95, False, "monocentric")):
        ax.plot(x, yk, "o", ms=4.2, mfc=HOLO if h else "white", mec=HOLO if h else MONO_EDGE, mew=0.9)
        ax.text(x + 0.07, yk, lab, fontsize=7, va="center")
    notes = (
        f"Real data, {g['unit'].nunique()} genes in 21 genomes. b: {len(cc)} calls for Cuscuta (Neumann 2023), "
        "Chionographis and Chamaelirium (Kuo 2025); the search was adjusted on them, so no blind test. c: published = "
        f"share of the C. campestris protein left in Neumann\u2019s proteins; their {len(neumann) - len(ours)} other genes "
        f"keep \u2265 {other * 100:.0f}% and are not called shortened. d: UniProt; a gene is found where a protein\u2019s "
        "closest Arabidopsis relative in its Pfam family is that gene. Survivin-like had been called missing in "
        "C. epithymum. Rice is left out: its BUB3.3 is not in UniProt\u2019s family list. panel/, synteny/, profile/, config/"
        + (f"; commit {commit}." if commit else "."))
    ax.text(0.03, 0.6, "\n".join(textwrap.wrap(notes, 128)), va="top", ha="left", fontsize=7, color=META, linespacing=1.2)
    fig.savefig(out_png)
    return fig, dict(found=found, cells=len(g), rest=rest, controls=len(cc), change=(ok["change"], len(change)),
                     there=(ok["there"], len(there)), missed=sorted(bad), ours=ours, theirs=neumann, other=other,
                     outside=od, outside_drawn=drawn_)


# ---------------------------------------------------------------- Figure 4
DROS7 = ("Nepenthes_gracilis",) + DROSERACEAE
PRES = "#46627f"        # a kept neighbour, an intact copy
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


# ---------------------------------------------------------------- Figure T: the SYN4 gene tree
def read_tree(text):
    """Newick with supports and branch lengths -> nested dicts (name, sup, bl, kids)"""
    t, i = text.strip().rstrip(";"), 0

    def node():
        nonlocal i
        kids = []
        if t[i] == "(":
            i += 1
            kids.append(node())
            while t[i] == ",":
                i += 1
                kids.append(node())
            i += 1
        name = re.match(r"[^,():]*", t[i:]).group(0)
        i += len(name)
        bl = 0.0
        if i < len(t) and t[i] == ":":
            m = re.match(r":([^,()]+)", t[i:])
            bl = float(m.group(1))
            i += len(m.group(0))
        return dict(name="" if kids else name, sup=name if kids else "", bl=bl, kids=kids)

    return node()


def leaves(n):
    return [n["name"]] if not n["kids"] else [x for k in n["kids"] for x in leaves(k)]


def clade_of(tree, wanted):
    """The smallest side of any branch of an unrooted tree that holds every wanted tip, as a rooted tree"""
    adj, label = {}, {}

    def walk(n):
        me = len(label)
        label[me] = n["name"]
        adj[me] = []
        for k in n["kids"]:
            c = walk(k)
            adj[me].append((c, k["bl"], k["sup"]))
            adj[c].append((me, k["bl"], k["sup"]))
        return me

    walk(tree)

    def side(a, b):
        seen, st, got = {a, b}, [b], set()
        while st:
            x = st.pop()
            if label[x]:
                got.add(label[x])
            for y, _, _ in adj[x]:
                if y not in seen:
                    seen.add(y)
                    st.append(y)
        return got

    best = None
    for a in adj:
        for b, bl, sup in adj[a]:
            s = side(a, b)
            if wanted <= s and (best is None or len(s) < best[0]):
                best = (len(s), a, b, bl, sup)
    _, a, b, bl, sup = best

    def build(x, parent, bl, sup):
        kids = [build(y, x, q, s) for y, q, s in adj[x] if y != parent]
        return dict(name=label[x], sup=sup if kids else "", bl=bl, kids=kids)

    return build(b, a, bl, sup)


def drop_tips(n, out):
    """The tree without the tips in `out`; a node left with one branch is closed up"""
    if not n["kids"]:
        return None if n["name"] in out else n
    kids = [k for k in (drop_tips(k, out) for k in n["kids"]) if k]
    if not kids:
        return None
    if len(kids) == 1:
        return dict(kids[0], bl=kids[0]["bl"] + n["bl"])
    return dict(n, kids=kids)


def fig_t(repo, out_png, commit=""):
    """a: the dodder part of SYN4's gene tree, branch order only, beside a drawing of what a lost copy would look
    like. b: SYN4's whole clade of the cohesin tree (gene_trees/panel_SYN), to scale; dashed where the support is
    under 80/95; squares where both sides of a node hold full-length copies of one genome. -> (figure, facts)"""
    from matplotlib.patches import Rectangle
    gt = os.path.join(repo, AN, "gene_trees", "panel_SYN")
    lab = pd.read_csv(os.path.join(gt, "labels.tsv"), sep="\t").set_index("label")
    mem = pd.read_csv(os.path.join(repo, AN, "panel", "members.tsv"), sep="\t")
    length = {(r["species"], r["gene"]): int(r["length"]) for _, r in mem[mem["unit"] == "SYN4"].iterrows()}
    lo = pd.read_csv(os.path.join(repo, AN, "panel", "loci.tsv"), sep="\t")
    place = {}
    for _, r in lo[(lo["unit"] == "SYN4") & lo["annotated_genes"].notna()].iterrows():
        for g in re.findall(r"([^\s,;]+)\(SYN4\)", r["annotated_genes"]):
            place[(r["species"], g)] = (r["contig"], r["start"] / 1e6)
    syn4, med = syn4_copies(repo)
    sub = lab[lab["unit"] == "SYN4"]
    gene = {x: (r["species"], r["gene"]) for x, r in sub.iterrows()}
    genes = {(sp, g): (L, gs) for sp, v in syn4.items() for L, gs in v[3] for g in gs}
    pieces = {(sp, g) for sp, v in syn4.items() for _, gs in v[3] if len(gs) > 1
              for g in sorted(gs, key=lambda q: -length[(sp, q)])[1:]}      # all but the longest piece of a split model
    frag = {k for k, (L, _) in genes.items() if L < 0.5 * med}
    whole = read_tree(open(os.path.join(gt, "panel_SYN.treefile")).read())
    in_tree = set(leaves(whole))
    wanted = {x for x in sub.index if gene[x] in genes}
    left_out = sorted(wanted - in_tree)      # members the tree program itself was not given (D. paradoxa's 114 aa)
    tree = clade_of(whole, wanted & in_tree)
    n_all = len(leaves(tree))
    tree = drop_tips(tree, {x for x in wanted if gene[x] in pieces})
    roles = pd.read_csv(os.path.join(repo, "config", "gene_scan.csv"))
    holo = set(roles.loc[roles["centromere"] == "holocentric", "species_id"])
    sl = syn4_loci(repo, syn4, med)          # the two loci of Figure 4b, from gene order
    drawn = sl[sl["in_gs"]].copy()
    seed = list(roles.loc[(roles["role"] == "holo") & (roles["transition"] == SEED_ORIGIN), "species_id"])
    drawn["locus"], _, _ = syn4_two_loci(repo, drawn, seed)
    locus = {(r["species"], g): int(r["locus"]) for _, r in drawn.iterrows() for g in str(r["gene"]).split("+")}

    def sp_of(t):
        return gene[t][0] if t in gene else "Arabidopsis_thaliana"

    def good(sup):
        m = re.match(r"([\d.]+)/([\d.]+)$", sup or "")
        return bool(m) and float(m.group(1)) >= 80 and float(m.group(2)) >= 95

    def doubled(n):
        """Genomes with a full-length copy on both sides of a node, and whether the tree is sure of it"""
        a, b = ({sp_of(t) for t in leaves(k) if t in gene and gene[t] not in frag} for k in (n["kids"][0], n["kids"][-1]))
        both = (a & b) - {"Arabidopsis_thaliana"}
        sure = good(n["sup"]) and all(not k["kids"] or good(k["sup"]) for k in n["kids"])
        return sorted(both), sure

    def order_kids(n):
        for k in n["kids"]:
            order_kids(k)
        n["kids"].sort(key=lambda k: (len(leaves(k)), leaves(k)[0]))

    order_kids(tree)
    rows = leaves(tree)
    dod = {"Cuscuta_campestris", "Cuscuta_epithymum", "Ipomoea_cairica"}
    case = [t for t in rows if sp_of(t) in dod]
    clade = clade_of(whole, set(case))

    step_a, rh = 0.19, 0.13
    head_a, cap_a, head_b, foot = 0.5, 0.58, 0.3, 0.5
    H = head_a + 5 * step_a + cap_a + head_b + len(rows) * rh + foot
    fig = plt.figure(figsize=(WIDTH_IN, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, WIDTH_IN)
    ax.set_ylim(0, H)
    ax.set_axis_off()

    def square(x, y, sure, z=6, ms=5.4):
        ax.plot(x, y, "s", ms=ms, mfc="black" if sure else "white", mec="black", mew=1.0, zorder=z)

    def elbow(x, ys, xk, oks, lw=1.1, reds=()):
        ax.plot([x, x], [min(ys), max(ys)], color=BRANCH, lw=lw, solid_capstyle="round", zorder=2)
        for q, (y, x2) in enumerate(zip(ys, xk)):
            dead = q in reds
            ax.plot([x, x2], [y, y], color="#b00020" if dead else BRANCH, lw=lw, zorder=2,
                    ls="-" if oks[q] and not dead else (0, (2.2, 1.4)))

    # ---- a, left: the real branch order of the five proteins
    ytop = H - head_a
    ax.text(0.03, H - 0.14, "a", fontsize=10, fontweight="bold", va="baseline")
    ax.text(0.19, H - 0.14, "Dodders: the second SYN4 copy arose inside $\\it{C. campestris}$; $\\it{C. epithymum}$ "
            "did not lose it", fontsize=9, va="baseline")
    ax.text(0.19, H - 0.36, "What the tree shows (real)", fontsize=8, va="baseline")
    ax.text(4.16, H - 0.36, "What a loss would look like (drawing)", fontsize=8, va="baseline")
    ax.add_patch(Rectangle((0.06, ytop - 5 * step_a - 0.01), 3.96, 5 * step_a + 0.05, fc="#fff3cf", ec="none", zorder=0))

    def depth(n):
        return 0 if not n["kids"] else 1 + max(depth(k) for k in n["kids"])

    order_a = []

    def order_case(n):           # the deepest part on top: C. campestris, C. epithymum, then Ipomoea
        for k in sorted(n["kids"], key=lambda k: (-depth(k), leaves(k)[0])):
            order_case(k)
        if not n["kids"]:
            order_a.append(n["name"])

    order_case(clade)
    ya = {t: ytop - (i + 0.5) * step_a for i, t in enumerate(order_a)}
    xt, xs = 1.85, 0.33
    sup_a = {}

    def draw_a(n):
        if not n["kids"]:
            return xt, ya[n["name"]]
        pts = [draw_a(k) for k in n["kids"]]
        x = xt - depth(n) * xs
        elbow(x, [p[1] for p in pts], [p[0] for p in pts], [not k["kids"] or good(k["sup"]) for k in n["kids"]])
        y = sum(p[1] for p in pts) / len(pts)
        both, sure = doubled(n)
        if both:
            square(x, y, sure)
        sup_a[tuple(sorted(leaves(n)))] = n["sup"]
        ax.text(x - 0.05, y + 0.025, n["sup"], ha="right", va="bottom", fontsize=7, zorder=7)
        return x, y

    x_root, y_root = draw_a(clade)
    ax.plot([x_root - 0.13, x_root], [y_root] * 2, color=BRANCH, lw=1.1, zorder=2)
    for t in order_a:
        sp, g = gene[t]
        c, mb = place[(sp, g)]
        ax.plot(xt + 0.09, ya[t], "o", ms=4.4, mfc=HOLO if sp in holo else "white", mec=HOLO if sp in holo else MONO_EDGE,
                mew=0.9)
        ax.text(xt + 0.17, ya[t] - 0.004, display_name(sp), va="center", fontsize=8, style="italic")
        ax.text(xt + 1.31, ya[t] - 0.004, f"{c}: {mb:.2f} Mb", va="center", fontsize=7, color=META)
    # ---- a, right: a drawing of a loss
    yr = [ytop - (i + 0.5) * step_a for i in range(4)]
    xd = 5.06
    elbow(xd - 0.45, yr[:2], [xd, xd], [True, True])
    elbow(xd - 0.45, yr[2:], [xd, xd], [True, True], reds=(1,))
    ym = [(yr[0] + yr[1]) / 2, (yr[2] + yr[3]) / 2]
    elbow(xd - 0.85, ym, [xd - 0.45] * 2, [True, True])
    square(xd - 0.85, sum(ym) / 2, True)
    ax.text(xd - 0.2, yr[3], "\u00d7", ha="center", va="center", fontsize=11, color="#b00020", zorder=6)
    for y, nm, sp, dead in zip(yr, ("C. campestris, copy 1", "C. epithymum, copy 1", "C. campestris, copy 2",
                                    "C. epithymum, copy 2: lost"), (0, 1, 0, 1), (0, 0, 0, 1)):
        ax.plot(xd + 0.09, y, "o", ms=4.4, mfc=HOLO if sp else "white", mec=HOLO if sp else MONO_EDGE, mew=0.9,
                alpha=0.35 if dead else 1)
        ax.text(xd + 0.17, y - 0.004, nm, va="center", fontsize=8, style="italic", color="#b00020" if dead else "black")
    yc = ytop - 5 * step_a - 0.07
    ax.text(0.06, yc, "The two $\\it{C. campestris}$ copies are each other\u2019s closest relatives, so they\n"
            "arose after the two dodders split. $\\it{Ipomoea}$\u2019s two lie side by side; if that\ndoubling were older "
            "(weak support), both dodders would lack the same copy.", fontsize=7, va="top", color=META, linespacing=1.25)
    ax.text(4.16, yc, "The doubling would be older than the split:\neach $\\it{C. campestris}$ copy would sit beside its\n"
            "own partner in $\\it{C. epithymum}$, one missing.", fontsize=7, va="top", color=META, linespacing=1.25)

    # ---- b: the whole clade, to scale
    yb0 = ytop - 5 * step_a - cap_a - head_b
    ax.text(0.03, yb0 + 0.12, "b", fontsize=10, fontweight="bold", va="baseline")
    ax.text(0.19, yb0 + 0.12, "All SYN4 proteins: the sundews\u2019 two groups are the two loci of Figure 4b", fontsize=9,
            va="baseline")
    y_of = {t: yb0 - (i + 0.5) * rh for i, t in enumerate(rows)}
    x0, scale, cap = 0.1, 7.6, 1.86
    ys_c = [y_of[t] for t in rows if t in case]
    ax.add_patch(Rectangle((0.06, min(ys_c) - rh / 2), 4.34, max(ys_c) - min(ys_c) + rh, fc="#fff3cf", ec="none", zorder=0))
    dup = []

    def draw(n, x, top=False):
        xe = x if top else min(x + n["bl"] * scale, cap)
        cut = not top and x + n["bl"] * scale > cap
        if not n["kids"]:
            y = y_of[n["name"]]
        else:
            ys = [draw(k, xe) for k in n["kids"]]
            y = (ys[0] + ys[-1]) / 2
            ax.plot([xe, xe], [min(ys), max(ys)], color=BRANCH, lw=0.9, solid_capstyle="round", zorder=2)
            both, sure = doubled(n)
            if both:
                square(xe, y, sure, ms=4.4)
                dup.append((n["sup"], both, sure, len(leaves(n))))
        weak = bool(n["kids"]) and not top and not good(n["sup"])
        ax.plot([x, xe], [y, y], color=BRANCH, lw=0.9, zorder=2, ls=(0, (1.6, 1.1)) if weak else "-")
        if cut:
            for d in (-0.02, 0.02):
                ax.plot([xe - 0.1 + d - 0.012, xe - 0.1 + d + 0.012], [y - 0.03, y + 0.03], color=BRANCH, lw=0.8, zorder=3)
        return y

    draw(tree, x0, top=True)
    xn, xc, xl = cap + 0.1, 3.58, 4.05
    for t in rows:
        y, sp = y_of[t], sp_of(t)
        ax.plot(xn, y, "o", ms=4.0, mfc=HOLO if sp in holo else "white", mec=HOLO if sp in holo else MONO_EDGE, mew=0.9,
                zorder=3)
        name = display_name(sp)
        ax.text(xn + 0.07, y - 0.004, name + (" (fragment)" if t in gene and gene[t] in frag else ""), va="center",
                fontsize=7, style="italic")
        if t not in gene:
            continue
        key = gene[t]
        c = chr_label(place[key][0]) if key in place else chr_label(key[1].rsplit("-g", 1)[0]) if "-g" in key[1] else ""
        if not c or re.match(r"g\d", c):
            hit = drawn[(drawn["species"] == sp) & (drawn["gene"] == key[1])]
            c = chr_label(hit["chr"].iloc[0]) if len(hit) else ""
        ax.text(xc, y - 0.004, c, va="center", fontsize=7, color=META)
        if locus.get(key):
            ax.text(xl, y - 0.004, f"locus {locus[key]}", va="center", fontsize=7, color=LOCUS_COL[locus[key]])
    # the key, to the right of the monocots and rosids
    kx, ky = 4.56, yb0 - 0.06
    for i, (kind, text) in enumerate((("sure", "doubling, well supported"), ("open", "doubling, its age is unclear"),
                                      ("weak", "support under 80/95: order unsure"), ("holo", "holocentric"),
                                      ("mono", "monocentric"), ("case", "the part in a"), ("bar", "0.05 changes per site"))):
        y = ky - i * 0.155
        if kind in ("sure", "open"):
            square(kx + 0.1, y, kind == "sure")
        elif kind == "weak":
            ax.plot([kx, kx + 0.2], [y, y], color=BRANCH, lw=1.0, ls=(0, (1.6, 1.1)))
        elif kind in ("holo", "mono"):
            ax.plot(kx + 0.1, y, "o", ms=4.4, mfc=HOLO if kind == "holo" else "white",
                    mec=HOLO if kind == "holo" else MONO_EDGE, mew=0.9)
        elif kind == "case":
            ax.add_patch(Rectangle((kx, y - 0.045), 0.2, 0.09, fc="#fff3cf", ec="none"))
        else:
            ax.plot([kx, kx + 0.05 * scale], [y, y], color="black", lw=1.0)
        ax.text(kx + (0.05 * scale + 0.07 if kind == "bar" else 0.27), y - 0.004, text, va="center", fontsize=7)
    sund = [t for t in rows if t in gene and sp_of(t).startswith("Drosera")]

    def group_sup(k):
        """Support of the smallest clade holding every full-length copy at locus k of the four sundews with both loci
        or only locus 1 (D. regia left out: its full-length copy sits with Dionaea)"""
        want = {t for t in sund if locus.get(gene[t]) == k and gene[t] not in frag and sp_of(t) != "Drosera_regia"}
        best = None

        def walk(n):
            nonlocal best
            if want <= set(leaves(n)):
                best = n
                for q in n["kids"]:
                    walk(q)

        walk(tree)
        inside = {t for t in leaves(best) if gene[t] not in frag}
        if inside != want:
            raise SystemExit(f"SYN4 tree: locus {k} is no clade, it also holds {sorted(inside - want)}")
        return best["sup"]

    ax.text(kx, max(y_of[t] for t in sund) + rh / 2,
            "The full-length copies of $\\it{D. binata}$,\n$\\it{D. capensis}$, $\\it{D. paradoxa}$ and "
            "$\\it{D. scorpioides}$\nfall into two groups (support " + group_sup(1) + " and\n" + group_sup(2) +
            "), and these are the two loci that\ngene order gives in Figure 4b. $\\it{D. binata}$ and\n"
            "$\\it{D. capensis}$ have both, so the doubling is\nolder than their split. Whether it is also older\n"
            "than the split from $\\it{Dionaea}$ stays open.", fontsize=7, va="top", color=META, linespacing=1.3)
    notes = (
        f"Real data: {n_all} SYN4 proteins of 21 genomes and Arabidopsis, rooted with SYN3; numbers are SH-aLRT / "
        "ultrafast bootstrap. Square: both sides of the node hold a full-length copy of one genome. // : branch cut. "
        "Nepenthes\u2019 split gene model is drawn once. Left out: D. paradoxa\u2019s fragments, too short or not "
        "annotated. gene_trees/panel_SYN/" + (f"; commit {commit}." if commit else "."))
    ax.text(0.03, foot - 0.1, "\n".join(textwrap.wrap(notes, 128)), va="top", ha="left", fontsize=7, color=META,
            linespacing=1.2)
    fig.savefig(out_png)
    groups = {t: (gene[t], locus.get(gene[t], 0)) for t in sund}
    return fig, dict(rows=rows, n_all=n_all, dup=dup, left_out=left_out, sup_a=sup_a, groups=groups, tree=tree)


# ---------------------------------------------------------------- facts sheet
def write_facts(repo, out_md, sw, grid, info, chk, commit="", tree=None):
    """tac_facts.md: every number on the figures, with the file it comes from, for writing the legends."""
    import numpy as np
    roles = pd.read_csv(os.path.join(repo, "config", "gene_scan.csv"))
    own = set(pd.read_csv(os.path.join(repo, "config", "species.csv"))["species_id"]) & set(roles["species_id"])
    cx = pd.read_csv(os.path.join(repo, AN, "sets", "complex_tests.tsv"), sep="\t")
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

    w("## Figure 2, the genome-wide tests")
    w("Question: are the same gene families hit each time a lineage becomes holocentric? For every subset of the 7 "
      "origins, swap which branch is called holocentric and which monocentric; with the real labels that makes "
      "2^7 = 128 labellings, each scored alike. expected = the median of the 127 swaps. p = share of the 128 that "
      "score at least as high as the real labels. A signal needed p = 1/128 (the real labels above all 127 swaps), "
      "fixed before the counts.")
    w(f"- Checked, {sum(c.startswith('ok') for c in checks)} of {len(checks)}: every real score and p equals "
      "main/tiers.tsv, copies/copy_tiers.tsv, copies_noT3T4/copy_tiers.tsv or sets/complex_tests.tsv, and panel c "
      "draws as many hits as the test counts")
    w("")
    w("Panel a (open circle = all origins swapped, i.e. the changes on the monocentric sisters):")
    w("")
    w("| test | counted | labellings | real | expected | range of the swaps | p | all swapped | p of that |")
    w("|---|---|---|---|---|---|---|---|---|")
    for key, label, rule, _ticks, _h, _sub in FIG2_ROWS:
        v = np.asarray(scores[key])
        s = v[1:]
        w(f"| {label} | {' '.join(rule.split())} | {len(v)} | {int(v[0])} | {float(np.median(s)):g} | "
          f"{int(s.min())}-{int(s.max())} | {fmt_p(stored[key])} | {int(v[-1])} | "
          f"{fmt_p(rank_of(v, len(v) - 1) / len(v))} |")
    w(f"- Complexes: the calls of Figure 3. sets/complex_tests.tsv holds {int(scores['complexes'][0])} "
      f"(p {fmt_p(stored['complexes'])}) from the calls of 18 December, whose set of hits differs: it has SGO in Luzula "
      "and Survivin-like in C. epithymum, both found since, and lacks KNL2 in C. epithymum, then left open for an "
      "assembly gap.")
    wr = stored["wrong"]
    need = {t: k for t, k in wr["needed"].items() if k}
    w(f"- Complexes, if calls are wrong (wrong_calls()): changing any one call leaves p between {wr['single'][0]:.2f} and "
      f"{wr['single'][1]:.2f} ({wr['single'][2]} changes tried). With every unclear gene counted as missing: "
      f"{wr['unclear'][0]} against {wr['unclear'][1]:g} expected, p {fmt_p(wr['unclear'][2])}. The real labels beat every "
      "swap only if each origin has more complexes hit on its holocentric than on its monocentric side; from these calls "
      f"that takes at least {wr['at_least']} changed calls, in {len(need)} origins ("
      + ", ".join(f"{t} {k}" for t, k in need.items()) + ").")
    w("- The other four rows come from orthogroups and gene counts of whole genomes; they do not use these calls.")
    w("")
    fam, fewer, shared = stored["family"], stored["fewer|families"], stored["fewer|shared"]
    both34 = [f for f, o in fewer if "T3" in o and "T4" in o]
    w(f"Panel b (copies/, gene counts): family {fam['name']}, hit at {', '.join(fam['origins'])}; copies: "
      + ", ".join(f"{k} {n}" for k, n in fam["copies"].items()) + ".")
    w(f"- The {len(fewer)} families with fewer copies, per origin: "
      + ", ".join(f"{t} {sum(t in o for _f, o in fewer)}" for t in ("T2", "T3", "T4", "T5", "T6", "T7", "T8"))
      + f". At T3 or T4 {sum('T3' in o or 'T4' in o for _f, o in fewer)}, at both {len(both34)}; if T3 and T4 counted "
      f"once, {sum(len(o) - ('T3' in o and 'T4' in o) >= 3 for _f, o in fewer)} would still reach 3 origins.")
    w("- T3 and T4 have the same sister (Juncus) and the same outgroup (rice) in the copy scan. In "
      f"{shared['holo']} of the {len(both34)} families at both, Chionographis and Chamaelirium have a number nearer to "
      f"the low one of the T3 and T4 holocentrics, in {shared['compared']} nearer to that of Juncus and rice, in "
      f"{shared['absent']} no copy. From gene counts, not from gene trees.")
    w("")
    w("Panel c (the calls of Figure 3; a hit = one complex with a gene missing in every genome of one side and present "
      "on the other):")
    w("")
    w("| origin | missing on the holocentric side | missing on the monocentric side |")
    w("|---|---|---|")
    word = {"hit": "hit", "unclear": "unclear, not counted", "both": "missing on both sides"}
    for t in stored["losses"]["origins"]:
        w(f"| {t} | " + " | ".join("; ".join(f"{g_} ({c_}: {word[k]})" for g_, k, c_ in stored["losses"][side][t])
                                   or "none" for side in ("holo", "mono")) + " |")
    cen = roles.set_index("species_id")["centromere"]
    load = [u for u in dict.fromkeys(grid["unit"]) if (grid.loc[grid["unit"] == u, "complex"] == "CENH3 loading").all()]
    for u in load:
        sub = grid[grid["unit"] == u]
        gone = sub.loc[sub["state"] == "missing", "species"]
        n_h, n_m = (sum(cen[s] == c for s in gone) for c in ("holocentric", "monocentric"))
        w(f"- {u} (CENH3 loading): missing in {n_h} of {int((cen == 'holocentric').sum())} holocentric and {n_m} of "
          f"{int((cen == 'monocentric').sum())} monocentric genomes (the states of Figure 3)")
    w("")
    w("For the text, not on the figure. Rate-adjusted versions: a family counts only where its holocentric hits are "
      "unlikely at each branch's own genome-wide rate (p_family below the threshold):")
    w("")
    w("| test | families | threshold | labellings | real | swaps median | swaps max | p |")
    w("|---|---|---|---|---|---|---|---|")
    for key in sorted(k for k in scores if "|" in k):
        v = scores[key]
        parts = key.split("|")
        run = "" if len(parts) < 4 or parts[3] == "all7" else " (without T3 and T4)"
        w(f"| {parts[0]}{run} | {parts[1]} | p_family \u2264 {parts[2]} | {len(v)} | {int(v[0])} | "
          f"{np.median(v[1:]):.0f} | {int(v[1:].max())} | {fmt_p(stored[key])} |")
    fams = stored["decrease|families"]
    low = "decrease|conserved_in_mono|0.001|"
    w("- The lowest p of any test: fewer copies, rate-adjusted, in families kept by all but at most 1 monocentric "
      f"genome, p = {fmt_p(stored[low + 'all7'])}. Of its {len(fams)} families "
      f"{sum('T3' in f or 'T4' in f for f in fams)} change at T3 or T4, {sum('T3' in f and 'T4' in f for f in fams)} at "
      f"both; without T3 and T4 p = {fmt_p(stored[low + 'noT3T4'])} over 32 labellings.")
    w("")
    w("Complexes one by one, as stored (sets/complex_tests.tsv; holocentric-side losses; expected from each branch's "
      f"own genome-wide loss rate, {stored['complexes|expected']:.2f} in all):")
    w("")
    w("| complex | genes | observed | expected | lost at | p (swaps) | p (rate-adjusted) |")
    w("|---|---|---|---|---|---|---|")
    for _, r in cx.iterrows():
        lost = r["holo_loss_in"] if pd.notna(r["holo_loss_in"]) else ""
        w(f"| {r['complex']} | {int(r['genes'])} | {int(r['transitions_with_holo_loss'])} | "
          f"{r['expected_from_rates']:.2f} | {lost} | {fmt_p(r['p_raw'])} | {fmt_p(r['p_rate_adjusted'])} |")
    w("- From December's calls: CPC at T8 (Survivin-like) and shugoshin at T3 (SGO) are no losses any more.")
    w("")

    sh = grid[~grid["unit"].isin(LEFT_OUT)]
    n_of = sh["state"].value_counts().to_dict()
    w(f"## Figure 3, the centromere panel: {sh['unit'].nunique()} genes in {sh['species'].nunique()} genomes "
      f"({', '.join(LEFT_OUT)} was tested too and is left out; its calls are at the end)")
    w(f"- {len(sh)} genome x gene pairs: present {n_of.get('present', 0)}, missing {n_of.get('missing', 0)}, unclear "
      f"{n_of.get('unclear', 0)}. Found by: "
      + ", ".join(f"{k} {v}" for k, v in sh.loc[sh["state"] == "present", "step"].value_counts().items()))
    w("- present: the protein search found it, or its place between its neighbours holds it, or a gene tree, a published "
      "protein or an antibody signal shows it. missing: no copy, or only a dead fragment, and a second, independent "
      "method agrees (its place is empty and free of gaps; the paper on that species reports the loss; for KNL2 the "
      "family profile hits no sequence of the genome). unclear: nothing found but an assembly gap at its place, or the "
      "gene is there with a frameshift or a stop codon in it.")
    w("- This rule was made on 1 January 2027, after the results were known. It replaces the calls of 18 December "
      "(sets/final_calls.tsv) in Figures 2 and 3.")
    gone = sh[sh["state"] == "missing"]
    w(f"- Never missing: {sh['unit'].nunique() - gone['unit'].nunique()} of {sh['unit'].nunique()} genes. Missing: "
      + "; ".join(f"{u} in {len(d)} ({', '.join(display_name(x) for x in d['species'])})"
                  for u, d in gone.groupby("unit", sort=False)))
    for c, lab in (("holocentric", "holocentric"), ("monocentric", "monocentric")):
        sub = sh[sh["species"].map(cen) == c]
        ng = sub["species"].nunique()
        w(f"- Shortened (50-90% of the relatives' protein) in the {ng} {lab} genomes: {int((sub['form'] == 'shortened').sum())} "
          f"({(sub['form'] == 'shortened').sum() / ng:.1f} each); new start: {int((sub['form'] == 'new start').sum())}")
    w("")
    w("| genome | gene | complex | call | assembly gap | called on 18 Dec | why |")
    w("|---|---|---|---|---|---|---|")
    for _, r in sh[sh["state"] != "present"].iterrows():
        w(f"| {display_name(r['species'])} | {r['unit']} | {r['complex']} | {r['state']} | {'N' if r['gap'] else ''} | "
          f"{r['called_18dec']} | {r['why']} |")
    w("")
    w("Present, but not by the protein search:")
    for _, r in sh[(sh["state"] == "present") & (sh["step"] != "protein search")].iterrows():
        w(f"- {display_name(r['species'])} {r['unit']} ({r['step']}; on 18 Dec {r['called_18dec']}): {r['why']}")
    w("")
    w("Shortened or with a new start:")
    for sp, d in sh[sh["form"].isin(("shortened", "new start"))].groupby("species", sort=False):
        w(f"- {display_name(sp)}: " + ", ".join(f"{r['unit']}" + (" (new start)" if r["form"] == "new start" else "")
                                                for _, r in d.iterrows()))
    for u in ("CENH3", "SYN4"):
        sub = grid[(grid["unit"] == u) & grid["copies"].notna()]
        w(f"- {u} intact copies: " + ", ".join(f"{display_name(s)} {int(c)}" for s, c in zip(sub["species"],
                                                                                          sub["copies"])))
    w("- Overlapping dots: two SYN4 copies that are each other's closest relatives in the tree, or neighbours on one "
      "sequence (Ipomoea's two); two CENH3 copies in a genome that carries most genes twice (D. regia, D. capensis, "
      "C. campestris; panel/gate.tsv, no CENH3 tree).")
    out_ = grid[grid["unit"].isin(LEFT_OUT) & (grid["state"] != "present")]
    w(f"- {', '.join(LEFT_OUT)}, not drawn: " + "; ".join(f"{display_name(r['species'])} {r['state']} ({r['why']})"
                                                         for _, r in out_.iterrows()))
    w("")

    w("## Figure S, how the calls were made and the check against the papers")
    w(f"- a: the protein search found {chk['found']} of {chk['cells']}; of the other {len(chk['rest'])}: "
      + ", ".join(f"{k} {v}" for k, v in chk["rest"]["state"].value_counts().items()))
    w(f"- b: {chk['controls']} published calls (Neumann 2023: C. epithymum, C. campestris; Kuo 2025: Chionographis, "
      f"Chamaelirium). The search alone: {chk['change'][0]} of {chk['change'][1]} reported changes and {chk['there'][0]} of "
      f"{chk['there'][1]} genes reported present; missed: {', '.join(chk['missed'])}, and Borealin's new start in "
      "Chionographis (assembly gap). Not a blind test: the search was adjusted on these calls.")
    w("- MPS1 is no control: the papers' MPS1 is MULTIPOLAR SPINDLE 1 (AT5G57880, UniProt F4KDF5), the panel's the "
      "checkpoint kinase (AT1G77720). Survivin is none in Cuscuta: Neumann 2023 did not test it.")
    w("- c: share of the relatives' protein left in C. epithymum, ours / Neumann 2023's own proteins: "
      + ", ".join(f"{u} {chk['ours'][u]:.2f} / {chk['theirs'][u]:.2f}" for u in sorted(chk["ours"],
                                                                                     key=lambda q: chk["theirs"][q]))
      + f"; every other gene of their set keeps at least {chk['other']:.2f}.")
    od = chk["outside"]
    w("- d: the genes called missing outside KNL2, and Survivin-like, in published protein sets (UniProt, read on "
      "1 January 2027; config/gene_scan_outside_check.csv with every accession). Found = a protein of the gene's Pfam "
      "family whose closest relative among Arabidopsis' proteins of that family is that gene (local alignment, "
      "BLOSUM62).")
    for u, d in od.groupby("unit", sort=False):
        yes, no = (", ".join(d.loc[(d["found"] > 0) == v, "species"]) or "none" for v in (True, False))
        w(f"  - {u}: found in {yes}; not found in {no}")
    w("  - This check corrected one call: Survivin-like in C. epithymum had been called missing. C. campestris and "
      "Ipomoea have no gene model of it, so the search had only distant queries, and the gene is not at its old place. "
      "It was the only missing call without a query from a near relative; KNL2 has its profile instead.")
    w("  - Rice's BUB3.3, found by our search, is not in UniProt's WD40 list: the check can miss a gene, so a 'not "
      "found' counts only beside the search and the empty place. KNL2 cannot be checked this way: its SANTA family "
      "lists no protein for C. campestris either, which has KNL2 (Neumann 2023).")
    op = pd.read_csv(os.path.join(repo, "config", "gene_scan_outside_present.csv")).fillna("")
    st_of = {(display_name(r["species"]), r["unit"]): r["state"] for _, r in grid.iterrows()}
    agree = sum((r["found"] > 0) == (st_of[(r["species"], r["unit"])] == "present") for _, r in op.iterrows())
    w(f"- Not drawn: the same look-up for {op['unit'].nunique()} genes called present ("
      + ", ".join(dict.fromkeys(op["unit"])) + f") in {', '.join(dict.fromkeys(op['species']))} "
      f"(config/gene_scan_outside_present.csv): {int((op['found'] > 0).sum())} of {len(op)} found, {agree} as called. "
      "CAP-G in R. breviuscula could not be looked up (no list). INCENP and MAD1 are no test: the lists miss proteins of "
      "them that Neumann 2023 reports.")
    for _, r in op[op["note"] != ""].iterrows():
        w(f"  - {r['unit']} in {r['species']}, {int(r['found'])} protein{'s' if r['found'] > 1 else ''} ("
          + ", ".join(x.split(" ")[0] for x in r["proteins"].split("; ")) + f"): {r['note']}")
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
    if tree:
        w("")
        w("## Figure T, the SYN4 gene tree (gene_trees/panel_SYN/)")
        w(f"- {tree['n_all']} SYN4 proteins of 21 genomes and Arabidopsis; left out of the tree: "
          + ", ".join(tree["left_out"]) + " (114 aa) and D. paradoxa's fragment without a gene model.")
        w("- The dodder part, support (SH-aLRT / ultrafast bootstrap) of each group: "
          + "; ".join(f"{' + '.join(x.split('__SYN4')[0] for x in k)}: {v}" for k, v in tree["sup_a"].items()))
        w("- Doublings (a full-length copy of one genome on both sides of a node): "
          + "; ".join(f"{', '.join(display_name(x) for x in b)} {s_}{'' if sure else ' (age unclear)'}"
                      for s_, b, sure, _n in tree["dup"]))
        w("- The sundew copies by tree and by gene order: " + "; ".join(
            f"{display_name(sp)} {g_} locus {k}" for (sp, g_), k in tree["groups"].values()))
    with open(out_md, "w") as fh:
        fh.write("\n".join(L) + "\n")
    return out_md


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--repo", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--figs", default="1,2,3,4,S,T")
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
    if "S" in figs:
        f, chk = fig_s(a.repo, os.path.join(a.out, "figS_profile_check.png"), a.commit)
        plt.close(f)
        print(f"written: {os.path.join(a.out, 'figS_profile_check.png')}")
        made["S"] = chk
    if "4" in figs:
        f, info = fig4(a.repo, os.path.join(a.out, "fig4_droseraceae.png"), a.commit)
        plt.close(f)
        info["drawn"].drop(columns=["how"]).to_csv(os.path.join(a.out, "fig4_syn4_loci.tsv"), sep="\t", index=False)
        print(f"written: {os.path.join(a.out, 'fig4_droseraceae.png')}, fig4_syn4_loci.tsv")
        made["4"] = info
    if "T" in figs:
        f, made["T"] = fig_t(a.repo, os.path.join(a.out, "figT_syn4_tree.png"), a.commit)
        plt.close(f)
        print(f"written: {os.path.join(a.out, 'figT_syn4_tree.png')}")
    if {"2", "3", "4", "S"} <= set(made):
        md = write_facts(a.repo, os.path.join(a.out, "tac_facts.md"), made["2"], made["3"], made["4"], made["S"],
                         a.commit, made.get("T"))
        print(f"written: {md}")


if __name__ == "__main__":
    main()
