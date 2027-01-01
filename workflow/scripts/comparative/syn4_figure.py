"""Figure 5, SYN4 in the Droseraceae. a: the copies each genome has left; b: the tree of the full-length proteins,
built here (MAFFT L-INS-i, IQ-TREE 3); c: the 20 genes on either side of each copy. Blue = A or A', red = B: what the
phasing (DR35_copies.csv) says of most of the 11 phased genes nearest to the copy. The rest comes from the gene scan's
tables through tac_figures.py. Writes fig5_syn4.png, fig5_syn4.csv and the tree (gene_trees/syn4_droseraceae/)."""
import os
import re
import subprocess
import sys
import numpy as np
import pandas as pd
import tac_figures as tf
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Rectangle

BINS = "/netscratch/dep_mercier/grp_marques/Aaryan/micromamba_envs/phylo/bin/"
PHASED = "results/comparative/subgenome_prototype/DR/out/DR35_copies.csv"
OUT, GT = tf.AN + "/tac_figures/", tf.AN + "/gene_trees/"
BLUE, RED, GREY = "#2166ac", "#b2182b", "#7a7a7a"
NEP = "Nepenthes_gracilis"
COL = {"A": BLUE, "Ap": BLUE, "A?": BLUE, "B": RED, "": GREY}


def short(sp):
    return sp.replace("Drosera_", "D. ") if sp.startswith("Dros") else sp.split("_")[0]


def subgenome(r, phased):
    """A, Ap (A'), A? (A or A', open) or B, and the vote, for one copy"""
    if r["species"] == NEP:
        return "", ""
    v = phased[(phased["genome"] == r["species"]) & (phased["chr"] == r["chr"])]
    v = v.loc[(v["mb"] - (r["start"] + r["end"]) / 2e6).abs().sort_values().index[:11]]
    lab = v["label"].mode().iloc[0]
    line = [x.rsplit("_", 1)[1] for x in v.loc[v["label"] == lab, "sub"].dropna()]
    vote = f"{lab} {(v['label'] == lab).sum()} of {len(v)}"
    return (max(sorted(set(line)), key=line.count) if line else {"A": "A?"}.get(lab, lab)), vote


def small_tree(names):
    """The proteins in names, aligned and treed alone -> (tree, number of sites, model)"""
    d = GT + "syn4_droseraceae/"
    os.makedirs(d, exist_ok=True)
    seq = {x.split()[0]: "".join(x.split("\n")[1:]) for x in open(GT + "panel_SYN/input.faa").read().split(">")[1:]}
    with open(d + "input.faa", "w") as f:
        f.writelines(f">{t}\n{seq[t]}\n" for t in names)
    with open(d + "aln.faa", "w") as f, open(d + "mafft.log", "w") as e:
        subprocess.run([BINS + "mafft", "--localpair", "--maxiterate", "1000", d + "input.faa"], stdout=f, stderr=e,
                       check=True)
    subprocess.run([BINS + "iqtree3", "-s", d + "aln.faa", "--prefix", d + "syn4", "-m", "MFP", "-B", "1000", "--bnni",
                    "--alrt", "1000", "--seed", "1", "-T", "AUTO", "--threads-max", "4", "-redo", "--quiet"], check=True)
    log = open(d + "syn4.iqtree").read()
    return (tf.read_tree(open(d + "syn4.treefile").read()), re.search(r"with (\d+) amino", log).group(1),
            re.search(r"according to BIC: (\S+)", log).group(1))


def support(n):
    return [float(v) for v in n["sup"].split("/")] if n["kids"] and "/" in n["sup"] else [100, 100]


def tidy(n):
    """A branch that neither support measure backs (under 80 and under 95) is closed up"""
    kids = []
    for k in map(tidy, n["kids"]):
        s = support(k)
        kids += [dict(q, bl=q["bl"] + k["bl"]) for q in k["kids"]] if s[0] < 80 and s[1] < 95 else [k]
    return dict(n, kids=kids)


def figure(commit):
    syn4, med = tf.syn4_copies(".")
    every = tf.syn4_loci(".", syn4, med)
    d = every[every["in_gs"]].reset_index(drop=True)    # Nepenthes' second copy is not in GENESPACE
    phased = pd.read_csv(PHASED).dropna(subset=["label"])
    d["part"], d["vote"] = zip(*[subgenome(r, phased) for _, r in d.iterrows()])
    win, mid = tf.syn4_windows(".", d, 20)
    og = {i: set(w.loc[~w["is_syn4"], "og"].dropna()) for i, w in win.items()}
    d["drawn"] = [any(len(og[i] & og[j]) >= 5 for j in d.index[d["species"] != d.loc[i, "species"]]) for i in d.index]
    aside, d = d[~d["drawn"]], d[d["drawn"]]            # a fragment that lies among other genes
    roles = pd.read_csv("config/gene_scan.csv")
    holo = set(roles.loc[roles["centromere"] == "holocentric", "species_id"])
    origin = dict(roles.loc[roles["role"] == "holo", ["species_id", "transition"]].values)
    tree = tf.prune(tf.parse_newick(open("config/gene_scan_species_tree.txt").read()), set(tf.DROS7))
    depth, order, place = tf.layout(tree)
    W, H, top, rh, rw = tf.WIDTH_IN, 7.45, 6.92, 0.36, 0.52
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, W), ylim=(0, H))
    ax.set_axis_off()

    def write(x, y, s, size=7, **k):
        ax.text(x, y, s, fontsize=size, **{"va": "center", **k})

    def head(x, y, a, s):
        write(x, y, a, 10, fontweight="bold")
        write(x + 0.16, y, s, 9)

    def dot(x, y, r, ms=10):
        c = COL[r["part"]]
        ax.plot(x, y, "o", ms=ms, mfc=c if r["intact"] else "white", mec=c, mew=1.3, zorder=6)
        write(x, y - 0.006, r["part"].replace("Ap", "A\u2032"), ha="center", fontweight="bold", zorder=7,
              color="white" if r["intact"] else c)

    def band(x, y, w, h):
        ax.add_patch(Rectangle((x, y - h / 2), w, h, fc=tf.BAND, ec="none", zorder=0))

    # ---- a: the copies that are left
    kept = [{COL[r["part"]] for _, r in d.iterrows() if r["intact"] and origin.get(r["species"]) == t} for t in ("T6", "T7")]
    apart = kept in ([{RED}, {BLUE}], [{BLUE}, {RED}])
    head(0.03, top + 0.42, "a", "Holocentric lineages kept different copies" if apart else "The copies that are left")
    tf.draw_tree(ax, tree, place, depth, holo, origin, 0.05, 0.55, lambda i: top - (i + 0.5) * rh)
    write(1.98, top + 0.1, "A copy", 8, ha="center", color=BLUE, fontweight="bold")
    write(2.6, top + 0.1, "B copy", 8, ha="center", color=RED, fontweight="bold")
    for i, sp in enumerate(order):
        y = top - (i + 0.5) * rh
        if sp in holo:
            band(0.57, y, 2.42, rh)
        write(0.64, y, short(sp), 8, style="italic")
        for c, x in ((BLUE, 1.98), (RED, 2.6), (GREY, 2.29)):
            k = [r for _, r in d[d["species"] == sp].iterrows() if COL[r["part"]] == c]
            for q, r in enumerate(k):
                dot(x + (q - (len(k) - 1) / 2) * 0.24, y, r)
    yk = top - 7 * rh - 0.16
    for x, c, s in ((0.66, "black", "full length"), (1.5, "white", "fragment")):
        ax.plot(x, yk, "o", ms=7, mfc=c, mec="black", mew=1.2)
        write(x + 0.1, yk, s)
    band(2.2, yk, 0.14, 0.13)
    write(2.39, yk, "holocentric", color=tf.HOLO)

    # ---- b: the tree of the full-length proteins, rooted with Nepenthes
    lab = pd.read_csv(GT + "panel_SYN/labels.tsv", sep="\t")
    lab = {(r["species"], r["gene"]): r["label"] for _, r in lab.iterrows()}
    part = dict(zip(d["gene"], d["part"]))
    tip = {lab[r["species"], r["gene"]]: (r["species"], r["gene"].split("-")[0] if r["species"] == NEP else r["chr"],
                                          COL[part.get(r["gene"], "")])
           for _, r in every.iterrows() if r["intact"] and "+" not in r["gene"]}
    whole, sites, model = small_tree(sorted(tip))
    clade = tf.clade_of(whole, {t for t in tip if tip[t][0] != NEP})

    def kind(n):
        s = {tip[t][2] for t in tf.leaves(n)}
        return s.pop() if len(s) == 1 else tf.BRANCH

    def find(n, c):                         # the clade that holds all copies of one colour and nothing else
        if kind(n) == c:
            return n if len(tf.leaves(n)) == sum(x[2] == c for x in tip.values()) else None
        return next((g for g in (find(k, c) for k in n["kids"]) if g), None)

    split = [find(clade, c) for c in (BLUE, RED)]
    print(f"tree: {len(tip)} proteins, {sites} sites, {model}; " + "; ".join(
        f"{s} copies " + (f"one group, support {g['sup']}" if g else "not one group") for s, g in zip("AB", split)))
    good = all(split) and all(support(g)[0] >= 80 or support(g)[1] >= 95 for g in split)
    head(3.2, top + 0.42, "b", "Gene tree: one split, A from B" if good else "Gene tree of the full-length copies")
    clade = tidy(clade)

    def sort(n):
        for k in n["kids"]:
            sort(k)
        n["kids"].sort(key=lambda k: np.mean([tip[x][2] == RED for x in tf.leaves(k)]))

    def reach(n):
        return n["bl"] + max((reach(k) for k in n["kids"]), default=0)

    sort(clade)
    nep = next(t for t in tip if tip[t][0] == NEP)
    rows = [nep] + tf.leaves(clade)
    yb = {t: top + 0.06 - (i + 0.5) * 7 * rh / len(rows) for i, t in enumerate(rows)}
    x0, x1 = 3.6, 5.0
    scale = (x1 - x0 - 0.25) / (reach(clade) - clade["bl"])

    def branch(n, x, xe, parent=None):
        c, kids, s = kind(n), n["kids"], support(n)
        ys = [branch(k, xe, xe + max(k["bl"] * scale, 0.02), n) for k in kids]
        y = (ys[0] + ys[-1]) / 2 if kids else yb[n["name"]]
        ax.plot([xe, xe], [ys[0], ys[-1]] if kids else [y, y], color=c, lw=1.1, zorder=3)
        ax.plot([x, xe], [y, y], color=c, lw=1.1, zorder=3, ls=(0, (1.8, 1.1)) if parent and (s[0] < 80 or s[1] < 95) else "-")
        if parent and kids and (c == tf.BRANCH or c != kind(parent)):
            low = parent["kids"][-1] is n
            write(xe - 0.03, y + (-0.03 if low else 0.02), n["sup"], ha="right", va="top" if low else "bottom", color=c)
        return y

    y = branch(clade, x0, x0 + 0.25)
    ax.plot([x0, x0], [yb[nep], y], color=tf.BRANCH, lw=1.1, zorder=3)
    ax.plot([x0, x1], [yb[nep]] * 2, color=GREY, lw=1.1, zorder=3)
    write(x1 - 0.12, yb[nep], "//", 8, ha="center", color=GREY)
    for t in rows:
        sp, ch, c = tip[t]
        ax.plot(x1 + 0.1, yb[t], "o", ms=4.2, mfc=tf.HOLO if sp in holo else "white",
                mec=tf.HOLO if sp in holo else tf.MONO_EDGE, mew=0.9)
        write(x1 + 0.18, yb[t], "$\\it{" + short(sp).replace(" ", "\\,") + "}$ " + tf.chr_label(ch), color=c)
    bar = next(b for b in (0.1, 0.05, 0.02, 0.01, 0.005, 0.002) if b * scale < 0.6)
    ax.plot([x0, x0 + bar * scale], [yk, yk], color="black", lw=1)
    write(x0 + bar * scale + 0.06, yk, f"{bar} changes per site")

    # ---- c: the genes around every copy, A left, B right; A is joined with A and B with B
    topc, pitch = yk - 0.56, 0.0262
    head(0.03, topc + 0.2, "c", "The 20 genes on either side of each copy")
    xc, xg, yc = {}, {}, {}
    for i, sp in enumerate(order):
        y = topc - (i + 0.5) * rw
        if sp in holo:
            band(0.03, y, 6.42, rw)
        write(0.1, y, short(sp), 8, style="italic")
        for c, x in ((BLUE, 2.62), (RED, 5.0), (GREY, 3.81)):
            k = [j for j in d.index[d["species"] == sp] if COL[d.loc[j, "part"]] == c]
            for q, j in enumerate(k):
                xc[j], yc[j] = x + (q - (len(k) - 1) / 2) * 1.2, y
                up = [u for u in xg if i and d.loc[u, "species"] == order[i - 1] and COL[d.loc[u, "part"]] in (c, GREY)
                      and len(og[u] & og[j]) >= 5]
                w, turn, seg = win[j], 1, {}
                for u in sorted(up, key=lambda u: len(og[u] & og[j])):
                    seg[u] = [(xg[u][a], r) for a, o in zip(win[u].index, win[u]["og"]) if o in og[u] & og[j]
                              for r in w.loc[w["og"] == o, "rank"]]
                    turn = -1 if np.corrcoef(*zip(*seg[u]))[0, 1] < 0 else 1    # the best match, last, decides
                at = {r: xc[j] + turn * (r - mid[j]) * pitch for r in w["rank"]}
                xg[j] = dict(zip(w.index, at.values()))
                for u in up:
                    lines = [[(a, yc[u] - 0.035), (at[r], y + 0.035)] for a, r in seg[u]]
                    ax.add_collection(LineCollection(lines, colors=c, linewidths=0.5, alpha=0.45, zorder=1))
                    ax.plot([xc[u], xc[j]], [yc[u], y], color=c, lw=1.8, zorder=4)
                ax.plot([min(at.values()), max(at.values())], [y, y], color="#b0b0b0", lw=0.6, zorder=2)
                for r in w.loc[~w["is_syn4"], "rank"]:
                    ax.add_patch(Rectangle((at[r] - 0.36 * pitch, y - 0.035), 0.72 * pitch, 0.07, fc="#5a5a5a", zorder=3))
                dot(xc[j], y, d.loc[j], 9)
                write(min(at.values()), y - 0.11, tf.chr_label(d.loc[j, "chr"]), color=tf.META, zorder=5,
                      bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none", alpha=0.8))

    note = ("Blue: subgenome A or A\u2032, red: B, from the phasing (DR35_copies, the 11 phased genes nearest to each copy). "
            "Grey: Nepenthes, which left before A and B parted; a and c show its copy on chr2, b the one on chr11. "
            f"b: MAFFT, {sites} sites, IQ-TREE 3, {model}; numbers: SH-aLRT / ultrafast bootstrap; dashed: one of them under "
            "80 / 95; both under: branch closed up. c: thin lines join genes of one family in neighbouring rows. "
            + "".join(f"Not drawn: {short(r['species'])}, {r['length']:.0f} aa on {tf.chr_label(r['chr'])} at "
                      f"{r['start'] / 1e6:.0f} Mb, among other genes. " for _, r in aside.iterrows())
            + f"Real data, commit {commit}.")
    write(0.03, topc - 7 * rw - 0.08, "\n".join(tf.textwrap.wrap(note, 122)), va="top", color=tf.META, linespacing=1.25)
    fig.savefig(OUT + "fig5_syn4.png", dpi=300)
    t = pd.concat([d, aside]).sort_values(["species", "chr", "start"])
    t["mb"] = ((t["start"] + t["end"]) / 2e6).round(2)
    t = t[["species", "chr", "mb", "length", "intact", "part", "vote", "drawn", "gene"]]
    t.to_csv(OUT + "fig5_syn4.csv", index=False)
    print(t.drop(columns="gene").to_string(index=False))


tf.style()
figure(sys.argv[1])
