#!/usr/bin/env python3
"""plot_panel_trees.py -- draw the panel gene trees of scan_panel_trees.py side by side, for reading by eye (the
user's request of 2026-12-18), with a text summary of what each tree shows.

Each tree is rooted on the branch above the clade of the gene whose holo-branch loss the final calls report (BUB3.3 in
BUB3, SGO in SGO; the set's first gene where there is none), the clade that scan_panel_trees.py read uses
(family_clade). Rerooting keeps every branch length and every SH-aLRT/UFBoot label with its branch.
  tips      holocentric genomes as filled squares, monocentric as open squares, Arabidopsis as stars; panel members
            carry their gene, other proteins their OrthoFinder family; the genomes of a tested loss are highlighted
  branches  a dot where UFBoot >= 95, an open dot where 80-94
  shaded    each gene's clade, with its size and support
The summary gives, per tree and gene: the clade, the largest clade of that gene's proteins only (does the gene form a
clade of its own, or do other families sit among its members?), and every protein of a tested genome with its place,
its sister group and its root-to-tip length (rank among the proteins of the clade it sits in).
  --positions   each tip also carries its sequence and position, from results/<sp>/annotation/final/<sp>.final.gff3
                (Drosera gene names carry no chromosome)
  --report SP[,SP]   the same lines for the proteins of these genomes, tested or not (e.g. the Droseraceae in the SYN4
                tree: which copy of D. binata each copy sits next to)

usage, from the repository root:
  plot_panel_trees.py --config config/gene_scan_analysis.yaml [--sets panel_BUB3,panel_SGO] [--positions]
                      [--report Drosera_binata,...] [--out-png PATH]
inputs:  <out>/gene_trees/panel_families.txt, panel_<SET>/panel_<SET>.treefile and labels.tsv,
         <out>/sets/final_calls.tsv (optional), the roles table named in the config, the GFF3s for --positions
outputs: <out>/gene_trees/panel_trees.png and panel_trees.txt (or --out-png and the same name with .txt)
Standard library, PyYAML and matplotlib.
"""
import argparse
import collections
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scan_gene_trees import Node, family_clade, fmt_support, parse_newick, support  # noqa: E402
from scan_panel_trees import holo_losses, load_cfg, read_roles  # noqa: E402
from scan_rbh import read_tsv  # noqa: E402

GFF3 = "results/{sp}/annotation/final/{sp}.final.gff3"   # as scan_genome_check.py

HOLO, MONO, ATH = "#6a3d9a", "#1f4e79", "#000000"
BANDS = ["#dbe7f3", "#ece3f3", "#e8e8e8"]
HILITE = "#fff0a0"
TIP_IN = 0.15            # inches per tip
UF_DOT, UF_OPEN = 95.0, 80.0


def preorder(root):
    order, stack = [], [root]
    while stack:
        n = stack.pop()
        order.append(n)
        stack.extend(reversed(n.children))
    return order


def set_leaves(order):
    for n in reversed(order):
        n.leaves = frozenset([n.name]) if not n.children else frozenset().union(*(c.leaves for c in n.children))


def reroot(root, order, node):
    """the tree rooted on the branch above node: a new root whose children are node's side and the rest; every
    branch keeps its length and support label (the root branch is split in half, its label kept on node's side)
    -> (root, nodes in pre-order)"""
    adj = collections.defaultdict(list)
    for n in order:
        if n.parent is not None:
            lab = n.name if n.children else ""
            adj[n].append((n.parent, n.length or 0.0, lab))
            adj[n.parent].append((n, n.length or 0.0, lab))

    def build(x, frm, length, lab):
        kids = [(z, ln, lb) for z, ln, lb in adj[x] if z is not frm]
        y = Node()
        y.length = length
        if not kids:
            y.name = x.name
            return y
        y.name = lab
        for z, ln, lb in kids:
            c = build(z, x, ln, lb)
            c.parent = y
            y.children.append(c)
        if len(y.children) == 1:             # a former root of degree 2: join its two branches into one
            c = y.children[0]
            c.length = (c.length or 0.0) + length
            if c.children and not c.name:
                c.name = lab
            c.parent = None
            return c
        return y

    half = (node.length or 0.0) / 2
    r = Node()
    for x, frm, lab in ((node, node.parent, node.name if node.children else ""), (node.parent, node, "")):
        c = build(x, frm, half, lab)
        c.parent = r
        r.children.append(c)
    order2 = preorder(r)
    set_leaves(order2)
    return r, order2


def splits(root, order):
    """{leaves on the side without the smallest leaf name: {support labels}} for every branch with >= 2 leaves on
    each side; the two root branches of a rooted tree are one split"""
    allv = root.leaves
    ref = min(allv)
    out = collections.defaultdict(set)
    for n in order:
        if n is root or not n.children:
            continue
        side = n.leaves if ref not in n.leaves else allv - n.leaves
        if len(side) < 2 or len(allv) - len(side) < 2:
            continue
        out[side].add(n.name)
    return {k: {x for x in v if x} for k, v in out.items()}


def ladderize(root):
    for n in reversed(preorder(root)):
        n.children.sort(key=lambda c: (len(c.leaves), min(c.leaves)))


def positions_of(root):
    """-> ({node: (x, y)}, leaves top to bottom); x is the distance from the root, y the tip row"""
    pos, leaves = {}, []
    stack = [(root, 0.0, False)]
    while stack:
        n, x, done = stack.pop()
        if not done:
            x2 = x + (n.length or 0.0) if n is not root else 0.0
            if not n.children:
                pos[n] = (x2, float(len(leaves)))
                leaves.append(n)
            else:
                stack.append((n, x2, True))
                for c in reversed(n.children):
                    stack.append((c, x2, False))
        else:
            ys = [pos[c][1] for c in n.children]
            pos[n] = (x, (ys[0] + ys[-1]) / 2)
    return pos, leaves


def branch_label(n, root):
    """the support label of the branch above n (a root child without one takes its sibling's)"""
    if n.parent is root and not n.name:
        for c in root.children:
            if c is not n and c.name:
                return c.name
    return n.name


def largest_pure(order, names):
    return max([len(n.leaves) for n in order if n.leaves <= names] or [0])


def runs(ys):
    """sorted tip rows -> [(first, last)] of consecutive rows"""
    out = []
    for y in sorted(ys):
        if out and y == out[-1][1] + 1:
            out[-1][1] = y
        else:
            out.append([y, y])
    return [tuple(r) for r in out]


def gene_positions(lab, say):
    """{tree label: (sequence, start)} from each genome's GFF3 (gene and mRNA features; a name with a transcript
    suffix also matches its gene, and a gene its first transcript)"""
    want = collections.defaultdict(dict)
    for x, r in lab.items():
        if r["species"] != "Arabidopsis_thaliana":
            want[r["species"]][x] = r["gene"]
    out = {}
    for sp, m in sorted(want.items()):
        path = GFF3.format(sp=sp)
        if not os.path.exists(path):
            say(f"  positions: {path} missing; {len(m)} tips of {sp} without one")
            continue
        loc = {}
        with open(path) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.split("\t", 8)
                if len(f) < 9 or f[2] not in ("gene", "mRNA", "transcript"):
                    continue
                mm = re.search(r"(?:^|;)ID=([^;\n]+)", f[8])
                if mm and mm.group(1) not in loc:
                    loc[mm.group(1)] = (f[0], int(f[3]))
        n0 = 0
        for x, g in m.items():
            base = re.sub(r"(\.t\d+|-T\d+|\.\d+)$", "", g)
            for key in (g, base, g + ".t1", base + ".t1", g + "-T1"):
                if key in loc:
                    out[x] = loc[key]
                    break
            else:
                n0 += 1
        if n0:
            say(f"  positions: {n0} of {len(m)} tips of {sp} not found in {path}")
    return out


def where(x, pos):
    return f" {pos[x][0]}:{pos[x][1] / 1e6:.2f}Mb" if x in pos else ""


def short(sp):
    w = sp.split("_")
    return f"{w[0][:3]}. {w[1]}" if len(w) > 1 else sp


def sp_tex(sp):
    if sp == "Arabidopsis_thaliana":
        return r"$\mathit{Arabidopsis}$"
    w = sp.split("_")
    if len(w) < 2:
        return r"$\mathit{" + w[0] + "}$"
    return r"$\mathit{" + w[0][:3] + r".\ " + w[1] + "}$"


def nice_scale(d):
    best = 0.01
    for v in (0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0):
        if v <= d / 4:
            best = v
    return best


def analyse(name, d, final, roles, say, positions=False, report=()):
    """one tree -> dict for the figure, or None; says the summary"""
    tf = os.path.join(d, name + ".treefile")
    lf = os.path.join(d, "labels.tsv")
    if not (os.path.exists(tf) and os.path.exists(lf)):
        say(f"{name}: no tree ({tf} or labels.tsv missing)")
        return None
    lab = {r["label"]: r for r in read_tsv(lf)}
    root0, order0 = parse_newick(open(tf).read())
    miss = sorted(x for x in root0.leaves if x not in lab)
    if miss:
        say(f"{name}: {len(miss)} tree labels not in labels.tsv (e.g. {miss[0]}); skipped")
        return None
    genes = sorted({r["unit"] for r in lab.values() if r["unit"]})
    losses = holo_losses(final, roles, genes) if final else {}
    tested = [u for u in genes if losses.get(u)]
    anchor = tested[0] if tested else (genes[0] if genes else None)
    if anchor is not None:
        U0 = frozenset(x for x in root0.leaves if lab[x]["unit"] == anchor)
        _, edge0 = family_clade(root0, order0, U0)
    else:
        edge0 = None
    if edge0 is not None:
        root, order = reroot(root0, order0, edge0)
        how = f"rooted on the branch above {anchor}'s clade"
    else:
        root, order = root0, order0
        how = "IQ-TREE's root kept (no gene clade to root on)"
    ladderize(root)
    order = preorder(root)
    ntip = len(root.leaves)
    pos = gene_positions(lab, say) if positions else {}
    xy, _ = positions_of(root)
    rtt = {n.name: xy[n][0] for n in order if not n.children}
    say("")
    say(f"{name}: {ntip} proteins from {len({lab[x]['species'] for x in root.leaves})} genomes (incl. Arabidopsis); "
        f"{how}")
    clades, hi_sp, lines = [], set(), []
    for u in sorted(genes, key=lambda g: (g != anchor, g)):
        U = frozenset(x for x in root.leaves if lab[x]["unit"] == u)
        M = frozenset(x for x in U if lab[x]["role"] == "member")
        side, edge = family_clade(root, order, U)
        sup = support(branch_label(edge, root)) if edge is not None and edge.children else (None, None)
        others = sorted(side - U)
        pure = largest_pure(order, U)
        fam = collections.Counter(lab[x]["family"] for x in others)
        say(f"  {u}: clade of {len(side)} proteins ({len(M & side)} of {len(M)} members, {len(U - M)} Arabidopsis), "
            f"support {fmt_support(sup)}; other families inside: "
            + (", ".join(f"{k} x{v}" for k, v in fam.most_common()) or "none"))
        say(f"    largest clade of {u} proteins only: {pure} of {len(U)}"
            + ("" if pure == len(U) else f" (other proteins sit among {u}'s)"))
        clades.append((u, side, sup))

        def place(x):
            """one protein: inside or outside this gene's clade, sister group, root-to-tip and its rank"""
            leaf = next(n for n in order if n.name == x)
            p = leaf.parent
            sis = frozenset().union(*(c.leaves for c in p.children if c is not leaf))
            sc = collections.Counter(f"{lab[y]['unit'] or lab[y]['family']} {short(lab[y]['species'])}"
                                     f"{where(y, pos) if len(sis) <= 3 else ''}" for y in sis)
            grp = side if x in side else frozenset(root.leaves) - side
            vals = sorted((rtt[y] for y in grp), reverse=True)
            rank = vals.index(rtt[x]) + 1
            med = vals[len(vals) // 2]
            return (f"      {lab[x]['species']} {lab[x]['gene']}{where(x, pos)} ({lab[x]['unit'] or 'not a member'}, "
                    f"family {lab[x]['family']}): {'inside' if x in side else 'outside'}; sister group "
                    + ", ".join(f"{k} x{v}" for k, v in sc.most_common(6)) + (" ..." if len(sc) > 6 else "")
                    + f" (support {fmt_support(support(branch_label(p, root)) if p is not root else (None, None))})"
                    + f"; root-to-tip {rtt[x]:.2f}, rank {rank} of {len(vals)} {'in' if x in side else 'outside'} "
                    f"{u}'s clade (median {med:.2f})")
        rep_sp = [s for s in report if any(lab[x]["species"] == s for x in root.leaves)]
        if rep_sp and u == sorted(genes)[-1]:
            say(f"    reported genomes ({', '.join(rep_sp)}), placed against {u}'s clade:")
            for x in sorted((x for x in root.leaves if lab[x]["species"] in rep_sp),
                            key=lambda y: (lab[y]["species"], y)):
                say(place(x))
        for t, holo in losses.get(u, []):
            hs = set(holo)
            hi_sp |= hs
            hp = sorted(x for x in root.leaves if lab[x]["species"] in hs)
            inside = [x for x in hp if x in side]
            fams = collections.Counter(lab[x]["family"] for x in inside)
            names = " and ".join(sp_tex(s) for s in holo)
            say(f"    tested: {u} lost at {t} ({', '.join(holo)}): {len(inside)} of their {len(hp)} proteins inside "
                f"{u}'s clade" + (f" ({', '.join(f'{k} x{v}' for k, v in fams.items())})" if inside else ""))
            lines.append(f"{u}: {names}, {len(inside)} of {len(hp)} proteins inside its clade"
                         + (f" ({', '.join(fams)})" if inside else ""))
            for x in hp:
                say(place(x))
    if not tested:
        say("  no holo-branch loss of these genes in the final calls")
    return dict(name=name, root=root, order=order, lab=lab, clades=clades, hi=hi_sp, lines=lines, ntip=ntip,
                anchor=anchor, pos=pos)


def draw(ax, t, holo_sp, nmax):
    import matplotlib.patches as mpatches
    root, lab = t["root"], t["lab"]
    pos, leaves = positions_of(root)
    D = max(pos[n][0] for n in leaves) or 1.0
    R = D / 0.40                        # the tree takes 40% of the width; tip labels, then the clade column
    col = R * 0.93
    row = {n.name: pos[n][1] for n in leaves}
    for k, (u, side, sup) in enumerate(t["clades"]):
        for a, b in runs([row[x] for x in side]):
            x0 = min(pos[n][0] for n in leaves if a <= pos[n][1] <= b)
            node_x = min([pos[n][0] for n in t["order"] if n.children and n.leaves <= side
                          and a <= pos[n][1] <= b] or [x0])
            ax.add_patch(mpatches.Rectangle((node_x - 0.01 * D, a - 0.45), R * 0.985 - node_x + 0.01 * D,
                                            b - a + 0.9, fc=BANDS[k % len(BANDS)], ec="none", zorder=0))
            txt = f"{u}: {len(side)} proteins, {fmt_support(sup)}"
            if b - a >= 7:
                ax.text(col, (a + b) / 2, txt, rotation=90, ha="center", va="center", fontsize=7.5, zorder=4)
            else:
                ax.text(R * 0.98, a - 0.3, txt, ha="right", va="bottom", fontsize=7, zorder=4)
    for n in t["order"]:
        x, y = pos[n]
        if n is not root:
            ax.plot([pos[n.parent][0], x], [y, y], color="#444444", lw=0.8, zorder=1, solid_capstyle="butt")
        if n.children:
            ys = [pos[c][1] for c in n.children]
            ax.plot([x, x], [min(ys), max(ys)], color="#444444", lw=0.8, zorder=1)
            if n is not root:
                uf = support(branch_label(n, root))[1]
                if uf is not None and uf >= UF_OPEN:
                    full = uf >= UF_DOT
                    ax.plot([x], [y], "o", ms=3.0, mfc="black" if full else "white", mec="black", mew=0.6, zorder=3)
    pad = 0.012 * R
    for n in leaves:
        x, y = pos[n]
        r = lab[n.name]
        sp = r["species"]
        if sp == "Arabidopsis_thaliana":
            ax.plot([x + pad], [y], marker="*", ms=5.5, color=ATH, zorder=3, ls="none")
            text, colr = f"{sp_tex(sp)} {r['family']}", ATH
        else:
            h = sp in holo_sp
            colr = HOLO if h else MONO
            ax.plot([x + pad], [y], marker="s", ms=3.4, mfc=colr if h else "white", mec=colr, mew=0.8, zorder=3,
                    ls="none")
            tag = r["unit"] if r["role"] == "member" else r["family"]
            text = f"{sp_tex(sp)} {r['gene']}  {tag}" + ("  " + where(n.name, t["pos"]).strip() if t["pos"] else "")
        kw = dict(bbox=dict(boxstyle="square,pad=0.12", fc=HILITE, ec="none")) if sp in t["hi"] else {}
        ax.text(x + 2.2 * pad, y, text, fontsize=7, va="center", ha="left", color=colr, zorder=4, **kw)
    L = nice_scale(D)
    yb = nmax + 0.6
    ax.plot([0, L], [yb, yb], color="black", lw=1.0)
    ax.text(0, yb + 0.5, f"{L:g} substitutions per site", ha="left", va="top", fontsize=7)
    ax.set_xlim(-0.02 * R, R)
    ax.set_ylim(nmax + 2.0, -1.2)
    ax.axis("off")
    head = f"{t['name'].replace('panel_', '')} gene tree: {t['ntip']} proteins"
    ax.set_title("\n".join([head] + t["lines"]) if t["lines"] else head + f"\nrooted on {t['anchor']}'s clade",
                 loc="left", fontsize=9)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", required=True)
    ap.add_argument("--sets", default="", help="comma-separated panel_<SET> names (default: panel_families.txt)")
    ap.add_argument("--out-png", default="")
    ap.add_argument("--positions", action="store_true", help="tips carry sequence and position from the GFF3s")
    ap.add_argument("--report", default="", help="comma-separated genomes whose proteins are placed in the summary")
    a = ap.parse_args()
    report = [x.strip() for x in a.report.split(",") if x.strip()]
    cfg = load_cfg(a.config)
    gt = os.path.join(cfg["out"], "gene_trees")
    if a.sets:
        names = [x.strip() for x in a.sets.split(",") if x.strip()]
    else:
        names = [x.strip() for x in open(os.path.join(gt, "panel_families.txt")) if x.strip()]
    fp = os.path.join(cfg["out"], "sets", "final_calls.tsv")
    final = read_tsv(fp) if os.path.exists(fp) else []
    roles = read_roles(cfg["roles"])
    holo_sp = {sp for sp, per in roles.items() if "holo" in per.values()}
    lines = []

    def say(s=""):
        print(s, flush=True)
        lines.append(s)
    say(f"plot_panel_trees.py: {len(names)} trees" + ("" if final else f"; {fp} missing, so no loss is tested"))
    trees = [t for t in (analyse(n, os.path.join(gt, n), final, roles, say, a.positions, report) for n in names)
             if t]
    png = a.out_png or os.path.join(gt, "panel_trees.png")
    if trees:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.lines import Line2D
        from matplotlib.patches import Patch
        nmax = max(t["ntip"] for t in trees)
        H = nmax * TIP_IN + 2.6
        fig, axes = plt.subplots(1, len(trees), figsize=(7.6 * len(trees), H), squeeze=False)
        for ax, t in zip(axes[0], trees):
            draw(ax, t, holo_sp, nmax)
        hs = [Line2D([], [], marker="s", ls="none", mfc=HOLO, mec=HOLO, ms=5, label="holocentric genome"),
              Line2D([], [], marker="s", ls="none", mfc="white", mec=MONO, ms=5, label="monocentric genome"),
              Line2D([], [], marker="*", ls="none", color=ATH, ms=7, label="Arabidopsis"),
              Patch(fc=HILITE, ec="none", label="genome of the tested loss"),
              Line2D([], [], marker="o", ls="none", mfc="black", mec="black", ms=4, label="UFBoot >= 95"),
              Line2D([], [], marker="o", ls="none", mfc="white", mec="black", ms=4, label="UFBoot 80-94")]
        fig.legend(handles=hs, loc="lower center", ncol=6, frameon=False, fontsize=8, bbox_to_anchor=(0.5, 0.35 / H))
        fig.text(0.01, 0.08 / H, "Real data: IQ-TREE 3 maximum-likelihood trees (MAFFT L-INS-i, trimAl) of the panel "
                 "members, their 3 best DIAMOND hits per genome and the Arabidopsis proteins. Each tree is rooted on "
                 "the branch above the clade of the gene whose loss was tested. Members carry their panel gene, other "
                 "proteins their OrthoFinder family. Shaded: each gene's clade (SH-aLRT/UFBoot).", fontsize=7,
                 va="bottom", wrap=True)
        fig.subplots_adjust(left=0.01, right=0.99, top=1 - 0.9 / H, bottom=1.0 / H, wspace=0.04)
        fig.savefig(png, dpi=200)
        plt.close(fig)
        say("")
        say(f"written: {png} ({len(trees)} trees, {7.6 * len(trees):.1f} x {H:.1f} in)")
    with open(os.path.splitext(png)[0] + ".txt", "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
