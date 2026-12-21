#!/usr/bin/env python3
"""plot_slot_synteny.py -- one gene's place in each genome, found from the genes around it in a relative that has it:
a grid of micro-synteny panels, a row per genome. The plan "KNL2 absence tested by profile and synteny; one tree for
all kleisins" (2026-12-21) decides KNL2 by the slots found from Nepenthes alone; this draws them, and SYN4's two
copies, and KNL2 in every genome.

Two layouts
  --source SP   a column per copy of the gene in that relative (KNL2 from Nepenthes: alpha chr25_nondom-g340 and
                beta chr39_nondom-g105; SYN4 from D. binata: its chr2 and chr7 copies); per genome and copy, the
                block with the most anchors (an unflagged one first on a tie), the others listed under it
  no --source   one column: per genome, the slot that tells most (the gene or a fragment there first, then the
                nearest relative, then no gap, then the most anchors), whichever relative it came from
Each panel: the relative's genes around its copy on top (the copy in the middle; a neighbour blue when it lies in
this genome's block, grey when not), this genome's matching genes below in their order, lines joining each pair, and
the slot where the gene would be: hatched = empty, grey with N = an assembly gap or a sequence end, purple = the gene,
light purple = a fragment. Genes are drawn in order and evenly spaced, not to scale, so that the lines run straight;
the slot's length in kb is written above. Annotated genes in the slot that belong to the gene are named.

Reads <synteny dir>/slots.json (scan_synteny.py writes it, 2026-12-21 or later); --profile-loci adds, per genome,
what the KNL2 profile search found there (scan_profile.py's loci.tsv, "all" profile).
usage: plot_slot_synteny.py --config C --synteny-dir D --unit KNL2 [--source SP] --out-png P
       [--genomes SP,SP] [--labels KEY=TEXT,KEY=TEXT] [--title TEXT] [--profile-loci loci.tsv]
Prints a table of what each panel shows. Standard library, PyYAML and matplotlib. Real data in: the figure says
what it was drawn from.
"""
import argparse
import collections
import json
import os
import sys
import textwrap

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scan_genome_check import load_cfg  # noqa: E402
from scan_rbh import read_tsv  # noqa: E402
from scan_synteny import (FOUND_C, FRAG_C, GAP_C, GENE_C, LINK_C, LOST_C, _slot_style, read_role_table,  # noqa: E402
                          short)

VRANK = {"gene there": 0, "fragment there": 1, "empty": 2}


def gene_of(b):
    """'chr25_nondom-g340(KNL2)' -> 'chr25_nondom-g340'; no annotated gene -> the locus"""
    g = (b.get("source_genes") or "").split(",")[0]
    return g.split("(")[0] if g else b["source_locus"]


def flagged(b):
    return any(f in ("gap", "sequence end") for f in b.get("flags") or [])


def state(b):
    """a slot's verdict and flags in words"""
    v = {"gene there": "the gene is there", "fragment there": "a fragment is there", "empty": "empty",
         "not searched": "too long to search"}.get(b.get("verdict") or "", b.get("verdict") or "?")
    fl = [f"assembly gap: {b.get('gap_runs') or '?'} N-run(s), {b.get('gap_bp') or '?'} bp" if f == "gap" else f
          for f in b.get("flags") or []]
    return v + (f" ({'; '.join(fl)})" if fl else "")


def state_short(b):
    v = {"gene there": "gene", "fragment there": "fragment", "empty": "empty", "not searched": "not searched"}.get(
        b.get("verdict") or "", b.get("verdict") or "?")
    fl = [f"gap {b.get('gap_bp') or '?'} bp N" if f == "gap" else f for f in b.get("flags") or []]
    return v + (f" ({', '.join(fl)})" if fl else "")


def in_slot(b, unit):
    """annotated genes in the slot that belong to the gene: 'g52201_rnasupp 71 aa (SYN4 member)'"""
    out = []
    for g in b.get("slot_genes") or []:
        mem = g.get("member") == unit
        if mem or str(g.get("of_the_gene")) == "True":
            out.append(f"{g['gene']} {g.get('length') or '?'} aa ({unit} member)" if mem else
                       f"{g['gene']} {g.get('length') or '?'} aa (nearest to {unit})")
    return out


def best_any(bl):
    return sorted(bl, key=lambda b: (VRANK.get(b.get("verdict"), 3), b.get("source_ring")
                                     if b.get("source_ring") is not None else 9, flagged(b), -b["n_anchors"]))


def compact_tracks(ax, b, fs):
    """the relative's genes (top) and this genome's matching genes (bottom), each evenly spaced in order, lines
    between the pairs, and the slot; returns the number of lines"""
    from matplotlib.patches import Rectangle
    s = 1 if b["rho"] > 0 else -1
    per = {int(k): v for k, v in b["per"].items()}
    anc = sorted({(i - b["src_mid"], int(o)) for o, _, _, i in b["anchors"]})
    top = [o for d, o in anc if d < 0] + [None] + [o for d, o in anc if d > 0]
    iL, iR = b["iL"], b["iR"]
    if iL is not None and iR is not None:
        mid = (iL + iR) / 2
    else:
        mid = (iL if iL is not None else iR) + (0.5 * s if iL is not None else -0.5 * s)
    tpos = sorted({(j - mid) * s for o in per for j in per[o]})
    bot = [t for t in tpos if t < 0] + [None] + [t for t in tpos if t > 0]
    nt, nb = len(top), len(bot)
    wt, wb = 0.8 / nt, 0.8 / nb
    top_x, bot_x, gx, sx = {}, {}, 0.5, 0.5
    for k, o in enumerate(top):
        x = (k + 0.5) / nt
        if o is None:
            gx = x
            ax.add_patch(Rectangle((x - wt / 2, 0.62), wt, 0.22, color=GENE_C, lw=0))
        else:
            top_x[o] = x
            ax.add_patch(Rectangle((x - wt / 2, 0.62), wt, 0.22, color=FOUND_C if o in per else LOST_C, lw=0))
    for k, t in enumerate(bot):
        x = (k + 0.5) / nb
        if t is None:
            sx = x
        else:
            bot_x[t] = x
            ax.add_patch(Rectangle((x - wb / 2, 0.12), wb, 0.22, color=FOUND_C, lw=0))
    links = 0
    for o, js in per.items():
        for j in js:
            t = (j - mid) * s
            if o in top_x and t in bot_x:
                ax.plot([top_x[o], bot_x[t]], [0.62, 0.34], color=LINK_C, lw=0.6, zorder=0)
                links += 1
    face, hatch, tcol, mark = _slot_style(b.get("verdict", ""), b.get("flags") or [])
    sw = max(wb * 1.5, 0.035)
    ax.plot([gx, sx], [0.62, 0.38], color=GENE_C, lw=0.9, ls=(0, (2, 2)), zorder=1)
    ax.add_patch(Rectangle((sx - sw / 2, 0.08), sw, 0.30, facecolor=face, edgecolor="black", lw=0.8, hatch=hatch,
                           zorder=3))
    if mark:
        ax.text(sx, 0.23, mark, ha="center", va="center", fontsize=fs, zorder=4, color=tcol)
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.02, 1.0)
    ax.set_xticks([])
    ax.set_yticks([0.73, 0.23])
    ax.set_yticklabels([short(b["source"]).replace(". ", "."), b["contig"]], fontsize=fs)
    for sp_ in ("top", "right", "left", "bottom"):
        ax.spines[sp_].set_visible(False)
    ax.tick_params(axis="y", length=0)
    return links


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--synteny-dir", required=True)
    ap.add_argument("--unit", required=True)
    ap.add_argument("--source", default="", help="the relative whose copies' neighbours define the slots (a column "
                                                 "per copy); none: per genome, its most telling slot from any")
    ap.add_argument("--out-png", required=True)
    ap.add_argument("--genomes", default="", help="rows, in this order (default: every genome with a slot, in "
                                                  "the config's order)")
    ap.add_argument("--labels", default="", help="column titles: GENE=TEXT,...; 'any=TEXT' without --source")
    ap.add_argument("--title", default="")
    ap.add_argument("--profile-loci", default="", help="scan_profile.py loci.tsv: per genome, what the profile found")
    a = ap.parse_args()
    cfg = load_cfg(a.config)
    order, roles = read_role_table(cfg["roles"])
    sj = os.path.join(a.synteny_dir, "slots.json")
    if not os.path.exists(sj):
        sys.exit(f"{sj} missing: run scan_synteny.py (2026-12-21 or later) first")
    recs = [r for r in json.load(open(sj)) if r["unit"] == a.unit and r["slot"]
            and (not a.source or r["slot"]["source"] == a.source)]
    if not recs:
        sys.exit(f"no {a.unit} slot{' found from ' + a.source if a.source else ''} in {sj}")
    cells = collections.defaultdict(list)
    for r in recs:
        cells[(r["species"], gene_of(r["slot"]) if a.source else "any")].append(r["slot"])
    for k in cells:
        cells[k] = sorted(cells[k], key=lambda b: (-b["n_anchors"], flagged(b))) if a.source else best_any(cells[k])
    rank = {sp: i for i, sp in enumerate(order)}
    rows = [x for x in a.genomes.split(",") if x] or sorted({sp for sp, _ in cells}, key=lambda x: rank.get(x, 999))
    labels = dict(x.split("=", 1) for x in a.labels.split(",") if "=" in x)
    cols = sorted({g for _, g in cells}, key=lambda g: (labels.get(g, g)))
    note = {}
    if a.profile_loci and os.path.exists(a.profile_loci):
        n = collections.Counter(r["species"] for r in read_tsv(a.profile_loci) if r["profile"] == "all")
        for sp in rows:
            if n.get(sp):
                note[sp] = f"profile: {n[sp]} {'locus' if n[sp] == 1 else 'loci'}"
            else:
                note[sp] = "profile: no hit"

    print(f"plot_slot_synteny.py: {a.unit}'s place in {len(rows)} genomes, "
          + (f"from the neighbours of {len(cols)} {a.source} copies ({', '.join(cols)})" if a.source else
             "each from its most telling slot"))
    for sp in rows:
        for g in cols:
            bl = cells.get((sp, g), [])
            nt = f" [{note[sp]}]" if note.get(sp) else ""
            if not bl:
                print(f"  {sp:<24} {g:<22} no block found{nt}")
                continue
            b = bl[0]
            src = "" if a.source else f"from {b['source']} {gene_of(b)}: "
            ins = in_slot(b, a.unit)
            print(f"  {sp:<24} {g:<22} {src}{b['contig']}:{b['lo'] / 1e6:.3f}-{b['hi'] / 1e6:.3f} Mb, "
                  f"{b['n_anchors']}/{b['n_anchor_total']} anchors: {state(b)}"
                  + (f"; in the slot: {', '.join(ins)}" if ins else "") + nt)
            for o in bl[1:]:
                print(f"  {'':<24} {'':<22}   also {'' if a.source else 'from ' + o['source'] + ' '}"
                      f"{o['contig']}:{o['lo'] / 1e6:.3f}-{o['hi'] / 1e6:.3f} Mb, {o['n_anchors']} anchors: "
                      f"{state(o)}")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    W, left, right = 7.4, 1.5, 0.12
    head_h, leg_h, top_h = 0.34, 0.85, 0.62
    row_h = 1.4 if a.source else 1.0
    H = top_h + head_h + row_h * len(rows) + leg_h
    fig = plt.figure(figsize=(W, H))
    fx = lambda x: x / W  # noqa: E731
    fy = lambda y: 1 - y / H  # noqa: E731
    title = a.title or (f"{a.unit}'s place in each genome, found from its neighbours in "
                        + (short(a.source) if a.source else "its nearest relative with the gene"))
    fig.text(fx(0.1), fy(0.12), title, ha="left", va="top", fontsize=9, fontweight="bold")
    fig.text(fx(0.1), fy(0.36), ("per genome and copy, the block with the most anchors; other blocks listed under it"
                                 if a.source else "per genome, its most telling slot: the gene or a fragment there "
                                 "first, then the nearest relative, then no gap"), ha="left", va="top", fontsize=7,
             color="#444444")
    cw = (W - left - right) / len(cols)
    for j, g in enumerate(cols):
        fig.text(fx(left + j * cw + 0.05), fy(top_h + 0.04), labels.get(g, "" if g == "any" else g), ha="left",
                 va="top", fontsize=8, fontweight="bold")
    y = top_h + head_h
    for sp in rows:
        r = roles.get(sp, {})
        role = r.get("role", "")
        desc = "holocentric" if role == "holo" else ("monocentric" if role else "")
        t = r.get("transition", "").replace(" ", "/")
        fig.text(fx(0.1), fy(y + 0.30), sp.replace("_T2T", " T2T").replace("_", " "), ha="left", va="top",
                 fontsize=8, style="italic")
        fig.text(fx(0.1), fy(y + 0.47), f"{desc}{', ' + t if t else ''}", ha="left", va="top", fontsize=7,
                 color="#444444")
        if note.get(sp):
            fig.text(fx(0.1), fy(y + 0.62), note[sp], ha="left", va="top", fontsize=7, color="#444444")
        for j, g in enumerate(cols):
            x0 = left + j * cw
            bl = cells.get((sp, g), [])
            if not bl:
                fig.text(fx(x0 + 0.05), fy(y + 0.5), "no block found from this copy" if a.source else
                         "no block found from any relative with the gene", ha="left", va="top", fontsize=7,
                         color="#666666")
                continue
            b = bl[0]
            wrap = max(30, int((cw - 0.1) * 19))
            head = ("" if a.source else f"from {short(b['source'])} {gene_of(b)}: ") + \
                f"{b['n_anchors']}/{b['n_anchor_total']} anchors, slot {(b['hi'] - b['lo'] + 1) / 1000:.0f} kb: " \
                f"{state(b)}"
            ins = in_slot(b, a.unit)
            if ins:
                head += "; in it: " + ", ".join(ins)
            fig.text(fx(x0 + 0.05), fy(y + 0.02), "\n".join(textwrap.wrap(head, wrap)[:2]), ha="left", va="top",
                     fontsize=7, linespacing=1.15)
            if len(bl) > 1 and a.source:
                ml = textwrap.wrap("also: " + "; ".join(f"{o['contig']} {o['n_anchors']} anchors, {state_short(o)}"
                                                        for o in bl[1:]), wrap)
                if len(ml) > 2:
                    ml = [ml[0], ml[1][:wrap - 4] + " ..."]
                fig.text(fx(x0 + 0.05), fy(y + row_h - 0.08), "\n".join(ml), ha="left", va="bottom", fontsize=7,
                         color="#555555", linespacing=1.15)
            low = 0.36 if a.source else 0.12
            ax = fig.add_axes([fx(x0 + 0.8), fy(y + row_h - low), fx(cw - 0.9), (row_h - low - 0.34) / H])
            compact_tracks(ax, b, 7)
        y += row_h
    lg = fig.add_axes([fx(0.1), fy(y + leg_h - 0.05), fx(W - 0.2), (leg_h - 0.15) / H])
    lg.axis("off")
    lg.set_xlim(0, W - 0.2)
    lg.set_ylim(0, leg_h - 0.15)
    keys = [(GENE_C, None, f"{a.unit} in the relative (top); in its slot (bottom)"),
            (FOUND_C, None, "neighbour found in this block"), (LOST_C, None, "neighbour not in this block"),
            ("white", "////", "slot empty"), (FRAG_C, None, "a fragment in the slot"),
            (GAP_C, None, "an assembly gap (N) or a sequence end")]
    for k, (col, hatch, txt) in enumerate(keys):
        cx, cy = 0.05 + (k % 3) * 2.4, (leg_h - 0.15) - 0.12 - (k // 3) * 0.17
        lg.add_patch(Rectangle((cx, cy - 0.05), 0.14, 0.1, facecolor=col, edgecolor="black" if col in
                               ("white", GAP_C, FRAG_C) else col, lw=0.5, hatch=hatch))
        lg.text(cx + 0.2, cy, txt, ha="left", va="center", fontsize=7)
    lg.text(0.05, 0.02, f"Real data: scan_synteny.py slots ({os.path.basename(os.path.normpath(a.synteny_dir))}/"
            "slots.json). Genes in order, evenly spaced, not to scale; dashed: the gene and its slot.",
            ha="left", va="bottom", fontsize=7, color="#444444")
    fig.savefig(a.out_png, dpi=200)
    plt.close(fig)
    print(f"written: {a.out_png} ({len(rows)} genomes x {len(cols)} column(s), {W:.1f} x {H:.1f} in)")


if __name__ == "__main__":
    main()
