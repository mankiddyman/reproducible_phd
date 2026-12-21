#!/usr/bin/env python3
"""plot_slot_synteny.py -- one gene's place in each genome, found from one relative's copies of it: a grid of
micro-synteny panels, a row per genome, a column per copy in the relative (KNL2 from Nepenthes: alpha-KNL2
chr25_nondom-g340 and beta-KNL2 chr39_nondom-g105). The plan "KNL2 absence tested by profile and synteny; one tree
for all kleisins" (2026-12-21) decides KNL2 by the slots found from Nepenthes alone; this draws them.

Reads <synteny dir>/slots.json, which scan_synteny.py writes (every slot's block: the relative's genes around the
copy, which of them sit in one block of the genome, the slot between them, its runs of N). Per genome and copy it
draws the block with the most anchors (an unflagged block first on a tie) and lists the others under it.
Real data in, so the figure says what it was drawn from.

usage: plot_slot_synteny.py --config C --synteny-dir D --unit KNL2 --source Nepenthes_gracilis --out-png P
       [--genomes SP,SP] [--labels GENE=TEXT,GENE=TEXT] [--title TEXT]
Prints a table of what each cell shows. Standard library, PyYAML and matplotlib.
"""
import argparse
import collections
import json
import os
import sys
import textwrap

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scan_genome_check import load_cfg  # noqa: E402
from scan_synteny import (FOUND_C, GAP_C, GENE_C, LOST_C, _draw_tracks, read_role_table,  # noqa: E402
                          short)


def gene_of(b):
    """'chr25_nondom-g340(KNL2)' -> 'chr25_nondom-g340'; no annotated gene -> the locus"""
    g = (b.get("source_genes") or "").split(",")[0]
    return g.split("(")[0] if g else b["source_locus"]


def state(b):
    """a slot's verdict and flags in words"""
    v = {"gene there": "the gene is there", "fragment there": "a fragment is there", "empty": "empty",
         "not searched": "too long to search"}.get(b.get("verdict") or "", b.get("verdict") or "?")
    fl = []
    for f in b.get("flags") or []:
        if f == "gap":
            fl.append(f"assembly gap: {b.get('gap_runs') or '?'} N-run(s), {b.get('gap_bp') or '?'} bp")
        else:
            fl.append(f)
    return v + (f" ({'; '.join(fl)})" if fl else "")


def state_short(b):
    """the same, short, for the list of other blocks"""
    v = {"gene there": "gene", "fragment there": "fragment", "empty": "empty", "not searched": "not searched"}.get(
        b.get("verdict") or "", b.get("verdict") or "?")
    fl = [f"gap {b.get('gap_bp') or '?'} bp N" if f == "gap" else f for f in b.get("flags") or []]
    return v + (f" ({', '.join(fl)})" if fl else "")


def flagged(b):
    return any(f == "gap" or f == "sequence end" for f in b.get("flags") or [])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--synteny-dir", required=True)
    ap.add_argument("--unit", required=True)
    ap.add_argument("--source", required=True, help="the relative whose copies' neighbours define the slots")
    ap.add_argument("--out-png", required=True)
    ap.add_argument("--genomes", default="", help="rows, in this order (default: every genome with a slot, in "
                                                  "the config's order)")
    ap.add_argument("--labels", default="", help="column titles: GENE=TEXT,GENE=TEXT")
    ap.add_argument("--title", default="")
    a = ap.parse_args()
    cfg = load_cfg(a.config)
    order, roles = read_role_table(cfg["roles"])
    sj = os.path.join(a.synteny_dir, "slots.json")
    if not os.path.exists(sj):
        sys.exit(f"{sj} missing: run scan_synteny.py (2026-12-21 or later) first")
    recs = [r for r in json.load(open(sj)) if r["unit"] == a.unit and r["slot"] and r["slot"]["source"] == a.source]
    if not recs:
        sys.exit(f"no {a.unit} slot found from {a.source} in {sj}")
    cells = collections.defaultdict(list)
    for r in recs:
        cells[(r["species"], gene_of(r["slot"]))].append(r["slot"])
    rank = {sp: i for i, sp in enumerate(order)}
    rows = [x for x in a.genomes.split(",") if x] or sorted({sp for sp, _ in cells}, key=lambda x: rank.get(x, 999))
    labels = dict(x.split("=", 1) for x in a.labels.split(",") if "=" in x)
    cols = sorted({g for _, g in cells}, key=lambda g: (labels.get(g, g)))
    case_v = {r["species"]: r["case_verdict"] for r in recs}

    print(f"plot_slot_synteny.py: {a.unit}'s place in {len(rows)} genomes, from the neighbours of {len(cols)} "
          f"{a.source} copies ({', '.join(cols)})")
    for sp in rows:
        for g in cols:
            bl = sorted(cells.get((sp, g), []), key=lambda b: (-b["n_anchors"], flagged(b)))
            if not bl:
                print(f"  {sp:<24} {g:<22} no block found")
                continue
            b = bl[0]
            print(f"  {sp:<24} {g:<22} {b['contig']}:{b['lo'] / 1e6:.3f}-{b['hi'] / 1e6:.3f} Mb, "
                  f"{b['n_anchors']}/{b['n_anchor_total']} anchors: {state(b)}")
            for o in bl[1:]:
                print(f"  {'':<24} {'':<22}   also {o['contig']}:{o['lo'] / 1e6:.3f}-{o['hi'] / 1e6:.3f} Mb, "
                      f"{o['n_anchors']} anchors: {state(o)}")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    W, left, right = 7.4, 1.45, 0.12
    head_h, row_h, leg_h, top_h = 0.34, 1.4, 0.85, 0.62
    H = top_h + head_h + row_h * len(rows) + leg_h
    fig = plt.figure(figsize=(W, H))
    fx = lambda x: x / W  # noqa: E731
    fy = lambda y: 1 - y / H  # noqa: E731
    title = a.title or (f"{a.unit}'s place in each genome, found from its neighbours in {short(a.source)}")
    fig.text(fx(0.1), fy(0.12), title, ha="left", va="top", fontsize=9, fontweight="bold")
    fig.text(fx(0.1), fy(0.36), "per genome and copy, the block with the most anchors; other blocks listed under it",
             ha="left", va="top", fontsize=7, color="#444444")
    cw = (W - left - right) / len(cols)
    for j, g in enumerate(cols):
        fig.text(fx(left + j * cw + 0.05), fy(top_h + 0.04), labels.get(g, g), ha="left", va="top", fontsize=8,
                 fontweight="bold")
    y = top_h + head_h
    for sp in rows:
        r = roles.get(sp, {})
        role = r.get("role", "")
        desc = "holocentric" if role == "holo" else ("monocentric" if role else "")
        t = r.get("transition", "").replace(" ", "/")
        fig.text(fx(0.1), fy(y + 0.32), sp.replace("_T2T", " T2T").replace("_", " "), ha="left", va="top",
                 fontsize=8, style="italic")
        fig.text(fx(0.1), fy(y + 0.50), f"{desc}{', ' + t if t else ''}", ha="left", va="top", fontsize=7,
                 color="#444444")
        for j, g in enumerate(cols):
            x0 = left + j * cw
            bl = sorted(cells.get((sp, g), []), key=lambda b: (-b["n_anchors"], flagged(b)))
            if not bl:
                fig.text(fx(x0 + 0.05), fy(y + 0.5), "no block found from this copy", ha="left", va="top",
                         fontsize=7, color="#666666")
                continue
            b = bl[0]
            wrap = max(30, int((cw - 0.1) * 19))       # characters per line at 7 pt
            head = f"{b['n_anchors']}/{b['n_anchor_total']} anchors, slot {(b['hi'] - b['lo'] + 1) / 1000:.0f} kb: " \
                   f"{state(b)}"
            fig.text(fx(x0 + 0.05), fy(y + 0.02), "\n".join(textwrap.wrap(head, wrap)[:2]), ha="left", va="top",
                     fontsize=7, linespacing=1.15)
            if len(bl) > 1:
                more = "also: " + "; ".join(f"{o['contig']} {o['n_anchors']} anchors, {state_short(o)}"
                                            for o in bl[1:])
                ml = textwrap.wrap(more, wrap)
                if len(ml) > 2:                           # two lines fit; the table printed above has them all
                    ml = [ml[0], ml[1][:wrap - 4] + " ..."]
                fig.text(fx(x0 + 0.05), fy(y + row_h - 0.08), "\n".join(ml), ha="left", va="bottom", fontsize=7,
                         color="#555555", linespacing=1.15)
            ax = fig.add_axes([fx(x0 + 0.8), fy(y + row_h - 0.36), fx(cw - 0.9), (row_h - 0.72) / H])
            _draw_tracks(ax, b, 7)
            ax.set_yticklabels([short(b["source"]).replace(". ", "."), b["contig"]], fontsize=7)
        y += row_h
    lg = fig.add_axes([fx(0.1), fy(y + leg_h - 0.05), fx(W - 0.2), (leg_h - 0.15) / H])
    lg.axis("off")
    lg.set_xlim(0, W - 0.2)
    lg.set_ylim(0, leg_h - 0.15)
    keys = [(GENE_C, None, f"{a.unit} in {short(a.source)} (top)"), (FOUND_C, None, "neighbour found in this block"),
            (LOST_C, None, "neighbour not in this block"), ("white", "////", "slot empty"),
            (GAP_C, None, "slot with an assembly gap (N) or a sequence end")]
    for k, (col, hatch, txt) in enumerate(keys):
        cx, cy = 0.05 + (k % 3) * 2.4, (leg_h - 0.15) - 0.12 - (k // 3) * 0.17
        lg.add_patch(Rectangle((cx, cy - 0.05), 0.14, 0.1, facecolor=col, edgecolor="black" if col in
                               ("white", GAP_C) else col, lw=0.5, hatch=hatch))
        lg.text(cx + 0.2, cy, txt, ha="left", va="center", fontsize=7)
    lg.text(0.05, 0.02, f"Real data: scan_synteny.py slots from {a.source} ({os.path.basename(a.synteny_dir)}/"
            "slots.json). Boxes: annotated genes in order, not to scale; lines join each neighbour to its match.",
            ha="left", va="bottom", fontsize=7, color="#444444")
    fig.savefig(a.out_png, dpi=200)
    plt.close(fig)
    print(f"written: {a.out_png} ({len(rows)} genomes x {len(cols)} copies, {W:.1f} x {H:.1f} in)")


if __name__ == "__main__":
    main()
