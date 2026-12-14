#!/usr/bin/env python3
"""telomere_census.py FASTA OUT_TSV [NAMING_CSV] [MIN_CHR_BP] [KMER]

Every telomere-repeat array in an assembly, on every sequence (chromosome-scale or not), and whether
it ends a contig. Arrays follow the rules of GENESPACE find_telomeres: exact KMER or reverse-complement
hits, merged across gaps < 20 bp, >= 200 bp long, >= 75% covered by hits. A contig is a gap-free
stretch (gap = run of >= 100 N). An array within 1 kb of a contig end, on the strand that belongs at
that end (C-rich at a left end, G-rich at a right end), is a chromosome end the assembler reached;
one in the middle of a contig is an interstitial repeat.
Read-only. Prints a summary; writes one row per array to OUT_TSV. ~3 min and ~2 GB for 7.4 Gb.
"""
import bisect
import csv
import re
import sys
import time

fa, out = sys.argv[1], sys.argv[2]
naming = sys.argv[3] if len(sys.argv) > 3 else ""
MINCHR = float(sys.argv[4]) if len(sys.argv) > 4 else 5e7
K = (sys.argv[5] if len(sys.argv) > 5 else "CCCTAAA").upper()
RC = K.translate(str.maketrans("ACGT", "TGCA"))[::-1]
GK = K if K.count("G") >= RC.count("G") else RC    # G-rich unit: belongs at right ends
CK = RC if GK == K else K                          # C-rich unit: belongs at left ends
HIT = re.compile(CK + "|" + GK)
GAP = re.compile("N{100,}")
END_BP, CTG_END = 10_000, 1_000
t0 = time.time()

lab = {}
if naming:
    try:
        with open(naming) as fh:
            rd = csv.reader(fh)
            next(rd, None)
            for row in rd:
                if len(row) >= 2:
                    lab[row[0]] = row[1]
    except OSError:
        pass

rows = []
tot = {"n": 0, "big": 0, "big_bp": 0, "small_bp": 0}


def scan(name, seq):
    seq = seq.upper()
    L = len(seq)
    big = L >= MINCHR
    tot["n"] += 1
    tot["big"] += big
    tot["big_bp" if big else "small_bp"] += L
    gs, ge = [], []
    for m in GAP.finditer(seq):
        gs.append(m.start())
        ge.append(m.end())
    cl = []
    for m in HIT.finditer(seq):
        s, e, c = m.start(), m.end(), m.group() == CK
        if cl and s - cl[-1][1] < 20:
            cl[-1][1] = e
            cl[-1][2] += c
            cl[-1][3] += not c
        else:
            cl.append([s, e, int(c), int(not c)])
    for s, e, nc, ng in cl:
        w = e - s
        if w < 200 or (nc + ng) * len(K) / w < 0.75:
            continue
        j = bisect.bisect_right(ge, s)
        cs = ge[j - 1] if j else 0                 # its contig: from the gap before it ...
        j = bisect.bisect_left(gs, e)
        ce = gs[j] if j < len(gs) else L           # ... to the gap after it
        strand = "C-rich" if nc >= ng else "G-rich"
        dl, dr = s - cs, ce - e
        cside = "left" if dl <= dr else "right"
        fits = (cside == "left") == (strand == "C-rich")
        dseq = min(s, L - e)
        if min(dl, dr) <= CTG_END and fits:
            if dseq <= END_BP:
                verdict = "chromosome end, at the scaffold end"
            else:
                verdict = "chromosome end, but inside the scaffold next to a gap"
        elif min(dl, dr) <= CTG_END:
            verdict = "at a contig end, but the wrong strand for that end"
        else:
            verdict = "interstitial (inside a contig)"
        rows.append({"scaffold": name, "label": lab.get(name, ""), "scaffold_Mb": round(L / 1e6, 3),
                     "chromosome_scale": "yes" if big else "no", "start": s + 1, "end": e,
                     "kb": round(w / 1e3, 2), "n_" + CK: nc, "n_" + GK: ng, "strand": strand,
                     "contig_start": cs + 1, "contig_end": ce, "contig_kb": round((ce - cs) / 1e3, 1),
                     "contig_end_side": cside, "dist_to_contig_end_kb": round(min(dl, dr) / 1e3, 2),
                     "scaffold_end_side": "left" if s <= L - e else "right",
                     "dist_to_scaffold_end_kb": round(dseq / 1e3, 1), "verdict": verdict})


name, buf = None, []
with open(fa) as fh:
    for line in fh:
        if line.startswith(">"):
            if name is not None:
                scan(name, "".join(buf))
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name is not None:
        scan(name, "".join(buf))

cols = ["scaffold", "label", "scaffold_Mb", "chromosome_scale", "start", "end", "kb", "n_" + CK, "n_" + GK,
        "strand", "contig_start", "contig_end", "contig_kb", "contig_end_side", "dist_to_contig_end_kb",
        "scaffold_end_side", "dist_to_scaffold_end_kb", "verdict"]
with open(out, "w", newline="") as fo:
    wr = csv.DictWriter(fo, fieldnames=cols, delimiter="\t")
    wr.writeheader()
    wr.writerows(rows)

big = [r for r in rows if r["chromosome_scale"] == "yes"]
small = [r for r in rows if r["chromosome_scale"] == "no"]
print(f"{fa}: {tot['n']} sequences in {(time.time() - t0) / 60:.1f} min")
print(f"  {tot['big']} chromosome-scale (>= {MINCHR / 1e6:g} Mb, {tot['big_bp'] / 1e9:.2f} Gb) = {2 * tot['big']} chromosome ends;"
      f" {tot['n'] - tot['big']} smaller ({tot['small_bp'] / 1e9:.2f} Gb)")
print(f"telomere arrays ({CK}/{GK}, >= 200 bp, GENESPACE rules): {len(rows)}   [n, of which >= 1 kb]")
for v in ["chromosome end, at the scaffold end", "chromosome end, but inside the scaffold next to a gap",
          "interstitial (inside a contig)", "at a contig end, but the wrong strand for that end"]:
    for where, rs in (("chromosome-scale", big), ("smaller", small)):
        x = [r for r in rs if r["verdict"] == v]
        print(f"  {v:56s} on {where:16s} scaffolds: {len(x):4d}  [{sum(r['kb'] >= 1 for r in x)}]")
show = sorted([r for r in rows if r["kb"] >= 1 or r["verdict"].startswith("chromosome end")],
              key=lambda r: -r["kb"])[:40]
if show:
    print("arrays >= 1 kb, and every array that ends a contig (largest first, at most 40):")
    for r in show:
        print(f"  {r['scaffold']:13s} {r['label']:10s} {r['scaffold_Mb']:8.2f} Mb  {r['start']:>11,}  {r['kb']:7.2f} kb"
              f"  {r['strand']}  contig {r['contig_kb']:9.1f} kb, {r['dist_to_contig_end_kb']:g} kb from its"
              f" {r['contig_end_side']} end; {r['dist_to_scaffold_end_kb']:g} kb from the scaffold's"
              f" {r['scaffold_end_side']} end: {r['verdict']}")
print(f"wrote {out}")
