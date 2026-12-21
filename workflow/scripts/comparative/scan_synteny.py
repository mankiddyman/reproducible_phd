#!/usr/bin/env python3
"""scan_synteny.py -- step 6 of the plan "Branch-level loss scan over seven origins, verified on genomes", for the
panel genes of step 5: does the place of a gene that the panel calls absent or a remnant lie empty between
conserved neighbours, hold a fragment, hold a gene the panel missed, or sit at an assembly gap?

A sequence search alone cannot tell a lost gene from one it did not find (too divergent for the queries, or on
sequence the assembly lacks). Synteny can: in a close relative that has the gene, its neighbours are known; where
those neighbours lie together in the genome that seems to lack it, the gene's place lies between them, and that
stretch can be searched with every sensitive tool at hand.

Terms
  case      a gene x genome the panel calls absent or remnant (<out>/panel/calls.tsv), the published calls it does
            not reproduce among them (controls_check.tsv)
  source    a genome where the panel found the gene at a locus on OrthoFinder's sequences (loci.tsv): intact,
            truncated or a remnant. Nearest first on the declared tree (the sister clade, then the next ring up),
            within a ring intact before truncated before remnant; at most 3 genomes and 2 loci in each. A remnant
            marks the gene's place as well as an intact copy does: on 2026-12-17 Chionographis KNL2 took its slot
            from Luzula, an intact copy two rings out, and landed in the wrong place, while Chamaelirium keeps a
            remnant of KNL2 at the orthologous locus (Kuo 2025, Supp. Fig. 6). The source protein is the annotated
            copy at that locus if it is a member of the gene, else the translation of the panel's best alignment
            there. A member of the gene where the panel kept no locus (a call noted "annotation only") is a source
            too, at its gene's place in the GFF3 (2026-12-21: Nepenthes' KNL2 had no panel locus, so the Droseraceae
            took Fragaria, a ring further out); --out-dir writes a run like that apart from step 6's results
  anchors   the 15 annotated genes on each side of the source locus whose OrthoFinder family has at most 3x the
            genome's usual copies per gene in the source genome and between 1 and 3x in the case genome, and holds
            none of the gene's members (big families place nothing)
  block     anchors that lie together in the case genome: on one sequence, within 200 annotated genes, at least 5
            distinct anchors, in the source's order or reversed (Spearman |rho| >= 0.6 between their order in the
            source and in the case genome). Up to 3 blocks per source locus (homeologs, subgenomes)
  slot      the stretch of a block between the nearest anchor found on each side of the gene (the innermost by the
            source's order), plus 5 kb on each side. With anchors on one side only, the next 5 genes or 200 kb from
            the innermost anchor, whichever is shorter ("anchors on one side"). Where the innermost anchors stand in
            the wrong order, the stretch they span ("anchors out of order")
  evidence  in each slot, with the gene's proteins: the panel's queries for that genome and the source proteins
            1) miniprot (--outs=0.1 -p 0.1 --outc=0.05 -N 50; intron windows of 200, 10 and 2 kb, as the
               panel: with a wide window miniprot can join a gene to a similar gene a few kb away)
            2) DIAMOND blastx --ultra-sensitive on 20-kb pieces (2-kb overlap), bitscore >= 35, every HSP
            3) the annotated genes in the slot, their proteins searched with DIAMOND blastp
            Each piece of evidence counts for the gene only when its nearest protein, among the Arabidopsis
            proteome and the proteins of all panel genes (queries and source proteins), is a protein of the gene:
            an H3 gene in CENH3's slot is nearer to an Arabidopsis H3, a kinase in MPS1's to another kinase. The
            source proteins are the close relatives' copies, so a fast gene is judged against its nearest kin and
            not only against Arabidopsis
Verdicts (fixed before results)
  per slot     gene there      a clean alignment (no frameshift, no in-frame stop) over >= 50% of one of the
                               gene's proteins, or an annotated gene whose protein covers >= 50% of it
               fragment there  anything of the gene over >= 10% of one of its proteins (alignment, blastx hits
                               joined, or an annotated gene), but nothing clean over 50%
               empty           less than 10% of each of the gene's proteins
               flags           "gap": a run of >= 10 N in the slot; "sequence end": the slot reaches within 10 kb
                               of a sequence end
  per case     gene in its slot          a slot has the gene: the panel's call missed it (or set it aside; see
                                         aside.tsv)
               fragment in its slot      a slot holds a fragment and none the gene: a remnant at its place
               gap or sequence end       no fragment or gene, and a slot is flagged: the assembly cannot tell
               slot empty                every slot is empty and unflagged: the gene's place lies empty between
                                         conserved neighbours (the plan's case 1)
               no syntenic block         no source, or no block found from any source locus
Outputs in <out>/synteny/: cases.tsv, slots.tsv (with each slot's runs of >= 10 N and their bp), slot_evidence.tsv,
slot_genes.tsv, summary_synteny.txt, slots.json (every slot's block, for plot_slot_synteny.py), blocks.json (each
case with the block of its deciding slot, for --draw-only) and synteny.png: A) every case as a
cell of a genome x gene grid, genomes grouped by transition; B) micro-synteny of up to 16 cases, grouped by genome:
published calls the panel does not reproduce, then slots empty in holocentric genomes, genes found in their slot,
fragments in holocentric genomes (a figure_note in the config is printed above it).

usage: python3 scan_synteny.py --config config/gene_scan_analysis.yaml [--miniprot P] [--diamond P] [--threads 8]
       [--cases S:U,S:U]    (only these cases, e.g. Chionographis_japonica:CENH3)
       [--draw-only]        (redraw synteny.png from blocks.json and the config; no search, no miniprot or DIAMOND)
       [--cases SP:GENE,..]  (only these cases, whatever the panel's call)  [--sources SP,..] (sources from these only)
Run from the repository root after scan_panel.py call. Standard library, PyYAML, miniprot and DIAMOND; matplotlib
for the figure (skipped with a message if it is missing).
"""
import argparse
import collections
import csv
import json
import os
import re
import shutil
import statistics
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_orthofinder_runs import run_tables  # noqa: E402
from scan_genome_check import (GFF3, PROTEINS, load_cfg, outgroup_rings, parse_newick, read_fasta,  # noqa: E402
                               read_tsv, seq_lengths, write_tsv)
from scan_panel import PANEL, blastp, makedb, parse_gff_trans, read_panel, read_roles, write_fasta  # noqa: E402

N_SRC, N_SRC_LOCI = 3, 2      # source genomes per case, loci per source genome
FLANK = 15                    # anchors on each side of the source locus
MAXC = 3                      # anchor families: at most 3x the genome's usual copies per gene
SPAN = 200                    # annotated genes a block may span in the case genome
MIN_ANCH, MIN_RHO = 5, 0.6    # distinct anchors in a block; |Spearman rho| of their order
MAX_BLOCKS, MAX_TRIES = 3, 12  # blocks kept per source locus; windows tried
PAD = 5000                    # bp added on each side of a slot
ONE_GENES, ONE_BP = 5, 200_000  # a one-sided slot: the next 5 genes or 200 kb
MAX_SLOT = 10_000_000         # longer slots are reported, not searched
GAP_N, END_BP = 10, 10_000    # a gap: >= 10 N; a sequence end: within 10 kb
GENE_COV, FRAG_COV = 0.5, 0.1
MIN_TRANS = 30                # shorter translations are not judged
MP_SLOT = ["--gff", "--trans", "--outs=0.1", "-p", "0.1", "--outc=0.05", "-N", "50"]
MP_PASSES = (("", []), (".g10k", ["-G", "10k"]), (".g2k", ["-G", "2k"]))   # as the panel: 200, 10, 2 kb
BX_PIECE, BX_STEP, BX_BITS = 20_000, 18_000, 35
STATUS_RANK = {"intact": 0, "truncated": 1, "remnant": 2}
VERDICTS = ("gene in its slot", "fragment in its slot", "gap or sequence end", "slot empty", "no syntenic block",
            "not tested")
DETAIL_MAX = 16               # micro-synteny rows in the figure


# ------------------------------------------------------------------------------------------------ inputs
def gene_table(path):
    """GFF3 -> ({contig: [(start, end, gene id)] sorted}, {gene or transcript id: gene id})"""
    by, alias = collections.defaultdict(list), {}
    if not os.path.exists(path):
        return {}, {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            if len(f) < 9:
                continue
            if f[2] == "gene":
                m = re.search(r"(?:^|;)ID=([^;\n]+)", f[8])
                if m:
                    by[f[0]].append((int(f[3]), int(f[4]), m.group(1)))
                    alias[m.group(1)] = m.group(1)
            elif f[2] in ("mRNA", "transcript"):
                m = re.search(r"(?:^|;)ID=([^;\n]+)", f[8])
                p = re.search(r"(?:^|;)Parent=([^;\n]+)", f[8])
                if m and p:
                    alias.setdefault(m.group(1), p.group(1))
    for c in by:
        by[c].sort()
    return dict(by), alias


class Genome:
    """one genome's annotation placed against OrthoFinder: gene order per sequence and each gene's family"""

    def __init__(self, sp, groups):
        self.sp = sp
        self.by, self.alias = gene_table(GFF3.format(sp=sp))
        self.pos = {g: (c, i) for c, lst in self.by.items() for i, (_, _, g) in enumerate(lst)}
        self.fam, self.size, self.pid = {}, collections.Counter(), {}
        n_all = n_placed = 0
        for fam, d in groups.items():
            for p in d.get(sp, []):
                n_all += 1
                self.size[fam] += 1
                g = self.alias.get(p, p)
                if g in self.pos:
                    n_placed += 1
                    self.fam[g] = fam
                    self.pid.setdefault(g, p)
        self.placed = (n_placed, n_all)


def fetch(path, want):
    """{contig: [(lo, hi)]} (1-based, inclusive) -> {(contig, lo, hi): upper-case sequence}; seeks through a .fai
    that is newer than the FASTA, else reads the FASTA once"""
    out = {}
    if not path or not want:
        return out
    fai = path + ".fai"
    if os.path.exists(fai) and os.path.getmtime(fai) >= os.path.getmtime(path):
        idx = {}
        with open(fai) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 5:
                    idx[f[0]] = tuple(int(x) for x in f[1:5])
        with open(path, "rb") as fh:
            for c, ivs in want.items():
                if c not in idx:
                    continue
                ln, off, lb, lw = idx[c]
                for lo, hi in ivs:
                    a0, b0 = max(1, lo) - 1, min(ln, hi) - 1
                    if b0 < a0:
                        out[(c, lo, hi)] = ""
                        continue
                    a = off + a0 // lb * lw + a0 % lb
                    b = off + b0 // lb * lw + b0 % lb
                    fh.seek(a)
                    raw = fh.read(b - a + 1)
                    out[(c, lo, hi)] = raw.replace(b"\n", b"").replace(b"\r", b"").decode().upper()
        return out
    cur, buf = None, []

    def flush():
        if cur in want:
            s = "".join(buf).upper()
            for lo, hi in want[cur]:
                out[(cur, lo, hi)] = s[max(1, lo) - 1:hi]

    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                flush()
                w = line[1:].split()
                cur, buf = (w[0] if w else ""), []
            elif cur in want:
                buf.append(line.strip())
    flush()
    return out


# ------------------------------------------------------------------------------------------------ blocks
def spearman(x, y):
    def ranks(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        r, i = [0.0] * len(v), 0
        while i < len(v):
            j = i
            while j + 1 < len(v) and v[order[j + 1]] == v[order[i]]:
                j += 1
            for k in range(i, j + 1):
                r[order[k]] = (i + j) / 2
            i = j + 1
        return r
    if len(x) < 2:
        return 0.0
    rx, ry = ranks(x), ranks(y)
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    sxy = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    sxx, syy = sum((a - mx) ** 2 for a in rx), sum((b - my) ** 2 for b in ry)
    return sxy / (sxx * syy) ** 0.5 if sxx > 0 and syy > 0 else 0.0


def find_blocks(hits):
    """hits [(contig, gene rank, anchor offset)] -> blocks, best first: the window of <= SPAN genes on one sequence
    with the most distinct anchors, taken out and the search repeated; a window counts when it has >= MIN_ANCH
    distinct anchors in collinear order (|rho| >= MIN_RHO)"""
    left = collections.defaultdict(list)
    for c, i, o in hits:
        left[c].append((i, o))
    for c in left:
        left[c].sort()
    out = []
    for _ in range(MAX_TRIES):
        best = None
        for c, v in left.items():
            cnt, j = collections.Counter(), 0
            for k in range(len(v)):
                cnt[v[k][1]] += 1
                while v[k][0] - v[j][0] > SPAN:
                    cnt[v[j][1]] -= 1
                    if not cnt[v[j][1]]:
                        del cnt[v[j][1]]
                    j += 1
                key = (len(cnt), -(v[k][0] - v[j][0]), c)
                if best is None or key[:2] > best[0][:2]:
                    best = (key, c, j, k)
        if best is None or best[0][0] < MIN_ANCH:
            break
        _, c, j, k = best
        sel = left[c][j:k + 1]
        lo, hi = sel[0][0], sel[-1][0]
        per = collections.defaultdict(list)
        for i, o in sel:
            per[o].append(i)
        pts = sorted((o, statistics.median(v)) for o, v in per.items())
        rho = spearman([o for o, _ in pts], [r for _, r in pts])
        left[c] = [x for x in left[c] if not lo <= x[0] <= hi]
        if abs(rho) >= MIN_RHO:
            out.append(dict(contig=c, lo=lo, hi=hi, per=dict(per), rho=rho))
            if len(out) == MAX_BLOCKS:
                break
    return out


def slot_of(b, genes, clen):
    """a block -> (slot start, end, flags, innermost left and right anchor ranks)"""
    s = 1 if b["rho"] > 0 else -1
    per = b["per"]
    L = [o for o in per if o < 0]
    R = [o for o in per if o > 0]
    iL = statistics.median_low(per[max(L)]) if L else None
    iR = statistics.median_low(per[min(R)]) if R else None
    flags = []
    if iL is not None and iR is not None:
        a, z = (iL, iR) if s > 0 else (iR, iL)          # the genome order the block's direction expects
        if a < z:
            lo, hi = genes[a][1] + 1, genes[z][0] - 1
        else:
            lo, hi = min(genes[iL][0], genes[iR][0]), max(genes[iL][1], genes[iR][1])
            flags.append("anchors out of order")
    else:
        i = iL if iL is not None else iR
        after = (s > 0) == (iL is not None)              # the gene lies after anchor i in the genome
        flags.append("anchors on one side")
        if after:
            lo = genes[i][1] + 1
            j = i + ONE_GENES
            hi = min(lo + ONE_BP, genes[j][0] - 1 if j < len(genes) else clen)
        else:
            hi = genes[i][0] - 1
            j = i - ONE_GENES
            lo = max(hi - ONE_BP, genes[j][1] + 1 if j >= 0 else 1)
    if hi < lo:
        lo, hi = hi, lo
    return max(1, lo - PAD), min(clen, hi + PAD), flags, iL, iR


# ------------------------------------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", required=True)
    ap.add_argument("--panel", default=PANEL)
    ap.add_argument("--miniprot")
    ap.add_argument("--diamond")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--cases", default="", help="only these cases, as species:gene,species:gene (a case listed "
                                                "here is taken whatever the panel's call, an intact gene too)")
    ap.add_argument("--sources", default="", help="take sources from these genomes only (comma-separated), "
                                                  "e.g. Drosera_binata for SYN4's two copies")
    ap.add_argument("--draw-only", action="store_true", help="redraw synteny.png from blocks.json; no search")
    ap.add_argument("--out-dir", default="synteny",
                    help="folder under the config's out for this run (default synteny); another name keeps step 6's "
                         "results as they are")
    a = ap.parse_args()
    cfg = load_cfg(a.config)
    t0 = time.time()
    pdir = os.path.join(cfg["out"], "panel")
    sdir = os.path.join(cfg["out"], a.out_dir)
    if a.draw_only:
        bj = os.path.join(sdir, "blocks.json")
        if not os.path.exists(bj):
            sys.exit(f"{bj} missing: run scan_synteny.py without --draw-only first")
        fig_cases = load_blocks(bj)
        order_, roles_ = read_role_table(cfg["roles"])
        units_, _ = read_panel(a.panel)
        fig = os.path.join(sdir, "synteny.png")
        st = draw(fig, fig_cases, pick_detail(fig_cases, order_, list(units_), roles_), order_, roles_,
                  list(units_), cfg.get("figure_note", ""))
        print(f"figure: {fig} ({len(fig_cases)} cases from {bj}; micro-synteny of {st['rows']}, "
              f"{st['links']} anchor links)")
        return
    wdir = os.path.join(sdir, "work")
    os.makedirs(wdir, exist_ok=True)
    mp = a.miniprot or shutil.which("miniprot")
    dmd = a.diamond or shutil.which("diamond")
    if not mp or not dmd:
        sys.exit("needs miniprot and DIAMOND: give --miniprot and --diamond")
    log = open(os.path.join(sdir, "synteny.log"), "w")
    lines = []

    def say(s=""):
        print(s, flush=True)
        lines.append(s)

    for fn in ("calls.tsv", "loci.tsv", "members.tsv", "queries.tsv", "genomes.tsv", "at_all.faa"):
        if not os.path.exists(os.path.join(pdir, fn)):
            sys.exit(f"{pdir}/{fn} missing: run scan_panel.py call first")
    units, agi_unit = read_panel(a.panel)
    order, _ = read_roles(cfg["roles"])
    rank = {sp: i for i, sp in enumerate(order)}
    root = parse_newick(open(cfg["species_tree"]).read())
    _, groups, _ = run_tables(cfg["orthofinder"])
    calls = read_tsv(os.path.join(pdir, "calls.tsv"))
    call_of = {(r["species"], r["unit"]): r["call"] for r in calls}
    base = {}
    for r in calls:
        try:
            base[r["species"]] = max(1, int(r["copies_baseline"]))
        except (ValueError, KeyError):
            base.setdefault(r["species"], 1)
    loci = collections.defaultdict(list)
    for r in read_tsv(os.path.join(pdir, "loci.tsv")):
        loci[r["unit"]].append(r)
    members = read_tsv(os.path.join(pdir, "members.tsv"))
    mem_unit = {(r["species"], r["gene"]): r["unit"] for r in members}
    unit_fams = collections.defaultdict(set)
    for r in members:
        if r.get("family"):
            unit_fams[r["unit"]].add(r["family"])
    Q = {r["query"]: r for r in read_tsv(os.path.join(pdir, "queries.tsv"))}
    G = {r["species"]: r for r in read_tsv(os.path.join(pdir, "genomes.tsv"))}
    ctrl = {}
    if os.path.exists(os.path.join(pdir, "controls_check.tsv")):
        for r in read_tsv(os.path.join(pdir, "controls_check.tsv")):
            ctrl[(r["species"], r["unit"])] = r
    desc = {}
    if os.path.exists(os.path.join(pdir, "arabidopsis_descriptions.tsv")):
        with open(os.path.join(pdir, "arabidopsis_descriptions.tsv")) as fh:
            for line in fh:
                k, _, v = line.rstrip("\n").partition("\t")
                desc[k] = v
    only = {tuple(x.split(":", 1)) for x in a.cases.split(",") if ":" in x}

    # cases
    cases = [r for r in calls if (not only and r["call"] in ("absent", "remnant"))
             or (r["species"], r["unit"]) in only]
    only_src = {x for x in a.sources.split(",") if x}
    cases.sort(key=lambda r: (rank.get(r["species"], 999), list(units).index(r["unit"])
                              if r["unit"] in units else 999))
    say(f"step 6, synteny at the panel's absences and remnants (scan_synteny.py); "
        f"{len(cases)} cases ({sum(r['call'] == 'absent' for r in cases)} absent, "
        f"{sum(r['call'] == 'remnant' for r in cases)} remnant)")

    genomes = {}

    def genome(sp):
        if sp not in genomes:
            genomes[sp] = Genome(sp, groups)
        return genomes[sp]

    len_cache = {}

    def lengths(fa):
        if fa not in len_cache:
            len_cache[fa] = dict(seq_lengths(fa)) if fa and os.path.exists(fa) else {}
        return len_cache[fa]

    hits_cache = {}

    def panel_alignments(sp):
        if sp not in hits_cache:
            out = []
            for suffix in ("", ".g10k", ".g2k"):
                out += parse_gff_trans(os.path.join(pdir, "hits", f"{sp}.chr{suffix}.gff"), "chr", sp)
            hits_cache[sp] = out
        return hits_cache[sp]

    prot_cache = {}

    def proteome(sp):
        if sp not in prot_cache:
            fn = PROTEINS.format(sp=sp)
            prot_cache[sp] = read_fasta(fn) if os.path.exists(fn) else {}
        return prot_cache[sp]

    # the gene's proteins per case: the panel's queries aimed at that genome, and the source proteins
    qseq = {}
    for sp in {r["species"] for r in cases}:
        fn = os.path.join(pdir, "queries", f"{sp}.faa")
        if os.path.exists(fn):
            for k, v in read_fasta(fn).items():
                qseq[(sp, k)] = v
    plabel = {}                                         # protein label -> (unit, description)
    pseq = {}

    def add_protein(unit, what, seq):
        seq = seq.replace("*", "")
        for k, (u, w) in plabel.items():
            if u == unit and pseq[k] == seq:
                return k
        k = f"G{len(plabel) + 1:05d}|{unit}"
        plabel[k], pseq[k] = (unit, what), seq
        return k

    srows, erows, grows, crows = [], [], [], []
    slot_jobs = []                                      # (case index, slot record)
    case_info = []
    for ci, c in enumerate(cases):
        f, u = c["species"], c["unit"]
        info = dict(species=f, unit=u, call=c["call"], complex=c.get("complex", ""), sources=[], slots=[],
                    note="", proteins=[])
        case_info.append(info)
        gf = genome(f)
        if not gf.by:
            info["note"], info["verdict"] = f"no annotation for {f} ({GFF3.format(sp=f)})", "not tested"
            continue
        if not G.get(f, {}).get("chr_fa"):
            info["note"], info["verdict"] = f"no genome for {f} in genomes.tsv", "not tested"
            continue
        for k, v in qseq.items():
            if k[0] == f and Q.get(k[1], {}).get("name") == u and Q[k[1]]["kind"] == "gene":
                info["proteins"].append(add_protein(u, f"query {Q[k[1]]['species']}|{Q[k[1]]['gene']}", v))
        try:
            rings = outgroup_rings(root, {f})
        except SystemExit:
            rings = []
        ring_of = {x: i for i, ring in enumerate(rings) for x in ring}
        cand = [r for r in loci.get(u, []) if r["species"] != f and r["species"] in ring_of
                and r["status"] in STATUS_RANK and r.get("in_orthofinder_input") == "True" and r["file"] == "chr"]
        # an annotated member where the panel kept no locus (its call "annotation only") marks the gene's place as
        # well: on 2026-12-21 Nepenthes' KNL2 had no panel locus, so the Droseraceae took Fragaria, a ring further
        # out, as their source, and 5 of 6 slots ended at a gap or a sequence end
        have = {r["species"] for r in loci.get(u, []) if r["status"] in STATUS_RANK
                and r.get("in_orthofinder_input") == "True" and r["file"] == "chr"}
        for (msp, mg), mu in sorted(mem_unit.items()):
            if mu != u or msp == f or msp in have or msp not in ring_of:
                continue
            gm = genome(msp)
            gid = gm.alias.get(mg, mg)
            if gid not in gm.pos:
                continue
            cg, ig = gm.pos[gid]
            s0, e0, _ = gm.by[cg][ig]
            st0 = call_of.get((msp, u), "")
            cand.append(dict(species=msp, unit=u, status=st0 if st0 in STATUS_RANK else "remnant", coverage="",
                             in_orthofinder_input="True", file="chr", contig=cg, start=str(s0), end=str(e0),
                             annotated_genes=f"{mg}({u})", how="annotation only"))
        if only_src:
            cand = [r for r in cand if r["species"] in only_src]
        cand.sort(key=lambda r: (ring_of[r["species"]], STATUS_RANK[r["status"]], rank.get(r["species"], 999),
                                 -float(r["coverage"] or 0)))
        picked, per_sp = [], collections.Counter()
        for r in cand:
            if per_sp[r["species"]] >= N_SRC_LOCI or (r["species"] not in per_sp and len(per_sp) >= N_SRC):
                continue
            if not genome(r["species"]).by.get(r["contig"]):
                continue
            per_sp[r["species"]] += 1
            picked.append(r)
        if not picked:
            info["note"] = ("no source: no other genome has the gene (intact, truncated or a remnant) on "
                            "OrthoFinder's sequences with an annotation")
            info["verdict"] = "not tested"
            continue
        clen = dict(lengths(G[f]["chr_fa"]))
        clen.update(lengths(G[f].get("extra_fa", "")))
        for r in picked:
            src = r["species"]
            gs = genome(src)
            ls, le = int(r["start"]), int(r["end"])
            # source protein: the annotated member at the locus, else the panel's best alignment there
            sprot, swhat = "", ""
            for x in (r.get("annotated_genes") or "").split(","):
                m = re.match(r"^(.+)\((.+)\)$", x.strip())
                if m and m.group(2) == u:
                    s = proteome(src).get(m.group(1), "")
                    if len(s) > len(sprot):
                        sprot, swhat = s, f"source {src}|{m.group(1)}"
            if not sprot:
                best = None
                for h in panel_alignments(src):
                    q = Q.get(h["query"], {})
                    if q.get("name") == u and q.get("kind") == "gene" and h["contig"] == r["contig"] \
                            and h["start"] <= le and h["end"] >= ls and h["trans"]:
                        if best is None or h["aligned"] > best["aligned"]:
                            best = h
                if best:
                    sprot = best["trans"]
                    swhat = f"source {src}|{r['contig']}:{best['start']}-{best['end']} (panel alignment)"
            if len(sprot.replace("*", "")) >= MIN_TRANS:
                info["proteins"].append(add_protein(u, swhat, sprot))
            # anchors
            genes = gs.by[r["contig"]]
            lefts = [i for i in range(len(genes) - 1, -1, -1) if genes[i][1] < ls]
            rights = [i for i in range(len(genes)) if genes[i][0] > le]
            src_mid = ((lefts[0] if lefts else -1) + (rights[0] if rights else len(genes))) / 2
            anchors = []
            for side, lst in ((-1, lefts), (1, rights)):
                k = 0
                for i in lst:
                    fam = gs.fam.get(genes[i][2])
                    if not fam or fam in unit_fams[u] or gs.size[fam] > MAXC * base.get(src, 1):
                        continue
                    if not 1 <= gf.size.get(fam, 0) <= MAXC * base.get(f, 1):
                        continue
                    k += 1
                    anchors.append((side * k, genes[i][2], fam, i))
                    if k == FLANK:
                        break
            hits = []
            for o, gid, fam, i in anchors:
                for p in groups[fam].get(f, []):
                    g = gf.alias.get(p, p)
                    if g in gf.pos:
                        hits.append((gf.pos[g][0], gf.pos[g][1], o))
            blocks = find_blocks(hits)
            st_shown = r["status"] + (", annotation only" if r.get("how") else "")
            src_rec = dict(species=src, locus=f"{r['contig']}:{ls}-{le}", status=st_shown,
                           protein=swhat or "none", anchors=len(anchors), blocks=len(blocks), ring=ring_of[src])
            info["sources"].append(src_rec)
            for bi, b in enumerate(blocks):
                genes_f = gf.by[b["contig"]]
                cl = clen.get(b["contig"], genes_f[-1][1])
                lo, hi, flags, iL, iR = slot_of(b, genes_f, cl)
                rec = dict(case=ci, species=f, unit=u, source=src, source_locus=src_rec["locus"],
                           source_ring=ring_of[src], source_status=st_shown,
                           source_genes=r.get("annotated_genes", ""),
                           contig=b["contig"], lo=lo, hi=hi, flags=flags, rho=b["rho"],
                           n_anchors=len(b["per"]), n_anchor_total=len(anchors), block=(b["lo"], b["hi"]),
                           iL=iL, iR=iR, per=b["per"], anchors=anchors, src_genes=genes,
                           src_contig=r["contig"], src_span=(ls, le), src_mid=src_mid, clen=cl)
                info["slots"].append(rec)
                slot_jobs.append(rec)
    say(f"annotated genes placed: OrthoFinder genes found in each GFF3 (a low share means the ids differ)")
    for sp in sorted(genomes, key=lambda x: rank.get(x, 999)):
        n, t = genomes[sp].placed
        say(f"  {sp:<26} {n}/{t}" + ("" if t and n >= 0.9 * t else "   LOW: anchors there are unreliable"))

    # sequences of the slots
    by_file = collections.defaultdict(lambda: collections.defaultdict(list))
    for rec in slot_jobs:
        g = G[rec["species"]]
        if rec["hi"] - rec["lo"] + 1 > MAX_SLOT:
            rec["flags"].append(f"slot over {MAX_SLOT // 1_000_000} Mb, not searched")
            rec["seq"] = None
            continue
        fa = g["chr_fa"]
        if g.get("extra_fa") and rec["contig"] not in lengths(g["chr_fa"]):
            fa = g["extra_fa"]
        rec["fa"] = fa
        by_file[fa][rec["contig"]].append((rec["lo"], rec["hi"]))
    seqs = {}
    for fa, want in by_file.items():
        seqs[fa] = fetch(fa, want)
    for rec in slot_jobs:
        if "fa" not in rec:
            continue
        rec["seq"] = seqs[rec["fa"]].get((rec["contig"], rec["lo"], rec["hi"]), "")
        runs = [len(x) for x in re.findall(f"N{{{GAP_N},}}", rec["seq"])]
        rec["gap_runs"], rec["gap_bp"] = len(runs), sum(runs)
        if runs:
            rec["flags"].append("gap")
        if rec["lo"] <= END_BP or rec["hi"] >= rec["clen"] - END_BP:
            rec["flags"].append("sequence end")

    # owner database: the Arabidopsis proteome and every panel gene protein used here
    owner_fa = os.path.join(wdir, "owners.faa")
    with open(owner_fa, "w") as out, open(os.path.join(pdir, "at_all.faa")) as fh:
        out.write(fh.read())
        for k in plabel:
            out.write(f">{k}\n{pseq[k]}\n")
    makedb(dmd, owner_fa, os.path.join(wdir, "owners"), log)

    def unit_of(lbl):
        if lbl.startswith("AT|"):
            return agi_unit.get(lbl[3:])
        return plabel[lbl][0] if lbl in plabel else None

    def owner(rows):
        """rows of one query -> (is the nearest protein the gene's?, nearest label, its bitscore)"""
        if not rows:
            return None, "", 0.0
        top = max(x["bits"] for x in rows)
        tops = sorted({x["s"] for x in rows if x["bits"] == top})
        return {unit_of(x) for x in tops}, tops[0], top

    def describe(lbl):
        if lbl.startswith("AT|"):
            return f"{lbl} {desc.get(lbl[3:], '')}".strip()
        return f"{plabel[lbl][1]}" if lbl in plabel else lbl

    # 1) miniprot in each slot
    trans, tid = [], {}
    for si, rec in enumerate(slot_jobs):
        rec["id"] = f"s{si + 1:03d}"
        rec["aln"], rec["bx"], rec["genes"] = [], [], []
        if not rec.get("seq"):
            continue
        info = case_info[rec["case"]]
        sfa = os.path.join(wdir, f"{rec['id']}.fa")
        qfa = os.path.join(wdir, f"{rec['id']}.q.faa")
        write_fasta(sfa, [("slot", rec["seq"])])
        write_fasta(qfa, [(k, pseq[k]) for k in dict.fromkeys(info["proteins"])])
        if not info["proteins"]:
            continue
        for suffix, extra in MP_PASSES:
            gff = os.path.join(wdir, f"{rec['id']}{suffix}.gff")
            with open(gff, "w") as fh:
                p = subprocess.run([mp, "-t", str(a.threads)] + MP_SLOT + extra + [sfa, qfa], stdout=fh, stderr=log)
            if p.returncode != 0:
                sys.exit(f"miniprot failed on slot {rec['id']} (exit {p.returncode}); see {sdir}/synteny.log")
            for h in parse_gff_trans(gff, "slot", rec["species"]):
                key = (h["query"], h["start"], h["end"], h["aligned"])
                if any((x["query"], x["start"], x["end"], x["aligned"]) == key for x in rec["aln"]):
                    continue
                h["cov"] = h["aligned"] / max(h["qlen"], 1)
                h["clean"] = h["fs"] == 0 and h["st"] == 0
                t = h["trans"].replace("*", "")
                if len(t) >= MIN_TRANS:
                    if t not in tid:
                        tid[t] = f"t{len(tid) + 1}"
                        trans.append((tid[t], t))
                    h["tid"] = tid[t]
                rec["aln"].append(h)
    tfa = os.path.join(wdir, "translations.faa")
    write_fasta(tfa, trans)
    trows = collections.defaultdict(list)
    for r in blastp(dmd, tfa, os.path.join(wdir, "owners"), os.path.join(wdir, "translations_vs_owners.tsv"),
                    a.threads, "1e-3", 50, log, mode="--sensitive"):
        trows[r["q"]].append(r)
    for rec in slot_jobs:
        for h in rec["aln"]:
            us, lbl, bits = owner(trows.get(h.get("tid"), []))
            h["owned"] = bool(us) and us == {rec["unit"]}
            h["nearest"] = describe(lbl) if lbl else "no hit"

    # 2) blastx on pieces of each slot
    pfa = os.path.join(wdir, "pieces.fa")
    with open(pfa, "w") as fh:
        for rec in slot_jobs:
            s = rec.get("seq") or ""
            for off in range(0, max(1, len(s) - (BX_PIECE - BX_STEP)), BX_STEP):
                piece = s[off:off + BX_PIECE]
                if len(piece.replace("N", "")) >= 300:
                    fh.write(f">{rec['id']}:{off}\n{piece}\n")
    bx_out = os.path.join(wdir, "pieces_vs_owners.tsv")
    if os.path.getsize(pfa) > 0:
        cmd = [dmd, "blastx", "-q", pfa, "-d", os.path.join(wdir, "owners"), "-o", bx_out, "--ultra-sensitive",
               "--min-score", str(BX_BITS), "-k", "25", "--max-hsps", "0", "--threads", str(a.threads), "--quiet",
               "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qstart", "qend", "sstart", "send", "evalue",
               "bitscore", "qlen", "slen"]
        p = subprocess.run(cmd, capture_output=True, text=True)
        log.write(p.stderr)
        if p.returncode != 0:
            sys.exit(f"diamond blastx failed:\n{p.stderr[-2000:]}")
    else:
        open(bx_out, "w").close()
    by_id = {rec["id"]: rec for rec in slot_jobs}
    raw = collections.defaultdict(list)
    with open(bx_out) as fh:
        for line in fh:
            f_ = line.rstrip("\n").split("\t")
            if len(f_) < 12:
                continue
            sid, _, off = f_[0].rpartition(":")
            rec = by_id.get(sid)
            if rec is None:
                continue
            qs, qe = int(f_[4]), int(f_[5])
            a0, b0 = min(qs, qe) + int(off), max(qs, qe) + int(off)   # 1-based within the slot
            raw[sid].append(dict(s=f_[1], pid=float(f_[2]), a=a0, b=b0, strand="+" if qe >= qs else "-",
                                 ss=int(f_[6]), se=int(f_[7]), bits=float(f_[9]), slen=int(f_[11])))
    for sid, rows in raw.items():
        rec = by_id[sid]
        # each hit of the gene counts only where no protein of another gene scores higher on the same stretch
        for h in rows:
            if unit_of(h["s"]) != rec["unit"]:
                continue
            rival = max((x["bits"] for x in rows if x["strand"] == h["strand"] and unit_of(x["s"]) != rec["unit"]
                         and min(x["b"], h["b"]) - max(x["a"], h["a"]) + 1 >= 0.5 * min(x["b"] - x["a"] + 1,
                                                                                    h["b"] - h["a"] + 1)),
                        default=0.0)
            h["owned"] = h["bits"] > rival
            rec["bx"].append(h)

    # 3) annotated genes in each slot
    gq = []
    for rec in slot_jobs:
        gf = genome(rec["species"])
        for st, en, gid in gf.by.get(rec["contig"], []):
            if en >= rec["lo"] and st <= rec["hi"]:
                pid = gf.pid.get(gid)
                s = proteome(rec["species"]).get(pid, "") if pid else ""
                g = dict(gene=gid, start=st, end=en, family=gf.fam.get(gid, ""), length=len(s),
                         member=mem_unit.get((rec["species"], pid or gid), ""), qid=f"{rec['id']}~{gid}")
                rec["genes"].append(g)
                if len(s) >= MIN_TRANS:
                    gq.append((g["qid"], s))
    gfa = os.path.join(wdir, "slot_genes.faa")
    write_fasta(gfa, gq)
    grows_raw = collections.defaultdict(list)
    for r in blastp(dmd, gfa, os.path.join(wdir, "owners"), os.path.join(wdir, "slot_genes_vs_owners.tsv"),
                    a.threads, "1e-3", 50, log, mode="--sensitive"):
        grows_raw[r["q"]].append(r)
    for rec in slot_jobs:
        for g in rec["genes"]:
            rows = grows_raw.get(g["qid"], [])
            us, lbl, bits = owner(rows)
            g["owned"] = bool(us) and us == {rec["unit"]}
            g["nearest"] = describe(lbl) if lbl else "no hit"
            g["cov"] = 0.0
            if g["owned"]:
                for x in rows:
                    if x["s"] == lbl:
                        g["cov"] = max(g["cov"], (x["se"] - x["ss"] + 1) / max(x["slen"], 1))

    # verdicts per slot
    for rec in slot_jobs:
        own = [h for h in rec["aln"] if h["owned"]]
        clean = max((h["cov"] for h in own if h["clean"]), default=0.0)
        anyc = max((h["cov"] for h in own), default=0.0)
        bxc, bxp = 0.0, ""
        for k in set(h["s"] for h in rec["bx"] if h["owned"]):
            hk = [h for h in rec["bx"] if h["owned"] and h["s"] == k]
            iv = sorted((min(h["ss"], h["se"]), max(h["ss"], h["se"])) for h in hk)
            tot, cs, ce = 0, None, None
            for x0, x1 in iv:
                if cs is None or x0 > ce + 1:
                    if cs is not None:
                        tot += ce - cs + 1
                    cs, ce = x0, x1
                else:
                    ce = max(ce, x1)
            if cs is not None:
                tot += ce - cs + 1
            cov = tot / max(hk[0]["slen"], 1)
            if cov > bxc:
                bxc, bxp = cov, k
        gcov = max((g["cov"] for g in rec["genes"] if g["owned"]), default=0.0)
        rec["clean_cov"], rec["any_cov"], rec["bx_cov"], rec["gene_cov"] = clean, anyc, bxc, gcov
        if rec.get("seq") is None:
            rec["verdict"] = "not searched"
        elif clean >= GENE_COV or gcov >= GENE_COV:
            rec["verdict"] = "gene there"
        elif max(anyc, bxc, gcov) >= FRAG_COV:
            rec["verdict"] = "fragment there"
        else:
            rec["verdict"] = "empty"
        best = max(own, key=lambda h: (h["clean"], round(h["cov"], 2), -(h["end"] - h["start"])), default=None)
        others = sorted((h for h in rec["aln"] if not h["owned"] and h["cov"] >= FRAG_COV), key=lambda h: -h["cov"])
        ev = []
        if best:
            ev.append(f"best alignment {best['cov']:.2f} of {describe(best['query'])}"
                      f"{'' if best['clean'] else ' (frameshift or stop)'} at {rec['contig']}:"
                      f"{rec['lo'] + best['start'] - 1}-{rec['lo'] + best['end'] - 1}")
        if bxc:
            ev.append(f"blastx {bxc:.2f} of {describe(bxp)}")
        og = [g for g in rec["genes"] if g["owned"]]
        if og:
            ev.append("annotated: " + ", ".join(f"{g['gene']} ({g['cov']:.2f}{', member ' + g['member'] if g['member'] else ''})"
                                                for g in og))
        if others:
            ev.append(f"set aside: {len(others)} alignment(s) nearer another gene, best {others[0]['cov']:.2f} "
                      f"(nearest {others[0]['nearest'][:60]})")
        rec["evidence"] = "; ".join(ev) or "nothing of the gene"

    # verdicts per case
    for info in case_info:
        if info.get("verdict") == "not tested":
            continue
        sl = [x for x in info["slots"] if x.get("verdict") not in (None, "not searched")]
        if not info["slots"]:
            info["verdict"] = "no syntenic block"
            info["note"] = "no block: the anchors of " + ", ".join(
                f"{s_['species']} ({s_['anchors']} anchors)" for s_ in info["sources"]) + " do not lie together"
        elif not sl:
            info["verdict"], info["note"] = "no syntenic block", "every slot too long to search"
        elif any(x["verdict"] == "gene there" for x in sl):
            info["verdict"] = "gene in its slot"
        elif any(x["verdict"] == "fragment there" for x in sl):
            info["verdict"] = "fragment in its slot"
        elif any(("gap" in x["flags"] or "sequence end" in x["flags"]) for x in sl):
            info["verdict"] = "gap or sequence end"
        else:
            info["verdict"] = "slot empty"

    # tables
    for info in case_info:
        cc = ctrl.get((info["species"], info["unit"]), {})
        best = None
        for x in info["slots"]:
            k = ({"gene there": 0, "fragment there": 1, "empty": 2}.get(x.get("verdict"), 3),
                 -max(x.get("clean_cov", 0), x.get("any_cov", 0), x.get("bx_cov", 0)), x.get("source_ring", 9))
            if best is None or k < best[0]:
                best = (k, x)
        info["best"] = best[1] if best else None
        crows.append([info["species"], info["unit"], info["complex"], info["call"], cc.get("expected", ""),
                      cc.get("verdict", ""), info["verdict"], len(info["sources"]), len(info["slots"]),
                      (f"{best[1]['id']} {best[1]['contig']}:{best[1]['lo']}-{best[1]['hi']} "
                       f"(from {best[1]['source']}): {best[1].get('evidence', '')}") if best else "",
                      "; ".join(f"{s['species']} {s['locus']} {s['status']}, {s['anchors']} anchors, "
                                f"{s['blocks']} block(s)" for s in info["sources"]),
                      info["note"]])
        for x in info["slots"]:
            srows.append([x["id"], x["species"], x["unit"], x["source"], x["source_locus"], x["contig"], x["lo"],
                          x["hi"], x["hi"] - x["lo"] + 1, x["n_anchors"], x["n_anchor_total"], f"{x['rho']:.2f}",
                          ",".join(x["flags"]), x.get("verdict", ""), f"{x.get('clean_cov', 0):.2f}",
                          f"{x.get('any_cov', 0):.2f}", f"{x.get('bx_cov', 0):.2f}", f"{x.get('gene_cov', 0):.2f}",
                          x.get("evidence", ""), x.get("gap_runs", ""), x.get("gap_bp", ""), x.get("source_genes", "")])
            for h in x.get("aln", []):
                erows.append([x["id"], x["species"], x["unit"], "miniprot", describe(h["query"]),
                              x["contig"], x["lo"] + h["start"] - 1, x["lo"] + h["end"] - 1, f"{h['cov']:.2f}",
                              h["fs"], h["st"], f"{h['identity']:.3f}", h["owned"], h["nearest"]])
            for h in x.get("bx", []):
                erows.append([x["id"], x["species"], x["unit"], "blastx", describe(h["s"]), x["contig"],
                              x["lo"] + h["a"] - 1, x["lo"] + h["b"] - 1,
                              f"{(abs(h['se'] - h['ss']) + 1) / max(h['slen'], 1):.2f}", "", "",
                              f"{h['pid'] / 100:.3f}", h["owned"], ""])
            for g in x.get("genes", []):
                grows.append([x["id"], x["species"], x["unit"], g["gene"], x["contig"], g["start"], g["end"],
                              g["family"], g["length"], g["member"], g["owned"], f"{g['cov']:.2f}", g["nearest"]])
    write_tsv(os.path.join(sdir, "cases.tsv"),
              ["species", "unit", "complex", "panel_call", "published", "published_verdict", "verdict", "n_sources",
               "n_slots", "deciding_slot", "sources", "note"], crows)
    write_tsv(os.path.join(sdir, "slots.tsv"),
              ["slot", "species", "unit", "source", "source_locus", "contig", "start", "end", "length", "anchors",
               "anchors_of_source", "rho", "flags", "verdict", "clean_coverage", "any_coverage", "blastx_coverage",
               "annotated_coverage", "evidence", "gap_runs", "gap_bp", "source_genes"], srows)
    with open(os.path.join(sdir, "slots.json"), "w") as fh:       # every slot's block, for plot_slot_synteny.py
        json.dump([dict(species=i["species"], unit=i["unit"], call=i["call"], case_verdict=i["verdict"],
                        slot=block_record(x)) for i in case_info for x in i["slots"]], fh)
    write_tsv(os.path.join(sdir, "slot_evidence.tsv"),
              ["slot", "species", "unit", "tool", "protein", "contig", "start", "end", "coverage", "frameshifts",
               "stops", "identity", "of_the_gene", "nearest_protein"], erows)
    write_tsv(os.path.join(sdir, "slot_genes.tsv"),
              ["slot", "species", "unit", "gene", "contig", "start", "end", "family", "protein_length",
               "panel_member_of", "of_the_gene", "coverage", "nearest_protein"], grows)

    # summary
    cnt = collections.Counter(i["verdict"] for i in case_info)
    say()
    say("verdicts (the gene's place in the genome, found from the genes around it in up to 3 relatives that have "
        "it):")
    for v in VERDICTS:
        say(f"  {v:<22} {cnt.get(v, 0)}")
    mism = [i for i in case_info if ctrl.get((i["species"], i["unit"]), {}).get("verdict", "").startswith("MISMATCH")]
    if mism:
        say()
        say("published calls the panel does not reproduce:")
        for i in mism:
            cc = ctrl[(i["species"], i["unit"])]
            say(f"  {i['species']:<24} {i['unit']:<14} published {cc['expected']:<20} panel {i['call']:<8} "
                f"synteny: {i['verdict']}")
            b = i.get("best")
            if b:
                say(f"      {b['id']} {b['contig']}:{b['lo']}-{b['hi']} ({b['hi'] - b['lo'] + 1} bp; from {b['source']} "
                    f"{b['source_locus']}, {b['n_anchors']} of {b['n_anchor_total']} anchors"
                    f"{'; ' + ', '.join(b['flags']) if b['flags'] else ''}): {b.get('evidence', '')}")
            elif i["note"]:
                say(f"      {i['note']}")
    say()
    say("all cases (species, gene, panel call -> synteny verdict; deciding slot):")
    for i in case_info:
        b = i.get("best")
        extra = (f"{b['contig']}:{b['lo']}-{b['hi']}, {b['n_anchors']} anchors from {b['source']}"
                 f"{'; ' + ', '.join(b['flags']) if b['flags'] else ''}") if b else i["note"]
        say(f"  {i['species']:<24} {i['unit']:<14} {i['call']:<8} -> {i['verdict']:<20} {extra}")
    say()
    fig_cases = []
    for info in case_info:
        cc = ctrl.get((info["species"], info["unit"]), {})
        fig_cases.append(dict(species=info["species"], unit=info["unit"], call=info["call"], verdict=info["verdict"],
                              published=cc.get("expected", ""), pub_verdict=cc.get("verdict", ""),
                              pub_source=cc.get("source", ""), note=info["note"], best=block_record(info.get("best"))))
    with open(os.path.join(sdir, "blocks.json"), "w") as fh:
        json.dump(fig_cases, fh)
    fig = os.path.join(sdir, "synteny.png")
    try:
        roles = read_role_table(cfg["roles"])[1]
        detail = pick_detail(fig_cases, order, list(units), roles)
        if fig_cases:
            st = draw(fig, fig_cases, detail, order, roles, list(units), cfg.get("figure_note", ""))
            say(f"figure: {fig} (grid of {len(fig_cases)} cases; micro-synteny of {st['rows']}, "
                f"{st['links']} anchor links)")
        else:
            say("figure: nothing to draw (no case)")
    except ImportError:
        say("figure not drawn: matplotlib is missing")
    secs = round(time.time() - t0)
    say(f"written: {sdir}/cases.tsv, slots.tsv, slot_evidence.tsv, slot_genes.tsv, summary_synteny.txt "
        f"({secs // 60} min {secs % 60} s)")
    with open(os.path.join(sdir, "summary_synteny.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")


# ------------------------------------------------------------------------------------------------ figure
GENE_C, FRAG_C, FOUND_C, LOST_C, LINK_C = "#6a3d9a", "#b79fd0", "#2c5d8f", "#c9c9c9", "#9a9a9a"
GAP_C, NOBLK_C = "#bdbdbd", "#efefef"
GROUP = {"T2": 1, "T3": 2, "T4": 2, "T5": 3, "T6": 4, "T7": 4, "T8": 5}


def read_role_table(path):
    """config/gene_scan.csv -> (species in config order, {species: transition, role, centromere})"""
    order, out = [], {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            sp = (r.get("species_id") or "").strip()
            if sp:
                order.append(sp)
                out[sp] = dict(transition=(r.get("transition") or "").strip(), role=(r.get("role") or "").strip(),
                               centromere=(r.get("centromere") or "").strip())
    return order, out


def role_tag(r):
    role, t = r.get("role", ""), r.get("transition", "").replace(" ", "/")
    if role == "holo":
        return f"holo {t}"
    if role.startswith("mono sister"):
        return f"mono {t}"
    if role == "outgroup":
        return "outgroup"
    return role


def short(sp):
    g, _, s = sp.replace("_T2T", "").partition("_")
    return f"{g[0]}. {s.replace('_', ' ')}" if s else sp


def block_record(b):
    """the deciding slot of a case -> what the figure needs, JSON-ready (blocks.json)"""
    if not b:
        return None
    keep = ("source", "source_locus", "source_ring", "source_status", "source_genes", "contig", "lo", "hi", "flags",
            "rho", "n_anchors", "n_anchor_total", "verdict", "iL", "iR", "src_mid", "clean_cov", "any_cov", "bx_cov",
            "gene_cov", "evidence", "gap_runs", "gap_bp")
    d = {k: b.get(k) for k in keep}
    d["anchors"] = [[o, g, f, i] for o, g, f, i in b["anchors"]]
    d["per"] = {str(o): list(v) for o, v in b["per"].items()}
    d["slot_genes"] = [dict(gene=g["gene"], length=g["length"], member=g["member"], of_the_gene=g["owned"],
                            coverage=round(g["cov"], 2)) for g in b.get("genes", [])]
    return d


def load_blocks(path):
    with open(path) as fh:
        cases = json.load(fh)
    for c in cases:
        b = c.get("best")
        if b:
            b["per"] = {int(k): v for k, v in b["per"].items()}
            b["anchors"] = [tuple(x) for x in b["anchors"]]
    return cases


def pick_detail(cases, order, unit_order, roles, cap=DETAIL_MAX):
    """the cases drawn as micro-synteny: published calls the panel does not reproduce, slots empty in holocentric
    genomes, genes found in their slot, fragments in holocentric genomes (that order, up to cap), then grouped by
    genome in config order"""
    rank = {sp: i for i, sp in enumerate(order)}
    uo = {u: i for i, u in enumerate(unit_order)}
    holo = {sp for sp, r in roles.items() if r.get("role") == "holo"}

    def pri(c):
        if (c.get("pub_verdict") or "").startswith("MISMATCH"):
            return 0
        if c["verdict"] == "slot empty" and c["species"] in holo:
            return 1
        if c["verdict"] == "gene in its slot":
            return 2
        if c["verdict"] == "fragment in its slot" and c["species"] in holo:
            return 3
        return None
    sel = [c for c in cases if c.get("best") and pri(c) is not None]
    sel.sort(key=lambda c: (pri(c), rank.get(c["species"], 999), uo.get(c["unit"], 999)))
    sel = sel[:cap]
    sel.sort(key=lambda c: (rank.get(c["species"], 999), uo.get(c["unit"], 999)))
    return sel


def _slot_style(verdict, flags):
    """per-slot verdict and flags -> (face, hatch, text colour, mark)"""
    gap, end = "gap" in flags, "sequence end" in flags
    mark = "N" if gap else ("end" if end else "")
    if verdict == "gene there":
        return GENE_C, None, "white", mark
    if verdict == "fragment there":
        return FRAG_C, None, "black", mark
    if gap or end:
        return GAP_C, None, "black", mark
    return "white", "////", "black", mark


def _case_style(verdict):
    """per-case verdict -> (face, edge, hatch, text colour)"""
    return {"gene in its slot": (GENE_C, GENE_C, None, "white"),
            "fragment in its slot": (FRAG_C, FRAG_C, None, "black"),
            "gap or sequence end": (GAP_C, GAP_C, None, "black"),
            "slot empty": ("white", "black", "/////", "black"),
            "no syntenic block": (NOBLK_C, "#9a9a9a", None, "#555555")}.get(verdict, ("white", "#bbbbbb", None,
                                                                                         "#777777"))


def _draw_tracks(ax, b, fs):
    """one case's deciding slot: the source locus with its anchors (top), the case genome's block with the slot
    (bottom), a line from each anchor to its gene in the block; x = annotated genes in order (not to scale), counted
    from the gene (top) or the slot (bottom), in the source's direction"""
    from matplotlib.patches import Rectangle
    s = 1 if b["rho"] > 0 else -1

    def spread(x, frac):        # where the gene or slot lies between two genes, the genes beside it move out
        return x + (0.5 if x > 0 else -0.5) * frac
    top_frac = float(b["src_mid"] != int(b["src_mid"]))
    tx = lambda i: spread(i - b["src_mid"], top_frac)  # noqa: E731
    iL, iR = b["iL"], b["iR"]
    if iL is not None and iR is not None:
        mid = (iL + iR) / 2
    else:
        mid = (iL if iL is not None else iR) + (0.5 * s if iL is not None else -0.5 * s)
    bot_frac = float(mid != int(mid))
    fx = lambda i: spread((i - mid) * s, bot_frac)  # noqa: E731
    ax.add_patch(Rectangle((-0.4, 0.62), 0.8, 0.22, color=GENE_C, lw=0))
    xs = [0.0]
    per = {int(k): v for k, v in b["per"].items()}      # blocks.json keeps the anchor offsets as strings
    links = 0
    for o, _, _, i in b["anchors"]:
        ax.add_patch(Rectangle((tx(i) - 0.4, 0.62), 0.8, 0.22, color=FOUND_C if int(o) in per else LOST_C, lw=0))
        xs.append(tx(i))
        for j in per.get(int(o), []):
            links += 1
            ax.plot([tx(i), fx(j)], [0.62, 0.34], color=LINK_C, lw=0.5, zorder=0)
            ax.add_patch(Rectangle((fx(j) - 0.4, 0.12), 0.8, 0.22, color=FOUND_C, lw=0))
            xs.append(fx(j))
    ins = [fx(i) for i in (iL, iR) if i is not None]
    if len(ins) == 2:
        x0, x1 = min(ins) + 0.45, max(ins) - 0.45
    else:
        d = 1 if ins[0] < 0 else -1                       # the slot lies on the gene's side of the anchor
        x0, x1 = sorted((ins[0] + 0.45 * d, ins[0] + (ONE_GENES - 0.5) * d))
    if x1 - x0 < 0.6:
        x0, x1 = (x0 + x1) / 2 - 0.3, (x0 + x1) / 2 + 0.3
    face, hatch, tcol, mark = _slot_style(b.get("verdict", ""), b.get("flags") or [])
    ax.add_patch(Rectangle((x0, 0.08), x1 - x0, 0.30, facecolor=face, edgecolor="black", lw=0.8, hatch=hatch,
                           zorder=3))
    if mark:
        ax.text((x0 + x1) / 2, 0.23, mark, ha="center", va="center", fontsize=fs, zorder=4, color=tcol)
    span = max(abs(x) for x in xs + [x0, x1]) + 1
    ax.set_xlim(-span, span)
    ax.set_ylim(-0.02, 1.0)
    ax.set_xticks([])
    ring = b.get("source_ring")
    rl = "sister clade" if ring == 0 else (f"outgroup ring {ring}" if ring is not None else "source")
    st = b.get("source_status") or ""
    ax.set_yticks([0.73, 0.23])
    ax.set_yticklabels([f"{short(b['source'])} {b['source_locus'].split(':')[0]}\n({rl}{', ' + st if st else ''})",
                        f"{b['contig']}\n(this genome)"], fontsize=fs)
    for sp_ in ("top", "right", "left", "bottom"):
        ax.spines[sp_].set_visible(False)
    ax.tick_params(axis="y", length=0)
    return links


def draw(path, cases, detail, order, roles, unit_order, note=""):
    """A) every case in a genome x gene grid (genomes in config order, a line between lineages; colour = synteny
    verdict, letter = the panel's call, triangle = a published call, thick border = one the panel does not
    reproduce); B) micro-synteny of the chosen cases, grouped by genome"""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon, Rectangle

    rank = {sp: i for i, sp in enumerate(order)}
    uo = {u: i for i, u in enumerate(unit_order)}
    rows = sorted({c["species"] for c in cases}, key=lambda x: rank.get(x, 999))
    cols = sorted({c["unit"] for c in cases}, key=lambda x: uo.get(x, 999))
    by = {(c["species"], c["unit"]): c for c in cases}
    label_w, right = 2.45, 0.15
    W = max(7.2, label_w + right + 0.16 * len(cols))      # wider with many genes: cells of at least 0.16 in
    cell = min(0.24, (W - label_w - right) / max(len(cols), 1))
    fs_cell = max(4.5, min(6.5, cell * 72 * 0.5))
    note_h = 0.42 if note else 0.12
    head_h, collab_h, leg_h = 0.32, 0.78, 0.62
    grid_h = cell * len(rows)
    sp_list = []
    for c in detail:
        if c["species"] not in sp_list:
            sp_list.append(c["species"])
    row_h, sphead_h, dhead_h = 1.02, 0.30, 0.34
    det_h = (dhead_h + len(sp_list) * sphead_h + len(detail) * row_h + 0.45) if detail else 0.0
    H = note_h + head_h + collab_h + grid_h + leg_h + det_h + 0.1
    fig = plt.figure(figsize=(W, H))
    n_links = 0

    def fx_(x_in):
        return x_in / W

    def fy_(y_from_top_in):
        return 1 - y_from_top_in / H

    if note:
        fig.text(0.5, fy_(0.08), note, ha="center", va="top", fontsize=9, fontweight="bold")
    y = note_h
    fig.text(fx_(0.1), fy_(y + 0.04), "A  Every case: the gene's place in each genome the panel calls it absent or "
             "a remnant", ha="left", va="top", fontsize=8.5, fontweight="bold")
    y += head_h + collab_h
    ax = fig.add_axes([fx_(label_w), fy_(y + grid_h), fx_(cell * len(cols)), grid_h / H])
    ax.set_xlim(0, len(cols))
    ax.set_ylim(len(rows), 0)
    ax.axis("off")
    for j, u in enumerate(cols):
        ax.text(j + 0.5, -0.25, u, rotation=90, ha="center", va="bottom", fontsize=6.5)
    prev = None
    for i, sp in enumerate(rows):
        r = roles.get(sp, {})
        grp = GROUP.get((r.get("transition") or "").split(" ")[0], 0)
        if prev is not None and grp != prev:
            ax.plot([-label_w / cell + 0.1, len(cols)], [i, i], color="#888888", lw=0.6, clip_on=False)
        prev = grp
        ax.text(-0.25, i + 0.5, role_tag(r), ha="right", va="center", fontsize=6.5, color="#555555")
        ax.text(-0.25 - 0.78 / cell, i + 0.5, sp.replace("_T2T", " T2T").replace("_", " "), ha="right",
                va="center", fontsize=7, style="italic")
        for j, u in enumerate(cols):
            c = by.get((sp, u))
            if not c:
                continue
            face, edge, hatch, tcol = _case_style(c["verdict"])
            mism = (c.get("pub_verdict") or "").startswith("MISMATCH")
            if hatch:
                ax.add_patch(Rectangle((j + 0.08, i + 0.08), 0.84, 0.84, facecolor=face, edgecolor="#8a8a8a",
                                       lw=0, hatch=hatch))
            ax.add_patch(Rectangle((j + 0.08, i + 0.08), 0.84, 0.84, facecolor="none" if hatch else face,
                                   edgecolor="black" if mism else edge, lw=1.6 if mism else 0.5))
            ax.text(j + 0.5, i + 0.55, "A" if c["call"] == "absent" else "R", ha="center", va="center",
                    fontsize=fs_cell, color=tcol, fontweight="bold" if mism else "normal",
                    bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none") if hatch else None)
            if c.get("published"):
                ax.add_patch(Polygon([(j + 0.58, i + 0.08), (j + 0.92, i + 0.08), (j + 0.92, i + 0.42)],
                                     closed=True, color="black", lw=0))
    y += grid_h + 0.12
    lax = fig.add_axes([fx_(0.1), fy_(y + leg_h - 0.12), fx_(W - 0.2), (leg_h - 0.12) / H])
    lax.axis("off")
    lax.set_xlim(0, W - 0.2)
    lax.set_ylim(0, leg_h - 0.12)
    items = [("gene in its slot (the panel missed it)", "gene in its slot"),
             ("slot empty (lost between neighbours)", "slot empty"),
             ("no syntenic block", "no syntenic block"),
             ("fragment in its slot", "fragment in its slot"),
             ("gap or sequence end (cannot tell)", "gap or sequence end"),
             ("not tested (no relative has it)", "not tested")]
    for k, (txt, v) in enumerate(items):
        cx, cy = 0.05 + (k % 3) * 2.33, (leg_h - 0.12) - 0.12 - (k // 3) * 0.17
        face, edge, hatch, _ = _case_style(v)
        if hatch:
            lax.add_patch(Rectangle((cx, cy - 0.055), 0.13, 0.11, facecolor=face, edgecolor="#8a8a8a", lw=0,
                                    hatch=hatch))
        lax.add_patch(Rectangle((cx, cy - 0.055), 0.13, 0.11, facecolor="none" if hatch else face, edgecolor=edge,
                                lw=0.5))
        lax.text(cx + 0.2, cy, txt, ha="left", va="center", fontsize=6.5)
    lax.text(0.05, 0.02, "letter: the panel's call (A absent, R remnant);  \u25e5 corner: a published call;  "
             "thick border: a published call the panel does not reproduce", ha="left", va="bottom", fontsize=6.5)
    y += leg_h
    if detail:
        fig.text(fx_(0.1), fy_(y + 0.04), "B  Micro-synteny by genome: published calls missed, empty slots, genes "
                 "found", ha="left", va="top", fontsize=8.5, fontweight="bold")
        y += dhead_h
        for sp in sp_list:
            r = roles.get(sp, {})
            desc = {"holo": "holocentric", "outgroup": "monocentric outgroup"}.get(
                r.get("role", ""), "monocentric sister" if r.get("role", "").startswith("mono") else "")
            t = r.get("transition", "").replace(" ", "/")
            fig.text(fx_(0.1), fy_(y + 0.06), f"{sp.replace('_T2T', ' T2T').replace('_', ' ')}", ha="left",
                     va="top", fontsize=8, style="italic", fontweight="bold")
            fig.text(fx_(0.1 + 0.075 * len(sp)), fy_(y + 0.075), f"   {desc}{', ' + t if t and desc != 'monocentric outgroup' else ''}",
                     ha="left", va="top", fontsize=7.5, color="#444444")
            y += sphead_h
            for c in [x for x in detail if x["species"] == sp]:
                b = c["best"]
                pub = f"   published: {c['published']} ({c['pub_verdict'].split(' (')[0]})" if c.get("published") else ""
                fig.text(fx_(0.25), fy_(y + 0.02), f"{c['unit']}:  panel {c['call']}  \u2192  synteny: {c['verdict']}"
                         f"{pub}", ha="left", va="top", fontsize=7.5,
                         fontweight="bold" if (c.get("pub_verdict") or "").startswith("MISMATCH") else "normal")
                fl = [f for f in (b.get("flags") or [])]
                fig.text(fx_(0.25), fy_(y + 0.17),
                         f"{b['n_anchors']} of {b['n_anchor_total']} anchors of {short(b['source'])} in one block; "
                         f"slot {b['contig']}:{b['lo'] / 1e6:.2f}-{b['hi'] / 1e6:.2f} Mb "
                         f"({(b['hi'] - b['lo'] + 1) / 1000:.0f} kb){'; ' + ', '.join(fl) if fl else ''}",
                         ha="left", va="top", fontsize=6.5, color="#555555")
                ax2 = fig.add_axes([fx_(1.65), fy_(y + row_h - 0.06), fx_(W - 1.65 - 0.15), (row_h - 0.36) / H])
                n_links += _draw_tracks(ax2, b, 6.5)
                y += row_h
        lg = fig.add_axes([fx_(0.1), fy_(y + 0.4), fx_(W - 0.2), 0.3 / H])
        lg.axis("off")
        lg.set_xlim(0, W - 0.2)
        lg.set_ylim(0, 0.3)
        keys = [(GENE_C, None, "the gene (top); gene in its slot (bottom)"), (FOUND_C, None, "anchor in the block"),
                (LOST_C, None, "anchor not in the block"), (FRAG_C, None, "fragment in the slot"),
                ("white", "////", "empty slot"), (GAP_C, None, "slot with a gap (N) or a sequence end")]
        for k, (col, hatch, txt) in enumerate(keys):
            cx, cy = 0.05 + (k % 3) * 2.35, 0.22 - (k // 3) * 0.14
            lg.add_patch(Rectangle((cx, cy - 0.045), 0.13, 0.09, facecolor=col, edgecolor="black" if col in
                                   ("white", GAP_C, FRAG_C) else col, lw=0.5, hatch=hatch))
            lg.text(cx + 0.2, cy, txt, ha="left", va="center", fontsize=6.5)
        fig.text(fx_(0.1), fy_(y + 0.43), "boxes: annotated genes in order, not to scale; lines join each anchor to "
                 "its match", ha="left", va="top", fontsize=6.5, color="#555555")
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return dict(rows=len(detail), links=n_links)


if __name__ == "__main__":
    main()
