#!/usr/bin/env python3
"""scan_syn4_slots.py -- plan step 8, follow-up for SYN4 (the user's request of 2026-12-18): which of the two SYN4
copies of the monocentric Droseraceae each genome keeps, by synteny, and what lies at the place of the copy a genome
lacks.

SYN4, the mitotic alpha-kleisin, has two copies per haploid set in D. binata and Dionaea and four in D. capensis's
doubled gene set, and one per haploid set in the holocentric D. regia, D. paradoxa and D. scorpioides
(check_paste.sh, 2026-12-18). The panel has already searched every haplotype and the unplaced sequence of each
assembly (its loci.tsv); this script places those copies.

Terms
  reference slots  the places of the unit's copies in the reference genome (D. binata): its loci on OrthoFinder's
                   sequences, intact or truncated, in sequence order: slot 1, slot 2, ...
  anchors          as scan_synteny.py: the 15 annotated genes on each side of a reference locus whose OrthoFinder
                   family has at most 3x the genome's usual copies per gene in the reference and between 1 and 3x in
                   the genome compared, and holds none of the unit's members
  block            as scan_synteny.py: anchors that lie together in the genome compared (one sequence, within 200
                   annotated genes, >= 5 distinct anchors, |Spearman rho| >= 0.6); up to 3 per slot (homeologs, a
                   doubled gene set)
  place            the stretch of a block between its innermost anchors, plus 5 kb (scan_synteny.py's slot_of)
What each block's place holds (fixed before results):
  copy             a locus of the unit there, intact or truncated (the panel's loci)
  remnant          only a remnant locus of the unit there
  empty            no locus of the unit there; flagged "gap" (a run of >= 10 N) or "sequence end" (within 10 kb)
  no block         no block for that slot in that genome
Then every locus of the unit in the genome compared is given the slot whose place holds it. Loci on sequences outside
OrthoFinder's input (other haplotypes, unplaced sequence) have no annotated anchors and are listed as not placed.

A/B (--ab-blocks, optional; DR/out/DR02_propagated_blocks.csv of the phasing work): each locus's subgenome label from
the A/B blocks propagated across Droseraceae, matched by genome, sequence and position. Columns are found by name
(genome or species; chr, seqid or contig; start; end; label or subgenome). A table with one row per gene and a single
position (mid or pos in bp, or mb in Mb), as DR02_propagated_blocks.csv is, labels a locus by the genes within 300 kb
(the 3 nearest where none is that close), with the counts per label. The file's header is printed; a genome or
sequence the file does not name, or a locus outside every block, is reported as such.

Background (copies.tsv of scan_copies.py): families with the unit's shape, a holo decrease at exactly the
transitions where the unit has one (from unit_copies.tsv; T6 and T7 for SYN4), against the number expected if the
decreases at those transitions were independent, with the unit's own families marked.

Outputs in <out>/<unit>_slots/: slots.tsv (genome x slot x block), loci.tsv (each locus with its slot and A/B label),
summary.txt.
usage: python3 scan_syn4_slots.py --config config/gene_scan_analysis.yaml [--unit SYN4] [--reference Drosera_binata]
       [--transitions T6,T7] [--ab-blocks PATH] [--copies-dir PATH]
Run from the repository root after scan_panel.py call (and scan_copies.py for the background). Standard library and
PyYAML.
"""
import argparse
import bisect
import collections
import csv
import os
import re
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_orthofinder_runs import run_tables  # noqa: E402
from scan_genome_check import load_cfg, read_tsv, seq_lengths, write_tsv  # noqa: E402
from scan_synteny import END_BP, FLANK, GAP_N, MAXC, Genome, fetch, find_blocks, slot_of  # noqa: E402

COPY_STATUS = ("intact", "truncated")
AB_WINDOW = 300000        # a gene-level A/B table (one row per gene): the genes within this distance label a locus


class ABTable(dict):
    """{genome value: {sequence: [(start, end, label)]}}; points=True for a table with one position per row"""
    points = False


def read_scan_roles(path):
    """config/gene_scan.csv -> ([species in file order], {species: dict(transitions, role, centromere)})"""
    order, info = [], {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            sp = (r.get("species_id") or "").strip()
            if not sp:
                continue
            order.append(sp)
            info[sp] = dict(transitions=set((r.get("transition") or "").split()),
                            role=(r.get("role") or "").strip(), centromere=(r.get("centromere") or "").strip())
    return order, info


def mb(x):
    return f"{int(x) / 1e6:.2f} Mb"


def norm(s):
    return re.sub(r"[^a-z0-9]", "", s.lower())


# ------------------------------------------------------------------------------------------------ A/B labels
def read_ab(path, say):
    """DR02_propagated_blocks.csv (or any table of labelled blocks) -> ({genome value: {sequence: [(start, end,
    label)]}}, column names used) or (None, why)"""
    with open(path, newline="") as fh:
        head = fh.readline()
        rest = fh.read(200000)
    delim = "\t" if head.count("\t") > head.count(",") else ","
    say(f"  {path}: header {head.strip()[:300]}")
    say("  first rows: " + " | ".join(x[:160] for x in rest.splitlines()[:2]))
    with open(path, newline="") as fh:
        rd = csv.DictReader(fh, delimiter=delim)
        cols = {c.strip().lower(): c for c in (rd.fieldnames or [])}

        def pick(*names):
            for n in names:
                if n in cols:
                    return cols[n]
            return None
        cg = pick("genome", "species", "sp", "assembly", "sample", "taxon")
        cc = pick("chr", "seqid", "contig", "chrom", "chromosome", "seqname", "scaffold", "seq")
        cs = pick("start", "begin", "from", "start_bp", "bp_start", "pos_start")
        ce = pick("end", "stop", "to", "end_bp", "bp_end", "pos_end")
        cl = pick("label", "subgenome", "sg", "sub", "assignment", "block_label", "sg_label", "group")
        cp = pick("mid", "pos", "position", "midpoint", "bp")
        cm = pick("mb", "pos_mb", "position_mb")
        points = not (cs and ce) and bool(cp or cm)
        if not (cg and cc and cl and ((cs and ce) or points)):
            return None, (f"columns not found by name (genome {cg}, sequence {cc}, start {cs}, end {ce}, "
                          f"position {cp or cm}, label {cl}); nothing looked up")
        out = ABTable()
        for r in rd:
            try:
                if points:
                    s = int(float(r[cp])) if cp else int(round(float(r[cm]) * 1e6))
                    e = s
                else:
                    s, e = int(float(r[cs])), int(float(r[ce]))
            except (TypeError, ValueError):
                continue
            out.setdefault(r[cg].strip(), {}).setdefault(r[cc].strip(), []).append((min(s, e), max(s, e),
                                                                                     r[cl].strip()))
    out.points = points
    for g in out:
        for c in out[g]:
            out[g][c].sort()
    if points:
        return out, (f"columns: genome {cg}, sequence {cc}, position {cp or cm} (one row per gene: the genes within "
                     f"{AB_WINDOW // 1000} kb label a locus), label {cl}")
    return out, f"columns: genome {cg}, sequence {cc}, start {cs}, end {ce}, label {cl}"


def ab_genome(ab, sp):
    """the file's genome value for a species: the full name, the epithet or the genus, ignoring case and _"""
    w = sp.split("_")
    keys = {norm(sp), norm(w[-1]), norm(w[0])} | ({norm(w[0][0] + w[-1])} if len(w) > 1 else set())
    hits = [g for g in ab if norm(g) in keys or (len(w) > 1 and norm(w[-1]) in norm(g))]
    return hits[0] if len(hits) == 1 else None


def ab_label(ab, sp, contig, start, end):
    """-> (label or '', how)"""
    g = ab_genome(ab, sp)
    if g is None:
        return "", "genome not in the A/B file"
    seqs = ab[g]
    c, how = contig, "same sequence name"
    if c not in seqs:
        alt = [x for x in seqs if x.split("_hap")[0] == contig.split("_hap")[0] and "_hap1" in contig]
        if len(alt) == 1:
            c, how = alt[0], f"sequence {alt[0]} for {contig}"
        else:
            return "", f"sequence {contig} not in the A/B file for {g}"
    mid = (start + end) // 2
    if getattr(ab, "points", False):
        pts = seqs[c]
        ps = [p for p, _, _ in pts]
        near = pts[bisect.bisect_left(ps, mid - AB_WINDOW):bisect.bisect_right(ps, mid + AB_WINDOW)]
        where = f"{len(near)} labelled genes within {AB_WINDOW // 1000} kb"
        if not near:
            near = sorted(pts, key=lambda t: abs(t[0] - mid))[:3]
            if not near:
                return "", f"{c}: no labelled gene"
            where = (f"none within {AB_WINDOW // 1000} kb; the {len(near)} nearest, "
                     f"{min(abs(p - mid) for p, _, _ in near) / 1e3:.0f} kb or more away")
        cnt = collections.Counter(lab for _, _, lab in near)
        top = cnt.most_common()
        lab = top[0][0] if len(top) == 1 or top[0][1] > top[1][1] else "/".join(sorted(cnt))
        return lab, f"{how}; {where}: " + ", ".join(f"{k} {v}" for k, v in sorted(cnt.items()))
    labs = sorted({lab for s, e, lab in seqs[c] if s <= mid <= e})
    if not labs:
        return "", f"{c}:{mid} in no block"
    return "/".join(labs), how


# ------------------------------------------------------------------------------------------------ background
def background(cdir, unit, unit_fams, say):
    cp, up = os.path.join(cdir, "copies.tsv"), os.path.join(cdir, "unit_copies.tsv")
    if not os.path.exists(cp) or not os.path.exists(up):
        say(f"  {cp} or {up} missing: run scan_copies.py first; no background")
        return
    shape = sorted({r["transition"] for r in read_tsv(up) if r["unit"] == unit and "holo_decrease" in r["event"]})
    if not shape:
        say(f"  {unit} has no holo decrease in {up}; no background")
        return
    dec, inf = collections.defaultdict(set), collections.defaultdict(set)
    with open(cp, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            inf[r["transition"]].add(r["family"])
            if "holo_decrease" in r["event"]:
                dec[r["family"]].add(r["transition"])
    both = set.intersection(*(inf[t] for t in shape)) if all(t in inf for t in shape) else set()
    exact = sorted(f for f in both if dec[f] == set(shape))
    sup = sorted(f for f in both if set(shape) <= dec[f])
    rate = {t: sum(1 for f in inf[t] if t in dec[f]) / max(1, len(inf[t])) for t in shape}
    expect = len(both)
    for t in shape:
        expect *= rate[t]
    say(f"  {unit}'s shape: a holo decrease at {', '.join(shape)} (unit_copies.tsv); per-transition decrease rates "
        + ", ".join(f"{t} {100 * rate[t]:.1f}% of {len(inf[t])}" for t in shape))
    say(f"  families informative at all of them: {len(both)}; a holo decrease at all of them: {len(sup)} "
        f"(expected {expect:.1f} if independent); at exactly those and no other: {len(exact)}")
    own = sorted(f for f in unit_fams if f in both or f in dec)
    for f in own:
        say(f"  {unit}'s family {f}: holo decreases at {', '.join(sorted(dec[f])) or 'none'}"
            + (" (the shape)" if f in exact else ""))
    if exact:
        say("  families with exactly that shape: " + ", ".join(exact[:40]) + (" ..." if len(exact) > 40 else ""))


# ------------------------------------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", required=True)
    ap.add_argument("--unit", default="SYN4")
    ap.add_argument("--reference", default="Drosera_binata")
    ap.add_argument("--transitions", default="T6,T7", help="genomes compared: those of these transitions")
    ap.add_argument("--ab-blocks", default="")
    ap.add_argument("--copies-dir", default="", help="default <out>/copies")
    a = ap.parse_args()
    cfg = load_cfg(a.config)
    t0 = time.time()
    u = a.unit
    pdir = os.path.join(cfg["out"], "panel")
    odir = os.path.join(cfg["out"], re.sub(r"[^A-Za-z0-9]", "_", u).lower() + "_slots")
    os.makedirs(odir, exist_ok=True)
    lines = []

    def say(s=""):
        print(s, flush=True)
        lines.append(s)

    for fn in ("calls.tsv", "loci.tsv", "members.tsv", "genomes.tsv"):
        if not os.path.exists(os.path.join(pdir, fn)):
            sys.exit(f"{pdir}/{fn} missing: run scan_panel.py call first")
    order, info = read_scan_roles(cfg["roles"])
    want_t = set(a.transitions.split(","))
    comp = [sp for sp in order if info[sp]["transitions"] & want_t]
    if a.reference not in comp:
        comp = [a.reference] + comp
    _, groups, _ = run_tables(cfg["orthofinder"])
    base = collections.defaultdict(lambda: 1)
    for r in read_tsv(os.path.join(pdir, "calls.tsv")):
        try:
            base[r["species"]] = max(1, int(r["copies_baseline"]))
        except (ValueError, KeyError):
            pass
    loci = collections.defaultdict(list)
    for r in read_tsv(os.path.join(pdir, "loci.tsv")):
        if r["unit"] == u:
            loci[r["species"]].append(r)
    unit_fams = {r["family"] for r in read_tsv(os.path.join(pdir, "members.tsv")) if r["unit"] == u and r["family"]}
    G = {r["species"]: r for r in read_tsv(os.path.join(pdir, "genomes.tsv"))}
    say(f"{u}: which copy each genome keeps, by synteny (scan_syn4_slots.py); reference {a.reference}; genomes of "
        f"{a.transitions}: {', '.join(comp)}")
    say(f"{u} loci the panel found (every haplotype and unplaced sequence; * = on OrthoFinder's sequences)")
    for sp in comp:
        ls = sorted(loci.get(sp, []), key=lambda r: (r["contig"], int(r["start"])))
        say(f"  {sp:<24} {info[sp]['centromere'][:4]:<5} usual copies {base[sp]}: "
            + (", ".join(f"{r['contig']}:{mb(r['start'])} {r['status']}"
                         + ("*" if r["in_orthofinder_input"] == "True" else "") for r in ls) or "none"))

    def fasta_pair(sp):
        g = G.get(sp, {})
        return tuple(x if x and os.path.exists(x) else "" for x in (g.get("chr_fa", ""), g.get("extra_fa", "")))

    len_cache = {}

    def lengths(sp):
        """sequence lengths of the chromosome FASTA (OrthoFinder's sequences are there)"""
        if sp not in len_cache:
            chr_fa, _ = fasta_pair(sp)
            len_cache[sp] = dict(seq_lengths(chr_fa)) if chr_fa else {}
        return len_cache[sp]

    genomes = {}

    def genome(sp):
        if sp not in genomes:
            genomes[sp] = Genome(sp, groups)
        return genomes[sp]

    ref = a.reference
    gs = genome(ref)
    refl = sorted([r for r in loci.get(ref, []) if r["in_orthofinder_input"] == "True" and r["status"] in COPY_STATUS
                   and gs.by.get(r["contig"])], key=lambda r: (r["contig"], int(r["start"])))
    if not refl:
        say(f"no {u} copy of {ref} on its annotated, OrthoFinder sequences: no slot to place; stopping")
        open(os.path.join(odir, "summary.txt"), "w").write("\n".join(lines) + "\n")
        return
    slots = [dict(name=f"slot {i + 1}", contig=r["contig"], start=int(r["start"]), end=int(r["end"]),
                  status=r["status"]) for i, r in enumerate(refl)]
    say("reference slots: " + "; ".join(f"{s['name']} = {ref} {s['contig']}:{mb(s['start'])} ({s['status']})"
                                       for s in slots))

    srows, places = [], collections.defaultdict(list)       # places[sp] -> [(slot, block no, contig, lo, hi)]
    for sp in comp:
        if sp == ref:
            continue
        gf = genome(sp)
        if not gf.by:
            say(f"  {sp}: no annotation, not compared")
            continue
        clen = lengths(sp)
        for s in slots:
            genes = gs.by[s["contig"]]
            lefts = [i for i in range(len(genes) - 1, -1, -1) if genes[i][1] < s["start"]]
            rights = [i for i in range(len(genes)) if genes[i][0] > s["end"]]
            anchors = []
            for side, lst in ((-1, lefts), (1, rights)):
                k = 0
                for i in lst:
                    fam = gs.fam.get(genes[i][2])
                    if not fam or fam in unit_fams or gs.size[fam] > MAXC * base[ref]:
                        continue
                    if not 1 <= gf.size.get(fam, 0) <= MAXC * base[sp]:
                        continue
                    k += 1
                    anchors.append((side * k, fam))
                    if k == FLANK:
                        break
            hits = []
            for o, fam in anchors:
                for p in groups[fam].get(sp, []):
                    g = gf.alias.get(p, p)
                    if g in gf.pos:
                        hits.append((gf.pos[g][0], gf.pos[g][1], o))
            blocks = find_blocks(hits)
            if not blocks:
                srows.append([sp, info[sp]["centromere"], s["name"], 0, "", "", "", len(anchors), 0, "", "no block",
                              "", ""])
                continue
            for bi, b in enumerate(blocks):
                gl = gf.by[b["contig"]]
                cl = clen.get(b["contig"], gl[-1][1])
                lo, hi, flags, _, _ = slot_of(b, gl, cl)
                places[sp].append((s["name"], bi + 1, b["contig"], lo, hi, flags, len(b["per"]), b["rho"], cl))
    # gaps and sequence ends in each place: the chromosome FASTA, and the extra one only for sequences not in it
    for sp, pl in places.items():
        chr_fa, extra_fa = fasta_pair(sp)
        in_chr = set(lengths(sp))
        want_c, want_x = collections.defaultdict(list), collections.defaultdict(list)
        for _, _, c, lo, hi, _, _, _, _ in pl:
            (want_c if c in in_chr else want_x)[c].append((lo, hi))
        seqs = fetch(chr_fa, dict(want_c)) if chr_fa and want_c else {}
        if extra_fa and want_x:
            seqs.update(fetch(extra_fa, dict(want_x)))
        new = []
        for name, bi, c, lo, hi, flags, na, rho, cl in pl:
            fl = list(flags)
            if re.search("N{%d,}" % GAP_N, seqs.get((c, lo, hi), "")):
                fl.append("gap")
            if lo <= END_BP or hi >= cl - END_BP:
                fl.append("sequence end")
            inside = [r for r in loci.get(sp, []) if r["contig"] == c and int(r["start"]) <= hi and int(r["end"]) >= lo]
            cps = [r for r in inside if r["status"] in COPY_STATUS]
            rem = [r for r in inside if r["status"] not in COPY_STATUS]
            what = ("copy" if cps else "remnant" if rem else
                    "empty" + (" (gap or sequence end)" if {"gap", "sequence end"} & set(fl) else ""))
            held = ", ".join(f"{r['contig']}:{mb(r['start'])} {r['status']}" for r in cps + rem)
            new.append((name, bi, c, lo, hi, fl, na, rho, cl, what, held))
            srows.append([sp, info[sp]["centromere"], name, bi, c, lo, hi, na, f"{rho:.2f}", ";".join(fl), what, held,
                          hi - lo + 1])
        places[sp] = new
    srows.sort(key=lambda r: (order.index(r[0]), r[2], r[3]))
    write_tsv(os.path.join(odir, "slots.tsv"), ["species", "centromere", "slot", "block", "contig", "start", "end",
                                                "anchors", "rho", "flags", "holds", "loci", "length"], srows)

    say("")
    say("per genome and reference slot, each block's place (anchors, then what the panel found there)")
    for sp in comp:
        if sp == ref:
            continue
        rows = [r for r in srows if r[0] == sp]
        if not rows:
            continue
        say(f"  {sp} ({info[sp]['centromere']})")
        for r in rows:
            if r[10] == "no block":
                say(f"    {r[2]}: no block ({r[7]} anchors)")
            else:
                say(f"    {r[2]} block {r[3]}: {r[4]}:{mb(r[5])}-{mb(r[6])}, {r[7]} anchors, rho {r[8]}"
                    + (f" [{r[9]}]" if r[9] else "") + f": {r[10]}" + (f" ({r[11]})" if r[11] else ""))

    # each locus -> slot
    lrows, kept = [], collections.defaultdict(set)
    ab, ab_note = None, ""
    if a.ab_blocks:
        say("")
        say("A/B labels from " + a.ab_blocks)
        if os.path.exists(a.ab_blocks):
            ab, ab_note = read_ab(a.ab_blocks, say)
            say("  " + ab_note)
            if ab is not None:
                say(f"  genomes in the file: {', '.join(sorted(ab))}")
        else:
            say("  file not found; no labels")
    for sp in comp:
        for r in sorted(loci.get(sp, []), key=lambda r: (r["contig"], int(r["start"]))):
            s0, e0 = int(r["start"]), int(r["end"])
            if sp == ref:
                where = [s["name"] for s in slots if s["contig"] == r["contig"] and s["start"] == s0]
                slot = where[0] if where else ("not placed (other haplotype or unplaced)"
                                               if r["in_orthofinder_input"] != "True" else "reference, not a slot")
            elif r["in_orthofinder_input"] != "True":
                slot = "not placed (other haplotype or unplaced)"
            else:
                hit = sorted({f"{p[0]}" for p in places.get(sp, []) if p[2] == r["contig"] and p[3] <= e0 and p[4] >= s0})
                slot = " and ".join(hit) if hit else "outside every place found"
            if r["status"] in COPY_STATUS and slot.startswith("slot"):
                kept[sp].add(slot)
            lab, how = ("", "")
            if ab is not None:
                lab, how = ab_label(ab, sp, r["contig"], s0, e0)
            lrows.append([sp, info[sp]["centromere"], r["contig"], s0, e0, r["status"], r["in_orthofinder_input"],
                          r.get("annotated_genes", ""), slot, lab, how])
    write_tsv(os.path.join(odir, "loci.tsv"), ["species", "centromere", "contig", "start", "end", "status",
                                               "in_orthofinder_input", "annotated_genes", "slot", "ab_label",
                                               "ab_match"], lrows)
    say("")
    say(f"each {u} locus and its slot" + (" and A/B label" if ab is not None else ""))
    for sp in comp:
        rows = [r for r in lrows if r[0] == sp]
        if rows:
            say(f"  {sp}: " + "; ".join(f"{r[2]}:{mb(r[3])} {r[5]} -> {r[8]}"
                                        + (f", {r[9] or 'no label'} ({r[10]})" if ab is not None else "")
                                        for r in rows))
    say("")
    say("the copies kept, by slot")
    holo = [sp for sp in comp if info[sp]["centromere"].startswith("holo")]
    for sp in comp:
        if sp == ref:
            continue
        lst = sorted(kept.get(sp, set()))
        say(f"  {sp:<24} {info[sp]['centromere'][:4]:<5} " + (", ".join(lst) if lst else "no copy placed"))
    hk = {sp: kept.get(sp, set()) for sp in holo}
    one = {sp: next(iter(v)) for sp, v in hk.items() if len(v) == 1}
    if len(one) >= 2:
        same = len(set(one.values())) == 1
        say("  holocentric genomes with one placed copy: " + ", ".join(f"{sp} {v}" for sp, v in one.items())
            + (" -> the same copy" if same else " -> different copies"))
    else:
        say("  fewer than two holocentric genomes with one placed copy: no same-or-different reading")
    say("")
    say(f"background: other families with {u}'s copy-number shape (scan_copies.py)")
    background(a.copies_dir or os.path.join(cfg["out"], "copies"), u, unit_fams, say)
    say("")
    say(f"written: {odir}/slots.tsv, loci.tsv, summary.txt ({round(time.time() - t0)} s)")
    with open(os.path.join(odir, "summary.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
