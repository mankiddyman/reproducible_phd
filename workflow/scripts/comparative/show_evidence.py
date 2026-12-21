#!/usr/bin/env python3
"""show_evidence.py -- why the panel's genome search (scan_panel.py, plan step 5) found what it found for one gene.

Per genome: the call; the gene's annotated members (length, nearest Arabidopsis locus, position from the GFF3); the
queries the search aligned to that genome; the loci it kept; and every alignment it set aside, with the reason
(aside.tsv: the nearest protein outside the genome was not the gene's, or the translation was under 30 aa). A member
with no kept locus and no set-aside alignment over it means miniprot found nothing there at all. For --region, every
kept locus, set-aside alignment and annotated gene in that stretch; --lengths, every member's length beside the
Arabidopsis protein's. Read-only. The plan "KNL2 absence tested by profile and synteny; one tree for all kleisins",
step "Diagnose the KNL2 and SYN4 misses" (2026-12-21).

usage (repository root):
  python3 workflow/scripts/comparative/show_evidence.py --unit KNL2 [--genomes A,B]
  python3 workflow/scripts/comparative/show_evidence.py --unit SYN4 --region SP:SEQ:START-END [--region ...] --lengths
inputs: config/gene_scan.csv; results/comparative/gene_scan/analysis/panel/ calls.tsv, loci.tsv, members.tsv,
        queries.tsv, aside.tsv; results/<sp>/annotation/final/<sp>.final.gff3. Standard library.
"""
import argparse
import collections
import csv
import os
import re

A = "results/comparative/gene_scan/analysis"
GFF3 = "results/{sp}/annotation/final/{sp}.final.gff3"
SHOW = 4                      # set-aside alignments printed per genome (those over a member first)


def rows(path):
    if not os.path.exists(path):
        return []
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def num(x, default=0):
    try:
        return int(float(x))
    except (TypeError, ValueError):
        return default


def mb(x):
    return f"{num(x) / 1e6:.2f}"


class Annotation:
    """one genome's GFF3: gene and transcript ids -> (sequence, start, end, gene id)"""

    def __init__(self, sp):
        self.path = GFF3.format(sp=sp)
        self.loc, self.genes = {}, collections.defaultdict(list)
        if not os.path.exists(self.path):
            return
        parent = {}
        with open(self.path) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t", 8)
                if len(f) < 9 or f[2] not in ("gene", "mRNA", "transcript"):
                    continue
                m = re.search(r"(?:^|;)ID=([^;]+)", f[8])
                if not m:
                    continue
                gid = m.group(1)
                if f[2] == "gene":
                    self.loc[gid] = (f[0], int(f[3]), int(f[4]), gid)
                    self.genes[f[0]].append((int(f[3]), int(f[4]), gid))
                else:
                    p = re.search(r"(?:^|;)Parent=([^;]+)", f[8])
                    parent[gid] = (f[0], int(f[3]), int(f[4]), p.group(1) if p else gid)
        for tid, (c, s, e, g) in parent.items():
            self.loc.setdefault(tid, self.loc.get(g, (c, s, e, g)))
        for c in self.genes:
            self.genes[c].sort()

    def find(self, name):
        """a protein or gene name -> (sequence, start, end, gene id), or None"""
        base = re.sub(r"(\.t\d+|-T\d+|\.\d+|\.p\d+)$", "", name)
        for k in (name, base, name + ".t1", base + ".t1", name + "-T1", base + "-T1"):
            if k in self.loc:
                return self.loc[k]
        return None


def parse_region(s):
    m = re.match(r"^([^:]+):([^:]+):(\d+)-(\d+)$", s)
    if not m:
        raise SystemExit(f"--region {s}: expected SPECIES:SEQUENCE:START-END")
    return m.group(1), m.group(2), int(m.group(3)), int(m.group(4))


def overlaps(c1, s1, e1, c2, s2, e2):
    return c1 == c2 and s1 <= e2 and e1 >= s2


def qname(r):
    """a queries.tsv row -> 'Arabidopsis AT5G02520' or 'Species|gene'"""
    return f"Arabidopsis {r['gene']}" if r.get("role") == "arabidopsis" else f"{r['species']}|{r['gene']}"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--unit", required=True, help="a panel gene, as in calls.tsv (e.g. KNL2, SYN4)")
    ap.add_argument("--genomes", default="", help="comma-separated species_id (default: all, in config order)")
    ap.add_argument("--region", action="append", default=[], help="SPECIES:SEQUENCE:START-END; repeatable")
    ap.add_argument("--lengths", action="store_true", help="every member's length, per genome")
    ap.add_argument("--panel-dir", default=os.path.join(A, "panel"))
    a = ap.parse_args()
    u = a.unit
    cfg = list(csv.DictReader(open("config/gene_scan.csv", newline="")))
    order = [r["species_id"] for r in cfg]
    cen = {r["species_id"]: r.get("centromere", "") for r in cfg}
    if a.genomes:
        keep = {x.strip() for x in a.genomes.split(",") if x.strip()}
        order = [sp for sp in order if sp in keep]
    P = a.panel_dir
    missing = [f for f in ("calls.tsv", "loci.tsv", "members.tsv", "queries.tsv") if not os.path.exists(os.path.join(P, f))]
    if missing:
        print(f"{P}: {', '.join(missing)} missing: run scan_panel.py first")
        return
    calls = {(r["species"], r["unit"]): r for r in rows(os.path.join(P, "calls.tsv"))}
    loci = collections.defaultdict(list)
    for r in rows(os.path.join(P, "loci.tsv")):
        loci[(r["species"], r["unit"])].append(r)
    mem = collections.defaultdict(list)
    for r in rows(os.path.join(P, "members.tsv")):
        mem[(r["species"], r["unit"])].append(r)
    queries = [r for r in rows(os.path.join(P, "queries.tsv")) if r.get("kind") == "gene" and r.get("name") == u]
    at = [r for r in queries if r.get("role") == "arabidopsis"]
    aside_path = os.path.join(P, "aside.tsv")
    aside = collections.defaultdict(list)
    for r in rows(aside_path):
        if r.get("unit") == u:
            aside[r["species"]].append(r)
    have_aside = os.path.exists(aside_path)
    if not have_aside:
        print(f"note: {aside_path} missing: set-aside alignments not shown")
    ann = {}

    def annot(sp):
        if sp not in ann:
            ann[sp] = Annotation(sp)
        return ann[sp]

    at_txt = ", ".join(f"{r['gene']} {r['length']} aa" for r in sorted(at, key=lambda x: x["gene"])) or "none listed"
    print(f"== {u}: the panel's genome search, genome by genome (Arabidopsis: {at_txt})")
    print("   members = annotated proteins of the gene (length, nearest Arabidopsis locus, position); queries = the "
          "proteins miniprot aligned to that genome; kept = loci the search owned; set aside = alignments whose nearest "
          "protein outside the genome was not the gene's")
    for sp in order:
        c = calls.get((sp, u))
        if c is None:
            continue
        note = f" ({c['note']})" if c.get("note") else ""
        print(f"  {sp:<26} {cen.get(sp, '')[:4]:<5} call {c['call']}{note}")
        spans = []
        ms = mem.get((sp, u), [])
        if ms:
            parts = []
            for r in ms:
                hit = (r.get("best_hit") or "").replace("AT|", "")
                loc = annot(sp).find(r["gene"])
                where = f" at {loc[0]}:{mb(loc[1])}-{mb(loc[2])} Mb" if loc else " (not found in the GFF3)"
                if loc:
                    spans.append((loc[0], loc[1], loc[2], r["gene"]))
                parts.append(f"{r['gene']} {r['length']} aa, nearest {hit or '?'} (round {r.get('round', '?')})"
                             f"{where}")
            print("    members: " + "; ".join(parts))
        else:
            print("    members: none")
        qs = [r for r in queries if sp in (r.get("targets") or "").split(",")]
        if qs:
            print("    queries: " + ", ".join(f"{qname(r)} ({r['length']} aa)" for r in qs))
        else:
            print("    queries: none aimed at this genome")
        if c["call"] in ("not searched", "undetermined"):
            print("    -> the genome search did not run here (or failed its detection gate): nothing to show")
            continue
        ks = sorted(loci.get((sp, u), []), key=lambda x: (x["contig"], num(x["start"])))
        if ks:
            print("    kept: " + ", ".join(
                f"{x['contig']}:{mb(x['start'])}Mb {x['status']} (cover {x.get('coverage', '?')}"
                f"{', ' + x['annotated_genes'] if x.get('annotated_genes') else ''})" for x in ks[:6])
                + (f" (+{len(ks) - 6})" if len(ks) > 6 else ""))
        else:
            print("    kept: none")
        al = aside.get(sp, [])
        if not have_aside:
            print("    set aside: unknown (aside.tsv missing)")
            continue
        if not al:
            print("    set aside: none" + ("  -> miniprot aligned none of the queries anywhere in this genome"
                                           if not ks else ""))
            continue
        why = collections.Counter((r.get("nearest_is") or "no hit or under 30 aa") for r in al)
        over = [r for r in al if any(overlaps(r["contig"], num(r["start"]), num(r["end"]), c0, s0, e0)
                                     for c0, s0, e0, _ in spans)]
        print(f"    set aside: {len(al)} alignments; nearest protein: "
              + "; ".join(f"{k} x{n}" for k, n in why.most_common(4))
              + (f"; over a member's gene: {len(over)}" if spans else ""))
        if spans and not over:
            print("    -> no alignment, kept or set aside, over the member's gene: miniprot did not reach it")
        show = sorted(over, key=lambda r: -float(r.get("coverage") or 0))
        show += sorted((r for r in al if r not in over), key=lambda r: -float(r.get("coverage") or 0))
        for r in show[:SHOW]:
            tag = " [over a member]" if r in over else ""
            print(f"      {r['contig']}:{mb(r['start'])}-{mb(r['end'])} Mb  query {r['query']}  cover "
                  f"{r.get('coverage', '?')}  frameshifts {r.get('frameshifts', '?')} stops {r.get('stops', '?')}  "
                  f"nearest {r.get('nearest_outside_genome', '?')} ({r.get('nearest_is', '?')}){tag}")

    for reg in a.region:
        sp, cc, s, e = parse_region(reg)
        print(f"== {u} in {sp} {cc}:{s / 1e6:.2f}-{e / 1e6:.2f} Mb")
        ks = [x for x in loci.get((sp, u), []) if overlaps(x["contig"], num(x["start"]), num(x["end"]), cc, s, e)]
        print("  kept loci: " + (", ".join(f"{x['contig']}:{mb(x['start'])}Mb {x['status']}" for x in ks) or "none"))
        al = [r for r in aside.get(sp, []) if overlaps(r["contig"], num(r["start"]), num(r["end"]), cc, s, e)]
        if not have_aside:
            print("  set aside here: unknown (aside.tsv missing)")
        elif al:
            print(f"  set aside here: {len(al)}")
            for r in sorted(al, key=lambda r: num(r["start"]))[:8]:
                print(f"    {mb(r['start'])}-{mb(r['end'])} Mb  query {r['query']}  cover {r.get('coverage', '?')}  "
                      f"frameshifts {r.get('frameshifts', '?')} stops {r.get('stops', '?')}  nearest "
                      f"{r.get('nearest_outside_genome', '?')} ({r.get('nearest_is', '?')})")
        else:
            print("  set aside here: none (miniprot aligned no query of the gene here)")
        an = annot(sp)
        if not an.loc:
            print(f"  annotated genes: {an.path} missing")
            continue
        member_of = {}
        for (sp2, u2), lst in mem.items():
            if sp2 == sp:
                for r in lst:
                    loc = an.find(r["gene"])
                    if loc:
                        member_of[loc[3]] = (u2, r)
        gs = [g for g in an.genes.get(cc, []) if g[0] <= e and g[1] >= s]
        print(f"  annotated genes here: {len(gs)}")
        for g0, g1, gid in gs:
            m = member_of.get(gid)
            tag = (f"  member of {m[0]}: {m[1]['gene']}, {m[1]['length']} aa, nearest "
                   f"{(m[1].get('best_hit') or '').replace('AT|', '')}, round {m[1].get('round', '?')}, "
                   f"family {m[1].get('family') or '?'}") if m else ""
            print(f"    {gid}  {g0 / 1e6:.3f}-{g1 / 1e6:.3f} Mb{tag}")

    if a.lengths:
        print(f"== {u}: member lengths (aa), genome by genome; Arabidopsis {at_txt}")
        for sp in order:
            ms = mem.get((sp, u), [])
            if ms:
                print(f"  {sp:<26} " + ", ".join(
                    f"{r['gene']} {r['length']} ({(r.get('best_hit') or '').replace('AT|', '')}"
                    f"{', ' + r['family'] if r.get('family') else ''})" for r in sorted(ms, key=lambda x: -num(x['length']))))


if __name__ == "__main__":
    main()
