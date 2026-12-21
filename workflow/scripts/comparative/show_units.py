#!/usr/bin/env python3
"""show_units.py -- the panel's evidence for a few genes, genome by genome: the call, copies in OrthoFinder's input
and in the whole assembly, and each locus (sequence, position, status, the annotated genes it overlaps; * = in
OrthoFinder's input), then step 8's per-gene table (unit_copies.tsv) for those genes, transition by transition.
Read-only. Committed copy of the helper used in check_paste.sh (2026-12-18), with the annotated genes added.

usage (repository root): python3 workflow/scripts/comparative/show_units.py KNL2 BUB3.3 SGO [--genomes A,B]
inputs: config/gene_scan.csv; results/comparative/gene_scan/analysis/panel/calls.tsv and loci.tsv;
        .../copies/unit_copies.tsv (optional). Standard library.
"""
import argparse
import csv
import os

A = "results/comparative/gene_scan/analysis"
MAX_LOCI = 8


def rows(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("units", nargs="*", default=["SYN4", "SYN3", "CENH3"])
    ap.add_argument("--genomes", default="", help="comma-separated species_id (default: all, in config order)")
    a = ap.parse_args()
    cfg = list(csv.DictReader(open("config/gene_scan.csv", newline="")))
    order = [r["species_id"] for r in cfg]
    if a.genomes:
        keep = [x.strip() for x in a.genomes.split(",") if x.strip()]
        order = [sp for sp in order if sp in keep]
    cen = {r["species_id"]: r.get("centromere", "") for r in cfg}
    calls = {(r["species"], r["unit"]): r for r in rows(os.path.join(A, "panel", "calls.tsv"))}
    loci = {}
    for r in rows(os.path.join(A, "panel", "loci.tsv")):
        loci.setdefault((r["species"], r["unit"]), []).append(r)
    up = os.path.join(A, "copies", "unit_copies.tsv")
    uc = rows(up) if os.path.exists(up) else []
    for u in a.units:
        print(f"== {u}: per genome (call; intact or truncated loci in OrthoFinder's input / in the whole assembly; "
              "loci: sequence:start status [annotated genes], * = in the input)")
        seen = False
        for sp in order:
            c = calls.get((sp, u))
            if c is None:
                continue
            seen = True
            ls = sorted(loci.get((sp, u), []), key=lambda x: (x["contig"], int(x["start"] or 0)))
            lt = ", ".join(f"{x['contig']}:{int(x['start'] or 0) / 1e6:.2f}Mb {x['status']}"
                           f"{'*' if x.get('in_orthofinder_input') == 'True' else ''}"
                           + (f" [{x['annotated_genes']}]" if x.get("annotated_genes") else "") for x in ls[:MAX_LOCI])
            more = f" (+{len(ls) - MAX_LOCI})" if len(ls) > MAX_LOCI else ""
            note = f"  note: {c['note']}" if c.get("note") else ""
            print(f"  {sp:<26} {cen.get(sp, '')[:4]:<5} {c['call']:<20} {c['copies_input']:>2} / {c['copies_all']:>2}  "
                  f"{lt}{more}{note}")
        if not seen:
            print(f"  no call for {u} in {os.path.join(A, 'panel', 'calls.tsv')}")
        sel = [r for r in uc if r["unit"] == u]
        if sel:
            print("   step 8 per transition (copies holo | sister | outgroup; event):")
            for r in sel:
                print(f"     {r['transition']}  {r['holo_copies']} | {r['sister_copies']} | {r['outgroup_copies']}; "
                      f"{r['event']}")


if __name__ == "__main__":
    main()
