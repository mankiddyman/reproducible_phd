#!/usr/bin/env python3
"""show_go.py -- step 7's GO terms of one category, read from go_terms.tsv: how many were tested, how many reach raw
swap p <= 0.05 and the smallest possible p (1/128), the top terms (raw swap p, then the rate-adjusted p_term), and
where terms named by keywords rank. For the cellular-component terms (category C), this is the genome-wide,
complex-level view: kinetochore, cohesin, condensin, spindle and the rest, as FANTASIA annotates them. Read-only.

usage (repository root): python3 workflow/scripts/comparative/show_go.py [--category C] [--top 15]
                         [--keywords kinetochore,centromer,...]
input: results/comparative/gene_scan/analysis/sets/go_terms.tsv (scan_sets.py). Standard library.
"""
import argparse
import csv
import os

A = "results/comparative/gene_scan/analysis"
KEYWORDS = "kinetochore,centromer,cohesin,condensin,spindle,chromosome segregation,shugoshin,synaptonemal,meiotic"
NAMES = {"C": "cellular component", "P": "biological process", "F": "molecular function"}


def num(x, default=1.0):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--category", default="C")
    ap.add_argument("--top", type=int, default=15)
    ap.add_argument("--keywords", default=KEYWORDS)
    ap.add_argument("--table", default=os.path.join(A, "sets", "go_terms.tsv"))
    a = ap.parse_args()
    with open(a.table, newline="") as fh:
        allr = list(csv.DictReader(fh, delimiter="\t"))
    rs = [r for r in allr if r["category"] == a.category]
    rs.sort(key=lambda r: (num(r["p_raw"]), num(r["p_term"]), r["go_id"]))
    floor = min([num(r["p_raw"]) for r in allr] or [1.0])
    n05 = sum(1 for r in rs if num(r["p_raw"]) <= 0.05)
    n128 = sum(1 for r in rs if num(r["p_raw"]) <= 1 / 128 + 1e-12)
    cat = NAMES.get(a.category, a.category)
    print(f"GO terms, {cat} ({a.category}): {len(rs)} tested of {len(allr)}; raw swap p <= 0.05: {n05}; at 1/128: "
          f"{n128} (about {len(rs) / 128:.1f} by chance if every term could reach it); smallest raw p in the whole "
          f"table {floor:g}")
    print(f"  top {min(a.top, len(rs))} (raw swap p, then p_term):")
    for r in rs[:a.top]:
        print(f"    {r['go_id']} {r['name'][:55]:<55} families {r['informative']:>4}  holo-loss transitions "
              f"{r['transitions_with_holo_loss']} ({r['holo_loss_in'] or '-'}), expected {r['expected']}, raw p "
              f"{r['p_raw']}, p_term {r['p_term']}")
    keys = [k.strip().lower() for k in a.keywords.split(",") if k.strip()]
    hits = [(i + 1, r) for i, r in enumerate(rs) if any(k in r["name"].lower() for k in keys)]
    print(f"  terms named by the keywords ({', '.join(keys)}): {len(hits)}")
    for rank, r in hits:
        print(f"    rank {rank:>4} of {len(rs)}  {r['go_id']} {r['name'][:55]:<55} families {r['informative']:>4}  "
              f"holo-loss transitions {r['transitions_with_holo_loss']} ({r['holo_loss_in'] or '-'}), raw p "
              f"{r['p_raw']}, p_term {r['p_term']}")


if __name__ == "__main__":
    main()
