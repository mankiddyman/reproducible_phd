#!/usr/bin/env python3
"""scan_rbh.py -- settles the "check gene tree" calls of scan_genome_check.py (plan step 4) by reciprocal best hits.

In such a call an ortholog-like hit of the candidate family F lies on an annotated gene g of another family X in the
holo genome H: either an ortholog of F that OrthoFinder put in another family (case 9 of the plan's figure), or a
close paralog. With S the mono-sister species of the call (its yardstick species), DIAMOND (blastp, --very-sensitive;
best = highest bitscore) asks two questions:
  A  are g's best hits among S's proteins all members of F?
  B  is g among the best hits in H of one of F's members in S?
  A and B     g is F's ortholog in another family                                   -> loss rejected,
              provided X has a gene in S or none outside the holo species of the transition: otherwise H and S
              may have lost different copies of an old duplication, and the survivors (paralogs) pass the test
  none of g's best hits in S is in F: g is another family's gene, so the
              ortholog-like hit was a paralog                                        -> loss holds
  otherwise   A without B, best hits tied between F and another family, no hit, or the proviso above fails
                                                                                      -> check gene tree, as before
Not tested, left to the gene trees: a hit on a gene of F itself (a paralog question, case 3), a family with no gene
in S, and a gene whose protein is missing from H's proteome. Family verdicts per transition are then recomputed as
scan_genome_check.py does (rejected > check gene tree > undetermined > verified), with the families still lost on at
least min_holo_losses transitions.

Reads <out>/genome_check/calls.tsv, the OrthoFinder families and proteomes. Writes <out>/genome_check/calls_rbh.tsv,
families_rbh.tsv, summary_rbh.txt and rbh/ (the DIAMOND databases and hit tables).
usage: python3 scan_rbh.py --config config/gene_scan_analysis.yaml --diamond PATH [--threads 8]
Standard library, PyYAML and DIAMOND.
"""
import argparse
import collections
import csv
import os
import subprocess
import sys

import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_orthofinder_runs import run_tables  # noqa: E402

PROTEINS = "results/comparative/gene_scan/orthofinder_input/{sp}.fa"
ORDER = ["loss rejected", "check gene tree", "undetermined"]       # family status per transition, first found wins


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def read_fasta(path, want):
    """{id: sequence} for the ids in want (first word of the header)"""
    out, cur, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    out[cur] = "".join(buf)
                w = line[1:].split()
                cur, buf = (w[0] if w and w[0] in want else None), []
            elif cur is not None:
                buf.append(line.strip().replace("*", ""))
    if cur is not None:
        out[cur] = "".join(buf)
    return out


def best_hits(a, work, tag, queries, db_sp):
    """queries {id: sequence} against db_sp's proteome -> {id: (set of best subjects, bitscore, identity %)};
    subjects tied at the best bitscore are all kept"""
    if not queries:
        return {}
    db = os.path.join(work, db_sp)
    if not os.path.exists(db + ".dmnd"):
        subprocess.run([a.diamond, "makedb", "--in", PROTEINS.format(sp=db_sp), "-d", db, "--quiet"], check=True)
    qf, out = os.path.join(work, f"{tag}.faa"), os.path.join(work, f"{tag}.tsv")
    with open(qf, "w") as fh:
        for q, s in sorted(queries.items()):
            fh.write(f">{q}\n{s}\n")
    subprocess.run([a.diamond, "blastp", "-q", qf, "-d", db, "-o", out, "--very-sensitive", "-k", "5", "-p",
                    str(a.threads), "--quiet", "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "evalue",
                    "bitscore"], check=True)
    best = {}
    with open(out) as fh:
        for line in fh:
            q, s, pid, _, _, bs = line.rstrip("\n").split("\t")[:6]
            bs = float(bs)
            if q not in best or bs > best[q][1]:
                best[q] = ({s}, bs, float(pid))
            elif bs == best[q][1]:
                best[q][0].add(s)
    return best


def family_table(rows, kmin):
    fstat = collections.defaultdict(dict)
    for r in rows:
        fstat[r["family"]].setdefault(r["transition"], []).append(r["verdict"])
    frows, tcount = [], collections.defaultdict(collections.Counter)
    for fam in sorted(fstat):
        per_t = {t: next((x for x in ORDER if x in vs), "verified") for t, vs in fstat[fam].items()}
        for t, x in per_t.items():
            tcount[t][x] += 1
        ver = sorted(t for t, x in per_t.items() if x == "verified")
        frows.append([fam, len(per_t), ",".join(sorted(per_t)), len(ver), ",".join(ver)]
                     + [",".join(sorted(t for t, x in per_t.items() if x == k)) for k in ORDER]
                     + [int(len(ver) >= kmin)])
    return frows, tcount


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", required=True)
    ap.add_argument("--diamond", required=True)
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()
    with open(a.config) as fh:
        cfg = yaml.safe_load(fh)
    gc = os.path.join(cfg["out"], "genome_check")
    kmin = int(cfg["candidate_tier"]["min_holo_losses"])
    work = os.path.join(gc, "rbh")
    os.makedirs(work, exist_ok=True)
    rows = read_tsv(os.path.join(gc, "calls.tsv"))
    _, groups, g2f = run_tables(cfg["orthofinder"])
    lines = []

    def say(s=""):
        print(s, flush=True)
        lines.append(s)

    todo = [r for r in rows if r["verdict"] == "check gene tree" and r["gene"] and r["yardstick_species"]]
    say(f"scan_rbh.py: {len(todo)} 'check gene tree' calls of {len(rows)} (DIAMOND {a.diamond})")

    # sequences: each holo gene g, and the candidate family's members in the mono sister S
    want = collections.defaultdict(set)
    for r in todo:
        want[r["holo_species"]].add(r["gene"])
        want[r["yardstick_species"]].update(groups.get(r["family"], {}).get(r["yardstick_species"], []))
    seq = {sp: read_fasta(PROTEINS.format(sp=sp), ids) for sp, ids in want.items()}

    tested, qa, qb = [], collections.defaultdict(dict), collections.defaultdict(dict)
    for r in todo:
        h, s, g, f = r["holo_species"], r["yardstick_species"], r["gene"], r["family"]
        members = [m for m in groups.get(f, {}).get(s, []) if m in seq[s]]
        if r["gene_family"] == f:
            r["reason"] += "; reciprocal best hits not used: the hit gene is in the family itself (a paralog question)"
        elif not members:
            r["reason"] += f"; reciprocal best hits not used: no protein of {f} from {s}"
        elif g not in seq[h]:
            r["reason"] += f"; reciprocal best hits not used: {g} is not in {h}'s proteome"
        else:
            tested.append(r)
            qa[s][f"{h}|{g}"] = seq[h][g]                               # A: g against S
            for m in members:
                qb[h][f"{s}|{m}"] = seq[s][m]                           # B: F's members in S against H
    ba, bb = {}, {}
    for s, q in sorted(qa.items()):
        ba.update(best_hits(a, work, f"A_against_{s}", q, s))
    for h, q in sorted(qb.items()):
        bb.update({(h, k): v for k, v in best_hits(a, work, f"B_against_{h}", q, h).items()})

    holo_of = collections.defaultdict(set)
    for r in rows:
        holo_of[r["transition"]].add(r["holo_species"])
    for r in tested:
        h, s, g, f = r["holo_species"], r["yardstick_species"], r["gene"], r["family"]
        members = set(groups.get(f, {}).get(s, []))
        ah = ba.get(f"{h}|{g}")
        b_ok = sorted(m for m in members if g in bb.get((h, f"{s}|{m}"), (set(),))[0])
        x_sp = {sp for sp, gs in groups.get(r["gene_family"], {}).items() if gs}
        if ah and ah[0] <= members and b_ok and not (s in x_sp or x_sp <= holo_of[r["transition"]]):
            r["reason"] += (f"; reciprocal best hits agree, but {r['gene_family']} has genes outside the holo species "
                            f"and none in {s}: copies lost on both sides of an old duplication can pass as orthologs")
        elif ah and ah[0] <= members and b_ok:
            r["verdict"] = "loss rejected"
            r["reason"] = (f"reciprocal best hits: {g} ({r['gene_family']}) and {b_ok[0]} of {f} in {s} "
                           f"({ah[2]:.0f}% identity): an ortholog OrthoFinder put in another family")
        elif ah and not (ah[0] & members):
            x = sorted(ah[0])[0]
            r["verdict"] = "loss holds"
            r["reason"] = (f"reciprocal best hits: {g}'s best hit in {s} is {x} of {g2f.get((s, x), 'no family')}, "
                           f"not {f}: the ortholog-like hit was a paralog")
        else:
            r["reason"] += "; reciprocal best hits unclear: " + (
                f"no hit of {g} in {s}" if not ah else
                f"{g}'s best hits in {s} tie between {f} and another family" if ah[0] - members else
                f"{g}'s best hit in {s} is in {f}, but no member of {f} has {g} as its best hit in {h}")
    res = collections.Counter(r["verdict"] for r in todo)
    say(f"tested by reciprocal best hits: {len(tested)}; left to the gene trees untested: {len(todo) - len(tested)} "
        f"(hit in the family itself, no sister protein, or protein missing)")
    say("the 'check gene tree' calls now: " + ", ".join(f"{k} {v}" for k, v in sorted(res.items())))

    header = list(rows[0].keys()) if rows else []
    write_tsv(os.path.join(gc, "calls_rbh.tsv"), header, [[r[k] for k in header] for r in rows])
    before, tb = family_table(read_tsv(os.path.join(gc, "calls.tsv")), kmin)
    frows, tcount = family_table(rows, kmin)
    write_tsv(os.path.join(gc, "families_rbh.tsv"),
              ["family", "k_holo_checked", "checked_in", "k_verified", "verified_in", "rejected_in", "check_tree_in",
               "undetermined_in", f"still_candidate_ge{kmin}"], frows)
    say("per transition, family losses verified / rejected / to check by gene tree / undetermined (before -> after):")
    for t in sorted(tcount):
        c, b = tcount[t], tb[t]
        say(f"  {t}: " + ", ".join(f"{b[k]} -> {c[k]} {k}" for k in ("verified", "loss rejected", "check gene tree",
                                                                         "undetermined")))
    still = [r for r in frows if r[-1] == 1]
    say(f"families still at the candidate tier (>= {kmin} verified holo losses): {len(still)} of {len(frows)} "
        f"(before: {sum(r[-1] for r in before)})")
    for r in still:
        say(f"  {r[0]}: verified in {r[4]}")
    with open(os.path.join(gc, "summary_rbh.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    say(f"written: {gc}/calls_rbh.tsv, families_rbh.tsv, summary_rbh.txt, rbh/")


if __name__ == "__main__":
    main()
