#!/usr/bin/env python3
"""
DR61 -- all genes joined end to end: where does regia sit, and is it because of older duplicates?

The gene trees put regia's A next to Dionaea's A (DR36, DR44). The best tree of the joined
genes puts it next to the A of the core species. One of the two is misled. The suspects are
a few loci that pull very hard, above all those with an older duplicate (DR56): there one
copy is far too different, and in joined genes such a locus weighs more than ten normal ones.

So the joined genes of DR36 (part 4) are made again: with all loci, without the loci with an
older duplicate, and with only those. Each time the super tree is compared with trees that
differ from it only in who is next to whom in A: regia + Dionaea, regia + core species,
Dionaea + core species. The same for B. Model as in DR36: GTR+F+G, codon positions 1+2 and 3
apart. The log-likelihood is then added up locus by locus, which shows
  - how sure the sum is: the loci are drawn anew 10,000 times. How often does a tree win?
  - how many loci are best explained by each tree
  - what is left of the sum without the 5% of the loci that pull hardest

IN   DR/tree/super_top.nwk, DR/out/DR35_copies.csv, DR56_older_duplicates.csv, DR/codon/*.fna
OUT  DR/out/DR61_joined_genes.csv
RUN  python3 DR/DR61_joined_genes.py [cores]     a few minutes on 32 cores
"""
import csv, os, shutil, subprocess, sys, tempfile, time
from collections import defaultdict
import numpy as np

os.chdir(os.environ.get("SUBG_BASE", ".")); sys.path.insert(0, "DR")
from tree_functions import newick, nodes, parse, read_fa, tips, usable

IQ = os.environ.get("IQTREE", "/opt/share/software/bin/iqtree2"); CORES = min(int(sys.argv[1]) if len(sys.argv) > 1 else 32, 32, len(os.sched_getaffinity(0)))
LEAST, MAXBP, CORE = 9, 2_000_000, ("capensis", "binata", "paradoxa", "scorpioides"); TOP = open("DR/tree/super_top.nwk").read().strip()


def moved(half, way):
    """The super tree with another arrangement of regia, Dionaea and the core species in one half (A or B)."""
    t = parse(TOP); want = {f"{s}_{half}" for s in ("regia", "Dionaea") + CORE}; x = next(n for n in nodes(t) if n[2] and set(tips(n)) == want); part = {}
    def pieces(n):
        s = set(tips(n))
        if s == {f"regia_{half}"}: part["regia"] = n
        elif s == {f"Dionaea_{half}"}: part["Dionaea"] = n
        elif s == {f"{c}_{half}" for c in CORE}: part["core"] = n
        else: [pieces(c) for c in n[2]]
    pieces(x); a, b = way; c = ({"regia", "Dionaea", "core"} - {a, b}).pop(); x[2] = [["", None, [part[a], part[b]]], part[c]]
    return newick(t, length=False) + ";"


def loci():
    """One copy per unit at every locus with enough of the units, the fullest one (as in DR36)."""
    by = defaultdict(list); out = []
    for r in csv.DictReader(open("DR/out/DR35_copies.csv")):
        if r["sub"] not in ("", "NA"): by[r["locus"]].append((r["tip"], r["sub"]))
    for l, q in by.items():
        if len({s for _, s in q}) < LEAST or "Nepenthes" not in {s for _, s in q} or not os.path.exists(f"DR/codon/{l}.fna"): continue
        A = usable(read_fa(f"DR/codon/{l}.fna")); best = {}
        for tip, s in q:
            if tip in A: n = sum(c is not None for c in A[tip]); best[s] = max(best.get(s, (0, "")), (n, tip))
        if len(best) >= LEAST and "Nepenthes" in best: out.append((-len(best), l, {s: A[t] for s, (_, t) in best.items()}))
    return sorted(out, key=lambda x: x[:2])


def run(use, trees, U):
    """The log-likelihood of every tree at every locus (a row per locus, a column per tree)."""
    wd = tempfile.mkdtemp(prefix="dr61_"); P = {k: {s: [] for s in U} for k in ("p12", "p3")}; n = np.array([len(next(iter(d.values()))) for _, _, d in use])
    for (_, _, d), m in zip(use, n):
        for s in U: c = d.get(s) or [None]*m; P["p12"][s].append("".join(x[:2] if x else "--" for x in c)); P["p3"][s].append("".join(x[2] if x else "-" for x in c))
    try:
        for k, p in P.items():
            with open(f"{wd}/{k}.phy", "w") as fh: fh.write(f" {len(U)} {len(''.join(p[U[0]]))}\n" + "".join(f"{s}  {''.join(p[s])}\n" for s in U))
        open(f"{wd}/m.part", "w").write(f"#nexus\nbegin sets;\n charset p12 = {wd}/p12.phy: *;\n charset p3 = {wd}/p3.phy: *;\n charpartition m = GTR+F+G: p12, GTR+F+G: p3;\nend;\n"); open(f"{wd}/t.nwk", "w").write("\n".join(trees) + "\n")
        subprocess.run([IQ, "-p", f"{wd}/m.part", "-z", f"{wd}/t.nwk", "-n", "0", "-wsl", "-T", str(CORES), "--seed", "1", "-redo", "--quiet", "--prefix", f"{wd}/t"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        site = np.array([l.split()[1:] for l in open(f"{wd}/t.sitelh").read().strip().split("\n")[1:]], float)      # tree x site, first all of p12, then all of p3
        at = np.cumsum(np.r_[0, 2*n, n])[:-1]; s = np.add.reduceat(site, at, axis=1); return (s[:, :len(n)] + s[:, len(n):]).T
    finally: shutil.rmtree(wd, ignore_errors=True)


def main():
    t0 = time.time(); L = loci(); U = tips(parse(TOP)); old = {r["locus"]: r["older"] == "TRUE" for r in csv.DictReader(open("DR/out/DR56_older_duplicates.csv"))}; rng = np.random.default_rng(61)
    WAYS = [("regia", "Dionaea"), ("regia", "core"), ("Dionaea", "core")]; out = []
    print("\n  ALL GENES JOINED END TO END. Who is next to whom? Difference to the best of the three trees in log-likelihood units\n  (how often this tree wins when the loci are drawn anew; loci that this tree explains best)\n\n  " + f"{'loci':36s}{'half':>22s}" + "".join(f"{a + ' + ' + b:>26s}" for a, b in WAYS), flush=True)
    for name, ok in (("all", lambda l: True), ("without older duplicates", lambda l: old.get(l) is False), ("only those with an older duplicate", lambda l: old.get(l) is True)):
        use, bp = [], 0
        for x in L:
            if ok(x[1]) and bp < MAXBP: use.append(x); bp += 3*len(next(iter(x[2].values())))
        if len(use) < 50: print(f"  {name}: only {len(use)} loci, left out"); continue
        S = run(use, [moved(h, w) for h in "AB" for w in WAYS], U)
        for i, h in enumerate("AB"):
            D = S[:, 3*i:3*i + 3]; D = D - D.mean(1, keepdims=True); pull = np.ptp(D, axis=1)
            for what, E in ((h, D), (f"{h}, hardest 5% out", D[pull <= np.quantile(pull, .95)])):
                m = len(E); s = E.sum(0) - E.sum(0).max(); win = np.bincount((rng.multinomial(m, np.full(m, 1/m), 10000) @ E).argmax(1), minlength=3)/100; k = np.bincount(E.argmax(1), minlength=3)
                print(f"  {f'{name}, {len(use):,}' if what == 'A' else '':36s}{what:>22s}" + "".join(f"{f'{a:.0f} ({b:.0f}%; {c})':>26s}" for a, b, c in zip(s, win, k)), flush=True)
                out += [[name, m, what, "+".join(w), round(a, 2), b, c] for w, a, b, c in zip(WAYS, s, win, k)]
    with open("DR/out/DR61_joined_genes.csv", "w", newline="") as fh: w = csv.writer(fh); w.writerow("loci n half next_to_each_other difference wins_pct loci_best".split()); w.writerows(out)
    print(f"\n  {(time.time() - t0)/60:.1f} min on {CORES} cores. Wrote DR/out/DR61_joined_genes.csv")


if __name__ == "__main__":
    main()
