#!/usr/bin/env python3
"""
DR41 -- is regia next to Dionaea only because the core species evolve fast?

A tree can put two copies together because the two others are both fast (long
branches attract each other). The core species are the fast ones, regia is the
slowest. So the same question is asked with four copies at a time: regia,
Dionaea, one core species, and a fourth copy from outside (a B copy where the
question is about A, an A or A' copy where it is about B). The fourth copy is
once a fast one, from the core species: the error then goes towards regia +
Dionaea. And once a slow one, regia's own: the error then goes the other way,
towards Dionaea + core. What shows in both versions is not made by speed.

The same loci and the same columns are used for every version. Then once more
with codon positions 1 and 2 only, which change slowly, and with position 3.

IN   DR/out/DR35_copies.csv, DR/codon/*.fna
OUT  DR/out/DR41_four_copies.csv     one line per locus, copy and version
RUN  python3 DR/DR41_four_copies.py [cores]      about a minute on 60 cores
"""
import csv, os, shutil, subprocess, sys, tempfile, time
from collections import Counter, defaultdict
from math import comb
from multiprocessing import Pool

os.chdir(os.environ.get("SUBG_BASE", "."))
sys.path.insert(0, "DR")
from tree_functions import codons, distances, parse, read_fa

IQ = os.environ.get("IQTREE", "/opt/share/software/bin/iqtree2")
CORES = int(sys.argv[1]) if len(sys.argv) > 1 else 64
TMP = "/dev/shm" if os.path.isdir("/dev/shm") else None
CORE = ("binata", "paradoxa", "scorpioides", "capensis")                      # the first one that has the copy is taken
SLOW = {"A": ("regia_B",), "B": ("regia_A", "regia_Ap")}                       # for A always a B copy: A and A' of one species can have exchanged sequence and then stick together
FAST = {"A": ("B",), "B": ("A", "Ap")}
VERSIONS = (("slow fourth copy", "slow", (0, 1, 2)), ("fast fourth copy", "fast", (0, 1, 2)), ("slow, codon positions 1+2", "slow", (0, 1)), ("slow, codon position 3", "slow", (2,)))
TIE, LEAST = 5e-4, 100


def tree(S, pos, wd):
    """ML tree of four sequences; which two pairs does it make? 1 = regia with Dionaea, 2 = regia with the core copy, 3 = Dionaea with the core copy, 0 = no decision."""
    with open(f"{wd}/a.fa", "w") as fh:
        for n, s in S.items(): fh.write(f">{n}\n" + "".join(c[i] for c in s for i in pos) + "\n")
    subprocess.run([IQ, "-s", f"{wd}/a.fa", "-m", "GTR+F+G", "-T", "1", "--seed", "1", "-redo", "--quiet", "--prefix", f"{wd}/t"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=600)
    if not os.path.exists(f"{wd}/t.treefile"): return None
    d = {frozenset(x[:2]): x[2] for x in distances(parse(open(f"{wd}/t.treefile").read()))}; os.remove(f"{wd}/t.treefile")
    g = lambda a, b: d[frozenset((a, b))]
    s = sorted((g(*p) + g(*q), k) for k, (p, q) in enumerate(((("R", "D"), ("C", "O")), (("R", "C"), ("D", "O")), (("D", "C"), ("R", "O"))), 1))
    return s[0][1] if s[1][0] - s[0][0] > TIE else 0


def one(job):
    locus, l, who = job; wd = tempfile.mkdtemp(prefix="dr41_", dir=TMP); out = []
    try:
        fa = read_fa(f"DR/codon/{locus}.fna"); Q = {}
        for k, tips in who.items():                                           # the fullest copy of a unit
            c = max((codons(fa[t]) for t in tips if t in fa), key=lambda c: sum(x is not None for x in c), default=None)
            if c is None: return None
            Q[k] = c
        col = [i for i in range(min(map(len, Q.values()))) if all(c[i] is not None for c in Q.values())]
        if len(col) < LEAST: return None
        for name, o, pos in VERSIONS:
            r = tree({n: [Q[k][i] for i in col] for n, k in (("R", "R"), ("D", "D"), ("C", "C"), ("O", o))}, pos, wd)
            if r is None: return None
            out.append((locus, l, name, len(col), r))
        return out
    except Exception:
        return None
    finally:
        shutil.rmtree(wd, ignore_errors=True)


def p_equal(a, b):
    """Two-sided binomial test: are a and b equally frequent?"""
    n, k = a + b, min(a, b)
    return min(1.0, 2*sum(comb(n, i) for i in range(k + 1))/2**n) if n else 1.0


def main():
    by = defaultdict(lambda: defaultdict(list))
    for r in csv.DictReader(open("DR/out/DR35_copies.csv")):
        if r["sub"] not in ("", "NA"): by[r["locus"]][r["sub"]].append(r["tip"])
    J = []
    for locus, U in by.items():
        for l in "AB":
            c = next((s for s in CORE if f"{s}_{l}" in U and any(f"{s}_{x}" in U for x in FAST[l])), None); slow = next((x for x in SLOW[l] if x in U), None)
            if c is None or slow is None or f"regia_{l}" not in U or f"Dionaea_{l}" not in U: continue
            fast = next(f"{c}_{x}" for x in FAST[l] if f"{c}_{x}" in U)
            J.append((locus, l, {"R": U[f"regia_{l}"], "D": U[f"Dionaea_{l}"], "C": U[f"{c}_{l}"], "slow": U[slow], "fast": U[fast]}))
    t0 = time.time(); print(f"  {len(J)} sets of copies, {len(VERSIONS)} trees each, {CORES} cores", flush=True); R = []
    with Pool(CORES) as pool:
        for i, r in enumerate(pool.imap_unordered(one, J, chunksize=4), 1):
            if r: R += r
            if i % max(1, len(J)//4) == 0: print(f"    {i} of {len(J)}, {time.time() - t0:.0f} s", flush=True)
    if len(R) < .3*len(J)*len(VERSIONS): sys.exit("  *** too few trees: is IQ-TREE there? ***")
    with open("DR/out/DR41_four_copies.csv", "w", newline="") as fh: w = csv.writer(fh); w.writerow("locus copy version codons answer".split()); w.writerows(sorted(R))
    N = defaultdict(Counter)
    for locus, l, v, n, a in R: N[l, v][a] += 1
    for l in "AB":
        print(f"\n  {l}: {sum(N[l, VERSIONS[0][0]].values())} loci, the same for every version (33% = nothing to find)\n\n    {'':28s}{'regia+Dionaea':>14s}{'regia+core':>12s}{'Dionaea+core':>14s}{'no decision':>13s}   are the last two equal?")
        for v, _, _ in VERSIONS:
            c = N[l, v]; n = c[1] + c[2] + c[3]
            print(f"    {v:28s}{100*c[1]/n:13.0f}%{100*c[2]/n:11.0f}%{100*c[3]/n:13.0f}%{c[0]:13d}   p = {p_equal(c[2], c[3]):.2g}")
    print("\n  wrote DR/out/DR41_four_copies.csv")


if __name__ == "__main__":
    main()
