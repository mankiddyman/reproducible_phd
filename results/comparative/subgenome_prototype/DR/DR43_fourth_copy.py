#!/usr/bin/env python3
"""
DR43 -- which side does each part of regia come from, once copies of one genome can no longer pull at each other?

DR41 showed the problem. A tree of four copies (regia, Dionaea, a core species, and a fourth copy from outside) gives
another answer when the fourth copy is another one. Copies that sit in the same genome look more alike than their
history says (same base composition, same speed), and a tree puts them together. That pull always goes one way:

  fourth copy from   it pulls away      so this answer grows     untouched, and compared here
  regia              regia's copy       Dionaea + core           regia + Dionaea against regia + core
  Dionaea            Dionaea's copy     regia + core             regia + Dionaea against Dionaea + core
  the core species   the core copy      regia + Dionaea          regia + core against Dionaea + core

So the same loci are asked three times, and one set of shares is fitted that all three agree with, with one pull per
genome (EM; ranges from drawing the loci again 1,000 times). Nepenthes as the fourth copy has no partner in the tree
and takes no part in the fit: it is the check. So are trees that only see purine or pyrimidine: if base composition
is behind the pull, it gets smaller there.

The question for A and B: is regia's copy next to Dionaea's or next to the core species'? Dionaea has no A', so the
question for A' is: is it next to the core species' A', or next to the A that Dionaea has?

IN   DR/out/DR35_copies.csv, DR/codon/*.fna
OUT  DR/out/DR43_fourth_copy.csv     one line per tree
     DR/out/DR43_sides.csv           the shares without the pull, with ranges
RUN  python3 DR/DR43_fourth_copy.py [cores]      two to three minutes on 100 cores
"""
import csv, os, random, shutil, subprocess, sys, tempfile, time
from collections import defaultdict
from multiprocessing import Pool

os.chdir(os.environ.get("SUBG_BASE", "."))
sys.path.insert(0, "DR")
from tree_functions import codons, distances, parse, read_fa

IQ = os.environ.get("IQTREE", "/opt/share/software/bin/iqtree2")
CORES = int(sys.argv[1]) if len(sys.argv) > 1 else 64
TMP = "/dev/shm" if os.path.isdir("/dev/shm") else None
CORE, PER_LOCUS = ("binata", "paradoxa", "scorpioides", "capensis"), 2          # up to two core species per locus; the locus still has one vote
PART = {"A": ("A", "A", ("B",)), "Ap": ("Ap", "A", ("B",)), "B": ("B", "B", ("A", "Ap"))}      # regia's and the core's copy, Dionaea's copy, where the fourth copy comes from
FROM = ("regia", "Dionaea", "core", "Nepenthes", "core, two letters")
PULLED = {"regia": 2, "Dionaea": 1, "core": 0}                                 # the answer that grows: 0 regia + Dionaea, 1 regia + core, 2 Dionaea + core
WAYS, NAME = ("regia+Dionaea", "regia+core", "Dionaea+core"), {"A": "A", "Ap": "A'", "B": "B"}
TIE, LEAST, RY = 5e-4, 100, str.maketrans("AGCT", "0011")


def tree(S, two, wd):
    """ML tree of four sequences. 1, 2, 3 = which two pairs it makes (see WAYS), 0 = no decision."""
    with open(f"{wd}/a.fa", "w") as fh:
        for n, s in S.items(): fh.write(f">{n}\n{''.join(s).translate(RY) if two else ''.join(s)}\n")
    model = ["-st", "BIN", "-m", "GTR2+FO+G"] if two else ["-m", "GTR+F+G"]
    subprocess.run([IQ, "-s", f"{wd}/a.fa", *model, "-T", "1", "--seed", "1", "-redo", "--quiet", "--prefix", f"{wd}/t"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=600)
    if not os.path.exists(f"{wd}/t.treefile"): return None
    d = {frozenset(x[:2]): x[2] for x in distances(parse(open(f"{wd}/t.treefile").read()))}; os.remove(f"{wd}/t.treefile")
    g = lambda a, b: d[frozenset((a, b))]
    s = sorted((g(*p) + g(*q), k) for k, (p, q) in enumerate(((("R", "D"), ("C", "O")), (("R", "C"), ("D", "O")), (("D", "C"), ("R", "O"))), 1))
    return s[0][1] if s[1][0] - s[0][0] > TIE else 0


def one(job):
    locus, part, species, who, fourth = job; wd = tempfile.mkdtemp(prefix="dr43_", dir=TMP); out = []
    try:
        fa = read_fa(f"DR/codon/{locus}.fna")
        full = lambda tips: max((codons(fa[t]) for t in tips if t in fa), key=lambda c: sum(x is not None for x in c), default=None)     # the fullest copy of a unit
        Q = {k: full(t) for k, t in who.items()}
        if None in Q.values(): return []
        for o, tips in fourth.items():
            c = full(tips)
            if c is None: continue
            S = {**Q, "O": c}; col = [i for i in range(min(map(len, S.values()))) if all(x[i] is not None for x in S.values())]
            if len(col) < LEAST: continue
            for name in ((o, "core, two letters") if o == "core" else (o,)):
                r = tree({k: [x[i] for i in col] for k, x in S.items()}, name != o, wd)
                if r is not None: out.append((locus, part, species, name, len(col), r))
        return out
    except Exception:
        return out
    finally:
        shutil.rmtree(wd, ignore_errors=True)


def fit(N, steps=300):
    """One set of shares p and one pull s per genome: observed share = (1 - s) p, plus s for the answer that the pull makes grow."""
    p, s = [1/3]*3, {o: .1 for o in PULLED}
    for _ in range(steps):
        T = [0.0]*3
        for o, k in PULLED.items():
            n = N[o]; m = sum(n)
            if not m: continue
            by_pull = n[k]*s[o]/(s[o] + (1 - s[o])*p[k]) if s[o] + (1 - s[o])*p[k] > 0 else 0
            s[o] = by_pull/m
            for i in range(3): T[i] += n[i] - (by_pull if i == k else 0)
        p = [t/sum(T) for t in T]
    return p, s


def main():
    by = defaultdict(lambda: defaultdict(list))
    for r in csv.DictReader(open("DR/out/DR35_copies.csv")):
        if r["sub"] not in ("", "NA"): by[r["locus"]][r["sub"]].append(r["tip"])
    J = []
    for locus, U in by.items():
        for part, (mine, dio, other) in PART.items():
            if f"regia_{mine}" not in U or f"Dionaea_{dio}" not in U: continue
            have = sorted((s for s in CORE if f"{s}_{mine}" in U), key=lambda s: not any(f"{s}_{x}" in U for x in other))[:PER_LOCUS]      # those with a fourth copy of their own first
            for s in have:
                four = {"regia": [f"regia_{x}" for x in other], "Dionaea": ["Dionaea_" + ("B" if dio == "A" else "A")], "core": [f"{s}_{x}" for x in other], "Nepenthes": ["Nepenthes"]}
                four = {o: next((U[u] for u in us if u in U), None) for o, us in four.items()}
                J.append((locus, part, s, {"R": U[f"regia_{mine}"], "D": U[f"Dionaea_{dio}"], "C": U[f"{s}_{mine}"]}, {o: t for o, t in four.items() if t}))
    random.seed(1); random.shuffle(J)
    if os.environ.get("LIMIT"): J = [j for j in J if len(j[4]) == 4][:int(os.environ["LIMIT"])]        # for a quick test
    t0 = time.time(); print(f"  {len(J)} sets of three copies, up to five trees each, {CORES} cores", flush=True); R = []
    with Pool(CORES) as pool:
        for i, r in enumerate(pool.imap_unordered(one, J, chunksize=4), 1):
            R += r
            if i % max(1, len(J)//4) == 0: print(f"    {i} of {len(J)}, {time.time() - t0:.0f} s", flush=True)
    if len(R) < len(J): sys.exit("  *** too few trees: is IQ-TREE there? ***")
    with open("DR/out/DR43_fourth_copy.csv", "w", newline="") as fh: w = csv.writer(fh); w.writerow("locus part species fourth codons answer".split()); w.writerows(sorted(R))
    out = []; rng = random.Random(1)
    for part in PART:
        V = defaultdict(lambda: defaultdict(list))                             # locus -> fourth copy -> answers of its core species
        for locus, p_, s, o, n, a in R:
            if p_ == part and a: V[locus][o].append(a - 1)
        share = lambda v: [v.count(i)/len(v) for i in range(3)]
        X = [{o: share(v) for o, v in W.items()} for W in V.values() if all(o in W for o in PULLED)]          # the loci that have all three fourth copies
        total = lambda S, o: [sum(x[o][i] for x in S if o in x) for i in range(3)]
        print(f"\n  regia's {NAME[part]}: {len(X)} loci that have every fourth copy (33% = nothing to find)" + ("; Dionaea stands for its A, it has no A'" if part == "Ap" else "") + "\n")
        print(f"    {'fourth copy from':22s}" + "".join(f"{w:>15s}" for w in WAYS) + "    loci")
        for o in FROM:
            n = total(X, o); m = sum(n)
            if m: print(f"    {o:22s}" + "".join(f"{100*z/m:14.0f}%" for z in n) + f"{m:8.0f}" + ("   (pulls at " + {"regia": "Dionaea+core", "Dionaea": "regia+core", "core": "regia+Dionaea"}[o] + ")" if o in PULLED else ""))
        p, s = fit({o: total(X, o) for o in PULLED}); B = []
        for _ in range(1000): Y = rng.choices(X, k=len(X)); B.append(fit({o: total(Y, o) for o in PULLED}, 60))
        q = lambda v: (sorted(v)[25], sorted(v)[974]); rows = [(w, p[i], *q([b[0][i] for b in B])) for i, w in enumerate(WAYS)]
        print(f"    {'WITHOUT THE PULL':22s}" + "".join(f"{100*z[1]:14.0f}%" for z in rows) + "\n    " + f"{'  95% range':22s}" + "".join(f"{f'{100*z[2]:.0f} to {100*z[3]:.0f}':>15s}" for z in rows))
        top = max(range(3), key=lambda i: p[i]); sure = min(sum(b[0][top] > b[0][i] for b in B)/len(B) for i in range(3) if i != top)
        print(f"    leads: {WAYS[top]}, in {100*sure:.1f}% of the redraws. Pull, share of loci: " + ", ".join(f"{o} {100*s[o]:.0f}%" for o in PULLED))
        out += [(part, w, f"{a:.4f}", f"{lo:.4f}", f"{hi:.4f}", len(X), WAYS[top], f"{sure:.4f}") for w, a, lo, hi in rows]
    with open("DR/out/DR43_sides.csv", "w", newline="") as fh: w = csv.writer(fh); w.writerow("part way share low high loci leads redraws".split()); w.writerows(out)
    # do the genomes differ in base composition? Third positions, copies at the same loci
    G = defaultdict(list)
    for locus in random.Random(2).sample(sorted(by), min(1500, len(by))):
        fa = read_fa(f"DR/codon/{locus}.fna") if os.path.exists(f"DR/codon/{locus}.fna") else {}
        for u, tips in by[locus].items():
            for t in tips:
                c = [x[2] for x in codons(fa[t]) if x] if t in fa else []
                if len(c) >= LEAST: G[u.split("_")[0]].append(sum(z in "GC" for z in c)/len(c))
    print("\n  G and C at third codon positions: " + ", ".join(f"{g} {100*sum(v)/len(v):.1f}%" for g, v in sorted(G.items())))
    print("\n  wrote DR/out/DR43_fourth_copy.csv, DR43_sides.csv")


if __name__ == "__main__":
    main()
