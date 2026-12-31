#!/usr/bin/env python3
"""
DR59 -- three histories of D. regia in simulated genes. What would the gene trees show?

  shared   one AAB for all sundews: regia's A, A' and B come from the core species' side
  own      an AAB of its own: regia's A and B come from Dionaea's side, its A' is a later
           copy of its own A (45 Ma)
  hybrid   A from Dionaea's side, A' from the core species' side, B from both

The genes, the speed of every plant, slow sorting and lost copies are those of DR45, the
trees are made as in DR34 and read as in DR44 and DR46. The labels are the true ones: what
the labelling adds in errors is in DR45. At every second locus the core species have
their own base composition, which makes their copies look alike.

What is counted, one answer per locus (first / second / third):
  A, Ap, B    who is next to regia's copy: Dionaea / the core species / neither
and at loci where regia and a core species kept both As (a set of its own, a quarter as many):
  pairs       A with A / crosswise / each plant's own two
  overwritten regia's A and A', Dionaea's A, a core A': A with Dionaea's and A' with the
              core's / regia's own two / crosswise. If regia's A had overwritten its A' in
              some genes, the second would be more frequent than the third

OUT  DR/out/DR59_histories.csv
RUN  python3 DR/DR59_three_histories.py [cores] [loci per history]     a minute or two on 40 cores
"""
import csv, itertools, os, re, shutil, subprocess, sys, tempfile, time
from collections import Counter
from multiprocessing import Pool
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"      # or numpy asks for the memory of a thread per core, once in every process
import numpy as np
sys.path.insert(0, "DR")
import DR45_made_up_plants as M
from tree_functions import usable, parse, distances

CORES, LOCI = (int(sys.argv[i]) if len(sys.argv) > i else d for i, d in ((1, 40), (2, 6000)))
IQ = os.environ.get("IQTREE", "/opt/share/software/bin/iqtree2"); TMP = "/dev/shm" if os.path.isdir("/dev/shm") else None; TIE = 5e-4
HIST, WHAT, AGE, CORE = ("shared", "own", "hybrid"), ("A", "Ap", "B", "pairs", "overwritten"), M.AGE, ("capensis", "binata", "paradoxa", "scorpioides")


def plants(kind, rng):
    """The history of the lineages, as in DR45: (name, age, children)."""
    core = lambda l: ("core" + l, AGE["core"], [("cap" + l, AGE["twin"], [f"capensis|{l}1", f"capensis|{l}2"]), ("bps" + l, AGE["bps"], [f"binata|{l}", ("ps" + l, AGE["ps"], [f"paradoxa|{l}", f"scorpioides|{l}"])])])
    sundew = lambda l: ("x" + l, AGE["sides"], [f"dionaea|{l}", ("y" + l, AGE["regia"], [core(l), f"regia|{l}"])])
    flytrap = lambda l, regia: ("x" + l, AGE["sides"], [core(l), ("y" + l, AGE["regia"], [regia, f"dionaea|{l}"])])
    Ap = core("Ap") if kind == "own" else ("xAp", AGE["regia"], [core("Ap"), "regia|Ap"])
    A = sundew("A") if kind == "shared" else flytrap("A", ("zA", 45, ["regia|A", "regia|Ap"]) if kind == "own" else "regia|A")
    B = sundew("B") if kind == "shared" or kind == "hybrid" and rng.random() < .5 else flytrap("B", "regia|B")
    return ("root", AGE["root"], ["nepenthes|N", ("AB", AGE["AB"], [("AAp", AGE["AAp"], [Ap, A]), B])])


def most(v):
    """The answer that most combinations of copies give, 0 if there is none."""
    c = [v.count(i) for i in (1, 2, 3)]; return c.index(max(c)) + 1 if max(c) and c.count(max(c)) == 1 else 0


def one(job):
    kind, i, both = job; rng = np.random.default_rng([59, HIST.index(kind), i, both]); sub = lambda t: t.split("|")[1].rstrip("12")
    while True:
        stem = {l for l in M.STEM if rng.random() < M.STEM[l]}; kept = {t for t in M.TIPS if (t.split("|")[0] in ("nepenthes", "dionaea", "regia") or sub(t) in stem) and rng.random() < M.KEEP[t.split("|")[0]][sub(t)]}
        if not both or {"regia|A", "regia|Ap"} <= kept and any({"A", "Ap"} <= {sub(t) for t in kept if t.startswith(s)} for s in CORE): break
    if not both and not any(f"regia|{l}" in kept and f"dionaea|{l[0]}" in kept and any(sub(t) == l and t.split("|")[0] in CORE for t in kept) for l in ("A", "Ap", "B")): return kind, None
    n = int(np.clip(rng.lognormal(np.log(330), .5), 115, 1100)); fa = {}
    for t, q in M.evolve(rng, M.gene_tree(rng, plants(kind, rng), kept, i % 2, False), n, np.exp(rng.normal(0, .25))).items():
        if rng.random() < .15: u = int(n*rng.uniform(.25, .7)); q = q[:u] + ["---"]*(n - u) if rng.random() < .5 else ["---"]*u + q[u:]      # an incomplete gene
        fa[t] = "".join(q)
    S = usable(fa); T = list(S)
    if len(T) < 4: return kind, None
    wd = tempfile.mkdtemp(prefix="dr59_", dir=TMP)
    try:
        with open(f"{wd}/a.fa", "w") as fh: fh.writelines(f">x{k}\n" + "".join(c or "---" for c in S[t]) + "\n" for k, t in enumerate(T))
        subprocess.run([IQ, "-s", f"{wd}/a.fa", "-m", "GTR+F+G", "-T", "1", "--seed", "1", "-redo", "--quiet", "--fast", "--prefix", f"{wd}/t"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=1800)
        E = distances(parse(open(f"{wd}/t.treefile").read().strip()))
    except Exception: return kind, None
    finally: shutil.rmtree(wd, ignore_errors=True)
    sums = {}                                                                  # distance between two units, mean over capensis' twins
    for a, b, d in E:
        u, v = (tuple((lambda t: (t.split("|")[0], sub(t)))(T[int(x[1:])])) for x in (a, b))
        for k in {(u, v), (v, u)}: sums.setdefault(k, []).append(d)
    dd = {k: sum(v)/len(v) for k, v in sums.items()}
    def with_whom(a, b, c, d):                                                 # who is next to a: b, c or d? 0 = a copy is missing, or a tie
        try: s = (dd[a, b] + dd[c, d], dd[a, c] + dd[b, d], dd[a, d] + dd[b, c])
        except KeyError: return 0
        near = [x < min(s) + TIE for x in s]; return near.index(True) + 1 if sum(near) == 1 else 0
    R, D, As, Bs = "regia", "dionaea", [("dionaea", "A")] + [(s, l) for s in ("regia",) + CORE for l in ("A", "Ap")], [(s, "B") for s in ("dionaea", "regia") + CORE]; out = {}
    for l in () if both else ("A", "Ap", "B"): out[l] = most([with_whom((R, l), (D, l[0]), (s, l), o) for s in CORE for o in [("nepenthes", "N")] + (As if l == "B" else Bs)])
    if not both: return kind, out
    out["pairs"] = most([{1: 1, 2: 3, 3: 2}.get(with_whom((R, "A"), (s, "A"), (R, "Ap"), (s, "Ap")), 0) for s in CORE])
    out["overwritten"] = most([with_whom((R, "A"), (D, "A"), (R, "Ap"), (s, "Ap")) for s in CORE])
    return kind, out


def main():
    t0 = time.time(); K = Counter(); trees = Counter()
    with Pool(CORES) as pool:
        for kind, o in pool.imap_unordered(one, [(h, i, 0) for i in range(LOCI) for h in HIST] + [(h, i, 1) for i in range(LOCI//4) for h in HIST], chunksize=8):
            if o: trees[kind] += 1; K.update((kind, w, a) for w, a in o.items() if a)
    if min(trees[h] for h in HIST) < .2*LOCI: sys.exit(f"  *** too few trees: {dict(trees)} (IQ-TREE at {IQ}?) ***")
    with open("DR/out/DR59_histories.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow("history what first second third".split()); w.writerows([h, x, *(K[h, x, a] for a in (1, 2, 3))] for h in HIST for x in WHAT)
    print("\n  THREE HISTORIES OF D. REGIA, SIMULATED GENES. One answer per locus, %\n\n  " + f"{'history':9s}{'trees':>6s}" + "".join(f"{t:>27s}" for t in ("A: Dio / core / neither", "A': Dio / core / neither", "B: Dio / core / neither", "A-A / crosswise / own two", "as split / own two / cross")))
    for h in HIST: print(f"  {h:9s}{trees[h]:6d}" + "".join(f"{' / '.join(f'{100*K[h, x, a]/max(1, n):.0f}' for a in (1, 2, 3))} ({n:,})".rjust(27) for x in WHAT for n in [sum(K[h, x, a] for a in (1, 2, 3))]))
    print(f"\n  {(time.time() - t0)/60:.1f} min on {CORES} cores. Wrote DR/out/DR59_histories.csv")


if __name__ == "__main__":
    main()
