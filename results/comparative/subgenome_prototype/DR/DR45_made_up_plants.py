#!/usr/bin/env python3
"""
DR45 -- made-up plants with a known history: does the method find what is there?

Every set is seven made-up genomes with about 5,900 loci. Eight ancestral
chromosomes were cut and shuffled along the chromosomes of each species, copies
were lost about as often as in the real plants, and every lineage has its real
speed. Where two splits follow each other quickly, the ancestor hands down its
gene versions at random (coalescent). Sequences change codon by codon. Then the
same scripts as for the real data: small trees and labels (DR02a, DR02), gene
trees (DR34), A against A' (DR35), votes for regia's copies (DR44).

regia's A always comes from Dionaea's side and its A' from the core species'
side. Only its B differs:
  flytrap      every B gene from Dionaea's side
  sundew       every B gene from the core species' side
  both         half of the genes from each side
  overwritten  as flytrap, but at 12% of the loci Dionaea's A copy has
               overwritten its B copy (gene conversion, 30 to 54 Ma ago)
  star         nothing to find: regia, Dionaea and the core species part at once
Four sets of each. In two of the four the core species change their base
composition, so that the copies of one genome look alike.

What was set to fit the real plants: speeds and losses, and the time between the
first two splits, so that A comes out as in the real regia. Nothing was set to
fit regia's B.

OUT  DR/out/DR45_votes.csv     who is next to regia's copies, per set
     DR/out/DR45_labels.csv    how many genes got the right label, per set
RUN  python3 DR/DR45_made_up_plants.py [cores] [loci] [sets per history]
     about 15 minutes on 120 cores
"""
import csv, itertools, os, shutil, subprocess, sys, tempfile, time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
import numpy as np

os.chdir(os.environ.get("SUBG_BASE", "."))
CORES, NL, SETS = (int(sys.argv[i]) if len(sys.argv) > i else d for i, d in ((1, 64), (2, 5900), (3, 4)))
HISTORIES, OVER, GC, SHIFT = ("flytrap", "sundew", "both", "overwritten", "star"), .12, .42, .25
REG = [f"chr{i}_dom" for i in (2, 3, 4, 5, 6, 7, 9, 10)]                       # ancestral chromosomes, named after Nepenthes
FULL = dict(regia="Drosera_regia", capensis="Drosera_capensis", binata="Drosera_binata", paradoxa="Drosera_paradoxa", scorpioides="Drosera_scorpioides", dionaea="Dionaea_muscipula", nepenthes="Nepenthes_gracilis")
CHROMS = dict(regia=(16, "chr%d"), capensis=(20, "chr%d_collapsed"), binata=(16, "chr%d_hap1"), paradoxa=(6, "chr%d_hap1"), scorpioides=(4, "chr%d_hap1"))
AGE = dict(root=84, AB=76, AAp=64, sides=60, regia=55, core=38, bps=28, ps=19, twin=4)       # Ma. regia: its A from Dionaea's, its A' from the core species'
COAL = lambda age: .05 if age > 45 else .19                                    # coalescent units per Ma: slow sorting at the base, fast inside the core
STEM = dict(A=.62, Ap=.36, B=.44)                                              # kept by the ancestor of the core species, then by each of them
KEEP = dict(nepenthes=dict(N=.9), dionaea=dict(A=.9, B=.75), regia=dict(A=.60, Ap=.45, B=.47), **{s: dict(A=.66*k, Ap=.63*k, B=.66*k) for s, k in (("binata", 1), ("paradoxa", 1), ("scorpioides", 1), ("capensis", .72))})
TIPS = [f"{s}|{l}{x}" for s in KEEP for l in KEEP[s] for x in (("1", "2") if s == "capensis" else ("",))]      # capensis doubled once more


def rate(name, age):
    """Synonymous substitutions per site and Ma of a branch (joined matrix of the real plants, 25 December 2026)."""
    if age > 60: return .0065
    return next((r for n, r in (("core", .0135), ("cap", .0088), ("bps", .0095), ("ps", .0095), ("binata", .0068), ("paradoxa", .0105), ("scorpioides", .0105), ("dionaea", .0048), ("regia", .0028)) if name.startswith(n)), .0042)


def history(kind, b_from):
    """The lineages: (name, age, children). Tips are species|subgenome."""
    r = AGE["sides"] - .01 if kind == "star" else AGE["regia"]
    core = lambda l: ("core" + l, AGE["core"], [("cap" + l, AGE["twin"], [f"capensis|{l}1", f"capensis|{l}2"]), ("bps" + l, AGE["bps"], [f"binata|{l}", ("ps" + l, AGE["ps"], [f"paradoxa|{l}", f"scorpioides|{l}"])])])
    A = ("AAp", AGE["AAp"], [("xAp", r, [core("Ap"), "regia|Ap"]), ("xA", AGE["sides"], [core("A"), ("yA", r, ["regia|A", "dionaea|A"])])])
    B = ("xB", AGE["sides"], [core("B"), ("yB", r, ["regia|B", "dionaea|B"])] if b_from == "flytrap" else ["dionaea|B", ("yB", r, [core("B"), "regia|B"])])
    return ("root", AGE["root"], ["nepenthes|N", ("AB", AGE["AB"], [A, B])])


# ---- codon model: transitions twice as fast, three kinds of sites (share, dN/dS). Time unit: one synonymous substitution per synonymous site
CODE = {a + b + c: x for (a, b, c), x in zip(itertools.product("TCAG", repeat=3), "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}
S = [c for c, a in CODE.items() if a != "*"]; NC = len(S); SITES = [(.55, .03), (.33, .25), (.12, .9)]


def model(gc):
    """Frequencies of the codons, and the matrices needed for change over any time, one per kind of site."""
    f = dict(T=.5*(1 - gc), A=.5*(1 - gc), C=gc*.45, G=gc*.55); p = np.array([f[c[0]]*f[c[1]]*f[c[2]] for c in S]); p /= p.sum(); q = np.zeros((NC, NC)); syn = np.zeros((NC, NC), bool)
    for i, j in itertools.permutations(range(NC), 2):
        d = [(a, b) for a, b in zip(S[i], S[j]) if a != b]
        if len(d) == 1: q[i, j] = p[j]*(2 if {*d[0]} in ({"T", "C"}, {"A", "G"}) else 1); syn[i, j] = CODE[S[i]] == CODE[S[j]]
    q *= 3/(p[:, None]*q).sum(); out = []
    for _, w in SITES:
        m = q*np.where(syn, 1, w); np.fill_diagonal(m, -m.sum(1)); r = np.sqrt(p); z = (r[:, None]*m)/r; l, v = np.linalg.eigh((z + z.T)/2); out.append((l, v/r[:, None], (v*r[:, None]).T))
    return p, out


MODELS = [model(GC), model(GC - SHIFT)]


def evolve(rng, edges, n, speed):
    """Sequences of n codons along a tree. Edges: parent, child, length, model; parents first."""
    site = rng.choice(3, n, p=[s for s, _ in SITES]); at = {"R": rng.choice(NC, n, p=MODELS[0][0])}
    for up, down, t, m in edges:
        x = np.empty(n, int)
        for k, (l, u, w) in enumerate(MODELS[m][1]):
            P = np.maximum((u*np.exp(l*t*speed)) @ w, 0); P /= P.sum(1, keepdims=True); i = np.where(site == k)[0]; x[i] = (rng.random(len(i))[:, None] > P.cumsum(1)[at[up][i]]).sum(1).clip(0, NC - 1)
        at[down] = x
    return {k: [S[c] for c in v] for k, v in at.items() if "|" in k}


def gene_tree(rng, tree, kept, pull, overwritten):
    """The tree of one gene inside the history of the lineages. Edges as evolve() wants them."""
    E, new = [], (f"n{i}" for i in itertools.count())
    def merge(lines, name, t, end, m):                                         # gene lineages (node, length so far, age) of one branch, from its lower to its upper end
        while len(lines) > 1:
            w = rng.exponential(2/(len(lines)*(len(lines) - 1)))
            while True:                                                        # go up until w coalescent units are used
                stop = min(end, 45 if t < 45 else np.inf); c = COAL(t)*(stop - t)
                if w <= c: t += w/COAL(t); break
                w -= c; t = stop
                if t >= end: return lines
            i, j = rng.choice(len(lines), 2, replace=False); n = next(new); E.extend((n, z[0], z[1] + rate(name, t)*(t - z[2]), m) for z in (lines[i], lines[j])); lines = [z for k, z in enumerate(lines) if k not in (i, j)] + [(n, 0.0, t)]
        return lines
    rise = lambda lines, name, end: [(n, d + rate(name, (u + end)/2)*(end - u), end) for n, d, u in lines]
    def walk(node, end, inside=0):
        if isinstance(node, str): return rise([(node, 0.0, 0.0)], node, end) if node in kept else []
        name, age, ch = node; core = int(pull and name.startswith("core")); m = core or inside; L = [z for c in ch for z in walk(c, age, m)]
        if end is None: return merge(L, name, age, np.inf, 0)
        L = rise(merge(L, name, age, end, m), name, end)
        if core and not inside: L = [(E.append((n := next(new), z[0], z[1], 1)), (n, 0.0, end))[1] for z in L]      # here the core species' own composition begins
        return L
    top = walk(tree, None)[0][0]
    if overwritten and {"dionaea|A", "dionaea|B"} <= kept:
        x = .0048*rng.uniform(30, 54); E = [e for e in E if e[1] != "dionaea|B"]; i = next(i for i, e in enumerate(E) if e[1] == "dionaea|A"); up, _, d, m = E[i]; x = min(x, .98*d); E[i] = (up, "over", d - x, m); E += [("over", "dionaea|A", x, m), ("over", "dionaea|B", x, m)]
    kids = defaultdict(list); out, todo = [], [(top, "R")]
    for up, down, d, m in E: kids[up].append((down, d*np.exp(rng.normal(0, .15)), m))
    while todo:                                                                # parents first
        n, as_ = todo.pop()
        for c, d, m in kids[n]: out.append((as_, c, d, m)); todo.append((c, c))
    return out


def layout(rng, nr):
    """Where each subgenome of each ancestral chromosome sits: cut into one to three pieces, dealt out to the chromosomes. A few pieces change from one subgenome to another."""
    out = {}
    for s, (n, _) in CHROMS.items():
        every = []
        for r in range(8):
            cur = {}
            for l in KEEP[s]:
                for x in ("1", "2") if s == "capensis" else ("",):
                    e = [0, *sorted(rng.choice(np.arange(int(.15*nr), int(.85*nr)), rng.choice(3, p=[.45, .4, .15]), replace=False)), nr]; cur[l + x] = [[(r, l + x, a, b)] for a, b in zip(e, e[1:])]
            if rng.random() < .05:
                a, b = rng.choice(list(cur), 2, replace=False); p, q = cur[a][0][0], cur[b][0][0]; lo, hi = max(p[2], q[2]), min(p[3], q[3])
                if hi - lo > .4*nr: m = int(rng.uniform(lo + .15*nr, hi - .15*nr)); cur[a][0], cur[b][0] = [(r, p[1], p[2], m), (r, q[1], m, q[3])], [(r, q[1], q[2], m), (r, p[1], m, p[3])]
            every += [p for v in cur.values() for p in v]
        deal = defaultdict(list)
        for i, k in enumerate(rng.permutation(len(every))): deal[i % n + 1].append(every[k])
        out[s] = deal
    return out


def make(W, seed, kind, pull):
    """One set of genomes in folder W, in the files that the real pipeline reads. Returns the truth: (genome, gene) -> locus, ancestral chromosome, subgenome."""
    rng = np.random.default_rng(seed); nr = NL//8; trees = {b: history(kind, b) for b in ("flytrap", "sundew")}; G, genes = {}, defaultdict(list)
    for d in ("DR/codon", "DR/out", "DR/tree", "DR/fig"): os.makedirs(f"{W}/{d}", exist_ok=True)
    os.makedirs(f"{W}/../genespace/results", exist_ok=True)
    for r, k in itertools.product(range(8), range(nr)):
        stem = {l for l in STEM if rng.random() < STEM[l]}; kept = {t for t in TIPS if (t.split("|")[0] in ("nepenthes", "dionaea", "regia") or t.split("|")[1].rstrip("12") in stem) and rng.random() < KEEP[t.split("|")[0]][t.split("|")[1].rstrip("12")]}
        if len(kept) < 3: continue
        b = "sundew" if kind == "sundew" or kind == "both" and rng.random() < .5 else "flytrap"; n = int(np.clip(rng.lognormal(np.log(330), .5), 115, 1100))
        for t, q in evolve(rng, gene_tree(rng, trees[b], kept, pull, kind == "overwritten" and rng.random() < OVER), n, np.exp(rng.normal(0, .25))).items():
            if rng.random() < .15: u = int(n*rng.uniform(.25, .7)); q = q[:u] + ["---"]*(n - u) if rng.random() < .5 else ["---"]*u + q[u:]      # an incomplete gene
            G[r, k, t] = "".join(q)
    bed, meta, truth, num = [], [], {}, itertools.count(1)
    def add(s, chrom, pos, r, k, t):
        g = f"{REG[r]}-g{r*nr + k}.t1" if s == "nepenthes" else f"g{next(num)}_rnasupp.t1"; loc = f"{REG[r]}-g{r*nr + k}.t1" if (r, k, "nepenthes|N") in G else f"og{r*nr + k}"; i = len(bed)
        bed.append([chrom, int(pos*1e6), int(pos*1e6) + 2000, g, f"0_{i}", 300, i, FULL[s], f"a{i}", "TRUE", "OG", "HOG", "FALSE", r*nr + k]); meta.append([loc, f"{FULL[s]}@{g}", g, FULL[s], chrom, "N", "TRUE"]); genes[loc].append((f"{FULL[s]}@{g}", G[r, k, t])); truth[FULL[s], g] = (loc, REG[r], t.split("|")[1].rstrip("12"))
    for r, k in itertools.product(range(8), range(nr)):
        for t, c in (("nepenthes|N", REG[r]), ("dionaea|A", f"chr{r+1}_sg1_s{r+1}"), ("dionaea|B", f"chr{r+1}_sg2_s{r+9}")):
            if (r, k, t) in G: add(t.split("|")[0], c, .1*(k + 1), r, k, t)
    for s, deal in layout(rng, nr).items():
        for c, pieces in deal.items():
            pos = .2
            for p in pieces:
                back = rng.random() < .5
                for r, l, a, b in p[::-1] if back else p:
                    for k in range(b - 1, a - 1, -1) if back else range(a, b):
                        if (r, k, f"{s}|{l}") in G: add(s, CHROMS[s][1] % c, pos, r, k, f"{s}|{l}"); pos += rng.uniform(.03, .3)
                pos += 1
    def write(p, head, rows, d):
        with open(f"{W}/{p}", "w", newline="") as fh: w = csv.writer(fh, delimiter=d, lineterminator="\n"); w.writerow(head.split()); w.writerows(rows)
    write("DR/locus_meta.tsv", "locus tip gene genome chr set has_nep", meta, "\t"); write("../genespace/results/combBed.txt", "chr start end id ofID pepLen ord genome arrayID isArrayRep globOG globHOG noAnchor og", bed, "\t")
    write("fractionation_by_chrpair.csv", "exp_pair chrA chrB x1 x2 x3 x4 x5 x6 retained_more", [[i+1, f"chr{i+1}_sg1_s{i+1}", f"chr{i+1}_sg2_s{i+9}", *[0]*6, f"chr{i+1}_sg1_s{i+1}"] for i in range(8)], ",")
    for l, q in genes.items():
        if len(q) > 2:
            with open(f"{W}/DR/codon/{l}.fna", "w") as fh: fh.writelines(f">{n}\n{z}\n" for n, z in q)
    return truth


def one(job):
    """Make one set, run the real scripts on it, compare."""
    name, kind, pull, seed, cores = job; top = tempfile.mkdtemp(prefix=f"dr45_{name}_", dir="/dev/shm" if os.path.isdir("/dev/shm") else None); W = f"{top}/subgenome_prototype"; log = ""
    try:
        truth = make(W, seed, kind, pull); env = {**os.environ, "SUBG_BASE": W, "IQ_EXTRA": "--fast", "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
        for f in os.listdir("DR"):
            if f.endswith((".py", ".R")): os.symlink(os.path.abspath(f"DR/{f}"), f"{W}/DR/{f}")
        for cmd in ("python3 DR/DR02a_small_trees.py %d", "Rscript DR/DR02_label.R", "python3 DR/DR34_gene_trees.py %d", "Rscript DR/DR35_two_A.R", "Rscript DR/DR44_regia_figures.R votes"):
            r = subprocess.run((cmd % cores if "%" in cmd else cmd).split(), cwd=W, env=env, capture_output=True, text=True); log = r.stdout[-1500:] + r.stderr[-1500:]
            if r.returncode: return name, kind, pull, None, f"{cmd.split()[1]} stopped:\n{log}"
        rd = lambda f: csv.DictReader(open(f"{W}/DR/out/{f}")); V = Counter((r["part"], x, r["vote"]) for r in rd("DR44_votes.csv") for x in ("all", "apart") if x == "all" or r["apart"] == "TRUE")
        lab = [(r["label"], truth[r["genome"], r["gene"]][2][0]) for r in rd("DR02_propagated_blocks.csv") if (r["genome"], r["gene"]) in truth and r["genome"].startswith("Drosera")]; n = sum(g.startswith("Drosera") for g, _ in truth)
        sort = Counter((r["genome"], truth[r["genome"], r["gene"]][1], r["lineage"] == truth[r["genome"], r["gene"]][2]) for r in rd("DR35_copies.csv") if r["lineage"] in ("A", "Ap") and truth[r["genome"], r["gene"]][2] != "B")
        side = Counter(); [side.update({(c, ok): k}) for (g, c, ok), k in sort.items()]; right = sum(max(side[c, True], side[c, False]) for c in REG)      # which of the two is called A is free on every ancestral chromosome
        return name, kind, pull, dict(votes=V, genes=n, labelled=len(lab), label_right=sum(a == b for a, b in lab), sorted=sum(side.values()), sorted_right=right), ""
    except Exception as e:
        return name, kind, pull, None, f"{type(e).__name__}: {e}\n{log}"
    finally:
        shutil.rmtree(top, ignore_errors=True)


def main():
    t0 = time.time(); J = [(f"{h}_{i+1}", h, i % 2, 1000*(j + 1) + i) for j, h in enumerate(HISTORIES) for i in range(SETS)]; together = max(1, min(len(J), CORES//6)); print(f"  {len(J)} sets of made-up genomes, {NL} loci each, {together} at a time, {CORES} cores", flush=True)
    with ProcessPoolExecutor(together) as ex: R = list(ex.map(one, [(*j, max(1, CORES//together)) for j in J]))
    bad = [r for r in R if r[3] is None]
    for r in bad[:2]: print(f"  *** {r[0]}: {r[4]}")
    good = [r for r in R if r[3]]
    if not good: sys.exit(1)
    with open("DR/out/DR45_votes.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow("set history pull part trees dionaea core neither".split()); w.writerows([n, h, p, part, x, *(d["votes"][part, x, k] for k in "123")] for n, h, p, d, _ in good for part in ("A", "Ap", "B") for x in ("all", "apart"))
    with open("DR/out/DR45_labels.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow("set history pull genes labelled label_right A_copies_sorted sorted_right".split()); w.writerows([n, h, p, *(d[k] for k in ("genes", "labelled", "label_right", "sorted", "sorted_right"))] for n, h, p, d, _ in good)
    pc = lambda a, b: 100*a/b if b else float("nan"); f = lambda k: [pc(d[k[0]], d[k[1]]) for *_, d, _ in good]
    for t, k in (("genes with a label", ("labelled", "genes")), ("of those, the right one", ("label_right", "labelled")), ("A copies sorted into A and A', right", ("sorted_right", "sorted"))): v = f(k); print(f"  {t:40s} {min(v):.1f} to {max(v):.1f}%, mean {sum(v)/len(v):.1f}%")
    print("\n  who is next to regia's copies, % (Dionaea / core species / neither), sets of one history together\n\n  " + f"{'history of B':14s}{'sets':>5s}" + "".join(f"{t:>26s}" for t in ("A, all", "A', all", "B, all", "B, A and B apart")))
    for h in HISTORIES:
        q = [d["votes"] for _, k, _, d, _ in good if k == h]
        if q: print(f"  {h:14s}{len(q):5d}" + "".join(f"{' / '.join(f'{pc(z, sum(c)):.0f}' for z in c) + f'  ({sum(c):,})':>26s}" for c in ([sum(v[p, x, k] for v in q) for k in "123"] for p, x in (("A", "all"), ("Ap", "all"), ("B", "all"), ("B", "apart")))))
    print(f"\n  {len(good)} of {len(J)} sets, {(time.time() - t0)/60:.0f} min. Wrote DR/out/DR45_votes.csv, DR45_labels.csv")
    if len(bad) > len(J)/4: sys.exit(1)


if __name__ == "__main__":
    main()
