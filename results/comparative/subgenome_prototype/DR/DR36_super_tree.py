#!/usr/bin/env python3
"""
DR36 -- the species tree, and the super tree with every subgenome as a tip of its own

1 SPECIES TREE   13 units: A and B of each Drosera and of Dionaea, and
                 Nepenthes. ASTRAL-Pro on the gene trees of DR34 with every copy
                 in them; a species' two A copies stay together in one unit
2 SUPER TREE     18 units: A, A' (written Ap) and B of each Drosera (DR35),
                 A and B of Dionaea, Nepenthes. The same method
3 EIGHT TIMES    the super tree again for each ancestral chromosome alone. They
                 share no gene, so what all eight say does not hang on the choice
                 of names (which copy is called A' is free on each of them)
4 ONE MATRIX     one copy per unit and locus, joined end to end, for the branch
                 lengths and the dating (DR37). ML tree of it, to compare. Loci
                 with an older duplicate (DR56) are left out: there two copies
                 parted long before A and B did, and that stretches the branches

q1  = share of the gene trees' quartets that agree with a branch. 1/3 = no
      signal. q2, q3 = the two other ways to join the four sides
Which copies are A and which are B was read from the distance to Dionaea (DR02),
and which A copies of the core species belong together from those same species
(DR35). So that A and B, and core A and core A', come out as groups proves
nothing here. Nor does it that core A and regia's A sit together, and not core A
and regia's A': the name A follows regia and Dionaea. That they pair up at all
is tested in DR35 (half of the loci decide, the other half votes) and DR39. New
is where the groups attach, and the order of the species in them.

IN   DR/tree/all_copies.tsv, DR/out/DR35_copies.csv, DR/codon/*.fna,
     DR/out/DR56_older_duplicates.csv
OUT  DR/tree/species.nwk, DR/tree/super.nwk, DR/tree/super_<chromosome>.nwk
     DR/out/DR36_support.csv, DR36_draw.csv
     DR/tree/super_12.phy, super_3.phy    codon positions 1+2 and 3
     DR/tree/super_lengths.nwk, super_ml.nwk
RUN  python3 DR/DR36_super_tree.py [cores]
"""
import csv, os, re, shutil, subprocess, sys
from collections import Counter, defaultdict

os.chdir(os.environ.get("SUBG_BASE", "."))
sys.path.insert(0, "DR")
from tree_functions import drawing, newick, nodes, order, parse, prune, read_fa, reroot, table, tips, usable

IQ = os.environ.get("IQTREE", "/opt/share/software/bin/iqtree2")
AP = next((x for x in (shutil.which("astral-pro"), shutil.which("astral-pro3")) if x), None)
CORES = int(sys.argv[1]) if len(sys.argv) > 1 else 64
LEAST, MAXBP = 9, int(os.environ.get("MAXBP", 2_000_000))         # units a locus needs to enter the matrix, and the length to stop at
T = "DR/tree"


def note(n):
    """q1, q2, q3 and the lengths that ASTRAL-Pro writes at a node. Where no gene tree says anything about a branch, it writes nan: left out."""
    d = {}
    for k, v in re.findall(r"(\w+)=([^;,\]\s]+)", n[0] or ""):
        try: x = float(v)
        except ValueError: continue
        if x == x: d[k] = x
    return d


def astral(name, trees, unit):
    """Species tree from multi-copy gene trees, rooted at Nepenthes."""
    with open(f"{T}/{name}.genes", "w") as fh: fh.writelines(t + "\n" for t in trees)
    with open(f"{T}/{name}.map", "w") as fh: fh.writelines(f"{a} {u}\n" for a, u in sorted(unit.items()))
    r = subprocess.run([AP, "-t", str(CORES), "-u", "2", "-a", f"{T}/{name}.map", "-o", f"{T}/{name}.astral", "-i", f"{T}/{name}.genes"], capture_output=True, text=True)
    if not os.path.exists(f"{T}/{name}.astral") or not os.path.getsize(f"{T}/{name}.astral"): sys.exit(f"  *** ASTRAL-Pro gave no tree for {name} ***\n{r.stderr[-1500:]}")
    t = parse(open(f"{T}/{name}.astral").read())
    want = set(unit.values())
    if set(tips(t)) != want: sys.exit(f"  *** {name}: tips are {sorted(tips(t))[:20]}, expected {sorted(want)} ***")
    return order(reroot(t, "Nepenthes"))


def show(t): return drawing(t, lambda n: (lambda d: f"q1 {d['q1']:.2f}" if "q1" in d else "")(note(n)))


def main():
    if not AP: sys.exit("  *** astral-pro is not on the PATH ***")
    C = list(csv.DictReader(open("DR/out/DR35_copies.csv")))
    key = lambda tip: tip.replace("@", "_")
    unit = {key(r["tip"]): r["unit"] for r in C if r["unit"] not in ("", "NA")}
    sub = {key(r["tip"]): r["sub"] for r in C if r["sub"] not in ("", "NA")}
    home = {r["locus"]: r["home"] for r in C}
    G = [r for r in csv.DictReader(open(f"{T}/all_copies.tsv"), delimiter="\t")]
    parsed = [(r["locus"], parse(r["tree"])) for r in G]
    def cut(m, chrom=None):
        """The gene trees with the mapped copies only; at least four units, otherwise a tree says nothing."""
        out, used = [], {}
        for l, t in parsed:
            if chrom and home.get(l) != chrom: continue
            k = {x for x in tips(t) if x in m}
            if len({m[x] for x in k}) < 4: continue
            out.append(newick(prune(t, k)).rstrip(";") + ";"); used.update({x: m[x] for x in k})
        return out, used
    rows = []
    def keep(name, t, n):
        for x in nodes(t):
            d = note(x)
            if x[2] and "q1" in d: rows.append([name, n, "+".join(sorted(tips(x))), len(tips(x))] + [d.get(k, "") for k in ("q1", "q2", "q3", "pp1", "CULength", "SULength")])
        with open(f"{T}/{name}.nwk", "w") as fh: fh.write(newick(t) + ";\n")

    print("1. SPECIES TREE, A and B as units")
    g, u = cut(unit); t0 = astral("species", g, u); keep("species", t0, len(g)); print(f"  {len(g)} gene trees with {len(u)} copies\n\n{show(t0)}\n", flush=True)
    print("2. SUPER TREE, A, A' (Ap) and B as units")
    g, u = cut(sub); S = astral("super", g, u); keep("super", S, len(g)); print(f"  {len(g)} gene trees with {len(u)} copies\n\n{show(S)}\n", flush=True)
    print("3. THE SUPER TREE ON EACH ANCESTRAL CHROMOSOME ALONE")
    split = lambda t: {frozenset(tips(x)) for x in nodes(t) if 1 < len(tips(x)) < len(tips(t)) - 1}
    main_, seen, of = split(S), Counter(), Counter(); chroms = sorted({h for h in home.values() if h not in ("", "NA")}, key=lambda c: int(re.sub(r"\D", "", c) or 0))
    for c in chroms:
        g, u = cut(sub, c)
        here = set(u.values()); gone = sorted(set(sub.values()) - here)
        if len(g) < 20 or "Nepenthes" not in here: print(f"  {c}: only {len(g)} gene trees, left out"); continue
        t = astral(f"super_{c}", g, u); keep(f"super_{c}", t, len(g)); has = split(t)
        ask = {s: s & here for s in main_ if len(s & here) > 1 and len(here - s) > 1}       # a group is judged by those of its units that this chromosome has
        for s, r in ask.items(): of[s] += 1; seen[s] += r in has
        print(f"  {c}: {len(g)} gene trees, {sum(r in has for r in ask.values())} of {len(ask)} groups of the super tree" + (f" (no {', '.join(gone)} here)" if gone else ""))
    print("\n  how many of these trees have each group of the super tree:")
    for s in sorted(main_, key=lambda s: (-len(s), sorted(s))): print(f"    {seen[s]} of {of[s]}  {' '.join(sorted(s))}")
    core = ("binata", "capensis", "paradoxa", "scorpioides")
    G_ = {f"core {l}": frozenset(f"{s}_{l}" for s in core) for l in ("A", "Ap", "B")} | {s.replace("_", " "): frozenset([s]) for s in ("regia_A", "regia_Ap", "regia_B", "Dionaea_A", "Dionaea_B")}
    def plain(s):                                                              # a set of tips in few words
        out = []
        for n, g in G_.items():
            if g <= s: out.append(n); s = s - g
        return " + ".join(out + sorted(s)).replace("Ap", "A'")
    print("\n  the nearest relatives of each subgenome (q1 of the branch that holds the two together, and on how many of the chromosomes):")
    for n, g in G_.items():
        up = next((x for x in nodes(S) if x[2] and any(frozenset(tips(c)) == g for c in x[2])), None)
        n = n.replace("Ap", "A'")
        if up is None: print(f"    {n:10s} is not one group"); continue
        rest = frozenset(tips(up)) - g; d = note(up); s = frozenset(tips(up))
        print(f"    {n:10s} {plain(rest):45s}" + (f" q1 {d['q1']:.2f}" if "q1" in d else "") + (f", {seen[s]} of {of[s]}" if s in main_ else ""))
    with open("DR/out/DR36_support.csv", "w", newline="") as fh: w = csv.writer(fh); w.writerow("tree gene_trees group size q1 q2 q3 pp1 coalescent_units substitutions".split()); w.writerows(rows)

    print("\n4. ONE MATRIX", flush=True)
    by = defaultdict(list)
    for r in C:
        if r["sub"] not in ("", "NA"): by[r["locus"]].append((r["tip"], r["sub"]))
    U = tips(S); L = []; F = "DR/out/DR56_older_duplicates.csv"; old = {r["locus"] for r in csv.DictReader(open(F)) if r["older"] == "TRUE"} if os.path.exists(F) else set(); gone = 0
    for l, q in by.items():
        if l in old: gone += len({s for _, s in q}) >= LEAST and "Nepenthes" in {s for _, s in q}; continue
        if len({s for _, s in q}) < LEAST or "Nepenthes" not in {s for _, s in q} or not os.path.exists(f"DR/codon/{l}.fna"): continue
        A = usable(read_fa(f"DR/codon/{l}.fna")); best = {}
        for tip, s in q:                                                       # the fullest copy of a unit (capensis has twins)
            if tip in A: n = sum(c is not None for c in A[tip]); best[s] = max(best.get(s, (0, "")), (n, tip))
        if len(best) >= LEAST and "Nepenthes" in best: L.append((-len(best), l, {s: A[t] for s, (_, t) in best.items()}))
    L.sort(key=lambda x: (x[0], x[1])); use, bp = [], 0
    for x in L:                                                                # the fullest loci first
        if bp >= MAXBP: break
        use.append(x); bp += 3*len(next(iter(x[2].values())))
    P12, P3 = {s: [] for s in U}, {s: [] for s in U}
    for _, l, d in use:
        n = len(next(iter(d.values())))
        for s in U:
            c = d.get(s) or [None]*n; P12[s].append("".join(x[:2] if x else "--" for x in c)); P3[s].append("".join(x[2] if x else "-" for x in c))
    P12, P3 = {s: "".join(v) for s, v in P12.items()}, {s: "".join(v) for s, v in P3.items()}
    for n, P in (("super_12", P12), ("super_3", P3)):
        with open(f"{T}/{n}.phy", "w") as fh: fh.write(f" {len(U)} {len(P[U[0]])}\n" + "".join(f"{s}  {P[s]}\n" for s in U))
    print(f"  left out: {gone} loci with an older duplicate (DR56)")
    print(f"  {len(use)} loci with at least {-use[-1][0]} of the {len(U)} units, {bp:,} bp. Filled: " + ", ".join(f"{s} {100*(1 - P3[s].count('-')/len(P3[s])):.0f}%" for s in U))
    with open(f"{T}/super.part", "w") as fh: fh.write(f"#nexus\nbegin sets;\n charset p12 = {T}/super_12.phy: *;\n charset p3 = {T}/super_3.phy: *;\n charpartition m = GTR+F+G: p12, GTR+F+G: p3;\nend;\n")
    top = newick(S, length=False) + ";"
    open(f"{T}/super_top.nwk", "w").write(top + "\n")
    th = str(min(CORES, 32, len(os.sched_getaffinity(0))))                    # IQ-TREE refuses more threads than there are cores
    for pre, extra in (("super_fixed", ["-te", f"{T}/super_top.nwk"]), ("super_free", ["--fast"])):
        subprocess.run([IQ, "-p", f"{T}/super.part", "-T", th, "--seed", "1", "-redo", "--quiet", "--prefix", f"{T}/{pre}"] + extra, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        if not os.path.exists(f"{T}/{pre}.treefile"): sys.exit(f"  *** IQ-TREE gave no tree ({pre}), see {T}/{pre}.log ***")
    F = order(reroot(parse(open(f"{T}/super_free.treefile").read()), "Nepenthes")); X = order(reroot(parse(open(f"{T}/super_fixed.treefile").read()), "Nepenthes"))
    open(f"{T}/super_ml.nwk", "w").write(newick(F) + ";\n"); open(f"{T}/super_lengths.nwk", "w").write(newick(X) + ";\n")
    rows_ = table(X); assert [sorted(tips(r[5])) for r in rows_] == [sorted(tips(r[5])) for r in table(S)]
    with open("DR/out/DR36_draw.csv", "w", newline="") as fh:                  # for the figures (DR38). Lengths of the super tree: substitutions per site, from the matrix
        w = csv.writer(fh); w.writerow("tree node parent name length y q1 chromosomes of".split())
        for nm, q, ln in (("species", table(t0), None), ("super", table(S), [r[3] for r in rows_])):
            for i, (k, up, n, _, y, x) in enumerate(q): v = note(x); w.writerow([nm, k, up, n, ln[i] if ln else "", y, v.get("q1", "") if x[2] else "", *((seen[frozenset(tips(x))], of[frozenset(tips(x))]) if nm == "super" and frozenset(tips(x)) in main_ else ("", ""))])
    print("  branch lengths, substitutions per site: " + newick(X) + ";")
    d = split(F) ^ main_
    print("  the ML tree of the matrix has the same groups as the super tree" if not d else "  the ML tree of the matrix differs from the super tree:\n" + "\n".join(f"    only in the {'ML' if s in split(F) else 'super'} tree: {' '.join(sorted(s))}" for s in sorted(d, key=lambda s: (len(s), sorted(s)))))


if __name__ == "__main__":
    main()
