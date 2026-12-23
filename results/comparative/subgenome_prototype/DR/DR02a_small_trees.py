#!/usr/bin/env python3
"""
DR02a -- where does each Drosera gene sit between Dionaea's A and B copy?

For every Drosera gene at a locus where Dionaea kept both copies: a small ML
tree (IQ-TREE, GTR+G) of the gene, Dio_A, Dio_B and, where there is one, the
Nepenthes gene, on the codons the gene shares with both Dionaea copies (at
least 100). On that tree

    Delta = [ d(gene, Dio_A) - d(gene, Dio_B) ] / d(Dio_A, Dio_B)

is the point where the gene's branch leaves the path between Dionaea's copies:
-1 at Dio_A, 0 half-way, +1 at Dio_B. It cannot fall outside.

Nepenthes gets a Delta of its own in the same way. It left before A and B
split, so it should sit near 0. That is the check on zero (DR02_label.R).

Left out: loci where Dionaea's two copies are nearly the same gene (dS < 0.20,
yn00 on the pair). One copy has overwritten the other there, and the path is
too short to read a position on.

IN   DR/locus_meta.tsv, DR/codon/, fractionation_by_chrpair.csv (A = the
     chromosome of each Dionaea pair that kept more genes)
OUT  DR/out/DR02a_small_trees.csv
RUN  python3 DR/DR02a_small_trees.py [cores]
"""
import csv, os, re, shutil, subprocess, sys, tempfile, time
from collections import defaultdict
from multiprocessing import Pool

os.chdir(os.environ.get("SUBG_BASE", "."))
IQ = os.environ.get("IQTREE", "/opt/share/software/bin/iqtree2")
YN = "/usr/bin/yn00"
CORES = int(sys.argv[1]) if len(sys.argv) > 1 else 64
MINCOD, DCONV, DSMAX = 100, 0.20, 5
NEP, DIO = "Nepenthes_gracilis", "Dionaea_muscipula"
TMP = "/dev/shm" if os.path.isdir("/dev/shm") else None
COLS = ["locus", "genome", "tip", "gene", "chr", "codons", "dRA", "dRB", "dAB", "delta", "dS_AB"]


def read_fa(p):
    d, n = {}, None
    for l in open(p):
        l = l.strip()
        if l.startswith(">"):
            n = l[1:].split()[0]; d[n] = []
        elif n:
            d[n].append(l.upper())
    return {k: "".join(v) for k, v in d.items()}


def patristic(nw, want):
    """Path lengths between the wanted tips of a newick tree."""
    par, ln, tip, stack, nid, cur = {}, {}, {}, [], 0, None
    for t in re.findall(r"[(),;]|:[^(),;:]+|[^(),;:]+", nw.strip()):
        if t == "(":
            nid += 1; par[nid] = stack[-1] if stack else 0; stack.append(nid); cur = None
        elif t == ",": cur = None
        elif t == ")": cur = stack.pop()
        elif t == ";": break
        elif t[0] == ":": ln[cur] = float(t[1:])
        elif cur is None:
            nid += 1; cur = nid; par[cur] = stack[-1]; tip[t.strip("'")] = cur
    def up(x):
        o, d = {}, 0.0
        while x: o[x] = d; d += ln.get(x, 0.0); x = par[x]
        o[0] = d
        return o
    U = {w: up(tip[w]) for w in want}
    return {(a, b): min(U[a][x] + U[b][x] for x in U[a] if x in U[b])
            for a in U for b in U if a != b}


def ds_pair(a, b, wd):
    """dS of two aligned sequences (yn00)."""
    with open(f"{wd}/in.phy", "w") as fh: fh.write(f"  2  {len(a)}\ns0001\n{a}\ns0002\n{b}\n")
    with open(f"{wd}/yn00.ctl", "w") as fh:
        fh.write("seqfile = in.phy\noutfile = out.txt\nverbose = 0\nicode = 0\nweighting = 0\ncommonf3x4 = 0\n")
    try:
        subprocess.run([YN], cwd=wd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=120)
        on = False
        for l in open(f"{wd}/out.txt"):
            f = l.split()
            if l.startswith("seq. seq."): on = True
            elif on and len(f) >= 11: return float(f[10])
    except Exception:
        pass
    return None


def small_tree(seqs, wd):
    for f in os.listdir(wd):
        if f.startswith("t."): os.remove(f"{wd}/{f}")
    with open(f"{wd}/t.fa", "w") as fh:
        for n, s in seqs.items(): fh.write(f">{n}\n{s}\n")
    try:
        subprocess.run([IQ, "-s", f"{wd}/t.fa", "-m", "GTR+G", "-T", "1", "-redo", "--quiet", "--prefix", f"{wd}/t"],
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=600)
        return patristic(open(f"{wd}/t.treefile").read(), list(seqs))
    except Exception:
        return None


def one_locus(job):
    """All genes of one locus. Returns what happened to the locus, its rows, and how many genes had too few codons."""
    locus, DA, DB, genes = job
    p = f"DR/codon/{locus}.fna"
    S = read_fa(p) if os.path.exists(p) else {}
    if DA not in S or DB not in S: return "no alignment", [], 0
    wd = tempfile.mkdtemp(prefix="dr02a_", dir=TMP)
    try:
        L = len(S[DA]) // 3
        good = lambda c: set(c) <= set("ACGT") and c not in ("TAA", "TAG", "TGA")
        ok = {n: {i for i in range(L) if good(s[3*i:3*i+3])} for n, s in S.items()}
        cut = lambda n, idx: "".join(S[n][3*i:3*i+3] for i in idx)
        both = sorted(ok[DA] & ok[DB])
        if len(both) < MINCOD: return "Dionaea's copies share under 100 codons", [], 0
        ds = ds_pair(cut(DA, both), cut(DB, both), wd)
        if ds is None or not 0 <= ds < DSMAX: return "no dS between Dionaea's copies", [], 0
        if ds < DCONV: return "Dionaea's copies nearly the same", [], 0
        nep = next((g[0] for g in genes if g[1] == NEP and g[0] in S), None)
        rows, few = [], 0
        for tip, genome, gene, chrom in genes:
            if tip not in S: continue
            own = [i for i in both if i in ok[tip]]
            if len(own) < MINCOD: few += genome != NEP; continue
            q = dict(g=cut(tip, own), A=cut(DA, own), B=cut(DB, own))
            if nep and tip != nep: q["N"] = cut(nep, own)
            d = small_tree(q, wd)
            if not d or d["A", "B"] <= 0: few += genome != NEP; continue
            a, b, ab = d["g", "A"], d["g", "B"], d["A", "B"]
            rows.append([locus, genome, tip, gene, chrom, len(own)] + [f"{x:.5f}" for x in (a, b, ab, (a - b) / ab, ds)])
        return "used", rows, few
    finally:
        shutil.rmtree(wd, ignore_errors=True)


def main():
    for p in (IQ, YN):
        if not os.access(p, os.X_OK): sys.exit(f"  *** not found: {p} ***")
    side = {}
    for r in csv.DictReader(open("fractionation_by_chrpair.csv")):
        a = r["retained_more"]; b = r["chrB"] if a == r["chrA"] else r["chrA"]
        side[a], side[b] = "A", "B"
    seen, dio, genes = set(), defaultdict(lambda: {"A": [], "B": []}), defaultdict(list)
    for r in csv.DictReader(open("DR/locus_meta.tsv"), delimiter="\t"):
        if r["tip"] in seen: continue                                  # a gene counts at one locus only
        seen.add(r["tip"])
        if r["genome"] != DIO: genes[r["locus"]].append((r["tip"], r["genome"], r["gene"], r["chr"]))
        elif r["chr"] in side: dio[r["locus"]][side[r["chr"]]].append(r["tip"])
    ax = {l: (d["A"][0], d["B"][0]) for l, d in dio.items() if len(d["A"]) == 1 and len(d["B"]) == 1 and l in genes}
    jobs = sorted(((l, a, b, genes[l]) for l, (a, b) in ax.items()), key=lambda j: -len(j[3]))
    print(f"  {len(jobs)} loci where Dionaea kept one A and one B copy, {sum(g[1] != NEP for j in jobs for g in j[3])} Drosera genes on them | {CORES} cores", flush=True)
    t0, what, few, n, nd = time.time(), defaultdict(int), 0, 0, 0
    with open("DR/out/DR02a_small_trees.csv.tmp", "w", newline="") as fh, Pool(CORES) as pool:
        w = csv.writer(fh); w.writerow(COLS)
        for i, (state, rows, f) in enumerate(pool.imap_unordered(one_locus, jobs), 1):
            what[state] += 1; few += f; n += len(rows); nd += sum(r[1] != NEP for r in rows); w.writerows(rows)
            if i % max(1, len(jobs) // 4) == 0: print(f"  {i} of {len(jobs)} loci, {time.time() - t0:.0f} s", flush=True)
    os.replace("DR/out/DR02a_small_trees.csv.tmp", "DR/out/DR02a_small_trees.csv")
    print("  loci: " + ", ".join(f"{k} {v}" for k, v in sorted(what.items(), key=lambda x: -x[1])))
    print(f"  trees: {nd} Drosera genes and {n - nd} Nepenthes genes; {few} Drosera genes share under {MINCOD} codons with Dionaea")


if __name__ == "__main__":
    main()
