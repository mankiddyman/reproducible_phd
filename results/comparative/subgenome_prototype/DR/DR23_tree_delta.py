#!/usr/bin/env python3
"""
DR23 -- Delta from a tree instead of from pairwise dS, on the same genes

Delta says where a Drosera gene's lineage leaves the path between Dionaea's two
copies: -1 at Dio_A, 0 half-way, +1 at Dio_B. Five ways to find that point:

  now      yn00 dS (Yang & Nielsen 2000, PAML), pair by pair, as DR02 uses it.
           PAML's yn00 drops every codon in which ANY copy at the locus has a
           gap, for all pairs (cleandata = 1 in yn00.c).
  yn_own   the same yn00, run on this gene + Dio_A + Dio_B only
  tree     ML tree (IQ-TREE, GTR+G) of this gene + Dio_A + Dio_B, plus
           Nepenthes where the locus has it. Same codons as yn_own.
  tree3    the same tree from third codon positions only
  alltree  the existing ML tree of every copy at the locus (DR/tree/pro)

Nepenthes goes through the same five as if it were a Drosera gene: its lineage
left before A and B split, so its true Delta is 0.

IN   DR/out/DR02_gene_delta.csv, DR/out/pairwise_ks.csv, DR/locus_meta.tsv,
     fractionation_by_chrpair.csv, DR/codon/, DR/tree/pro/genetrees/
OUT  DR/out/DR23_tree_delta.csv
RUN  python3 DR/DR23_tree_delta.py [cores]
"""
import csv, os, re, shutil, subprocess, sys, tempfile, time
from collections import defaultdict
from multiprocessing import Pool

os.chdir(os.environ.get("SUBG_BASE", "."))
IQ = os.environ.get("IQTREE", "/opt/share/software/bin/iqtree2")
YN = "/usr/bin/yn00"
CORES = int(sys.argv[1]) if len(sys.argv) > 1 else 64
MINCOD = 100
TMP = "/dev/shm" if os.path.isdir("/dev/shm") else None
COLS = ["locus", "genome", "tip", "chr", "mid", "region", "codons_aln", "codons_now",
        "codons_own", "now", "yn_own", "tree", "tree3", "alltree",
        "nep_tree", "nep_tree3", "nep_alltree"]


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
    U = {w: up(tip[w]) for w in want if w in tip}
    return {(a, b): min(U[a][x] + U[b][x] for x in U[a] if x in U[b])
            for a in U for b in U if a != b}


def yn00(seqs, wd):
    names = list(seqs)
    with open(f"{wd}/in.phy", "w") as fh:
        fh.write(f"  {len(names)}  {len(seqs[names[0]])}\n")
        for i, n in enumerate(names): fh.write(f"s{i+1:04d}\n{seqs[n]}\n")
    with open(f"{wd}/yn00.ctl", "w") as fh:
        fh.write("seqfile = in.phy\noutfile = out.txt\nverbose = 0\n"
                 "icode = 0\nweighting = 0\ncommonf3x4 = 0\n")
    out, on = {}, False
    try:
        subprocess.run([YN], cwd=wd, stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL, timeout=300)
        for l in open(f"{wd}/out.txt"):
            if l.startswith("seq. seq."): on = True; continue
            if on:
                f = l.split()
                if len(f) < 11:
                    if out and not l.strip(): break
                    continue
                a, b = names[int(f[0]) - 1], names[int(f[1]) - 1]
                out[a, b] = out[b, a] = float(f[10])
    except Exception:
        return {}
    finally:
        if os.path.exists(f"{wd}/out.txt"): os.remove(f"{wd}/out.txt")
    return out


def mltree(seqs, wd):
    for f in os.listdir(wd):
        if f.startswith("t."): os.remove(f"{wd}/{f}")
    with open(f"{wd}/t.fa", "w") as fh:
        for n, s in seqs.items(): fh.write(f">{n}\n{s}\n")
    try:
        subprocess.run([IQ, "-s", f"{wd}/t.fa", "-m", "GTR+G", "-T", "1", "-redo",
                        "--quiet", "--prefix", f"{wd}/t"], stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL, timeout=600)
        return patristic(open(f"{wd}/t.treefile").read(), list(seqs))
    except Exception:
        return {}


def delta(d, g, a, b):
    try:
        x, y, z = d[g, a], d[g, b], d[a, b]
        return (x - y) / z if z > 0 else None
    except KeyError:
        return None


def one_locus(job):
    locus, DA, DB, NP, genes, check = job
    p = f"DR/codon/{locus}.fna"
    if not os.path.exists(p): return [], None
    S = read_fa(p)
    if DA not in S or DB not in S: return [], None
    wd = tempfile.mkdtemp(prefix="dr23_", dir=TMP)
    try:
        L = len(S[DA]) // 3
        good = lambda c: set(c) <= set("ACGT") and c not in ("TAA", "TAG", "TGA")
        ok = {n: [good(s[3*i:3*i+3]) for i in range(L)] for n, s in S.items()}
        used = [i for i in range(L) if all(ok[n][i] for n in S)]
        cut = lambda s, idx: "".join(s[3*i:3*i+3] for i in idx)
        iq = lambda n: re.sub(r"[^A-Za-z0-9_.|/-]", "_", n)
        tf, F = f"DR/tree/pro/genetrees/{locus}.treefile", {}
        if os.path.exists(tf):
            F = patristic(open(tf).read(), [iq(n) for n in [DA, DB, NP] + [g[0] for g in genes] if n])
        fd = lambda n: delta(F, iq(n), iq(DA), iq(DB))
        rows = []
        for tip, genome, chrom, mid, region, now in genes + ([(NP, "Nepenthes_gracilis", "", "", genes[0][4], None)] if NP else []):
            if tip not in S: continue
            own = [i for i in range(L) if ok[tip][i] and ok[DA][i] and ok[DB][i]]
            r = dict(locus=locus, genome=genome, tip=tip, chr=chrom, mid=mid, region=region,
                     codons_aln=L, codons_now=len(used), codons_own=len(own), now=now, alltree=fd(tip))
            if NP and tip != NP: r["nep_alltree"] = fd(NP)
            if len(own) >= MINCOD:
                q = dict(g=cut(S[tip], own), A=cut(S[DA], own), B=cut(S[DB], own))
                r["yn_own"] = delta(yn00(q, wd), "g", "A", "B")
                if NP and tip != NP and NP in S: q["N"] = cut(S[NP], own)
                for col, sq in (("tree", q), ("tree3", {k: v[2::3] for k, v in q.items()})):
                    d = mltree(sq, wd)
                    r[col] = delta(d, "g", "A", "B")
                    if "N" in q: r["nep_" + col] = delta(d, "N", "A", "B")
            rows.append(r)
        chk = None
        if check and 0 < len(used) < 0.9 * L:
            d = yn00({n: cut(s, used) for n, s in S.items()}, wd)
            chk = (genes[0][0], d.get((genes[0][0], DA)))
        return rows, chk
    finally:
        shutil.rmtree(wd, ignore_errors=True)


def main():
    for p in (IQ, YN):
        if not os.access(p, os.X_OK): sys.exit(f"  *** not found: {p} ***")
    side = {}
    for r in csv.DictReader(open("fractionation_by_chrpair.csv")):
        a = r["retained_more"]; b = r["chrB"] if a == r["chrA"] else r["chrA"]
        side[a], side[b] = "A", "B"
    seen, dio, nep = set(), defaultdict(lambda: {"A": [], "B": []}), {}
    for r in csv.DictReader(open("DR/locus_meta.tsv"), delimiter="\t"):
        if r["tip"] in seen: continue
        seen.add(r["tip"])
        if r["genome"] == "Dionaea_muscipula" and r["chr"] in side:
            dio[r["locus"]][side[r["chr"]]].append(r["tip"])
        elif r["genome"] == "Nepenthes_gracilis":
            nep.setdefault(r["locus"], r["tip"])
    genes, dRA = defaultdict(list), {}
    for r in csv.DictReader(open("DR/out/DR02_gene_delta.csv")):
        genes[r["locus"]].append((r["tip"], r["genome"], r["chr"], r["mid"], r["region"], float(r["delta_raw"])))
        dRA[r["locus"], r["tip"]] = float(r["dRA"])
    ax = {l: (dio[l]["A"][0], dio[l]["B"][0]) for l in genes
          if len(dio[l]["A"]) == 1 and len(dio[l]["B"]) == 1}
    if len(ax) < len(genes): sys.exit(f"  *** Dio_A/Dio_B found for only {len(ax)} of {len(genes)} loci ***")
    # distances to Dionaea already in the table: Nepenthes' Delta, and a check that A and B are read as in DR02
    K, bad = {}, 0
    for r in csv.DictReader(open("DR/out/pairwise_ks.csv")):
        l = r["anchor"]
        if l not in ax or int(float(r["codons"])) < MINCOD: continue
        for x, y in ((r["seq1"], r["seq2"]), (r["seq2"], r["seq1"])):
            if y in ax[l] and (x == nep.get(l) or (l, x) in dRA or x in ax[l]):
                try: v = float(r["dS"])
                except ValueError: continue
                if 0 <= v < 5: K.setdefault((l, x, y), v)
    for (l, t), v in dRA.items(): bad += abs(K.get((l, t, ax[l][0]), 99) - v) > 1e-3
    if bad: sys.exit(f"  *** {bad} of {len(dRA)} distances to Dio_A differ from DR02's: A and B may be swapped ***")
    n = sum(map(len, genes.values()))
    print(f"  {n} Drosera genes at {len(genes)} loci, Nepenthes at {sum(l in nep for l in genes)} | {CORES} cores", flush=True)
    jobs = [(l, *ax[l], nep.get(l), g, i % 8 == 0) for i, (l, g) in enumerate(sorted(genes.items(), key=lambda x: -len(x[1])))]
    t0, rows, same, tried, gone = time.time(), [], 0, 0, 0
    with Pool(CORES) as pool:
        for i, (rr, chk) in enumerate(pool.imap_unordered(one_locus, jobs), 1):
            gone += not rr
            for r in rr:
                if r["genome"] == "Nepenthes_gracilis":
                    l, t, (a, b) = r["locus"], r["tip"], ax[r["locus"]]
                    d = {("g", "A"): K.get((l, t, a)), ("g", "B"): K.get((l, t, b)), ("A", "B"): K.get((l, a, b))}
                    r["now"] = None if None in d.values() else delta(d, "g", "A", "B")
                rows.append(r)
            if chk and chk[1] is not None:
                tried += 1; same += abs(chk[1] - dRA[rr[0]["locus"], chk[0]]) < 1e-3
            if i % max(1, len(jobs) // 10) == 0:
                print(f"  {i} of {len(jobs)} loci, {time.time() - t0:.0f} s", flush=True)
    f = lambda v: "" if v is None else f"{v:.5f}" if isinstance(v, float) else v
    with open("DR/out/DR23_tree_delta.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(COLS)
        for r in rows: w.writerow([f(r.get(c)) for c in COLS])
    if gone: print(f"  loci without a usable alignment: {gone}")
    print(f"  no all-copies tree for {sum(r.get('alltree') is None for r in rows)} genes, no small tree for {sum(r.get('tree') is None for r in rows)}")
    print(f"  yn00 redone on only the codons without a gap in any copy: same dS at {same} of {tried} loci")
    print(f"  wrote DR/out/DR23_tree_delta.csv, {len(rows)} rows")


if __name__ == "__main__":
    main()
