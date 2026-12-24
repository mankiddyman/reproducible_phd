#!/usr/bin/env python3
"""
DR34 -- one tree per locus, with every copy of every species

For each codon alignment: leave out columns where under half of the copies have
a codon, then copies with under 100 codons or under half of what is left (a
fragment lands anywhere in a tree). ML tree from IQ-TREE, GTR+F+G. At least 4
copies.

The distances along the branches between all copies of a locus are written too:
DR35 reads from them which A copies of different species belong together.

IN   DR/codon/*.fna
OUT  DR/tree/all_copies.tsv        locus, copies, codons, tree
     DR/out/DR34_distances.csv     locus, a, b, d
RUN  python3 DR/DR34_gene_trees.py [cores]      (IQ_EXTRA=--fast for a quick test)
"""
import os, re, shutil, subprocess, sys, tempfile, time
from multiprocessing import Pool

os.chdir(os.environ.get("SUBG_BASE", "."))
sys.path.insert(0, "DR")
from tree_functions import read_fa, usable, parse, distances

IQ = os.environ.get("IQTREE", "/opt/share/software/bin/iqtree2")
CORES = int(sys.argv[1]) if len(sys.argv) > 1 else 64
TMP = "/dev/shm" if os.path.isdir("/dev/shm") else None


def one(locus):
    S = usable(read_fa(f"DR/codon/{locus}.fna"))
    if len(S) < 4: return locus, None
    wd = tempfile.mkdtemp(prefix="dr34_", dir=TMP)
    try:
        N = list(S)
        with open(f"{wd}/a.fa", "w") as fh:
            for i, n in enumerate(N): fh.write(f">t{i}\n" + "".join(c or "---" for c in S[n]) + "\n")
        subprocess.run([IQ, "-s", f"{wd}/a.fa", "-m", "GTR+F+G", "-T", "1", "--seed", "1", "-redo", "--quiet", "--prefix", f"{wd}/t"] + os.environ.get("IQ_EXTRA", "").split(),
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=3600)
        nw = open(f"{wd}/t.treefile").read().strip()
        nw = re.sub(r"(?<=[(,])t(\d+)(?=:)", lambda m: N[int(m[1])].replace("@", "_"), nw)
        back = {n.replace("@", "_"): n for n in N}
        return locus, (len(N), len(S[N[0]]), nw, [(back[a], back[b], d) for a, b, d in distances(parse(nw))])
    except Exception:
        return locus, None
    finally:
        shutil.rmtree(wd, ignore_errors=True)


def main():
    L = sorted((f[:-4] for f in os.listdir("DR/codon") if f.endswith(".fna")), key=lambda l: -os.path.getsize(f"DR/codon/{l}.fna"))
    os.makedirs("DR/tree", exist_ok=True)
    print(f"  {len(L)} alignments, {CORES} cores", flush=True)
    t0, n, tips, bad = time.time(), 0, 0, 0
    with open("DR/tree/all_copies.tsv.tmp", "w") as T, open("DR/out/DR34_distances.csv.tmp", "w") as D, Pool(CORES) as pool:
        T.write("locus\tcopies\tcodons\ttree\n"); D.write("locus,a,b,d\n")
        for i, (l, r) in enumerate(pool.imap_unordered(one, L), 1):
            if r is None: bad += 1
            else:
                n += 1; tips += r[0]; T.write(f"{l}\t{r[0]}\t{r[1]}\t{r[2]}\n"); D.writelines(f"{l},{a},{b},{d:.5f}\n" for a, b, d in r[3])
            if i % max(1, len(L)//5) == 0: print(f"  {i} of {len(L)}, {(time.time() - t0)/60:.0f} min", flush=True)
    os.replace("DR/tree/all_copies.tsv.tmp", "DR/tree/all_copies.tsv"); os.replace("DR/out/DR34_distances.csv.tmp", "DR/out/DR34_distances.csv")
    print(f"  trees: {n} with {tips} copies; {bad} loci have fewer than 4 usable copies")
    if n < .5*len(L): sys.exit("  *** fewer than half of the loci gave a tree ***")


if __name__ == "__main__":
    main()
