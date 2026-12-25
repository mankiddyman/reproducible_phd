#!/usr/bin/env python3
"""
DR37 -- when did the species part, and when did the subgenomes?

MCMCtree (PAML) on the super tree of DR36: A, A' and B of every Drosera, A and B
of Dionaea, Nepenthes. Two partitions, codon positions 1+2 and 3, GTR+G.

regia IS A CROSS   its A comes from Dionaea's side, its A' from the core species'
      side, its B from both (DR44). A tree can give a copy only one place, so
      regia's B is left out. Its two parents are dated by what they brought: A
      left Dionaea's line, A' left the core species' line. The cross is younger
      than both
ONE EVENT, ONE AGE   the four core species parted once, but the tree shows it
      three times: in A, in A' and in B. These nodes get one shared age
      ("duplication = 1" in MCMCtree). All other nodes have an age of their own
RATE  the prior for the substitution rate is centred on the data: mean distance
      from the root to the tips over the mean age of the root. (Until September
      2026 it was 0.1 per site and 100 Ma whatever the data said, too slow by
      several times, and that pushes ages up)
CALIBRATIONS   both from Yao et al. 2019 (BEAST, 95% range), soft bounds, in
      units of 100 Ma: Nepenthes from Droseraceae 67.2 to 100.3 Ma, first split
      in Droseraceae 46.0 to 73.2 Ma. That one sits in B, where the core species
      part from Dionaea: both sides have had their B since then

RUNS  shared     the result
      each       the core species' nodes with ages of their own too: do A, A' and B
                 agree?
      prior      no sequences: what do the calibrations say on their own?
      clock3     rates that change step by step along the tree, not freely
      rootonly   without the calibration inside Droseraceae

IN   DR/tree/super.nwk, super_lengths.nwk, super_12.phy, super_3.phy
OUT  DR/dating_cross/<run>_<chain>/mcmc.txt, DR/dating_cross/nodes.csv
RUN  python3 DR/DR37_dating.py [cores]          then DR38_tree_figures.R
     python3 DR/DR37_dating.py test             does MCMCtree work here?
"""
import csv, os, random, re, shutil, subprocess, sys, tempfile, time
from concurrent.futures import ThreadPoolExecutor

os.chdir(os.environ.get("SUBG_BASE", "."))
sys.path.insert(0, "DR")
from tree_functions import newick, nodes, parse, prune, table, tips

MC = next(x for x in ("/usr/bin/mcmctree", shutil.which("mcmctree"), "") if x is not None and (not x or os.access(x, os.X_OK)))
CORES = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 64
W, LEFT_OUT, CORE = "DR/dating_cross", {"regia_B"}, frozenset({"binata", "capensis", "paradoxa", "scorpioides"})
ROOT, CROWN = (.672, 1.003), (.460, .732)
BURN, EVERY, KEEP = (int(x) for x in os.environ.get("MCMC", "2000000,1000,10000").split(","))
#        shared ages, data, clock, calibrated crown, chains
RUNS = {"shared": (1, 2, 2, 1, 48), "each": (0, 2, 2, 1, 24), "prior": (1, 0, 2, 1, 2), "clock3": (1, 2, 3, 1, 24), "rootonly": (1, 2, 2, 0, 22)}
# many chains, because they mix slowly: on 24 December 2026 one independent draw took about 400,000 steps


def describe(t):
    """What happened at each node. The nodes are numbered as MCMCtree does: tips first, then every opening bracket."""
    n = len(tips(t)); out = []; say = lambda s: "the core species" if s == CORE else " and ".join(sorted(s)); sub = lambda x: "+".join(sorted({s.split("_")[1].replace("Ap", "A'") for s in tips(x) if "_" in s}))
    for i, x in enumerate(x for x in nodes(t) if x[2]):
        a, b = sorted(((frozenset(s.split("_")[0] for s in tips(c)), sub(c)) for c in x[2]), key=lambda z: (len(z[0]), sorted(z[0]), z[1])); both = a[0] | b[0]
        if x is t: kind, event = "species", "Nepenthes from Droseraceae"
        elif a[0] & b[0]: kind, event = "subgenomes", "A from B" if "B" in (a[1], b[1]) else " from ".join(sorted((a[1], b[1])))
        else: kind, event = "species", f"{say(a[0])} from {say(b[0])}" + ("" if both <= CORE else f", {sub(x)}")      # among the core species: the same event in A, A' and B
        out.append(dict(node=n + 1 + i, kind=kind, event=event, lineages=sub(x), core=both <= CORE and kind == "species", crown={a[0], b[0]} == {CORE, frozenset({"Dionaea"})} and sub(x) == "B", ref=x))
    return out


def ctl(seq, nd, usedata, clock, shared, seed, beta, steps=(BURN, EVERY, KEEP)):
    """The control file of MCMCtree."""
    return f"""seed = {seed}
seqfile = {seq}
treefile = tree.trees
outfile = out.txt
mcmcfile = mcmc.txt
ndata = {nd}
seqtype = 0
usedata = {usedata}
duplication = {shared}
clock = {clock}
RootAge = 'B({ROOT[0]},{ROOT[1]})'
model = 7
alpha = 0.5
ncatG = 5
cleandata = 0
BDparas = 1 1 0
kappa_gamma = 6 2
alpha_gamma = 1 1
rgene_gamma = 2 {beta:.4f} 1
sigma2_gamma = 1 10 1
finetune = 1: .1 .1 .1 .1 .1 .1
print = 1
burnin = {steps[0]}
sampfreq = {steps[1]}
nsample = {steps[2]}
"""


def run(d):
    """MCMCtree in a folder; how many seconds it took."""
    t = time.time()
    with open(f"{d}/run.log", "w") as fh: subprocess.run([MC, "mcmctree.ctl"], cwd=d, stdout=fh, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)
    return d, time.time() - t


def test():
    """Can the MCMCtree of this machine do what the runs need? Five made-up sequences, both passes, a few seconds."""
    rnd = random.Random(1); mut = lambda s, p: "".join(rnd.choice("ACGT") if rnd.random() < p else c for c in s)
    root = "".join(rnd.choice("ACGT") for _ in range(900)); top = mut(root, .1); q = {"out": mut(root, .3)}
    for l in "AB": c = mut(top, .1); q[f"a_{l}"], q[f"b_{l}"] = mut(c, .1), mut(c, .1)
    with tempfile.TemporaryDirectory(prefix="dr37_") as d:
        for p, n, tr, c in (("one", 1, "(((a_A,b_A),(a_B,b_B)),out)", ctl("../s.phy", 1, 3, 2, 0, 1, 4, (100, 1, 100))), ("two", 2, "(((a_A,b_A) '#1',(a_B,b_B) '#1'),out)", ctl("../s.phy", 1, "2 ../in.BV", 2, 1, 1, 4, (2000, 2, 1000)))):
            os.makedirs(f"{d}/{p}"); open(f"{d}/s.phy", "w").write(" 5 900\n" + "".join(f"{k}  {s}\n" for k, s in q.items())); open(f"{d}/{p}/tree.trees", "w").write(f"5 1\n{tr} 'B(0.672,1.003)';\n"); open(f"{d}/{p}/mcmctree.ctl", "w").write(c); run(f"{d}/{p}")
            if n == 1 and os.path.exists(f"{d}/one/out.BV"): shutil.copy(f"{d}/one/out.BV", f"{d}/in.BV")
        try: m = list(csv.DictReader(open(f"{d}/two/mcmc.txt"), delimiter="\t")); ok = len(m) >= 1000 and all(r["t_n8"] == r["t_n9"] for r in m) and len({r["t_n8"] for r in m}) > 100
        except (OSError, KeyError): ok = False
        if not ok: print("  MCMCtree did not pass its test. Its last words:"); [print("".join("      " + l for l in open(f"{d}/{p}/run.log").readlines()[-6:])) for p in ("one", "two") if os.path.exists(f"{d}/{p}/run.log")]; sys.exit(1)
    print("  MCMCtree: fine")


def main():
    if not MC: sys.exit("  *** mcmctree not found ***")
    S, L = (parse(open(f"DR/tree/{f}.nwk").read()) for f in ("super", "super_lengths")); keep = [x for x in tips(S) if x not in LEFT_OUT]; S, L = prune(S, keep), prune(L, keep); N = describe(S)
    if sorted(len(tips(c)) for c in S[2]) != [1, len(keep) - 1] or "Nepenthes" not in [c[0] for c in S[2]]: sys.exit("  *** the tree is not rooted at Nepenthes ***")
    crown = [x for x in N if x["crown"]]
    if not crown: sys.exit("  *** in B no node parts the core species from Dionaea: the calibration has no place. Look at the super tree first ***")
    ev = [x["event"] for x in N if x["core"]]; lab = {e: k for k, e in enumerate(sorted({e for e in ev if ev.count(e) > 1}, key=ev.index), 1)}
    # the rate: root to tip, averaged over the tips. The lengths are means over all sites, the prior is for the mean of the two partitions
    def depth(x, d=0.0): return [d + (x[1] or 0)] if not x[2] else [z for c in x[2] for z in depth(c, d + (x[1] or 0))]
    speed = [float(v) for v in re.findall(r"^\s+\d+\s+GTR\S*\s+([0-9.]+)\s", open("DR/tree/super_fixed.iqtree").read(), re.M)]
    mean = sum(depth(L))/len(tips(L))*(sum(speed)/len(speed) if speed else 1); rate = mean/(sum(ROOT)/2); beta = 2/rate
    print(f"  root to tip: {mean:.3f} substitutions per site on average, so about {rate:.2f} per 100 Ma. Prior for the rate: G(2, {beta:.2f})")

    def tree(shared, cal):
        def label(x):
            if not x[2]: return x[0]
            d = next(n for n in N if n["ref"] is x); c = "B(%g,%g)" % CROWN if cal and d["crown"] else ""
            if x is S: return "'B(%g,%g)'" % ROOT
            k = f"#{lab[d['event']]}" if shared and d["core"] and d["event"] in lab else ""
            return "'" + " ".join(z for z in (k, c) if z) + "'" if k or c else ""
        return f"{len(tips(S))} 1\n{newick(S, False, label)};\n"
    os.makedirs(W, exist_ok=True); src = [f"DR/tree/super_{p}.phy" for p in ("12", "3")]; seqs = [os.path.abspath(f"{W}/{p}.phy") for p in ("12", "3")]
    def folder(name, tr, c):
        d = f"{W}/{name}"
        if os.path.isdir(d): shutil.rmtree(d)
        os.makedirs(d); open(f"{d}/tree.trees", "w").write(tr); open(f"{d}/mcmctree.ctl", "w").write(c); return d

    # pass 1: branch lengths and how sure they are, for each partition on its own
    age = lambda p: os.path.getmtime(p) if os.path.exists(p) else 0
    if age(f"{W}/in.BV") <= max(age(p) for p in src + ["DR/tree/super.nwk"]):   # not yet done, or done for an older matrix
        for p, q in zip(src, seqs):
            head, *rows = open(p).read().splitlines(); rows = [r for r in rows if r.strip() and r.split()[0] not in LEFT_OUT]
            with open(q, "w") as fh: fh.write(f" {len(rows)} {head.split()[1]}\n" + "\n".join(rows) + "\n")
        print("  pass 1: branch lengths of both partitions", flush=True)
        H = [folder(f"hessian_{i}", tree(0, 1), ctl(s, 1, 3, 2, 0, 1, beta)) for i, s in enumerate(seqs)]
        with ThreadPoolExecutor(2) as ex:
            for d, s in ex.map(run, H): print(f"    {d}: {s/60:.0f} min", flush=True)
        for d in H:
            if not os.path.exists(f"{d}/out.BV") or os.path.getsize(f"{d}/out.BV") < 500: sys.exit(f"  *** pass 1 failed in {d}, see {d}/run.log ***")
        with open(f"{W}/in.BV.tmp", "w") as fh: fh.write("".join(open(f"{d}/out.BV").read() for d in H))
        os.replace(f"{W}/in.BV.tmp", f"{W}/in.BV")
        with open(f"{W}/both.phy", "w") as fh: fh.write("\n".join(open(s).read() for s in seqs))
    # pass 2: the chains. "usedata = 2" needs the file name behind it: without one MCMCtree stops before it starts (that is why all13R never ran)
    J = []
    for name, (shared, data, clock, cal, chains) in RUNS.items():
        for k in range(1, chains + 1):
            d = folder(f"{name}_{k}", tree(shared, cal), ctl("../both.phy", 2, "2 ../in.BV" if data else 0, clock, shared, 7919*k + len(name), beta)); J.append(d)
    print(f"  pass 2: {len(J)} chains of {BURN + EVERY*KEEP:,} steps", flush=True)
    with ThreadPoolExecutor(min(CORES, len(J))) as ex: R = list(ex.map(run, J))
    bad = []
    for d, s in R:
        n = sum(1 for _ in open(f"{d}/mcmc.txt")) if os.path.exists(f"{d}/mcmc.txt") else 0
        if n < .99*KEEP: bad.append(d)
    print(f"  the slowest chain took {max(s for _, s in R)/60:.0f} min; finished: {len(J) - len(bad)} of {len(J)}")
    with open(f"{W}/nodes.csv", "w", newline="") as fh:                         # what each node is, and where it goes in the figure (DR38)
        w = csv.writer(fh); w.writerow("node parent name y kind event lineages calibrated".split()); D = {x["node"]: x for x in N}
        for k, up, name, _, y, x in table(S): d = D.get(k, {}); w.writerow([k, up, name, y, d.get("kind", "tip"), d.get("event", ""), d.get("lineages", ""), "root" if x is S else "crown" if d and d["crown"] else ""])
    for d in bad: print(f"  *** {d} has no complete mcmc.txt. End of its log:\n" + "".join("      " + l for l in open(f"{d}/run.log").readlines()[-4:]))
    if any(d.startswith(f"{W}/shared_") for d in bad): sys.exit(1)


if __name__ == "__main__":
    test() if sys.argv[1:] == ["test"] else main()
