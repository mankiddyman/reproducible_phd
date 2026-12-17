#!/usr/bin/env python3
"""scan_gene_trees.py -- plan step 4, last part: gene trees for the candidate families that counts and genome
searches cannot settle (families picked by name, and the gene-tree calls still open after reciprocal best hits,
scan_rbh.py).

Per family F the tree holds F's members in all genomes and, for every member, its 3 best DIAMOND hits in each genome
(blastp --very-sensitive, e-value <= 1e-10, >= 30% of the member aligned), plus every protein a genome-check call
pointed at; at most 200 proteins (members and those proteins always, then the best-scoring hits). Recipe of
tpx2_tree_v2.sh: MAFFT L-INS-i, trimAl -automated1, IQ-TREE 3 (ModelFinder, 1000 ultrafast bootstraps with --bnni,
1000 SH-aLRT replicates; each node labelled "SH-aLRT/UFBoot").

Reading a tree needs no root. F's clade is the side of a branch (or the whole tree) holding the most members of F
less the other proteins on that side (ties: more members, then fewer proteins). That needs an outgroup: a tree with
no protein outside F and the holo genomes of F's calls cannot say whether a holo protein sits inside F, and leaves
the calls as they are. Then, per holo genome of F's calls, with the tree rooted on F's branch:
  a protein of that genome inside F's clade, ultrafast bootstrap >= 95  -> loss rejected (an ortholog OrthoFinder put
                                                                          in another family, case 9 of the figure)
  inside a weaker clade, or with members of F in its sister group      -> check gene tree (except "loss rejected")
  neither, for a gene-tree call                                         -> loss holds only when F's clade is supported
      (>= 95, with >= 75% of F's members) or the protein the call pointed at has a supported (>= 95) sister group of
      other families; else the call stays open
  neither, other verdicts                                               -> unchanged (a tree of annotated proteins
      cannot see the unannotated copies behind "remnant" and "loss rejected")
The summary also lists the members of F outside its clade, with their sister groups.

subcommands, run from the repository root:
  prepare    --config C --diamond D [--families=F1,F2] [--open-calls] [--threads N]
             -> <out>/gene_trees/<F>/input.faa and labels.tsv; <out>/gene_trees/families.txt (>= 4 proteins)
  tree       --config C --family F --phylo-bin DIR [--threads N]  -> <out>/gene_trees/<F>/<F>.treefile, logs
  summarize  --config C  -> <out>/gene_trees/summary_gene_trees.txt and calls_tree.tsv
Reads <out>/genome_check/calls_rbh.tsv (else calls.tsv), the OrthoFinder families and proteomes, and
<out>/main/candidates.tsv (conserved_in_mono). Standard library and PyYAML; DIAMOND, MAFFT, trimAl, IQ-TREE 3.
"""
import argparse
import collections
import os
import re
import subprocess
import sys

import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_orthofinder_runs import run_tables  # noqa: E402
from scan_rbh import family_table, read_tsv, write_tsv  # noqa: E402

PROTEINS = "results/comparative/gene_scan/orthofinder_input/{sp}.fa"
TOP_PER_GENOME, EVALUE, MIN_QCOV, MAX_PROTEINS, UFBOOT_OK = 3, "1e-10", 30.0, 200, 95.0


def species_codes(species):
    """species -> short label code (3 letters of genus and epithet), unique"""
    out, used = {}, set()
    for sp in species:
        w = sp.split("_")
        c = w[0][:3] + (w[1][:3] if len(w) > 1 else "")
        k, base = 1, c
        while c in used:
            k, c = k + 1, f"{base}{k}"
        used.add(c)
        out[sp] = c
    return out


def clean(s):
    return re.sub(r"[^A-Za-z0-9_.-]", "_", s)


def read_fasta(path, want=None):
    """{id: sequence} for the ids in want (all when None); first word of the header; final '*' dropped, others X"""
    out, cur, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    out[cur] = "".join(buf).rstrip("*").replace("*", "X")
                w = line[1:].split()
                cur, buf = (w[0] if w and (want is None or w[0] in want) else None), []
            elif cur is not None:
                buf.append(line.strip())
    if cur is not None:
        out[cur] = "".join(buf).rstrip("*").replace("*", "X")
    return out


def load_calls(cfg):
    gc = os.path.join(cfg["out"], "genome_check")
    p = os.path.join(gc, "calls_rbh.tsv")
    return read_tsv(p if os.path.exists(p) else os.path.join(gc, "calls.tsv"))


def n_columns(aln):
    with open(aln) as fh:
        seen, n = 0, 0
        for line in fh:
            if line.startswith(">"):
                seen += 1
                if seen > 1:
                    break
            elif seen == 1:
                n += len(line.strip())
    return n


# ---------------------------------------------------------------- trees
class Node:
    __slots__ = ("name", "length", "children", "parent", "leaves")

    def __init__(self):
        self.name, self.length, self.children, self.parent, self.leaves = "", None, [], None, frozenset()


def parse_newick(text):
    """newick (IQ-TREE's .treefile) -> (root, nodes in pre-order); every node gets .leaves, the leaf names below it"""
    s = text.strip()
    s = s[:-1] if s.endswith(";") else s

    def sub(pos):
        n = Node()
        if s[pos] == "(":
            pos += 1
            while True:
                c, pos = sub(pos)
                c.parent = n
                n.children.append(c)
                if s[pos] == ",":
                    pos += 1
                elif s[pos] == ")":
                    pos += 1
                    break
                else:
                    raise ValueError(f"newick: unexpected {repr(s[pos])} at {pos}")
        j = pos
        while j < len(s) and s[j] not in ",()":
            j += 1
        name, _, length = s[pos:j].partition(":")
        n.name, n.length = name.strip().strip("'"), (float(length) if length.strip() else None)
        return n, j

    root, _ = sub(0)
    order, stack = [], [root]
    while stack:
        n = stack.pop()
        order.append(n)
        stack.extend(n.children)
    for n in reversed(order):
        n.leaves = frozenset([n.name]) if not n.children else frozenset().union(*(c.leaves for c in n.children))
    return root, order


def support(label):
    """'SH-aLRT/UFBoot' -> (sh, ufboot); a single number -> (None, it); else (None, None)"""
    p = label.split("/")
    try:
        return (float(p[0]), float(p[1])) if len(p) == 2 else (None, float(p[0]))
    except ValueError:
        return None, None


def fmt_support(sp):
    sh, ufb = sp
    return "none" if ufb is None else (f"{sh:g}/{ufb:g}" if sh is not None else f"{ufb:g}")


def family_clade(root, order, members):
    """the side of a branch, or the whole tree, holding the most members less the other proteins
    -> (leaf set, node below that branch; None for the whole tree)"""
    allv = root.leaves
    m = len(allv & members)
    best = ((m - (len(allv) - m), m, -len(allv)), allv, None)
    for n in order:
        if n is root:
            continue
        for side in (n.leaves, allv - n.leaves):
            m = len(side & members)
            key = (m - (len(side) - m), m, -len(side))
            if best is None or key > best[0]:
                best = (key, side, n)
    return best[1], best[2]


def sister_of(leaf, edge):
    """with the tree rooted on the branch above edge: (leaf names of the leaf's sister group, its support label)"""
    def nbr(x):
        return ([x.parent] if x.parent is not None else []) + x.children
    a, b = edge, edge.parent
    prev, queue, hit = {leaf: None}, collections.deque([leaf]), None
    while queue:
        x = queue.popleft()
        if x is a or x is b:
            hit = x
            break
        for y in nbr(x):
            if y not in prev:
                prev[y] = x
                queue.append(y)
    path, x = [], hit
    while x is not None:
        path.append(x)
        x = prev[x]
    path.reverse()
    if len(path) < 2:
        return frozenset(), ""
    p = path[1]
    up = path[2] if len(path) > 2 else (b if p is a else a)
    sis, stack = set(), [(y, p) for y in nbr(p) if y is not path[0] and y is not up]
    while stack:
        y, z = stack.pop()
        if not y.children:
            sis.add(y.name)
        stack.extend((w, y) for w in nbr(y) if w is not z)
    lab = p.name if up is p.parent else (up.name if p is up.parent else "")
    return frozenset(sis), lab


# ---------------------------------------------------------------- subcommands
def cmd_prepare(a, cfg, gt, say):
    calls = load_calls(cfg)
    species, groups, g2f = run_tables(cfg["orthofinder"])
    fams = [f for f in (a.families or "").split(",") if f]
    if a.open_calls:
        fams += sorted({r["family"] for r in calls if r["verdict"] == "check gene tree"})
    fams = list(dict.fromkeys(fams))
    for f in [f for f in fams if f not in groups]:
        say(f"{f}: not an OrthoFinder family, skipped")
    fams = [f for f in fams if f in groups]
    say(f"scan_gene_trees.py prepare: {len(fams)} families")
    if not fams:
        open(os.path.join(gt, "families.txt"), "w").close()
        say(f"written: {gt}/families.txt (empty)")
        return
    db = os.path.join(gt, "all_proteomes")
    if not os.path.exists(db + ".dmnd"):
        with open(db + ".faa", "w") as fo:
            for sp in species:
                with open(PROTEINS.format(sp=sp)) as fh:
                    for line in fh:
                        if line.startswith(">"):
                            w = line[1:].split()
                            fo.write(f">{sp}|{w[0] if w else ''}\n")
                        else:
                            fo.write(line.replace("*", ""))
        subprocess.run([a.diamond, "makedb", "--in", db + ".faa", "-d", db, "--quiet", "-p", str(a.threads)],
                       check=True)
        os.remove(db + ".faa")
    want = collections.defaultdict(set)
    for f in fams:
        for sp, gs in groups[f].items():
            want[sp].update(gs)
    for r in calls:
        if r["family"] in fams and r["gene"]:
            want[r["holo_species"]].add(r["gene"])
    seq = {sp: read_fasta(PROTEINS.format(sp=sp), ids) for sp, ids in want.items()}
    qf, hits = os.path.join(gt, "queries.faa"), os.path.join(gt, "hits.tsv")
    with open(qf, "w") as fh:
        for f in fams:
            for sp, gs in sorted(groups[f].items()):
                for g in gs:
                    if g in seq.get(sp, {}):
                        fh.write(f">{f}|{sp}|{g}\n{seq[sp][g]}\n")
    subprocess.run([a.diamond, "blastp", "-q", qf, "-d", db, "-o", hits, "--very-sensitive", "-k", "1000", "-e",
                    EVALUE, "-p", str(a.threads), "--quiet", "--outfmt", "6", "qseqid", "sseqid", "bitscore",
                    "qcovhsp"], check=True)
    best, taken = collections.defaultdict(dict), collections.defaultdict(lambda: collections.defaultdict(list))
    with open(hits) as fh:
        for line in fh:
            q, s, bs, cov = line.rstrip("\n").split("\t")[:4]
            if float(cov) < MIN_QCOV:
                continue
            f = q.split("|", 1)[0]
            sp, g = s.split("|", 1)
            lst = taken[q][sp]
            if g not in lst:
                if len(lst) >= TOP_PER_GENOME:
                    continue
                lst.append(g)
            best[f][(sp, g)] = max(best[f].get((sp, g), 0.0), float(bs))
    code, keep = species_codes(species), []
    for f in fams:
        members = {(sp, g) for sp, gs in groups[f].items() for g in gs}
        flagged = {(r["holo_species"], r["gene"]) for r in calls if r["family"] == f and r["gene"]}
        must = members | flagged
        extra = sorted((k for k in best[f] if k not in must), key=lambda k: (-best[f][k], k))
        chosen = sorted(must) + extra[:max(0, MAX_PROTEINS - len(must))]
        need = collections.defaultdict(set)
        for sp, g in chosen:
            if g not in seq.get(sp, {}):
                need[sp].add(g)
        for sp, ids in need.items():
            seq.setdefault(sp, {}).update(read_fasta(PROTEINS.format(sp=sp), ids))
        d = os.path.join(gt, f)
        os.makedirs(d, exist_ok=True)
        rows, lost = [], []
        with open(os.path.join(d, "input.faa"), "w") as fh:
            for sp, g in sorted(chosen):
                s = seq.get(sp, {}).get(g)
                if not s:
                    lost.append(f"{sp} {g}")
                    continue
                fam = g2f.get((sp, g), "none")
                lab = f"{code[sp]}__{clean(g)}__{fam}"
                fh.write(f">{lab}\n{s}\n")
                rows.append([lab, sp, g, fam, "member" if (sp, g) in members else
                             ("flagged" if (sp, g) in flagged else "neighbour")])
        write_tsv(os.path.join(d, "labels.tsv"), ["label", "species", "gene", "family", "role"], rows)
        roles = collections.Counter(r[4] for r in rows)
        other = collections.Counter(r[3] for r in rows if r[3] != f)
        say(f"  {f}: {len(rows)} proteins: {roles['member']} of the family, {roles['flagged']} pointed at by calls, "
            f"{roles['neighbour']} neighbours (of {len(extra)} found) from {len(other)} other families"
            + (f"; not in the proteomes: {', '.join(lost)}" if lost else ""))
        if len(rows) >= 4:
            keep.append(f)
        else:
            say(f"  {f}: fewer than 4 proteins, no tree")
    with open(os.path.join(gt, "families.txt"), "w") as fh:
        fh.write("".join(f + "\n" for f in keep))
    say(f"written: {gt}/families.txt ({len(keep)} families), <family>/input.faa and labels.tsv")


def cmd_tree(a, cfg, gt, say):
    d, f, B = os.path.join(gt, a.family), a.family, a.phylo_bin
    fa = os.path.join(d, "input.faa")
    aln, trim, pre = os.path.join(d, f + ".mafft.faa"), os.path.join(d, f + ".trim.faa"), os.path.join(d, f)
    n = sum(1 for line in open(fa) if line.startswith(">"))
    with open(aln, "w") as fo, open(os.path.join(d, "mafft.log"), "w") as fe:
        subprocess.run([os.path.join(B, "mafft"), "--localpair", "--maxiterate", "1000", "--thread", str(a.threads),
                        fa], stdout=fo, stderr=fe, check=True)
    with open(os.path.join(d, "trimal.log"), "w") as fe:
        subprocess.run([os.path.join(B, "trimal"), "-in", aln, "-out", trim, "-fasta", "-automated1"],
                       stdout=fe, stderr=fe, check=True)
    ncol, tcol = n_columns(aln), n_columns(trim)
    use = trim if tcol >= 30 else aln
    subprocess.run([os.path.join(B, "iqtree3"), "-s", use, "-m", "MFP", "-B", "1000", "--bnni", "--alrt", "1000",
                    "-T", "AUTO", "--threads-max", str(a.threads), "--seed", "1", "--prefix", pre, "-redo",
                    "--quiet"], check=True)
    model = ""
    if os.path.exists(pre + ".iqtree"):
        for line in open(pre + ".iqtree"):
            if line.startswith("Best-fit model according to BIC:"):
                model = line.split(":", 1)[1].strip()
    say(f"{f}: {n} proteins, {tcol} of {ncol} alignment columns kept by trimAl"
        + ("" if use == trim else " (too few: the untrimmed alignment was used)")
        + f"; model {model or '?'}; tree {pre}.treefile")


def cmd_summarize(a, cfg, gt, say):
    calls = load_calls(cfg)
    kmin = int(cfg["candidate_tier"]["min_holo_losses"])
    cp = os.path.join(cfg["out"], "main", "candidates.tsv")
    cons = {r["family"]: r.get("conserved_in_mono", "") for r in read_tsv(cp)} if os.path.exists(cp) else {}
    fams = [x.strip() for x in open(os.path.join(gt, "families.txt")) if x.strip()]
    by_f = collections.defaultdict(list)
    for r in calls:
        by_f[r["family"]].append(r)
    say(f"scan_gene_trees.py summarize: {len(fams)} families; a loss is rejected when a protein of that genome sits in "
        f"the family's clade with ultrafast bootstrap >= {UFBOOT_OK:g}")
    tree_v = {}
    for f in fams:
        d = os.path.join(gt, f)
        tf = os.path.join(d, f + ".treefile")
        if not os.path.exists(tf):
            say(f"{f}: no tree (see {gt}/logs)")
            continue
        lab = {r["label"]: r for r in read_tsv(os.path.join(d, "labels.tsv"))}
        root, order = parse_newick(open(tf).read())
        leaf = {n.name: n for n in order if not n.children}
        F = frozenset(x for x in leaf if lab[x]["family"] == f)
        side, edge = family_clade(root, order, F)
        sup = support(edge.name) if edge is not None and edge.children else (None, None)
        strong = sup[1] is not None and sup[1] >= UFBOOT_OK
        intr = sorted(side - F)
        hs = {r["holo_species"] for r in by_f[f]}
        outgroup = [x for x in leaf if lab[x]["family"] != f and lab[x]["species"] not in hs]
        c = {"1": "conserved in monocentric genomes", "0": "not conserved in monocentric genomes"}.get(cons.get(f),
                                                                                                         "")
        say(f"{f}{' (' + c + ')' if c else ''}: {len(leaf)} proteins in the tree, {len(F)} of the family")
        say(f"  family clade: {len(F & side)} of {len(F)} members, support {fmt_support(sup)}; other proteins inside: "
            + (", ".join(f"{lab[x]['species']} {lab[x]['gene']} ({lab[x]['family']})" for x in intr) or "none"))
        rooted = edge if edge is not None else root.children[0]

        def sister(x):
            sis, slab = sister_of(leaf[x], rooted)
            return sis, support(slab), collections.Counter(lab[y]["family"] for y in sis)

        def fmt_sister(sis_info):
            return (", ".join(f"{k} x{v}" for k, v in sis_info[2].most_common(6))
                    + (" ..." if len(sis_info[2]) > 6 else "") + f" (support {fmt_support(sis_info[1])})")
        out_m = sorted(F - side)
        if out_m and outgroup:
            say(f"  members outside the family's clade ({len(out_m)}):")
            for x in out_m[:12]:
                say(f"    {lab[x]['species']} {lab[x]['gene']}: sister group {fmt_sister(sister(x))}")
            if len(out_m) > 12:
                say(f"    ... and {len(out_m) - 12} more")
        ok_clade = strong and len(F & side) >= 0.75 * len(F)
        if not outgroup:
            say("  no protein outside the family and the holo genomes of its calls: the tree cannot place them, "
                "the calls stay as they are")
        for r in sorted(by_f[f], key=lambda r: (r["transition"], r["holo_species"])):
            H = r["holo_species"]
            hp = [x for x in leaf if lab[x]["species"] == H and lab[x]["family"] != f]
            inside = [x for x in hp if x in side]
            lb = next((x for x in hp if lab[x]["gene"] == r["gene"]), None) if r["gene"] else None
            sis = {x: sister(x) for x in hp} if outgroup else {}
            near = [x for x in hp if x not in inside and sis[x][2].get(f)] if outgroup else []
            if not outgroup:
                v = r["verdict"]
                why = (f"tree: no {H} protein is similar enough to enter the tree" if not hp else
                       "tree: no outgroup, so it cannot place the holo proteins")
            elif inside and strong:
                what = ", ".join(f"{lab[x]['gene']} ({lab[x]['family']})" for x in inside)
                v, why = "loss rejected", f"tree: {what} sits in the family's clade (support {fmt_support(sup)})"
            elif inside or near:
                what = ", ".join(f"{lab[x]['gene']} ({lab[x]['family']})" for x in inside + near)
                v = r["verdict"] if r["verdict"] == "loss rejected" else "check gene tree"
                why = (f"tree: {what} " + (f"sits in the family's clade, but its support is low ({fmt_support(sup)})"
                                           if inside else "has members of the family in its sister group"))
            elif r["verdict"] == "check gene tree":
                ok_sis = (lb is not None and sis[lb][0] and not sis[lb][2].get(f) and sis[lb][1][1] is not None
                          and sis[lb][1][1] >= UFBOOT_OK)
                if ok_clade or ok_sis:
                    v = "loss holds"
                    why = (f"tree: none of the {len(hp)} {H} proteins in the tree sits in or next to the family's "
                           f"clade, " + (f"which is supported ({fmt_support(sup)}, {len(F & side)} of {len(F)} members)"
                                         if ok_clade else "and the protein the call pointed at has a supported "
                                         "sister group of other families"))
                else:
                    v = "check gene tree"
                    why = (f"tree: no {H} protein sits in or next to the family's clade, but that clade is weak "
                           f"({fmt_support(sup)}, {len(F & side)} of {len(F)} members) and the protein the call "
                           f"pointed at has no supported sister group of other families")
            else:
                v = r["verdict"]
                why = (f"tree: none of the {len(hp)} {H} proteins in the tree sits in or next to the family's clade "
                       f"(support {fmt_support(sup)})")
            tree_v[(f, r["transition"], H)] = (r["verdict"], v, why)
            say(f"  {r['transition']} {H}: {r['verdict']} -> {v}; {why}")
            if r["gene"] and outgroup:
                if lb is None:
                    say(f"    {r['gene']}: not in the tree")
                    continue
                say(f"    {r['gene']} ({r['gene_family']}), the protein the call pointed at: "
                    f"{'inside' if lb in side else 'outside'} the family's clade; sister group {fmt_sister(sis[lb])}")
    write_tsv(os.path.join(gt, "calls_tree.tsv"),
              ["family", "transition", "holo_species", "verdict_before", "verdict_tree", "reason_tree"],
              [[f, t, h, *v] for (f, t, h), v in sorted(tree_v.items())])
    rows = []
    for r in calls:
        k = (r["family"], r["transition"], r["holo_species"])
        rows.append(dict(r, verdict=tree_v[k][1]) if k in tree_v else r)
    frows, _ = family_table(rows, kmin)
    still = [x for x in frows if x[-1] == 1]
    say(f"families still at the candidate tier (>= {kmin} verified holo losses): {len(still)} of {len(frows)}")
    for x in still:
        c = {"1": "conserved", "0": "not conserved"}.get(cons.get(x[0]), "?")
        say(f"  {x[0]}: verified in {x[4]} ({c} in monocentric genomes){'  <- has a tree' if x[0] in fams else ''}")
    say(f"written: {gt}/summary_gene_trees.txt, calls_tree.tsv")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=["prepare", "tree", "summarize"])
    ap.add_argument("--config", required=True)
    ap.add_argument("--diamond")
    ap.add_argument("--families", default="")
    ap.add_argument("--open-calls", action="store_true")
    ap.add_argument("--family")
    ap.add_argument("--phylo-bin")
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()
    with open(a.config) as fh:
        cfg = yaml.safe_load(fh)
    gt = os.path.join(cfg["out"], "gene_trees")
    os.makedirs(gt, exist_ok=True)
    lines = []

    def say(s=""):
        print(s, flush=True)
        lines.append(s)

    if a.cmd == "prepare":
        if not a.diamond:
            sys.exit("prepare needs --diamond")
        cmd_prepare(a, cfg, gt, say)
    elif a.cmd == "tree":
        if not (a.family and a.phylo_bin):
            sys.exit("tree needs --family and --phylo-bin")
        cmd_tree(a, cfg, gt, say)
    else:
        cmd_summarize(a, cfg, gt, say)
        with open(os.path.join(gt, "summary_gene_trees.txt"), "w") as fh:
            fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
