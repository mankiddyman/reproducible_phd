#!/usr/bin/env python3
"""test_scan_events.py -- scan_events.py and scan_tiers.py on synthetic OrthoFinder 3 output with planted events
(plan step "Test each script on planted events").

Gene families are simulated down the declared species tree (config/gene_scan_species_tree.txt) with the scan's real
roles (config/gene_scan.csv): on every branch each gene copy can be lost or duplicated. The synthetic run is written
in OrthoFinder 3's layout (Orthogroups/Orthogroups.tsv for the root HOGs, Orthogroups_UnassignedGenes.tsv,
Phylogenetic_Hierarchical_Orthogroups/N<k>.tsv for the HOGs at every other node, Species_Tree/
SpeciesTree_rooted_node_labels.txt), with node labels in a different order from a preorder walk, so nothing can
depend on OrthoFinder's numbering.

Data set A (signal): background families plus planted ones:
  convergent  lost on the holo branch of 3-7 transitions, nowhere else
  paralog     duplicated on the stem branch of one transition, one copy lost on its holo branch
  stem        lost on the stem branch of one transition (holo and mono sister both lack it)
  mono        lost on the mono branch of one transition
Data set B (null): background families only, with holo branches losing genes at twice the mono rate and 10% of
families turning over four times faster everywhere.

Checks:
  1. every family x transition event in genes.tsv equals the event computed straight from the simulation
     (independent code: the simulation's own tree and gene counts, no file parsing)
  2. paralog-level counts equal those computed from the simulated lineages
  3. every planted event is recovered (convergent: holo_loss exactly where planted; paralog: holo_paralog_loss with
     the family kept; stem: stem_loss; mono: mono_loss)
  4. sensitivity runs drop T5 (no Morus) and T2 + T3 (no Chamaelirium, no Juncus); T4's sister becomes Luzula only
  5. A: the rate-adjusted genome-wide test gives p = 1/128; the planted families are candidates and top the ranking
  6. B: raw tier counts single out the real labelling (holo branches lose more), the rate-adjusted test does not
Prints one line per check and "ALL PASS" (exit 0), or the failures (exit 1). Writes into a temporary directory,
kept with --keep DIR (the figure there says it is synthetic). Takes about a minute.

usage: python3 test_scan_events.py [--keep DIR] [--families N] [--seed S]
"""
import argparse
import collections
import csv
import os
import random
import shutil
import subprocess
import sys
import tempfile

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
TREE_FN = os.path.join(REPO, "config", "gene_scan_species_tree.txt")
ROLES_FN = os.path.join(REPO, "config", "gene_scan.csv")


# ------------------------------------------------------------------------------------------------ tree
class Node:
    def __init__(self, name=None):
        self.name, self.children, self.parent, self.label = name, [], None, None

    def leaves(self):
        return [self] if not self.children else [x for c in self.children for x in c.leaves()]

    def walk(self):                       # preorder
        yield self
        for c in self.children:
            yield from c.walk()


def parse_newick(s):
    s = s.strip().rstrip(";")
    pos = 0

    def parse():
        nonlocal pos
        if s[pos] == "(":
            node = Node()
            pos += 1
            while True:
                ch = parse()
                ch.parent = node
                node.children.append(ch)
                if s[pos] == ",":
                    pos += 1
                    continue
                if s[pos] == ")":
                    pos += 1
                    break
            while pos < len(s) and s[pos] not in ",)":      # skip a label or branch length
                pos += 1
            return node
        j = pos
        while j < len(s) and s[j] not in ",():;":
            j += 1
        node = Node(s[pos:j].strip())
        pos = j
        while pos < len(s) and s[pos] not in ",)":
            pos += 1
        return node

    return parse()


def label_nodes(root):
    """N0 = root, then the other internal nodes in postorder (not OrthoFinder's order, on purpose)."""
    internal = [n for n in root.walk() if n.children]
    post = []

    def po(n):
        for c in n.children:
            po(c)
        if n.children and n is not root:
            post.append(n)
    po(root)
    root.label = "N0"
    for i, n in enumerate(post, 1):
        n.label = f"N{i}"
    assert len(post) + 1 == len(internal)


def to_newick(n):
    if not n.children:
        return n.name
    return "(" + ",".join(to_newick(c) for c in n.children) + ")" + n.label


def mrca(nodes):
    paths = []
    for x in nodes:
        p, path = x, []
        while p is not None:
            path.append(p)
            p = p.parent
        paths.append(path[::-1])
    m = None
    for level in zip(*paths):
        if all(level[0] is y for y in level):
            m = level[0]
        else:
            break
    return m


# ------------------------------------------------------------------------------------------------ roles
def read_holo(path):
    holo = collections.defaultdict(set)
    cen = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            sp = row["species_id"].strip()
            cen[sp] = row["centromere"].strip()
            if row["role"].strip() == "holo":
                for t in row["transition"].split():
                    holo[t].add(sp)
    return holo, cen


def roles_from_tree(root, holo):
    leaf = {n.name: n for n in root.leaves()}
    allsp = set(leaf)
    R = {}
    for t, H in sorted(holo.items()):
        hnode = mrca([leaf[s] for s in H])
        assert {x.name for x in hnode.leaves()} == set(H), t
        P = hnode.parent
        Pset = {x.name for x in P.leaves()}
        sib = [c for c in P.children if c is not hnode]
        assert len(sib) == 1
        G = P.parent
        Gset = {x.name for x in G.leaves()} if G else set()
        R[t] = dict(H=set(H), S=Pset - set(H), outside=allsp - Pset, Q=Gset - Pset, further=allsp - Gset,
                    holo_branch=hnode, mono_branch=sib[0], stem_branch=P, P=P)
    return R


# ------------------------------------------------------------------------------------------------ simulation
class Lineage:
    __slots__ = ("id", "node", "parent")

    def __init__(self, i, node, parent):
        self.id, self.node, self.parent = i, node, parent


def simulate_family(root, rate_fn, forced, rng, ids):
    """forced: {branch node: "loss" | "dup" | "loss_one"}. Returns ({node: [lineages]}, {leaf name: [lineages]})."""
    present = {root: [Lineage(next(ids), root, None)]}
    for n in root.walk():
        for c in n.children:
            out = []
            f = forced.get(c)
            for k, lin in enumerate(present[n]):
                if f == "loss" or (f == "loss_one" and k == 0):
                    continue
                if f is None:
                    pl, pd_ = rate_fn(c)
                    if rng.random() < pl:
                        continue
                    copies = 2 if rng.random() < pd_ else 1
                else:
                    copies = 2 if f == "dup" else 1
                out.extend(Lineage(next(ids), c, lin) for _ in range(copies))
            present[c] = out
    return present


def ancestor_at(lin, node):
    while lin is not None and lin.node is not node:
        lin = lin.parent
    return lin


def build_dataset(root, roles, n_bg, seed, planted, holo_mult, fast_share):
    rng = random.Random(seed)
    ids = iter(range(1, 10 ** 9))
    holo_br = {r["holo_branch"] for r in roles.values()}
    mono_br = {r["mono_branch"] for r in roles.values()}
    cus = {n for n in root.walk() if not n.children and n.name.startswith("Cuscuta")}

    def make_rate(mult):
        def rate(branch):
            pl = 0.03
            if branch in holo_br:
                pl = 0.025 * holo_mult
            elif branch in mono_br:
                pl = 0.025
            if branch in cus:
                pl *= 2.5
            return min(0.9, pl * mult), min(0.5, 0.03 * mult)
        return rate

    fams, truth_planted = [], []
    for i in range(n_bg):
        mult = 4.0 if rng.random() < fast_share else 1.0
        fams.append(simulate_family(root, make_rate(mult), {}, rng, ids))
    if planted:
        T = sorted(roles)
        none = lambda b: (0.0, 0.0)          # noqa: E731  planted families have no background events
        for i in range(40):                     # convergent: 3..7 holo branches (8 families per k)
            k = 3 + i % 5
            ts = sorted(rng.sample(T, k))
            forced = {roles[t]["holo_branch"]: "loss" for t in ts}
            fams.append(simulate_family(root, none, forced, rng, ids))
            truth_planted.append(("convergent", len(fams) - 1, ts))
        for i in range(14):                     # paralog: dup on the stem branch, one copy lost on the holo branch
            t = T[i % len(T)]
            forced = {roles[t]["stem_branch"]: "dup", roles[t]["holo_branch"]: "loss_one"}
            fams.append(simulate_family(root, none, forced, rng, ids))
            truth_planted.append(("paralog", len(fams) - 1, [t]))
        for i in range(7):                      # stem loss
            t = T[i % len(T)]
            fams.append(simulate_family(root, none, {roles[t]["stem_branch"]: "loss"}, rng, ids))
            truth_planted.append(("stem", len(fams) - 1, [t]))
        for i in range(7):                      # mono loss
            t = T[i % len(T)]
            fams.append(simulate_family(root, none, {roles[t]["mono_branch"]: "loss"}, rng, ids))
            truth_planted.append(("mono", len(fams) - 1, [t]))
    return fams, truth_planted


def write_orthofinder(root, fams, res):
    leaves = [x.name for x in root.leaves()]
    os.makedirs(os.path.join(res, "Orthogroups"))
    os.makedirs(os.path.join(res, "Phylogenetic_Hierarchical_Orthogroups"))
    os.makedirs(os.path.join(res, "Species_Tree"))
    with open(os.path.join(res, "Species_Tree", "SpeciesTree_rooted_node_labels.txt"), "w") as fh:
        fh.write(to_newick(root) + ";\n")
    leafnode = {x.name: x for x in root.leaves()}
    og_rows, un_rows, counts, fam_ids = [], [], [], []
    hogs = collections.defaultdict(list)     # node label -> rows
    for fi, present in enumerate(fams):
        genes = {sp: [f"f{fi}_g{lin.id}" for lin in present[leafnode[sp]]] for sp in leaves}
        n = sum(len(v) for v in genes.values())
        counts.append({sp: len(v) for sp, v in genes.items()})
        og = f"OG{fi:07d}"
        fam_ids.append(og if n > 1 else (og if n == 1 else None))
        if n == 0:
            continue
        row = [og] + [", ".join(genes[sp]) for sp in leaves]
        (og_rows if n > 1 else un_rows).append(row)
        for node in root.walk():
            if not node.children or node is root:
                continue
            under = [x.name for x in node.leaves()]
            groups = collections.OrderedDict()
            for sp in under:
                for lin in present[leafnode[sp]]:
                    anc = ancestor_at(lin, node)
                    groups.setdefault(anc.id, collections.defaultdict(list))[sp].append(f"f{fi}_g{lin.id}")
            for aid, g in groups.items():
                hogs[node.label].append((og, aid, under, g))
    with open(os.path.join(res, "Orthogroups", "Orthogroups.tsv"), "w") as fh:
        fh.write("\t".join(["Orthogroup"] + leaves) + "\n")
        for r in og_rows:
            fh.write("\t".join(r) + "\n")
    with open(os.path.join(res, "Orthogroups", "Orthogroups_UnassignedGenes.tsv"), "w") as fh:
        fh.write("\t".join(["Orthogroup"] + leaves) + "\n")
        for r in un_rows:
            fh.write("\t".join(r) + "\n")
    for lab, rows in hogs.items():
        under = rows[0][2]
        with open(os.path.join(res, "Phylogenetic_Hierarchical_Orthogroups", f"{lab}.tsv"), "w") as fh:
            fh.write("\t".join(["HOG", "OG", "Gene Tree Parent Clade"] + under) + "\n")
            for k, (og, aid, _, g) in enumerate(rows):
                fh.write("\t".join([f"{lab}.HOG{k:07d}", og, "n0"] + [", ".join(g.get(sp, [])) for sp in under]) + "\n")
    return counts, fam_ids


# ------------------------------------------------------------------------------------------------ truth
def truth_family(cnt, r, excl=frozenset()):
    H, S = r["H"] - excl, r["S"] - excl
    out, Q, fu = r["outside"] - excl, r["Q"] - excl, r["further"] - excl
    h = any(cnt[s] for s in H)
    s_ = any(cnt[s] for s in S)
    o = any(cnt[s] for s in out)
    if (h or s_) and o:
        return "holo_loss" if not h else ("mono_loss" if not s_ else "kept")
    if not (h or s_):
        return "stem_loss" if any(cnt[s] for s in Q) and any(cnt[s] for s in fu) else "not_under_p"
    return "under_p_only"


def truth_paralog(present, cnt, r, root):
    leafnode = {x.name: x for x in root.leaves()}
    P = r["P"]
    if not any(cnt[s] for s in r["outside"]):
        return 0, 0
    groups = collections.defaultdict(lambda: [0, 0])
    for sp in r["H"] | r["S"]:
        for lin in present[leafnode[sp]]:
            a = ancestor_at(lin, P)
            groups[a.id][0 if sp in r["H"] else 1] += 1
    hl = sum(1 for h, s in groups.values() if h == 0 and s > 0)
    ml = sum(1 for h, s in groups.values() if s == 0 and h > 0)
    return hl, ml


# ------------------------------------------------------------------------------------------------ run
def write_config(path, res, out):
    with open(path, "w") as fh:
        fh.write(f"""orthofinder: {res}
roles: {ROLES_FN}
species_tree: {TREE_FN}
out: {out}
candidate_tier: {{min_holo_losses: 3, max_mono_losses: 1}}
conserved_in_mono: {{max_absent: 1}}
family_alpha: [0.001, 0.0001]
runs:
  main: {{leave_out: []}}
  without_morus: {{leave_out: [Morus_notabilis]}}
  without_atypical_mono: {{leave_out: [Chamaelirium_luteum, Juncus_effusus]}}
""")


def run_scripts(cfg, note):
    for args in (["scan_events.py", "--config", cfg], ["scan_tiers.py", "--config", cfg, "--note", note]):
        p = subprocess.run([sys.executable, os.path.join(HERE, args[0])] + args[1:], capture_output=True, text=True)
        if p.returncode != 0:
            print(p.stdout[-3000:], p.stderr[-3000:])
            sys.exit(f"FAIL: {args[0]} exited {p.returncode}")
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--keep", help="write the synthetic runs here and keep them")
    ap.add_argument("--families", type=int, default=3000)
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    root = parse_newick(open(TREE_FN).read())
    label_nodes(root)
    holo, cen = read_holo(ROLES_FN)
    roles = roles_from_tree(root, holo)
    T = sorted(roles)
    base = a.keep or tempfile.mkdtemp(prefix="scan_events_test_")
    if a.keep:
        shutil.rmtree(base, ignore_errors=True)
    os.makedirs(base, exist_ok=True)
    fails = []

    def check(ok, msg):
        print(("PASS  " if ok else "FAIL  ") + msg, flush=True)
        if not ok:
            fails.append(msg)

    note = "Synthetic test data, not real results"
    # ---------------- data set A: signal
    fams, planted = build_dataset(root, roles, a.families, a.seed, True, holo_mult=1.0, fast_share=0.1)
    resA, outA = os.path.join(base, "A", "Results_test"), os.path.join(base, "A", "analysis")
    counts, fam_ids = write_orthofinder(root, fams, resA)
    cfgA = os.path.join(base, "A", "config.yaml")
    write_config(cfgA, resA, outA)
    run_scripts(cfgA, note)
    g = pd.read_csv(os.path.join(outA, "main", "genes.tsv"), sep="\t", dtype={"family": str}).set_index("family")
    # 1 + 2: every event, against the simulation
    bad_f, bad_p, n_cmp = [], [], 0
    for fi, cnt in enumerate(counts):
        og = fam_ids[fi]
        if og is None:
            continue
        for t in T:
            n_cmp += 1
            want = truth_family(cnt, roles[t])
            got = g.at[og, f"ev_{t}"]
            if want != got:
                bad_f.append((og, t, want, got))
            hl, ml = truth_paralog(fams[fi], cnt, roles[t], root)
            got_h = t in str(g.at[og, "holo_paralog_in"]).split(",")
            got_m = t in str(g.at[og, "mono_paralog_in"]).split(",")
            if (hl > 0) != got_h or (ml > 0) != got_m:
                bad_p.append((og, t, hl, ml, got_h, got_m))
    check(not bad_f, f"family-level events match the simulation ({n_cmp} family x transition cells; "
                     f"{len(bad_f)} differ{': ' + str(bad_f[:3]) if bad_f else ''})")
    check(not bad_p, f"paralog-level events match the simulated lineages ({len(bad_p)} differ"
                     f"{': ' + str(bad_p[:3]) if bad_p else ''})")
    # 3: planted events
    for kind in ("convergent", "paralog", "stem", "mono"):
        miss = []
        for k, fi, ts in planted:
            if k != kind:
                continue
            og = fam_ids[fi]
            row = g.loc[og]
            if kind == "convergent":
                ok = sorted(x for x in str(row["holo_lost_in"]).split(",") if x and x != "nan") == ts \
                    and row["k_mono"] == 0
            elif kind == "paralog":
                ok = ts[0] in str(row["holo_paralog_in"]).split(",") and row[f"ev_{ts[0]}"] == "kept"
            elif kind == "stem":
                ok = row[f"ev_{ts[0]}"] == "stem_loss"
            else:
                ok = row[f"ev_{ts[0]}"] == "mono_loss"
            if not ok:
                miss.append((og, ts))
        n = sum(1 for k, _, _ in planted if k == kind)
        check(not miss, f"planted {kind} events recovered: {n - len(miss)} of {n}"
                        f"{' (missed ' + str(miss[:3]) + ')' if miss else ''}")
    # 4: sensitivity runs
    trm = pd.read_csv(os.path.join(outA, "without_morus", "transitions.tsv"), sep="\t", dtype=str)
    tra = pd.read_csv(os.path.join(outA, "without_atypical_mono", "transitions.tsv"), sep="\t", dtype=str)
    check("T5" not in set(trm["transition"]) and len(trm) == len(T) - 1, "without_morus drops T5 only")
    t4 = tra.set_index("transition")
    check(set(tra["transition"]) == set(T) - {"T2", "T3"} and t4.at["T4", "sister"] == "Luzula_pallescens,Luzula_sylvatica",
          "without_atypical_mono drops T2 and T3; T4's sister becomes the two Luzula")
    gm = pd.read_csv(os.path.join(outA, "without_atypical_mono", "genes.tsv"), sep="\t", dtype={"family": str}).set_index("family")
    excl = frozenset({"Chamaelirium_luteum", "Juncus_effusus"})
    bad_s = [(fam_ids[fi], t) for fi, cnt in enumerate(counts) if fam_ids[fi] is not None
             for t in sorted(set(T) - {"T2", "T3"}) if truth_family(cnt, roles[t], excl) != gm.at[fam_ids[fi], f"ev_{t}"]]
    check(not bad_s, f"events without Chamaelirium and Juncus match the simulation ({len(bad_s)} differ)")
    # 5: tiers and genome-wide test, signal
    tiers = pd.read_csv(os.path.join(outA, "main", "tiers.tsv"), sep="\t")
    L = 2 ** len(T)
    gw = tiers[tiers["test"] == "genome_wide"]
    check(bool((gw["p_swaps"] <= 1.0 / L + 1e-9).all()),
          f"A: genome-wide test p = 1/{L} in both sets at both thresholds (got {list(gw['p_swaps'].round(4))})")
    cand = set(g.index[g["candidate"] == 1])
    want = {fam_ids[fi] for k, fi, ts in planted if k == "convergent"}
    check(want <= cand, f"A: all {len(want)} planted convergent families are candidates "
                        f"({len(cand)} candidates in all, {len(cand - want)} from the background)")
    rk = pd.read_csv(os.path.join(outA, "main", "ranked.tsv"), sep="\t", dtype={"family": str})
    top = set(rk["family"].head(len(want)))
    check(len(top & want) >= len(want) - 4, f"A: {len(top & want)} of the top {len(want)} ranked families are planted")
    check(os.path.exists(os.path.join(outA, "main", "tiers.png")), "A: tiers.png written")
    # ---------------- data set B: null with holo branches losing twice as fast
    famsB, _ = build_dataset(root, roles, a.families, a.seed + 1, False, holo_mult=2.0, fast_share=0.1)
    resB, outB = os.path.join(base, "B", "Results_test"), os.path.join(base, "B", "analysis")
    write_orthofinder(root, famsB, resB)
    cfgB = os.path.join(base, "B", "config.yaml")
    write_config(cfgB, resB, outB)
    run_scripts(cfgB, note)
    tb = pd.read_csv(os.path.join(outB, "main", "tiers.tsv"), sep="\t")
    raw = tb[(tb["test"] == "tier") & (tb["set"] == "all") & (tb["k"] == ">=2 holo losses")]["p_swaps"].iloc[0]
    check(raw <= 0.05, f"B: raw tier counts single out the real labelling when holo branches lose more (p = {raw:.3f})")
    gwb = tb[tb["test"] == "genome_wide"]["p_swaps"]
    check(bool((gwb > 0.05).all()), f"B: the rate-adjusted genome-wide test does not (p = {list(gwb.round(3))})")
    print(f"synthetic runs in {base}" + ("" if a.keep else " (temporary)"))
    if not a.keep:
        shutil.rmtree(base, ignore_errors=True)
    if fails:
        print(f"{len(fails)} FAILED")
        sys.exit(1)
    print("ALL PASS")


if __name__ == "__main__":
    main()
