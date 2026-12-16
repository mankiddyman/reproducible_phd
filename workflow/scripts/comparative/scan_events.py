#!/usr/bin/env python3
"""scan_events.py -- where each gene family was lost, branch by branch, across the holocentricity gene scan's
transitions. Step 2 of the plan "Branch-level loss scan over seven origins, verified on genomes" (2026-12-16).

Reads OrthoFinder 3's results for the scan (root HOGs in Orthogroups/Orthogroups.tsv, the HOGs at each node of the
species tree in Phylogenetic_Hierarchical_Orthogroups/N*.tsv, the node-labelled tree in Species_Tree/), the holo
species of each transition from config/gene_scan.csv, and the settings in config/gene_scan_analysis.yaml.

Terms, from first principles
  transition t  one independent origin of holocentricity: T2..T8 (T1, Magnoliales, waits for its data)
  holo clade H  the holocentric species of t (config/gene_scan.csv, role holo); the holo branch leads to H
  sister S      H's sister clade in the species tree (monocentric); the mono branch leads to S. Taken from the tree,
                not from the config: for T4 (Cyperaceae) S is all of Juncaceae, so T4's mono branch is the Juncaceae
                stem; for T7 S is D. binata alone (D. capensis is further out in the declared tree)
  pair node P   the most recent common ancestor of H and S. "Outside" = every species not under P
  stem branch   the branch above P, shared by H and S. Q = the sister clade of P; "further out" = species beyond P's
                parent node
  family        a root HOG: all genes descended from one gene in the monocot-eudicot ancestor. Families are the
                unit compared across transitions
  sub-HOG       a HOG at P: genes descended from one gene at P. Paralogs that arose before P are separate sub-HOGs,
                so a lost paralog shows here even when its family keeps another copy (figure case 3)

Dollo parsimony: a gene, once lost, never comes back. A family existed at P if it has genes under P and outside P;
it is then "informative" for t, and gets one of
  holo_loss    no gene in any H species, a gene in some S species: lost on the holo branch
  mono_loss    no gene in any S species, a gene in some H species: lost on the mono branch (the control)
  kept         genes on both sides. If H or S holds two species and one of them lacks the family, that is a loss
               after the origin, counted as later_holo / later_mono in transitions.tsv
Not informative for t:
  stem_loss    no gene under P, genes in Q and further out: lost on the stem branch, so H and S share the loss
  not_under_p  no gene under P, and the stem-loss test fails (the family may never have reached P)
  under_p_only genes under P, none outside: the family may have arisen at or below P
At the sub-HOG level the same rule gives holo_paralog_loss / mono_paralog_loss: a sub-HOG with genes in S and none in
H (or the reverse), whose family has genes outside P. Less certain than a whole-family loss: a gene-tree error that
puts the holo copy into another sub-HOG looks the same (figure case 9), so these wait for step 5's gene trees.

Every run in `runs` of the config is computed: "main" with all genomes, and each sensitivity run with its listed
genomes left out (a transition whose holo or sister clade is then empty is dropped; for the others H, S and the
outside sets lose the left-out genomes).

Writes into <out>/<run>/:
  transitions.tsv  per transition: holo, sister, pair node, stem sister, counts of each event, loss rates
  events.tsv       one row per family (level family) or sub-HOG (level node) and transition whose event is not
                   "kept": event, genes per holo and sister species, outside species with the family
  genes.tsv        one row per family: genes per species, event per transition, k_holo, k_mono, n_informative,
                   paralog-level counts, stem losses, conserved_in_mono, candidate
  candidates.tsv   families at the candidate tier, with every member gene (step 4 takes its queries from here)
  summary.txt      what was read, the roles per transition, rates and counts (also printed)
Standard library and PyYAML only.

usage: python3 scan_events.py --config config/gene_scan_analysis.yaml [--orthofinder DIR] [--out DIR]
"""
import argparse
import collections
import csv
import hashlib
import os
import sys

import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_orthofinder_runs import read_groups, parse_newick_clades  # noqa: E402

FAMILY_EVENTS = ("holo_loss", "mono_loss", "kept", "stem_loss", "not_under_p", "under_p_only")


# ------------------------------------------------------------------------------------------------ inputs
def load_config(path):
    with open(path) as fh:
        cfg = yaml.safe_load(fh)
    need = ("orthofinder", "roles", "out", "candidate_tier", "conserved_in_mono", "runs")
    miss = [k for k in need if k not in cfg]
    if miss:
        sys.exit(f"{path}: missing key(s) {', '.join(miss)}")
    if "main" not in cfg["runs"]:
        sys.exit(f"{path}: runs must contain 'main'")
    return cfg


def read_roles(path):
    """config/gene_scan.csv -> ({transition: set of holo species}, {species: centromere},
    {transition: set of species the config calls mono sister})"""
    holo, sister_cfg, cen = collections.defaultdict(set), collections.defaultdict(set), {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            sp = (row.get("species_id") or "").strip()
            if not sp:
                continue
            cen[sp] = row["centromere"].strip()
            role = row["role"].strip()
            for t in row["transition"].split():
                if role == "holo":
                    holo[t].add(sp)
                elif "mono sister" in role:
                    # "mono sister (T6); outgroup (T7)" names the transitions it is sister for
                    if "(" not in role or f"mono sister ({t})" in role:
                        sister_cfg[t].add(sp)
    return dict(holo), cen, dict(sister_cfg)


class Tree:
    """Rooted species tree with internal node labels (OrthoFinder's N0, N1, ...)."""

    def __init__(self, nwk):
        clades, leaves = parse_newick_clades(nwk)
        self.leaves = frozenset(leaves)
        if len(self.leaves) != len(leaves):
            sys.exit("species tree: a species name occurs twice")
        self.clades = {lab: cl for lab, cl in clades.items()}
        roots = [lab for lab, cl in self.clades.items() if cl == self.leaves]
        if len(roots) != 1:
            sys.exit("species tree: no single labelled root clade (needs SpeciesTree_rooted_node_labels.txt)")
        self.root = roots[0]

    def smallest_containing(self, species, strict=False):
        """(label, clade) of the smallest labelled clade that holds `species` (strictly more, if strict)."""
        best = None
        for lab, cl in self.clades.items():
            ok = species < cl if strict else species <= cl
            if ok and (best is None or len(cl) < len(self.clades[best])):
                best = lab
        return (best, self.clades[best]) if best else (None, None)


def transition_roles(tree, holo):
    """{t: dict(H, S, P, P_clade, Q, further)} from the tree; stops if a holo set is not a clade."""
    roles = {}
    for t in sorted(holo):
        H = frozenset(holo[t])
        if not H <= tree.leaves:
            sys.exit(f"{t}: holo species not in the species tree: {sorted(H - tree.leaves)}")
        if len(H) > 1:
            lab, cl = tree.smallest_containing(H)
            if cl != H:
                sys.exit(f"{t}: the holo species {sorted(H)} are not a clade in the species tree "
                         f"(smallest clade holding them: {sorted(cl)})")
        P, Pcl = tree.smallest_containing(H, strict=True)
        if P is None:
            sys.exit(f"{t}: the holo clade is the whole tree")
        G, Gcl = tree.smallest_containing(Pcl, strict=True)
        roles[t] = dict(H=H, S=Pcl - H, P=P, P_clade=Pcl, G=G,
                        Q=(Gcl - Pcl) if G else frozenset(), further=(tree.leaves - Gcl) if G else frozenset())
    return roles


def all_clades(nwk):
    """Every internal clade of a newick string (labels and branch lengths ignored), as frozensets of leaf names."""
    s, stack, out, i = nwk.strip().rstrip(";"), [[]], set(), 0
    while i < len(s):
        c = s[i]
        if c == "(":
            stack.append([])
            i += 1
        elif c == ",":
            i += 1
        elif c == ")":
            kids = stack.pop()
            cl = frozenset().union(*kids)
            out.add(cl)
            stack[-1].append(cl)
            i += 1
            while i < len(s) and s[i] not in ",()":      # a label or a branch length
                i += 1
        else:
            j = i
            while j < len(s) and s[j] not in ",():":
                j += 1
            if s[i:j].strip():
                stack[-1].append(frozenset([s[i:j].strip()]))
            i = j
            while i < len(s) and s[i] not in ",()":      # a branch length
                i += 1
    return out


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


# ------------------------------------------------------------------------------------------------ events
def family_event(cnt, H, S, outside, Q, further):
    h_any = any(cnt.get(sp, 0) for sp in H)
    s_any = any(cnt.get(sp, 0) for sp in S)
    out_any = any(cnt.get(sp, 0) for sp in outside)
    if (h_any or s_any) and out_any:
        if not h_any:
            return "holo_loss"
        if not s_any:
            return "mono_loss"
        return "kept"
    if not (h_any or s_any):
        if any(cnt.get(sp, 0) for sp in Q) and any(cnt.get(sp, 0) for sp in further):
            return "stem_loss"
        return "not_under_p"
    return "under_p_only"


def fmt_counts(cnt, species):
    return ";".join(f"{sp}={cnt.get(sp, 0)}" for sp in sorted(species))


def run_one(name, excl, cfg, tree, roles_all, cen, fam_genes, fam_cnt, sub_hogs, gene2fam, all_species, say):
    """Events for one run; returns nothing, writes <out>/<name>/."""
    out = os.path.join(cfg["out"], name)
    os.makedirs(out, exist_ok=True)
    excl = frozenset(excl)
    unknown = excl - tree.leaves
    if unknown:
        sys.exit(f"run {name}: left-out genomes not in the tree: {sorted(unknown)}")
    kept_species = [sp for sp in all_species if sp not in excl]
    # roles of this run
    roles = {}
    for t, r in roles_all.items():
        H, S = r["H"] - excl, r["S"] - excl
        if not H or not S:
            say(f"[{name}] {t} dropped: {'holo' if not H else 'sister'} clade empty without {sorted(excl)}")
            continue
        roles[t] = dict(r, H=H, S=S, outside=(tree.leaves - r["P_clade"]) - excl, Q=r["Q"] - excl,
                        further=r["further"] - excl)
    T = sorted(roles)
    if not T:
        sys.exit(f"run {name}: no transition left")

    # family level
    ev = {f: {} for f in fam_cnt}
    tcount = {t: collections.Counter() for t in T}
    rows_ev = []
    for f, cnt in fam_cnt.items():
        for t in T:
            r = roles[t]
            e = family_event(cnt, r["H"], r["S"], r["outside"], r["Q"], r["further"])
            ev[f][t] = e
            tcount[t][e] += 1
            if e == "kept":
                if len(r["H"]) > 1 and not all(cnt.get(sp, 0) for sp in r["H"]):
                    tcount[t]["later_holo"] += 1
                if len(r["S"]) > 1 and not all(cnt.get(sp, 0) for sp in r["S"]):
                    tcount[t]["later_mono"] += 1
            elif e in ("holo_loss", "mono_loss", "stem_loss"):
                rows_ev.append(("family", t, r["P"], f, f, e, fmt_counts(cnt, r["H"]), fmt_counts(cnt, r["S"]),
                                sum(1 for sp in r["outside"] if cnt.get(sp, 0))))

    # sub-HOG (paralog) level
    para = {f: {t: [0, 0, 0] for t in T} for f in fam_cnt}   # informative sub-HOGs, holo losses, mono losses
    for t in T:
        r = roles[t]
        subs = sub_hogs.get(r["P"])
        if subs is None:
            tcount[t]["no_subhog_file"] = 1
            continue
        for hog, g in subs.items():
            fams = {gene2fam.get((sp, x)) for sp, genes in g.items() for x in genes} - {None}
            if len(fams) != 1:
                tcount[t]["subhog_unmapped"] += 1
                continue
            f = fams.pop()
            cnt = {sp: len(genes) for sp, genes in g.items()}
            h_any = any(cnt.get(sp, 0) for sp in r["H"])
            s_any = any(cnt.get(sp, 0) for sp in r["S"])
            if not (h_any or s_any):
                continue
            if not any(fam_cnt[f].get(sp, 0) for sp in r["outside"]):
                tcount[t]["subhog_under_p_only"] += 1
                continue
            para[f][t][0] += 1
            if not h_any:
                para[f][t][1] += 1
                tcount[t]["holo_paralog_loss"] += 1
                rows_ev.append(("node", t, r["P"], hog, f, "holo_paralog_loss", fmt_counts(cnt, r["H"]),
                                fmt_counts(cnt, r["S"]), sum(1 for sp in r["outside"] if fam_cnt[f].get(sp, 0))))
            elif not s_any:
                para[f][t][2] += 1
                tcount[t]["mono_paralog_loss"] += 1
                rows_ev.append(("node", t, r["P"], hog, f, "mono_paralog_loss", fmt_counts(cnt, r["H"]),
                                fmt_counts(cnt, r["S"]), sum(1 for sp in r["outside"] if fam_cnt[f].get(sp, 0))))

    # per-family summary
    mono_sp = [sp for sp in kept_species if cen.get(sp) == "monocentric"]
    max_abs = int(cfg["conserved_in_mono"]["max_absent"])
    tier = cfg["candidate_tier"]
    kmin, mmax = int(tier["min_holo_losses"]), int(tier["max_mono_losses"])
    gene_rows, cand_rows = [], []
    for f in sorted(fam_cnt, key=lambda x: (-sum(fam_cnt[x].values()), x)):
        cnt = fam_cnt[f]
        e = ev[f]
        hl = [t for t in T if e[t] == "holo_loss"]
        ml = [t for t in T if e[t] == "mono_loss"]
        st = [t for t in T if e[t] == "stem_loss"]
        n_inf = sum(1 for t in T if e[t] in ("holo_loss", "mono_loss", "kept"))
        ph = [t for t in T if para[f][t][1]]
        pm = [t for t in T if para[f][t][2]]
        mono_present = sum(1 for sp in mono_sp if cnt.get(sp, 0))
        conserved = int(mono_present >= len(mono_sp) - max_abs)
        cand = int(len(hl) >= kmin and len(ml) <= mmax)
        row = [f, sum(cnt.get(sp, 0) for sp in kept_species), sum(1 for sp in kept_species if cnt.get(sp, 0))]
        row += [cnt.get(sp, 0) for sp in kept_species]
        row += [e[t] for t in T]
        row += [len(hl), len(ml), n_inf, len(st), ",".join(hl), ",".join(ml), ",".join(st),
                len(ph), len(pm), ",".join(ph), ",".join(pm), mono_present, conserved, cand]
        gene_rows.append(row)
        if cand:
            members = "|".join(f"{sp}:{','.join(fam_genes[f].get(sp, []))}" for sp in kept_species
                               if fam_genes[f].get(sp))
            cand_rows.append([f, len(hl), ",".join(hl), len(ml), ",".join(ml), n_inf, conserved, members])

    # write
    with open(os.path.join(out, "genes.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["family", "n_genes", "n_species"] + [f"n_{sp}" for sp in kept_species] + [f"ev_{t}" for t in T]
                   + ["k_holo", "k_mono", "n_informative", "k_stem", "holo_lost_in", "mono_lost_in", "stem_lost_in",
                      "k_holo_paralog", "k_mono_paralog", "holo_paralog_in", "mono_paralog_in",
                      "mono_genomes_present", "conserved_in_mono", "candidate"])
        w.writerows(gene_rows)
    with open(os.path.join(out, "events.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["level", "transition", "pair_node", "hog", "family", "event", "holo_genes", "sister_genes",
                    "outside_species_with_family"])
        w.writerows(sorted(rows_ev, key=lambda x: (x[1], x[0], x[5], x[4], x[3])))
    with open(os.path.join(out, "candidates.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["family", "k_holo", "holo_lost_in", "k_mono", "mono_lost_in", "n_informative",
                    "conserved_in_mono", "members"])
        w.writerows(cand_rows)
    cols = ["holo_loss", "mono_loss", "kept", "later_holo", "later_mono", "stem_loss", "not_under_p",
            "under_p_only", "holo_paralog_loss", "mono_paralog_loss", "subhog_under_p_only", "subhog_unmapped",
            "no_subhog_file"]
    with open(os.path.join(out, "transitions.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["transition", "holo", "sister", "pair_node", "stem_sister", "n_informative"] + cols
                   + ["holo_loss_rate", "mono_loss_rate"])
        for t in T:
            r, c = roles[t], tcount[t]
            n_inf = c["holo_loss"] + c["mono_loss"] + c["kept"]
            w.writerow([t, ",".join(sorted(r["H"])), ",".join(sorted(r["S"])), r["P"], ",".join(sorted(r["Q"])),
                        n_inf] + [c[k] for k in cols]
                       + [f"{c['holo_loss'] / n_inf:.5f}" if n_inf else "NA",
                          f"{c['mono_loss'] / n_inf:.5f}" if n_inf else "NA"])
    n_fam = len(fam_cnt)
    n_cand = len(cand_rows)
    n_cons = sum(r[-2] for r in gene_rows)
    say(f"[{name}] {len(T)} transitions ({', '.join(T)}); left out: {', '.join(sorted(excl)) or 'none'}")
    say(f"[{name}] {'transition':<10} {'informative':>11} {'holo_loss':>9} {'mono_loss':>9} {'kept':>7} "
        f"{'stem_loss':>9} {'later_holo':>10} {'holo_para':>9} {'mono_para':>9}")
    for t in T:
        c = tcount[t]
        n_inf = c["holo_loss"] + c["mono_loss"] + c["kept"]
        say(f"[{name}] {t:<10} {n_inf:>11} {c['holo_loss']:>9} {c['mono_loss']:>9} {c['kept']:>7} "
            f"{c['stem_loss']:>9} {c['later_holo']:>10} {c['holo_paralog_loss']:>9} {c['mono_paralog_loss']:>9}"
            + ("   (no sub-HOG file)" if c["no_subhog_file"] else ""))
    k_hist = collections.Counter(len([t for t in T if ev[f][t] == "holo_loss"]) for f in fam_cnt)
    say(f"[{name}] families: {n_fam}; conserved in monocentric genomes (all but <= {max_abs} of {len(mono_sp)}): "
        f"{n_cons}; candidates (>= {kmin} holo losses, <= {mmax} mono): {n_cand}")
    say(f"[{name}] families by number of holo-branch losses: "
        + ", ".join(f"{k}: {k_hist[k]}" for k in sorted(k_hist)))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", required=True)
    ap.add_argument("--orthofinder", help="override the config's OrthoFinder results directory")
    ap.add_argument("--out", help="override the config's output directory")
    ap.add_argument("--roles", help="override the config's roles table (config/gene_scan.csv)")
    a = ap.parse_args()
    cfg = load_config(a.config)
    for k in ("orthofinder", "out", "roles"):
        if getattr(a, k):
            cfg[k] = getattr(a, k)
    res = cfg["orthofinder"]
    os.makedirs(cfg["out"], exist_ok=True)
    lines = []

    def say(s=""):
        print(s, flush=True)
        lines.append(s)

    tree_fn = os.path.join(res, "Species_Tree", "SpeciesTree_rooted_node_labels.txt")
    og_fn = os.path.join(res, "Orthogroups", "Orthogroups.tsv")
    for fn in (tree_fn, og_fn, cfg["roles"]):
        if not os.path.exists(fn):
            sys.exit(f"missing input: {fn}")
    tree = Tree(open(tree_fn).read())
    holo, cen, sister_cfg = read_roles(cfg["roles"])

    say(f"scan_events.py, {__import__('datetime').datetime.now():%Y-%m-%d %H:%M}")
    say(f"config: {a.config}")
    say(f"OrthoFinder results: {res}")
    for fn in (og_fn, tree_fn, cfg["roles"]):
        say(f"  {fn}  md5 {md5(fn)}")
    say(f"species tree ({len(tree.leaves)} species, root {tree.root}): {open(tree_fn).read().strip()}")
    if cfg.get("species_tree"):
        declared, used = all_clades(open(cfg["species_tree"]).read()), all_clades(open(tree_fn).read())
        if declared != used:
            only_d = sorted(sorted(c) for c in declared - used)
            only_u = sorted(sorted(c) for c in used - declared)
            sys.exit(f"OrthoFinder's rooted tree differs from the declared tree {cfg['species_tree']} (did it fall back "
                     f"to its own rooting?). Clades only in the declared tree: {only_d}; only in OrthoFinder's: {only_u}")
        say(f"OrthoFinder's rooted tree has the same clades as the declared tree ({cfg['species_tree']})")

    # families
    species, fam_genes = read_groups(og_fn, 1)
    un = os.path.join(res, "Orthogroups", "Orthogroups_UnassignedGenes.tsv")
    n_un = 0
    if os.path.exists(un):
        sp_un, g_un = read_groups(un, 1)
        n_un = len(g_un)
        fam_genes.update(g_un)
    if set(species) != set(tree.leaves):
        sys.exit(f"species differ between Orthogroups.tsv and the tree: only in table {sorted(set(species) - tree.leaves)}"
                 f"; only in tree {sorted(tree.leaves - set(species))}")
    miss = set(cen) - set(species)
    if miss:
        sys.exit(f"{cfg['roles']} names species OrthoFinder does not have: {sorted(miss)}")
    fam_cnt = {f: {sp: len(g) for sp, g in d.items()} for f, d in fam_genes.items()}
    gene2fam = {(sp, x): f for f, d in fam_genes.items() for sp, genes in d.items() for x in genes}
    say(f"families: {len(fam_genes) - n_un} root HOGs + {n_un} unassigned genes (families of one); "
        f"{len(gene2fam)} genes in {len(species)} species")

    roles_all = transition_roles(tree, holo)
    say("roles per transition (from the tree; config 'mono sister' outside the sister clade counts as outside):")
    for t, r in roles_all.items():
        say(f"  {t}: holo {','.join(sorted(r['H']))} | sister {','.join(sorted(r['S']))} | pair node {r['P']}"
            f" | stem sister {','.join(sorted(r['Q'])) or '-'}")
        extra = sister_cfg.get(t, set()) - r["S"]
        if extra:
            say(f"      note: config calls {', '.join(sorted(extra))} mono sister of {t}; in the tree it is outside"
                f" the pair, so it counts as outside")

    # sub-HOGs at every pair node
    sub_hogs = {}
    for P in sorted({r["P"] for r in roles_all.values()}):
        fn = os.path.join(res, "Phylogenetic_Hierarchical_Orthogroups", f"{P}.tsv")
        if os.path.exists(fn):
            sub_hogs[P] = read_groups(fn, 3)[1]
            say(f"  sub-HOGs at {P}: {len(sub_hogs[P])} ({fn})")
        else:
            say(f"  sub-HOGs at {P}: no file {fn}; paralog-level events skipped there")

    for name, spec in cfg["runs"].items():
        excl = (spec or {}).get("leave_out", []) if isinstance(spec, dict) else []
        run_one(name, excl, cfg, tree, roles_all, cen, fam_genes, fam_cnt, sub_hogs, gene2fam, species, say)

    with open(os.path.join(cfg["out"], "summary_events.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    say(f"written: {cfg['out']}/<run>/genes.tsv, events.tsv, transitions.tsv, candidates.tsv; summary_events.txt")


if __name__ == "__main__":
    main()
