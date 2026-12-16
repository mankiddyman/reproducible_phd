#!/usr/bin/env python3
"""check_species_tree.py -- does the rooted species tree that OrthoFinder wrote have exactly the clades of the
declared tree? Rule scan_orthofinder (workflow/rules/gene_scan.smk) runs it after OrthoFinder's second job.

Why: OrthoFinder 3.1.5 ignores -s when it restarts from gene trees with -fgt. It takes its own unrooted species tree
as the rooted one, skips STRIDE, and its log still says the run completed. That happened to the gene scan's first
run (2026-12-15; found by scan_events.py's tree check on 2026-12-16) and was reproduced on OrthoFinder's example data.

Node labels and branch lengths are ignored: the check compares which species group together, with the root where
the declared tree puts it.

usage: python3 check_species_tree.py <declared tree> <Species_Tree/SpeciesTree_rooted_node_labels.txt>
  exit 0  the same rooted clades (one line)
  exit 1  different: how many branches meet at the written tree's top (3 = an unrooted tree), the branches the two
          trees disagree on once the root is ignored, and the rooted clades found in only one of them
  exit 2  a file is missing or unreadable, the declared tree is not rooted, or the trees hold different species
Standard library only: it runs in OrthoFinder's conda environment.
"""
import sys


def parse(nwk):
    """Newick text -> (clades, species, branches at the top). Clades are frozensets of species names, the whole tree
    included; names are as OrthoFinder writes them (no quotes, no spaces)."""
    s = nwk.strip().rstrip(";").strip()
    if not s.startswith("("):
        raise ValueError("not a tree in Newick format")
    stack, clades, names, top = [[]], [], [], 0
    i = 0
    while i < len(s):
        c = s[i]
        if c == "(":
            stack.append([])
            i += 1
        elif c == ",":
            i += 1
        elif c == ")":
            if len(stack) < 2:
                raise ValueError("unbalanced parentheses")
            kids = stack.pop()
            clade = frozenset().union(*kids)
            clades.append(clade)
            stack[-1].append(clade)
            top = len(kids)                              # the last group closed is the top of the tree
            i += 1
            while i < len(s) and s[i] not in ",()":      # node label and branch length
                i += 1
        else:
            j = i
            while j < len(s) and s[j] not in ",():":
                j += 1
            name = s[i:j].strip()
            if name:
                stack[-1].append(frozenset([name]))
                names.append(name)
            i = j
            while i < len(s) and s[i] not in ",()":      # branch length
                i += 1
    if len(stack) != 1 or len(stack[0]) != 1:
        raise ValueError("unbalanced parentheses")
    if len(set(names)) != len(names):
        raise ValueError("a species name occurs twice")
    return clades, frozenset(names), top


def unrooted_splits(clades, species):
    """Internal branches of the tree with its root ignored: each as the side that lacks a fixed reference species."""
    ref = min(species)
    out = set()
    for c in clades:
        if 2 <= len(c) <= len(species) - 2:
            out.add(c if ref not in c else species - c)
    return out


def show(clade):
    return "{" + ", ".join(sorted(clade)) + "}"


def main(argv):
    if len(argv) != 3:
        print(__doc__.split("\n\n")[-1].split("\n")[0])
        return 2
    trees = []
    for fn in argv[1:]:
        try:
            with open(fn) as fh:
                trees.append(parse(fh.read()))
        except (OSError, ValueError) as err:
            print(f"check_species_tree: cannot read {fn}: {err}")
            return 2
    (cd, sp_d, top_d), (cw, sp_w, top_w) = trees
    if top_d != 2:
        print(f"check_species_tree: the declared tree {argv[1]} is not rooted ({top_d} branches at its top)")
        return 2
    if sp_d != sp_w:
        print(f"check_species_tree: the trees hold different species; only in the declared tree: "
              f"{sorted(sp_d - sp_w)}; only in {argv[2]}: {sorted(sp_w - sp_d)}")
        return 2
    n = len(sp_d)
    rd = {c for c in cd if 1 < len(c) < n}
    rw = {c for c in cw if 1 < len(c) < n}
    if rd == rw and top_w == 2:
        root = sorted((c for c in cd if len(c) < n and (sp_d - c) in rd | {frozenset([x]) for x in sp_d}),
                      key=len)
        print(f"species tree OK: {argv[2]} has the {len(rd)} rooted clades of the declared tree {argv[1]} "
              f"({n} species; root between {len(root[0])} and {n - len(root[0])} species)")
        return 0
    print(f"species tree DIFFERS: {argv[2]} is not the declared tree {argv[1]} ({n} species)")
    if top_w != 2:
        print(f"  {top_w} branches meet at its top: it is an unrooted tree written from an arbitrary node, "
              f"not a rooted one")
    ud, uw = unrooted_splits(cd, sp_d), unrooted_splits(cw, sp_w)
    print(f"  with the root ignored: {len(ud & uw)} of {len(ud)} internal branches shared")
    for x in sorted(ud - uw, key=lambda c: (len(c), sorted(c))):
        print(f"    only in the declared tree: {show(x)} | {show(sp_d - x)}")
    for x in sorted(uw - ud, key=lambda c: (len(c), sorted(c))):
        print(f"    only in the written tree:  {show(x)} | {show(sp_d - x)}")
    print(f"  rooted clades only in the declared tree: {len(rd - rw)}; only in the written tree: {len(rw - rd)}")
    for x in sorted(rd - rw, key=lambda c: (len(c), sorted(c))):
        print(f"    declared only: {show(x)}")
    for x in sorted(rw - rd, key=lambda c: (len(c), sorted(c))):
        print(f"    written only:  {show(x)}")
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
