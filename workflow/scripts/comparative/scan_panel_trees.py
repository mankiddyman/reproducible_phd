#!/usr/bin/env python3
"""scan_panel_trees.py -- plan step 5, gene trees for panel genes with paralogs (the user's request of 2026-12-18):
do the sedges lack BUB3.3 itself, and Luzula SGO, or did the panel file a copy under a paralog or miss it?

BUB3.3 is an old paralog of BUB3.1/2 (Neumann 2023 and Kuo 2025 list it in Cuscuta, Ipomoea, Chionographis and
Chamaelirium; Juncus has it); the panel calls it absent from Carex and Rhynchospora (T4), and synteny finds both slots
empty. SGO (Arabidopsis SGO1 and SGO2, one panel gene) is absent from both Luzula (T3), with fragments in both slots.

subcommands, run from the repository root:
  prepare  --config C --diamond D --set NAME=GENE[+GENE...] [--set ...] [--threads N]
           per set: the panel's members of its genes in all genomes (members.tsv; proteins from OrthoFinder's input),
           their 3 best DIAMOND hits in every genome (blastp --very-sensitive, e-value <= 1e-10, >= 30% of the member
           aligned; as scan_gene_trees.py), and the Arabidopsis proteins of its genes (at_panel.faa) as labelled
           references; at most 200 proteins (members and references always, then the best-scoring hits)
           -> <out>/gene_trees/panel_<NAME>/input.faa, labels.tsv; <out>/gene_trees/panel_families.txt
  tree     scan_gene_trees.py tree --family panel_<NAME> (MAFFT L-INS-i, trimAl -automated1, IQ-TREE 3)
  read     --config C
           per set and gene with a holo-branch loss in the final calls (<out>/sets/final_calls.tsv: every holo species
           of the transition 'lost', a monocentric sister 'present'):
             the gene's clade: scan_gene_trees.py's family_clade over the gene's members and Arabidopsis proteins
             outgroup: proteins neither of the gene nor of those holo genomes (another gene of the set, DIAMOND hits);
               without one, the tree cannot place the holo proteins and the loss stays open
             a protein of a holo genome of the loss inside the clade, clade UFBoot >= 95  -> loss rejected
             none inside or next to it, clade UFBoot >= 95 with >= 75% of the members    -> loss holds
             otherwise                                                                    -> open
           and whether DIAMOND found any protein of those genomes at all (none: the proteomes hold no copy of the
           gene's family to place); per Arabidopsis protein, its sister group (e.g. which genomes carry SGO1's or
           SGO2's branch)
           -> <out>/gene_trees/summary_panel_trees.txt, panel_tree_calls.tsv
Standard library and PyYAML; DIAMOND for prepare.
"""
import argparse
import collections
import csv
import os
import re
import subprocess
import sys

import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_orthofinder_runs import run_tables  # noqa: E402
from scan_gene_trees import (EVALUE, MAX_PROTEINS, MIN_QCOV, PROTEINS, TOP_PER_GENOME, UFBOOT_OK, clean,  # noqa: E402
                             family_clade, fmt_support, parse_newick, read_fasta, sister_of, species_codes, support)
from scan_panel import PANEL, read_panel  # noqa: E402
from scan_rbh import read_tsv, write_tsv  # noqa: E402


def parse_sets(items):
    """['BUB3=BUB3.3+BUB3.1/2', 'SGO=SGO'] -> {'BUB3': ['BUB3.3', 'BUB3.1/2'], 'SGO': ['SGO']}"""
    out = collections.OrderedDict()
    for x in items:
        name, _, genes = x.partition("=")
        if not name or not genes:
            sys.exit(f"--set {x}: expected NAME=GENE[+GENE...]")
        out[clean(name)] = [g for g in genes.split("+") if g]
    return out


def read_roles(path):
    """config/gene_scan.csv -> {species: {transition: role word}}: 'holo', 'mono sister' or 'outgroup'"""
    out = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            sp = (r.get("species_id") or "").strip()
            if not sp:
                continue
            ts = (r.get("transition") or "").split()
            per = {}
            for part in (r.get("role") or "").split(";"):
                m = re.match(r"\s*([^()]+?)\s*(?:\(([^)]*)\))?\s*$", part)
                if not m:
                    continue
                word, only = m.group(1).strip(), (m.group(2) or "").split()
                for t in (only or ts):
                    per[t] = word
            out[sp] = per
    return out


def holo_losses(final_rows, roles, genes):
    """-> {gene: [(transition, [holo species])]} where every holo species of the transition is 'lost' and a mono
    sister 'present'"""
    fin = {(r["species"], r["unit"]): r["final"] for r in final_rows}
    trans = sorted({t for per in roles.values() for t in per})
    out = collections.defaultdict(list)
    for u in genes:
        for t in trans:
            holo = [sp for sp, per in roles.items() if per.get(t) == "holo" and (sp, u) in fin]
            sis = [sp for sp, per in roles.items() if per.get(t) == "mono sister" and (sp, u) in fin]
            if holo and all(fin[(sp, u)] == "lost" for sp in holo) and any(fin[(sp, u)] == "present" for sp in sis):
                out[u].append((t, holo))
    return out


def load_cfg(path):
    with open(path) as fh:
        cfg = yaml.safe_load(fh)
    for k in ("orthofinder", "roles", "out"):
        if k not in cfg:
            sys.exit(f"{path}: missing key {k}")
    return cfg


def cmd_prepare(a, cfg, gt, say):
    sets = parse_sets(a.set)
    pdir = os.path.join(cfg["out"], "panel")
    members = read_tsv(os.path.join(pdir, "members.tsv"))
    units, agi_unit = read_panel(a.panel)
    species, groups, g2f = run_tables(cfg["orthofinder"])
    at = read_fasta(os.path.join(pdir, "at_panel.faa"))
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
    code = species_codes(species)
    keep = []
    say(f"scan_panel_trees.py prepare: {len(sets)} sets ({'; '.join(k + ' = ' + ' + '.join(v) for k, v in sets.items())})")
    for name, genes in sets.items():
        for g in genes:
            if g not in units:
                sys.exit(f"set {name}: {g} is not a gene of {a.panel}")
        mem = [(r["species"], r["gene"], r["unit"]) for r in members if r["unit"] in genes]
        if not mem:
            say(f"  {name}: no members of {' + '.join(genes)} in members.tsv; no tree")
            continue
        want = collections.defaultdict(set)
        for sp, g, _ in mem:
            want[sp].add(g)
        seq = {sp: read_fasta(PROTEINS.format(sp=sp), ids) for sp, ids in want.items()}
        d = os.path.join(gt, f"panel_{name}")
        os.makedirs(d, exist_ok=True)
        qf, hits = os.path.join(d, "queries.faa"), os.path.join(d, "hits.tsv")
        with open(qf, "w") as fh:
            for sp, g, u in mem:
                if g in seq.get(sp, {}):
                    fh.write(f">{sp}|{g}\n{seq[sp][g]}\n")
        subprocess.run([a.diamond, "blastp", "-q", qf, "-d", db, "-o", hits, "--very-sensitive", "-k", "1000", "-e",
                        EVALUE, "-p", str(a.threads), "--quiet", "--outfmt", "6", "qseqid", "sseqid", "bitscore",
                        "qcovhsp"], check=True)
        best, taken = {}, collections.defaultdict(lambda: collections.defaultdict(list))
        with open(hits) as fh:
            for line in fh:
                q, s, bs, cov = line.rstrip("\n").split("\t")[:4]
                if float(cov) < MIN_QCOV:
                    continue
                sp, g = s.split("|", 1)
                lst = taken[q][sp]
                if g not in lst:
                    if len(lst) >= TOP_PER_GENOME:
                        continue
                    lst.append(g)
                best[(sp, g)] = max(best.get((sp, g), 0.0), float(bs))
        mset = {(sp, g): u for sp, g, u in mem}
        extra = sorted((k for k in best if k not in mset), key=lambda k: (-best[k], k))
        refs = [(agi, agi_unit[agi]) for agi in sorted(agi_unit) if agi_unit[agi] in genes and f"AT|{agi}" in at]
        chosen = sorted(mset) + extra[:max(0, MAX_PROTEINS - len(mset) - len(refs))]
        need = collections.defaultdict(set)
        for sp, g in chosen:
            if g not in seq.get(sp, {}):
                need[sp].add(g)
        for sp, ids in need.items():
            seq.setdefault(sp, {}).update(read_fasta(PROTEINS.format(sp=sp), ids))
        rows, lost = [], []
        with open(os.path.join(d, "input.faa"), "w") as fh:
            for sp, g in chosen:
                s = seq.get(sp, {}).get(g)
                if not s:
                    lost.append(f"{sp} {g}")
                    continue
                u = mset.get((sp, g), "")
                lab = f"{code[sp]}__{clean(g)}__{clean(u) if u else 'nb'}"
                fh.write(f">{lab}\n{s}\n")
                rows.append([lab, sp, g, g2f.get((sp, g), "none"), "member" if u else "neighbour", u])
            for agi, u in refs:
                nm = units[u]["names"][units[u]["agis"].index(agi)]
                lab = f"Ath__{clean(nm)}__{clean(u)}"
                fh.write(f">{lab}\n{at['AT|' + agi]}\n")
                rows.append([lab, "Arabidopsis_thaliana", agi, nm, "arabidopsis", u])
        write_tsv(os.path.join(d, "labels.tsv"), ["label", "species", "gene", "family", "role", "unit"], rows)
        roles = collections.Counter(r[4] for r in rows)
        hit_sp = collections.Counter(sp for sp, _ in extra)
        say(f"  {name}: {len(rows)} proteins: {roles['member']} members of {' + '.join(genes)} in "
            f"{len({r[1] for r in rows if r[4] == 'member'})} genomes, {roles['arabidopsis']} Arabidopsis, "
            f"{roles['neighbour']} DIAMOND hits (of {len(extra)} found, in {len(hit_sp)} genomes)"
            + (f"; not in the proteomes: {', '.join(lost)}" if lost else ""))
        if len(rows) >= 4:
            keep.append(f"panel_{name}")
    with open(os.path.join(gt, "panel_families.txt"), "w") as fh:
        fh.write("".join(f + "\n" for f in keep))
    say(f"written: {gt}/panel_families.txt ({len(keep)} trees to build), panel_<set>/input.faa and labels.tsv")


def cmd_read(a, cfg, gt, say):
    fams = [x.strip() for x in open(os.path.join(gt, "panel_families.txt")) if x.strip()]
    fp = os.path.join(cfg["out"], "sets", "final_calls.tsv")
    if not os.path.exists(fp):
        sys.exit(f"{fp} missing: run scan_sets.py first")
    final = read_tsv(fp)
    roles = read_roles(cfg["roles"])
    say(f"scan_panel_trees.py read: {len(fams)} trees; a loss is rejected when a protein of that genome sits in the "
        f"gene's clade with ultrafast bootstrap >= {UFBOOT_OK:g}")
    out_rows = []
    for f in fams:
        d = os.path.join(gt, f)
        tf = os.path.join(d, f + ".treefile")
        lab = {r["label"]: r for r in read_tsv(os.path.join(d, "labels.tsv"))}
        genes = sorted({r["unit"] for r in lab.values() if r["unit"]})
        if not os.path.exists(tf):
            say(f"{f}: no tree ({tf} missing)")
            continue
        root, order = parse_newick(open(tf).read())
        leaf = {n.name: n for n in order if not n.children}
        miss = [x for x in leaf if x not in lab]
        if miss:
            say(f"{f}: {len(miss)} tree labels not in labels.tsv (e.g. {miss[0]}); skipped")
            continue
        model = ""
        iq = os.path.join(d, f + ".iqtree")
        if os.path.exists(iq):
            for line in open(iq):
                if line.startswith("Best-fit model according to BIC:"):
                    model = line.split(":", 1)[1].strip()
        n_gen = len({lab[x]["species"] for x in leaf})
        say("")
        say(f"{f}: {len(leaf)} proteins from {n_gen} genomes (incl. Arabidopsis), model {model or '?'}")
        losses = holo_losses(final, roles, genes)
        for u in genes:
            U = frozenset(x for x in leaf if lab[x]["unit"] == u)
            M = frozenset(x for x in U if lab[x]["role"] == "member")
            side, edge = family_clade(root, order, U)
            sup = support(edge.name) if edge is not None and edge.children else (None, None)
            strong = sup[1] is not None and sup[1] >= UFBOOT_OK
            ok_clade = strong and len(M & side) >= 0.75 * max(1, len(M))
            others_in = sorted(side - U)
            say(f"  {u}: clade of {len(side)} proteins, {len(M & side)} of {len(M)} members and "
                f"{len(U - M)} Arabidopsis, support {fmt_support(sup)}; other proteins inside: "
                + (", ".join(f"{lab[x]['species']} {lab[x]['gene']} ({lab[x]['unit'] or lab[x]['family']})"
                             for x in others_in) or "none"))
            rooted = edge if edge is not None else root.children[0]

            def sister(x):
                sis, slab = sister_of(leaf[x], rooted)
                return sis, support(slab), collections.Counter(f"{lab[y]['family']} {y.split('__', 1)[0]}"
                                                               for y in sis)

            def fmt_sis(si):
                return (", ".join(f"{k} x{v}" for k, v in si[2].most_common(8))
                        + (" ..." if len(si[2]) > 8 else "") + f" (support {fmt_support(si[1])})")
            for x in sorted(U - M):
                say(f"    Arabidopsis {lab[x]['family']}: sister group {fmt_sis(sister(x))}")
            out_m = sorted(M - side)
            for x in out_m[:8]:
                say(f"    member outside the clade: {lab[x]['species']} {lab[x]['gene']}; sister group "
                    f"{fmt_sis(sister(x))}")
            for t, holo in losses.get(u, []):
                hs = set(holo)
                outgroup = [x for x in leaf if x not in U and lab[x]["species"] not in hs
                            and lab[x]["species"] != "Arabidopsis_thaliana"]
                hp = [x for x in leaf if lab[x]["species"] in hs]
                inside = [x for x in hp if x in side]
                sis = {x: sister(x) for x in hp} if outgroup else {}
                near = [x for x in hp if x not in inside and outgroup and any(lab[y]["unit"] == u for y in sis[x][0])]
                if not hp:
                    v, why = "loss holds", (f"no protein of {', '.join(holo)} is similar enough to the members to be a "
                                            "DIAMOND hit (e <= 1e-10, >= 30% aligned): their proteomes hold no copy "
                                            f"of {u}'s family to place")
                elif not outgroup:
                    v, why = "open", "no outgroup in the tree, so it cannot place the holo proteins"
                elif inside and strong:
                    v, why = "loss rejected", (", ".join(f"{lab[x]['species']} {lab[x]['gene']}" for x in inside)
                                               + f" sits in {u}'s clade (support {fmt_support(sup)})")
                elif inside or near:
                    v = "open"
                    why = (", ".join(f"{lab[x]['species']} {lab[x]['gene']}" for x in inside + near)
                           + (f" sits in {u}'s clade, but its support is low ({fmt_support(sup)})" if inside else
                              f" has {u} proteins in its sister group"))
                elif ok_clade:
                    v, why = "loss holds", (f"none of the {len(hp)} proteins of {', '.join(holo)} sits in or next to "
                                            f"{u}'s clade, which is supported ({fmt_support(sup)}, {len(M & side)} of "
                                            f"{len(M)} members)")
                else:
                    v, why = "open", (f"no protein of {', '.join(holo)} sits in or next to {u}'s clade, but that "
                                      f"clade is weak ({fmt_support(sup)}, {len(M & side)} of {len(M)} members)")
                say(f"    {t} holo loss ({', '.join(holo)}): {v}; {why}")
                for x in hp:
                    say(f"      {lab[x]['species']} {lab[x]['gene']} ({lab[x]['unit'] or 'not a member'}, family "
                        f"{lab[x]['family']}): {'inside' if x in side else 'outside'} {u}'s clade"
                        + (f"; sister group {fmt_sis(sis[x])}" if outgroup else ""))
                out_rows.append([f, u, t, ",".join(holo), v, why])
            if not losses.get(u):
                say(f"    no holo-branch loss of {u} in the final calls")
    write_tsv(os.path.join(gt, "panel_tree_calls.tsv"), ["tree", "gene", "transition", "holo_species", "verdict",
                                                         "reason"], out_rows)
    say(f"written: {gt}/summary_panel_trees.txt, panel_tree_calls.tsv")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=["prepare", "read"])
    ap.add_argument("--config", required=True)
    ap.add_argument("--panel", default=PANEL)
    ap.add_argument("--diamond")
    ap.add_argument("--set", action="append", default=[])
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()
    cfg = load_cfg(a.config)
    gt = os.path.join(cfg["out"], "gene_trees")
    os.makedirs(gt, exist_ok=True)
    lines = []

    def say(s=""):
        print(s, flush=True)
        lines.append(s)
    if a.cmd == "prepare":
        if not a.diamond or not a.set:
            sys.exit("prepare needs --diamond and at least one --set NAME=GENE[+GENE...]")
        cmd_prepare(a, cfg, gt, say)
        with open(os.path.join(gt, "panel_prepare.log"), "w") as fh:
            fh.write("\n".join(lines) + "\n")
    else:
        cmd_read(a, cfg, gt, say)
        with open(os.path.join(gt, "summary_panel_trees.txt"), "w") as fh:
            fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
