#!/usr/bin/env python3
"""test_plot_panel_trees.py -- plot_panel_trees.py on synthetic panel trees with planted answers.

Data, in scan_panel_trees.py's layout (gene_trees/panel_<SET>/panel_<SET>.treefile and labels.tsv; unrooted newick
with SH-aLRT/UFBoot labels and IQ-TREE's root inside another clade), with a roles table and final calls:
  BUB3 (73 proteins): a BUB3.3 clade of 21 without the two sedges, a BUB3.1/2 clade of 30 with them, neighbour
       families with more sedge proteins; final calls: BUB3.3 lost in Carex and Rhynchospora, present in Juncus (T4)
  SGO (46 proteins): an SGO clade of 41 whose members sit among a second family (OGX), a pure SGO subclade of 11
       (9 members, Arabidopsis SGO1 and SGO2), two Luzula proteins of OGX inside as sisters, 5 outside;
       final calls: SGO lost in both Luzula, present in Juncus (T3)
Checks:
  1. rerooting on every branch of both trees keeps every split with its support label, and the total length
  2. a tree whose root has two children reroots too, keeping its leaves and total length
  3. each tree is rooted on the branch above the tested gene's clade: that clade is a child of the root
  4. BUB3: none of the sedge proteins inside BUB3.3's clade, as the summary says
  5. SGO: the two Luzula proteins of OGX inside SGO's clade as sisters, no other Luzula protein inside, as the
     summary says
  6. SGO: the largest SGO-only clade is the planted 11 of 28
  7. the figure is written, its height grows with the largest tree
  8. --positions: the tested proteins carry their planted sequence and position from the GFF3s (one genome named by
     its transcripts only)
  9. --report: the proteins of a reported genome are placed, untested or not
 10. root-to-tip: the two Luzula proteins, planted on a long branch, rank 1 and 2 in SGO's clade
usage: python3 test_plot_panel_trees.py [--keep DIR] [--seed S]
"""
import argparse
import os
import random
import shutil
import struct
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from plot_panel_trees import preorder, reroot, splits  # noqa: E402
from scan_gene_trees import parse_newick, species_codes  # noqa: E402

SPECIES = ["Chionographis_japonica", "Chamaelirium_luteum", "Oryza_sativa", "Juncus_effusus", "Luzula_sylvatica",
           "Luzula_pallescens", "Carex_sylvatica", "Rhynchospora_breviuscula", "Fragaria_vesca_T2T", "Morus_alba",
           "Morus_notabilis", "Nepenthes_gracilis", "Dionaea_muscipula", "Drosera_regia", "Drosera_capensis",
           "Drosera_binata", "Drosera_paradoxa", "Drosera_scorpioides", "Ipomoea_cairica", "Cuscuta_campestris",
           "Cuscuta_epithymum"]
ROLES = [("Chionographis_japonica", "T2", "holo"), ("Chamaelirium_luteum", "T2", "mono sister"),
         ("Oryza_sativa", "T2 T3 T4", "outgroup"), ("Juncus_effusus", "T3 T4", "mono sister"),
         ("Luzula_sylvatica", "T3", "holo"), ("Luzula_pallescens", "T3", "holo"), ("Carex_sylvatica", "T4", "holo"),
         ("Rhynchospora_breviuscula", "T4", "holo"), ("Fragaria_vesca_T2T", "T5", "outgroup"),
         ("Morus_alba", "T5", "mono sister"), ("Morus_notabilis", "T5", "holo"), ("Nepenthes_gracilis", "T6 T7",
                                                                                  "outgroup"),
         ("Dionaea_muscipula", "T6", "mono sister"), ("Drosera_regia", "T6", "holo"),
         ("Drosera_capensis", "T6 T7", "outgroup"), ("Drosera_binata", "T6 T7", "mono sister (T7); outgroup (T6)"),
         ("Drosera_paradoxa", "T7", "holo"), ("Drosera_scorpioides", "T7", "holo"),
         ("Ipomoea_cairica", "T8", "outgroup"), ("Cuscuta_campestris", "T8", "mono sister"),
         ("Cuscuta_epithymum", "T8", "holo")]
SEDGES = ["Carex_sylvatica", "Rhynchospora_breviuscula"]
LUZ = ["Luzula_sylvatica", "Luzula_pallescens"]

results = []


def check(ok, msg):
    results.append(bool(ok))
    print(("PASS  " if ok else "FAIL  ") + msg, flush=True)


class Maker:
    def __init__(self, rng):
        self.rng, self.code, self.rows, self.n = rng, species_codes(SPECIES), [], 0

    def leaf(self, sp, unit="", family="", role=None, ath=None):
        self.n += 1
        if ath:
            lab = f"Ath__{ath}__{unit}"
            self.rows.append([lab, "Arabidopsis_thaliana", f"AT{self.n}G{self.n:05d}", ath, "arabidopsis", unit])
        else:
            g = f"chr{self.rng.randint(1, 12)}-g{self.n}"
            role = role or ("member" if unit else "neighbour")
            lab = f"{self.code[sp]}__{g}__{unit if unit else 'nb'}"
            self.rows.append([lab, sp, g, family, role, unit])
        return f"{lab}:{self.rng.uniform(0.02, 0.4):.4f}"

    def sup(self, high=False):
        if high:
            return f"{self.rng.uniform(97, 100):.1f}/{self.rng.choice([99, 100])}"
        return f"{self.rng.uniform(20, 100):.1f}/{self.rng.randint(30, 100)}"

    def join(self, items, label=None):
        """random binary clade over newick items -> one item; label for the clade's own branch"""
        items = list(items)
        while len(items) > 1:
            i, j = sorted(self.rng.sample(range(len(items)), 2))
            b = items.pop(j)
            a = items.pop(i)
            items.append(f"({a},{b}){self.sup()}:{self.rng.uniform(0.01, 0.2):.4f}")
        it = items[0]
        if label is not None and it.startswith("("):
            head, _, tail = it.rpartition(")")
            it = head + ")" + label + ":" + tail.split(":", 1)[1]
        return it


def bub3(m):
    others = [s for s in SPECIES if s not in SEDGES]
    b33 = [m.leaf(s, "BUB3.3", "OG0011668") for s in others] + [m.leaf("Cuscuta_campestris", "BUB3.3", "OG0011668")]
    b33.append(m.leaf(None, "BUB3.3", ath="BUB3.3"))
    b12 = [m.leaf(s, "BUB3.1/2", "OG0005785") for s in SPECIES]
    b12 += [m.leaf(s, "BUB3.1/2", "OG0005785") for s in ["Cuscuta_campestris", "Cuscuta_campestris",
                                                          "Cuscuta_campestris", "Drosera_capensis",
                                                          "Drosera_regia", "Ipomoea_cairica", "Morus_alba"]]
    b12 += [m.leaf(None, "BUB3.1/2", ath="BUB3.1"), m.leaf(None, "BUB3.1/2", ath="BUB3.2")]
    n1 = [m.leaf(s, family="OG0003811") for s in SEDGES * 3 + ["Juncus_effusus"] * 2 + ["Oryza_sativa"] * 2
          + LUZ]
    n2 = [m.leaf(s, family="OG0021492") for s in SEDGES]
    n3 = [m.leaf(s, family="OG0009" + str(k)) for k, s in enumerate(m.rng.sample(SPECIES, 10))]
    A = m.join(b33, m.sup(True))
    B = m.join(b12, "94.8/91")
    X = m.join([A, B], m.sup())
    return f"({X},{m.join(n1 + n2, m.sup())},{m.join(n3, m.sup())});", len(b33), len(b12)


def sgo(m):
    pool = [s for s in SPECIES if s not in LUZ]
    s1 = [m.leaf(s, "SGO", "OG0002222") for s in pool[:9]]
    s1.append(m.join([m.leaf(None, "SGO", ath="SGO1"), m.leaf(None, "SGO", ath="SGO2")], "99.6/100"))
    S1 = m.join(s1, m.sup(True))
    pairs = [f"({m.leaf(pool[(9 + k) % len(pool)], 'SGO', 'OG0002222')},"
             f"{m.leaf(m.rng.choice(pool), family='OGX')}){m.sup()}:0.05" for k in range(11)]
    lone = [m.leaf(pool[(3 + k) % len(pool)], "SGO", "OG0002222") for k in range(6)]
    luz = f"({m.leaf(LUZ[0], family='OGX')},{m.leaf(LUZ[1], family='OGX')})100/100:2.5"   # a long branch
    first = f"({S1},{pairs[0]}){m.sup()}:0.05"      # S1's sister holds an OGX protein: S1 stays the largest pure clade
    mixed = pairs[1:] + lone + [luz]
    m.rng.shuffle(mixed)
    SG = m.join([first] + mixed, "97.5/99")
    out = [m.leaf(s, family="OGY") for s in m.rng.sample(SPECIES, 5)]
    return f"({SG},{m.join(out[:3], m.sup())},{m.join(out[3:], m.sup())});"


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text)


def build(root_dir, seed):
    rng = random.Random(seed)
    A = os.path.join(root_dir, "analysis")
    gt = os.path.join(A, "gene_trees")
    write(os.path.join(root_dir, "cfg.yaml"), f"orthofinder: none\nroles: {root_dir}/roles.csv\nout: {A}\n")
    write(os.path.join(root_dir, "roles.csv"), "species_id,transition,role\n"
          + "".join(f"{s},{t},{r}\n" for s, t, r in ROLES))
    fin = ["species\tunit\tfinal"]
    for s in SPECIES:
        fin.append(f"{s}\tBUB3.3\t{'lost' if s in SEDGES else 'present'}")
        fin.append(f"{s}\tBUB3.1/2\tpresent")
        fin.append(f"{s}\tSGO\t{'lost' if s in LUZ else 'present'}")
    write(os.path.join(A, "sets", "final_calls.tsv"), "\n".join(fin) + "\n")
    trees = {}
    for name, fn in (("panel_BUB3", bub3), ("panel_SGO", sgo)):
        m = Maker(rng)
        res = fn(m)
        nwk = res[0] if isinstance(res, tuple) else res
        d = os.path.join(gt, name)
        write(os.path.join(d, name + ".treefile"), nwk + "\n")
        write(os.path.join(d, "labels.tsv"), "label\tspecies\tgene\tfamily\trole\tunit\n"
              + "".join("\t".join(r) + "\n" for r in m.rows))
        trees[name] = (nwk, {r[0]: r for r in m.rows})
    write(os.path.join(gt, "panel_families.txt"), "panel_BUB3\npanel_SGO\n")
    # GFF3s: every gene at a planted place; Luzula_pallescens named by its transcripts only (gene IDs differ)
    planted = {}
    for name, (_, labs) in trees.items():
        for lab, r in labs.items():
            if r[1] == "Arabidopsis_thaliana":
                continue
            planted[(r[1], r[2])] = (f"chr{rng.randint(1, 9)}_hap1", rng.randint(1000, 60000000))
    by_sp = {}
    for (sp, g), (c, st) in planted.items():
        by_sp.setdefault(sp, []).append((g, c, st))
    for sp, lst in by_sp.items():
        lines = ["##gff-version 3"]
        for g, c, st in lst:
            gid = f"{g}_gene" if sp == "Luzula_pallescens" else g
            mid = g if sp == "Luzula_pallescens" else f"{g}.t1"
            lines.append(f"{c}\tANNEVO\tgene\t{st}\t{st + 900}\t.\t+\t.\tID={gid}")
            lines.append(f"{c}\tANNEVO\tmRNA\t{st}\t{st + 900}\t.\t+\t.\tID={mid};Parent={gid}")
        write(os.path.join(root_dir, "results", sp, "annotation", "final", f"{sp}.final.gff3"), "\n".join(lines) + "\n")
    return A, gt, trees, planted


def png_size(path):
    with open(path, "rb") as fh:
        head = fh.read(24)
    return struct.unpack(">II", head[16:24])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--keep", default="")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    tmp = a.keep or tempfile.mkdtemp(prefix="test_plot_panel_trees_")
    os.makedirs(tmp, exist_ok=True)
    A, gt, trees, planted = build(tmp, a.seed)

    # 1-2: rerooting
    bad, n_tried = [], 0
    for name, (nwk, _) in trees.items():
        r0, o0 = parse_newick(nwk)
        s0 = splits(r0, o0)
        L0 = sum(n.length or 0.0 for n in o0 if n.parent is not None)
        for node in [n for n in o0 if n.parent is not None]:
            r1, o1 = reroot(r0, o0, node)
            n_tried += 1
            L1 = sum(n.length or 0.0 for n in o1 if n.parent is not None)
            if splits(r1, o1) != s0 or abs(L1 - L0) > 1e-9 or r1.leaves != r0.leaves:
                bad.append(f"{name} on {node.name or 'an unnamed branch'}")
    check(not bad, f"rerooting on all {n_tried} branches keeps splits, support labels and total length"
          + (f"; broken: {bad[:3]}" if bad else ""))
    rr, ro = parse_newick("((a:1,b:1)90/95:0.5,((c:1,d:1)80/85:0.2,e:1)70/75:0.5);")
    node = next(n for n in ro if n.name == "80/85")
    r2, o2 = reroot(rr, ro, node)
    L_in = sum(n.length or 0.0 for n in ro if n.parent is not None)
    L_out = sum(n.length or 0.0 for n in o2 if n.parent is not None)
    check(r2.leaves == rr.leaves and abs(L_in - L_out) < 1e-9 and all(len(n.children) != 1 for n in o2),
          "a root with two children reroots, keeping leaves and length, with no one-child node left")

    # run the script
    env = dict(os.environ, MPLBACKEND="Agg")
    p = subprocess.run([sys.executable, os.path.join(HERE, "plot_panel_trees.py"), "--config",
                        os.path.join(tmp, "cfg.yaml"), "--positions", "--report", "Drosera_binata"],
                       capture_output=True, text=True, env=env, cwd=tmp)
    out = p.stdout + p.stderr
    check(p.returncode == 0, f"plot_panel_trees.py exits 0 (exit {p.returncode})"
          + ("" if p.returncode == 0 else "\n" + out[-2000:]))
    summ = open(os.path.join(gt, "panel_trees.txt")).read() if os.path.exists(os.path.join(gt, "panel_trees.txt")) \
        else ""

    # 3: rooted on the tested gene's clade
    sys.path.insert(0, HERE)
    import plot_panel_trees as P
    from scan_panel_trees import read_roles
    from scan_rbh import read_tsv
    roles = read_roles(os.path.join(tmp, "roles.csv"))
    final = read_tsv(os.path.join(A, "sets", "final_calls.tsv"))
    ok3 = []
    got = {}
    for name in trees:
        t = P.analyse(name, os.path.join(gt, name), final, roles, lambda s: None)
        got[name] = t
        lab = t["lab"]
        anchor = t["anchor"]
        U = frozenset(x for x in t["root"].leaves if lab[x]["unit"] == anchor)
        r0, o0 = parse_newick(trees[name][0])
        side0, _ = P.family_clade(r0, o0, U)
        ok3.append(any(c.leaves == side0 for c in t["root"].children))
    check(all(ok3), f"each tree rooted on the branch above its tested gene's clade ({sum(ok3)} of {len(ok3)})")

    # 4: BUB3
    tb = got["panel_BUB3"]
    side = next(s for u, s, _ in tb["clades"] if u == "BUB3.3")
    sed = [x for x in tb["root"].leaves if tb["lab"][x]["species"] in SEDGES]
    n_in = sum(1 for x in sed if x in side)
    want = f"tested: BUB3.3 lost at T4 (Carex_sylvatica, Rhynchospora_breviuscula): 0 of their {len(sed)} proteins"
    check(n_in == 0 and want in summ, f"BUB3: no sedge protein inside BUB3.3's clade (0 of {len(sed)}), as the summary "
          "says" + ("" if want in summ else f"; summary lacks: {want}"))

    # 5: SGO
    ts = got["panel_SGO"]
    side = next(s for u, s, _ in ts["clades"] if u == "SGO")
    lz = [x for x in ts["root"].leaves if ts["lab"][x]["species"] in LUZ]
    leaf = {n.name: n for n in preorder(ts["root"]) if not n.children}
    lzx = [x for x in lz if ts["lab"][x]["family"] == "OGX"]
    sisters = len(lzx) == 2 and leaf[lzx[0]].parent is leaf[lzx[1]].parent
    want = (f"tested: SGO lost at T3 (Luzula_sylvatica, Luzula_pallescens): 2 of their {len(lz)} proteins inside "
            "SGO's clade (OGX x2)")
    check(all(x in side for x in lzx) and sum(1 for x in lz if x in side) == 2 and sisters and want in summ,
          "SGO: both Luzula proteins inside SGO's clade, family OGX, sisters, as the summary says"
          + ("" if want in summ else f"; summary lacks: {want}"))

    # 6: pure clade
    want = "largest clade of SGO proteins only: 11 of 28 (other proteins sit among SGO's)"
    check(want in summ, f"SGO: the largest SGO-only clade is the planted 11 of 28" + ("" if want in summ else
                                                                                      f"; summary lacks: {want}"))

    # 7: figure
    png = os.path.join(gt, "panel_trees.png")
    if os.path.exists(png):
        w, h = png_size(png)
        nmax = max(len(parse_newick(nwk)[0].leaves) for nwk, _ in trees.values())
        exp_h = (nmax * P.TIP_IN + 2.6) * 200
        check(abs(h - exp_h) <= 2 and w > h * 0.9, f"figure written, {w} x {h} px (height {exp_h:.0f} expected)")
    else:
        check(False, "figure written")
    # 8: positions
    lzr = [(r[1], r[2]) for r in trees["panel_SGO"][1].values() if r[1] in LUZ and r[3] == "OGX"]
    want = [f"{sp} {g} {planted[(sp, g)][0]}:{planted[(sp, g)][1] / 1e6:.2f}Mb" for sp, g in lzr]
    check(len(want) == 2 and all(w in summ for w in want), "--positions: the tested Luzula proteins carry their planted "
          "places, one genome named by its transcripts only" + ("" if all(w in summ for w in want) else f"; lacks {want}"))
    # 9: report
    nb = sum(1 for r in trees["panel_BUB3"][1].values() if r[1] == "Drosera_binata")
    blines = [x for x in summ.split("panel_SGO")[0].splitlines() if x.strip().startswith("Drosera_binata ")]
    check("reported genomes (Drosera_binata), placed against BUB3.3's clade" in summ and len(blines) == nb,
          f"--report: the {nb} D. binata proteins of the BUB3 tree are placed ({len(blines)} lines)")
    # 10: root-to-tip
    llines = [x for x in summ.split("panel_SGO")[1].splitlines() if x.strip().startswith(("Luzula_sylvatica",
                                                                                         "Luzula_pallescens"))
              and "OGX" in x]
    ranks = sorted(int(x.split(", rank ")[1].split(" ")[0]) for x in llines if ", rank " in x)
    check(ranks == [1, 2] and all("in SGO's clade" in x for x in llines),
          f"root-to-tip: the long-branched Luzula proteins rank {ranks} in SGO's clade (1 and 2 planted)")
    n_fail = results.count(False)
    print(f"{len(results) - n_fail} checks passed, {n_fail} failed; " + ("ALL PASS" if not n_fail else "FAILURES")
          + f" (seed {a.seed}; files in {tmp})")
    if not a.keep and not n_fail:
        shutil.rmtree(tmp, ignore_errors=True)
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
