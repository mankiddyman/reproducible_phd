#!/usr/bin/env python3
"""scan_genome_check.py -- step 4 of the plan "Branch-level loss scan over seven origins, verified on genomes": is
each candidate loss real in the genome, or a gap in the annotation or in OrthoFinder's input?

For every candidate family (candidates.tsv of scan_events.py) and every transition where it was lost on the holo
branch, proteins of the family from mono-sister and outgroup species are aligned with miniprot (spliced
protein-to-genome alignment, settings of tpxl6_miniprot.sh) to the whole assembly of each holo species of that
transition: the chromosomes with every haplotype (_chr.fa) and the unplaced sequences (_unplaced.fa of our own
genomes, _debris.fa of imported ones). An unplaced/debris file is skipped only when it is a copy of _chr.fa (the
import bug fixed on 2026-12-15 left whole assemblies there): when at least half of the _chr.fa sequences reappear in
it with the same length. File size does not decide: Chionographis' _debris.fa is its second haplotype, 96% of
_chr.fa, and is searched. The outgroup proteins are also aligned to one mono-sister genome, where the
family is annotated: the identity they reach at that annotated gene is the yardstick for an ortholog at that distance.

Terms
  outgroup query  the longest protein of the family in a species outside the holo + sister pair: at most 2 species,
                  from the nearest outside clade first (the declared species tree)
  sister query    the longest protein of the family in a mono-sister species (at most 2); more sensitive to decayed
                  copies, but without a yardstick, so it is reported, not used for the verdict
  yardstick       identity of an outgroup query at the family's annotated gene in the mono-sister genome
  ortholog-like   a holo hit covering a share c >= 20% of the query whose identity is at most delta / sqrt(c) below
                  the yardstick (an identity measured on fewer residues is less certain: its standard error grows as
                  1 / sqrt(aligned length), so a hit on 45% of the protein gets 1.5 x delta)
  controls        families with exactly one gene in every genome of the run (20 by default). Their nearest-outgroup
                  proteins are aligned to every holo and sister genome searched. In each genome they must be found
                  at their own annotated gene (detection control: this search finds an ortholog at this distance in
                  this genome; >= 80% of them, else the genome's calls are "undetermined"). The identity gap
                  sister minus holo on them sets delta for that pair: its 95th percentile, at least 0.10
  named controls  the plan's CENH3 (AT1G01370) and NDC80 (AT3G54630): the longest Arabidopsis protein of each locus
                  (the panel queries that expansion2_setup.sh downloaded), aligned to every genome searched. A
                  CENH3-query hit is set aside as an H3 gene when a canonical H3 (also aligned) scores higher on
                  at least half of its coding segments, as with TPXL6's paralog in tpxl6_miniprot_summary.R (an
                  alignment that only touches it, such as an H3 joined to one CENH3 exon 6 kb away, does not count).
                  Found = >= 30% of the protein aligned. Limitation: a CENH3 alignment that miniprot joins to
                  an H3 gene a few kb away can be reported at that H3 (found/not found stays right).
                  Reported per genome, not used to void calls: from Arabidopsis a miss can mean the protein is too
                  far for miniprot's seeds rather than absent (step 5 searches with closer proteins); the control
                  families above test the very search used for the candidates and are the gate

miniprot runs three times on each sequence file, with a maximum intron of 200 kb (its default), 10 kb and 2 kb. When
a similar gene lies within that window on the same contig, miniprot can report only one of the two loci, and not
always the better one: in the synthetic test a CENH3 21 kb from an H3 gene was lost at 200 kb and found at 10 kb, one
7 kb away was lost at 10 kb and found at 2 kb. The 2-kb pass separates loci more than 2 kb apart (a gene with longer
introns comes out in pieces there), the longer windows keep such genes whole. A hit found the same way by several
passes is kept once; different alignments of one locus are all kept (a 200-kb alignment can join a stray exon of a
neighbouring gene and outscore the clean one).

Each hit is placed by its coding segments, not its span (a stray exon tens of kb away can span another gene), at the
annotated gene it overlaps most (case numbers are rows of the plan's figure):
  other family    overlaps an annotated gene that OrthoFinder put in another family (case 9 if ortholog-like)
  not annotated   on a sequence OrthoFinder used, with no annotated gene there (case 8)
  not in input    on an unplaced sequence, or on a haplotype OrthoFinder did not use (case 10)
and gets the structure call of tpxl6_miniprot_summary.R: intact = >= 95% of the query aligned, no frameshift, no
in-frame stop; disrupted = any frameshift or in-frame stop; partial = < 95% aligned, no frameshift or stop.

Verdict per family x transition x holo species, from the outgroup-query hits:
  loss rejected    an ortholog-like intact copy, not annotated or not in OrthoFinder's input (cases 8, 10)
  check gene tree  else an ortholog-like hit at a gene of another family (case 9): step 5's gene trees decide
  remnant          else an ortholog-like disrupted or partial copy (cases 4, 6): no working gene, the loss holds
  loss holds       no hit, or hits only well below the yardstick (paralogs; case 1)
  undetermined     the genome's detection control failed, or neither route below could decide
Where no outgroup query finds the family's gene even in the mono sister (no yardstick: the nearest outgroup carrying
the family is too far for miniprot, as for most monocot pairs on hpc09), the same rules run on the mono sister's own
proteins (sister queries), with a yardstick from the pair's control families: the control proteins of the mono
sister (the first sister species in config order) are aligned to each holo genome too, and a sister-query hit is
ortholog-like when its identity is at least the lowest of those control identities minus 0.20 (a wide margin: a
family evolving faster than the controls must still count, and a too-strict cut would call false losses). These
verdicts start their reason with "sister query:".
Per family and transition: rejected if any holo species is, else check, else undetermined, else verified.

Subcommands (run from the repository root):
  prepare  queries per genome            -> <out>/genome_check/queries.tsv, queries/<species>.faa, genomes.tsv
  search   miniprot for one genome       -> <out>/genome_check/hits/<species>.chr.gff, .chr.g10k.gff, .chr.g2k.gff
                                            (and .extra*.gff), .done
  call     verdicts                      -> calls.tsv, families.tsv, controls.tsv, named_controls.tsv,
                                            summary_genome_check.txt
usage:
  python3 scan_genome_check.py prepare --config config/gene_scan_analysis.yaml [--controls 20] [--arabidopsis DIR]
  python3 scan_genome_check.py search --config config/gene_scan_analysis.yaml --species S [--threads 16] [--miniprot P]
  python3 scan_genome_check.py call --config config/gene_scan_analysis.yaml
Standard library and PyYAML.
"""
import argparse
import bisect
import collections
import csv
import glob
import os
import re
import shutil
import subprocess
import sys
import time

import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_orthofinder_runs import run_tables  # noqa: E402

RUN = "main"
N_SISTER_Q, N_OUT_Q = 2, 2
MIN_COV_ORTHO = 0.2          # an ortholog-like hit covers at least this share of the query
DELTA_MIN, DELTA_DEFAULT = 0.10, 0.15
CONTROL_OK = 0.8             # share of control families a genome must show at their own annotated gene
CONTROL_COV = 0.5            # a control counts as found with at least this query coverage
COPY_SHARE = 0.5             # an unplaced/debris file holding >= this share of the _chr.fa lengths is a copy
MP_ARGS = ["--gff", "--outs=0.3", "-p", "0.3"]
MP_PASSES = (("", []), (".g10k", ["-G", "10k"]), (".g2k", ["-G", "2k"]))   # max intron 200 kb (default), 10, 2 kb
NAMED = (("CENH3", "AT1G01370"), ("NDC80", "AT3G54630"))      # the plan's named controls (Arabidopsis loci)
NAMED_COV = 0.3              # a named control counts as found with at least this share of the protein aligned
NAMED_ID = 0.3               # ... and at least this identity (a 22% alignment over a third of NDC80 is no evidence)
SISTER_DELTA = 0.20          # sister-query yardstick: lowest control identity sister -> holo, minus this
H3_START, H3_LEN = "MARTKQTARKST", (130, 140)                  # canonical H3 (H3.1, H3.3): CENH3's competitor
ARABIDOPSIS = "/netscratch/dep_mercier/grp_marques/Aaryan/external_genomes/_queries/Arabidopsis_thaliana_GCF_000001735.4"
PROTEINS = "results/comparative/gene_scan/orthofinder_input/{sp}.fa"
GFF3 = "results/{sp}/annotation/final/{sp}.final.gff3"


# ------------------------------------------------------------------------------------------------ inputs
def load_cfg(path):
    with open(path) as fh:
        cfg = yaml.safe_load(fh)
    for k in ("orthofinder", "roles", "species_tree", "out", "candidate_tier"):
        if k not in cfg:
            sys.exit(f"{path}: missing key {k}")
    return cfg


def gc_dir(cfg):
    return os.path.join(cfg["out"], "genome_check")


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def read_scan_csv(path):
    """config/gene_scan.csv -> (species in tree order, {species: of_regex})"""
    order, regex = [], {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            sp = (row.get("species_id") or "").strip()
            if sp:
                order.append(sp)
                regex[sp] = (row.get("of_regex") or "^.+$").strip() or "^.+$"
    return order, regex


def read_stages(path="config/annotation.csv"):
    with open(path, newline="") as fh:
        return {r["species_id"].strip(): (r.get("frozen_stage") or "").strip() for r in csv.DictReader(fh)}


def genome_files(sp, stages):
    """-> (chromosome FASTA, unplaced/debris FASTA or '')"""
    stage = stages.get(sp, "")
    d = f"results/{sp}/assembly_final/{stage}"
    extra = ""
    for x in ("unplaced", "debris"):
        if os.path.exists(f"{d}/{sp}_{x}.fa"):
            extra = f"{d}/{sp}_{x}.fa"
            break
    return f"{d}/{sp}_chr.fa", extra


def read_fasta(path, want=None):
    """{id: sequence} for the ids in want (first word of the header); every record if want is None"""
    out, cur, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    out[cur] = "".join(buf)
                name = line[1:].split()[0] if len(line) > 1 else ""
                cur, buf = (name if want is None or name in want else None), []
            elif cur is not None:
                buf.append(line.strip().replace("*", ""))
    if cur is not None:
        out[cur] = "".join(buf)
    return out


def seq_lengths(path):
    """[(name, length)] of a FASTA, from its .fai when that is newer than the FASTA"""
    fai = path + ".fai"
    if os.path.exists(fai) and os.path.getmtime(fai) >= os.path.getmtime(path):
        with open(fai) as fh:
            return [(f[0], int(f[1])) for f in (x.split("\t") for x in fh) if len(f) > 1]
    out, name, n = [], None, 0
    with open(path, "rb") as fh:
        for line in fh:
            if line[:1] == b">":
                if name is not None:
                    out.append((name, n))
                w = line[1:].split()
                name, n = (w[0].decode() if w else ""), 0
            else:
                n += len(line.rstrip())
    if name is not None:
        out.append((name, n))
    return out


def extra_is_copy(chr_fa, extra_fa):
    """-> (copy?, _chr.fa sequences whose length reappears in the extra file, _chr.fa sequences)"""
    cl = [n for _, n in seq_lengths(chr_fa)]
    el = set(n for _, n in seq_lengths(extra_fa))
    same = sum(1 for n in cl if n in el)
    return (bool(cl) and same >= COPY_SHARE * len(cl)), same, len(cl)


# ------------------------------------------------------------------------------------------------ tree
class Node:
    def __init__(self, name=None):
        self.name, self.children, self.parent = name, [], None

    def leaves(self):
        return [self.name] if not self.children else [x for c in self.children for x in c.leaves()]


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
                pos += 1                                   # ")"
                break
            while pos < len(s) and s[pos] not in ",)":    # label, branch length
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


def outgroup_rings(root, pair):
    """Species outside the clade `pair`, as rings: the sister clade of the pair, then the next one up, ..."""
    best = None
    stack = [root]
    while stack:
        n = stack.pop()
        lv = set(n.leaves())
        if pair <= lv and (best is None or len(lv) < len(set(best.leaves()))):
            best = n
        stack.extend(n.children)
    if best is None or set(best.leaves()) != pair:
        sys.exit(f"the holo and sister species {sorted(pair)} are not a clade of the declared tree")
    rings, cur = [], best
    while cur.parent is not None:
        rings.append([x for sib in cur.parent.children if sib is not cur for x in sib.leaves()])
        cur = cur.parent
    return rings


def arabidopsis_queries(d):
    """the named controls from the Arabidopsis download (protein.faa + genomic.gff of NCBI datasets) ->
    ([(kind, label, protein id, sequence)], notes). kind "named": CENH3 or NDC80, the longest protein of its locus;
    kind "competitor": the canonical H3s (distinct sequences), so a CENH3-query locus where an H3 scores higher is
    taken for an H3 gene"""
    faa = sorted(glob.glob(os.path.join(d, "ncbi_dataset", "data", "GCF_*", "protein.faa")))
    gff = sorted(glob.glob(os.path.join(d, "ncbi_dataset", "data", "GCF_*", "genomic.gff")))
    if not faa or not gff:
        return [], [f"NAMED CONTROLS NOT RUN: no protein.faa and genomic.gff under {d}/ncbi_dataset/data/"]
    want = {agi for _, agi in NAMED}
    by_locus = collections.defaultdict(set)
    with open(gff[0]) as fh:
        for line in fh:
            f = line.split("\t", 8)
            if len(f) < 9 or f[2] != "CDS":
                continue
            agi = re.search(r"(?:locus_tag=|TAIR:|Araport:)(AT[1-5CM]G[0-9]{5})", f[8], re.I)
            pid = re.search(r"(?:^|;)protein_id=([^;\n]+)", f[8])
            if agi and pid and agi.group(1).upper() in want:
                by_locus[agi.group(1).upper()].add(pid.group(1))
    seqs = read_fasta(faa[0])
    rows, notes = [], []
    for name, agi in NAMED:
        pids = sorted(x for x in by_locus.get(agi, ()) if x in seqs)
        if not pids:
            notes.append(f"{name} ({agi}): NO PROTEIN in {faa[0]}")
            continue
        pid = max(pids, key=lambda x: (len(seqs[x]), x))
        rows.append(("named", name, pid, seqs[pid]))
        notes.append(f"{name} {agi}: {pid}, {len(seqs[pid])} aa (the longest of {len(pids)})")
    if any(r[1] == "CENH3" for r in rows):
        seen = set()
        for pid in sorted(seqs):
            s = seqs[pid]
            if H3_LEN[0] <= len(s) <= H3_LEN[1] and s.startswith(H3_START) and s not in seen:
                seen.add(s)
                rows.append(("competitor", "H3", pid, s))
        h3 = [r[2] for r in rows if r[0] == "competitor"]
        notes.append(f"CENH3's competitors: {len(h3)} distinct canonical H3 sequences ({', '.join(h3)})" if h3 else
                     "NO CANONICAL H3 FOUND: CENH3-query hits cannot be told from H3 genes")
    return rows, notes


# ------------------------------------------------------------------------------------------------ prepare
def cmd_prepare(a, cfg):
    gc = gc_dir(cfg)
    base = os.path.join(cfg["out"], RUN)
    for fn in ("candidates.tsv", "transitions.tsv", "genes.tsv"):
        if not os.path.exists(os.path.join(base, fn)):
            sys.exit(f"missing {os.path.join(base, fn)}: run scan_events.py first")
    cands = read_tsv(os.path.join(base, "candidates.tsv"))
    trans = {r["transition"]: dict(holo=r["holo"].split(","), sister=r["sister"].split(","))
             for r in read_tsv(os.path.join(base, "transitions.tsv"))}
    genes = read_tsv(os.path.join(base, "genes.tsv"))
    species, groups, _ = run_tables(cfg["orthofinder"])
    order, of_regex = read_scan_csv(cfg["roles"])
    run_species = [c[2:] for c in genes[0].keys() if c.startswith("n_") and c not in ("n_genes", "n_species",
                                                                                        "n_informative")] if genes else []
    root = parse_newick(open(cfg["species_tree"]).read())
    stages = read_stages()
    rank = {sp: i for i, sp in enumerate(order)}

    # (family, transition) pairs to check
    pairs = []
    for r in cands:
        for t in [x for x in r["holo_lost_in"].split(",") if x]:
            if t not in trans:
                sys.exit(f"candidate {r['family']} lost in {t}, which is not in transitions.tsv")
            pairs.append((r["family"], t))
    lost_ts = sorted({t for _, t in pairs})
    rings = {t: outgroup_rings(root, set(trans[t]["holo"]) | set(trans[t]["sister"])) for t in lost_ts}

    # control families: one gene in every genome of the run, evenly spaced through the family ids
    n_all = len(run_species)
    single = sorted(r["family"] for r in genes if int(r["n_species"]) == n_all and int(r["n_genes"]) == n_all)
    k = min(a.controls, len(single))
    controls = [single[round(i * (len(single) - 1) / (k - 1))] for i in range(k)] if k > 1 else single[:k]

    # which proteins are needed: every member of the families in the species that may give a query
    want = collections.defaultdict(set)
    plan = []                     # (kind, family, transition, role, species, targets, yardstick species)
    for f, t in pairs:
        H, S = trans[t]["holo"], trans[t]["sister"]
        mem = groups.get(f, {})
        sis = [sp for sp in order if sp in S and mem.get(sp)][:N_SISTER_Q]
        outs = []
        for ring in rings[t]:
            for sp in sorted(ring, key=lambda x: rank.get(x, 999)):
                if mem.get(sp) and len(outs) < N_OUT_Q:
                    outs.append(sp)
        yard = sis[0] if sis else ""
        for sp in sis:
            plan.append(("candidate", f, t, "sister", sp, list(H), yard))
        for sp in outs:
            plan.append(("candidate", f, t, "outgroup", sp, list(H) + ([yard] if yard else []), yard))
    for t in lost_ts:
        near = [sp for ring in rings[t] for sp in sorted(ring, key=lambda x: rank.get(x, 999))]
        ys = next((x for x in order if x in trans[t]["sister"]), None)       # the mono sister, in config order
        for c in controls:
            sp = next((x for x in near if groups.get(c, {}).get(x)), None)
            if sp:
                plan.append(("control", c, t, "control", sp, trans[t]["holo"] + trans[t]["sister"], ""))
            if ys and groups.get(c, {}).get(ys):          # calibrates the sister queries of this pair
                plan.append(("control_sister", c, t, "control", ys, list(trans[t]["holo"]), ys))
    for kind, f, t, role, sp, targets, yard in plan:
        want[sp].update(groups.get(f, {}).get(sp, []))
    seqs = {}
    for sp, ids in want.items():
        fn = PROTEINS.format(sp=sp)
        if not os.path.exists(fn):
            sys.exit(f"missing OrthoFinder input {fn}")
        for g, s in read_fasta(fn, ids).items():
            seqs[(sp, g)] = s

    rows, per_genome = [], collections.defaultdict(list)
    for i, (kind, f, t, role, sp, targets, yard) in enumerate(plan, 1):
        members = [g for g in groups[f][sp] if (sp, g) in seqs]
        if not members:
            continue
        g = max(members, key=lambda x: (len(seqs[(sp, x)]), x))
        qid = f"q{i:06d}"
        rows.append([qid, kind, f, t, role, sp, g, len(seqs[(sp, g)]), ",".join(targets), yard])
        for tg in targets:
            per_genome[tg].append((qid, seqs[(sp, g)]))
    named, notes = arabidopsis_queries(a.arabidopsis)
    searched = sorted(per_genome, key=lambda x: rank.get(x, 999))
    for j, (kind, label, pid, s) in enumerate(named, 1):
        qid = f"n{j:03d}"
        rows.append([qid, kind, label, "", "named control" if kind == "named" else "competitor of CENH3",
                     "Arabidopsis_thaliana", pid, len(s), ",".join(searched), ""])
        for tg in searched:
            per_genome[tg].append((qid, s))
    os.makedirs(os.path.join(gc, "queries"), exist_ok=True)
    os.makedirs(os.path.join(gc, "hits"), exist_ok=True)
    # a new prepare starts a new check: earlier queries, hits and markers would mix with the new ones
    for sub, ends in (("queries", (".faa",)), ("hits", (".gff", ".tmp", ".done", ".log"))):
        for fn in os.listdir(os.path.join(gc, sub)):
            if fn.endswith(ends):
                os.remove(os.path.join(gc, sub, fn))
    write_tsv(os.path.join(gc, "queries.tsv"),
              ["query", "kind", "family", "transition", "role", "species", "gene", "length", "targets", "yardstick"],
              rows)
    grows = []
    for sp in sorted(per_genome, key=lambda x: rank.get(x, 999)):
        with open(os.path.join(gc, "queries", f"{sp}.faa"), "w") as fh:
            for qid, s in per_genome[sp]:
                fh.write(f">{qid}\n{s}\n")
        chr_fa, extra = genome_files(sp, stages)
        size = lambda p: os.path.getsize(p) if p and os.path.exists(p) else 0  # noqa: E731
        grows.append([sp, chr_fa if os.path.exists(chr_fa) else "", extra, len(per_genome[sp]), size(chr_fa),
                      size(extra), of_regex.get(sp, "^.+$")])
    write_tsv(os.path.join(gc, "genomes.tsv"),
              ["species", "chr_fa", "extra_fa", "n_queries", "chr_bytes", "extra_bytes", "of_regex"], grows)
    n_c = sum(1 for r in rows if r[1] == "candidate")
    print(f"scan_genome_check.py prepare: {len(cands)} candidate families, {len(pairs)} family x transition pairs "
          f"({', '.join(lost_ts)}); {n_c} candidate queries; {len(controls)} control families "
          f"(of {len(single)} with one gene in all {n_all} genomes)")
    print("named controls, aligned to every genome searched: " + "; ".join(notes))
    for sp, chr_fa, extra, n, cb, eb, rx in grows:
        note = "" if chr_fa else "   GENOME MISSING"
        if extra and cb and eb > COPY_SHARE * cb:
            note += f"   {os.path.basename(extra)} is {eb / cb:.0%} of _chr.fa: checked for being a copy when searched"
        print(f"  {sp:<26} {n:>5} queries   _chr.fa {cb / 1e6:>8.0f} MB   extra {eb / 1e6:>6.0f} MB{note}")
    print(f"written: {gc}/queries.tsv, queries/, genomes.tsv")


# ------------------------------------------------------------------------------------------------ search
def cmd_search(a, cfg):
    gc = gc_dir(cfg)
    g = {r["species"]: r for r in read_tsv(os.path.join(gc, "genomes.tsv"))}.get(a.species)
    if g is None:
        sys.exit(f"{a.species} is not in {gc}/genomes.tsv")
    hits = os.path.join(gc, "hits")
    os.makedirs(hits, exist_ok=True)
    done = os.path.join(hits, f"{a.species}.done")
    log = os.path.join(hits, f"{a.species}.log")
    if not g["chr_fa"]:
        sys.exit(f"{a.species}: no _chr.fa genome")
    mp = a.miniprot or shutil.which("miniprot")
    if not mp:
        sys.exit("no miniprot: give --miniprot")
    ver = subprocess.run([mp, "--version"], capture_output=True, text=True).stdout.strip()
    parts = [("chr", g["chr_fa"])]
    extra_note = "none"
    if g["extra_fa"]:
        copy, same, n = extra_is_copy(g["chr_fa"], g["extra_fa"])
        if copy:
            extra_note = (f"skipped ({os.path.basename(g['extra_fa'])} repeats {same} of the {n} _chr.fa sequence "
                          f"lengths: a copy)")
        else:
            parts.append(("extra", g["extra_fa"]))
            extra_note = f"searched ({os.path.basename(g['extra_fa'])}; {same} of the {n} _chr.fa lengths in it)"
    q = os.path.join(gc, "queries", f"{a.species}.faa")
    t0 = time.time()
    with open(log, "w") as lf:
        lf.write(f"{a.species}: miniprot {ver}; queries {q}; extra {extra_note}\n")
        for tag, fa in parts:
            for suffix, extra_args in MP_PASSES:
                out = os.path.join(hits, f"{a.species}.{tag}{suffix}.gff")
                with open(out + ".tmp", "w") as fh:
                    lf.flush()
                    p = subprocess.run([mp, "-t", str(a.threads)] + MP_ARGS + extra_args + [fa, q], stdout=fh,
                                       stderr=lf)
                if p.returncode != 0:
                    sys.exit(f"{a.species}: miniprot failed on {fa} (exit {p.returncode}); see {log}")
                os.replace(out + ".tmp", out)
    secs = round(time.time() - t0)
    with open(done, "w") as fh:
        fh.write(f"seconds\t{secs}\nminiprot\t{ver}\nextra\t{extra_note}\n")
    print(f"{a.species}: done in {secs // 60} min {secs % 60} s (miniprot {ver}; extra {extra_note})")


# ------------------------------------------------------------------------------------------------ call
def parse_gff(path, tag, sp):
    """miniprot --gff -> hits: the mRNA records with the ##PAF line written before each, and their CDS segments"""
    out, paf, by_id = [], None, {}
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        for line in fh:
            if line.startswith("##PAF\t"):
                paf = line.rstrip("\n").split("\t")
                continue
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) >= 9 and f[2] == "CDS":
                par = re.search(r"(?:^|;)Parent=([^;]+)", f[8])
                if par and par.group(1) in by_id:
                    by_id[par.group(1)]["cds"].append((int(f[3]), int(f[4])))
                continue
            if len(f) < 9 or f[2] != "mRNA":
                continue
            at = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
            qn, qs, qe = at.get("Target", "? 0 0").split()[:3]
            tags = dict((x.split(":")[0], x.split(":")[-1]) for x in (paf[13:] if paf else []) if x.count(":") >= 2)
            fs = int(tags.get("fs", at.get("Frameshift", 0)) or 0)
            st = int(tags.get("st", at.get("StopCodon", 0)) or 0)
            out.append(dict(species=sp, tag=tag, contig=f[0], start=int(f[3]), end=int(f[4]), strand=f[6],
                            score=float(f[5]), identity=float(at.get("Identity", 0)), query=qn, qs=int(qs),
                            qe=int(qe), fs=fs, st=st, cds=[]))
            by_id[at.get("ID", f"#{len(out)}")] = out[-1]
            paf = None
    for h in out:
        h["cds"] = sorted(h["cds"]) or [(h["start"], h["end"])]
    return out


def cds_shared(h1, h2):
    """bases of coding sequence two hits share (0 unless on the same sequence)"""
    if h1["tag"] != h2["tag"] or h1["contig"] != h2["contig"]:
        return 0
    return sum(max(0, min(b, d) - max(a, c) + 1) for a, b in h1["cds"] for c, d in h2["cds"])


def cds_len(h):
    return sum(e - s + 1 for s, e in h["cds"])


def merge_passes(hs):
    """hits of both miniprot passes -> without the alignments both passes found the same way (same query, sequence
    and coding segments); different alignments of one locus are all kept"""
    seen, out = set(), []
    for h in sorted(hs, key=lambda x: -x["score"]):
        key = (h["query"], h["tag"], h["contig"], tuple(h["cds"]))
        if key not in seen:
            seen.add(key)
            out.append(h)
    return out


def gene_index(path, contigs):
    """GFF3 gene features on the given contigs -> ({contig: (starts, [(start, end, id)], longest gene)},
    {gene id: [its mRNA/transcript ids]}): OrthoFinder's input names a gene by its gene id, but the transcript ids
    are kept too, so a proteome named by transcript still matches"""
    by, kids = collections.defaultdict(list), collections.defaultdict(list)
    if os.path.exists(path):
        with open(path) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.split("\t", 8)
                if len(f) < 9 or f[0] not in contigs or f[2] not in ("gene", "mRNA", "transcript"):
                    continue
                m = re.search(r"(?:^|;)ID=([^;\n]+)", f[8])
                if not m:
                    continue
                if f[2] == "gene":
                    by[f[0]].append((int(f[3]), int(f[4]), m.group(1)))
                else:
                    par = re.search(r"(?:^|;)Parent=([^;\n]+)", f[8])
                    if par:
                        kids[par.group(1)].append(m.group(1))
    idx = {}
    for c, lst in by.items():
        lst.sort()
        idx[c] = ([x[0] for x in lst], lst, max(e - s for s, e, _ in lst) + 1)
    return idx, kids


def overlapping_gene(idx, contig, segs):
    """the annotated gene with the largest overlap with the coding segments [(s, e)], or None"""
    if contig not in idx:
        return None
    starts, lst, longest = idx[contig]
    tot = collections.Counter()
    for s, e in segs:
        i = bisect.bisect_right(starts, e)
        while i > 0:
            i -= 1
            gs, ge, gid = lst[i]
            if gs < s - longest:
                break
            o = min(e, ge) - max(s, gs) + 1
            if o > 0:
                tot[gid] += o
    return max(tot, key=lambda g: (tot[g], g)) if tot else None


def quantile(xs, p):
    xs = sorted(xs)
    if not xs:
        return None
    k = (len(xs) - 1) * p
    lo = int(k)
    hi = min(lo + 1, len(xs) - 1)
    return xs[lo] + (xs[hi] - xs[lo]) * (k - lo)


def cmd_call(a, cfg):
    gc = gc_dir(cfg)
    lines = []

    def say(s=""):
        print(s, flush=True)
        lines.append(s)

    Q = {r["query"]: r for r in read_tsv(os.path.join(gc, "queries.tsv"))}
    G = {r["species"]: r for r in read_tsv(os.path.join(gc, "genomes.tsv"))}
    hd = os.path.join(gc, "hits")
    done = {sp for sp in G if os.path.exists(os.path.join(hd, f"{sp}.done"))}
    _, groups, g2f = run_tables(cfg["orthofinder"])
    tier = cfg["candidate_tier"]
    kmin = int(tier["min_holo_losses"])
    say(f"scan_genome_check.py call: {len(done)} of {len(G)} genomes searched"
        + (f"; not yet: {', '.join(sorted(set(G) - done))}" if set(G) - done else ""))

    # hits, placed and called
    hits = collections.defaultdict(list)                 # (species, query) -> hits
    for sp in sorted(done):
        hs = merge_passes([h for tag in ("chr", "extra") for suffix, _ in MP_PASSES
                           for h in parse_gff(os.path.join(hd, f"{sp}.{tag}{suffix}.gff"), tag, sp)])
        idx, kids = gene_index(GFF3.format(sp=sp), {h["contig"] for h in hs if h["tag"] == "chr"})
        rx = re.compile(G[sp]["of_regex"])
        for h in hs:
            q = Q.get(h["query"])
            if q is None:
                continue
            h["qcov"] = (h["qe"] - h["qs"] + 1) / max(int(q["length"]), 1)
            h["call"] = "disrupted" if h["fs"] or h["st"] else ("intact" if h["qcov"] >= 0.95 else "partial")
            g = overlapping_gene(idx, h["contig"], h["cds"]) if h["tag"] == "chr" else None
            h["of_ids"] = [g] + kids.get(g, []) if g else []
            hit_of = next((x for x in h["of_ids"] if (sp, x) in g2f), None)
            h["gene"], h["gene_family"] = (hit_of or g or ""), (g2f[(sp, hit_of)] if hit_of else "")
            if h["tag"] == "extra":
                h["place"] = "not in input (unplaced)"
            elif g and h["gene_family"]:
                h["place"] = ("annotated" if q["kind"] in ("named", "competitor") else
                              "own family" if h["gene_family"] == q["family"] else "other family")
            elif g:
                h["place"] = "not in input (annotated, not used)"
            else:
                h["place"] = "not annotated" if rx.search(h["contig"]) else "not in input (not annotated)"
            hits[(sp, h["query"])].append(h)

    def at_own_gene(sp, qid, fam):
        """best-scoring hit of the query at an annotated gene of family fam in genome sp"""
        own = set(groups.get(fam, {}).get(sp, []))
        c = [h for h in hits.get((sp, qid), []) if own.intersection(h["of_ids"])]
        return max(c, key=lambda h: h["score"]) if c else None

    # controls: detection per genome, and delta per holo/sister pair
    crow, found = [], collections.defaultdict(list)
    ident = {}                                             # (transition, family, species) -> identity at own gene
    for qid, q in Q.items():
        if q["kind"] != "control":
            continue
        for sp in q["targets"].split(","):
            if sp not in done:
                continue
            h = at_own_gene(sp, qid, q["family"])
            ok = bool(h) and h["qcov"] >= CONTROL_COV
            found[sp].append(ok)
            if ok:
                ident[(q["transition"], q["family"], sp)] = h["identity"]
            crow.append([sp, q["transition"], q["family"], q["species"], int(ok),
                         f"{h['identity']:.3f}" if h else "", f"{h['qcov']:.2f}" if h else "", h["call"] if h else ""])
    det_ok = {sp: (sum(v) / len(v) >= CONTROL_OK) if v else False for sp, v in found.items()}
    sis_id = collections.defaultdict(list)                # (transition, holo species) -> control identities
    for qid, q in Q.items():
        if q["kind"] != "control_sister":
            continue
        for sp in q["targets"].split(","):
            if sp not in done:
                continue
            h = at_own_gene(sp, qid, q["family"])
            ok = bool(h) and h["qcov"] >= CONTROL_COV
            if ok:
                sis_id[(q["transition"], sp)].append(h["identity"])
            crow.append([sp, q["transition"], q["family"], q["species"] + " (sister)", int(ok),
                         f"{h['identity']:.3f}" if h else "", f"{h['qcov']:.2f}" if h else "", h["call"] if h else ""])
    write_tsv(os.path.join(gc, "controls.tsv"),
              ["genome", "transition", "family", "query_species", "found", "identity", "qcov", "call"], crow)
    sis_thr = {k: min(v) - SISTER_DELTA for k, v in sis_id.items() if len(v) >= 3}

    def delta(t, h_sp, s_sp):
        d = [ident[(t, f, s_sp)] - ident[(t, f, h_sp)] for (tt, f, sp) in ident
             if tt == t and sp == h_sp and (t, f, s_sp) in ident]
        return (max(DELTA_MIN, quantile(d, 0.95)), len(d)) if len(d) >= 5 else (DELTA_DEFAULT, len(d))

    if sis_id:
        say(f"sister-query yardsticks (mono sister's control proteins at the holo genome's own gene; lowest identity "
            f"minus {SISTER_DELTA:.2f}):")
        for (t, sp), v in sorted(sis_id.items()):
            say(f"  {t} {sp:<26} {len(v)} controls, identity {min(v):.2f}-{max(v):.2f}, yardstick "
                + (f"{sis_thr[(t, sp)]:.2f}" if (t, sp) in sis_thr else "none (fewer than 3)"))
    say("detection controls (found at their own annotated gene, coverage >= 0.5):")
    for sp in sorted(found):
        v = found[sp]
        say(f"  {sp:<26} {sum(v)} of {len(v)}  {'ok' if det_ok[sp] else 'FAILED: calls in this genome are undetermined'}")

    # named controls: CENH3 and NDC80 in every genome searched; CENH3-query loci where an H3 scores higher are H3s
    named_q = sorted((q["family"], qid) for qid, q in Q.items() if q["kind"] == "named")
    comp_q = [qid for qid, q in Q.items() if q["kind"] == "competitor"]
    nrow, named_found = [], collections.defaultdict(dict)
    for sp in sorted(done):
        comp = [h for qid in comp_q for h in hits.get((sp, qid), [])]
        for name, qid in named_q:
            hs = hits.get((sp, qid), [])
            kept = [h for h in hs if name != "CENH3" or not any(
                c["score"] > h["score"] and cds_shared(c, h) >= 0.5 * cds_len(h) for c in comp)]
            good = [h for h in kept if h["qcov"] >= NAMED_COV and h["identity"] >= NAMED_ID]
            b = max(good or kept, key=lambda h: h["score"]) if (good or kept) else None
            named_found[sp][name] = (bool(good), b, len(hs) - len(kept))
            nrow.append([sp, name, Q[qid]["gene"], int(bool(good)), f"{b['identity']:.3f}" if b else "",
                         f"{b['qcov']:.2f}" if b else "", b["call"] if b else "", b["place"] if b else "",
                         f"{b['contig']}:{b['start']}-{b['end']}" if b else "", b["gene"] if b else "",
                         b["gene_family"] if b else "", len(hs) - len(kept)])
    write_tsv(os.path.join(gc, "named_controls.tsv"),
              ["genome", "control", "arabidopsis_protein", "found", "identity", "qcov", "call", "place", "locus",
               "gene", "gene_family", "h3_loci_set_aside"], nrow)
    if not named_q:
        say("named controls (CENH3, NDC80): NOT RUN, no Arabidopsis queries in queries.tsv")
    else:
        say(f"named controls ({', '.join(n for n, _ in named_q)}; found = >= {NAMED_COV:.0%} of the Arabidopsis protein "
            f"aligned at >= {NAMED_ID:.0%} identity; a CENH3-query hit where an H3 scores higher on most of it is set aside as an H3 gene):")
        for sp in sorted(named_found):
            v = named_found[sp]
            parts = [f"{n} " + (f"found, identity {b['identity']:.2f}, coverage {b['qcov']:.2f}" if ok else
                                "NOT FOUND" + (f" (best: identity {b['identity']:.2f}, coverage {b['qcov']:.2f})" if b
                                               else "") + (f" ({na} hit(s) on H3 genes set aside)" if na else ""))
                     for n, (ok, b, na) in sorted(v.items())]
            flag = "" if all(x[0] for x in v.values()) else \
                "  <- absent, or too far from Arabidopsis for miniprot: look at it (step 5 uses closer proteins)"
            say(f"  {sp:<26} " + "; ".join(parts) + flag)

    # verdicts
    def decide(ortho, best_any, prefix=""):
        """ortholog-like hits -> (verdict, reason, best hit)"""
        present = [h for h in ortho if h["call"] == "intact" and h["place"] not in ("other family", "own family")]
        other = [h for h in ortho if h["place"] in ("other family", "own family")]
        if present:
            best = max(present, key=lambda h: h["score"])
            return "loss rejected", prefix + f"intact copy, {best['place']}", best
        if other:
            best = max(other, key=lambda h: h["score"])
            return "check gene tree", prefix + f"ortholog-like hit on {best['gene']} of {best['gene_family']}", best
        if ortho:
            best = max(ortho, key=lambda h: h["score"])
            return "remnant", prefix + f"{best['call']} copy, {best['place']}", best
        return "loss holds", prefix + ("no hit" if best_any is None else
                                       f"best hit identity {best_any['identity']:.2f}, below the yardstick minus delta"), None

    n_sister = 0
    by_ft = collections.defaultdict(list)
    for qid, q in Q.items():
        if q["kind"] == "candidate":
            by_ft[(q["family"], q["transition"])].append(q)
    crows, fstat = [], collections.defaultdict(dict)
    order_v = ["loss rejected", "check gene tree", "undetermined", "remnant", "loss holds"]
    for (fam, t), qs in sorted(by_ft.items()):
        outq = [q for q in qs if q["role"] == "outgroup"]
        sisq = [q for q in qs if q["role"] == "sister"]
        yard_sp = (outq or sisq)[0]["yardstick"] if (outq or sisq) else ""
        holo = sorted({sp for q in qs for sp in q["targets"].split(",") if sp != yard_sp})
        yard = {}
        for q in outq:
            h = at_own_gene(yard_sp, q["query"], fam) if yard_sp in done else None
            yard[q["query"]] = h["identity"] if h else None
        for hsp in holo:
            if hsp not in done:
                v, why, best = "undetermined", "genome not searched", None
            else:
                d, nd = delta(t, hsp, yard_sp)
                ortho, best_any = [], None
                for q in outq:
                    for h in hits.get((hsp, q["query"]), []):
                        if best_any is None or h["score"] > best_any["score"]:
                            best_any = h
                        y = yard[q["query"]]
                        dh = d / min(1.0, h["qcov"]) ** 0.5 if h["qcov"] > 0 else d
                        if y is not None and h["identity"] >= y - dh and h["qcov"] >= MIN_COV_ORTHO:
                            ortho.append(dict(h, yard=y, delta=dh))
                if not det_ok.get(hsp, False):
                    v, why, best = "undetermined", "detection control failed in this genome", None
                elif not all(y is None for y in yard.values()):
                    v, why, best = decide(ortho, best_any)
                elif (t, hsp) in sis_thr and sisq:       # no yardstick for the outgroup queries: the sister route
                    thr, sortho, sbest = sis_thr[(t, hsp)], [], None
                    for q in sisq:
                        for h in hits.get((hsp, q["query"]), []):
                            if sbest is None or h["score"] > sbest["score"]:
                                sbest = h
                            if h["identity"] >= thr and h["qcov"] >= MIN_COV_ORTHO:
                                sortho.append(dict(h, yard=thr, delta=SISTER_DELTA))
                    v, why, best = decide(sortho, sbest, "sister query: ")
                    n_sister += 1
                else:
                    v, why, best = ("undetermined", "no outgroup query found the family's gene in the sister genome, "
                                    "and no sister-query yardstick", None)
            sb = None
            for q in sisq:
                for h in hits.get((hsp, q["query"]), []):
                    if sb is None or h["score"] > sb["score"]:
                        sb = h
            fmt = lambda h, k, p="{:.2f}": (p.format(h[k]) if h else "")  # noqa: E731
            crows.append([fam, t, hsp, v, why, yard_sp,
                          best and Q[best["query"]]["species"] or "", fmt(best, "identity"), fmt(best, "yard"),
                          fmt(best, "delta"), fmt(best, "qcov"), best["call"] if best else "",
                          best["place"] if best else "",
                          f"{best['contig']}:{best['start']}-{best['end']}" if best else "",
                          best["gene"] if best else "", best["gene_family"] if best else "",
                          fmt(sb, "identity"), fmt(sb, "qcov"), sb["call"] if sb else "", sb["place"] if sb else ""])
            fstat[fam].setdefault(t, []).append(v)
    write_tsv(os.path.join(gc, "calls.tsv"),
              ["family", "transition", "holo_species", "verdict", "reason", "yardstick_species", "query_species",
               "identity", "yardstick", "delta", "qcov", "call", "place", "locus", "gene", "gene_family",
               "sister_q_identity", "sister_q_qcov", "sister_q_call", "sister_q_place"], crows)

    frows = []
    tcount = collections.defaultdict(collections.Counter)
    for fam in sorted(fstat):
        per_t = {}
        for t, vs in fstat[fam].items():
            per_t[t] = next((x for x in order_v[:3] if x in vs), "verified")
            tcount[t][per_t[t]] += 1
        ver = sorted(t for t, x in per_t.items() if x == "verified")
        frows.append([fam, len(per_t), ",".join(sorted(per_t)), len(ver), ",".join(ver)]
                     + [",".join(sorted(t for t, x in per_t.items() if x == k)) for k in order_v[:3]]
                     + [int(len(ver) >= kmin)])
    write_tsv(os.path.join(gc, "families.tsv"),
              ["family", "k_holo_checked", "checked_in", "k_verified", "verified_in", "rejected_in", "check_tree_in",
               "undetermined_in", f"still_candidate_ge{kmin}"], frows)
    say(f"holo-genome calls decided by the sister route (no outgroup yardstick): {n_sister}")
    say("per transition: family losses verified / rejected / to check by gene tree / undetermined")
    for t in sorted(tcount):
        c = tcount[t]
        say(f"  {t}: {c['verified']} verified, {c['loss rejected']} rejected, {c['check gene tree']} check gene tree, "
            f"{c['undetermined']} undetermined")
    vc = collections.Counter(r[3] for r in crows)
    say("per holo genome call: " + ", ".join(f"{k} {vc[k]}" for k in order_v if vc[k]))
    say(f"families still at the candidate tier (>= {kmin} verified holo losses): {sum(r[-1] for r in frows)} "
        f"of {len(frows)}")
    with open(os.path.join(gc, "summary_genome_check.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    say(f"written: {gc}/calls.tsv, families.tsv, controls.tsv, named_controls.tsv, summary_genome_check.txt")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("--config", required=True)
    p.add_argument("--controls", type=int, default=20)
    p.add_argument("--arabidopsis", default=ARABIDOPSIS, help="folder of the Arabidopsis download (NCBI datasets)")
    s = sub.add_parser("search")
    s.add_argument("--config", required=True)
    s.add_argument("--species", required=True)
    s.add_argument("--threads", type=int, default=16)
    s.add_argument("--miniprot")
    c = sub.add_parser("call")
    c.add_argument("--config", required=True)
    a = ap.parse_args()
    cfg = load_cfg(a.config)
    {"prepare": cmd_prepare, "search": cmd_search, "call": cmd_call}[a.cmd](a, cfg)


if __name__ == "__main__":
    main()
