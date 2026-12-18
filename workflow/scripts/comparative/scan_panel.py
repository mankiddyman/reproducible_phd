#!/usr/bin/env python3
"""scan_panel.py -- step 5 of the plan "Branch-level loss scan over seven origins, verified on genomes": what happens to
the known centromere, kinetochore and cohesion genes at each origin, called the same way in all 21 genomes?

The panel (config/gene_scan_panel.csv) lists 48 genes as 57 Arabidopsis loci. A gene with several loci (NSL1.1 and
NSL1.2, SPC24.1 and .2, ...) is scored as one gene, as Kuo 2025 did: otherwise another species' single copy would go
to one Arabidopsis paralog at random. Before any new call is trusted, the scan must reproduce the published calls for
Cuscuta (Neumann 2023) and Melanthiaceae (Kuo 2025), listed in config/gene_scan_panel_controls.csv.

Terms
  members      annotated proteins of a gene in the 21 proteomes (OrthoFinder's input). Round 1: DIAMOND from the
               Arabidopsis protein (the longest isoform of each locus); a hit joins the gene when, over the region the
               gene's protein aligned to, its best hit in the whole Arabidopsis proteome is a locus of that gene
               (reciprocal best hit by region, so a chimeric protein is judged by its part of the gene). Round 2, for
               genes Arabidopsis is too far to find: DIAMOND from the round-1 members; a protein not yet assigned
               joins the gene when, over the aligned region, its best hit among the Arabidopsis proteome and all
               round-1 members is a member or locus of that gene. Round 2 uses only the part of each round-1
               member that its gene claimed (see claims), so a chimera's donor part does not bring in the donor's
               family
  full-length  a species' longest member, if it is at least 80% as long as the median of the longest members of the
               4 nearest species that have the gene (a local yardstick: lengths differ between clades, and on the
               first run a median over the 11 monocentric genomes, 8 of them eudicots, kept the shorter monocot
               copies out of the references, so monocots were measured against eudicot proteins)
  references   per genome and gene: the Arabidopsis proteins of the gene and the longest member of each of the 2
               nearest species with a full-length one (declared tree: the nearer clade first, then config order).
               They are the miniprot queries, and the yardstick for the genome's annotated copies
  owner        each miniprot alignment's translation (miniprot --trans) is searched with DIAMOND (--sensitive)
               against all 21 proteomes plus the Arabidopsis proteome. An alignment counts for a gene only when its
               nearest protein outside its own genome is a member or an Arabidopsis locus of that gene, and the
               alignment's query is of that gene. Only proteins of known identity count: Arabidopsis's, the genes'
               members and the control families'. The genome's own proteins do not (on the first run, copies the
               member search had missed vetoed their own loci), nor do unassigned proteins of other genomes (on the
               second run, other monocots' unassigned CENH3s outbid the CENH3 loci of Chionographis, Carex and
               Juncus). The paralogs that must be kept apart all have Arabidopsis proteins: an H3 gene that the
               CENH3 query reaches is nearest to an Arabidopsis H3 and is set aside, REV7 is nearest to REV7 and not
               to MAD2, other kinases to other kinases and not to MPS1
  core         the conserved core of a query as seen from a genome: the query positions that the best owned
               alignment covers in at least half of the genome's nearest relatives that have one (the smallest
               clade around the genome holding >= 3 of them; a member used as a query has one only where >= 3
               genomes around the target were searched with it). Stretches that align in few relatives (a
               CENH3 tail, the disordered middle of KNL1) are left out, and so are stretches the genome's own clade
               lacks; on the second run, coverage of whole references called divergent genes truncated across Poales
               and Chamaelirium's KNL1 a remnant
  locus        owned alignments of a gene that share coding sequence on one sequence, joined shortest first.
               Coverage = aligned residues (M in miniprot's CIGAR) of the query's core where one is known, else of
               the whole query; an internal deletion lowers it even where the alignment spans the
               whole reference. miniprot can chain two neighbouring copies
               across the gap between them as if it were an intron: an alignment whose coding segments fall in two
               annotated genes, or that would join two loci covering the same part of its query, is set aside as
               chained. One that joins loci covering different parts of its query (a gene with an intron longer than
               the 2-kb window, found in pieces there) joins them
Calls per gene x genome (fixed before results)
  locus status         from the genome: intact = a clean alignment (no frameshift, no in-frame stop) over >= 90% of
                       a reference, or of its core where that reads better (the core only excuses stretches that
                       relatives do not share; it never adds a missing part); truncated = best clean alignment
                       50-90%; remnant = otherwise (frameshift or stop, or under 50%). calls.tsv and loci.tsv
                       also give the call judged on whole references only (call_whole_reference), as the first two
                       runs did. A frameshift next to a splice junction of the alignment is not counted (miniprot
                       explains a splice site placed a few bases off that way). Where the locus holds an annotated
                       copy of the gene, the copy's protein is judged too, against the genome's references (DIAMOND;
                       the best-scoring of the 2 nearest species, else outside the sister clade, else Arabidopsis): the
                       share of the reference with no counterpart in it (an unaligned reference end counts only by as
                       much as it is longer than the copy's own unaligned end, so a fast-evolving tail that is there
                       but does not align is not missing), and the better of the two stands: across a deleted stretch
                       miniprot can add frameshifts to a gene whose annotated protein is whole apart from the deletion
  intact               a locus is intact
  truncated            the best locus is truncated. The missing part is named when it is >= 10% of the reference:
                       N-terminal (the alignment starts late), C-terminal (ends early), internal (unaligned residues
                       inside the alignment)
  remnant              only remnant loci
  chimeric N-terminus  an annotated copy whose N-terminus a protein outside the gene claims (the donor; all 21
                       proteomes and Arabidopsis, DIAMOND, e <= 1e-3): the copy is divided among the proteins aligned
                       to it, strongest alignment first, each by its core (see core()), and the donor's part starts within its
                       first 10%, spans >= 30 aa and >= 15% of it and ends before 85% of it (a paralog over the whole
                       copy is no donor); and the gene's references from outside the genome's sister clade (the
                       nearest 3 species with a full-length copy, plus Arabidopsis) do not reach their own first 10%
                       in it once the donor's part is taken off their alignments (median over the references): the
                       donor replaced the N-terminus. Where they do reach it, the donor's part only extends the gene
                       (or the gene model fused two genes): noted, not called. That protein is named as the donor, with its
                       family and the nearest Arabidopsis protein of the segment. Without a donor, a copy whose first
                       >= 30 aa (>= 15%) align to no reference keeps its call with the note "N-terminal ... aa align to
                       no reference and to no other protein" (a fast-evolving N-terminus such as CENH3's tail is no
                       chimera)
  absent               no owned locus and no member
  undetermined         the genome failed the detection gate
  copies               intact or truncated loci on the sequences OrthoFinder used (one haplotype set; of_regex), and
                       on all sequences searched. extra copies: copies on OrthoFinder's sequences beyond the genome's
                       usual copies per gene, the median gene count over the orthogroups with a gene in every genome
                       (2 in C. campestris, whose gene set holds two copies of nearly every gene). The control
                       families cannot give it: they are single-copy in every genome by construction
  An annotated member with no owned locus (miniprot found nothing it owns) is called from its protein alone,
  noted "annotation only".
Detection gate: 20 families with one gene in every genome and no panel member, searched the same way from the 2 nearest species; a genome
must show >= 80% of them intact at an owned locus, else its calls are "undetermined".
The gate cannot see genes that an assembly lacks: its families are annotated in every genome by construction
(assembly completeness is compleasm's and BUSCO's job, step 4).
Positive controls: each expected call (absent, remnant, truncated, chimeric N-terminus, present, copies>=2; "*core" =
every core gene not listed for that species) against the call. absent and remnant are one level of loss: the paper's
"absent" against our fragment, or the reverse, is a match at loss level. present = intact, truncated or chimeric.
"not tested" = the paper did not test that gene: no expectation, and "*core" leaves it out (Neumann 2023 tested 29
genes, Survivin not among them). The panel passes when nothing is a MISMATCH or untested.

miniprot runs as in step 4 (scan_genome_check.py, same settings plus --trans): three intron windows (200, 10, 2 kb),
on _chr.fa (all haplotypes) and on the unplaced/debris file unless that file is a copy of _chr.fa.

Subcommands (from the repository root):
  prepare  members, references, queries   -> <out>/panel/members.tsv, references.tsv, queries.tsv, queries/<sp>.faa,
                                             genomes.tsv, controls.txt, union.dmnd, refs.dmnd, at_all.dmnd
  search   miniprot for one genome        -> <out>/panel/hits/<sp>.<chr|extra>[.g10k|.g2k].gff, <sp>.done
  call     calls and positive controls    -> calls.tsv, loci.tsv, chimera.tsv, controls_check.tsv, gate.tsv,
                                             aside.tsv, transitions_panel.tsv, complex_summary.tsv, panel.png,
                                             panel.pdf, summary_panel.txt
Figure (panel.png): the calls on the declared species tree, one row per genome in tree order, genes as columns grouped
by complex; holocentric lineages drawn thick from the branch where each arose, labelled T2-T8. A figure_note in the
config is printed above it (the synthetic test marks its figure as not real data that way).
aside.tsv: the alignments of panel genes that were set aside, with the nearest protein outside their genome: where a
call is absent, it shows what the gene's queries did find there
usage:
  python3 scan_panel.py prepare --config config/gene_scan_analysis.yaml [--diamond P] [--threads 8]
  python3 scan_panel.py search --config config/gene_scan_analysis.yaml --species S [--threads 8] [--miniprot P]
  python3 scan_panel.py call --config config/gene_scan_analysis.yaml [--diamond P] [--threads 8]
Standard library, PyYAML and DIAMOND; matplotlib for the figure (skipped with a message if it is missing).
"""
import argparse
import collections
import csv
import glob
import os
import re
import shutil
import statistics
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_orthofinder_runs import run_tables  # noqa: E402
from scan_genome_check import (ARABIDOPSIS, GFF3, MP_ARGS, MP_PASSES, PROTEINS, extra_is_copy,  # noqa: E402
                               gene_index, genome_files, load_cfg, outgroup_rings, overlapping_gene, parse_newick,
                               read_fasta, read_stages, read_tsv, write_tsv)

PANEL = "config/gene_scan_panel.csv"
EXPECTED = "config/gene_scan_panel_controls.csv"
N_NEAR = 2                 # reference species per genome
N_CHIM_REF = 3             # chimera references: species outside the genome's sister clade
FULL_LEN = 0.8             # full-length member: >= 80% of the median longest member of the 4 nearest species
INTACT, TRUNC, PART = 0.9, 0.5, 0.1
CHIM_AA, CHIM_SHARE, CHIM_REF = 30, 0.15, 0.10
GATE, N_CONTROLS = 0.8, 20
CORE_MIN, CORE_SHARE = 3, 0.5  # conserved core: positions aligned in >= half of the genome's >= 3 nearest relatives
EVALUE = "1e-5"            # DIAMOND searches for members and references
OWN_EVALUE = "1e-3"        # owner of a translation, donor of an N-terminus
MIN_TRANS = 30             # shorter translations are not classified
MIN_CLAIM = 30             # residues a protein must claim of a candidate (region-aware best hits)
MAX_FWD = 1000            # hits kept per query when collecting candidates (kinase and WD40 queries hit
                          # thousands of proteins; a gene's own copies in 21 genomes rank far above that)
FMT = ["qseqid", "sseqid", "pident", "length", "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qlen",
       "slen", "btop"]
CORE = (1.0, -0.3, -1.0)   # alignment core: score per identical column, mismatch, gap column
PRESENT = ("intact", "truncated", "chimeric N-terminus")
CHANGED = ("truncated", "chimeric N-terminus", "remnant", "absent")
ORDER = {"intact": 0, "chimeric N-terminus": 1, "truncated": 2, "remnant": 3, "absent": 4}


# ------------------------------------------------------------------------------------------------ inputs
def panel_dir(cfg):
    return os.path.join(cfg["out"], "panel")


def read_panel(path):
    """-> ({gene: dict(agis, names, complex, set)} in file order, {AGI: gene})"""
    units, agi_unit = collections.OrderedDict(), {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            u, agi = (r.get("unit") or "").strip(), (r.get("agi") or "").strip().upper()
            if not u or not agi:
                continue
            if agi in agi_unit:
                sys.exit(f"{path}: {agi} is listed twice")
            d = units.setdefault(u, dict(agis=[], names=[], complex=(r.get("complex") or "").strip(),
                                         set=(r.get("set") or "").strip()))
            d["agis"].append(agi)
            d["names"].append((r.get("arabidopsis_name") or agi).strip())
            agi_unit[agi] = u
    if not units:
        sys.exit(f"{path}: no genes")
    return units, agi_unit


def read_roles(path):
    """config/gene_scan.csv -> (species in config order, {species: centromere})"""
    order, cen = [], {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            sp = (r.get("species_id") or "").strip()
            if sp:
                order.append(sp)
                cen[sp] = (r.get("centromere") or "").strip()
    return order, cen


def read_of_regex(path):
    with open(path, newline="") as fh:
        return {r["species_id"].strip(): (r.get("of_regex") or "^.+$").strip() or "^.+$"
                for r in csv.DictReader(fh) if (r.get("species_id") or "").strip()}


def arabidopsis_proteome(d):
    """NCBI datasets download -> ({AGI: longest protein}, {AGI: description of that protein})"""
    faa = sorted(glob.glob(os.path.join(d, "ncbi_dataset", "data", "GCF_*", "protein.faa")))
    gff = sorted(glob.glob(os.path.join(d, "ncbi_dataset", "data", "GCF_*", "genomic.gff")))
    if not faa or not gff:
        sys.exit(f"no protein.faa and genomic.gff under {d}/ncbi_dataset/data/ (the Arabidopsis download)")
    pid_agi = {}
    with open(gff[0]) as fh:
        for line in fh:
            f = line.split("\t", 8)
            if len(f) < 9 or f[2] != "CDS":
                continue
            agi = re.search(r"(?:locus_tag=|TAIR:|Araport:)(AT[1-5CM]G[0-9]{5})", f[8], re.I)
            pid = re.search(r"(?:^|;)protein_id=([^;\n]+)", f[8])
            if agi and pid:
                pid_agi[pid.group(1)] = agi.group(1).upper()
    desc, seqs, cur, buf = {}, {}, None, []
    with open(faa[0]) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur:
                    seqs[cur] = "".join(buf)
                w = line[1:].rstrip("\n").split(None, 1)
                cur, buf = (w[0] if w else None), []
                if cur:
                    desc[cur] = re.sub(r"\s*\[Arabidopsis thaliana\]\s*$", "", w[1] if len(w) > 1 else "")
            elif cur:
                buf.append(line.strip().replace("*", ""))
    if cur:
        seqs[cur] = "".join(buf)
    best = {}
    for pid, s in seqs.items():
        agi = pid_agi.get(pid)
        if agi and (agi not in best or (len(s), pid) > (len(seqs[best[agi]]), best[agi])):
            best[agi] = pid
    return {a: seqs[p] for a, p in best.items()}, {a: desc.get(p, "") for a, p in best.items()}


def write_fasta(path, items):
    with open(path, "w") as fh:
        for name, s in items:
            fh.write(f">{name}\n{s}\n")


def find_diamond(a):
    d = a.diamond or shutil.which("diamond")
    if not d:
        sys.exit("no DIAMOND: give --diamond")
    return d


def makedb(dmd, faa, db, log):
    p = subprocess.run([dmd, "makedb", "--in", faa, "-d", db, "--quiet"], capture_output=True, text=True)
    log.write(p.stderr)
    if p.returncode != 0:
        sys.exit(f"diamond makedb failed on {faa}:\n{p.stderr[-2000:]}")


def blastp(dmd, query, db, out, threads, evalue, k, log, mode="--very-sensitive"):
    """DIAMOND blastp (--very-sensitive unless mode says otherwise) -> rows; an empty query file gives no rows (DIAMOND
    fails on one)"""
    if not os.path.exists(query) or os.path.getsize(query) == 0:
        open(out, "w").close()
        return []
    cmd = [dmd, "blastp", "-q", query, "-d", db, "-o", out, mode, "-e", str(evalue), "-k", str(k),
           "--threads", str(threads), "--quiet", "--outfmt", "6"] + FMT
    # a small search that has not ended within 10 minutes is stuck (seen once in testing: a two-thread DIAMOND
    # 2.1.10 job on four short queries slept for good); it is run once more. Large searches get 3 hours
    small = os.path.getsize(query) < 200_000
    for attempt in (1, 2):
        try:
            p = subprocess.run(cmd, capture_output=True, text=True, timeout=600 if small else 10800)
            break
        except subprocess.TimeoutExpired:
            log.write(f"diamond blastp {query} vs {db}: no end after the time limit (attempt {attempt})\n")
            if attempt == 2:
                sys.exit(f"diamond blastp did not finish ({query} vs {db}), twice")
    log.write(p.stderr)
    if p.returncode != 0:
        sys.exit(f"diamond blastp failed ({query} vs {db}):\n{p.stderr[-2000:]}")
    rows = []
    with open(out) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            r = dict(q=f[0], s=f[1], pid=float(f[2]), length=int(f[3]), qs=int(f[4]), qe=int(f[5]), ss=int(f[6]),
                     se=int(f[7]), ev=float(f[8]), bits=float(f[9]), qlen=int(f[10]), slen=int(f[11]))
            r["tqs"], r["tqe"], r["tss"], r["tse"] = core(r["qs"], r["ss"], f[12] if len(f) > 12 else "")
            if r["tqe"] < r["tqs"]:                       # no core: keep the alignment as DIAMOND gave it
                r["tqs"], r["tqe"], r["tss"], r["tse"] = r["qs"], r["qe"], r["ss"], r["se"]
            rows.append(r)
    return rows


def core(qs, ss, btop):
    """the maximal-scoring stretch of an alignment from its BLAST traceback (BTOP: numbers = identical columns,
    letter pairs = query and subject residue, '-' = gap), scored +1 per identity, -0.3 per mismatch, -1 per gap
    column. Below about 23% identity a stretch scores below zero, so a local alignment that DIAMOND ran on into
    unrelated sequence (chance similarity; DIAMOND's path through it picks up identities, often 15-20%) is cut back to
    its homologous core; only the ends are cut, a weaker stretch inside a strong alignment stays. -> (query start, end, subject start, end), 1-based; end < start if the trace is empty"""
    cols, i = [], 0
    while i < len(btop):
        if btop[i].isdigit():
            j = i
            while j < len(btop) and btop[j].isdigit():
                j += 1
            cols.extend([(1, 1, CORE[0])] * int(btop[i:j]))
            i = j
        else:
            a, b = btop[i], btop[i + 1:i + 2]
            i += 2
            cols.append((0, 1, CORE[2]) if a == "-" else (1, 0, CORE[2]) if b == "-" else (1, 1, CORE[1]))
    best, bs, be, cur, cs = 0.0, 0, -1, 0.0, 0
    for k, (_, _, sc) in enumerate(cols):
        if cur <= 0:
            cur, cs = sc, k
        else:
            cur += sc
        if cur > best:
            best, bs, be = cur, cs, k
    q, t = qs, ss
    for k in range(bs):
        q, t = q + cols[k][0], t + cols[k][1]
    q2, t2 = q, t
    for k in range(bs, be + 1):
        q2, t2 = q2 + cols[k][0], t2 + cols[k][1]
    return q, q2 - 1, t, t2 - 1


def best_hits(rows):
    """{query: (best bitscore, [subjects at that bitscore])}"""
    out = {}
    for r in rows:
        b = out.get(r["q"])
        if b is None or r["bits"] > b[0]:
            out[r["q"]] = (r["bits"], [r["s"]])
        elif r["bits"] == b[0] and r["s"] not in b[1]:
            b[1].append(r["s"])
    return out


def claims(rows):
    """hits of one protein, strongest first (bitscore): each claims the residues of its alignment core (see core) that
    no stronger hit has claimed, if those are >= MIN_CLAIM aa and >= 40% of its core. A replaced N-terminus is claimed
    by its donor and the rest by the gene, even where either local alignment ran on into the other part at chance
    similarity; a paralog over the whole protein is weaker than the ortholog and claims nothing.
    -> [(label, start, end, bitscore)]"""
    taken, out = [], []
    for r in sorted(rows, key=lambda x: (-x["bits"], x["s"])):
        span = set(range(r["tqs"], r["tqe"] + 1))
        for a, b in taken:
            span -= set(range(a, b + 1))
        if len(span) >= MIN_CLAIM and len(span) >= 0.4 * (r["tqe"] - r["tqs"] + 1):
            out.append((r["s"], min(span), max(span), r["bits"]))
            taken.append((r["tqs"], r["tqe"]))
    return out


def assign(fwd, rev, unit_of):
    """region-aware reciprocal best hits. fwd: hits of a gene's proteins (queries) on candidate proteins (subjects);
    rev: hits of the candidates (queries) on the reference set. The reverse hits divide each candidate among the
    proteins they come from (claims); the candidate joins gene U when a protein of U claims >= MIN_CLAIM aa of the
    region a U protein aligned to, and no protein of another panel gene claims more of it. So a chimera (the N-terminus
    of NSL1 replaced by a piece of BORCS6) is still judged by its NSL1 part, and a paralog (REV7 found by MAD2,
    an H3 found by CENH3) by its whole length. -> {candidate: (unit, claiming labels, bitscore, (start, end) of
    the part the gene claims)}"""
    rv = collections.defaultdict(list)
    for r in rev:
        rv[r["q"]].append(r)
    by_cand = collections.defaultdict(list)
    for r in fwd:
        u = unit_of(r["q"])
        if u:
            by_cand[r["s"]].append((r["bits"], u, r["tss"], r["tse"]))
    out = {}
    for c, lst in by_cand.items():
        cl = claims(rv.get(c, []))
        for bits, u, s0, e0 in sorted(lst, key=lambda x: -x[0]):
            per = collections.Counter()
            lbls = collections.defaultdict(list)
            for lbl, a, b, bb in cl:
                o = max(0, min(e0, b) - max(s0, a) + 1)
                if o:
                    per[unit_of(lbl)] += o
                    lbls[unit_of(lbl)].append((lbl, bb))
            rival = max((v for k, v in per.items() if k is not None and k != u), default=0)
            if per.get(u, 0) >= MIN_CLAIM and per[u] >= rival:
                best = max(lbls[u], key=lambda x: x[1])
                mine = [(a, b) for lbl, a, b, _ in cl if unit_of(lbl) == u]
                out[c] = (u, [best[0]], best[1], (min(a for a, _ in mine), max(b for _, b in mine)))
                break
    return out


def label(sp, gene):
    return f"{sp}|{gene}"


def unlabel(x):
    sp, _, g = x.partition("|")
    return sp, g


# ------------------------------------------------------------------------------------------------ prepare
def cmd_prepare(a, cfg):
    pdir = panel_dir(cfg)
    os.makedirs(pdir, exist_ok=True)
    units, agi_unit = read_panel(a.panel)
    order, cen = read_roles(cfg["roles"])
    of_regex = read_of_regex(cfg["roles"])
    species, groups, gmap = run_tables(cfg["orthofinder"])
    sp_list = [sp for sp in order if sp in species]
    if len(sp_list) < len(species):
        print(f"note: not in {cfg['roles']}, left out: {', '.join(sorted(set(species) - set(sp_list)))}")
    root = parse_newick(open(cfg["species_tree"]).read())
    rank = {sp: i for i, sp in enumerate(order)}
    stages = read_stages()
    dmd = find_diamond(a)
    log = open(os.path.join(pdir, "prepare.log"), "w")
    t0 = time.time()

    at_seq, at_desc = arabidopsis_proteome(a.arabidopsis)
    miss = [x for x in agi_unit if x not in at_seq]
    if miss:
        sys.exit(f"panel loci with no protein in the Arabidopsis download: {', '.join(miss)}")
    with open(os.path.join(pdir, "arabidopsis_descriptions.tsv"), "w") as fh:
        for agi in sorted(at_desc):
            fh.write(f"{agi}\t{at_desc[agi]}\n")
    prot = {}
    for sp in sp_list:
        fn = PROTEINS.format(sp=sp)
        if not os.path.exists(fn):
            sys.exit(f"missing OrthoFinder input {fn}")
        for g, s in read_fasta(fn).items():
            if s:
                prot[(sp, g)] = s
    at_items = [(f"AT|{agi}", s) for agi, s in sorted(at_seq.items())]
    write_fasta(os.path.join(pdir, "all.faa"), [(label(*k), s) for k, s in prot.items()])
    write_fasta(os.path.join(pdir, "at_all.faa"), at_items)
    write_fasta(os.path.join(pdir, "at_panel.faa"), [(f"AT|{agi}", at_seq[agi]) for agi in agi_unit])
    write_fasta(os.path.join(pdir, "union.faa"), [(label(*k), s) for k, s in prot.items()] + at_items)
    for nm in ("all", "at_all", "union"):
        makedb(dmd, os.path.join(pdir, f"{nm}.faa"), os.path.join(pdir, nm), log)

    # round 1: region-aware reciprocal best hits to Arabidopsis
    fwd = blastp(dmd, os.path.join(pdir, "at_panel.faa"), os.path.join(pdir, "all"),
                 os.path.join(pdir, "round1_fwd.tsv"), a.threads, EVALUE, MAX_FWD, log)
    hit = sorted({r["s"] for r in fwd})
    write_fasta(os.path.join(pdir, "round1_hits.faa"), [(x, prot[unlabel(x)]) for x in hit])
    rev = blastp(dmd, os.path.join(pdir, "round1_hits.faa"), os.path.join(pdir, "at_all"),
                 os.path.join(pdir, "round1_rev.tsv"), a.threads, EVALUE, 25, log)
    at_unit = lambda x: agi_unit.get(x[3:]) if x.startswith("AT|") else None  # noqa: E731
    r1a = assign(fwd, rev, at_unit)
    members = {unlabel(x): (u, 1, ",".join(b), bits) for x, (u, b, bits, _) in r1a.items()}
    # round 2: from the round-1 members, judged against Arabidopsis + the round-1 members. Only the part of each
    # member that its gene claimed is used, so a chimera's donor part cannot bring in the donor's family
    r1 = sorted(members)
    r1_unit = {label(*k): members[k][0] for k in r1}
    part = {k: prot[k][r1a[label(*k)][3][0] - 1:r1a[label(*k)][3][1]] for k in r1}
    write_fasta(os.path.join(pdir, "round2_query.faa"), [(label(*k), part[k]) for k in r1])
    fwd2 = blastp(dmd, os.path.join(pdir, "round2_query.faa"), os.path.join(pdir, "all"),
                  os.path.join(pdir, "round2_fwd.tsv"), a.threads, EVALUE, MAX_FWD, log)
    fwd2 = [r for r in fwd2 if r["s"] not in r1_unit]
    cand = sorted({r["s"] for r in fwd2})
    write_fasta(os.path.join(pdir, "round2_candidates.faa"), [(x, prot[unlabel(x)]) for x in cand])
    write_fasta(os.path.join(pdir, "round2_db.faa"), at_items + [(label(*k), part[k]) for k in r1])
    makedb(dmd, os.path.join(pdir, "round2_db.faa"), os.path.join(pdir, "round2_db"), log)
    rev2 = blastp(dmd, os.path.join(pdir, "round2_candidates.faa"), os.path.join(pdir, "round2_db"),
                  os.path.join(pdir, "round2_rev.tsv"), a.threads, EVALUE, 25, log)
    r2 = assign(fwd2, rev2, lambda x: at_unit(x) or r1_unit.get(x))
    for x, (u, b, bits, _) in r2.items():
        members[unlabel(x)] = (u, 2, ",".join(b), bits)
    n2 = len(r2)
    mrows = []
    by_unit_sp = collections.defaultdict(list)
    for (sp, g), (u, rnd, via, bits) in sorted(members.items(), key=lambda kv: (list(units).index(kv[1][0]),
                                                                                  rank.get(kv[0][0], 999), kv[0][1])):
        mrows.append([sp, g, u, rnd, via, f"{bits:g}", len(prot[(sp, g)]), gmap.get((sp, g), "")])
        by_unit_sp[(u, sp)].append(g)
    write_tsv(os.path.join(pdir, "members.tsv"),
              ["species", "gene", "unit", "round", "best_hit", "bitscore", "length", "family"], mrows)

    # full-length members and references
    longest = {}                                           # (unit, sp) -> its longest member
    for (u, sp), gs in by_unit_sp.items():
        longest[(u, sp)] = max(gs, key=lambda x: (len(prot[(sp, x)]), x))
    rings = {sp: outgroup_rings(root, {sp}) for sp in sp_list}
    prot_sp = set(sp_list)

    def nearest(sp, u, skip_first_ring, k):
        """the k nearest species with a full-length copy of u (declared tree: nearer clade first, then config
        order). Full-length is judged locally: >= 80% of the median length of the longest copies of the first 4
        candidate species, because lengths differ between clades (a monocot copy is not measured against
        eudicot proteins)"""
        cands = []
        for i, ring in enumerate(rings[sp]):
            if not (skip_first_ring and i == 0):
                cands += [x for x in sorted(ring, key=lambda y: rank.get(y, 999))
                          if x in prot_sp and (u, x) in longest]
        if not cands:
            return []
        yard = statistics.median(len(prot[(x, longest[(u, x)])]) for x in cands[:4])
        return [x for x in cands if len(prot[(x, longest[(u, x)])]) >= FULL_LEN * yard][:k]

    # control families: one gene in every genome, none of it on the panel
    panel_fams = {gmap[k] for k in members if k in gmap}
    single = sorted(f for f, g in groups.items() if f not in panel_fams
                    and all(len(g.get(sp, [])) == 1 for sp in sp_list))
    k = min(N_CONTROLS, len(single))
    controls = [single[round(i * (len(single) - 1) / (k - 1))] for i in range(k)] if k > 1 else single[:k]
    with open(os.path.join(pdir, "controls.txt"), "w") as fh:
        fh.write("".join(f"{c}\n" for c in controls))

    qrows, qid_of, per_genome, refrows = [], {}, collections.defaultdict(list), []

    def query(kind, name, role, src, gene, seq, target):
        key = (kind, name, src, gene)
        if key not in qid_of:
            qid_of[key] = len(qrows)
            qrows.append([f"q{len(qrows) + 1:05d}", kind, name, role, src, gene, len(seq), []])
        row = qrows[qid_of[key]]
        row[7].append(target)
        per_genome[target].append((row[0], seq))

    for sp in sp_list:
        for u, d in units.items():
            for agi in d["agis"]:
                query("gene", u, "arabidopsis", "Arabidopsis_thaliana", agi, at_seq[agi], sp)
            for x in nearest(sp, u, False, N_NEAR):
                g = longest[(u, x)]
                query("gene", u, "near", x, g, prot[(x, g)], sp)
                refrows.append([sp, u, "near", x, g, len(prot[(x, g)])])
            for x in nearest(sp, u, True, N_CHIM_REF):
                g = longest[(u, x)]
                refrows.append([sp, u, "outside", x, g, len(prot[(x, g)])])
        for c in controls:
            n = 0
            for ring in rings[sp]:
                for x in sorted(ring, key=lambda y: rank.get(y, 999)):
                    if n < N_NEAR and groups[c].get(x):
                        g = groups[c][x][0]
                        if (x, g) in prot:
                            query("control", c, "near", x, g, prot[(x, g)], sp)
                            n += 1
    for r in qrows:
        r[7] = ",".join(r[7])
    write_tsv(os.path.join(pdir, "queries.tsv"),
              ["query", "kind", "name", "role", "species", "gene", "length", "targets"], qrows)
    write_tsv(os.path.join(pdir, "references.tsv"), ["target", "unit", "role", "species", "gene", "length"], refrows)
    # references for the protein-level checks (chimeric N-terminus, annotation only): full-length members + Arabidopsis
    write_fasta(os.path.join(pdir, "refs.faa"),
                [(label(x, g), prot[(x, g)]) for (u, x), g in sorted(longest.items())] +
                [(f"AT|{agi}", at_seq[agi]) for agi in agi_unit])
    makedb(dmd, os.path.join(pdir, "refs.faa"), os.path.join(pdir, "refs"), log)

    qd, hd = os.path.join(pdir, "queries"), os.path.join(pdir, "hits")
    os.makedirs(qd, exist_ok=True)
    os.makedirs(hd, exist_ok=True)
    # a new prepare starts a new panel run: earlier queries, hits and markers would mix with the new ones
    for sub, ends in ((qd, (".faa",)), (hd, (".gff", ".tmp", ".done", ".log"))):
        for fn in os.listdir(sub):
            if fn.endswith(ends):
                os.remove(os.path.join(sub, fn))
    grows = []
    for sp in sp_list:
        write_fasta(os.path.join(qd, f"{sp}.faa"), per_genome[sp])
        chr_fa, extra = genome_files(sp, stages)
        size = lambda p: os.path.getsize(p) if p and os.path.exists(p) else 0  # noqa: E731
        grows.append([sp, chr_fa if os.path.exists(chr_fa) else "", extra if extra and os.path.exists(extra) else "",
                      len(per_genome[sp]), size(chr_fa), size(extra), of_regex.get(sp, "^.+$")])
    write_tsv(os.path.join(pdir, "genomes.tsv"),
              ["species", "chr_fa", "extra_fa", "n_queries", "chr_bytes", "extra_bytes", "of_regex"], grows)
    log.close()

    secs = round(time.time() - t0)
    print(f"scan_panel.py prepare: {len(units)} genes ({len(agi_unit)} Arabidopsis loci), {len(sp_list)} genomes, "
          f"{len(members)} members ({len(members) - n2} round 1, {n2} round 2), {len(controls)} control families; "
          f"{secs // 60} min {secs % 60} s")
    w = max(len(u) for u in units)
    print(f"members per genome ({' '.join(sp[:3] + sp.split('_')[1][:2] for sp in sp_list)}):")
    for u in units:
        cnt = [len(by_unit_sp.get((u, sp), [])) for sp in sp_list]
        gaps = [sp for sp, c in zip(sp_list, cnt) if c == 0]
        print(f"  {u:<{w}} " + " ".join(f"{c:>5}" for c in cnt) +
              (f"   none in {len(gaps)}" if gaps else ""))
    for sp, chr_fa, extra, n, cb, eb, rx in grows:
        print(f"  {sp:<26} {n:>4} queries   _chr.fa {cb / 1e6:>7.0f} MB   extra {eb / 1e6:>6.0f} MB"
              + ("   GENOME MISSING" if not chr_fa else ""))
    print(f"written: {pdir}/members.tsv, references.tsv, queries.tsv, queries/, genomes.tsv, controls.txt")


# ------------------------------------------------------------------------------------------------ search
def cmd_search(a, cfg):
    pdir = panel_dir(cfg)
    g = {r["species"]: r for r in read_tsv(os.path.join(pdir, "genomes.tsv"))}.get(a.species)
    if g is None:
        sys.exit(f"{a.species} is not in {pdir}/genomes.tsv")
    hd = os.path.join(pdir, "hits")
    os.makedirs(hd, exist_ok=True)
    if not g["chr_fa"]:
        sys.exit(f"{a.species}: no _chr.fa genome")
    mp = a.miniprot or shutil.which("miniprot")
    if not mp:
        sys.exit("no miniprot: give --miniprot")
    ver = subprocess.run([mp, "--version"], capture_output=True, text=True).stdout.strip()
    parts, extra_note = [("chr", g["chr_fa"])], "none"
    if g["extra_fa"]:
        copy, same, n = extra_is_copy(g["chr_fa"], g["extra_fa"])
        if copy:
            extra_note = f"skipped ({os.path.basename(g['extra_fa'])} repeats {same} of the {n} _chr.fa lengths)"
        else:
            parts.append(("extra", g["extra_fa"]))
            extra_note = f"searched ({os.path.basename(g['extra_fa'])})"
    q = os.path.join(pdir, "queries", f"{a.species}.faa")
    t0 = time.time()
    with open(os.path.join(hd, f"{a.species}.log"), "w") as lf:
        lf.write(f"{a.species}: miniprot {ver}; queries {q}; extra {extra_note}\n")
        for tag, fa in parts:
            for suffix, extra_args in MP_PASSES:
                out = os.path.join(hd, f"{a.species}.{tag}{suffix}.gff")
                with open(out + ".tmp", "w") as fh:
                    lf.flush()
                    p = subprocess.run([mp, "-t", str(a.threads)] + MP_ARGS + ["--trans"] + extra_args + [fa, q],
                                       stdout=fh, stderr=lf)
                if p.returncode != 0:
                    sys.exit(f"{a.species}: miniprot failed on {fa} (exit {p.returncode}); see the log")
                os.replace(out + ".tmp", out)
    secs = round(time.time() - t0)
    with open(os.path.join(hd, f"{a.species}.done"), "w") as fh:
        fh.write(f"seconds\t{secs}\nminiprot\t{ver}\nextra\t{extra_note}\n")
    print(f"{a.species}: done in {secs // 60} min {secs % 60} s (miniprot {ver}; extra {extra_note})")


# ------------------------------------------------------------------------------------------------ call
def parse_gff_trans(path, tag, sp):
    """miniprot --gff --trans -> alignments with their ##PAF fields, ##STA translation and CDS segments"""
    out, paf, sta, by_id = [], None, "", {}
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        for line in fh:
            if line.startswith("##PAF\t"):
                paf, sta = line.rstrip("\n").split("\t"), ""
                continue
            if line.startswith("##STA\t"):
                sta = line.rstrip("\n").split("\t", 1)[1]
                continue
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) >= 9 and f[2] == "CDS":
                par = re.search(r"(?:^|;)Parent=([^;]+)", f[8])
                if par and par.group(1) in by_id:
                    by_id[par.group(1)]["cds"].append((int(f[3]), int(f[4])))
                continue
            if len(f) < 9 or f[2] != "mRNA" or paf is None:
                continue
            at = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
            tags = {}
            for x in paf[13:]:
                k, _, v = x.partition(":")
                tags[k] = v.partition(":")[2]
            cg = [(int(n), op) for n, op in re.findall(r"(\d+)([A-Z])", tags.get("cg", ""))]
            m = sum(n for n, op in cg if op == "M")
            ins = sum(n for n, op in cg if op == "I")
            fs_tag = int(tags.get("fs", 0) or 0)
            fs_ops = [i for i, (_, op) in enumerate(cg) if op in "FG"]
            junction = sum(1 for i in fs_ops if at_junction(cg, i))
            qn, qs, qe = at.get("Target", "? 0 0").split()[:3]
            mseg, pos = [], int(qs)                     # query stretches aligned (M), 1-based; M and I use query
            for n, op in cg:
                if op == "M":
                    mseg.append((pos, pos + n - 1))
                if op in "MI":
                    pos += n
            out.append(dict(species=sp, tag=tag, contig=f[0], start=int(f[3]), end=int(f[4]), strand=f[6],
                            score=float(f[5]), identity=float(at.get("Identity", 0)), query=qn,
                            qlen=int(paf[2]), qs=int(qs), qe=int(qe), aligned=m, ins=ins,
                            fs=(len(fs_ops) - junction) if cg else fs_tag, fs_junction=junction if cg else 0,
                            st=int(tags.get("st", 0) or 0), trans=sta, cds=[],
                            mseg=mseg or [(int(qs), int(qe))]))
            by_id[at.get("ID", f"#{len(out)}")] = out[-1]
            paf, sta = None, ""
    for h in out:
        h["cds"] = sorted(h["cds"]) or [(h["start"], h["end"])]
    return out


def at_junction(cg, i):
    """a frameshift op (F, G) of miniprot's CIGAR with an intron op (N, U, V) next to it, or only <= 3 aligned
    residues away: miniprot often explains a splice site it placed a few bases off by a frameshift there, so such a
    frameshift is reported (junction_frameshifts) but does not make a copy a remnant"""
    for step in (-1, 1):
        j, gap = i + step, 0
        while 0 <= j < len(cg):
            n, op = cg[j]
            if op in "NUV":
                return True
            if op == "M" and gap + n <= 3:
                gap += n
                j += step
                continue
            break
    return False


def shared(h1, h2):
    if h1["tag"] != h2["tag"] or h1["contig"] != h2["contig"]:
        return 0
    return sum(max(0, min(b, d) - max(a, c) + 1) for a, b in h1["cds"] for c, d in h2["cds"])


def genes_hit(idx, contig, segs):
    return {g for s in segs for g in [overlapping_gene(idx, contig, [s])] if g}


def q_overlap(c1, c2, query):
    """share of the shorter query interval that two clusters' alignments of one query have in common (None if a
    cluster has no alignment of that query)"""
    iv = []
    for c in (c1, c2):
        xs = [(h["qs"], h["qe"]) for h in c if h["query"] == query]
        if not xs:
            return None
        iv.append((min(s for s, _ in xs), max(e for _, e in xs)))
    (a1, b1), (a2, b2) = iv
    o = max(0, min(b1, b2) - max(a1, a2) + 1)
    return o / max(1, min(b1 - a1 + 1, b2 - a2 + 1))


def cluster_loci(lst):
    """owned alignments of one gene in one genome -> (loci [[alignment]], chained alignments). Alignments sharing
    coding sequence form a locus, shortest span first. An alignment whose coding segments fall in two annotated genes,
    or that would join loci covering the same part of its query (two copies chained across the gap between them), is
    set aside as chained; one that joins loci covering different parts of its query (a gene with an intron longer than
    the shorter windows, found in pieces) joins them"""
    loci, chained = [], []
    for h in sorted(lst, key=lambda x: (x["end"] - x["start"], -x["score"])):
        if len(h["genes"]) >= 2:
            chained.append(h)
            continue
        touch = [c for c in loci if any(shared(h, x) > 0 for x in c)]
        if not touch:
            loci.append([h])
        elif len(touch) == 1:
            touch[0].append(h)
        else:
            ov = [q_overlap(touch[i], touch[j], h["query"]) for i in range(len(touch))
                  for j in range(i + 1, len(touch))]
            if any(o is not None and o > 0.5 for o in ov):
                chained.append(h)
            else:
                merged = [x for c in touch for x in c] + [h]
                loci = [c for c in loci if not any(c is t for t in touch)] + [merged]
    if not loci and chained:                         # only chained alignments: keep them as one locus
        loci, chained = [chained], []
    return loci, chained


def positions(h):
    return {p for a, b in h["mseg"] for p in range(a, b + 1)}


def struct_of(h, core=None):
    """(coverage, clean, parts missing) of one alignment: of the query's conserved core where one is known (the
    stretches missing are named by where they lie among the core's covered positions), else of the whole query"""
    if core:
        got = core & positions(h)
        miss = core - got
        parts = []
        if miss:
            first, last = (min(got), max(got)) if got else (max(core) + 1, max(core))
            n_term = sum(1 for p in miss if p < first)
            c_term = sum(1 for p in miss if p > last)
            for k, n in (("N-terminal", n_term), ("internal", len(miss) - n_term - c_term), ("C-terminal", c_term)):
                if n / len(core) >= PART:
                    parts.append(k)
        return len(got) / len(core), not (h["fs"] or h["st"]), parts
    cov = h["aligned"] / max(h["qlen"], 1)
    parts = []
    if (h["qs"] - 1) / max(h["qlen"], 1) >= PART:    # Target start and end are 1-based in the GFF
        parts.append("N-terminal")
    if h["ins"] / max(h["qlen"], 1) >= PART:
        parts.append("internal")
    if (h["qlen"] - h["qe"]) / max(h["qlen"], 1) >= PART:
        parts.append("C-terminal")
    return cov, not (h["fs"] or h["st"]), parts


def protein_cov(rows):
    """best reference hit of a protein -> (coverage of that reference, start of the protein's alignment, row)"""
    if not rows:
        return 0.0, None, None
    r = max(rows, key=lambda x: (x["bits"], x["s"]))
    return (r["se"] - r["ss"] + 1) / max(r["slen"], 1), r["qs"], r


def cmd_call(a, cfg):
    pdir = panel_dir(cfg)
    lines = []

    def say(s=""):
        print(s, flush=True)
        lines.append(s)

    units, agi_unit = read_panel(a.panel)
    order, cen = read_roles(cfg["roles"])
    rank = {sp: i for i, sp in enumerate(order)}
    dmd = find_diamond(a)
    log = open(os.path.join(pdir, "call.log"), "w")
    Q = {r["query"]: r for r in read_tsv(os.path.join(pdir, "queries.tsv"))}
    G = {r["species"]: r for r in read_tsv(os.path.join(pdir, "genomes.tsv"))}
    M = read_tsv(os.path.join(pdir, "members.tsv"))
    mem_unit = {(r["species"], r["gene"]): r["unit"] for r in M}
    mem_by = collections.defaultdict(list)
    for r in M:
        mem_by[(r["unit"], r["species"])].append(r["gene"])
    controls = [x.strip() for x in open(os.path.join(pdir, "controls.txt")) if x.strip()]
    cset = set(controls)
    _, groups, gmap = run_tables(cfg["orthofinder"])
    refs = collections.defaultdict(list)                   # (target, unit) -> [(role, label)]
    for r in read_tsv(os.path.join(pdir, "references.tsv")):
        refs[(r["target"], r["unit"])].append((r["role"], label(r["species"], r["gene"])))
    at_desc = {}
    if os.path.exists(os.path.join(pdir, "arabidopsis_descriptions.tsv")):
        for line in open(os.path.join(pdir, "arabidopsis_descriptions.tsv")):
            f = line.rstrip("\n").split("\t")
            if len(f) == 2:
                at_desc[f[0]] = f[1]
    hd = os.path.join(pdir, "hits")
    sp_list = sorted(G, key=lambda x: rank.get(x, 999))
    done = [sp for sp in sp_list if os.path.exists(os.path.join(hd, f"{sp}.done"))]
    say(f"scan_panel.py call: {len(done)} of {len(G)} genomes searched"
        + (f"; not searched: {', '.join(sp for sp in sp_list if sp not in done)}" if len(done) < len(G) else ""))

    # alignments and their owners
    alns = []
    for sp in done:
        seen = set()
        for tag in ("chr", "extra"):
            for suffix, _ in MP_PASSES:
                for h in sorted(parse_gff_trans(os.path.join(hd, f"{sp}.{tag}{suffix}.gff"), tag, sp),
                                key=lambda x: -x["score"]):
                    key = (h["query"], h["tag"], h["contig"], tuple(h["cds"]))
                    if key not in seen and h["query"] in Q:
                        seen.add(key)
                        alns.append(h)
    # each distinct translation searched once (the three passes and several queries often give the same one);
    # --sensitive is enough to find the nearest protein of a translated locus, which is usually close
    tid, seqs_t = {}, []
    for h in alns:
        t = h["trans"].replace("*", "X")
        if len(t.replace("X", "")) >= MIN_TRANS and t not in tid:
            tid[t] = f"t{len(tid)}"
            seqs_t.append((tid[t], t))
        h["tid"] = tid.get(t, "")
    tfa = os.path.join(pdir, "translations.faa")
    write_fasta(tfa, seqs_t)
    own_rows = collections.defaultdict(list)
    for r in blastp(dmd, tfa, os.path.join(pdir, "union"), os.path.join(pdir, "owners.tsv"), a.threads, OWN_EVALUE,
                    200, log, mode="--sensitive"):
        own_rows[r["q"]].append(r)

    def owner_of(lbl):
        """what a protein of known identity is: ("gene", unit) for a member or an Arabidopsis locus of a gene,
        ("control", family), ("other", label) for any other Arabidopsis protein. None for every other protein of
        another genome: it may be a copy the member search missed (on the second run, other monocots' unassigned
        CENH3s outbid the CENH3 loci of Chionographis, Carex and Juncus), and the paralog families that must be kept
        apart (H3 from CENH3, REV7 from MAD2, other kinases from MPS1) all have Arabidopsis proteins"""
        if lbl.startswith("AT|"):
            u = agi_unit.get(lbl[3:])
            return ("gene", u) if u else ("other", lbl)
        sp, g = unlabel(lbl)
        if (sp, g) in mem_unit:
            return ("gene", mem_unit[(sp, g)])
        f = gmap.get((sp, g), "")
        return ("control", f) if f in cset else None

    n_kept = collections.Counter()
    for h in alns:
        q = Q[h["query"]]
        # the genome's own proteins do not count: its annotated copy at the locus, assigned or not, would decide
        # its own locus (on the first run, copies the member search had missed vetoed their own loci)
        # and only proteins of known identity vote (owner_of)
        rows = [r for r in own_rows.get(h["tid"], []) if not r["s"].startswith(h["species"] + "|")
                and owner_of(r["s"]) is not None] if h["tid"] else []
        b = None
        if rows:
            top = max(r["bits"] for r in rows)
            b = (top, sorted({r["s"] for r in rows if r["bits"] == top}))
        h["nearest"] = ",".join(b[1]) if b else ""
        ows = {owner_of(x) for x in b[1]} if b else set()
        mine = (q["kind"], q["name"])
        h["owned"] = bool(ows) and ows == {mine}
        n_kept[h["owned"]] += 1
    write_tsv(os.path.join(pdir, "aside.tsv"),
              ["species", "unit", "query", "file", "contig", "start", "end", "coverage", "frameshifts", "stops",
               "nearest_outside_genome", "nearest_is"],
              [[h["species"], Q[h["query"]]["name"], f"{Q[h['query']]['species']}|{Q[h['query']]['gene']}", h["tag"],
                h["contig"], h["start"], h["end"], f"{h['aligned'] / max(h['qlen'], 1):.2f}", h["fs"], h["st"],
                h["nearest"] or "none (no hit, or a translation under 30 aa)",
                ";".join(sorted({"other protein" if k == "other" else f"{'panel gene' if k == 'gene' else k} {v}"
                                 for k, v in {owner_of(x) for x in h["nearest"].split(",") if x}}))]
               for h in alns if not h["owned"] and Q[h["query"]]["kind"] == "gene"])
    say(f"{len(alns)} alignments ({len(seqs_t)} distinct translations); {n_kept[True]} owned by the gene or "
        f"control family of their query, "
        f"{n_kept[False]} set aside (nearest protein elsewhere, or a translation under {MIN_TRANS} aa)")

    # protein-level: each member against its gene's references (structure of annotated copies, chimeric N-termini)
    mfa = os.path.join(pdir, "members.faa")
    prot_need = collections.defaultdict(set)
    for (sp, g) in mem_unit:
        prot_need[sp].add(g)
    mseq = {}
    for sp, ids in prot_need.items():
        for g, s in read_fasta(PROTEINS.format(sp=sp), ids).items():
            mseq[(sp, g)] = s
    write_fasta(mfa, [(label(*k), s) for k, s in sorted(mseq.items())])
    prow = collections.defaultdict(list)
    for r in blastp(dmd, mfa, os.path.join(pdir, "refs"), os.path.join(pdir, "members_vs_refs.tsv"), a.threads,
                    EVALUE, 0, log):
        prow[r["q"]].append(r)

    def own_lbl(lbl, u):
        return (agi_unit.get(lbl[3:]) == u) if lbl.startswith("AT|") else (mem_unit.get(unlabel(lbl)) == u)

    pstat = {}
    for (sp, g), s in mseq.items():
        u = mem_unit[(sp, g)]
        allr = [r for r in prow.get(label(sp, g), []) if own_lbl(r["s"], u) and unlabel(r["s"])[0] != sp]
        # judged against the genome's own references (the 2 nearest species), else those outside its sister clade,
        # else Arabidopsis, else any copy elsewhere
        tiers = [{lbl for role, lbl in refs.get((sp, u), []) if role == "near"},
                 {lbl for role, lbl in refs.get((sp, u), []) if role == "outside"},
                 {f"AT|{agi}" for agi in units[u]["agis"]}]
        rows = next(([r for r in allr if r["s"] in t] for t in tiers if any(r["s"] in t for r in allr)), allr)
        if not rows:
            continue
        r = max(rows, key=lambda x: (x["bits"], x["s"]))
        # reference residues with no counterpart in the copy, not merely unaligned: an end of the reference beyond
        # the alignment counts as missing only by as much as it is longer than the copy's own unaligned end (a
        # fast-evolving tail, such as CENH3's, is there but does not align)
        sl, sspan, qspan, n = max(r["slen"], 1), r["se"] - r["ss"] + 1, r["qe"] - r["qs"] + 1, len(s)
        n_miss = max(0, (r["ss"] - 1) - (r["qs"] - 1))
        c_miss = max(0, (sl - r["se"]) - (n - r["qe"]))
        i_miss = max(0, sspan - qspan)
        cov = max(0.0, 1 - (n_miss + c_miss + i_miss) / sl)
        parts = [x for x, ok in (("N-terminal", n_miss >= PART * sl), ("internal", i_miss >= PART * sl),
                                 ("C-terminal", c_miss >= PART * sl)) if ok]
        st = "intact" if cov >= INTACT else "truncated" if cov >= TRUNC else "remnant"
        pstat[(sp, g)] = dict(status=st, cov=cov, parts=parts if st == "truncated" else [], ref=r["s"])
    # chimeric N-terminus: the references' N-termini align to nothing in the copy, and a protein outside the gene
    # aligns to the copy's own N-terminus (the donor; DIAMOND against all proteomes + Arabidopsis)
    dhits = collections.defaultdict(list)
    for r in blastp(dmd, mfa, os.path.join(pdir, "union"), os.path.join(pdir, "members_vs_union.tsv"), a.threads,
                    OWN_EVALUE, 50, log):
        dhits[r["q"]].append(r)
    lead_of, crow, segs = {}, [], []
    for (sp, g), s in sorted(mseq.items()):
        u, n = mem_unit[(sp, g)], len(s)
        outside = {lbl for role, lbl in refs.get((sp, u), []) if role == "outside"}
        outside |= {f"AT|{agi}" for agi in units[u]["agis"]}
        rows = [r for r in prow.get(label(sp, g), []) if r["s"] in outside]
        if not rows:
            continue
        br = max(rows, key=lambda x: (x["bits"], x["s"]))
        # the copy divided among the proteins that align to it (claims): the gene's own copies elsewhere and any
        # other protein; a donor is another protein's claim on the copy's N-terminus
        # the gene's own copies compete only from outside the sister clade: a sister can share the chimera
        cl = claims([r for r in dhits.get(label(sp, g), []) if r["s"] != label(sp, g)
                     and (not own_lbl(r["s"], u) or r["s"] in outside)])
        don = [(lbl, a0, b0, bb) for lbl, a0, b0, bb in cl if not own_lbl(lbl, u) and a0 <= max(10, 0.1 * n)
               and b0 - a0 + 1 >= max(CHIM_AA, CHIM_SHARE * n) and b0 <= 0.85 * n]
        if don:
            lbl, a0, b0, _ = max(don, key=lambda x: (x[3], x[0]))
            # where each reference's alignment starts once the donor's part is taken off it (a local alignment can
            # run on into the donor part at chance similarity); median over the references
            ref_start = statistics.median((r["tss"] + max(0, b0 + 1 - r["tqs"]) - 1) / max(r["slen"], 1)
                                          for r in rows)
            kind = "replacement" if ref_start >= CHIM_REF else "extension"
            lead_of[(sp, g)] = dict(lead=b0, share=b0 / n, ref=br["s"], ref_start=ref_start, donor=lbl, kind=kind)
            segs.append((label(sp, g), s[a0 - 1:b0]))
            continue
        # no donor: medians over the references, so that one alignment running on into unrelated sequence does
        # not decide
        ref_start = statistics.median((r["tss"] - 1) / max(r["slen"], 1) for r in rows)
        lead = int(statistics.median(r["tqs"] - 1 for r in rows))
        if ref_start >= CHIM_REF and lead >= CHIM_AA and lead / n >= CHIM_SHARE:
            lead_of[(sp, g)] = dict(lead=lead, share=lead / n, ref=br["s"], ref_start=ref_start, donor="",
                                    kind="divergent")
    if segs:
        sfa = os.path.join(pdir, "nterm_segments.faa")
        write_fasta(sfa, segs)
        at_hits = collections.defaultdict(list)
        for r in blastp(dmd, sfa, os.path.join(pdir, "at_all"), os.path.join(pdir, "nterm_donors_at.tsv"),
                        a.threads, OWN_EVALUE, 25, log):
            at_hits[r["q"]].append(r)
        for k, c in lead_of.items():
            d = c["donor"]
            if not d:
                continue
            if d.startswith("AT|"):
                c["donor"] = f"{d[3:]} {at_desc.get(d[3:], '')}".strip()
                continue
            at_ok = [r for r in at_hits.get(label(*k), []) if not own_lbl(r["s"], mem_unit[k])]
            at_d = max(at_ok, key=lambda r: (r["bits"], r["s"]))["s"][3:] if at_ok else ""
            c["donor"] = (f"{d} ({gmap.get(unlabel(d), 'no family')})" +
                          (f"; nearest Arabidopsis {at_d} {at_desc.get(at_d, '')}".rstrip() if at_d else ""))
    chim = {k: c for k, c in lead_of.items() if c["kind"] == "replacement"}
    for (sp, g), c in sorted(lead_of.items()):
        crow.append([sp, g, mem_unit[(sp, g)], c["kind"], c["lead"], f"{c['share']:.2f}", c["ref"],
                     f"{c['ref_start']:.2f}", c["donor"] or "none found"])
    write_tsv(os.path.join(pdir, "chimera.tsv"),
              ["species", "gene", "unit", "kind", "n_terminal_aa", "share", "reference", "reference_start", "donor"],
              crow)

    # conserved core of a query as seen from a genome: the positions its best owned alignment covers in at least half
    # of the genome's nearest relatives that have one (the smallest clade around the genome holding >= CORE_MIN of
    # them). Arabidopsis queries are searched everywhere; a member used as a query has a core where >= 3 genomes
    # around the target were searched with it. Stretches that align in few relatives (a CENH3 tail, the disordered
    # middle of KNL1) do not count as missing, nor do stretches the genome's own clade lacks; on the second run
    # whole-protein coverage called divergent genes truncated across Poales and Chamaelirium's KNL1 a remnant
    root = parse_newick(open(cfg["species_tree"]).read())
    at_q = {qid for qid, q in Q.items() if q["kind"] == "gene"}
    best_at = {}
    for h in alns:
        if h["owned"] and h["query"] in at_q:
            k = (h["query"], h["species"])
            if k not in best_at or h["aligned"] > best_at[k]["aligned"]:
                best_at[k] = h
    pos_at = {k: positions(h) for k, h in best_at.items()}
    rings_of = {sp: outgroup_rings(root, {sp}) for sp in done}
    core_memo = {}

    def core_for(qid, sp):
        if qid not in at_q:
            return None
        if (qid, sp) not in core_memo:
            others, core = [], None
            for ring in rings_of.get(sp, []):
                others += [x for x in ring if (qid, x) in pos_at]
                if len(others) >= CORE_MIN:
                    break
            if len(others) >= CORE_MIN:
                cnt = collections.Counter(p for x in others for p in pos_at[(qid, x)])
                c = {p for p, n in cnt.items() if n >= CORE_SHARE * len(others)}
                core = c if len(c) >= MIN_CLAIM else None
            core_memo[(qid, sp)] = core
        return core_memo[(qid, sp)]

    # loci: the genome's evidence, and the annotated copy's protein where the locus holds one
    rank_st = {"intact": 0, "truncated": 1, "remnant": 2}
    loci = collections.defaultdict(list)                   # (sp, kind, name) -> loci
    for sp in done:
        hs = [h for h in alns if h["species"] == sp and h["owned"]]
        idx, kids = gene_index(GFF3.format(sp=sp), {h["contig"] for h in hs if h["tag"] == "chr"})
        rx = re.compile(G[sp]["of_regex"])
        by = collections.defaultdict(list)
        for h in hs:
            q = Q[h["query"]]
            h["genes"] = genes_hit(idx, h["contig"], h["cds"]) if h["tag"] == "chr" else set()
            by[(q["kind"], q["name"])].append(h)
        for (kind, name), lst in by.items():
            groups_l, chained = cluster_loci(lst)
            for hs_l in groups_l:
                n_ch = sum(1 for h in chained if any(shared(h, x) > 0 for x in hs_l))
                def judged(with_core):
                    # the core only excuses: an alignment reads as the better of its whole-query and its core
                    # coverage, so a stretch that relatives do not share is not called missing, and nothing is
                    # called missing that the whole query would not show
                    st = []
                    for h in hs_l:
                        r, b = struct_of(h), "whole reference"
                        cr = core_for(h["query"], sp) if with_core else None
                        if cr:
                            rc = struct_of(h, cr)
                            if rc[0] > r[0]:
                                r, b = rc, "core"
                        st.append((r, h, b))
                    clean = [x for x in st if x[0][1]]
                    (cov, _, parts), bh, b = max(clean or st, key=lambda x: (x[0][0], x[1]["score"]))
                    return (("intact" if clean and cov >= INTACT else "truncated" if clean and cov >= TRUNC
                             else "remnant"), cov, parts, bh, clean, b)
                g_full, cov_full, _, _, _, _ = judged(False)
                g_status, cov, parts, bh, clean, basis = judged(True)
                ann, mems_here = [], []
                for g in sorted({g for h in hs_l for g in h["genes"]}):
                    mm = next((x for x in [g] + kids.get(g, []) if (sp, x) in mem_unit), None)
                    ann.append(f"{mm or g}" + (f"({mem_unit[(sp, mm)]})" if mm else ""))
                    if mm and mem_unit[(sp, mm)] == name and (sp, mm) in pstat:
                        mems_here.append(pstat[(sp, mm)])
                status, src = g_status, "genome"
                pst = min(mems_here, key=lambda x: (rank_st[x["status"]], -x["cov"])) if mems_here else None
                if pst and rank_st[pst["status"]] < rank_st[g_status]:
                    status, src, cov, parts = pst["status"], "annotation", pst["cov"], pst["parts"]
                    basis = "annotated copy"
                status_full = (pst["status"] if pst and rank_st[pst["status"]] < rank_st[g_full] else g_full)
                q = Q[bh["query"]]
                loci[(sp, kind, name)].append(dict(
                    species=sp, kind=kind, name=name, tag=bh["tag"], contig=bh["contig"],
                    start=min(h["start"] for h in hs_l), end=max(h["end"] for h in hs_l), strand=bh["strand"],
                    status=status, source=src, g_status=g_status, cov=cov, parts=parts if status == "truncated" else [],
                    basis=basis, status_full=status_full, cov_full=cov_full,
                    clean=bool(clean), fs_junction=sum(h["fs_junction"] for h in hs_l), identity=bh["identity"],
                    ref=(pst["ref"] if src == "annotation" else f"{q['species']}|{q['gene']}"),
                    p_status=(pst["status"] if pst else ""), p_cov=(pst["cov"] if pst else None),
                    n_aln=len(hs_l), chained=n_ch, annotated=",".join(ann),
                    in_input=(bh["tag"] == "chr" and bool(rx.search(bh["contig"])))))

    # detection gate, and each genome's usual copies per gene: the median gene count over the orthogroups that have a
    # gene in every genome (2 where the gene set holds two subgenomes, haplotypes or a recent duplication). The
    # control families cannot give it: they were chosen single-copy in every genome
    uni = [g for g in groups.values() if all(g.get(x) for x in sp_list)]
    gate, grow, base = {}, [], {}
    for sp in sp_list:
        base[sp] = max(1, int(statistics.median(len(g[sp]) for g in uni))) if uni else 1
    for sp in sp_list:
        if sp not in done:
            gate[sp] = None
            grow.append([sp, "", "", "not searched", base[sp]])
            continue
        found = sum(1 for c in controls if any(L["status"] == "intact" for L in loci.get((sp, "control", c), [])))
        share = found / len(controls) if controls else 0.0
        gate[sp] = share >= GATE
        grow.append([sp, found, len(controls), "pass" if gate[sp] else "FAIL", base[sp]])
    write_tsv(os.path.join(pdir, "gate.tsv"), ["species", "controls_found", "controls", "gate", "copies_baseline"],
              grow)

    # calls
    calls, crows, lrows = {}, [], []
    for sp in sp_list:
        for u in units:
            L = loci.get((sp, "gene", u), [])
            mems = mem_by.get((u, sp), [])
            for x in sorted(L, key=lambda y: (ORDER[y["status"]], -y["cov"])):
                lrows.append([sp, u, x["status"], x["source"], x["basis"], f"{x['cov']:.2f}", "+".join(x["parts"]),
                              x["status_full"], f"{x['cov_full']:.2f}",
                              x["g_status"], x["clean"], x["fs_junction"], x["p_status"],
                              "" if x["p_cov"] is None else f"{x['p_cov']:.2f}", f"{x['identity']:.3f}", x["ref"],
                              x["tag"], x["contig"], x["start"], x["end"], x["strand"], x["in_input"],
                              x["annotated"], x["n_aln"], x["chained"]])
            if sp not in done:
                call, note = "not searched", ""
            elif not gate[sp]:
                call, note = "undetermined", "detection gate failed"
            else:
                note = ""
                cm = [g for g in mems if (sp, g) in chim]
                if cm:
                    call = "chimeric N-terminus"
                    note = "; ".join(f"{g}: {chim[(sp, g)]['lead']} aa, donor {chim[(sp, g)]['donor']}" for g in cm)
                elif any(x["status"] == "intact" for x in L):
                    call = "intact"
                elif any(x["status"] == "truncated" for x in L):
                    call = "truncated"
                    bx = max((x for x in L if x["status"] == "truncated"), key=lambda y: y["cov"])
                    note = f"{'+'.join(bx['parts']) or 'shorter'} ({bx['cov']:.2f} of {bx['ref']})"
                elif L:
                    call = "remnant"
                    bx = max(L, key=lambda y: y["cov"])
                    note = f"{bx['cov']:.2f} of {bx['ref']}" + ("" if bx["clean"] else ", frameshift or stop")
                elif mems:
                    cov, _, r = max((protein_cov(prow.get(label(sp, g), [])) for g in mems), key=lambda t: t[0])
                    call = "intact" if cov >= INTACT else "truncated" if cov >= TRUNC else "remnant"
                    note = f"annotation only ({cov:.2f} of {r['s'] if r else 'no reference'})"
                else:
                    call = "absent"
                for g in mems:
                    c = lead_of.get((sp, g))
                    if c and c["kind"] == "divergent":
                        note += ("; " if note else "") + (f"{g}: N-terminal {c['lead']} aa align to no reference and "
                                                          f"to no other protein")
                    elif c and c["kind"] == "extension":
                        note += ("; " if note else "") + (f"{g}: N-terminal {c['lead']} aa from {c['donor']} before "
                                                          f"the gene's own N-terminus (extension or fused gene model)")
            # the same call with every locus judged on the whole reference (the grading of the first two runs)
            call_full = call
            if call in ("intact", "truncated", "remnant") and L:
                call_full = next((k for k in ("intact", "truncated") if any(x["status_full"] == k for x in L)),
                                 "remnant")
            n_in = sum(1 for x in L if x["status"] in ("intact", "truncated") and x["in_input"])
            n_all = sum(1 for x in L if x["status"] in ("intact", "truncated"))
            extra = max(0, n_in - base[sp]) if sp in base and sp in done else 0
            calls[(sp, u)] = dict(call=call, call_full=call_full, n_in=n_in, n_all=n_all, extra=extra, note=note)
            crows.append([sp, u, units[u]["complex"], call, call_full, n_in, n_all, base.get(sp, ""), extra,
                          len(mems), ",".join(mems), note])
    write_tsv(os.path.join(pdir, "calls.tsv"),
              ["species", "unit", "complex", "call", "call_whole_reference", "copies_input", "copies_all",
               "copies_baseline", "extra_copies", "n_members", "members", "note"], crows)
    write_tsv(os.path.join(pdir, "loci.tsv"),
              ["species", "unit", "status", "evidence", "measured_on", "coverage", "missing",
               "status_whole_reference", "coverage_whole_reference", "genome_status", "genome_clean",
               "junction_frameshifts", "annotation_status", "annotation_coverage", "identity", "reference", "file",
               "contig", "start", "end", "strand", "in_orthofinder_input", "annotated_genes", "n_alignments",
               "n_chained"], lrows)

    # positive controls
    exp, listed = [], collections.defaultdict(set)
    if os.path.exists(a.expected):
        rows = list(csv.DictReader(open(a.expected, newline="")))
        for r in rows:
            if r["unit"].strip() != "*core":
                listed[r["species"].strip()].add(r["unit"].strip())
        for r in rows:
            sp, u, e = r["species"].strip(), r["unit"].strip(), r["expected"].strip()
            if e == "not tested":
                continue                    # the paper did not test it: no expectation, and listed, so not in *core
            if u == "*core":
                exp += [(sp, x, e, r.get("source", "")) for x, d in units.items()
                        if d["set"] == "core" and x not in listed[sp]]
            else:
                exp.append((sp, u, e, r.get("source", "")))
    def verdict_of(e, c, call):
        if c is None:
            return "not tested (gene or species not in the run)"
        if call in ("not searched", "undetermined"):
            return f"not tested ({call})"
        if e == "present":
            return "match" if call in PRESENT else "MISMATCH"
        if e in ("absent", "remnant"):
            return "match" if call == e else "match (loss level)" if call in ("absent", "remnant") else "MISMATCH"
        if e == "truncated":
            return ("match" if call == "truncated" else
                    "partial" if call in ("chimeric N-terminus", "remnant") else "MISMATCH")
        if e == "chimeric N-terminus":
            return ("match" if call == e else "partial (N-terminus missing, no chimera seen)"
                    if call in ("truncated", "remnant") and "N-terminal" in c["note"] else "MISMATCH")
        if e.startswith("copies>="):
            return "match" if c["n_all"] >= int(e.split(">=")[1]) else "MISMATCH"
        return f"unknown expectation {e}"

    erows, tally, full_diff = [], collections.Counter(), []
    for sp, u, e, src in exp:
        c = calls.get((sp, u))
        verdict = verdict_of(e, c, c["call"] if c else "")
        tally[verdict.split(" (")[0]] += 1
        if c and c["call_full"] != c["call"]:
            vf = verdict_of(e, c, c["call_full"])
            if vf != verdict:
                full_diff.append((sp, u, e, c["call_full"], vf, c["call"], verdict))
        erows.append([sp, u, e, c["call"] if c else "", (c["n_all"] if c else ""), (c["note"] if c else ""),
                      verdict, src])
    write_tsv(os.path.join(pdir, "controls_check.tsv"),
              ["species", "unit", "expected", "call", "copies_all", "note", "verdict", "source"], erows)

    # transitions: holo- and sister-side changes per gene
    trs = []
    tfile = os.path.join(cfg["out"], "main", "transitions.tsv")
    if os.path.exists(tfile):
        trs = [(r["transition"], r["holo"].split(","), r["sister"].split(",")) for r in read_tsv(tfile)]
    trows, csum = [], collections.defaultdict(lambda: collections.Counter())
    for t, H, S in trs:
        for u, d in units.items():
            hc = [calls[(x, u)]["call"] for x in H if (x, u) in calls]
            sc = [calls[(x, u)]["call"] for x in S if (x, u) in calls]
            if not hc or not sc or any(c in ("not searched", "undetermined") for c in hc + sc):
                cls = "not tested"
            else:
                h_all, h_any = all(c in CHANGED for c in hc), any(c in CHANGED for c in hc)
                s_any = any(c in CHANGED for c in sc)
                cls = ("both" if h_any and s_any else "holo, all species" if h_all else
                       "holo, some species" if h_any else "sister" if s_any else "none")
            trows.append([t, u, d["complex"], ",".join(hc), ",".join(sc), cls])
            csum[(d["complex"], t)][cls] += 1
    write_tsv(os.path.join(pdir, "transitions_panel.tsv"),
              ["transition", "unit", "complex", "holo_calls", "sister_calls", "class"], trows)
    cx = list(dict.fromkeys(d["complex"] for d in units.values()))
    ts = [t for t, _, _ in trs]
    write_tsv(os.path.join(pdir, "complex_summary.tsv"), ["complex", "transition", "genes", "holo_all", "holo_some",
                                                          "sister", "both", "none", "not_tested"],
              [[c, t, sum(csum[(c, t)].values()), csum[(c, t)]["holo, all species"],
                csum[(c, t)]["holo, some species"], csum[(c, t)]["sister"], csum[(c, t)]["both"],
                csum[(c, t)]["none"], csum[(c, t)]["not tested"]] for c in cx for t in ts])

    # summary
    say("")
    say("detection gate (control families found intact):")
    for sp, f, n, gs, b in grow:
        say(f"  {sp:<26} {f}/{n} {gs}, usual copies per gene {b}" if n != "" else f"  {sp:<26} {gs}")
    say("")
    say(f"positive controls ({a.expected}): " + ", ".join(f"{v} {k}" for k, v in sorted(tally.items())))
    for r in erows:
        if r[6] != "match" or r[2] != "present":
            cl = f"{r[3]}, {r[4]} copies" if r[2].startswith("copies") else r[3]
            say(f"  {r[0]:<24} {r[1]:<13} expected {r[2]:<20} call {cl:<20} {r[6]}"
                + (f"   [{r[5]}]" if r[5] else ""))
    if full_diff:
        say("  judged on whole references instead (the grading of the first two runs), these would read:")
        for sp, u, e, cf, vf, c, v in full_diff:
            say(f"    {sp:<24} {u:<13} expected {e:<20} call {cf:<20} {vf}   (now: {c}, {v})")
    ok = bool(erows) and not any(r[6].startswith(("MISMATCH", "not tested", "unknown")) for r in erows)
    say("PANEL PASSES the positive controls" if ok else
        "PANEL DOES NOT PASS the positive controls: fix the method before reading any other call")
    say("")
    if trs:
        say("holo-side changes per transition (truncated, chimeric, remnant or absent in the holo species, "
            "intact in the sister):")
        for t, H, S in trs:
            hs = [(r[1], r[3]) for r in trows if r[0] == t and r[5].startswith("holo")]
            ss = [(r[1], r[4]) for r in trows if r[0] == t and r[5] in ("sister", "both")]
            say(f"  {t}: holo {len(hs)} ({'; '.join(f'{u} [{c}]' for u, c in hs) or '-'})")
            say(f"  {t}: sister or both {len(ss)} ({'; '.join(f'{u} [{c}]' for u, c in ss) or '-'})")
    say("")
    moved = collections.Counter((calls[k]["call_full"], calls[k]["call"]) for k in calls
                                if calls[k]["call_full"] != calls[k]["call"])
    say(f"calls judged on conserved cores instead of whole references: {sum(moved.values())} changed ("
        + ", ".join(f"{n} {a} -> {b}" for (a, b), n in moved.most_common()) + "); calls.tsv has both")
    say("")
    say(f"calls per genome ({', '.join(ORDER)}):")
    for sp in sp_list:
        cnt = collections.Counter(calls[(sp, u)]["call"] for u in units)
        say(f"  {sp:<26} " + "  ".join(f"{cnt.get(k, 0):>2}" for k in ORDER)
            + ("" if sp in done and gate[sp] else f"   ({'not searched' if sp not in done else 'gate failed'})"))
    try:
        draw(pdir, units, calls, cen, erows, parse_newick(open(cfg["species_tree"]).read()), trs,
             str(cfg.get("figure_note") or ""))
        say(f"figure: {pdir}/panel.png, panel.pdf")
    except Exception as ex:  # the calls stand without the figure
        say(f"figure not drawn: {ex}")
    with open(os.path.join(pdir, "summary_panel.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    log.close()
    say(f"written: {pdir}/calls.tsv, loci.tsv, chimera.tsv, controls_check.tsv, gate.tsv, aside.tsv, "
        f"transitions_panel.tsv, complex_summary.tsv, summary_panel.txt")


# ------------------------------------------------------------------------------------------------ figure
COLOURS = {"intact": "#E3E3E3", "truncated": "#5B9BD5", "chimeric N-terminus": "#8E5EA2", "remnant": "#B5174B",
           "absent": "#262626", "undetermined": "#FFFFFF", "not searched": "#FFFFFF"}
LETTER = {"truncated": "T", "chimeric N-terminus": "C", "remnant": "R", "absent": "\u2013", "undetermined": "?",
          "not searched": ""}


def tree_layout(root):
    """declared tree -> (tips top to bottom, {id(node): (x, y)}, depth): tips at x = depth, y = 0.5, 1.5, ...; an
    inner node at x = depth - its height in branches, y = the mean of its children's"""
    tips = root.leaves()
    pos, height = {}, {}

    def h(n):
        height[id(n)] = 0 if not n.children else 1 + max(h(c) for c in n.children)
        return height[id(n)]
    depth = h(root)

    def place(n):
        if not n.children:
            pos[id(n)] = (depth, tips.index(n.name) + 0.5)
        else:
            for c in n.children:
                place(c)
            pos[id(n)] = (depth - height[id(n)], sum(pos[id(c)][1] for c in n.children) / len(n.children))
    place(root)
    return tips, pos, depth


def short_name(sp):
    """Drosera_regia -> D. regia; Fragaria_vesca_T2T -> F. vesca"""
    p = sp.split("_")
    return f"{p[0][0]}. {p[1]}" if len(p) > 1 else sp


def draw(pdir, units, calls, cen, erows, root, trs, note=""):
    """the calls on the declared species tree. Rows: genomes in tree order, so a change shared by a clade reads as an
    unbroken run down a column. Left: the tree, each holocentric lineage thick and dark from the branch where it
    arose, labelled with its transition (T2-T8). Columns: genes grouped by complex. Colour and a letter mark each
    call (readable in greyscale); a corner triangle marks copies beyond the genome's usual copies per gene (the count
    is in calls.tsv); a white frame marks a published change reproduced, a yellow frame a published call not
    reproduced. note: printed above the title (figure_note in the config; the synthetic test says so there)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch, Polygon, Rectangle
    plt.rcParams.update({"font.size": 7, "pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "DejaVu Sans",
                         "savefig.dpi": 300})
    tips, pos, depth = tree_layout(root)
    sp_called = {sp for sp, _ in calls}
    missing = sorted(sp_called - set(tips))
    if missing:
        raise ValueError(f"genomes missing from the species tree: {', '.join(missing)}")
    nodes, stack = [], [root]
    while stack:
        n = stack.pop()
        nodes.append(n)
        stack.extend(n.children)
    holo, origin = set(), {}
    for t, H, _ in trs:                            # the smallest clade holding a transition's holo species
        m = min((n for n in nodes if set(H) <= set(n.leaves())), key=lambda n: len(n.leaves()), default=None)
        if m is None:
            continue
        origin[id(m)] = t
        sub = [m]
        while sub:
            n = sub.pop()
            holo.add(id(n))
            sub.extend(n.children)
    cx_order = list(dict.fromkeys(d["complex"] for d in units.values()))
    cols, xs, x = [], {}, 0.0
    for c in cx_order:                              # columns grouped by complex, a narrow gap between groups
        for u in [u for u in units if units[u]["complex"] == c]:
            cols.append(u)
            xs[u] = x
            x += 1
        x += 0.45
    width = x - 0.45
    nr = len(tips)
    x_lo = -1.25                                    # room for the centromere marks left of the first gene
    cw, rh = 0.165, 0.25                            # inches per gene column and per genome row
    name_rows = max(len(u) for u in cols + ["centromere"]) * 7 * 0.62 / 72 / rh   # rotated gene names, in rows
    cx_row = -(0.25 + name_rows + 0.35)             # where the complex names stand, in rows above the grid
    tree_w, lab_w, left, right = 1.6, 1.0, 0.1, 0.12
    top, bottom = 0.3 + (-cx_row + 0.7) * rh, 0.8
    grid_w = (width - x_lo + 0.1) * cw
    fw = left + tree_w + lab_w + grid_w + right
    fh = top + nr * rh + bottom
    fig = plt.figure(figsize=(fw, fh))
    at = fig.add_axes([left / fw, bottom / fh, tree_w / fw, nr * rh / fh])
    ag = fig.add_axes([(left + tree_w + lab_w) / fw, bottom / fh, grid_w / fw, nr * rh / fh])
    dark, light = "#1F1F1F", "#A6A6A6"
    for n in nodes:                                 # the tree (a cladogram: branch lengths are not drawn)
        if not n.children:
            continue
        x0, _ = pos[id(n)]
        ys = [pos[id(c)][1] for c in n.children]
        at.plot([x0, x0], [min(ys), max(ys)], color=dark if id(n) in holo else light,
                lw=2.2 if id(n) in holo else 0.9, solid_capstyle="butt")
        for c in n.children:
            xc, yc = pos[id(c)]
            hl = id(c) in holo
            at.plot([x0, xc], [yc, yc], color=dark if hl else light, lw=2.2 if hl else 0.9, solid_capstyle="butt")
            if id(c) in origin:                     # the transition on the branch where the lineage arose
                at.text((x0 + xc) / 2, yc - 0.1, origin[id(c)], ha="center", va="bottom", fontsize=7,
                        fontweight="bold", zorder=5,
                        bbox=dict(boxstyle="square,pad=0.08", facecolor="white", edgecolor="none"))
    for i, sp in enumerate(tips):
        at.text(depth + 0.3, i + 0.5, short_name(sp), ha="left", va="center", fontsize=7, style="italic",
                fontweight="bold" if cen.get(sp) == "holocentric" else "normal", clip_on=False)
    at.set_xlim(-0.2, depth + 0.05)
    at.set_ylim(nr, 0)
    at.axis("off")

    def frame(x0, y0, colour, lw):                  # a coloured frame edged in black: visible on light and dark cells
        ag.add_patch(Rectangle((x0 + 0.1, y0 + 0.1), 0.8, 0.8, fill=False, edgecolor="black", lw=lw + 1.3))
        ag.add_patch(Rectangle((x0 + 0.1, y0 + 0.1), 0.8, 0.8, fill=False, edgecolor=colour, lw=lw))

    pub = {(r[0], r[1]) for r in erows if r[2] != "present"}
    bad = {(r[0], r[1]) for r in erows if r[6].startswith("MISMATCH")}
    for i, sp in enumerate(tips):
        hc = cen.get(sp) == "holocentric"           # centromere type of the genome, left of its row
        ag.add_patch(Rectangle((x_lo + 0.3, i + 0.25), 0.5, 0.5, facecolor="black" if hc else "white",
                               edgecolor="black", lw=0.7))
        for u in cols:
            c = calls.get((sp, u), dict(call="not searched", extra=0))
            k = c["call"]
            blank = k in ("undetermined", "not searched")
            ag.add_patch(Rectangle((xs[u] + 0.04, i + 0.05), 0.92, 0.9, facecolor=COLOURS.get(k, "#FFFFFF"),
                                   edgecolor="#BBBBBB" if blank else "none", lw=0.5))
            if LETTER.get(k):
                ag.text(xs[u] + 0.5, i + 0.53, LETTER[k], ha="center", va="center", fontsize=7,
                        color="white" if k in ("absent", "remnant", "chimeric N-terminus") else "black")
            if (sp, u) in bad:
                frame(xs[u], i, "#FFD21F", 1.6)
            elif (sp, u) in pub:
                frame(xs[u], i, "white", 0.9)
            if k in PRESENT and c.get("extra", 0) >= 1:
                ag.add_patch(Polygon([(xs[u] + 0.96, i + 0.05), (xs[u] + 0.96, i + 0.5), (xs[u] + 0.5, i + 0.05)],
                                     closed=True, facecolor="black", edgecolor="white", lw=0.4, zorder=4))
    ag.set_xlim(x_lo, width + 0.1)
    ag.set_ylim(nr, 0)
    ag.axis("off")
    ag.text(x_lo + 0.55, -0.25, "centromere", rotation=90, ha="center", va="bottom", fontsize=7)
    for u in cols:
        ag.text(xs[u] + 0.5, -0.25, u, rotation=90, ha="center", va="bottom", fontsize=7)
    for c in cx_order:                              # complex names over their groups (1-gene groups: the gene name)
        us = [u for u in cols if units[u]["complex"] == c]
        if len(us) >= 3:
            x0, x1 = xs[us[0]], xs[us[-1]] + 1
            ag.plot([x0 + 0.1, x1 - 0.1], [cx_row, cx_row], color="black", lw=0.6, clip_on=False)
            ag.text((x0 + x1) / 2, cx_row - 0.15, c, ha="center", va="bottom", fontsize=7, clip_on=False)
    tri = Line2D([], [], marker=(3, 0, 0), color="black", lw=0, markersize=5,
                 label="extra copies (more than the genome's usual copies per gene)")
    handles = [Patch(facecolor=COLOURS[k], edgecolor="#9A9A9A", label=f"{k} ({LETTER.get(k) or 'no letter'})")
               for k in ("intact", "truncated", "chimeric N-terminus", "remnant", "absent", "undetermined")]
    handles += [Line2D([], [], color=dark, lw=2.2, label="holocentric lineage (T: where it arose)"),
                Line2D([], [], color=light, lw=0.9, label="monocentric lineage"),
                Patch(facecolor="black", edgecolor="black", label="holocentric genome"),
                Patch(facecolor="white", edgecolor="black", label="monocentric genome"),
                Patch(facecolor="#E3E3E3", edgecolor="black", lw=1.4, label="published change, reproduced (frame)"),
                Patch(facecolor="#E3E3E3", edgecolor="#E0B000", lw=1.8,
                      label="published call, not reproduced (yellow frame)"),
                tri]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.01, 0.0), ncol=5 if len(cols) > 30 else 3,
               frameon=False, fontsize=7, handlelength=1.5, columnspacing=1.3)
    fig.text(0.01, 1 - 0.08 / fh, "Panel genes on the declared species tree (holocentric genomes in bold)", fontsize=7,
             va="top")
    if note:
        fig.text(0.01, 1 + 0.05 / fh, note, fontsize=8, fontweight="bold", va="bottom")
    fig.savefig(os.path.join(pdir, "panel.png"), dpi=300, bbox_inches="tight", pad_inches=0.05)
    fig.savefig(os.path.join(pdir, "panel.pdf"), bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("prepare", "search", "call"):
        p = sub.add_parser(name)
        p.add_argument("--config", required=True)
        p.add_argument("--panel", default=PANEL)
        p.add_argument("--threads", type=int, default=8)
        if name in ("prepare", "call"):
            p.add_argument("--diamond")
        if name == "prepare":
            p.add_argument("--arabidopsis", default=ARABIDOPSIS, help="folder of the Arabidopsis download")
        if name == "search":
            p.add_argument("--species", required=True)
            p.add_argument("--miniprot")
        if name == "call":
            p.add_argument("--expected", default=EXPECTED)
    a = ap.parse_args()
    cfg = load_cfg(a.config)
    {"prepare": cmd_prepare, "search": cmd_search, "call": cmd_call}[a.cmd](a, cfg)


if __name__ == "__main__":
    main()
