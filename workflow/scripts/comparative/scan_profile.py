#!/usr/bin/env python3
"""scan_profile.py -- the plan "KNL2 absence tested by profile and synteny; one tree for all kleisins" (2026-12-21),
steps "Search every assembly with a KNL2 profile" and "Check every candidate by tree": is a panel gene (KNL2) truly
absent from a genome, or too divergent for the panel's miniprot search?

The panel (scan_panel.py, plan step 5) aligns proteins to each genome with miniprot, whose seeds need stretches of
near-identical protein; it found no KNL2 locus in 6 genomes whose annotation has KNL2 (Nepenthes among them) and
missed the published Chionographis copy. A profile HMM scores every position against what the gene's family
tolerates there, and six-frame ORFs need no gene model, so this search can see a divergent or unannotated copy.

Terms
  classes    one per Arabidopsis locus of the gene (KNL2: AT5G02520 alpha-KNL2, AT1G58210 beta-KNL2): each member
             (members.tsv) goes to its nearest Arabidopsis locus (round 1), or to the class of the round-1 member
             it hit (round 2)
  profile    per class, MAFFT L-INS-i of its members and its Arabidopsis protein, hmmbuild; the classes' models in
             one file. "all": every member. "minus_<species>": that genome's members left out, so a control genome
             is searched as a genome without its own copy in the profile is
  ORFs       esl-translate -W -l 20 of every sequence of the assembly the panel searched (genomes.tsv: _chr.fa with
             every haplotype, and the unplaced/debris file unless it repeats _chr.fa): stop-to-stop open reading
             frames, so exons are found without a gene model
  hit        a domain of an ORF or protein with independent E-value (i-Evalue) <= 1e-3, at a fixed database size
             (-Z and --domZ 2e7) so that the threshold means the same bit score in every genome
  locus      hits of one profile within 20 kb of each other on one sequence and strand
  control    a genome with the gene: recovered when a locus of its minus profile overlaps an annotated member; a
             genome without members (Chionographis, whose copy our annotation missed): when a locus of the "all"
             profile overlaps a known model of the gene (--control-models: Kuo et al.'s published KNL2, placed on our
             assembly), else when a candidate there is confirmed by the tree
  candidate  a locus of the "all" profile that overlaps no annotated member of the gene; its ORF segments, in
             genomic order, are its sequence for the tree
  confirmed  a candidate inside the clade of the gene's plant proteins (members and Arabidopsis), in the ML tree and
             in >= 95% of its 1000 UFBoot trees, in a tree with non-plant SANTA proteins as outgroup (a fungal
             contaminant falls outside). The plant clade, in each tree: rooted on a non-plant protein, the smallest
             clade holding every plant protein, none if a non-plant protein falls inside it. Counted per candidate,
             so that a short fragment that wanders does not lower the support of the others. MAFFT on one thread and
             IQ-TREE on one thread (-T 1, --seed 1): the same input gives the same tree
Verdict per searched genome that is no control (fixed before results; the plan's decision of 2026-12-21)
  present       a confirmed candidate
  absent        every control recovered, no confirmed candidate, and the gene's slot found empty by the synteny run
                from Nepenthes (scan_synteny.py --out-dir synteny_knl2; with --synteny-source, only the slots found
                from that genome count, as the plan says: every one empty and free of gaps and sequence ends)
  not settled   anything else, with the reason
A sequence file that esl-translate or hmmsearch refuses (a character outside its alphabet, such as "-" or a digit)
is searched as a copy in which such characters are read as N (DNA) or X (protein), and "-" and "." are dropped
from proteins; the search output says so. An unplaced/debris file without a FASTA record (an empty file) is
skipped, and the output says so.

subcommands, from the repository root:
  build   --config C --unit KNL2 --phylo-bin B [--leave-out SP,SP] [--threads N]
          -> <out>/profile/<unit>/profiles/all.hmm, minus_<SP>.hmm, classes.tsv, build.log
  search  --config C --unit KNL2 --species SP --phylo-bin B [--threads N] [--keep-orfs]
          -> <out>/profile/<unit>/hits/<SP>.<profile>.<chr|extra|proteome>.domtbl, <SP>.<chr|extra>.hit_orfs.faa,
             <SP>.done
  read    --config C --unit KNL2 --controls SP,SP
          -> <out>/profile/<unit>/hits.tsv, loci.tsv, candidates.tsv, candidates.faa, summary.txt
  tree    --config C --unit KNL2 --controls SP,SP --phylo-bin B --outgroups FASTA [--synteny-dir D]
          [--synteny-source SP] [--control-models CSV] [--threads N]
          -> <out>/profile/<unit>/tree/ (alignment, IQ-TREE files), placements.tsv; appends to summary.txt; then
             verdict
  verdict --config C --unit KNL2 --controls SP,SP [--control-models CSV] [--synteny-dir D] [--synteny-source SP]
          -> <out>/profile/<unit>/verdict.tsv, verdict.txt (the gate and a verdict per genome; seconds, no tree)
Standard library and PyYAML; MAFFT, trimAl, IQ-TREE 3 and HMMER 3.4 (hmmbuild, hmmsearch, esl-translate) from the
phylo env.
"""
import argparse
import collections
import csv
import os
import re
import shutil
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scan_gene_trees import (UFBOOT_OK, clean, family_clade, fmt_support, parse_newick, read_fasta,  # noqa: E402
                             sister_of, species_codes, support)
from scan_genome_check import extra_is_copy, load_cfg  # noqa: E402
from scan_panel import PANEL, read_panel  # noqa: E402
from scan_rbh import read_tsv, write_tsv  # noqa: E402
from scan_synteny import gene_table  # noqa: E402

PROTEINS = "results/comparative/gene_scan/orthofinder_input/{sp}.fa"
GFF3 = "results/{sp}/annotation/final/{sp}.final.gff3"
Z = 20_000_000                 # hmmsearch -Z and --domZ: one database size for every genome
MIN_ORF = 20                   # esl-translate -l
EVAL_CALL = 1e-3               # a hit (the plan's verdict rule)
EVAL_KEEP = 1.0                # written to hits.tsv
EVAL_SAVE = 1e-2               # ORFs saved for candidate sequences
MERGE_BP = 20_000              # hits within this distance on one sequence and strand make one locus
PAD_AA = 10                    # residues kept beyond a domain's envelope in a candidate's sequence
MAX_CAND = 100                 # candidates in the tree, best first


def odir_of(cfg, unit):
    return os.path.join(cfg["out"], "profile", clean(unit))


def run(cmd, log, stdout=None, check=True):
    log.write("$ " + " ".join(cmd) + "\n")
    log.flush()
    p = subprocess.run(cmd, stdout=stdout or subprocess.DEVNULL, stderr=log)
    if p.returncode != 0 and check:
        sys.exit(f"failed (exit {p.returncode}): {' '.join(cmd[:3])} ... (see {log.name})")
    return p.returncode


DNA_OK = b"ACGTURYMKSWHBVDNXacgturymkswhbvdnx"


def has_record(path):
    """True when the file's first non-blank line is a FASTA header"""
    with open(path, "rb") as fh:
        for line in fh:
            if line.strip():
                return line.startswith(b">")
    return False


def plant_side(root, order, plant, outs):
    """rooted on a non-plant protein: (the smallest clade holding every plant protein, its node), or (None, None)
    when a non-plant protein falls inside it"""
    allv = root.leaves
    present = sorted(outs & allv)
    o = present[0] if present else None
    best, node = None, None
    for n in order:
        if n is root:
            continue
        side = n.leaves if (o is None or o not in n.leaves) else allv - n.leaves
        if plant <= side and (best is None or len(side) < len(best)):
            best, node = side, n
    if best is None or best & outs:
        return None, None
    return best, node


def sanitize(src, dst, kind):
    """copy of a FASTA whose sequence lines hold only what HMMER reads: DNA -> other characters become N; protein ->
    "-", "." and blanks dropped, characters other than letters and "*" become X. Returns the characters changed."""
    if kind == "dna":
        allowed, fill, drop = DNA_OK, ord("N"), b""
    else:
        allowed, fill, drop = bytes(range(65, 91)) + bytes(range(97, 123)) + b"*", ord("X"), b"-. \t\r"
    table = bytes(c if c in allowed else fill for c in range(256))
    n = 0
    with open(src, "rb") as fh, open(dst, "wb") as fo:
        for line in fh:
            if line.startswith(b">"):
                fo.write(line)
                continue
            body = line.rstrip(b"\r\n")
            kept = body.translate(None, drop) if drop else body
            n += len(body) - len(kept) + len(kept.translate(None, allowed))
            fo.write(kept.translate(table) + b"\n")
    return n


def write_fasta(path, items):
    with open(path, "w") as fh:
        for k, s in items:
            fh.write(f">{k}\n")
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + "\n")


def unit_members(pdir, unit):
    return [r for r in read_tsv(os.path.join(pdir, "members.tsv")) if r["unit"] == unit]


def classify(members, agis):
    """members.tsv rows -> {(species, gene): AGI}, [unresolved (species, gene)]"""
    cls, todo = {}, []
    for r in members:
        hits = [h[3:] for h in (r.get("best_hit") or "").split(",") if h.startswith("AT|")]
        hits = [h for h in hits if h in agis]
        if hits:
            cls[(r["species"], r["gene"])] = hits[0]
        else:
            todo.append(r)
    for _ in range(3):                       # round-2 members take the class of the member they hit
        left = []
        for r in todo:
            via = [tuple(h.split("|", 1)) for h in (r.get("best_hit") or "").split(",") if "|" in h]
            got = [cls[v] for v in via if v in cls]
            if got:
                cls[(r["species"], r["gene"])] = got[0]
            else:
                left.append(r)
        todo = left
    return cls, [(r["species"], r["gene"]) for r in todo]


# ------------------------------------------------------------------------------------------------ build
def cmd_build(a, cfg, pdir, odir, say):
    units, _ = read_panel(a.panel)
    if a.unit not in units:
        sys.exit(f"{a.unit}: not a panel gene")
    agis, names = units[a.unit]["agis"], units[a.unit]["names"]
    members = unit_members(pdir, a.unit)
    cls, unresolved = classify(members, agis)
    at = read_fasta(os.path.join(pdir, "at_panel.faa"))
    want = collections.defaultdict(set)
    for sp, g in cls:
        want[sp].add(g)
    seq = {}
    for sp, ids in want.items():
        for g, s in read_fasta(PROTEINS.format(sp=sp), ids).items():
            seq[(sp, g)] = s
    code = species_codes(sorted({sp for sp, _ in cls}))
    pdir_out = os.path.join(odir, "profiles")
    os.makedirs(pdir_out, exist_ok=True)
    B = a.phylo_bin
    log = open(os.path.join(pdir_out, "build.log"), "w")
    sets = {"all": set()}
    for sp in [x for x in (a.leave_out or "").split(",") if x]:
        if any(s == sp for s, _ in cls):
            sets[f"minus_{sp}"] = {sp}
    rows = [[sp, g, agi, len(seq.get((sp, g), ""))] for (sp, g), agi in sorted(cls.items())]
    write_tsv(os.path.join(pdir_out, "classes.tsv"), ["species", "gene", "class", "length"], rows)
    say(f"{a.unit}: {len(members)} members, " + ", ".join(
        f"{nm} ({agi}) {sum(1 for c in cls.values() if c == agi)}" for agi, nm in zip(agis, names))
        + (f"; unresolved {len(unresolved)}: {', '.join(f'{s}|{g}' for s, g in unresolved)}" if unresolved else ""))
    for name, drop in sets.items():
        parts = []
        for agi, nm in zip(agis, names):
            items = [(f"{code[sp]}__{clean(g)}", seq[(sp, g)]) for (sp, g), c in sorted(cls.items())
                     if c == agi and sp not in drop and seq.get((sp, g))]
            if f"AT|{agi}" in at:
                items.append((f"Ath__{clean(nm)}", at[f"AT|{agi}"]))
            if not items:
                continue
            base = os.path.join(pdir_out, f"{name}.{agi}")
            write_fasta(base + ".faa", items)
            if len(items) > 1:
                with open(base + ".aln.faa", "w") as fo:
                    run([os.path.join(B, "mafft"), "--localpair", "--maxiterate", "1000", "--preservecase",
                         "--thread", "1", base + ".faa"], log, stdout=fo)
            else:
                shutil.copy(base + ".faa", base + ".aln.faa")
            run([os.path.join(B, "hmmbuild"), "--amino", "--informat", "afa", "--cpu", str(a.threads), "-n",
                 f"{clean(a.unit)}_{agi}", base + ".hmm", base + ".aln.faa"], log)
            parts.append((agi, nm, len(items), base + ".hmm"))
        with open(os.path.join(pdir_out, f"{name}.hmm"), "w") as fo:
            for _, _, _, h in parts:
                fo.write(open(h).read())
        say(f"  profile {name}: " + "; ".join(f"{nm} from {n} proteins" for _, nm, n, _ in parts)
            + (f" (left out: {', '.join(sorted(drop))})" if drop else ""))
    say(f"written: {pdir_out}/<profile>.hmm, classes.tsv")


# ------------------------------------------------------------------------------------------------ search
def domtbl(path):
    """hmmsearch --domtblout -> dict per domain"""
    out = []
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split(None, 22)
            if len(f) < 22:
                continue
            out.append(dict(target=f[0], tlen=int(f[2]), model=f[3], qlen=int(f[5]), ie=float(f[12]),
                            score=float(f[13]), hmm_from=int(f[15]), hmm_to=int(f[16]), env_from=int(f[19]),
                            env_to=int(f[20]), desc=f[22] if len(f) > 22 else ""))
    return out


def cmd_search(a, cfg, pdir, odir, say):
    sp = a.species
    G = {r["species"]: r for r in read_tsv(os.path.join(pdir, "genomes.tsv"))}
    if sp not in G or not G[sp].get("chr_fa"):
        sys.exit(f"{sp}: no genome in {pdir}/genomes.tsv")
    prof_dir, hits = os.path.join(odir, "profiles"), os.path.join(odir, "hits")
    os.makedirs(hits, exist_ok=True)
    profs = ["all"] + ([f"minus_{sp}"] if os.path.exists(os.path.join(prof_dir, f"minus_{sp}.hmm")) else [])
    for p in profs:
        if not os.path.exists(os.path.join(prof_dir, f"{p}.hmm")):
            sys.exit(f"{prof_dir}/{p}.hmm missing: run build first")
    B = a.phylo_bin
    work = os.path.join(odir, "work", sp)
    os.makedirs(work, exist_ok=True)
    log = open(os.path.join(hits, f"{sp}.log"), "w")
    t0 = time.time()
    files = [("chr", G[sp]["chr_fa"])]
    ex = G[sp].get("extra_fa") or ""
    if ex and os.path.exists(ex) and not has_record(ex):
        say(f"{sp}: {ex} holds no FASTA record (an empty file): skipped")
    elif ex and os.path.exists(ex):
        copy, same, n = extra_is_copy(G[sp]["chr_fa"], ex)
        if copy:
            say(f"{sp}: {ex} skipped (repeats {same} of the {n} _chr.fa lengths)")
        else:
            files.append(("extra", ex))
    for tag, fa in files:
        orfs = os.path.join(work, f"{tag}.orfs.faa")
        with open(orfs, "w") as fo:
            rc = run([os.path.join(B, "esl-translate"), "-W", "-l", str(MIN_ORF), fa], log, stdout=fo, check=False)
        if rc != 0:                                    # a character esl-translate refuses: translate a cleaned copy
            clean_fa = os.path.join(work, f"{tag}.clean.fa")
            n_bad = sanitize(fa, clean_fa, "dna")
            say(f"{sp}: esl-translate refused {os.path.basename(fa)} (exit {rc}); a copy with {n_bad} characters "
                "outside the DNA alphabet read as N is translated instead")
            with open(orfs, "w") as fo:
                run([os.path.join(B, "esl-translate"), "-W", "-l", str(MIN_ORF), clean_fa], log, stdout=fo)
            os.remove(clean_fa)
        if os.path.getsize(orfs) == 0:                 # hmmsearch refuses an empty file
            for p in profs:
                open(os.path.join(hits, f"{sp}.{p}.{tag}.domtbl"), "w").close()
            open(os.path.join(hits, f"{sp}.{tag}.hit_orfs.faa"), "w").close()
            say(f"{sp}: {tag} ({os.path.basename(fa)}) holds no ORF of {MIN_ORF} aa or more: nothing to search")
            continue
        keep = set()
        for p in profs:
            dt = os.path.join(hits, f"{sp}.{p}.{tag}.domtbl")
            run([os.path.join(B, "hmmsearch"), "--cpu", str(a.threads), "--noali", "-Z", str(Z), "--domZ", str(Z),
                 "-E", str(EVAL_KEEP), "--domE", str(EVAL_KEEP), "--domtblout", dt,
                 os.path.join(prof_dir, f"{p}.hmm"), orfs], log)
            keep |= {d["target"] for d in domtbl(dt) if d["ie"] <= EVAL_SAVE}
        with open(os.path.join(hits, f"{sp}.{tag}.hit_orfs.faa"), "w") as fo, open(orfs) as fh:
            on = False
            for line in fh:
                if line.startswith(">"):
                    on = line[1:].split(None, 1)[0] in keep
                if on:
                    fo.write(line)
        if not a.keep_orfs:
            os.remove(orfs)
        say(f"{sp}: {tag} searched ({os.path.basename(fa)}), {len(keep)} ORFs at i-Evalue <= {EVAL_SAVE:g} kept")
    prot = PROTEINS.format(sp=sp)
    if os.path.exists(prot):
        src = prot
        for p in profs:
            cmd = [os.path.join(B, "hmmsearch"), "--cpu", str(a.threads), "--noali", "-Z", str(Z), "--domZ", str(Z),
                   "-E", str(EVAL_KEEP), "--domE", str(EVAL_KEEP), "--domtblout",
                   os.path.join(hits, f"{sp}.{p}.proteome.domtbl"), os.path.join(prof_dir, f"{p}.hmm")]
            rc = run(cmd + [src], log, check=(src != prot))
            if rc != 0:                                # a character hmmsearch refuses: search a cleaned copy
                src = os.path.join(work, "proteome.clean.faa")
                n_bad = sanitize(prot, src, "protein")
                say(f"{sp}: hmmsearch refused {os.path.basename(prot)} (exit {rc}); a copy with {n_bad} characters "
                    "dropped or read as X is searched instead")
                run(cmd + [src], log)
    if not a.keep_orfs:
        shutil.rmtree(work, ignore_errors=True)
    with open(os.path.join(hits, f"{sp}.done"), "w") as fh:
        fh.write(f"seconds\t{round(time.time() - t0)}\nprofiles\t{','.join(profs)}\nfiles\t"
                 f"{','.join(t for t, _ in files)}\n")
    say(f"{sp}: done in {round(time.time() - t0)} s (profiles {', '.join(profs)})")


# ------------------------------------------------------------------------------------------------ read
def genomic(d):
    """an ORF domain -> (sequence, start, end, strand) of its envelope on the genome, or None"""
    m = re.search(r"source=(\S+) coords=(\d+)\.\.(\d+)", d["desc"])
    if not m:
        return None
    s, a, b = m.group(1), int(m.group(2)), int(m.group(3))
    if a <= b:
        return s, a + (d["env_from"] - 1) * 3, a + d["env_to"] * 3 - 1, "+"
    return s, a - d["env_to"] * 3 + 1, a - (d["env_from"] - 1) * 3, "-"


def searched(odir):
    return sorted(f[:-5] for f in os.listdir(os.path.join(odir, "hits")) if f.endswith(".done")) \
        if os.path.isdir(os.path.join(odir, "hits")) else []


def member_genes(pdir, unit):
    """{species: {gene id in the GFF3: protein id}} of the unit's members"""
    out = collections.defaultdict(dict)
    tabs = {}
    for r in unit_members(pdir, unit):
        sp = r["species"]
        if sp not in tabs:
            tabs[sp] = gene_table(GFF3.format(sp=sp))
        _, alias = tabs[sp]
        out[sp][alias.get(r["gene"], r["gene"])] = r["gene"]
    return out, tabs


def build_loci(rows):
    """hit rows of one genome and profile (i-Evalue <= EVAL_CALL) -> loci"""
    by = collections.defaultdict(list)
    for r in rows:
        by[(r["file"], r["seq"], r["strand"])].append(r)
    loci = []
    for (f, s, st), lst in by.items():
        lst.sort(key=lambda r: r["start"])
        cur = None
        for r in lst:
            if cur and r["start"] <= cur["end"] + MERGE_BP:
                cur["end"] = max(cur["end"], r["end"])
                cur["hits"].append(r)
            else:
                cur = dict(file=f, seq=s, strand=st, start=r["start"], end=r["end"], hits=[r])
                loci.append(cur)
    for L in loci:
        L["ie"] = min(r["ie"] for r in L["hits"])
        L["score"] = max(r["score"] for r in L["hits"])
        cov = {}
        for m in {r["model"] for r in L["hits"]}:
            iv = sorted((r["hmm_from"], r["hmm_to"]) for r in L["hits"] if r["model"] == m)
            n, end = 0, 0
            for x, y in iv:
                if y > end:
                    n += y - max(x, end + 1) + 1
                    end = y
            cov[m] = n / max(1, next(r["qlen"] for r in L["hits"] if r["model"] == m))
        L["cover"] = cov
    return loci


def cmd_read(a, cfg, pdir, odir, say):
    sps = searched(odir)
    if not sps:
        sys.exit(f"{odir}/hits: no genome searched yet")
    controls = [x for x in (a.controls or "").split(",") if x]
    mem, tabs = member_genes(pdir, a.unit)
    hits = os.path.join(odir, "hits")
    all_rows, loci_all, prot_hits = [], [], []
    for sp in sps:
        if sp not in tabs:
            tabs[sp] = gene_table(GFF3.format(sp=sp))
        by, alias = tabs[sp]
        profs = [x for x in open(os.path.join(hits, f"{sp}.done")).read().split("profiles\t")[1].split("\n")[0]
                 .split(",") if x]
        for p in profs:
            rows = []
            for tag in ("chr", "extra"):
                for d in domtbl(os.path.join(hits, f"{sp}.{p}.{tag}.domtbl")):
                    g = genomic(d)
                    if not g:
                        continue
                    r = dict(species=sp, profile=p, file=tag, model=d["model"], target=d["target"], seq=g[0],
                             start=g[1], end=g[2], strand=g[3], ie=d["ie"], score=d["score"], hmm_from=d["hmm_from"],
                             hmm_to=d["hmm_to"], qlen=d["qlen"], env_from=d["env_from"], env_to=d["env_to"])
                    all_rows.append(r)
                    if d["ie"] <= EVAL_CALL:
                        rows.append(r)
            for L in build_loci(rows):
                genes = [gid for s0, e0, gid in by.get(L["seq"], []) if s0 <= L["end"] and e0 >= L["start"]]
                L.update(species=sp, profile=p, genes=genes, member=[g for g in genes if g in mem.get(sp, {})])
                loci_all.append(L)
            for d in domtbl(os.path.join(hits, f"{sp}.{p}.proteome.domtbl")):
                if d["ie"] <= EVAL_CALL:
                    gid = alias.get(d["target"], d["target"])
                    prot_hits.append(dict(species=sp, profile=p, protein=d["target"], model=d["model"], ie=d["ie"],
                                          member=gid in mem.get(sp, {}) or d["target"] in mem.get(sp, {}).values()))
    write_tsv(os.path.join(odir, "hits.tsv"),
              ["species", "profile", "file", "model", "orf", "sequence", "start", "end", "strand", "i_evalue",
               "score", "hmm_from", "hmm_to", "model_length"],
              [[r["species"], r["profile"], r["file"], r["model"], r["target"], r["seq"], r["start"], r["end"],
                r["strand"], f"{r['ie']:.2e}", r["score"], r["hmm_from"], r["hmm_to"], r["qlen"]] for r in all_rows])
    write_tsv(os.path.join(odir, "loci.tsv"),
              ["species", "profile", "file", "sequence", "start", "end", "strand", "best_i_evalue", "best_score",
               "model_cover", "n_domains", "annotated_genes", "members"],
              [[L["species"], L["profile"], L["file"], L["seq"], L["start"], L["end"], L["strand"], f"{L['ie']:.2e}",
                L["score"], ";".join(f"{m}:{c:.2f}" for m, c in sorted(L["cover"].items())), len(L["hits"]),
                ",".join(L["genes"]), ",".join(L["member"])] for L in loci_all])
    # candidates: loci of the all profile over no member, with their ORF segments
    orfs = {}
    for sp in sps:
        for tag in ("chr", "extra"):
            fn = os.path.join(hits, f"{sp}.{tag}.hit_orfs.faa")
            if os.path.exists(fn):
                for k, s in read_fasta(fn).items():
                    orfs[(sp, tag, k)] = s
    code = species_codes(sorted(set(sps) | set(mem)))
    cands = sorted((L for L in loci_all if L["profile"] == "all" and not L["member"]), key=lambda L: L["ie"])
    crow, cfa = [], []
    for i, L in enumerate(cands):
        segs = collections.defaultdict(lambda: [10 ** 9, 0])
        for r in L["hits"]:
            sg = segs[r["target"]]
            sg[0], sg[1] = min(sg[0], r["env_from"]), max(sg[1], r["env_to"])
        parts = []
        for orf, (x, y) in segs.items():
            s = orfs.get((L["species"], L["file"], orf), "")
            if s:
                pos = min(r["start"] for r in L["hits"] if r["target"] == orf)
                parts.append((pos, s[max(0, x - 1 - PAD_AA):y + PAD_AA]))
        parts.sort(key=lambda t: t[0], reverse=(L["strand"] == "-"))
        cs = "".join(p for _, p in parts)
        lab = f"CAND__{code[L['species']]}__{clean(L['seq'])}_{L['start']}"
        L["label"] = lab
        best_model = min(L["hits"], key=lambda r: r["ie"])["model"]
        crow.append([lab, L["species"], L["file"], L["seq"], L["start"], L["end"], L["strand"], f"{L['ie']:.2e}",
                     L["score"], best_model, ";".join(f"{m}:{c:.2f}" for m, c in sorted(L["cover"].items())),
                     ",".join(L["genes"]), len(cs)])
        if cs and i < MAX_CAND:
            cfa.append((lab, cs))
    write_tsv(os.path.join(odir, "candidates.tsv"),
              ["label", "species", "file", "sequence", "start", "end", "strand", "best_i_evalue", "best_score",
               "best_model", "model_cover", "annotated_genes", "length"], crow)
    write_fasta(os.path.join(odir, "candidates.faa"), cfa)
    # summary
    lines = [f"scan_profile.py read: {a.unit}; {len(sps)} genomes searched; a hit is a domain at i-Evalue <= "
             f"{EVAL_CALL:g} (database size fixed at {Z:.0e}); loci join hits within {MERGE_BP // 1000} kb"]
    for sp in sps:
        role = "control" if sp in controls else "searched"
        L_sp = [L for L in loci_all if L["species"] == sp]
        nm = len(mem.get(sp, {}))
        lines.append(f"  {sp} ({role}; {nm} annotated member{'s' if nm != 1 else ''})")
        for p in sorted({L["profile"] for L in L_sp} | ({"all"} if not L_sp else set())):
            Ls = [L for L in L_sp if L["profile"] == p]
            known = [L for L in Ls if L["member"]]
            new = [L for L in Ls if not L["member"]]
            lines.append(f"    profile {p}: {len(Ls)} loci; over a member: {len(known)}; new: {len(new)}")
            for L in sorted(new, key=lambda x: x["ie"])[:6]:
                lines.append(f"      new {L['file']} {L['seq']}:{L['start'] / 1e6:.3f}-{L['end'] / 1e6:.3f} Mb "
                             f"{L['strand']}  i-Evalue {L['ie']:.1e}  score {L['score']:.1f}  cover "
                             + ", ".join(f"{m.split('_')[-1]} {c:.2f}" for m, c in sorted(L["cover"].items()))
                             + (f"  genes {','.join(L['genes'][:3])}" if L["genes"] else "  no annotated gene"))
        ph = [h for h in prot_hits if h["species"] == sp and h["profile"] == "all"]
        if ph:
            lines.append(f"    proteome (all): {len(ph)} domain hits; proteins: "
                         + ", ".join(sorted({h['protein'] + ('' if h['member'] else ' (no member)') for h in ph}))[:300])
        if sp in controls:
            if nm:
                rec = {p: any(L["member"] for L in L_sp if L["profile"] == p) for p in ("all", f"minus_{sp}")}
                ran = os.path.exists(os.path.join(odir, "profiles", f"minus_{sp}.hmm"))
                lines.append(f"    control: recovered with the full profile: {'yes' if rec['all'] else 'NO'}; "
                             f"without its own copy (minus_{sp}): "
                             + (("yes" if rec[f"minus_{sp}"] else "NO") if ran else "not built"))
            else:
                lines.append("    control without an annotated member: recovered only if the tree confirms a "
                             "candidate here")
    open(os.path.join(odir, "summary.txt"), "w").write("\n".join(lines) + "\n")
    for x in lines:
        say(x)
    say(f"written: {odir}/summary.txt, hits.tsv, loci.tsv, candidates.tsv, candidates.faa ({len(cfa)} candidates)")


# ------------------------------------------------------------------------------------------------ tree
def cmd_tree(a, cfg, pdir, odir, say):
    controls = [x for x in (a.controls or "").split(",") if x]
    sps = searched(odir)
    units, _ = read_panel(a.panel)
    agis, names = units[a.unit]["agis"], units[a.unit]["names"]
    cls_rows = read_tsv(os.path.join(odir, "profiles", "classes.tsv"))
    at = read_fasta(os.path.join(pdir, "at_panel.faa"))
    cand_rows = {r["label"]: r for r in read_tsv(os.path.join(odir, "candidates.tsv"))}
    cand = read_fasta(os.path.join(odir, "candidates.faa"))
    mem, _ = member_genes(pdir, a.unit)
    loci = read_tsv(os.path.join(odir, "loci.tsv"))
    lines = []
    placed = {}
    if cand:
        want = collections.defaultdict(set)
        for r in cls_rows:
            want[r["species"]].add(r["gene"])
        code = species_codes(sorted(set(want) | {r["species"] for r in cand_rows.values()}))
        items, label_class = [], {}
        for sp, ids in sorted(want.items()):
            for g, s in sorted(read_fasta(PROTEINS.format(sp=sp), ids).items()):
                c = next(r["class"] for r in cls_rows if r["species"] == sp and r["gene"] == g)
                lab = f"{code[sp]}__{clean(g)}__{c}"
                items.append((lab, s))
                label_class[lab] = c
        for agi, nm in zip(agis, names):
            if f"AT|{agi}" in at:
                lab = f"Ath__{clean(nm)}__{agi}"
                items.append((lab, at[f"AT|{agi}"]))
                label_class[lab] = agi
        plant = set(label_class)
        out_items = [(f"OUT__{clean(k)}", s) for k, s in read_fasta(a.outgroups).items()] \
            if a.outgroups and os.path.exists(a.outgroups) else []
        outs = {k for k, _ in out_items}
        items += out_items + sorted(cand.items())
        td = os.path.join(odir, "tree")
        os.makedirs(td, exist_ok=True)
        fa, aln, trim, pre = (os.path.join(td, x) for x in ("input.faa", "aln.faa", "trim.faa", "tree"))
        write_fasta(fa, items)
        log = open(os.path.join(td, "tree.log"), "w")
        B = a.phylo_bin
        with open(aln, "w") as fo:
            run([os.path.join(B, "mafft"), "--localpair", "--maxiterate", "1000", "--thread", "1", fa],
                log, stdout=fo)
        run([os.path.join(B, "trimal"), "-in", aln, "-out", trim, "-fasta", "-automated1"], log)
        ncol = sum(len(x.strip()) for x in open(trim).read().split(">")[1].split("\n")[1:]) \
            if os.path.exists(trim) and os.path.getsize(trim) else 0
        use = trim if ncol >= 30 else aln
        run([os.path.join(B, "iqtree3"), "-s", use, "-m", "MFP", "-B", "1000", "--bnni", "--alrt", "1000", "-T",
             "1", "--seed", "1", "-wbt", "--prefix", pre, "-redo", "--quiet"], log)
        root, order = parse_newick(open(pre + ".treefile").read())
        leaf = {n.name: n for n in order if not n.children}
        pl = frozenset(plant & set(leaf))
        side, edge = plant_side(root, order, pl, outs)
        if side is None:                               # no plant clade in the ML tree: report the nearest thing
            side, edge = family_clade(root, order, pl)
            side = frozenset()
        sup = support(edge.name) if edge is not None and edge.children else (None, None)
        boot, nboot = collections.Counter(), 0
        if os.path.exists(pre + ".ufboot"):
            for line in open(pre + ".ufboot"):
                if not line.strip():
                    continue
                broot, border = parse_newick(line)
                bside, _ = plant_side(broot, border, pl, outs)
                nboot += 1
                for lab in cand:
                    boot[lab] += bool(bside) and lab in bside
        sub = {}
        for agi in agis:
            U = frozenset(k for k, c in label_class.items() if c == agi and k in leaf)
            if U:
                sub[agi] = family_clade(root, order, U)
        lines.append(f"scan_profile.py tree: {len(cand)} candidates with {len(plant)} plant {a.unit} proteins and "
                     f"{len(outs)} non-plant SANTA proteins; trimAl kept {ncol} columns"
                     + ("" if use == trim else " (too few: the untrimmed alignment was used)"))
        lines.append(f"  the plant {a.unit} clade: {len(side & plant)} of {len(plant)} plant proteins, support "
                     f"{fmt_support(sup)}; non-plant proteins inside: {len(side & outs)}; a candidate is confirmed "
                     f"when inside it in the ML tree and in >= {UFBOOT_OK:g}% of the {nboot} UFBoot trees")
        for lab in sorted(cand, key=lambda k: float(cand_rows[k]["best_i_evalue"])):
            r = cand_rows[lab]
            inside = lab in side
            cl = [names[agis.index(g)] for g, (sd, _) in sub.items() if lab in sd]
            sis, slab = sister_of(leaf[lab], edge) if edge is not None and lab in leaf else ([], "")
            ss = ", ".join(sorted(sis))[:160]
            share = 100 * boot[lab] / nboot if nboot else 0.0
            conf = inside and share >= UFBOOT_OK
            placed[lab] = dict(row=r, inside=inside, confirmed=conf, cls=cl, sister=ss, share=share)
            lines.append(f"  {r['species']} {r['file']} {r['sequence']}:{int(r['start']) / 1e6:.3f} Mb (i-Evalue "
                         f"{float(r['best_i_evalue']):.1e}, best model {r.get('best_model', '?')}): "
                         f"{'INSIDE' if inside else 'outside'} the plant clade, in {share:.0f}% of UFBoot trees"
                         + (f" (in the {', '.join(cl)} clade)" if cl and inside else "")
                         + f"; sister {ss or '?'} ({fmt_support(support(slab)) if slab else 'none'})"
                         + ("; CONFIRMED" if conf else ""))
        write_tsv(os.path.join(odir, "placements.tsv"),
                  ["label", "species", "file", "sequence", "start", "inside_plant_clade", "inside_share_ufboot",
                   "plant_clade_ufboot", "classes", "confirmed", "sister_group"],
                  [[k, v["row"]["species"], v["row"]["file"], v["row"]["sequence"], v["row"]["start"], v["inside"],
                    f"{v['share']:.1f}", "" if sup[1] is None else f"{sup[1]:g}", ",".join(v["cls"]), v["confirmed"],
                    v["sister"]] for k, v in placed.items()])
    else:
        lines.append("scan_profile.py tree: no candidate in any genome, so no tree")
        if os.path.exists(os.path.join(odir, "placements.tsv")):
            os.remove(os.path.join(odir, "placements.tsv"))
    with open(os.path.join(odir, "summary.txt"), "a") as fh:
        fh.write("\n".join(lines) + "\n")
    for x in lines:
        say(x)
    say(f"written: {odir}/placements.tsv, tree/" if cand else "no tree")
    cmd_verdict(a, cfg, pdir, odir, say)


def cmd_verdict(a, cfg, pdir, odir, say):
    """controls' gate and a verdict per searched genome, from loci.tsv, placements.tsv and the synteny run"""
    controls = [x for x in (a.controls or "").split(",") if x]
    sps = searched(odir)
    mem, _ = member_genes(pdir, a.unit)
    loci = read_tsv(os.path.join(odir, "loci.tsv"))
    placed = {}
    current = {r["label"] for r in read_tsv(os.path.join(odir, "candidates.tsv"))} \
        if os.path.exists(os.path.join(odir, "candidates.tsv")) else set()
    if os.path.exists(os.path.join(odir, "placements.tsv")):
        for r in read_tsv(os.path.join(odir, "placements.tsv")):
            if r["label"] in current:                  # a tree of the present candidates only
                placed[r["label"]] = dict(row=r, confirmed=r["confirmed"] == "True")
    known = collections.defaultdict(list)      # gene models of a control that has no annotated member
    if a.control_models:
        with open(a.control_models) as fh:
            for r in csv.DictReader(fh):
                known[r["species"]].append(r)
    lines = []
    syn = {}
    if a.synteny_dir and a.synteny_source:
        slots = collections.defaultdict(list)          # only the slots found from that genome (the plan's rule)
        if os.path.exists(os.path.join(a.synteny_dir, "slots.tsv")):
            for r in read_tsv(os.path.join(a.synteny_dir, "slots.tsv")):
                if r["unit"] == a.unit and r["source"] == a.synteny_source:
                    slots[r["species"]].append(r)
        lines.append(f"synteny: the slots found from {a.synteny_source} alone ({a.synteny_dir}/slots.tsv)")
        for sp, sl in sorted(slots.items()):
            for r in sl:
                lines.append(f"  {sp}: {r['source_locus']} -> {r['contig']}:{int(r['start']) / 1e6:.3f}-"
                             f"{int(r['end']) / 1e6:.3f} Mb, {r['anchors']} anchors, {r['flags'] or 'no flag'}: "
                             f"{r['verdict']}")
            done = [r for r in sl if r["verdict"] in ("gene there", "fragment there", "empty")]
            if not done:
                syn[sp] = "no syntenic block"
            elif any(r["verdict"] == "gene there" for r in done):
                syn[sp] = "gene in its slot"
            elif any(r["verdict"] == "fragment there" for r in done):
                syn[sp] = "fragment in its slot"
            elif any("gap" in r["flags"] or "sequence end" in r["flags"] for r in done):
                syn[sp] = "gap or sequence end"
            else:
                syn[sp] = "slot empty"
    elif a.synteny_dir and os.path.exists(os.path.join(a.synteny_dir, "cases.tsv")):
        for r in read_tsv(os.path.join(a.synteny_dir, "cases.tsv")):
            if r["unit"] == a.unit:
                syn[r["species"]] = r["verdict"]
    gate, why = True, []
    for sp in controls:
        if sp not in sps:
            gate = False
            why.append(f"{sp} not searched")
            continue
        if mem.get(sp):
            prof = f"minus_{sp}" if os.path.exists(os.path.join(odir, "profiles", f"minus_{sp}.hmm")) else "all"
            ok = any(r["species"] == sp and r["profile"] == prof and r["members"] for r in loci)
        elif known.get(sp):                    # its gene's place is known from another annotation
            on = [(r, m) for r in loci for m in known[sp] if r["species"] == sp and r["profile"] == "all"
                  and r["sequence"] == m["sequence"] and int(r["start"]) <= int(m["end"])
                  and int(r["end"]) >= int(m["start"])]
            ok = bool(on)
            for r, m in on:
                lines.append(f"  control {sp}: a locus at {r['sequence']}:{int(r['start']) / 1e6:.3f} Mb (i-Evalue "
                             f"{float(r['best_i_evalue']):.1e}) on the known model {m['sequence']}:{m['start']}-"
                             f"{m['end']} ({m['source']})")
        else:
            ok = any(v["confirmed"] and v["row"]["species"] == sp for v in placed.values())
        if not ok:
            gate = False
            why.append(f"{sp} not recovered")
    lines.append(f"controls: {'every one recovered' if gate else 'NOT all recovered: ' + '; '.join(why)}"
                 f" ({', '.join(controls) or 'none listed'})")
    vrows = []
    for sp in [s for s in sps if s not in controls]:
        conf = [v for v in placed.values() if v["confirmed"] and v["row"]["species"] == sp]
        unconf = [v for v in placed.values() if not v["confirmed"] and v["row"]["species"] == sp]
        own = sorted({g for r in loci if r["species"] == sp and r["profile"] == "all" and r["members"]
                      for g in r["members"].split(",") if g})
        sv = syn.get(sp, "no synteny run" if not a.synteny_source else f"no slot from {a.synteny_source}")
        if conf or own:
            parts = []
            if own:
                parts.append("the profile finds its annotated member(s) " + ", ".join(own[:4])
                             + (f" and {len(own) - 4} more" if len(own) > 4 else ""))
            if conf:
                parts.append("a tree-confirmed candidate: " + ", ".join(
                    f"{c['row']['sequence']}:{int(c['row']['start']) / 1e6:.3f} Mb" for c in conf))
            v, r = "present", "; ".join(parts)
        elif gate and sv == "slot empty":
            v, r = "absent", "every control recovered, no confirmed candidate" + (
                f" ({len(unconf)} candidates not confirmed by the tree)" if unconf else "") + ", slot empty"
        else:
            parts = []
            if not gate:
                parts.append("not every control recovered")
            if sv != "slot empty":
                parts.append(f"synteny: {sv}")
            if unconf:
                parts.append(f"{len(unconf)} candidates not confirmed by the tree")
            v, r = "not settled", "; ".join(parts)
        vrows.append([sp, a.unit, v, r, sv, len(conf), len(unconf)])
        lines.append(f"  {sp}: {v.upper()} ({r})")
    write_tsv(os.path.join(odir, "verdict.tsv"),
              ["species", "unit", "verdict", "reason", "synteny", "confirmed_candidates", "other_candidates"], vrows)
    with open(os.path.join(odir, "verdict.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    for x in lines:
        say(x)
    say(f"written: {odir}/verdict.tsv, verdict.txt")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=("build", "search", "read", "tree", "verdict"))
    ap.add_argument("--config", required=True)
    ap.add_argument("--panel", default=PANEL)
    ap.add_argument("--unit", default="KNL2")
    ap.add_argument("--species", default="")
    ap.add_argument("--leave-out", default="", help="build: species whose own members a second profile leaves out")
    ap.add_argument("--controls", default="", help="read, tree: genomes known to have the gene")
    ap.add_argument("--outgroups", default="", help="tree: FASTA of non-plant SANTA proteins")
    ap.add_argument("--synteny-dir", default="", help="tree: scan_synteny.py --out-dir folder (cases.tsv)")
    ap.add_argument("--control-models", default="",
                    help="tree, verdict: CSV species,sequence,start,end,source: known gene models of controls "
                         "without an annotated member; a locus on one recovers the control")
    ap.add_argument("--synteny-source", default="",
                    help="tree: count only the slots found from this genome (slots.tsv), e.g. Nepenthes_gracilis")
    ap.add_argument("--phylo-bin", default="")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--keep-orfs", action="store_true")
    a = ap.parse_args()
    cfg = load_cfg(a.config)
    pdir = os.path.join(cfg["out"], "panel")
    odir = odir_of(cfg, a.unit)
    os.makedirs(odir, exist_ok=True)
    if a.cmd in ("build", "search", "tree") and not a.phylo_bin:
        sys.exit(f"{a.cmd} needs --phylo-bin (MAFFT, trimAl, IQ-TREE 3, HMMER)")
    if a.cmd == "search" and not a.species:
        sys.exit("search needs --species")

    def say(s=""):
        print(s, flush=True)

    {"build": cmd_build, "search": cmd_search, "read": cmd_read, "tree": cmd_tree,
     "verdict": cmd_verdict}[a.cmd](a, cfg, pdir, odir, say)


if __name__ == "__main__":
    main()
