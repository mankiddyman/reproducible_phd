#!/usr/bin/env python3
"""Does each species' final annotation belong to the frozen genome that is on disk now?

Run from the repository root: check_annotation_genome.py [--tsv FILE] SPECIES [SPECIES ...]
For each species it takes the files the workflow uses:
  genome    results/<sp>/assembly_final/<frozen_stage>/<sp>_chr.fa  (frozen_stage from config/annotation.csv,
            as frozen_chr_fasta() in annotation.smk)
  GFF3      results/<sp>/annotation/final/<sp>.final.gff3
  proteins  results/<sp>/annotation/final/<sp>.final.proteins.fa  (AGAT, from that GFF3 and the genome as it
            was when final_annotation ran)
and checks
  1. names      every sequence of the GFF3 is in the genome, and no feature ends past its sequence;
  2. sequence   the coding sequence of every transcript, cut from the genome as it is now and translated,
                gives that transcript's protein in the final proteome (matched by transcript ID; read from the
                first base or after the 5' CDS phase; final stop, trailing X and first residue not compared,
                X matches any residue).
  The dates of the genome and of the annotation are reported, not judged: a genome file can be rewritten with
  the same sequence.
A genome changed after annotation (re-curated, a contig flipped, sequences re-ordered or renamed) shows up as
a run of mismatching proteins along the changed stretch, or as missing names; single genes that AGAT corrected
on extraction show up as isolated mismatches and do not fail the check.
Verdict ok unless: a file is missing; a GFF3 sequence is not in the genome or a feature runs past its end;
fewer than 90% of the proteins match; or 5 transcripts in a row along one sequence do not match.

Prints one line per species on stderr as it goes and writes a tab-separated table (header first) to --tsv,
or to stdout. Exit status 0 if every species is ok, 1 otherwise, 2 on a usage error.
Index: <genome>.fai when it is newer than the genome, else one built in memory (nothing is written next to the
genome: a new .fai could make Snakemake rerun rules that read it)."""
import argparse
import csv
import os
import re
import sys
import time
from collections import defaultdict

ANNOTATION_CSV = "config/annotation.csv"
MAX_RUN = 5                # this many mismatching transcripts in a row along a sequence fail the check
MIN_MATCHING = 0.90
PARENT_RE = re.compile(r"(?:^|;)Parent=([^;]+)")

_BASES = "TCAG"
_AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {}
for _i, _c in enumerate(a + b + c for a in _BASES for b in _BASES for c in _BASES):
    CODON[_c.encode()] = _AMINO[_i]
COMPLEMENT = bytes.maketrans(b"ACGTRYKMBDHVN", b"TGCAYRMKVHDBN")
COLUMNS = ["species", "verdict", "why", "genome", "genome_written", "annotation_written", "gff_sequences",
           "transcripts_with_cds", "checked", "matching", "matching_pct", "longest_mismatch_run",
           "without_protein", "first_mismatch"]


def when(path):
    return time.strftime("%Y-%m-%d %H:%M", time.localtime(os.path.getmtime(path)))


def frozen_stages():
    with open(ANNOTATION_CSV) as fh:
        return {r["species_id"].strip(): r.get("frozen_stage", "").strip() for r in csv.DictReader(fh)}


def build_index(fasta):
    """{name: (length, offset, bases_per_line, bytes_per_line)} in memory, as samtools faidx writes it."""
    idx, name, length, offset, lb, lw, short = {}, None, 0, 0, 0, 0, False
    pos = 0
    with open(fasta, "rb") as fh:
        for line in fh:
            n = len(line)
            if line.startswith(b">"):
                if name is not None:
                    idx[name] = (length, offset, lb, lw)
                name = line[1:].split()[0].decode()
                length, offset, lb, lw, short = 0, pos + n, 0, 0, False
            else:
                bases = len(line.rstrip(b"\r\n"))
                if bases:
                    if short or (lb and bases > lb):
                        raise ValueError(f"{name}: lines of different lengths")
                    if lb == 0:
                        lb, lw = bases, n
                    elif bases < lb:
                        short = True
                    length += bases
            pos += n
    if name is not None:
        idx[name] = (length, offset, lb, lw)
    return idx


def genome_index(fasta):
    fai = fasta + ".fai"
    if not (os.path.exists(fai) and os.path.getmtime(fai) >= os.path.getmtime(fasta)):
        return build_index(fasta), "no current .fai: index built in memory"
    idx = {}
    with open(fai) as fh:
        for row in fh:
            f = row.rstrip("\n").split("\t")
            idx[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))
    return idx, ""


def fetch(fh, idx, name, start0, end0):
    """Bases start0..end0 (0-based, end exclusive) of one sequence, upper case."""
    _, off, lb, lw = idx[name]
    a = off + (start0 // lb) * lw + start0 % lb
    b = off + (end0 // lb) * lw + end0 % lb
    fh.seek(a)
    return fh.read(b - a).replace(b"\n", b"").replace(b"\r", b"").upper()


def translate(dna):
    return "".join(CODON.get(dna[i:i + 3], "X") for i in range(0, len(dna) - 2, 3))


def trim(p):
    return p.rstrip("*X")


def similar(a, b):
    """Equal, an X in either sequence matching any residue (codons with N or another ambiguity code)."""
    if a == b:
        return True
    if len(a) != len(b) or ("X" not in a and "X" not in b):
        return False
    return all(x == y or x == "X" or y == "X" for x, y in zip(a, b))


def same_protein(dna, phase, protein):
    """True when the CDS translates to the protein: read from the first base or after the phase of the 5'-most
    CDS piece; a final stop, a trailing X and the first residue (alternative start codons) are not compared."""
    want = trim(protein)
    for skip in sorted({0, phase}):
        got = trim(translate(dna[skip:]))
        if len(got) == len(want) and similar(got[1:], want[1:]):
            return True
    return False


def read_gff(path):
    cds = defaultdict(list)      # transcript -> [(start, end, phase)], 1-based inclusive
    where = {}                   # transcript -> (sequence, strand)
    longest = defaultdict(int)   # sequence -> largest feature end
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                if line.startswith("##FASTA"):
                    break
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            end = int(f[4])
            if end > longest[f[0]]:
                longest[f[0]] = end
            if f[2] == "CDS":
                m = PARENT_RE.search(f[8])
                if m is None:
                    continue
                phase = int(f[7]) if f[7] in ("0", "1", "2") else 0
                for tid in m.group(1).split(","):
                    cds[tid].append((int(f[3]), end, phase))
                    where[tid] = (f[0], f[6])
    return cds, where, longest


def read_proteins(path):
    prot, name, seq = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    prot[name] = "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name is not None:
        prot[name] = "".join(seq)
    return prot


def check(sp, stage):
    row = dict.fromkeys(COLUMNS, "")
    row["species"] = sp
    genome = f"results/{sp}/assembly_final/{stage}/{sp}_chr.fa"
    gff = f"results/{sp}/annotation/final/{sp}.final.gff3"
    faa = f"results/{sp}/annotation/final/{sp}.final.proteins.fa"
    row["genome"] = genome
    if stage is None:
        row.update(verdict="MISSING", why=f"{sp} is not in {ANNOTATION_CSV}")
        return row
    if not stage:
        row.update(verdict="MISSING", why=f"no frozen_stage for {sp} in {ANNOTATION_CSV}")
        return row
    missing = [p for p in (genome, gff, faa) if not os.path.exists(p)]
    if missing:
        row.update(verdict="MISSING", why="not found: " + ", ".join(missing))
        return row
    row["genome_written"], row["annotation_written"] = when(genome), when(gff)
    genome_newer = os.path.getmtime(genome) > min(os.path.getmtime(gff), os.path.getmtime(faa))
    try:
        idx, note = genome_index(genome)
    except ValueError as e:
        row.update(verdict="MISMATCH", why=f"genome cannot be indexed: {e}")
        return row
    cds, where, longest = read_gff(gff)
    prot = read_proteins(faa)
    problems = []
    absent = sorted(s for s in longest if s not in idx)
    beyond = sorted(s for s in longest if s in idx and longest[s] > idx[s][0])
    row["gff_sequences"] = len(longest)
    row["transcripts_with_cds"] = len(cds)
    if absent:
        problems.append(f"{len(absent)} GFF3 sequence(s) not in the genome (e.g. {absent[0]})")
    if beyond:
        problems.append(f"features past the end of {len(beyond)} sequence(s) (e.g. {beyond[0]})")

    by_seq = defaultdict(list)
    for tid, segs in cds.items():
        seq = where[tid][0]
        if seq in idx and seq not in beyond:
            by_seq[seq].append((min(s for s, _, _ in segs), tid))
    checked = matching = no_protein = 0
    run_best, run_seq, first_bad = 0, "", ""
    with open(genome, "rb") as fh:
        for seq in sorted(by_seq):
            ordered = [tid for _, tid in sorted(by_seq[seq])]
            run = 0
            for tid in ordered:
                if tid not in prot:
                    no_protein += 1
                    continue
                segs = sorted(cds[tid])
                dna = b"".join(fetch(fh, idx, seq, s - 1, e) for s, e, _ in segs)
                if where[tid][1] == "-":
                    dna = dna.translate(COMPLEMENT)[::-1]
                    phase = max(segs, key=lambda x: x[1])[2]
                else:
                    phase = segs[0][2]
                checked += 1
                if same_protein(dna, phase, prot[tid]):
                    matching += 1
                    run = 0
                else:
                    run += 1
                    if run > run_best:
                        run_best, run_seq = run, seq
                    if not first_bad:
                        first_bad = (f"{tid}: genome {trim(translate(dna[phase:]))[:40]} "
                                     f"proteome {trim(prot[tid])[:40]}")
    row["checked"], row["matching"], row["without_protein"] = checked, matching, no_protein
    row["first_mismatch"] = first_bad
    row["matching_pct"] = f"{100 * matching / checked:.1f}" if checked else ""
    row["longest_mismatch_run"] = f"{run_best} on {run_seq}" if run_best else "0"
    if checked == 0:
        problems.append("no transcript could be checked: no protein found under a transcript's ID")
    elif matching / checked < MIN_MATCHING:
        problems.append(f"only {matching} of {checked} checked proteins match the genome")
    if run_best >= MAX_RUN:
        problems.append(f"{run_best} mismatching transcripts in a row on {run_seq}")
    notes = [note] if note else []
    if genome_newer:
        notes.append("genome file newer than the annotation")
    row["verdict"] = "MISMATCH" if problems else "ok"
    row["why"] = "; ".join(problems + notes)
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("species", nargs="+")
    ap.add_argument("--tsv", help="write the table here (default: stdout)")
    a = ap.parse_args()
    if not os.path.exists(ANNOTATION_CSV):
        sys.stderr.write(f"{ANNOTATION_CSV} not found: run this from the repository root\n")
        sys.exit(2)
    stages = frozen_stages()
    rows = []
    for sp in a.species:
        t0 = time.time()
        row = check(sp, stages.get(sp))
        rows.append(row)
        what = ""
        if row["checked"]:
            what = (f"{row['matching']} of {row['checked']} checked proteins match ({row['matching_pct']}%), "
                    f"longest mismatch run {row['longest_mismatch_run']}; ")
        if row["genome_written"]:
            what += f"genome {row['genome_written']}, annotation {row['annotation_written']}"
        why = f"  [{row['why']}]" if row["why"] else ""
        if row["verdict"] == "MISMATCH" and row["first_mismatch"]:
            why += f"\n{'':38}first mismatch {row['first_mismatch']}"
        sys.stderr.write(f"  {sp:26} {row['verdict']:9} {what}{why}  ({time.time() - t0:.0f} s)\n")
    out = open(a.tsv, "w") if a.tsv else sys.stdout
    out.write("\t".join(COLUMNS) + "\n")
    for row in rows:
        out.write("\t".join(str(row[c]) for c in COLUMNS) + "\n")
    if a.tsv:
        out.close()
    sys.exit(0 if all(r["verdict"] == "ok" for r in rows) else 1)


if __name__ == "__main__":
    main()
