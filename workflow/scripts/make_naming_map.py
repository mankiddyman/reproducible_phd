#!/usr/bin/env python3
"""Write config/naming/<species>.csv (old_name,new_name) for an external genome:
which sequences import_external_genome keeps as the frozen {species}_chr.fa,
and what it renames them to. Only those sequences get annotated (annotation.smk:
"All tools annotate the frozen {species}_chr.fa"), so this choice decides which
genes can ever be found.

Mode, chosen from the FASTA headers:
  chromosome  headers that name a chromosome or linkage group (NCBI RefSeq
              "chromosome 3,", DToL/ENA "chromosome: 3", "linkage group LG3")
              -> chr<k>. Unlocalized, unplaced and organelle records are skipped;
              if two records carry one label, the longer is kept and a warning
              printed.
  chr_names   no such headers, but sequence names that start with chr<k>/Chr<k>
              (lab assemblies) -> chr<k>, longest per k.
  scaffold    anything else (scaffold- or contig-level assemblies): every
              sequence >= --min-len except organelle records, longest first
              -> scaf<k>. Keeping only the
              n longest here would drop most of the gene space of a fragmented
              assembly and turn its genes into false absences.
Label 0 (chr0, Chr00) is never a chromosome: assemblies use it for the bin of
unplaced contigs, so it is skipped in both chromosome modes.

--expect N (chromosome-level assemblies; N = haploid chromosome number): if the
mode above keeps a number of sequences other than N, keep instead the N longest
sequences (organelles excluded), but only when they stand clearly apart from the
rest: the N-th longest at least 5 times the (N+1)-th. They are named chr<k> when
their names carry the numbers 1..N after one common prefix (Chr01, LG1, Fvb1),
else scaf<k> by length. If there is no such break the script stops and prints
the lengths, and the choice is left to a person.

Prints one tab-separated summary line:
  species  mode  kept_n  kept_bp  total_bp  kept_fraction
keep_n in config/external_genomes.csv must equal kept_n (the import rule checks
that the map has keep_n rows).

Lengths come from <fasta>.fai when it is newer than the FASTA (samtools faidx),
otherwise from reading the FASTA once."""
import argparse
import os
import re
import subprocess
import sys

CHROM_RE = re.compile(
    r"\b(?:chromosome|linkage\s+group)\s*:?\s*(?:LG|chr)?0*([0-9]+)\b", re.I)
SKIP_RE = re.compile(
    r"unlocalized|unplaced|random|mitochondri|chloroplast|plastid", re.I)
# digits, then a non-digit or the end of the name (no lookahead group here: its
# exclamation mark, pasted in a heredoc, would set off bash history expansion)
CHRNAME_RE = re.compile(r"^(?:chr|Chr|CHR)_?0*([0-9]+)(?:[^0-9]|$)")
ORGANELLE_RE = re.compile(r"mitochondri|chloroplast|plastid", re.I)
# a whole name made of a prefix and a number: Chr01, LG1, Fvb1, Superscaffold_3
PREFIX_NUM_RE = re.compile(r"^(.*?)0*([0-9]+)$")
BREAK = 5  # --expect: the N-th longest must be at least this many times the (N+1)-th


def read_headers_and_lengths(fasta):
    """[(name, full_header, length)] in file order."""
    headers = []
    out = subprocess.run(["grep", "^>", fasta], capture_output=True, text=True)
    if out.returncode not in (0, 1):
        sys.exit(f"grep failed on {fasta}: {out.stderr.strip()}")
    for line in out.stdout.splitlines():
        h = line[1:].strip()
        headers.append((h.split()[0], h))
    fai = fasta + ".fai"
    lengths = {}
    if os.path.exists(fai) and os.path.getmtime(fai) >= os.path.getmtime(fasta):
        with open(fai) as fh:
            for row in fh:
                f = row.split("\t")
                lengths[f[0]] = int(f[1])
    else:
        name, n = None, 0
        with open(fasta) as fh:
            for line in fh:
                if line.startswith(">"):
                    if name is not None:
                        lengths[name] = n
                    name, n = line[1:].split()[0], 0
                else:
                    n += len(line.strip())
        if name is not None:
            lengths[name] = n
    missing = [nm for nm, _ in headers if nm not in lengths]
    if missing:
        sys.exit(f"{len(missing)} sequences have no length (stale .fai?): {missing[:3]}")
    return [(nm, h, lengths[nm]) for nm, h in headers]


def pick(records, min_len):
    total = sum(r[2] for r in records)
    warn = []

    by_label = {}
    for name, header, length in records:
        desc = header[len(name):]
        if SKIP_RE.search(desc):
            continue
        m = CHROM_RE.search(desc)
        if m and int(m.group(1)) > 0:
            by_label.setdefault(int(m.group(1)), []).append((length, name))
    if by_label:
        mode = "chromosome"
    else:
        for name, header, length in records:
            if SKIP_RE.search(header):  # chr1_random, chrUn_..., chloroplast
                continue
            m = CHRNAME_RE.match(name)
            if m and int(m.group(1)) > 0:
                by_label.setdefault(int(m.group(1)), []).append((length, name))
        mode = "chr_names" if by_label else "scaffold"

    if mode == "scaffold":
        kept = sorted((r for r in records
                       if r[2] >= min_len and not ORGANELLE_RE.search(r[1][len(r[0]):])),
                      key=lambda r: -r[2])
        rows = [(name, f"scaf{k}", length) for k, (name, _, length) in enumerate(kept, 1)]
    else:
        rows = []
        for label in sorted(by_label):
            cands = sorted(by_label[label], reverse=True)
            if len(cands) > 1:
                warn.append(f"chr{label}: {len(cands)} records, kept the longest ({cands[0][1]})")
            rows.append((cands[0][1], f"chr{label}", cands[0][0]))
    return mode, rows, total, warn


def longest_n(records, n, species):
    """--expect fallback: the n longest non-organelle sequences, if they stand
    clearly apart from the rest; their names give chr<k> when they read
    <prefix><k> with one prefix and k = 1..n, else scaf<k> by length."""
    cands = sorted((r for r in records if not ORGANELLE_RE.search(r[1][len(r[0]):])),
                   key=lambda r: -r[2])
    shown = "\n".join(f"  {i:>3}  {r[0]:<40} {r[2]:>13,}" for i, r in enumerate(cands[:n + 3], 1))
    if len(cands) < n:
        sys.exit(f"{species}: --expect {n}, but only {len(cands)} sequences:\n{shown}")
    if len(cands) > n and cands[n - 1][2] < BREAK * cands[n][2]:
        sys.exit(f"{species}: --expect {n}, and the {n} longest do not stand apart from the rest "
                 f"({cands[n - 1][2]:,} vs {cands[n][2]:,} bp, ratio < {BREAK}); choose by hand:\n{shown}")
    top = cands[:n]
    parsed = [PREFIX_NUM_RE.match(r[0]) for r in top]
    if (all(parsed) and len({m.group(1) for m in parsed}) == 1
            and sorted(int(m.group(2)) for m in parsed) == list(range(1, n + 1))):
        rows = sorted(((r[0], f"chr{int(m.group(2))}", r[2]) for r, m in zip(top, parsed)),
                      key=lambda row: int(row[1][3:]))
        how = "named chr<k> from their numbers"
    else:
        rows = [(r[0], f"scaf{k}", r[2]) for k, r in enumerate(top, 1)]
        how = "named scaf<k> by length"
    nxt = f", next {cands[n][2]:,} bp" if len(cands) > n else ""
    return rows, f"kept the {n} longest (shortest kept {top[-1][2]:,} bp{nxt}), {how}"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--species", required=True)
    ap.add_argument("--out", required=True, help="config/naming/<species>.csv")
    ap.add_argument("--min-len", type=int, default=100_000,
                    help="scaffold mode: keep sequences at least this long (default 100 kb)")
    ap.add_argument("--expect", type=int, default=0,
                    help="chromosome-level assembly: haploid chromosome number to keep (see above)")
    ap.add_argument("--force", action="store_true", help="overwrite an existing map")
    a = ap.parse_args()

    if os.path.exists(a.out) and not a.force:
        sys.exit(f"{a.out} exists; not overwriting (curated maps stay as they are; --force to replace)")
    records = read_headers_and_lengths(a.fasta)
    mode, rows, total, warn = pick(records, a.min_len)
    if a.expect and len(rows) != a.expect:
        before = f"{mode} mode kept {len(rows)}"
        rows, note = longest_n(records, a.expect, a.species)
        warn.append(f"{before}, not {a.expect}: {note}")
        mode = f"{mode}>longest{a.expect}"
    if not rows:
        sys.exit(f"{a.species}: nothing to keep in {a.fasta} (mode {mode})")
    for w in warn:
        print(f"WARNING {a.species}: {w}", file=sys.stderr)
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    with open(a.out, "w") as fh:
        fh.write("old_name,new_name\n")
        for old, new, _ in rows:
            fh.write(f"{old},{new}\n")
    kept = sum(r[2] for r in rows)
    print(f"{a.species}\t{mode}\t{len(rows)}\t{kept}\t{total}\t{kept / total:.3f}")


if __name__ == "__main__":
    main()
