#!/usr/bin/env python3
"""OrthoFinder input of one species for the holocentricity gene scan (rule scan_proteome, gene_scan.smk).

Keeps the genes of the final proteome that lie on the sequences matching --regex (of_regex in
config/gene_scan.csv: one haplotype per species, e.g. ^chr[0-9]+_hap1$ for the phased Drosera), then the
longest protein per gene, with the gene id as header, as primary_transcript.py does for the all-species
OrthoFinder input.

A protein's sequence is read from the seq_id= field of its AGAT header
('>transcriptID gene=GENEID seq_id=chr1_hap1 type=cds'); a header without one is placed through the final
GFF3 (transcript or mRNA ID, else gene ID, to column 1). The script stops if a protein cannot be placed or if
nothing is kept, and reports on stderr what it kept.

Usage: scan_proteome.py --faa FINAL.proteins.fa --gff FINAL.gff3 --regex REGEX --out OUT.fa"""
import argparse
import re
import sys
from collections import OrderedDict

GENE_RE = re.compile(r"gene=(\S+)")
SEQID_RE = re.compile(r"seq_id=(\S+)")
ID_RE = re.compile(r"(?:^|;)ID=([^;]+)")


def gff_places(path):
    """transcript/mRNA ID -> sequence, gene ID -> sequence."""
    tx, genes = {}, {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            m = ID_RE.search(f[8])
            if m is None:
                continue
            if f[2] in ("mRNA", "transcript"):
                tx[m.group(1)] = f[0]
            elif f[2] == "gene":
                genes[m.group(1)] = f[0]
    return tx, genes


def read_fasta(path):
    hdr, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if hdr is not None:
                    yield hdr, "".join(seq)
                hdr, seq = line[1:], []
            else:
                seq.append(line.strip())
    if hdr is not None:
        yield hdr, "".join(seq)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--faa", required=True, help="final proteome (AGAT -p headers)")
    ap.add_argument("--gff", required=True, help="final GFF3, for headers without seq_id=")
    ap.add_argument("--regex", required=True, help="sequences to keep (Python regex, searched)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    keep_re = re.compile(a.regex)
    tx, genes = gff_places(a.gff)
    n_in = by_header = by_gff = 0
    unplaced = []
    kept_seqs, dropped_seqs = set(), set()
    best = OrderedDict()  # gene -> longest protein
    for hdr, s in read_fasta(a.faa):
        n_in += 1
        tid = hdr.split()[0]
        m = GENE_RE.search(hdr)
        gene = m.group(1) if m else tid
        m = SEQID_RE.search(hdr)
        if m:
            seq_name = m.group(1)
            by_header += 1
        else:
            seq_name = tx.get(tid) or genes.get(gene)
            if seq_name is None:
                unplaced.append(tid)
                continue
            by_gff += 1
        if keep_re.search(seq_name) is None:
            dropped_seqs.add(seq_name)
            continue
        kept_seqs.add(seq_name)
        if gene not in best or len(s) > len(best[gene]):
            best[gene] = s

    report = (f"{a.faa}: {n_in} proteins (sequence from header: {by_header}, from GFF3: {by_gff}); "
              f"regex {a.regex}: kept {len(kept_seqs)} sequences, dropped {len(dropped_seqs)}")
    if unplaced:
        sys.exit(f"{report}\n{len(unplaced)} proteins on no known sequence, e.g. {unplaced[:3]}: nothing written")
    if not best:
        sys.exit(f"{report}\nno protein kept: nothing written")
    with open(a.out, "w") as out:
        for gene, s in best.items():
            out.write(f">{gene}\n")
            for i in range(0, len(s), 60):
                out.write(s[i:i + 60] + "\n")
    shown = " ".join(sorted(kept_seqs)[:8]) + (" ..." if len(kept_seqs) > 8 else "")
    sys.stderr.write(f"{report}\nkept: {shown}\n{len(best)} genes written to {a.out}\n")


if __name__ == "__main__":
    main()
