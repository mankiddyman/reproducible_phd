#!/usr/bin/env python3
"""GENESPACE genes and syntenic blocks of the seven Droseraceae/Nepenthes genomes, for the SYN4 riparian of the TAC
report's Figure 4 (tac_figures.py).

Reads the gene scan's GENESPACE run (results/comparative/gene_scan/genespace, rule scan_genespace_run in
gene_scan.smk), whose bed files come from the scan's own annotation, so its gene ids are the scan's. It writes four
small tables elsewhere and changes nothing in that run. The Droseraceae GENESPACE (results/comparative/genespace) is
neither read nor touched.

In   <gs>/results/combBed.txt                    GENESPACE's gene table (genome, chr, start, end, id, ord, ...)
     <gs>/results/syntenicBlock_coordinates.csv  its syntenic blocks between every pair of genomes
     <members>                                    the scan's panel/members.tsv: the SYN4 genes, to match their ids
Out  <out>/genes.tsv.gz    the combBed rows of the seven genomes (every gene: its place along its chromosome)
     <out>/blocks.tsv      the blocks between two different genomes of the seven, as GENESPACE stores them
     <out>/syn4_genes.tsv  each SYN4 gene of the scan with the GENESPACE id(s) it matched (the id itself, or the id
                           plus a transcript suffix such as ".t1") and their place; unmatched genes are listed too
     <out>/summary.txt     what was read and found (also printed)
"""
import argparse
import os
import sys

import pandas as pd

GENOMES = ["Nepenthes_gracilis", "Dionaea_muscipula", "Drosera_regia", "Drosera_capensis", "Drosera_binata",
           "Drosera_paradoxa", "Drosera_scorpioides"]
NEEDED = ["genome", "chr", "start", "end", "id", "ord"]
OPTIONAL = ["ofID", "og", "arrayID", "isArrayRep", "pepLen"]


def read_table(path):
    """A table whose separator (tab or comma) is read off its first line."""
    with open(path) as fh:
        head = fh.readline()
    sep = "\t" if "\t" in head else ","
    return pd.read_csv(path, sep=sep, low_memory=False)


def main():
    ap = argparse.ArgumentParser(description="GENESPACE genes and blocks of the seven Droseraceae/Nepenthes genomes")
    ap.add_argument("--gs", required=True, help="the GENESPACE working directory")
    ap.add_argument("--members", required=True, help="the scan's panel/members.tsv")
    ap.add_argument("--out", required=True, help="output folder (made if missing)")
    a = ap.parse_args()
    lines = []

    def say(s=""):
        print(s, flush=True)
        lines.append(s)

    res = os.path.join(a.gs, "results")
    say(f"GENESPACE run: {os.path.abspath(a.gs)}")
    if not os.path.isdir(res):
        sys.exit(f"STOP: no results/ folder in {a.gs}")
    say("  results/ holds: " + ", ".join(sorted(os.listdir(res))))
    bed_f = os.path.join(res, "combBed.txt")
    blk_f = os.path.join(res, "syntenicBlock_coordinates.csv")
    missing = [f for f in (bed_f, blk_f) if not os.path.isfile(f)]
    if missing:
        sys.exit("STOP: missing " + ", ".join(missing))
    for f in (bed_f, blk_f):
        when = pd.Timestamp(os.path.getmtime(f), unit="s").strftime("%Y-%m-%d %H:%M")
        say(f"  {os.path.basename(f)}: {os.path.getsize(f) / 1e6:.1f} MB, written {when}")

    # genes
    bed = read_table(bed_f)
    say(f"combBed columns: {', '.join(bed.columns)}")
    lack = [c for c in NEEDED if c not in bed.columns]
    if lack:
        sys.exit("STOP: combBed lacks " + ", ".join(lack))
    say(f"  genomes in the run ({bed['genome'].nunique()}): " + ", ".join(sorted(bed["genome"].unique())))
    absent = [g for g in GENOMES if g not in set(bed["genome"])]
    if absent:
        sys.exit("STOP: not in combBed: " + ", ".join(absent))
    keep_cols = NEEDED + [c for c in OPTIONAL if c in bed.columns]
    genes = bed.loc[bed["genome"].isin(GENOMES), keep_cols].copy()
    say("  genes of the seven:")
    for g in GENOMES:
        d = genes[genes["genome"] == g]
        chrs = d.groupby("chr").size()
        say(f"    {g:22s} {len(d):7d} genes on {len(chrs):3d} sequences "
            f"(e.g. {', '.join(list(chrs.index[:3]))}); ord {int(d['ord'].min())}-{int(d['ord'].max())}, "
            f"{int(d['ord'].isna().sum())} without ord")

    # blocks
    blk = read_table(blk_f)
    say(f"syntenicBlock_coordinates columns: {', '.join(blk.columns)}")
    lack = [c for c in ("genome1", "genome2", "chr1", "chr2") if c not in blk.columns]
    if lack:
        sys.exit("STOP: the block table lacks " + ", ".join(lack))
    sel = blk["genome1"].isin(GENOMES) & blk["genome2"].isin(GENOMES) & (blk["genome1"] != blk["genome2"])
    blocks = blk.loc[sel].copy()
    say(f"  {len(blk)} blocks in all; {len(blocks)} between two different genomes of the seven")
    pairs = blocks.groupby(["genome1", "genome2"]).size()
    for (g1, g2), n in pairs.items():
        say(f"    {g1:22s} x {g2:22s} {n:6d}")

    # SYN4 genes of the scan, matched to GENESPACE's ids
    mem = pd.read_csv(a.members, sep="\t")
    syn = mem[(mem["unit"] == "SYN4") & (mem["species"].isin(GENOMES))]
    rows = []
    for _, r in syn.iterrows():
        d = genes[genes["genome"] == r["species"]]
        ids = d["id"].astype(str)
        hit = d[(ids == r["gene"]) | ids.str.startswith(str(r["gene"]) + ".")]
        if hit.empty:
            rows.append(dict(species=r["species"], gene=r["gene"], length=r["length"], gs_id="", chr="", start="",
                             end="", ord=""))
        for _, h in hit.iterrows():
            rows.append(dict(species=r["species"], gene=r["gene"], length=r["length"], gs_id=h["id"], chr=h["chr"],
                             start=int(h["start"]), end=int(h["end"]), ord=h["ord"]))
    sg = pd.DataFrame(rows)
    say(f"SYN4 genes of the scan in the seven genomes: {len(syn)}; matched in combBed: "
        f"{int((sg['gs_id'] != '').groupby(sg['gene']).any().sum())}")
    for _, r in sg.iterrows():
        where = f"{r['chr']}:{r['start']}-{r['end']} ord {r['ord']}" if r["gs_id"] else "NOT IN combBed"
        say(f"    {r['species']:22s} {r['gene']:22s} {int(r['length']):5d} aa  {str(r['gs_id']):26s} {where}")

    os.makedirs(a.out, exist_ok=True)
    genes.to_csv(os.path.join(a.out, "genes.tsv.gz"), sep="\t", index=False)
    blocks.to_csv(os.path.join(a.out, "blocks.tsv"), sep="\t", index=False)
    sg.to_csv(os.path.join(a.out, "syn4_genes.tsv"), sep="\t", index=False)
    say(f"written to {a.out}: genes.tsv.gz ({len(genes)} rows), blocks.tsv ({len(blocks)}), "
        f"syn4_genes.tsv ({len(sg)}), summary.txt")
    with open(os.path.join(a.out, "summary.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
