#!/usr/bin/env Rscript
# ============================================================================
# DR02 -- an A or B label for every Drosera gene
#
# 1 DELTA   per gene, from the small trees of DR02a. Negative = closer to
#           Dionaea's A copy, positive = closer to its B copy
# 2 STRETCH neighbouring measured genes that belong to one ancestral chromosome
#           (named after Nepenthes). One or two genes from elsewhere do not
#           interrupt it. Every stretch is read on its own
# 3 CUT     every possible cut of a stretch is scored: how much does the share of
#           genes above zero differ between its two sides? The best one stays if
#           it beats 95% of the best cuts in shuffled orders; each piece is then
#           looked at again. At least 10 genes on either side
# 4 LABEL   median of the piece's own genes below -0.05 = A, above +0.05 = B.
#           In between, or with fewer than 10 genes: no label
# 5 BLOCK   pieces side by side with the same ancestral chromosome and label.
#           Blocks meet half-way, and every gene takes the label of the block it
#           sits in. In a block without a label the genes have none either
#
# WHY EACH STRETCH ON ITS OWN (changed on 24 December 2026)
# Before, all stretches of one ancestral chromosome on one chromosome were read
# as one row, and one median could decide for all of them. But two stretches of
# the same ancestral chromosome can come from different subgenomes. Then the
# bigger one decided for the smaller one, against the smaller one's own genes.
# A stretch of under 10 genes (then: 5) or without a clear median also took a
# neighbour's label. Now a label always comes from the block's own genes. And the
# search for cuts compared mean Deltas; now it counts genes on either side of
# zero, because a few genes far out on the wrong side move a mean (DR33).
#
# ZERO is the middle of the path between Dionaea's copies. Nepenthes checks it:
# it left before A and B split, so its own median must be near 0.
#
# Until December 2026 Delta came from pairwise dS (yn00). That version is in
# the git history of this file. DR02b and DR02c are no longer needed: the
# blocks are made here.
#
# IN   DR/out/DR02a_small_trees.csv, DR/locus_meta.tsv,
#      ../genespace/results/combBed.txt
# HOW  the steps themselves are in DR/phasing_functions.R
# OUT  DR/out/DR02_gene_delta.csv         every measured gene
#      DR/out/DR02_segments.csv           every segment (a stretch, or a piece of
#                                         one between cuts) and its label
#      DR/out/DR02_blocks.csv             every block with a label, its borders
#      DR/out/DR02_blocks_without_label.csv   the others
#      DR/out/DR02_propagated_blocks.csv  every labelled gene
#      DR/out/DR02_propagated.csv         the same, under the name older scripts read
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
options(width=150, dplyr.summarise.inform=FALSE)
setwd(Sys.getenv("SUBG_BASE", getwd()))
source("DR/phasing_functions.R")
hr <- function(t) cat(sprintf("\n%s\n%s\n%s\n", strrep("=",70), t, strrep("=",70)))
pr <- function(d) print(as.data.frame(d), row.names=FALSE)

hr("1. DELTA PER GENE, AND WHERE NEPENTHES SITS")
TR  <- read_csv("DR/out/DR02a_small_trees.csv", show_col_types=FALSE)
LOC <- read_tsv("DR/locus_meta.tsv", show_col_types=FALSE)
ALL <- read_genes()
# which ancestral chromosome is each Dionaea pair? the Nepenthes chromosome most of its loci are on
pair <- LOC %>% filter(genome=="Dionaea_muscipula") %>% transmute(locus, dpair=sub("_sg[0-9]+_s[0-9]+$","",chr)) %>% distinct(locus, .keep_all=TRUE)
CAL  <- LOC %>% filter(genome=="Nepenthes_gracilis") %>% distinct(locus, .keep_all=TRUE) %>% transmute(locus, region=chr) %>%
  inner_join(pair, by="locus") %>% count(dpair, region) %>% group_by(dpair) %>% slice_max(n, n=1, with_ties=FALSE) %>% ungroup() %>% select(dpair, region)
if (nrow(CAL) != 8 || anyDuplicated(CAL$region)) stop("Dionaea pairs and Nepenthes chromosomes do not match 1:1")
TR <- TR %>% left_join(pair, by="locus") %>% left_join(CAL, by="dpair")
NEP <- TR %>% filter(genome=="Nepenthes_gracilis")
G <- TR %>% filter(genome %in% DROS) %>% left_join(ALL %>% transmute(genome, gene, mid=mb*1e6), by=c("genome","gene")) %>%
  filter(!is.na(mid), !is.na(region)) %>% mutate(delta_raw=delta)
cat(sprintf("  measured Drosera genes: %d at %d loci\n", nrow(G), n_distinct(G$locus)))
pm <- function(v) 2*1.2533*sd(v)/sqrt(length(v))
cat(sprintf("  Nepenthes: median Delta %+.3f (+- %.3f, 2 SE), %d genes. Should be near 0\n", median(NEP$delta), pm(NEP$delta), nrow(NEP)))
if (abs(median(NEP$delta)) > 0.10) stop("Nepenthes is far off centre: zero is not the A/B split. Nothing written.")
pr(NEP %>% group_by(region) %>% summarise(genes=n(), median=sprintf("%+.2f", median(delta)), pm=sprintf("+- %.2f", pm(delta))))

hr("2. STRETCHES, CUTS AND SEGMENTS")
G  <- find_segments(G)
SS <- label_segments(G)
st <- G %>% count(genome, region, chr, stretch, name="n"); k <- sum(st$n >= MINRUN)
cat(sprintf("  stretches: %d, with %s of the %s measured genes | cuts made: %d | segments: %d\n", k, format(sum(st$n[st$n >= MINRUN]), big.mark=","), format(nrow(G), big.mark=","), nrow(SS)-nrow(st), sum(SS$n >= MINRUN)))

hr("3. BLOCKS, AND A LABEL FOR EVERY GENE THAT CAN HAVE ONE")
BL  <- make_blocks(G, SS, all=TRUE); BLK <- BL %>% filter(label != "none"); NOL <- BL %>% filter(label == "none")
if (any(BLK$med_delta*ifelse(BLK$label == "A", -1, 1) < BAND - 1e-9)) stop("a block whose own genes do not say what its label says. Nothing written.")
REP <- ALL %>% filter(rep) %>% select(-rep)
PG  <- paint_genes(REP, BL) %>% mutate(mid=mb*1e6); PB <- PG %>% filter(label != "none")
cat(sprintf("  blocks: %d (%d A, %d B), median %d measured genes each. In every one the block's own genes point to its label\n", nrow(BLK), sum(BLK$label=="A"), sum(BLK$label=="B"), as.integer(median(BLK$nvote))))
cat(sprintf("  without a label: %d blocks (%d under %d genes, %d with a median inside +-%.2f), %.1f%% of all genes\n\n", nrow(NOL), sum(NOL$nvote < MINSEG), MINSEG, sum(NOL$nvote >= MINSEG), BAND, 100*mean(PG$label == "none")))
sm <- function(d, nm) d %>% count(genome, name=nm)
pr(sm(G, "measured") %>% left_join(sm(BLK, "blocks"), by="genome") %>% left_join(sm(NOL, "no_label"), by="genome") %>%
   left_join(sm(REP, "all_genes"), by="genome") %>% left_join(sm(PB, "labelled"), by="genome") %>% mutate(no_label=coalesce(no_label, 0L), pct_labelled=round(100*labelled/all_genes, 1)) %>%
   left_join(PB %>% group_by(genome) %>% summarise(pct_A=round(100*mean(label=="A"), 1)), by="genome") %>% mutate(genome=sub("Drosera_", "", genome)))

write_csv(G %>% select(locus, genome, tip, gene, chr, mid, region, codons, dRA, dRB, dAB, delta_raw, delta, in_segment=segment), "DR/out/DR02_gene_delta.csv")
write_csv(SS, "DR/out/DR02_segments.csv")
write_csv(BLK, "DR/out/DR02_blocks.csv"); write_csv(NOL, "DR/out/DR02_blocks_without_label.csv")
for (f in c("DR/out/DR02_propagated_blocks.csv", "DR/out/DR02_propagated.csv")) write_csv(PB %>% select(genome, gene, chr, mb, region, label, mid), f)
cat("\n  written: DR02_gene_delta, DR02_segments, DR02_blocks, DR02_blocks_without_label, DR02_propagated_blocks (all in DR/out)\n")
