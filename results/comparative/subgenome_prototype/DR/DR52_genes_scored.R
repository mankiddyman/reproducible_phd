#!/usr/bin/env Rscript
# ============================================================================
# DR52 -- how many genes are scored, and how many get a label
#
# Sundew genes, in four steps:
#   all: every gene of the five sundews. Tandem copies count once
#   compared: at a locus where Dionaea still has one A copy and one B copy
#   scored: at least 100 codons shared with both, so there is a Delta (DR02a)
#   labelled: in a block with a label (DR02), scored or not
# Dionaea is the reference. Its genes are A or B by their chromosome (DR50), none of
#   them is scored. Used for scoring: the A and the B copy at every locus with a scored
#   sundew gene. These are other genes than the votes of DR50. A vote is a gene that is
#   left on one chromosome only.
#
# Also printed, for the text: what the cuts separate, how far a gene is from the next
# scored one, loci where Dionaea's two copies sit on two different pairs, and scored
# genes that are further copies of a tandem array.
#
# IN   DR/out/DR02_gene_delta.csv, DR02_segments.csv, DR02_blocks.csv,
#      DR02_propagated_blocks.csv, DR/locus_meta.tsv, fractionation_by_chrpair.csv,
#      ../genespace/results/combBed.txt, DR/phasing_functions.R
# OUT  DR/fig/paper/0c_genes_scored.png, DR/tables/T2_genes_scored.csv
# RUN  Rscript DR/DR52_genes_scored.R    a few seconds
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr) }); options(width=170, dplyr.summarise.inform=FALSE)
setwd(Sys.getenv("SUBG_BASE", getwd())); source("DR/phasing_functions.R"); for (d in c("DR/fig/paper", "DR/tables")) dir.create(d, showWarnings=FALSE, recursive=TRUE); NOTE <- Sys.getenv("FIG_NOTE")
rd <- function(f) read_csv(file.path("DR/out", f), show_col_types=FALSE); fmt <- function(x) format(x, big.mark=",", trim=TRUE, scientific=FALSE); pc <- function(x, y) sprintf("%.1f%%", 100*x/y); DIO <- "Dionaea_muscipula"

# ---------------- 1. count
G <- rd("DR02_gene_delta.csv"); SS <- rd("DR02_segments.csv"); BLK <- rd("DR02_blocks.csv"); PB <- rd("DR02_propagated_blocks.csv"); id <- function(d) paste(d$genome, d$gene)
BED <- all_genes(); SUN <- read_genes() %>% filter(rep); DG <- BED %>% filter(genome == DIO, rep)
FR <- read_csv("fractionation_by_chrpair.csv", show_col_types=FALSE); side <- c(setNames(rep("A", nrow(FR)), FR$retained_more), setNames(rep("B", nrow(FR)), ifelse(FR$retained_more == FR$chrA, FR$chrB, FR$chrA)))
if (anyNA(side[DG$chr])) stop("a Dionaea gene is not on one of the 16 chromosomes. Nothing written")
L <- read_tsv("DR/locus_meta.tsv", show_col_types=FALSE) %>% distinct(tip, .keep_all=TRUE)    # a gene counts at one locus only, as in DR02a
TWO <- L %>% filter(genome == DIO, chr %in% names(side)) %>% group_by(locus) %>% summarise(nA=sum(side[chr] == "A"), nB=sum(side[chr] == "B"), pairs=n_distinct(sub("_sg.*", "", chr))) %>% filter(nA == 1, nB == 1, locus %in% L$locus[L$genome != DIO])
CAN <- L %>% filter(genome %in% DROS, locus %in% TWO$locus); if (!all(id(G) %in% id(CAN))) stop("a scored gene is not at a locus where Dionaea has one A and one B copy. Nothing written")
near <- function(x, y) { y <- sort(y); i <- findInterval(x, y); pmin(ifelse(i > 0, x - y[pmax(i, 1)], Inf), ifelse(i < length(y), y[pmin(i + 1, length(y))] - x, Inf)) }
PB$far <- NA_real_; for (k in split(seq_len(nrow(PB)), paste(PB$genome, PB$chr))) PB$far[k] <- near(PB$mb[k], G$mid[G$genome == PB$genome[k[1]] & G$chr == PB$chr[k[1]]]/1e6)
one <- function(s, name) { l <- PB[PB$genome %in% s, ]; b <- BLK[BLK$genome %in% s, ]; tibble(sp=name, genes=sum(SUN$genome %in% s), scored=sum(G$genome %in% s), A=sum(l$label == "A"), B=sum(l$label == "B"), blocksA=sum(b$label == "A"), blocksB=sum(b$label == "B"), per_block=median(b$nvote), kb=1000*median(l$far)) }
N <- bind_rows(lapply(DROS[c(1, 5, 2, 3, 4)], function(s) one(s, sub("Drosera_", "", s))), one(DROS, "all five")) %>% mutate(labelled=A + B); S <- as.list(N[nrow(N), ]); N1 <- N[-nrow(N), ]
USED <- L %>% filter(genome == DIO, chr %in% names(side), locus %in% G$locus); S <- c(S, can=nrow(CAN), two=nrow(TWO), loci=n_distinct(G$locus), dio=nrow(DG), dioA=sum(side[DG$chr] == "A"), dioB=sum(side[DG$chr] == "B"), used=nrow(USED))
if (S$used != 2*S$loci) stop("not one A and one B copy at every locus with a scored gene. Nothing written")

cat(sprintf("\n  five sundews: %s genes (%s with tandem copies)\n    can be compared: %s = %s, at %s loci where Dionaea has one A and one B copy\n    scored: %s = %s, at %s loci\n    labelled: %s = %s, in %d blocks\n", fmt(S$genes), fmt(sum(BED$genome %in% DROS)), fmt(S$can), pc(S$can, S$genes), fmt(S$two), fmt(S$scored), pc(S$scored, S$genes), fmt(S$loci), fmt(S$labelled), pc(S$labelled, S$genes), nrow(BLK)))
cat(sprintf("  Dionaea: %s genes, %s on A and %s on B chromosomes. Used to score the sundews: %s = %s, the A and the B copy at %s loci (%d of them are further copies of a tandem array)\n\n", fmt(S$dio), fmt(S$dioA), fmt(S$dioB), fmt(S$used), pc(S$used, S$dio), fmt(S$loci), sum(USED$gene %in% BED$gene[BED$genome == DIO & !BED$rep])))
print(as.data.frame(N %>% transmute(species=sp, genes, scored, scored_pct=round(100*scored/genes, 1), blocks_A=blocksA, blocks_B=blocksB, scored_per_block=per_block, kb_to_next_scored=round(kb), labelled, labelled_pct=round(100*labelled/genes, 1), A_pct=round(100*A/labelled, 1))), row.names=FALSE)
CUT <- SS %>% mutate(st=sub("[|][^|]*$", "", segment), k=as.integer(sub(".*[|]", "", segment))) %>% arrange(st, k) %>% group_by(st) %>% mutate(nx=lead(label)) %>% ungroup() %>% filter(!is.na(nx)); ab <- CUT$label %in% c("A","B") & CUT$nx %in% c("A","B")
cat(sprintf("\n  cuts: %d. A on one side and B on the other: %d | the same label on both: %d | no label on one side: %d\n", nrow(CUT), sum(ab & CUT$label != CUT$nx), sum(ab & CUT$label == CUT$nx), sum(!ab)))
cat(sprintf("  Dionaea's two copies on two different pairs: %d of %s loci. Scored genes that are a further copy of a tandem array: %d\n", sum(TWO$pairs > 1), fmt(S$two), sum(!id(G) %in% id(SUN))))
write_csv(N %>% transmute(species=ifelse(sp == "all five", sp, sprintf("\\textit{D. %s}", sp)), genes, scored, scoredpct=sprintf("%.1f", 100*scored/genes), blocksA, blocksB, perblock=per_block, kb=round(kb), labelled, labelledpct=sprintf("%.1f", 100*labelled/genes), Apct=sprintf("%.1f", 100*A/labelled)), "DR/tables/T2_genes_scored.csv", quote="none")

# ---------------- 2. draw. Green and orange always mean A and B, dark always means used for scoring
CA <- "#1D9E75"; CB <- "#D85A30"; INK <- "#262624"; SUB <- "#66645F"; GR <- "#D9D6CE"; DK <- "#4A4843"
W <- 10.6; H <- 7.7; png("DR/fig/paper/0c_genes_scored.png", width=W*200, height=H*200, res=200, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK); plot(NA, xlim=c(0, W), ylim=c(H, 0), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i")
tx <- function(x, y, s, col=INK, cex=.88, adj=0, ...) text(x, y, s, col=col, cex=cex, adj=c(adj, .5), ...); bar <- function(x, w, y, col, h=.13) if (w > 0) rect(x, y - h, x + w, y + h, col=col, border=NA); wd <- function(s, ...) strwidth(s, ...)
head2 <- function(y, t, s) { tx(.25, y, t, cex=.95, font=2); tx(.25, y + .25, s, SUB, .78) }
tx(.25, .32, sprintf("%.0f%% of the sundew genes are scored, and through them %.0f%% get a label", 100*S$scored/S$genes, 100*S$labelled/S$genes), cex=1.25, font=2); if (nzchar(NOTE)) tx(W - .2, .32, NOTE, "#B3261E", .85, 1, font=2)

head2(.88, "1  From all sundew genes to labelled genes", "The five sundews together. Dionaea's own genes are not counted here")
y <- 1.56 + 0:3*.50; x0 <- 4.80; u <- 3.45/S$genes; v <- c(S$genes, S$can, S$scored, S$labelled)
s1 <- c("all genes", "can be compared", "scored", "labelled"); s2 <- c("of the five sundews, tandem copies counted once", "Dionaea still has an A copy and a B copy of this gene", "and there is enough sequence for a gene tree", "every gene in a block with at least 10 scored genes"); s3 <- c("", sprintf("at %s loci", fmt(S$two)), sprintf("at %s loci", fmt(S$loci)), sprintf("in %d blocks", nrow(BLK)))
g <- function(x, y, col, w=.17, h=.055) rect(x, y - h, x + w, y + h, col=col, border=NA)    # small pictures of the four steps: a box is a gene
g(.34 + 0:3*.21, y[1], GR); g(.34, y[2], GR); g(.34 + 2:3*.21, y[2], c(CA, CB))
g(.97, y[3] + c(-.13, 0, .13), c(CA, DK, CB), h=.045); lines(c(.95, .76, .76, .95), y[3] + c(-.13, -.13, 0, 0), lwd=1.2); lines(c(.76, .55, .55, .95), y[3] + c(-.065, -.065, .13, .13), lwd=1.2); segments(.40, y[3] + .035, .55, y[3] + .035, lwd=1.2)
g(.34 + 0:3*.21, y[4] - .03, CA); g(.34 + c(0, 2)*.21, y[4] + .065, DK, h=.02)
for (r in 1:4) { tx(1.42, y[r] - .09, s1[r], font=2, cex=.86); tx(1.42, y[r] + .11, s2[r], SUB, .76); n <- if (r == 1) sprintf("%s sundew genes", fmt(v[r])) else sprintf("%s sundew genes (%.0f%%)", fmt(v[r]), 100*v[r]/S$genes); xe <- x0 + u*v[r] + .1; up <- if (r == 4) .09 else 0; tx(xe, y[r] - up, n, cex=.84); if (r == 4) tx(xe, y[r] + .11, s3[r], SUB, .76) else tx(xe + wd(n, cex=.84) + .1, y[r], s3[r], SUB, .76) }
bar(x0, u*v[1], y[1], GR); bar(x0, u*v[2], y[2], GR); bar(x0, u*v[3], y[3], DK); bar(x0, u*S$A, y[4], CA); bar(x0 + u*S$A, u*S$B, y[4], CB)

head2(3.72, "2  Dionaea, the reference", "A gene is A or B by the chromosome it sits on. Same scale as in 3")
x1 <- 1.42; u <- 5.75/max(N1$genes, S$dio); cx <- c(8.05, 9.22, 10.32); y <- 4.36; tx(.32, y, "Dionaea", font=3); bar(x1, u*S$dioA, y, CA); bar(x1 + u*S$dioA, u*S$dioB, y, CB); tx(x1 + .08, y, sprintf("A  %s", fmt(S$dioA)), "white", .8, font=2); tx(x1 + u*S$dioA + .08, y, sprintf("B  %s", fmt(S$dioB)), "white", .8, font=2); tx(x1 + u*S$dio + .1, y, sprintf("%s genes", fmt(S$dio)), cex=.84)
bar(x1, u*S$used, y + .23, DK, .045); tx(x1 + u*S$used + .1, y + .23, sprintf("%s of them (%.0f%%) are used to score the sundews: the A copy and the B copy at %s loci", fmt(S$used), 100*S$used/S$dio, fmt(S$loci)), cex=.78)

head2(5.02, "3  The five sundews, one by one", ""); kx <- .25; for (k in 1:4) { bar(kx, .26, 5.28, c(CA, CB, GR, DK)[k], if (k == 4) .045 else .075); w <- c("label A", "label B", "no label", "scored")[k]; tx(kx + .33, 5.28, w, SUB, .78); kx <- kx + .33 + wd(w, cex=.78) + .28 }
for (k in 1:3) tx(cx[k], 5.42, c("all genes", "scored", "with a label")[k], SUB, .8, 1); y <- 5.74 + (seq_len(nrow(N1)) - 1)*.40
for (r in seq_len(nrow(N1))) { n <- N1[r, ]; tx(.32, y[r], paste("D.", n$sp), font=3); bar(x1, u*n$genes, y[r] - .03, GR, .10); bar(x1, u*n$A, y[r] - .03, CA, .10); bar(x1 + u*n$A, u*n$B, y[r] - .03, CB, .10); bar(x1, u*n$scored, y[r] + .135, DK, .035)
  for (k in 1:3) tx(cx[k], y[r], c(fmt(n$genes), sprintf("%s (%.0f%%)", fmt(n$scored), 100*n$scored/n$genes), sprintf("%.1f%%", 100*n$labelled/n$genes))[k], cex=.84, adj=1) }
invisible(dev.off())
cat("\n  wrote DR/fig/paper/0c_genes_scored.png, DR/tables/T2_genes_scored.csv\n")
