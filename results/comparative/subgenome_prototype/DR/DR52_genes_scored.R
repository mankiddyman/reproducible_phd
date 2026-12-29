#!/usr/bin/env Rscript
# ============================================================================
# DR52 -- how many genes are scored, and how many get a label
#
# Scored in Dionaea: an ancestral gene that is left on only one chromosome of its
#   pair, a vote (DR50). Scored in a sundew: a gene with a Delta (DR02a). That needs a
#   locus where Dionaea still has one A and one B copy, and at least 100 codons shared
#   with both.
# Labelled: every gene in a block with a label (DR02). In Dionaea every gene, because
#   the label belongs to the whole chromosome. Tandem copies count once.
#
# Also printed, for the text: what the cuts separate, and how far a gene is from the
# next scored one. And three checks: loci where Dionaea's two copies sit on two
# different pairs; tandem copies that vote twice; and whether the sundew genes change
# sides in the stretches in which Dionaea's B kept more (DR50). If pieces of A and B
# had changed places there in Dionaea, they would.
#
# IN   DR/out/DR02_gene_delta.csv, DR02_segments.csv, DR02_blocks.csv,
#      DR02_blocks_without_label.csv, DR02_propagated_blocks.csv, DR50_genes.csv,
#      DR50_stretches.csv, DR/locus_meta.tsv, fractionation_by_chrpair.csv,
#      ../genespace/results/combBed.txt, DR/phasing_functions.R
# OUT  DR/fig/paper/0c_genes_scored.png, DR/tables/T2_genes_scored.csv
# RUN  Rscript DR/DR52_genes_scored.R    a few seconds
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr) }); options(width=170, dplyr.summarise.inform=FALSE)
setwd(Sys.getenv("SUBG_BASE", getwd())); source("DR/phasing_functions.R"); for (d in c("DR/fig/paper", "DR/tables")) dir.create(d, showWarnings=FALSE, recursive=TRUE); NOTE <- Sys.getenv("FIG_NOTE")
rd <- function(f) read_csv(file.path("DR/out", f), show_col_types=FALSE); fmt <- function(x) format(x, big.mark=",", trim=TRUE, scientific=FALSE); pc <- function(x, y) sprintf("%.1f%%", 100*x/y); DIO <- "Dionaea_muscipula"

# ---------------- 1. count
G <- rd("DR02_gene_delta.csv"); SS <- rd("DR02_segments.csv"); BLK <- rd("DR02_blocks.csv"); NOL <- rd("DR02_blocks_without_label.csv"); PB <- rd("DR02_propagated_blocks.csv"); VOTE <- rd("DR50_genes.csv")
BED <- all_genes(); SUN <- read_genes() %>% filter(rep); DG <- BED %>% filter(genome == DIO, rep); id <- function(d) paste(d$genome, d$gene)
FR <- read_csv("fractionation_by_chrpair.csv", show_col_types=FALSE); side <- c(setNames(rep("A", nrow(FR)), FR$retained_more), setNames(rep("B", nrow(FR)), ifelse(FR$retained_more == FR$chrA, FR$chrB, FR$chrA)))
if (anyNA(side[DG$chr])) stop("a Dionaea gene is not on one of the 16 chromosomes. Nothing written")
L <- read_tsv("DR/locus_meta.tsv", show_col_types=FALSE) %>% distinct(tip, .keep_all=TRUE)    # a gene counts at one locus only, as in DR02a
TWO <- L %>% filter(genome == DIO, chr %in% names(side)) %>% group_by(locus) %>% summarise(nA=sum(side[chr] == "A"), nB=sum(side[chr] == "B"), pairs=n_distinct(sub("_sg.*", "", chr))) %>% filter(nA == 1, nB == 1, locus %in% L$locus[L$genome != DIO])
CAN <- L %>% filter(genome %in% DROS, locus %in% TWO$locus); if (!all(id(G) %in% id(CAN))) stop("a scored gene is not at a locus where Dionaea has one A and one B copy. Nothing written")
P <- paint_genes(G %>% transmute(genome, gene, chr, mb=mid/1e6), bind_rows(BLK, NOL))    # the label of the block each scored gene lies in
near <- function(x, y) { y <- sort(y); i <- findInterval(x, y); pmin(ifelse(i > 0, x - y[pmax(i, 1)], Inf), ifelse(i < length(y), y[pmin(i + 1, length(y))] - x, Inf)) }
PB$far <- NA_real_; for (k in split(seq_len(nrow(PB)), paste(PB$genome, PB$chr))) PB$far[k] <- near(PB$mb[k], G$mid[G$genome == PB$genome[k[1]] & G$chr == PB$chr[k[1]]]/1e6)
N <- bind_rows(tibble(sp=DIO, with_tandem=sum(BED$genome == DIO), genes=nrow(DG), scA=sum(VOTE$state == "A"), scB=sum(VOTE$state == "B"), scored=scA + scB, A=sum(side[DG$chr] == "A", na.rm=TRUE), B=sum(side[DG$chr] == "B", na.rm=TRUE), blocksA=nrow(FR), blocksB=nrow(FR), per_block=NA_real_, kb=NA_real_),
  lapply(DROS[c(1, 5, 2, 3, 4)], function(s) { p <- P[P$genome == s, ]; l <- PB[PB$genome == s, ]; b <- BLK[BLK$genome == s, ]
    tibble(sp=s, with_tandem=sum(BED$genome == s), genes=sum(SUN$genome == s), scA=sum(p$label == "A"), scB=sum(p$label == "B"), scored=sum(G$genome == s), A=sum(l$label == "A"), B=sum(l$label == "B"), blocksA=sum(b$label == "A"), blocksB=sum(b$label == "B"), per_block=median(b$nvote), kb=1000*median(l$far)) })) %>% mutate(labelled=A + B)
S <- colSums(N[N$sp != DIO, c("with_tandem","genes","scA","scB","scored","A","B","labelled")]); n_can <- nrow(CAN); n_two <- nrow(TWO); n_pl <- n_distinct(G$locus); n_blk <- nrow(BLK)

cat(sprintf("\n  five sundews: %s genes (%s with tandem copies)\n    %s of them at the %s loci where Dionaea has one A and one B copy\n    %s scored = %s, at %s loci\n    %s labelled = %s\n\n", fmt(S[["genes"]]), fmt(S[["with_tandem"]]), fmt(n_can), fmt(n_two), fmt(S[["scored"]]), pc(S[["scored"]], S[["genes"]]), fmt(n_pl), fmt(S[["labelled"]]), pc(S[["labelled"]], S[["genes"]])))
print(as.data.frame(N %>% transmute(species=sub("Drosera_", "", sub("_muscipula", "", sp)), genes, scored, scored_pct=round(100*scored/genes, 1), blocks_A=blocksA, blocks_B=blocksB, scored_per_block=per_block, kb_to_next_scored=round(kb), labelled, labelled_pct=round(100*labelled/genes, 1), A_pct=round(100*A/labelled, 1))), row.names=FALSE)
CUT <- SS %>% mutate(st=sub("[|][^|]*$", "", segment), k=as.integer(sub(".*[|]", "", segment))) %>% arrange(st, k) %>% group_by(st) %>% mutate(nx=lead(label)) %>% ungroup() %>% filter(!is.na(nx)); ab <- CUT$label %in% c("A","B") & CUT$nx %in% c("A","B")
cat(sprintf("\n  cuts: %d. A on one side and B on the other: %d | the same label on both: %d | no label on one side: %d\n", nrow(CUT), sum(ab & CUT$label != CUT$nx), sum(ab & CUT$label == CUT$nx), sum(!ab)))
odd <- TWO$locus[TWO$pairs > 1]; cat(sprintf("  check: Dionaea's two copies on two different pairs: %d of %s loci, with %d of the scored genes\n  check: scored genes that are a further copy of a tandem array: %d\n", length(odd), fmt(n_two), sum(G$locus %in% odd), sum(!id(G) %in% id(SUN))))
if (file.exists("DR/out/DR50_stretches.csv")) { ST <- rd("DR50_stretches.csv"); NP <- BED[BED$genome == "Nepenthes_gracilis", ]; g <- G %>% mutate(nmb=NP$mb[match(locus, NP$gene)], lab=P$label[match(id(G), id(P))]) %>% filter(!is.na(nmb), lab %in% c("A","B")); g$st <- 0L
  for (i in seq_len(nrow(ST))) g$st[g$region == VOTE$nep_chr[match(ST$pair[i], VOTE$pair)] & g$nmb >= ST$from_mb[i] & g$nmb <= ST$to_mb[i]] <- i
  cat("\n  check: scored sundew genes in the stretches in which Dionaea's B kept more, against all others\n"); print(as.data.frame(g %>% group_by(st) %>% summarise(genes=n(), on_the_side_of_their_label=pc(sum(sign(delta) == ifelse(lab == "A", -1, 1)), n()), on_the_A_side=pc(sum(delta < 0), n())) %>% arrange(st == 0, st) %>%
    transmute(stretch=ifelse(st == 0, "elsewhere", sprintf("pair %s, %.1f-%.1f Mb", sub("chr", "", ST$pair[pmax(st, 1)]), ST$from_mb[pmax(st, 1)], ST$to_mb[pmax(st, 1)])), genes, on_the_side_of_their_label, on_the_A_side)), row.names=FALSE) }
write_csv(N %>% transmute(species=sub("Drosera_", "D. ", sub("_muscipula", "", sp)), genes, scored, scoredpct=sprintf("%.1f", 100*scored/genes), blocksA, blocksB, perblock=per_block, kb=round(kb), labelled, labelledpct=sprintf("%.1f", 100*labelled/genes), Apct=sprintf("%.1f", 100*A/labelled)), "DR/tables/T2_genes_scored.csv", quote="none", na="")

# ---------------- 2. draw
CA <- "#1D9E75"; CB <- "#D85A30"; PA <- "#BFE3D6"; PQ <- "#F4CDBF"; INK <- "#262624"; SUB <- "#66645F"; GR <- "#D9D6CE"
W <- 10.6; H <- 6.75; png("DR/fig/paper/0c_genes_scored.png", width=W*200, height=H*200, res=200, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK); plot(NA, xlim=c(0, W), ylim=c(H, 0), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i")
tx <- function(x, y, s, col=INK, cex=.88, adj=0, ...) text(x, y, s, col=col, cex=cex, adj=c(adj, .5), ...); bar <- function(x, w, y, col, h=.15) if (w > 0) rect(x, y - h, x + w, y + h, col=col, border=NA)
tx(.25, .32, sprintf("%.0f%% of the genes are scored, and through them %.0f%% get a label", 100*sum(N$scored)/sum(N$genes), 100*sum(N$labelled)/sum(N$genes)), cex=1.25, font=2); if (nzchar(NOTE)) tx(W - .2, .32, NOTE, "#B3261E", .85, 1, font=2)
tx(.25, .84, "1  Which sundew genes can be scored", font=2); tx(.25, 1.08, "Five species together, bars to scale", SUB, .76)
y <- 1.46 + 0:3*.44; x0 <- 3.72; u <- 5.05/S[["genes"]]; s1 <- c("all genes", "Dionaea still has both copies", "scored", "labelled"); s2 <- c("", "only there can A and B be compared", "enough sequence for a gene tree", "in a block with 10 scored genes or more"); v <- c(S[["genes"]], n_can, S[["scored"]], S[["labelled"]]); s3 <- c("", sprintf(" at %s loci", fmt(n_two)), sprintf(" at %s loci", fmt(n_pl)), sprintf(" in %d blocks", n_blk))
for (r in 1:4) { tx(.32, y[r] - if (r == 1) 0 else .09, s1[r]); if (r > 1) tx(.32, y[r] + .11, s2[r], SUB, .74); tx(x0 + u*v[r] + .09, y[r], fmt(v[r]), cex=.84, font=2); tx(x0 + u*v[r] + .13 + strwidth(fmt(v[r]), cex=.84, font=2), y[r], s3[r], SUB, .78) }
bar(x0, u*v[1], y[1], GR); bar(x0, u*v[2], y[2], GR); bar(x0, u*v[3], y[3], GR); bar(x0, u*S[["scA"]], y[3], CA); bar(x0 + u*S[["scA"]], u*S[["scB"]], y[3], CB); bar(x0, u*S[["A"]], y[4], PA); bar(x0 + u*S[["A"]], u*S[["B"]], y[4], PQ)
tx(.25, 3.44, "2  Species by species", font=2); tx(.25, 3.68, "Green: A. Orange: B. Dark: scored. Pale: labelled through the scored genes around them. Grey: no label", SUB, .76)
x1 <- 1.62; u <- 5.85/max(N$genes); cx <- c(8.98, 10.32); tx(cx[1], 4.02, "scored", SUB, .8, 1); tx(cx[2], 4.02, "with a label", SUB, .8, 1); y <- 4.34 + (seq_len(nrow(N)) - 1)*.36
for (r in seq_len(nrow(N))) { n <- N[r, ]; tx(.32, y[r], if (n$sp == DIO) "Dionaea" else sub("Drosera_", "D. ", n$sp), font=3); bar(x1, u*n$genes, y[r], GR, .125); bar(x1, u*n$A, y[r], PA, .125); bar(x1 + u*n$A, u*n$B, y[r], PQ, .125); bar(x1, u*n$scA, y[r], CA, .125); bar(x1 + u*n$A, u*n$scB, y[r], CB, .125)
  tx(x1 + u*n$genes + .08, y[r], fmt(n$genes), SUB, .78); tx(cx[1], y[r], sprintf("%s (%.0f%%)", fmt(n$scored), 100*n$scored/n$genes), cex=.84, adj=1); tx(cx[2], y[r], sprintf(if (n$labelled == n$genes) "%.0f%%" else "%.1f%%", 100*n$labelled/n$genes), cex=.84, adj=1) }
tx(.25, H - .16, "Scored: in Dionaea, left on only one chromosome of its pair. In a sundew, with a \u0394 from its own gene tree", SUB, .76); invisible(dev.off())
cat("\n  wrote DR/fig/paper/0c_genes_scored.png, DR/tables/T2_genes_scored.csv\n")
