#!/usr/bin/env Rscript
# ============================================================================
# DR32 -- the blocks under 50% in DR31: is the label wrong, and why?
#
# For each of them, side by side:
#   what Dionaea says       Delta of the genes that gave the block its label.
#                           Nothing else goes into the call
#   what other Drosera say  is a copy closer to their A or to their B copy?
# and the most likely reason, looked for in this order:
#   two labels     one part of the block groups with A, the other with B (the
#                  same test as for cuts in Delta): a cut is missing
#   undecided      the other species do not contradict the label either: their
#                  answer is no different from a coin (binomial test, 5%)
#   borrowed       most measured genes in the block belong to a segment without
#                  a label, or to one too short to make a block. They took the
#                  label of the block they lie in
#   outvoted       its own genes do not point to the label, which came from a
#                  bigger piece of the same ancestral chromosome
#   too few genes  its own genes point to the label, but by less than twice
#                  the error of their median
#   unexplained    they point to it clearly
# The first row is a block that passes, for comparison.
#
# IN   as DR31     OUT  DR/fig/DR32_why_blocks_fail.png, DR/out/DR32_why_blocks_fail.csv
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr) })
options(width=190, dplyr.summarise.inform=FALSE); setwd(Sys.getenv("SUBG_BASE", getwd())); source("DR/phasing_functions.R")
rd <- function(f) read_csv(file.path("DR/out", f), show_col_types=FALSE)
G <- rd("DR02_gene_delta.csv") %>% rename(segment=in_segment) %>% mutate(mb=mid/1e6); SS <- rd("DR02_segments.csv"); BLK <- rd("DR02_blocks.csv"); PB <- rd("DR02_propagated_blocks.csv"); LOC <- read_tsv("DR/locus_meta.tsv", show_col_types=FALSE)
in_block <- function(genome, chr, mb) { out <- rep(NA_integer_, length(mb)); key <- paste(genome, chr); for (k in unique(key)) { j <- which(paste(BLK$genome, BLK$chr) == k); if (!length(j)) next; j <- j[order(BLK$lo[j])]; w <- key == k; out[w] <- j[findInterval(mb[w], BLK$lo[j])] }; out }
PB$block <- in_block(PB$genome, PB$chr, PB$mb); G$block <- in_block(G$genome, G$chr, G$mb); i <- match(G$segment, SS$segment); G$seg_n <- SS$n[i]
G$own <- !is.na(G$block) & G$region == BLK$region[G$block] & SS$label[i] == BLK$label[G$block]  # the genes that gave the block its label

# the check of DR31: for a copy and another species with both labels at the locus, which of its copies is the closest?
C <- LOC %>% filter(genome %in% DROS) %>% distinct(locus, tip, .keep_all=TRUE) %>% select(locus, tip, genome, gene) %>% inner_join(PB %>% select(genome, gene, mb, label, block), by=c("genome","gene"))
K <- rd("pairwise_ks.csv") %>% filter(sp1 %in% DROS, sp2 %in% DROS, sp1 != sp2, !is.na(dS), dS >= 0, dS < 5, codons >= 100)
O <- bind_rows(K %>% transmute(locus=anchor, tip=seq1, other=seq2, sp=sp2, dS), K %>% transmute(locus=anchor, tip=seq2, other=seq1, sp=sp1, dS)) %>% inner_join(C %>% select(locus, other=tip, lab2=label), by=c("locus","other")) %>%
  group_by(locus, tip, sp) %>% summarise(dA=suppressWarnings(min(dS[lab2 == "A"])), dB=suppressWarnings(min(dS[lab2 == "B"]))) %>% ungroup() %>% filter(is.finite(dA), is.finite(dB), dA != dB) %>% mutate(closest=ifelse(dA < dB, "A", "B"))
X <- C %>% inner_join(O, by=c("locus","tip")); B <- X %>% group_by(block) %>% summarise(tests=n(), same=100*mean(label == closest), to_A=100*mean(closest == "A")) %>% filter(tests >= 10)
bad <- B %>% filter(same < 50); if (!nrow(bad)) { cat("no block fails\n"); quit() }

two <- function(b) { v <- (X %>% filter(block == b) %>% group_by(tip) %>% summarise(mb=mb[1], v=mean(closest == label)) %>% arrange(mb))$v; set.seed(1); k <- find_cuts(v); if (!length(k)) return(FALSE); m <- tapply(v, cumsum(seq_along(v) %in% (k + 1L)), mean); min(m) < .4 && max(m) > .6 }
SAY <- c(borrowed="mostly genes without a label of their own", outvoted="own genes disagree, a bigger piece decided", `too few genes`="too few genes, median too close to zero", unexplained="no reason found", `two labels`="A in one part, B in the other: missed cut", undecided="the other species are undecided too")
why <- function(b) { t_ <- B[B$block == b, ]; g <- G[which(G$block == b), ]; o <- g[g$own, ]; m <- median(o$delta); sgn <- if (BLK$label[b] == "A") -1 else 1; se <- 1.25*sd(G$delta - ave(G$delta, G$segment, FUN=median))/sqrt(nrow(o))
  data.frame(block=b, own=nrow(o), others=sum(!g$own), own_median=m, segment_genes=max(o$seg_n), reason=if (two(b)) "two labels" else if (binom.test(round(t_$same*t_$tests/100), t_$tests)$p.value > .05) "undecided" else if (sum(!g$own) > nrow(o)) "borrowed" else if (m*sgn < BAND) "outvoted" else if (m*sgn < 2*se) "too few genes" else "unexplained") }
T <- bad %>% inner_join(bind_rows(lapply(bad$block, why)), by="block") %>% arrange(match(reason, names(SAY)), desc(tests)); b_ <- T$block
OUT <- T %>% transmute(species=sub("Drosera_", "", BLK$genome[b_]), ancestral=sub("chr(.*)_dom", "\\1", BLK$region[b_]), chromosome=sub("_collapsed", "", BLK$chr[b_]), Mb=sprintf("%.1f-%.1f", BLK$first_mb[b_], BLK$last_mb[b_]), called=BLK$label[b_], `own genes`=own, `their median`=sprintf("%+.2f", own_median), `genes in the segment`=segment_genes, `genes of others`=others, comparisons=tests, `closer to A %`=round(to_A), `closer to B %`=round(100 - to_A), reason)
write_csv(OUT, "DR/out/DR32_why_blocks_fail.csv"); cat(sprintf("%d of %d blocks under 50%%: %s\n\n", nrow(T), nrow(B), { z <- sort(table(T$reason), decreasing=TRUE); paste(names(z), z, collapse=", ") })); print(as.data.frame(OUT), row.names=FALSE)

# one row per block
mid_n <- median(BLK$nvote); fine <- B %>% filter(same > 75, !block %in% G$block[!is.na(G$block) & !G$own]) %>% mutate(first=!(BLK$genome[block] == "Drosera_capensis" & BLK$label[block] == "B")) %>% arrange(first, abs(BLK$nvote[block] - mid_n)) %>% head(1)
R <- bind_rows(fine %>% transmute(block, tests, to_A, say="(passes: both say the same)"), T %>% transmute(block, tests, to_A, say=unname(SAY[reason]))); und <- c(rep(FALSE, nrow(fine)), T$reason == "undecided"); R$y <- -(seq_len(nrow(R)) + .6*(seq_len(nrow(R)) > nrow(fine)) + .6*und); b_ <- R$block
INK <- "#262624"; SUB <- "#66645F"; CL <- c(A="#1D9E75", B="#D85A30"); LT <- c(A="#9FD6C3", B="#F0B8A2"); NOTE <- Sys.getenv("FIG_NOTE"); H <- 1.95 + .34*(nrow(R) + 1.6); yl <- c(min(R$y) - .7, -.35)
png("DR/fig/DR32_why_blocks_fail.png", width=13.4*160, height=H*160, res=160, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK); plot.new()
pan <- function(x0, x1, xl, y0=.42/H, y1=1 - 1.12/H, yl_=yl) { par(fig=c(x0, x1, y0, y1), new=TRUE); plot(NA, xlim=xl, ylim=yl_, axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i") }; hd <- function(a, b) { mtext(a, 3, line=1.3, adj=0, font=2, cex=.92, col=INK); mtext(b, 3, line=.3, adj=0, cex=.74, col=SUB) }
pan(0, 1, 0:1, 0, 1, 0:1); text(.012, 1 - .12/H, sprintf("The %d blocks under 50%%: %d wrong, at least in part, %d undecided", nrow(T), sum(!und) - nrow(fine), sum(und)), adj=c(0,1), font=2, cex=1.35, col=INK); if (nzchar(NOTE)) text(.995, 1 - .06/H, NOTE, adj=c(1,1), col="#B3261E", font=2, cex=.95)
pan(.012, .285, 0:1); hd("Block", "ancestral chromosome on today's"); text(0, R$y, sprintf("%s: %s on %s, %.1f-%.1f Mb", sub("Drosera_", "", BLK$genome[b_]), sub("chr(.*)_dom", "\\1", BLK$region[b_]), sub("_collapsed", "", BLK$chr[b_]), BLK$first_mb[b_], BLK$last_mb[b_]), adj=0, cex=.76, col=INK); text(.97, R$y, BLK$label[b_], font=2, cex=.95, col=CL[BLK$label[b_]]); mtext("we call it", 3, line=.3, at=.97, cex=.74, col=SUB)
pan(.31, .565, c(-1.05, 1.05)); hd("What Dionaea says", "one dot = \u0394 of one gene, black = their median (the call)"); segments(0, yl[1], 0, yl[2], col="#A9A7A0"); set.seed(1)
for (i in seq_len(nrow(R))) { d <- G$delta[which(G$block == b_[i] & G$own)]; points(d, R$y[i] + runif(length(d), -.2, .2), pch=19, cex=.6, col=adjustcolor(ifelse(d < 0, CL["A"], CL["B"]), .6)); segments(median(d), R$y[i] - .36, median(d), R$y[i] + .36, lwd=3, lend=1, col=INK) }
axis(1, c(-1, 0, 1), c("A", "0", "B"), tick=FALSE, line=-.8, cex.axis=.8, col.axis=SUB)
pan(.59, .725, c(0, 100)); hd("What other Drosera say", "closer to their A or B copy"); a_ <- R$to_A >= 50; rect(0, R$y - .34, R$to_A, R$y + .34, col=LT["A"], border=NA); rect(R$to_A, R$y - .34, 100, R$y + .34, col=LT["B"], border=NA); segments(50, yl[1], 50, yl[2], lty=2, col=INK)
if (any(a_)) text(3, R$y[a_], sprintf("%.0f%% A", R$to_A[a_]), adj=0, cex=.74, col=INK); if (any(!a_)) text(97, R$y[!a_], sprintf("%.0f%% B", 100 - R$to_A[!a_]), adj=1, cex=.74, col=INK); axis(1, 50, "50%", tick=FALSE, line=-.8, cex.axis=.8, col.axis=SUB)
pan(.74, .995, 0:1); hd("Likely reason", "why the call went wrong, if it did"); text(0, R$y, R$say, adj=0, cex=.76, col=INK); invisible(dev.off())
