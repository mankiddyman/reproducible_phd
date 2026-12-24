#!/usr/bin/env Rscript
# ============================================================================
# DR28 -- the figures of the phasing, drawn from the current labels
#
#   1_how_a_gene_gets_its_label  one chromosome, step by step; and how much
#                                hangs on the two size limits
#   2_genes_and_segments         Delta of every measured gene, every segment
#   3_other_species_agree        the independent check, by species pair
#   4_three_copies               what loci with three copies read. D. capensis
#                                doubled again: each recent pair counts once
#   5_edges                      Delta on either side of a block border
#   S3_why_B_scores_better       the distances behind figure 3
#   S5_edges_by_kind             figure 5, borders from synteny and cuts apart
#
#   Rscript DR/DR28_figures.R [species chromosome]     (for figure 1)
#   Without arguments: a chromosome with a clear cut, both blocks beside it
#   with 20 measured genes or more. D. paradoxa if it has one.
#
# Green and orange are A and B. Only the ancestral chromosomes have colours of
# their own: those of the GENESPACE riparian plot. A title that states a
# result is used only if the numbers say so.
#
# IN   DR/out/DR02_gene_delta.csv, DR02_segments.csv, DR02_blocks.csv,
#      DR02_propagated_blocks.csv, pairwise_ks.csv, DR21c_2_shuffle.csv (from
#      DR21_copynumber.R, then DR21c_three_copy.R), DR/locus_meta.tsv,
#      ../genespace/results/combBed.txt, DR/phasing_functions.R
# OUT  DR/fig/paper/*.png, DR/out/DR28_cross_species.csv, DR28_capensis.csv
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
options(dplyr.summarise.inform=FALSE); setwd(Sys.getenv("SUBG_BASE", getwd())); source("DR/phasing_functions.R")
arg <- commandArgs(TRUE); NOTE <- Sys.getenv("FIG_NOTE")                      # FIG_NOTE: printed on the figures when they are not real data
CA <- "#1D9E75"; CB <- "#D85A30"; GR <- "#A9A7A0"; INK <- "#262624"; SUB <- "#66645F"; GRID <- "#E9E8E4"; VIO <- "#5B4DB2"
CL <- c(A=CA, B=CB, ambiguous=GR, unresolved=GR)
UNIT <- setNames(c("#C9665E","#F79A5B","#FFD27F","#A9DDA9","#86CFF2","#6C8EF5","#9466E0","#F2A7E8"), paste0("chr", c(2,3,4,5,6,7,9,10), "_dom"))
rd <- function(f) read_csv(file.path("DR/out", f), show_col_types=FALSE)
G <- rd("DR02_gene_delta.csv") %>% rename(segment=in_segment) %>% mutate(mb=mid/1e6); SS <- rd("DR02_segments.csv"); BLK <- rd("DR02_blocks.csv"); PB <- rd("DR02_propagated_blocks.csv")
G$label <- SS$label[match(G$segment, SS$segment)]; ALL <- read_genes() %>% filter(rep) %>% select(-rep)
nice <- function(g) sub("Drosera_", "D. ", g); fmt <- function(x) format(x, big.mark=",", trim=TRUE)
dir.create("DR/fig/paper", showWarnings=FALSE, recursive=TRUE)
open_png <- function(f, w, h) { png(file.path("DR/fig/paper", f), width=w*160, height=h*160, res=160, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", col.axis=SUB, fg=INK); plot.new() }
page <- function() { par(fig=c(0,1,0,1), new=TRUE); plot(NA, xlim=0:1, ylim=0:1, axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i") }                # the whole sheet, 0 to 1
panel <- function(x0, x1, y0, y1, xlim, ylim, log="") { par(fig=c(x0, x1, y0, y1), new=TRUE); plot(NA, xlim=xlim, ylim=ylim, log=log, axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i") }
head_ <- function(t, s=NULL, up=0) { mtext(t, 3, line=(if (is.null(s)) .5 else 1.75 + (length(s)-1)*1.05) + up, adj=0, cex=.98, font=2, col=INK, xpd=NA)
  for (i in seq_along(s)) mtext(s[i], 3, line=.55 + (length(s)-i)*1.05 + up, adj=0, cex=.8, col=SUB, xpd=NA) }
gx <- function(at) abline(v=at, col=GRID, xpd=FALSE); gy <- function(at) abline(h=at, col=GRID, xpd=FALSE)
ax <- function(side, at, lab=at, line=-.6) { u <- par("usr")[if (side == 1) 1:2 else 3:4]; if (side == 1 && par("xlog")) u <- 10^u; e <- 1e-6*diff(u); k <- at >= u[1]-e & at <= u[2]+e; axis(side, at=at[k], labels=lab[k], tick=FALSE, line=line, las=1, cex.axis=.8) }
on_ <- function(fill) { v <- col2rgb(fill); ifelse(colSums(v*c(.299,.587,.114)) > 150, INK, "white") }                     # dark or white text on a coloured field
note <- function() if (nzchar(NOTE)) { page(); text(.995, .992, NOTE, adj=c(1,1), col="#B3261E", font=2, cex=.95) }

# ---------------------------------------------------------------------------- 1
cat("figure 1: how a gene gets its label\n")
tk <- G %>% group_by(genome, region, chr) %>% summarise(n=n(), ncut=n_distinct(segment)-1L, labs=n_distinct(label[label %in% c("A","B")])) %>% ungroup()
cuts <- BLK %>% arrange(genome, chr, lo) %>% group_by(genome, chr) %>% mutate(l2=lead(label), r2=lead(region), n2=lead(nvote), blocks=n(), tracks=n_distinct(region)) %>% ungroup() %>% filter(region == r2, label != l2) %>% mutate(weaker=pmin(nvote, n2))
clear <- cuts %>% filter(weaker >= 20, tracks >= 3) %>% arrange(genome != "Drosera_paradoxa", desc(blocks)); if (!nrow(clear)) clear <- cuts %>% arrange(genome != "Drosera_paradoxa", desc(weaker))
if (length(arg) >= 2) { SP <- arg[1]; CHR <- arg[2] } else if (nrow(clear)) { SP <- clear$genome[1]; CHR <- clear$chr[1] } else { z <- BLK %>% count(genome, chr) %>% arrange(genome != "Drosera_paradoxa", desc(n)); SP <- z$genome[1]; CHR <- z$chr[1] }
cat(sprintf("  example: %s %s\n", SP, CHR)); z <- clear %>% filter(paste(genome, chr) != paste(SP, CHR)) %>% distinct(genome, chr) %>% head(6); if (nrow(z)) cat("  others with a clear cut:", paste(z$genome, z$chr, collapse=" | "), "\n")
g <- G %>% filter(genome==SP, chr==CHR); b <- BLK %>% filter(genome==SP, chr==CHR) %>% arrange(lo); s <- SS %>% filter(genome==SP, chr==CHR); a <- ALL %>% filter(genome==SP, chr==CHR); END <- max(a$mb)*1.002
b$hi <- pmin(b$hi, END); rows <- g %>% group_by(region) %>% summarise(first=min(mb)) %>% arrange(first) %>% pull(region); xt <- pretty(c(0, END), 6); xt <- xt[xt < END]
open_png("1_how_a_gene_gets_its_label.png", 17.8, 13.1); L0 <- .068; L1 <- .682; R0 <- .727; R1 <- .994
page()
text(.008, .991, sprintf("How a Drosera gene gets its A/B label: %s %s", nice(SP), CHR), adj=c(0,1), font=2, cex=1.5, col=INK)
text(.008, .9695, sprintf("%s genes  |  %s of them measured (a \u0394 of their own)  |  %d tracks, %d segments  |  %d blocks on this chromosome", fmt(nrow(a)), fmt(nrow(g)), length(rows), nrow(s), nrow(b)), adj=c(0,1), cex=.98, col=SUB)
ft <- c("How a label is made.  (1) \u0394 of a gene, at loci where Dionaea kept both copies: in a small tree of the gene and Dionaea's two copies, the point where the gene's branch leaves the path between them. -1 = at the A copy, 0 = half-way, +1 = at the B copy.",
        "(2) Track: all measured genes of one ancestral chromosome on this chromosome, in order; what lies between them is skipped.  (3) Cut: every possible cut is scored; the best one stays if it beats 95% of the best cuts in 999 shuffled orders, then each piece is looked at again.",
        "(4) Label: segment median below -0.05 = A, above +0.05 = B, otherwise ambiguous.  (5) Block: a run of at least 3 measured genes with the same ancestral chromosome and label. Every gene takes the label of the block it sits in.")
for (i in 1:3) text(.008, .0385 - (i-1)*.0125, ft[i], adj=c(0,1), cex=.78, col=SUB)
strip <- function(fill, lab, col, h=c(0,1)) if (nrow(b)) { rect(b$lo, h[1], b$hi, h[2], col=fill, border="white", lwd=1.2); w <- b$hi-b$lo; k <- w > END*.012; text(((b$lo+b$hi)/2)[k], mean(h), lab[k], col=rep_len(col, length(k))[k], font=2, cex=.92) }
panel(L0, L1, .876, .905, c(0, END), 0:1); head_("1  Ancestral chromosomes along this one", "from synteny; the number is the Nepenthes chromosome, and one of them can sit in several places. Colours as in the GENESPACE plot"); strip(UNIT[b$region], sub("chr(.*)_dom", "\\1", b$region), on_(UNIT[b$region]))
Y0 <- .386; Y1 <- .830; rh <- (Y1-Y0)/length(rows)
for (i in seq_along(rows)) { r <- rows[i]; y1 <- Y1 - (i-1)*rh; panel(L0, L1, y1 - rh*.93, y1, c(0, END), c(-1.42, 1.08))
  if (i == 1) head_("2  Tracks: one row per ancestral chromosome, read from left to right as one series", "dot = \u0394 of one gene, coloured by the label of its segment  |  bar = segment median  |  dashed = cut  |  coloured line = where this ancestral chromosome sits")
  gx(xt); gy(c(-1, 1)); rect(0, -.05, END, .05, col="#DEDCD6", border=NA); z <- g %>% filter(region==r); q <- s %>% filter(region==r) %>% arrange(mb_lo); k <- b %>% filter(region==r)
  if (nrow(q) > 1) { cx <- (head(q$mb_hi, -1) + tail(q$mb_lo, -1))/2; segments(cx, -1.3, cx, 1.05, lty=2, col=INK, lwd=1.3) }
  points(z$mb, z$delta, pch=19, cex=.42, col=adjustcolor(CL[z$label], .62)); segments(q$mb_lo, q$med_delta, q$mb_hi, q$med_delta, lwd=4.2, lend=1, col=CL[q$label]); if (nrow(k)) rect(k$lo, -1.38, k$hi, -1.2, col=UNIT[r], border=NA)
  ax(2, c(-1, 0, 1)); mtext(r, 2, line=2.1, las=1, cex=.82, col=INK, adj=1, at=0) }
page(); text(.008, (Y0+Y1)/2, "\u0394", cex=1.15, col=INK)
panel(L0, L1, .318, .354, c(0, END), 0:1); head_("3  Blocks: every gene in a block takes its label"); strip(CL[b$label], b$label, "white"); ax(1, xt); mtext("position on the chromosome (Mb)", 1, line=1.25, cex=.85, col=INK)
t4 <- tk %>% filter(genome==SP, chr==CHR) %>% arrange(desc(region %in% (cuts %>% filter(genome==SP, chr==CHR) %>% arrange(desc(weaker)) %>% pull(region) %>% head(1))), desc(ncut > 0 & labs > 1), desc(n)) %>% slice(1); z <- g %>% filter(region==t4$region) %>% arrange(mb); v <- z$delta; n <- length(v); sc <- cut_scores(v); k <- MINSEG:(n-MINSEG); px <- (z$mb[k] + z$mb[k+1])/2
set.seed(1); nul <- replicate(NPERM, max(cut_scores(sample(v)))); q95 <- quantile(nul, .95); i <- which.max(sc); beat <- 100*mean(nul < sc[i]); yl <- c(0, max(sc, q95)*1.22); xl <- range(px) + c(-.03, .03)*diff(range(px))
panel(L0, L1, .083, .219, xl, yl); head_(sprintf("4  How a cut is chosen, on the %s track (%d genes)", t4$region, n), c("height = how different the two sides are if the track is cut here: the difference between their mean \u0394, weighted by how many genes they hold (at least 5 on each side).", "The best cut stays only if it beats 95% of the best cuts in shuffled orders."))
gx(pretty(xl)); gy(pretty(yl, 4)); lines(px, sc, col=VIO, lwd=2); segments(xl[1], q95, xl[2], q95, lty=2, col=SUB)
say <- "95% of the shuffled orders stay below this line"; tw <- strwidth(say, cex=.8)*1.03; lb <- if (px[i] > mean(xl)) px[i] - c(.36, 0)*diff(xl) else px[i] + c(0, .36)*diff(xl)      # these words go where the curve and the other label are not
spot <- expand.grid(x=seq(xl[2] - tw, xl[1], length.out=15), up=c(TRUE, FALSE)); spot$free <- mapply(function(x, up) { if (length(px) < 3 || up && sc[i] < q95 + .16*yl[2] && lb[1] < x + tw && lb[2] > x) return(0)
  y <- suppressWarnings(approx(px, sc, seq(x, x + tw, length.out=40), rule=2)$y); w <- if (up) c(q95, q95 + .1*yl[2]) else c(q95 - .1*yl[2], q95); min(.04*yl[2], pmax(y - w[2], w[1] - y, 0)) }, spot$x, spot$up)
spot <- spot[which.max(spot$free), ]; text(spot$x, q95, say, adj=c(0, if (spot$up) -.5 else 1.5), cex=.8, col=SUB)
points(px[i], sc[i], pch=19, cex=1.4, col=VIO); text(px[i], sc[i], sprintf("best cut, %.1f Mb: beats %.1f%% of the shuffled orders", px[i], beat), adj=c(if (px[i] > mean(xl)) 1.03 else -.03, -.9), cex=.86, col=VIO)
ax(1, pretty(xl)[pretty(xl) >= xl[1] & pretty(xl) <= xl[2]]); ax(2, pretty(yl, 4)); mtext("position of the cut (Mb)", 1, line=1.4, cex=.85, col=INK); mtext("score", 2, line=3.2, cex=.85, col=INK)

# 5: can a few genes stand for their block? They are left out of the block they are compared with
V <- G %>% filter(label %in% c("A","B")) %>% arrange(genome, chr, mb) %>% mutate(ch=paste(genome, chr)); bk <- paste(BLK$genome, BLK$chr)
V$blk <- NA_integer_; for (c_ in unique(V$ch)) { j <- which(bk == c_); if (length(j)) { j <- j[order(BLK$lo[j])]; w <- V$ch == c_; V$blk[w] <- j[findInterval(V$mb[w], BLK$lo[j])] } }
V <- V %>% filter(!is.na(blk), region==BLK$region[blk], label==BLK$label[blk]); D <- split(V$delta, V$blk); call <- function(m) ifelse(m < -BAND, "A", ifelse(m > BAND, "B", "-")); KS_ <- c(1,2,3,5,7,10,15,25,35,50,75,100)
W5 <- bind_rows(lapply(KS_, function(k) bind_rows(lapply(names(D), function(nm) { v <- D[[nm]]; n <- length(v); if (n < k + 5) return(NULL); at <- unique(round(seq(1, n-k+1, length.out=min(40, n-k+1))))
  r <- vapply(at, function(i) { w <- i:(i+k-1); c(median(v[w]), median(v[-w])) }, numeric(2)); ok <- call(r[2,]) != "-"; data.frame(k=k, blk=nm, right=sum((call(r[1,]) == call(r[2,]))[ok]), tried=sum(ok)) })))) %>% filter(tried > 0)
set.seed(2); P5 <- bind_rows(lapply(split(W5, W5$k), function(w) { q <- quantile(replicate(400, { i <- sample.int(nrow(w), replace=TRUE); 100*sum(w$right[i])/sum(w$tried[i]) }), c(.025, .975))   # whole blocks are drawn again
  data.frame(k=w$k[1], blocks=nrow(w), pct=100*sum(w$right)/sum(w$tried), lo=q[[1]], hi=q[[2]]) })) %>% filter(blocks >= 10)
k95 <- P5$k[round(P5$pct) >= 95][1]; kt <- c(1,3,10,30,100,300); lx <- c(.75, 400)
panel(R0, R1, .722, .905, lx, c(min(60, floor(min(P5$lo)/10)*10) - 11, 104), "x"); head_(if (is.na(k95)) "5  How many genes does a label need?" else "5  One gene is a guess, a stretch is not", c("k neighbouring genes on their own, against what the rest of their block says", if (!is.na(k95)) sprintf("dotted: 95%% agreement is reached at k = %d", k95) else "(bars: 95% interval)"))
gx(kt); gy(seq(50, 100, 10)); segments(lx[1], 95, lx[2], 95, lty=2, col=GR); if (!is.na(k95)) segments(k95, par("usr")[3], k95, 104, lty=3, col=SUB); arrows(P5$k, P5$lo, P5$k, P5$hi, length=0, lwd=2.4, col=adjustcolor(INK, .3)); lines(P5$k, P5$pct, lwd=2, col=INK); points(P5$k, P5$pct, pch=19, col=INK)
j <- P5$k %in% c(1,2,3,5,10,15,25,50,100); text(P5$k[j]*ifelse(P5$k[j] %in% k95, .86, 1), P5$pct[j], sprintf("%.0f", P5$pct[j]), pos=ifelse(P5$pct[j] > 97, 1, 3), offset=.65, cex=.76, col=INK); j <- P5$k %in% c(1,3,5,10,25,50,100); text(P5$k[j], par("usr")[3], P5$blocks[j], pos=3, offset=.2, cex=.68, col=SUB); text(lx[1], par("usr")[3], "blocks long enough for this k:", adj=c(-.02, -2.3), cex=.68, col=SUB)
ax(1, kt); ax(2, seq(60, 100, 10)); mtext("k, measured genes", 1, line=1.4, cex=.85, col=INK); mtext("same label as the rest (%)", 2, line=2.3, cex=.85, col=INK)
br <- 10^seq(log10(2.6), log10(max(BLK$nvote)*1.05), length.out=17); h <- hist(BLK$nvote, br, plot=FALSE)$counts
panel(R0, R1, .520, .640, lx, c(0, max(h)*1.1), "x"); head_("6  Block sizes", sprintf("%d blocks in five species; half of them have %d measured genes or more", nrow(BLK), as.integer(median(BLK$nvote)))); gx(kt); gy(pretty(c(0, h), 3)); rect(head(br, -1), 0, tail(br, -1), h, col="#8F88C9", border="white")
ax(1, kt); ax(2, pretty(c(0, h), 3)); mtext("measured genes in the block", 1, line=1.4, cex=.85, col=INK); mtext("blocks", 2, line=2.3, cex=.85, col=INK)

# 7 and 8: the two size limits, changed one at a time
now <- setNames(PB$label, paste(PB$genome, PB$gene)); nowR <- setNames(PB$region, paste(PB$genome, PB$gene)); GG <- G %>% select(genome, region, chr, mid, delta, segment)
diff_ <- function(p) { if (!nrow(p)) return(c(call=NA_real_, unit=NA_real_)); key <- paste(p$genome, p$gene); c(call=100*mean(p$label != now[key], na.rm=TRUE), unit=100*mean(p$region != nowR[key], na.rm=TRUE)) }
own <- paint_genes(ALL, BLK %>% mutate(region=as.character(nvote))); P7 <- bind_rows(lapply(c(3,5,10,25,50,100), function(m) { d <- diff_(paint_genes(ALL, make_blocks(GG, SS, m))); data.frame(m=m, call=d[["call"]], unit=d[["unit"]], own=100*mean(as.integer(own$region) < m)) })) %>% filter(!is.na(call))
P8 <- bind_rows(lapply(c(3,5,10,25,50), function(m) { x <- find_segments(GG, side=as.integer(m)); y <- label_segments(x, side=as.integer(m)); d <- diff_(paint_genes(ALL, make_blocks(x, y))); data.frame(m=m, call=d[["call"]], cuts=nrow(y) - nrow(tk)) })) %>% filter(!is.na(call))
x <- find_segments(GG, salt=1); other <- diff_(paint_genes(ALL, make_blocks(x, label_segments(x))))[["call"]]
top <- max(P7[-1])*1.12 + .5; panel(R0, R1, .292, .412, lx, c(0, top), "x"); head_("7  What if small blocks were not allowed?", "smaller ones are absorbed by their neighbours (smallest now: 3 genes)"); gx(kt); gy(pretty(c(0, top), 4)); cs <- c(call=INK, own=GR, unit=VIO); lt <- c(call=1, own=2, unit=4)
for (c_ in c("own","unit","call")) { lines(P7$m, P7[[c_]], col=cs[c_], lwd=if (c_=="call") 2.6 else 1.7, lty=lt[c_]); points(P7$m, P7[[c_]], pch=19, cex=.85, col=cs[c_]) }
e <- P7[nrow(P7), ]; ly <- c(own=e$own, unit=e$unit, call=e$call); o <- order(ly); gap <- top*.115; for (i in 2:3) if (ly[o[i]] - ly[o[i-1]] < gap) ly[o[i]] <- ly[o[i-1]] + gap; text(e$m*1.14, ly, c("own block gone","other anc. chrom.","other label"), adj=0, cex=.74, col=c("#77756F", VIO, INK))
ax(1, kt); ax(2, pretty(c(0, top), 4)); mtext("smallest block allowed", 1, line=1.4, cex=.85, col=INK); mtext("% of labelled genes", 2, line=2.3, cex=.85, col=INK)
top <- max(P8$call, other)*1.3 + .4; panel(R0, R1, .083, .203, lx, c(0, top), "x"); head_("8  What if a cut needed more genes on each side?", "genes needed on each side of a cut (now 5); numbers: cuts made"); gx(kt); gy(pretty(c(0, top), 4)); segments(lx[1], other, lx[2], other, lty=3, col=SUB); text(lx[2], other, sprintf("other shuffles, same limit: %.1f%%", other), adj=c(1, -.5), cex=.7, col=SUB)
lines(P8$m, P8$call, lwd=2.6, col=INK); points(P8$m, P8$call, pch=19, col=INK); text(P8$m, P8$call, P8$cuts, pos=3, offset=.55, cex=.76, col=INK); ax(1, kt); ax(2, pretty(c(0, top), 4)); mtext("genes needed on each side", 1, line=1.4, cex=.85, col=INK); mtext("% with another label", 2, line=2.3, cex=.85, col=INK)
note(); invisible(dev.off())
cat("  k genes on their own, same label as the rest of their block:", paste(sprintf("%d: %.0f%%", P5$k, P5$pct), collapse="  "), "\n")
cat("  smallest block allowed, % of genes with another label:      ", paste(sprintf("%d: %.1f", P7$m, P7$call), collapse="  "), "\n")
cat("  genes on each side of a cut, % with another label:          ", paste(sprintf("%d: %.1f", P8$m, P8$call), collapse="  "), sprintf(" (other shuffles: %.1f)\n", other))

# ---------------------------------------------------------------------------- 2
cat("figure 2: every measured gene\n"); OR <- c("Drosera_regia","Drosera_binata","Drosera_paradoxa","Drosera_scorpioides","Drosera_capensis"); S5 <- SS %>% filter(n >= MINSEG)
open_png("2_genes_and_segments.png", 13.4, 6.7); page()
text(.01, .985, if (mean(!S5$label %in% c("A","B")) < .1) "Single genes overlap, segments do not" else "\u0394 of every measured gene, and of every segment", adj=c(0,1), font=2, cex=1.35, col=INK); text(.01, .942, "Top: \u0394 of every measured gene; dashed = middle of the genes on A and on B segments.  Bottom: one dot per segment, at the median \u0394 of its genes.", adj=c(0,1), cex=.9, col=SUB)
text(.525, .508, "\u0394 of a gene   (-1 = at Dionaea's A copy, 0 = half-way, +1 = at its B copy)", cex=.9, col=INK); text(.525, .062, "median \u0394 of a segment   (dotted: \u00b10.05, no label in between)", cex=.9, col=INK); lx_ <- c(.40, .47, .54); for (i in 1:3) { points(lx_[i], .022, pch=21, bg=CL[c("A","B","ambiguous")[i]], col="white", cex=1.7); text(lx_[i] + .009, .022, c("A","B","ambiguous")[i], adj=0, cex=.88, col=INK) }
Q <- S5 %>% mutate(bin=floor(pmin(pmax(med_delta, -.599), .599)/.05) + .5) %>% arrange(genome, bin, med_delta) %>% group_by(genome, bin) %>% mutate(y=row_number()) %>% ungroup(); YM <- max(8, max(Q$y) + 1)
W <- .182; for (j in 1:5) { sp <- OR[j]; x0 <- .058 + (j-1)*(W + .0065); x1 <- x0 + W - .012; d <- G %>% filter(genome==sp); h <- hist(d$delta, seq(-1, 1, .05), plot=FALSE)$counts; ym <- max(h)*1.06
  panel(x0, x1, .575, .845, c(-1.03, 1.03), c(0, ym)); gx(c(-1,-.5,0,.5,1)); gy(pretty(c(0, ym), 4)); rect(seq(-1, .95, .05), 0, seq(-.95, 1, .05), h, col="#8A8882", border="white", lwd=.6); for (l in c("A","B")) { m <- median(d$delta[d$label==l]); segments(m, 0, m, ym, lty=2, lwd=1.8, col=CL[l]) }
  mtext(nice(sp), 3, line=1.0, font=4, cex=.88, col=INK); q <- d %>% filter(label %in% c("A","B")); mtext(sprintf("%s genes, %.0f%% on their segment's side", fmt(nrow(d)), 100*mean((q$delta < 0) == (q$label == "A"))), 3, line=.1, cex=.74, col=SUB); ax(1, c(-1,-.5,0,.5,1), c("-1","-0.5","0","0.5","1"), -.85); ax(2, pretty(c(0, ym), 4), line=-.75); if (j == 1) mtext("genes", 2, line=2.2, cex=.85, col=INK)
  q <- Q %>% filter(genome==sp); ym <- YM
  panel(x0, x1, .125, .405, c(-.63, .63), c(0, ym)); gx(c(-.6,-.3,0,.3,.6)); segments(c(-.05,.05), 0, c(-.05,.05), ym, lty=3, col=SUB); points(q$bin*.05, q$y - .4, pch=21, cex=1.3, bg=CL[q$label], col="white", lwd=.7); segments(-.63, 0, .63, 0, col=GR)
  mtext(sprintf("%d segments", nrow(q)), 3, line=.1, cex=.74, col=SUB); ax(1, c(-.6,-.3,0,.3,.6), c("-0.6","-0.3","0","0.3","0.6"), -.85) }
note(); invisible(dev.off())
pr <- function(d) print(as.data.frame(d), row.names=FALSE)
pr(G %>% group_by(genome) %>% summarise(genes=n(), mid_A=round(median(delta[label=="A"]), 2), mid_B=round(median(delta[label=="B"]), 2), on_the_right_side_pct=round(100*mean((delta < 0) == (label=="A"), na.rm=TRUE), 1)) %>% left_join(S5 %>% group_by(genome) %>% summarise(segments=n(), without_label=sum(!label %in% c("A","B"))), by="genome"))

# ---------------------------------------------------------------------------- 3
cat("figure 3: do other species agree?\n"); LOC <- read_tsv("DR/locus_meta.tsv", show_col_types=FALSE); KS <- rd("pairwise_ks.csv"); X <- cross_species(PB, LOC, KS); set.seed(3); Z <- bind_rows(lapply(1:20, function(i) cross_species(PB, LOC, KS, shuffle=TRUE)))
wil <- function(k, n, z=1.96) { p <- k/n; m <- (p + z^2/(2*n))/(1 + z^2/n); h <- z*sqrt(p*(1-p)/n + z^2/(4*n^2))/(1 + z^2/n); c(m-h, m+h)*100 }
sumup <- function(d) d %>% group_by(copy, .add=TRUE) %>% summarise(tests=n(), pct=100*mean(right), lo=wil(sum(right), n())[1], hi=wil(sum(right), n())[2]) %>% ungroup()
P <- bind_rows(sumup(X %>% group_by(sp1, sp2)), sumup(X) %>% mutate(sp1="all", sp2="pairs")) %>% left_join(bind_rows(Z %>% group_by(sp1, sp2, copy) %>% summarise(shuffled=100*mean(right)), Z %>% group_by(copy) %>% summarise(shuffled=100*mean(right)) %>% mutate(sp1="all", sp2="pairs")), by=c("sp1","sp2","copy"))
write_csv(P, "DR/out/DR28_cross_species.csv"); o <- P %>% distinct(sp1, sp2) %>% mutate(set=ifelse(sp1=="all", 0, ifelse(sp1=="regia", 2, 1))) %>% arrange(set); o$y <- rev(seq_len(nrow(o))) + ifelse(o$set==0, 1.3, ifelse(o$set==1, .6, 0))
open_png("3_other_species_agree.png", 9.6, 6.6); page(); text(.02, .985, if (all(P$lo[P$sp1=="all"] > 50)) "Another species' copies agree with the labels" else "Do another species' copies agree with the labels?", adj=c(0,1), font=2, cex=1.35, col=INK)
text(.02, .938, "Two species at one locus, each with an A and a B copy: how often is the copy with the same label the closer one?", adj=c(0,1), cex=.86, col=SUB); text(.02, .905, "Distances between Drosera genes only, which were never used to make the labels.", adj=c(0,1), cex=.86, col=SUB)
panel(.30, .97, .135, .835, c(40, 100), c(.3, max(o$y) + .7)); gx(seq(40, 100, 10)); segments(50, .3, 50, max(o$y) + .7, lty=2, col=INK); text(50, max(o$y) + .75, "chance", pos=3, offset=.15, cex=.8, col=SUB)
for (i in seq_len(nrow(o))) { q <- P %>% filter(sp1==o$sp1[i], sp2==o$sp2[i]); all_ <- o$set[i] == 0
  mtext(if (all_) "all pairs" else paste(o$sp1[i], "\u2013", o$sp2[i]), 2, at=o$y[i], las=1, line=4.6, cex=.85, font=if (all_) 2 else 3, col=INK, adj=1); mtext(paste(fmt(q$tests[q$copy=="A"]), "/", fmt(q$tests[q$copy=="B"])), 2, at=o$y[i], las=1, line=.4, cex=.68, col=SUB, adj=1)
  for (l in c("A","B")) { z <- q[q$copy==l, ]; if (!nrow(z)) next; y <- o$y[i] + if (l=="A") .16 else -.16; points(z$shuffled, y, pch=4, cex=.75, lwd=1.4, col=GR); segments(z$lo, y, z$hi, y, lwd=if (all_) 3.2 else 2, col=CL[l], lend=1); points(z$pct, y, pch=if (l=="A") 19 else 15, cex=if (all_) 1.7 else 1.3, col=CL[l]) } }
ax(1, seq(40, 100, 10), paste0(seq(40, 100, 10), "%"), -.6); mtext("comparisons in which the copy with the same label is closer (bars: 95% interval)", 1, line=1.5, cex=.85, col=INK); mtext("A / B comparisons", 2, at=max(o$y) + .85, las=1, line=.4, cex=.68, col=SUB, adj=1)
page(); points(c(.38,.52,.66), rep(.022, 3), pch=c(19,15,4), cex=c(1.4,1.3,.9), lwd=1.5, col=c(CA, CB, GR)); text(c(.395,.535,.675), .022, c("A copies","B copies","labels shuffled"), adj=0, cex=.86, col=INK)
note(); invisible(dev.off()); pr(P %>% filter(sp1=="all") %>% transmute(copy, tests, same_label_closer_pct=round(pct, 1), shuffled=round(shuffled, 1)))

# --------------------------------------------------------------------------- S3
cat("figure S3: why does B score better than A?\n"); C4 <- c("binata","paradoxa","scorpioides","capensis"); Y <- X %>% filter(sp1 %in% C4, sp2 %in% C4); NEAR <- .85      # between the split of the species (0.55) and that of A and A' (1.1)
kd <- KS %>% filter(!is.na(dS), dS >= 0, dS < 5, codons >= 100); dd <- c(setNames(kd$dS, paste(kd$anchor, kd$seq1, kd$seq2)), setNames(kd$dS, paste(kd$anchor, kd$seq2, kd$seq1)))
far <- Y %>% group_by(copy) %>% summarise(n=n(), far=100*mean(same > NEAR), hump=median(same[same <= NEAR])); fa <- far[far$copy=="A", ]; fb <- far[far$copy=="B", ]
LA <- LOC %>% inner_join(PB %>% filter(label=="A") %>% select(genome, gene), by=c("genome","gene")) %>% select(locus, genome, tip)                                    # where the first A copy is a far one: is there a second, and is that the near one?
W2 <- Y %>% filter(copy=="A", same > NEAR) %>% transmute(locus, g1=paste0("Drosera_", sp1), g2=paste0("Drosera_", sp2)) %>% inner_join(LA %>% distinct(locus, genome, .keep_all=TRUE) %>% rename(g1=genome, a=tip), by=c("locus","g1")) %>%
  inner_join(LA %>% rename(g2=genome), by=c("locus","g2"), relationship="many-to-many") %>% group_by(locus, g1, g2) %>% mutate(d=unname(dd[paste(locus, a, tip)]), tw=unname(dd[paste(locus, tip[1], tip)]), first=row_number() == 1) %>% filter(!is.na(d), first | (!is.na(tw) & tw > .4)) %>% summarise(k=n(), near=min(d)) %>% ungroup() %>% filter(k > 1)     # .4: not a recent twin of the first
two <- fa$far - fb$far > 10; hb <- seq(0, 2.4, .1); hc <- function(v) 100*hist(pmin(v, 2.39), hb, plot=FALSE)$counts/length(v); ym <- max(hc(Y$same[Y$copy=="A"]), hc(Y$same[Y$copy=="B"]))*1.12
open_png("S3_why_B_scores_better.png", 10.6, 5.1); page(); text(.012, .982, if (two) "B has one partner in another species, A has two" else "Distances between copies with the same label", adj=c(0,1), font=2, cex=1.35, col=INK)
text(.012, .924, "The A and the B comparisons of figure 3, four core species: how far apart are two copies with the same label?  Grey line: an A against a B copy.", adj=c(0,1), cex=.82, col=SUB)
for (j in 1:2) { l <- c("A","B")[j]; f <- far[far$copy==l, ]; v <- Y$same[Y$copy==l]; x0 <- .075 + (j-1)*.475; panel(x0, x0 + .435, .135, .775, c(0, 2.4), c(0, ym))
  head_(sprintf("%s copy against %s copy (%s)", l, l, fmt(f$n)), sprintf("beyond the dotted line: %.0f%%%s", f$far, if (l=="A" && two) ", an A set against the other A (A')" else "")); gx(seq(0, 2.4, .4)); gy(pretty(c(0, ym), 5))
  rect(head(hb, -1), 0, tail(hb, -1), hc(v), col=CL[l], border="white", lwd=.8); o <- hc(Y$other[Y$copy==l]); lines(rep(hb, each=2), c(0, rep(o, each=2), 0), col=GR, lwd=2.2); segments(NEAR, 0, NEAR, ym, lty=3, col=INK, lwd=1.4)
  ax(1, seq(0, 2.4, .4), c(seq(0, 2, .4), "2.4+")); if (j == 1) { ax(2, pretty(c(0, ym), 5), paste0(pretty(c(0, ym), 5), "%")); mtext("comparisons", 2, line=2.7, cex=.9, col=INK) }; mtext("distance between the two copies (dS)", 1, line=1.35, cex=.85, col=INK) }
note(); invisible(dev.off())
cat(sprintf("  far apart (dS over %.2f): A against A %.0f%%, B against B %.0f%%  |  the near ones sit at dS %.2f (A) and %.2f (B)\n", NEAR, fa$far, fb$far, fa$hump, fb$hump))
cat(sprintf("  A against a far A, and the other species has a second A copy: at %.0f%% of %d the second one is the near one\n", 100*mean(W2$near <= NEAR), nrow(W2)))

# ---------------------------------------------------------------------------- 4
cat("figure 4: loci with three copies\n"); T3 <- rd("DR21c_2_shuffle.csv") %>% filter(k==3) %>% mutate(panel=as.character(panel), comp=as.character(comp)); OS <- c("regia","binata","paradoxa","scorpioides","capensis"); LV <- c("AAA","AAB","ABB","BBB"); big <- T3 %>% filter(comp=="AAB", panel %in% OS[1:4])
# capensis doubled once more, recently. Copies closer to each other than the dip between the recent and the old hump of dS inside its genome count as one
L6 <- LOC %>% filter(genome=="Drosera_capensis") %>% distinct(locus, tip, .keep_all=TRUE) %>% select(locus, tip, gene) %>% inner_join(PB %>% filter(genome=="Drosera_capensis") %>% transmute(gene, label, u=paste(region, chr, label)), by="gene") %>% group_by(locus) %>% mutate(i=row_number(), n=n()) %>% ungroup()
P6 <- L6 %>% inner_join(L6, by="locus", suffix=c("","2"), relationship="many-to-many") %>% filter(i < i2) %>% mutate(d=unname(dd[paste(locus, tip, tip2)])); lg <- log10(P6$d[!is.na(P6$d) & P6$d > .01]); de <- density(lg, adjust=.8)
hump <- function(lo, hi) { w <- which(de$x >= log10(lo) & de$x <= log10(hi)); w[which.max(de$y[w])] }; w <- hump(.03, .25):hump(.5, 2); DIP <- round(10^de$x[w[which.min(de$y[w])]], 2)
sets <- function(tw) { e <- split(P6[c("i","i2","d")], P6$locus); z <- L6 %>% filter(n >= 3); bind_rows(lapply(split(z, z$locus), function(q) { k <- e[[q$locus[1]]]; if (anyNA(k$d)) return(data.frame(locus=q$locus[1], set=0L, label=NA_character_, u=NA_character_, clash=FALSE))
  cl <- seq_len(nrow(q)); for (r in which(k$d < tw)) cl[cl == cl[k$i2[r]]] <- cl[k$i[r]]; data.frame(locus=q$locus, set=cl, label=q$label, u=q$u) %>% group_by(locus, set) %>% summarise(clash=n_distinct(label) > 1, label=label[1], u=u[1]) %>% ungroup() })) %>% group_by(locus) %>% mutate(k=n(), clash=any(clash)) %>% ungroup() }
UL <- PB %>% filter(genome=="Drosera_capensis") %>% distinct(region, chr, label) %>% mutate(u=paste(region, chr, label)); comp3 <- function(lab, M) rev(tabulate(rowSums(matrix(lab[M] == "A", ncol=ncol(M))) + 1, ncol(M) + 1))     # AAA first
read3 <- function(tw) { q <- sets(tw); g <- q %>% filter(set > 0, k == 3, !clash); M <- matrix(match(g$u, UL$u), ncol=3, byrow=TRUE); obs <- comp3(UL$label, M); set.seed(4); PM <- t(replicate(2000, comp3(sample(UL$label), M)))
  data.frame(panel="capensis", k=3, loci=nrow(M), comp=LV, observed=obs, lo=apply(PM, 2, quantile, .025), hi=apply(PM, 2, quantile, .975), p_hi=(colSums(sweep(PM, 2, obs, ">=")) + 1)/2001, clash=n_distinct(q$locus[q$clash & q$k == 3]), dS_below=tw) }
CP <- read3(DIP); six <- L6 %>% filter(n == 6) %>% count(locus, label) %>% pivot_wider(names_from=label, values_from=n, values_fill=0L); for (l in c("A","B")) if (is.null(six[[l]])) six[[l]] <- 0L; n6 <- sum(six$A == 4 & six$B == 2)
alt <- read3(.25); write_csv(bind_rows(CP, alt), "DR/out/DR28_capensis.csv"); T3 <- bind_rows(T3 %>% filter(panel != "capensis"), CP); ca <- CP[CP$comp=="AAB", ]; ok4 <- nrow(big) == 4 && all(big$p_hi < .05) && all(big$observed/big$loci > .5); ok5 <- ca$p_hi < .05 && ca$observed/ca$loci > .5
open_png("4_three_copies.png", 13.4, 5.2); page()
text(.01, .982, if (ok4 && ok5) "Where Drosera kept three copies, they read AAB" else if (ok4) "Where a hexaploid Drosera kept three copies, they read AAB" else "What do loci with three copies read?", adj=c(0,1), font=2, cex=1.35, col=INK)
text(.01, .925, "Bars: share of the loci with three labelled copies.  Grey bracket: 95% of 2,000 rounds in which the labels were shuffled among the segments of the species.", adj=c(0,1), cex=.9, col=SUB)
W <- .182; for (j in 1:5) { d <- T3 %>% filter(panel==OS[j]) %>% slice(match(LV, comp)); x0 <- .058 + (j-1)*(W + .0065); if (!nrow(d)) next
  panel(x0, x0 + W - .012, .155, .745, c(.4, 4.6), c(0, 111)); gy(seq(0, 100, 25)); y <- 100*d$observed/d$loci; rect(1:4-.31, 0, 1:4+.09, y, col=ifelse(LV=="AAB", INK, "#8A8882"), border=NA); segments(1:4+.27, 100*d$lo/d$loci, 1:4+.27, 100*d$hi/d$loci, lwd=2, col=GR)
  for (e in c("lo","hi")) segments(1:4+.19, 100*d[[e]]/d$loci, 1:4+.35, 100*d[[e]]/d$loci, lwd=2, col=GR); text(1:4-.11, y, ifelse(y > 0 & y < 1, "<1", sprintf("%.0f", y)), pos=3, offset=.3, cex=.82, col=INK, font=ifelse(LV=="AAB", 2, 1))
  for (i in 1:4) for (q in 1:3) { ch <- substr(LV[i], q, q); text(i - .11 + (q-2)*.17, -7, ch, font=2, cex=.95, col=CL[ch]) }
  mtext(paste0("D. ", OS[j], if (j == 5) "*"), 3, line=1.0, font=4, cex=.88, col=INK); pv <- d$p_hi[LV=="AAB"]; mtext(sprintf("%s loci, AAB: p %s", fmt(d$loci[1]), if (pv < .001) "< 0.001" else sprintf("= %.2g", pv)), 3, line=.1, cex=.74, col=SUB)
  if (j == 1) { ax(2, seq(0, 100, 25), paste0(seq(0, 100, 25), "%"), -.75); mtext("share of loci", 2, line=2.5, cex=.85, col=INK) } }
page(); text(.525, .058, "labels of the three copies at one locus", cex=.9, col=INK); text(.99, .018, sprintf("* doubled again: each recent pair of copies (dS below %.2f) counts once.%s", DIP, if (nrow(six)) sprintf("  All six copies kept: AAAABB at %d of %d loci", n6, nrow(six)) else ""), adj=1, cex=.8, col=SUB); note(); invisible(dev.off())
cat(" ", paste(sprintf("%s: AAB %.1f%% of %d", big$panel, 100*big$observed/big$loci, big$loci), collapse=" | "), "\n")
say <- function(z) sprintf("%d loci with three sets, %s; %d more where a pair disagrees", z$loci[1], paste(sprintf("%s %.0f%%", z$comp, 100*z$observed/z$loci), collapse=" "), z$clash[1])
cat(sprintf("  capensis, recent pairs counted once\n    pair = dS under %.2f, the dip between its two humps: %s\n    pair = dS under 0.25, the limit used so far:       %s\n", DIP, say(CP), say(alt)))
if (nrow(six)) cat(sprintf("    all six copies kept: %d loci, AAAABB %d; others: %s\n", nrow(six), n6, { z <- six %>% filter(!(A == 4 & B == 2)) %>% count(A, B) %>% arrange(desc(n)); if (nrow(z)) paste(sprintf("%dA+%dB %d", z$A, z$B, z$n), collapse=", ") else "none" }))

# ---------------------------------------------------------------------------- 5
cat("figure 5: the edges of the blocks\n"); M <- G %>% arrange(genome, chr, mb); M$b <- NA_integer_; mc <- paste(M$genome, M$chr); for (c_ in unique(mc)) { j <- which(bk == c_); if (length(j)) { j <- j[order(BLK$lo[j])]; w <- mc == c_; M$b[w] <- j[findInterval(M$mb[w], BLK$lo[j])] } }
M <- M %>% filter(!is.na(b), region == BLK$region[b]); D <- split(M$delta, M$b); o <- order(BLK$genome, BLK$chr, BLK$lo); l <- head(o, -1); r_ <- tail(o, -1); k <- bk[l] == bk[r_] & BLK$label[l] != BLK$label[r_]; E <- data.frame(l=l[k], r=r_[k]) %>% mutate(kind=ifelse(BLK$region[l] == BLK$region[r], "cut", "synteny"))
RE <- 40; prof <- bind_rows(lapply(seq_len(nrow(E)), function(i) { l <- rev(D[[as.character(E$l[i])]]); r <- D[[as.character(E$r[i])]]; if (BLK$label[E$l[i]] == "A") { A <- head(l, RE); B <- head(r, RE) } else { A <- head(r, RE); B <- head(l, RE) }     # both counted from the border outwards
  data.frame(e=i, kind=E$kind[i], side=rep(c("A","B"), c(length(A), length(B))), at=c(-seq_along(A), seq_along(B)), d=c(A, B)) }))
line_ <- function(q) q %>% group_by(at) %>% summarise(m=mean(d), se=sd(d)/sqrt(n()), n=n()) %>% filter(n >= 5) %>% mutate(lo=m - 1.96*se, hi=m + 1.96*se); PR <- line_(prof); PK <- lapply(split(prof, prof$kind), line_); nk <- c(synteny=sum(E$kind=="synteny"), cut=sum(E$kind=="cut"))
edges <- function(q, yl, left=TRUE) { gx(seq(-40, 40, 20)); gy(pretty(yl)); segments(-RE-1, 0, RE+1, 0, col=GR); for (l in c("A","B")) { z <- q %>% filter(if (l == "A") at < 0 else at > 0); if (nrow(z) < 2) next; polygon(c(z$at, rev(z$at)), c(z$lo, rev(z$hi)), col=adjustcolor(CL[l], .22), border=NA); lines(z$at, z$m, lwd=2.4, col=CL[l]) }
  segments(0, yl[1], 0, yl[2], lty=2, col=INK); text(-RE, yl[2]*.86, "A block", adj=0, font=2, cex=1, col=CA); text(RE, yl[1]*.86, "B block", adj=1, font=2, cex=1, col=CB); ax(1, seq(-40, 40, 20), c("40","20","border","20","40"), -.6); if (left) { ax(2, pretty(yl)); mtext("mean \u0394", 2, line=2.4, cex=.9, col=INK) }; mtext("measured genes away from the border", 1, line=1.35, cex=.85, col=INK) }
near <- PR %>% filter(abs(at) <= 3); yl <- c(-1, 1)*max(abs(c(PR$lo, PR$hi)))*1.12
open_png("5_edges.png", 8.6, 5.4); page(); text(.016, .982, if (all(near$hi[near$at < 0] < 0) && all(near$lo[near$at > 0] > 0)) "\u0394 flips where the label changes" else "\u0394 at the borders between A and B blocks", adj=c(0,1), font=2, cex=1.35, col=INK)
text(.016, .926, sprintf("%d borders between an A and a B block, laid on top of each other, A always on the left.  Line: mean \u0394; shading: 95%% interval.", nrow(E)), adj=c(0,1), cex=.8, col=SUB)
panel(.095, .985, .185, .845, c(-RE-1, RE+1), yl); edges(PR, yl); page(); text(.985, .018, sprintf("%d borders are known from synteny, %d are cuts placed where \u0394 changes most (apart in figure S5)", nk[["synteny"]], nk[["cut"]]), adj=1, cex=.76, col=SUB); note(); invisible(dev.off())
sdk <- prof %>% group_by(kind, side) %>% mutate(d=d - mean(d)) %>% group_by(kind) %>% summarise(s=sd(d)); sdk <- setNames(sdk$s, sdk$kind); yl <- c(-1, 1)*max(abs(unlist(lapply(PK, function(q) c(q$lo, q$hi)))))*1.08
hd <- list(synteny=c("Borders known from synteny", "the ancestral chromosome changes here; \u0394 had no say in where the border is"), cut=c("Borders found by a cut in \u0394", "the ancestral chromosome continues; the border is where \u0394 changes most"))
open_png("S5_edges_by_kind.png", 11.4, 5.3); page(); text(.012, .982, "The same borders, by how they were found", adj=c(0,1), font=2, cex=1.35, col=INK)
text(.012, .926, sprintf(if (max(sdk)/min(sdk) < 1.15 && nk[["cut"]] < nk[["synteny"]]) "Single genes scatter alike in both panels (SD %.2f and %.2f). The band on the right is wider because it rests on fewer borders." else "Scatter of single genes: SD %.2f on the left, %.2f on the right.", sdk[["synteny"]], sdk[["cut"]]), adj=c(0,1), cex=.8, col=SUB)
for (j in 1:2) { kd_ <- c("synteny","cut")[j]; if (!nk[[kd_]]) next; x0 <- .075 + (j-1)*.475; panel(x0, x0 + .435, .135, .775, c(-RE-1, RE+1), yl); head_(sprintf("%s (%d)", hd[[kd_]][1], nk[[kd_]]), hd[[kd_]][2]); edges(PK[[kd_]], yl, j == 1) }
note(); invisible(dev.off()); nr <- prof %>% filter(abs(at) <= 3) %>% group_by(kind, side) %>% summarise(m=mean(d)) %>% ungroup(); cat("  mean Delta of the 3 genes next to the border:", paste(sprintf("%s %s %+.2f", nr$kind, nr$side, nr$m), collapse=" | "), "\n")
cat(sprintf("  scatter of single genes around their side's mean: SD %.2f at %d borders from synteny, %.2f at %d cuts\n", sdk[["synteny"]], nk[["synteny"]], sdk[["cut"]], nk[["cut"]]))
