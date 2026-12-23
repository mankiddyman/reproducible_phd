#!/usr/bin/env Rscript
# ============================================================================
# DR28 -- the five figures of the phasing, drawn from the current labels
#
#   1_how_a_gene_gets_its_label  one chromosome, step by step; and how much
#                                hangs on the two size limits
#   2_genes_and_segments         Delta of every measured gene, every segment
#   3_other_species_agree        the independent check, by species pair
#   4_three_copies               what loci with three copies read
#   5_edges                      Delta on either side of a block border
#
#   Rscript DR/DR28_figures.R [species chromosome]     (for figure 1)
#   Without arguments: D. paradoxa chr4_hap1 if it has a cut, else the paradoxa
#   chromosome with a cut and the most blocks.
#
# Green and orange are A and B, nothing else. A title that states a result is
# used only if the numbers say so.
#
# IN   DR/out/DR02_gene_delta.csv, DR02_segments.csv, DR02_blocks.csv,
#      DR02_propagated_blocks.csv, pairwise_ks.csv, DR21c_2_shuffle.csv (from
#      DR21_copynumber.R, then DR21c_three_copy.R), DR/locus_meta.tsv,
#      ../genespace/results/combBed.txt, DR/phasing_functions.R
# OUT  DR/fig/paper/*.png, DR/out/DR28_cross_species.csv
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
options(dplyr.summarise.inform=FALSE); setwd(Sys.getenv("SUBG_BASE", getwd())); source("DR/phasing_functions.R")
arg <- commandArgs(TRUE); NOTE <- Sys.getenv("FIG_NOTE")                      # FIG_NOTE: printed on the figures when they are not real data
CA <- "#1D9E75"; CB <- "#D85A30"; GR <- "#A9A7A0"; INK <- "#262624"; SUB <- "#66645F"; GRID <- "#E9E8E4"; VIO <- "#5B4DB2"
CL <- c(A=CA, B=CB, ambiguous=GR, unresolved=GR)
UNIT <- setNames(c("#8C5A4A","#D9A5C9","#E8C55A","#B9B6AE","#8CC4E8","#5C86D6","#8E63C7","#C6487E"), paste0("chr", c(2,3,4,5,6,7,9,10), "_dom"))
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
tk <- G %>% group_by(genome, region, chr) %>% summarise(n=n(), cuts=n_distinct(segment)-1L, labs=n_distinct(label[label %in% c("A","B")])) %>% ungroup()
cand <- tk %>% group_by(genome, chr) %>% summarise(tracks=n(), cut=any(cuts > 0 & labs > 1)) %>% left_join(BLK %>% count(genome, chr, name="blocks"), by=c("genome","chr"))
if (length(arg) >= 2) { SP <- arg[1]; CHR <- arg[2] } else {
  z <- cand %>% filter(genome=="Drosera_paradoxa", cut) %>% arrange(chr != "chr4_hap1", desc(blocks)); if (!nrow(z)) z <- cand %>% filter(cut) %>% arrange(desc(blocks)); if (!nrow(z)) z <- cand %>% arrange(desc(blocks))
  SP <- z$genome[1]; CHR <- z$chr[1] }
cat(sprintf("  example: %s %s\n", SP, CHR))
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
panel(L0, L1, .876, .905, c(0, END), 0:1); head_("1  Ancestral chromosomes along this one", "from synteny; the number is the Nepenthes chromosome, and one of them can sit in several places"); strip(UNIT[b$region], sub("chr(.*)_dom", "\\1", b$region), on_(UNIT[b$region]))
Y0 <- .386; Y1 <- .830; rh <- (Y1-Y0)/length(rows)
for (i in seq_along(rows)) { r <- rows[i]; y1 <- Y1 - (i-1)*rh; panel(L0, L1, y1 - rh*.93, y1, c(0, END), c(-1.42, 1.08))
  if (i == 1) head_("2  Tracks: one row per ancestral chromosome, read from left to right as one series", "dot = \u0394 of one gene, coloured by the label of its segment  |  bar = segment median  |  dashed = cut  |  coloured line = where this ancestral chromosome sits")
  gx(xt); gy(c(-1, 1)); rect(0, -.05, END, .05, col="#DEDCD6", border=NA); z <- g %>% filter(region==r); q <- s %>% filter(region==r) %>% arrange(mb_lo); k <- b %>% filter(region==r)
  if (nrow(q) > 1) { cx <- (head(q$mb_hi, -1) + tail(q$mb_lo, -1))/2; segments(cx, -1.3, cx, 1.05, lty=2, col=INK, lwd=1.3) }
  points(z$mb, z$delta, pch=19, cex=.42, col=adjustcolor(CL[z$label], .62)); segments(q$mb_lo, q$med_delta, q$mb_hi, q$med_delta, lwd=4.2, lend=1, col=CL[q$label]); if (nrow(k)) rect(k$lo, -1.38, k$hi, -1.2, col=UNIT[r], border=NA)
  ax(2, c(-1, 0, 1)); mtext(r, 2, line=2.1, las=1, cex=.82, col=INK, adj=1, at=0) }
page(); text(.008, (Y0+Y1)/2, "\u0394", cex=1.15, col=INK)
panel(L0, L1, .318, .354, c(0, END), 0:1); head_("3  Blocks: every gene in a block takes its label"); strip(CL[b$label], b$label, "white"); ax(1, xt); mtext("position on the chromosome (Mb)", 1, line=1.25, cex=.85, col=INK)
t4 <- tk %>% filter(genome==SP, chr==CHR) %>% arrange(desc(cuts > 0 & labs > 1), desc(n)) %>% slice(1); z <- g %>% filter(region==t4$region) %>% arrange(mb); v <- z$delta; n <- length(v); sc <- cut_scores(v); k <- MINSEG:(n-MINSEG); px <- (z$mb[k] + z$mb[k+1])/2
set.seed(1); nul <- replicate(NPERM, max(cut_scores(sample(v)))); q95 <- quantile(nul, .95); i <- which.max(sc); beat <- 100*mean(nul < sc[i]); yl <- c(0, max(sc, q95)*1.22); xl <- range(px) + c(-.03, .03)*diff(range(px))
panel(L0, L1, .083, .219, xl, yl); head_(sprintf("4  How a cut is chosen, on the %s track (%d genes)", t4$region, n), c("height = how different the two sides are if the track is cut here: the difference between their mean \u0394, weighted by how many genes they hold (at least 5 on each side).", "The best cut stays only if it beats 95% of the best cuts in shuffled orders."))
gx(pretty(xl)); gy(pretty(yl, 4)); lines(px, sc, col=VIO, lwd=2); segments(xl[1], q95, xl[2], q95, lty=2, col=SUB); text(xl[2], q95, "95% of the shuffled orders stay below this line", adj=c(1.01, -.5), cex=.8, col=SUB)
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
j <- P5$k %in% c(1,2,3,5,10,15,25,50,100); text(P5$k[j], P5$pct[j], sprintf("%.0f", P5$pct[j]), pos=ifelse(P5$pct[j] > 97, 1, 3), offset=.65, cex=.76, col=INK); j <- P5$k %in% c(1,3,5,10,25,50,100); text(P5$k[j], par("usr")[3], P5$blocks[j], pos=3, offset=.2, cex=.68, col=SUB); text(lx[1], par("usr")[3], "blocks long enough for this k:", adj=c(-.02, -2.3), cex=.68, col=SUB)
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
  mtext(nice(sp), 3, line=1.0, font=4, cex=.88, col=INK); mtext(sprintf("%s genes", fmt(nrow(d))), 3, line=.1, cex=.74, col=SUB); ax(1, c(-1,-.5,0,.5,1), c("-1","-0.5","0","0.5","1"), -.85); ax(2, pretty(c(0, ym), 4), line=-.75); if (j == 1) mtext("genes", 2, line=2.2, cex=.85, col=INK)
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

# ---------------------------------------------------------------------------- 4
cat("figure 4: loci with three copies\n"); T3 <- rd("DR21c_2_shuffle.csv") %>% filter(k==3); OS <- c("regia","binata","paradoxa","scorpioides","capensis"); LV <- c("AAA","AAB","ABB","BBB"); big <- T3 %>% filter(comp=="AAB", panel %in% OS[1:4])
open_png("4_three_copies.png", 13.4, 5.2); page()
text(.01, .982, if (nrow(big) == 4 && all(big$p_hi < .05) && all(big$observed/big$loci > .5)) "Where a hexaploid Drosera kept three copies, they read AAB" else "What do loci with three copies read?", adj=c(0,1), font=2, cex=1.35, col=INK)
text(.01, .925, "Bars: share of the loci with three labelled copies.  Grey bracket: 95% of 2,000 rounds in which the labels were shuffled among the segments of the species.", adj=c(0,1), cex=.9, col=SUB)
W <- .182; for (j in 1:5) { d <- T3 %>% filter(panel==OS[j]) %>% slice(match(LV, comp)); x0 <- .058 + (j-1)*(W + .0065); if (!nrow(d)) next
  panel(x0, x0 + W - .012, .155, .735, c(.4, 4.6), c(0, 104)); gy(seq(0, 100, 25)); y <- 100*d$observed/d$loci; rect(1:4-.31, 0, 1:4+.09, y, col=ifelse(LV=="AAB", INK, "#8A8882"), border=NA); segments(1:4+.27, 100*d$lo/d$loci, 1:4+.27, 100*d$hi/d$loci, lwd=2, col=GR)
  for (e in c("lo","hi")) segments(1:4+.19, 100*d[[e]]/d$loci, 1:4+.35, 100*d[[e]]/d$loci, lwd=2, col=GR); dm <- 100*d$constitution/d$loci; text(1:4-.11, if (j == 5) pmax(y, dm + 1.5) else y, ifelse(y > 0 & y < 1, "<1", sprintf("%.0f", y)), pos=3, offset=if (j == 5) .5 else .3, cex=.82, col=INK, font=ifelse(LV=="AAB", 2, 1))
  if (j == 5) { points(1:4-.11, dm, pch=23, bg="white", col=INK, cex=1.15, lwd=1.4) }
  for (i in 1:4) for (q in 1:3) { ch <- substr(LV[i], q, q); text(i - .11 + (q-2)*.17, -7, ch, font=2, cex=.95, col=CL[ch]) }
  mtext(paste("D.", OS[j]), 3, line=1.0, font=4, cex=.88, col=INK); pv <- d$p_hi[LV=="AAB"]; mtext(sprintf("%s loci%s", fmt(d$loci[1]), if (j < 5) sprintf(", AAB: p %s", if (pv < .001) "< 0.001" else sprintf("= %.2g", pv)) else ""), 3, line=.1, cex=.74, col=SUB)
  if (j == 1) { ax(2, seq(0, 100, 25), paste0(seq(0, 100, 25), "%"), -.75); mtext("share of loci", 2, line=2.5, cex=.85, col=INK) } }
page(); text(.525, .058, "labels of the three copies at one locus", cex=.9, col=INK); text(.525, .02, "D. capensis has six copies (AAAABB); diamonds: what is left if three of them are lost at random", cex=.8, col=SUB); note(); invisible(dev.off())
cat(" ", paste(sprintf("%s: AAB %.1f%% of %d", big$panel, 100*big$observed/big$loci, big$loci), collapse=" | "), "\n")

# ---------------------------------------------------------------------------- 5
cat("figure 5: the edges of the blocks\n"); M <- G %>% arrange(genome, chr, mb); M$b <- NA_integer_; mc <- paste(M$genome, M$chr); for (c_ in unique(mc)) { j <- which(bk == c_); if (length(j)) { j <- j[order(BLK$lo[j])]; w <- mc == c_; M$b[w] <- j[findInterval(M$mb[w], BLK$lo[j])] } }
M <- M %>% filter(!is.na(b), region == BLK$region[b]); D <- split(M$delta, M$b); o <- order(BLK$genome, BLK$chr, BLK$lo); l <- head(o, -1); r_ <- tail(o, -1); k <- bk[l] == bk[r_] & BLK$label[l] != BLK$label[r_]; E <- data.frame(l=l[k], r=r_[k]) %>% mutate(kind=ifelse(BLK$region[l] == BLK$region[r], "cut", "synteny"))
RE <- 40; prof <- bind_rows(lapply(seq_len(nrow(E)), function(i) { a <- D[[as.character(E$l[i])]]; b <- D[[as.character(E$r[i])]]; s <- if (BLK$label[E$l[i]] == "A") 1 else -1; na <- min(RE, length(a)); nb <- min(RE, length(b))
  data.frame(e=i, kind=E$kind[i], at=c(-(na:1), seq_len(nb)), d=s*c(tail(a, na), head(b, nb))) })); PR <- prof %>% group_by(kind, at) %>% summarise(m=mean(d), se=sd(d)/sqrt(n()), n=n()) %>% ungroup() %>% filter(n >= 5)
open_png("5_edges.png", 11.4, 5.3); page(); text(.012, .982, "\u0394 at the borders between A and B blocks", adj=c(0,1), font=2, cex=1.35, col=INK)
text(.012, .926, "All borders where the label changes, laid on top of each other and turned so that A is on the left. Only genes of the two blocks that meet.  Line: mean \u0394; shading: 95% interval.", adj=c(0,1), cex=.76, col=SUB)
yl <- range(c(PR$m - 1.96*PR$se, PR$m + 1.96*PR$se)); yl <- c(-1, 1)*max(abs(yl))*1.08; hd <- list(synteny=c("Borders known from synteny", "the ancestral chromosome changes here; \u0394 had no say in where the border is"), cut=c("Borders found by a cut in \u0394", "the ancestral chromosome continues; the border is where \u0394 changes most"))
for (j in 1:2) { kd <- c("synteny","cut")[j]; q <- PR %>% filter(kind==kd); x0 <- .075 + (j-1)*.475; panel(x0, x0 + .435, .135, .775, c(-RE-1, RE+1), yl); head_(sprintf("%s (%d)", hd[[kd]][1], sum(E$kind==kd)), hd[[kd]][2]); gx(seq(-40, 40, 20)); gy(pretty(yl)); segments(-RE-1, 0, RE+1, 0, col=GR)
  for (sd_ in c("A","B")) { z <- q %>% filter(if (sd_ == "A") at < 0 else at > 0) %>% arrange(at); if (nrow(z) < 2) next; polygon(c(z$at, rev(z$at)), c(z$m - 1.96*z$se, rev(z$m + 1.96*z$se)), col=adjustcolor(CL[sd_], .22), border=NA); lines(z$at, z$m, lwd=2.4, col=CL[sd_]) }
  segments(0, yl[1], 0, yl[2], lty=2, col=INK); text(-RE, yl[2]*.86, "A block", adj=0, font=2, cex=1, col=CA); text(RE, yl[1]*.86, "B block", adj=1, font=2, cex=1, col=CB); ax(1, seq(-40, 40, 20), c("40","20","border","20","40"), -.6); if (j == 1) { ax(2, pretty(yl)); mtext("mean \u0394", 2, line=2.4, cex=.9, col=INK) }; mtext("measured genes away from the border", 1, line=1.35, cex=.85, col=INK) }
note(); invisible(dev.off()); nr <- prof %>% filter(abs(at) <= 3) %>% group_by(kind, side=ifelse(at < 0, "A", "B")) %>% summarise(m=mean(d)) %>% ungroup(); cat("  mean Delta of the 3 genes next to the border:", paste(sprintf("%s %s %+.2f", nr$kind, nr$side, nr$m), collapse=" | "), "\n")
