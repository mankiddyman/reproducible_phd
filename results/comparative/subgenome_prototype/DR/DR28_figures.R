#!/usr/bin/env Rscript
# ============================================================================
# DR28 -- the figures of the phasing, drawn from the current labels
#
#   1_how_a_gene_gets_its_label  one chromosome, step by step; how many genes
#                                a label needs, and how many the blocks have
#   2_genes_and_segments         Delta of every measured gene, every segment
#   3_other_species_agree        the independent check, by species pair
#   4_all_copies_kept            what loci read that lost nothing: three copies
#                                in a hexaploid, six in D. capensis
#   5_edges                      Delta on either side of a block border
#   S3_why_B_scores_better       the distances behind figure 3
#   S4_every_combination         loci by number of A and of B copies, against
#                                the most that AAB (AAAABB) allows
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
#      DR02_blocks_without_label.csv, DR02_propagated_blocks.csv,
#      pairwise_ks.csv, DR21c_2_shuffle.csv (from
#      DR21_copynumber.R, then DR21c_three_copy.R), DR/locus_meta.tsv,
#      ../genespace/results/combBed.txt, DR/phasing_functions.R
# OUT  DR/fig/paper/*.png, DR/out/DR28_cross_species.csv,
#      DR28_all_copies_kept.csv, DR28_combinations.csv
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
options(width=170, dplyr.summarise.inform=FALSE); setwd(Sys.getenv("SUBG_BASE", getwd())); source("DR/phasing_functions.R")
arg <- commandArgs(TRUE); NOTE <- Sys.getenv("FIG_NOTE")  # FIG_NOTE: printed on the figures when they are not real data
CA <- "#1D9E75"; CB <- "#D85A30"; GR <- "#A9A7A0"; INK <- "#262624"; SUB <- "#66645F"; GRID <- "#E9E8E4"; VIO <- "#5B4DB2"
CL <- c(A=CA, B=CB, ambiguous=GR, unresolved=GR)
UNIT <- setNames(colorRampPalette(c("#C4645C","#F5915C","#FFC765","#FCF8D5","#BEF3F9","#66B8FF","#6666FF","#9C63E1","#F4BDFF"))(8), paste0("chr", c(2:7, 9, 10), "_dom"))    # GENESPACE's own colours of the ancestral chromosomes (its function gs_colors)
rd <- function(f) read_csv(file.path("DR/out", f), show_col_types=FALSE)
G <- rd("DR02_gene_delta.csv") %>% rename(segment=in_segment) %>% mutate(mb=mid/1e6); SS <- rd("DR02_segments.csv"); BLK <- rd("DR02_blocks.csv"); NOL <- rd("DR02_blocks_without_label.csv"); PB <- rd("DR02_propagated_blocks.csv")
G$label <- SS$label[match(G$segment, SS$segment)]; ALL <- read_genes() %>% filter(rep) %>% select(-rep)
nice <- function(g) sub("Drosera_", "D. ", g); fmt <- function(x) format(x, big.mark=",", trim=TRUE)
dir.create("DR/fig/paper", showWarnings=FALSE, recursive=TRUE)
open_png <- function(f, w, h) { png(file.path("DR/fig/paper", f), width=w*160, height=h*160, res=160, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", col.axis=SUB, fg=INK); plot.new() }
page <- function() { par(fig=c(0,1,0,1), new=TRUE); plot(NA, xlim=0:1, ylim=0:1, axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i") }  # the whole sheet, 0 to 1
panel <- function(x0, x1, y0, y1, xlim, ylim, log="") { par(fig=c(x0, x1, y0, y1), new=TRUE); plot(NA, xlim=xlim, ylim=ylim, log=log, axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i") }
head_ <- function(t, s=NULL, up=0) { mtext(t, 3, line=(if (is.null(s)) .5 else 1.75 + (length(s)-1)*1.05) + up, adj=0, cex=.98, font=2, col=INK, xpd=NA)
  for (i in seq_along(s)) mtext(s[i], 3, line=.55 + (length(s)-i)*1.05 + up, adj=0, cex=.8, col=SUB, xpd=NA) }
gx <- function(at) abline(v=at, col=GRID, xpd=FALSE); gy <- function(at) abline(h=at, col=GRID, xpd=FALSE)
ax <- function(side, at, lab=at, line=-.6) { u <- par("usr")[if (side == 1) 1:2 else 3:4]; if (side == 1 && par("xlog")) u <- 10^u; e <- 1e-6*diff(u); k <- at >= u[1]-e & at <= u[2]+e; axis(side, at=at[k], labels=lab[k], tick=FALSE, line=line, las=1, cex.axis=.8) }
on_ <- function(fill) { v <- col2rgb(fill); ifelse(colSums(v*c(.299,.587,.114)) > 150, INK, "white") }  # dark or white text on a coloured field
note <- function() if (nzchar(NOTE)) { page(); text(.995, .992, NOTE, adj=c(1,1), col="#B3261E", font=2, cex=.95) }

# ---------------------------------------------------------------------------- 1
cat("figure 1: how a gene gets its label\n")
cuts <- BLK %>% arrange(genome, chr, lo) %>% group_by(genome, chr) %>% mutate(l2=lead(label), r2=lead(region), n2=lead(nvote), touch=hi == lead(lo), blocks=n(), kinds=n_distinct(region)) %>% ungroup() %>% filter(region == r2, label != l2, touch) %>% mutate(weaker=pmin(nvote, n2))
clear <- cuts %>% filter(weaker >= 20, kinds >= 3) %>% arrange(genome != "Drosera_paradoxa", desc(blocks)); if (!nrow(clear)) clear <- cuts %>% arrange(genome != "Drosera_paradoxa", desc(weaker))
if (length(arg) >= 2) { SP <- arg[1]; CHR <- arg[2] } else if (nrow(clear)) { SP <- clear$genome[1]; CHR <- clear$chr[1] } else { z <- BLK %>% count(genome, chr) %>% arrange(genome != "Drosera_paradoxa", desc(n)); SP <- z$genome[1]; CHR <- z$chr[1] }
cat(sprintf("  example: %s %s\n", SP, CHR)); z <- clear %>% filter(paste(genome, chr) != paste(SP, CHR)) %>% distinct(genome, chr) %>% head(6); if (nrow(z)) cat("  others with a clear cut:", paste(z$genome, z$chr, collapse=" | "), "\n")
g <- G %>% filter(genome==SP, chr==CHR) %>% arrange(mid) %>% mutate(st=sub("\\|[^|]*$", "", segment)) %>% group_by(st) %>% mutate(n_st=n()) %>% ungroup(); b <- bind_rows(BLK, NOL %>% mutate(across(any_of(c("genome","chr","region","label")), as.character))) %>% filter(genome==SP, chr==CHR) %>% arrange(lo); s <- SS %>% filter(genome==SP, chr==CHR); a <- ALL %>% filter(genome==SP, chr==CHR); END <- max(a$mb)*1.002
b$hi <- pmin(b$hi, END); rows <- g %>% filter(n_st >= MINRUN) %>% group_by(region) %>% summarise(first=min(mb)) %>% arrange(first) %>% pull(region); xt <- pretty(c(0, END), 6); xt <- xt[xt < END]; anc <- function(r) sub("chr(.*)_dom", "\\1", r)
# The search for cuts in one stretch, repeated with the same shuffles that made the labels. One entry per piece looked at; rel = score of a cut
# at each point, as a multiple of the line it has to pass, so that a piece is cut exactly where its curve rises above 1
trace <- function(v, off=0L, depth=0L) { n <- length(v); if (depth > 3 || n < 2*MINSEG) return(NULL); v <- sign(v); sc <- cut_scores(v); i <- which.max(sc); k <- i + MINSEG - 1L
  nul <- vapply(seq_len(NPERM), function(j) max(cut_scores(sample(v))), 0); hit <- mean(nul >= sc[i] - 1e-9) <= .05; left <- if (hit) trace(v[1:k], off, depth+1L); right <- if (hit) trace(v[(k+1):n], off + k, depth+1L)
  c(list(list(at=off + MINSEG:(n-MINSEG), rel=sc/sort(nul, decreasing=TRUE)[ceiling(.05*NPERM)], depth=depth, hit=hit, cut=off + k, beat=100*mean(nul < sc[i]))), left, right) }
TR <- lapply(rows, function(r) { z <- g %>% filter(region==r); unlist(lapply(split(seq_len(nrow(z)), factor(z$st, unique(z$st))), function(i) { set.seed(seed_of(z$st[i[1]])); trace(z$delta[i], i[1] - 1L) }), recursive=FALSE, use.names=FALSE) }); ncut <- sum(vapply(TR, function(t) sum(vapply(t, function(p) p$hit, NA)), 0L)); again <- any(vapply(TR, function(t) any(vapply(t, function(p) p$hit && p$depth > 0, NA)), NA))
nr <- length(rows); rh <- min(2.15, max(1.35, 8.6/nr)); if (nr*rh < 4.3) rh <- 4.3/nr  # everything below in inches from the top
T1 <- 1.28; T2 <- 2.66; T3 <- T2 + nr*rh + .38; BOT <- T3 + .46; W1 <- 14.2; H1 <- BOT + 1.06; yy <- function(i) 1 - i/H1; L0 <- .078; L1 <- .690; R0 <- .752; R1 <- .994
open_png("1_how_a_gene_gets_its_label.png", W1, H1); page()
text(.008, yy(.10), sprintf("How a Drosera gene gets its A/B label: %s %s", nice(SP), CHR), adj=c(0,1), font=2, cex=1.45, col=INK)
text(.008, yy(.44), sprintf("%s genes, %s of them measured (a \u0394 of their own)  |  %d stretches, %d cut%s, %d blocks", fmt(nrow(a)), fmt(nrow(g)), n_distinct(g$st[g$n_st >= MINRUN]), ncut, if (ncut == 1) "" else "s", nrow(b)), adj=c(0,1), cex=.95, col=SUB)
ft <- c("\u0394 of a gene: in a small tree of the gene and Dionaea's two copies, the point where its branch leaves the path between them (-1 = at the A copy, 0 = half-way, +1 = at the B copy).",
        paste0("Stretch: neighbouring measured genes of one ancestral chromosome.  Cut: where the share of genes above zero changes most, if it beats the best points of 95% of 999 shuffled orders (", MINSEG, " genes or more per side); each piece is searched again", if (again) " (thin curves)" else "", "."),
        sprintf("Label: median of the piece's own genes below -0.05 = A, above +0.05 = B; in between, or with fewer than %d genes, no label.  Block: pieces side by side with the same ancestral chromosome and label.", MINSEG))
for (i in 1:3) text(.008, yy(BOT + .52 + (i-1)*.165), ft[i], adj=c(0,1), cex=.74, col=SUB)
strip <- function(fill, lab, col, b=get("b", globalenv())) if (nrow(b)) { rect(b$lo, 0, b$hi, 1, col=fill, border="white", lwd=1.2); k <- b$hi-b$lo > END*.014; text(((b$lo+b$hi)/2)[k], .5, lab[k], col=rep_len(col, length(k))[k], font=2, cex=.92) }
panel(L0, L1, yy(T1 + .40), yy(T1), c(0, END), 0:1); head_("1  Ancestral chromosomes along this one", "from synteny; the number is the Nepenthes chromosome. Colours as in the GENESPACE plot"); ba <- b %>% mutate(run=cumsum(region != lag(region, default=""))) %>% group_by(run) %>% summarise(region=region[1], lo=min(lo), hi=max(hi)); strip(UNIT[ba$region], anc(ba$region), on_(UNIT[ba$region]), ba)
for (i in seq_along(rows)) { r <- rows[i]; y1 <- T2 + (i-1)*rh; z <- g %>% filter(region==r); q <- s %>% filter(region==r) %>% arrange(mb_lo); k <- b %>% filter(region==r); mid_ <- (head(z$mb, -1) + tail(z$mb, -1))/2; nst <- n_distinct(z$st)
  tr <- TR[[i]]; hit <- Filter(function(p) p$hit, tr); if (length(hit) != nrow(q) - nst) cat(sprintf("  note: %s: %d cuts found again, %d in the labels\n", r, length(hit), nrow(q) - nst))
  panel(L0, L1, yy(y1 + .60*rh), yy(y1), c(0, END), c(-1.42, 1.08))  # the genes
  if (i == 1) head_("2  One row per ancestral chromosome; every stretch is read on its own", c("dots: \u0394 of single genes, in the colour of their label (grey: none)  |  bars: medians, which give the label  |  dashed: cuts",
    "grey curve: how much the share of genes above zero would differ between the two sides of a cut there. A peak above the 95% line is cut"))
  gx(xt); gy(c(-1, 1)); rect(0, -.05, END, .05, col="#DEDCD6", border=NA); points(z$mb, z$delta, pch=19, cex=.45, col=adjustcolor(CL[z$label], .65)); w <- q %>% filter(n >= MINRUN); segments(w$mb_lo, w$med_delta, w$mb_hi, w$med_delta, lwd=4.2, lend=1, col=CL[w$label]); if (nrow(k)) rect(k$lo, -1.38, k$hi, -1.2, col=UNIT[r], border=NA)
  cx <- vapply(hit, function(p) mid_[p$cut], 0); if (length(cx)) segments(cx, par("usr")[3], cx, 1.06, lty=2, col=INK, lwd=1.3); ax(2, c(-1, 0, 1)); mtext("\u0394", 2, line=2.1, at=0, las=1, cex=.95, col=INK); mtext(paste("ancestral", anc(r)), 2, line=3.5, at=-.17, cex=.82, font=2, col=INK)
  ym <- max(1.3, 1.22*max(0, unlist(lapply(tr, `[[`, "rel")))); panel(L0, L1, yy(y1 + .90*rh), yy(y1 + .60*rh), c(0, END), c(0, ym)); gx(xt)  # the score of a cut, under the same positions
  if (is.null(tr)) { text(0, .5, sprintf("%d measured genes: too few to look for a cut", nrow(z)), adj=c(-.01, .5), cex=.74, col=SUB); segments(0, 0, END, 0, col=GR); next }
  for (p in Filter(function(p) p$depth == 0 || p$hit, tr)) { x <- mid_[p$at]; v <- p$rel; if (p$depth == 0) polygon(c(x[1], x, x[length(x)]), c(0, v, 0), col="#E3E1DB", border=NA); lines(x, v, lwd=if (p$depth == 0) 1.8 else 1.1, col="#77756F") }
  segments(0, 1, END, 1, lty=3, col=INK); segments(0, 0, END, 0, col=GR); axis(2, 1, "95%", tick=FALSE, line=-.6, las=1, cex.axis=.74)
  for (p in hit) { x <- mid_[p$cut]; segments(x, max(p$rel), x, ym, lty=2, col=INK, lwd=1.3); points(x, max(p$rel), pch=19, cex=1.15, col=INK) }
  if (length(hit)) { say <- if (length(hit) == 1) paste0(sprintf("cut at %.1f Mb: beats ", cx), if (hit[[1]]$beat > 99.95) "all " else sprintf("%.1f%% of the ", hit[[1]]$beat), NPERM, " shuffled orders") else sprintf("%d cuts", length(hit)); w <- strwidth(say, cex=.78); lo <- min(mid_) - .012*END; hi <- max(mid_) + .012*END  # beside the curve, if there is room
    if (lo > w) text(lo, 1, say, adj=c(1, -.55), cex=.78, col=INK) else if (END - hi > w) text(hi, 1, say, adj=c(0, -.55), cex=.78, col=INK) } }
panel(L0, L1, yy(BOT), yy(T3), c(0, END), 0:1); head_(if (any(b$label == "none")) "3  Blocks: every gene in a block takes its label; grey has none" else "3  Blocks: every gene in a block takes its label"); strip(ifelse(b$label %in% c("A","B"), CL[b$label], "#D8D6D0"), ifelse(b$label %in% c("A","B"), b$label, "\u2013"), "white"); ax(1, xt); mtext("position on the chromosome (Mb)", 1, line=1.25, cex=.85, col=INK)

# 4: can a few genes stand for their block? They are left out of the block they are compared with
V <- G %>% filter(label %in% c("A","B")) %>% arrange(genome, chr, mb) %>% mutate(ch=paste(genome, chr)); bk <- paste(BLK$genome, BLK$chr)
V$blk <- NA_integer_; for (c_ in unique(V$ch)) { j <- which(bk == c_); if (length(j)) { j <- j[order(BLK$lo[j])]; w <- V$ch == c_; V$blk[w] <- j[findInterval(V$mb[w], BLK$lo[j])] } }
V <- V %>% filter(!is.na(blk), region==BLK$region[blk], label==BLK$label[blk]); D <- split(V$delta, V$blk); call <- function(m) ifelse(m < -BAND, "A", ifelse(m > BAND, "B", "-")); KS_ <- c(1,2,3,5,7,10,15,25,35,50,75,100)
W5 <- bind_rows(lapply(KS_, function(k) bind_rows(lapply(names(D), function(nm) { v <- D[[nm]]; n <- length(v); if (n < k + 5) return(NULL); at <- unique(round(seq(1, n-k+1, length.out=min(40, n-k+1))))
  r <- vapply(at, function(i) { w <- i:(i+k-1); c(median(v[w]), median(v[-w])) }, numeric(2)); ok <- call(r[2,]) != "-"; data.frame(k=k, blk=nm, right=sum((call(r[1,]) == call(r[2,]))[ok]), tried=sum(ok)) })))) %>% filter(tried > 0)
set.seed(2); P5 <- bind_rows(lapply(split(W5, W5$k), function(w) { q <- quantile(replicate(400, { i <- sample.int(nrow(w), replace=TRUE); 100*sum(w$right[i])/sum(w$tried[i]) }), c(.025, .975))  # whole blocks are drawn again
  data.frame(k=w$k[1], blocks=nrow(w), pct=100*sum(w$right)/sum(w$tried), lo=q[[1]], hi=q[[2]]) })) %>% filter(blocks >= 10)
k95 <- P5$k[round(P5$pct) >= 95][1]; kt <- c(1,3,10,30,100,300); lx <- c(.75, 400); M4 <- 1.45 + (BOT - 1.45 - 1.4)*.52
panel(R0, R1, yy(M4), yy(1.45), lx, c(min(60, floor(min(P5$lo)/10)*10) - 11, 104), "x"); head_(if (is.na(k95)) "4  How many genes does a label need?" else "4  One gene is a guess, a stretch is not", c("k neighbouring genes on their own,", "against what the rest of their block says"))
gx(kt); gy(seq(50, 100, 10)); segments(lx[1], 95, lx[2], 95, lty=2, col=GR); if (!is.na(k95)) { segments(k95, 62, k95, 104, lty=3, col=INK); text(k95, 71, sprintf("95%% from\n%d genes on", k95), pos=4, offset=.4, cex=.76, col=SUB) }; arrows(P5$k, P5$lo, P5$k, P5$hi, length=0, lwd=2.4, col=adjustcolor(INK, .3)); lines(P5$k, P5$pct, lwd=2, col=INK); points(P5$k, P5$pct, pch=19, col=INK)
j <- P5$k %in% c(1,3,5,10,15,25,100); text(P5$k[j]*ifelse(P5$k[j] %in% k95, .86, 1), P5$pct[j], sprintf("%.0f", P5$pct[j]), pos=ifelse(P5$pct[j] > 96, 1, 3), offset=.65, cex=.76, col=INK); j <- P5$k %in% c(1,3,10,25,100); text(P5$k[j], par("usr")[3], P5$blocks[j], pos=3, offset=.2, cex=.68, col=SUB); text(lx[1], par("usr")[3], "blocks long enough for this k:", adj=c(-.02, -2.3), cex=.68, col=SUB)
ax(1, kt); ax(2, seq(60, 100, 10)); mtext("k, measured genes", 1, line=1.4, cex=.85, col=INK); mtext("same label as the rest (%)", 2, line=2.3, cex=.85, col=INK)
br <- 10^seq(log10(2.6), log10(max(BLK$nvote)*1.05), length.out=17); h <- hist(BLK$nvote, br, plot=FALSE)$counts
long <- if (is.na(k95)) NA else 100*sum(BLK$nvote[BLK$nvote >= k95])/sum(BLK$nvote); panel(R0, R1, yy(BOT), yy(M4 + 1.4), lx, c(0, max(h)*1.1), "x")
head_(if (is.na(long) || long < 75) "5  Block sizes" else "5  Most genes sit in long blocks", if (is.na(long)) sprintf("%d blocks in five species", nrow(BLK)) else c(sprintf("%d of %d blocks have %d measured genes or more;", sum(BLK$nvote >= k95), nrow(BLK), k95), sprintf("together they hold %.0f%% of the genes", long))); gx(kt); gy(pretty(c(0, h), 4)); rect(head(br, -1), 0, tail(br, -1), h, col="#8A8882", border="white"); if (!is.na(k95)) segments(k95, 0, k95, max(h)*1.1, lty=3, col=INK)
ax(1, kt); ax(2, pretty(c(0, h), 4)); mtext("measured genes in the block", 1, line=1.4, cex=.85, col=INK); mtext("blocks", 2, line=2.3, cex=.85, col=INK)
note(); invisible(dev.off()); cat("  k genes on their own, same label as the rest of their block:", paste(sprintf("%d: %.0f%%", P5$k, P5$pct), collapse="  "), "\n")

# ---------------------------------------------------------------------------- 2
cat("figure 2: every measured gene\n"); OR <- c("Drosera_regia","Drosera_binata","Drosera_paradoxa","Drosera_scorpioides","Drosera_capensis"); S5 <- SS %>% filter(n >= MINSEG)
open_png("2_genes_and_segments.png", 13.4, 6.7); page()
text(.01, .985, if (mean(!S5$label %in% c("A","B")) < .1) "Single genes overlap, segments do not" else "\u0394 of every measured gene, and of every segment", adj=c(0,1), font=2, cex=1.35, col=INK); text(.01, .942, "Top: \u0394 of every measured gene; dashed = middle of the genes on A and on B segments.  Bottom: one dot per stretch, or piece of one between cuts, at the median \u0394 of its genes.", adj=c(0,1), cex=.9, col=SUB)
text(.525, .508, "\u0394 of a gene   (-1 = at Dionaea's A copy, 0 = half-way, +1 = at its B copy)", cex=.9, col=INK); text(.525, .062, "median \u0394 of a segment   (dotted: \u00b10.05, no label in between)", cex=.9, col=INK); lx_ <- c(.40, .47, .54); for (i in 1:3) { points(lx_[i], .022, pch=21, bg=CL[c("A","B","ambiguous")[i]], col="white", cex=1.7); text(lx_[i] + .009, .022, c("A","B","no label")[i], adj=0, cex=.88, col=INK) }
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
cat("figure S3: why does B score better than A?\n"); C4 <- c("binata","paradoxa","scorpioides","capensis"); Y <- X %>% filter(sp1 %in% C4, sp2 %in% C4); NEAR <- .85  # between the split of the species (0.55) and that of A and A' (1.1)
kd <- KS %>% filter(!is.na(dS), dS >= 0, dS < 5, codons >= 100); dd <- c(setNames(kd$dS, paste(kd$anchor, kd$seq1, kd$seq2)), setNames(kd$dS, paste(kd$anchor, kd$seq2, kd$seq1)))
far <- Y %>% group_by(copy) %>% summarise(n=n(), far=100*mean(same > NEAR), hump=median(same[same <= NEAR])); fa <- far[far$copy=="A", ]; fb <- far[far$copy=="B", ]
LA <- LOC %>% inner_join(PB %>% filter(label=="A") %>% select(genome, gene), by=c("genome","gene")) %>% select(locus, genome, tip)  # where the first A copy is a far one: is there a second, and is that the near one?
W2 <- Y %>% filter(copy=="A", same > NEAR) %>% transmute(locus, g1=paste0("Drosera_", sp1), g2=paste0("Drosera_", sp2)) %>% inner_join(LA %>% distinct(locus, genome, .keep_all=TRUE) %>% rename(g1=genome, a=tip), by=c("locus","g1")) %>%
  inner_join(LA %>% rename(g2=genome), by=c("locus","g2"), relationship="many-to-many") %>% group_by(locus, g1, g2) %>% mutate(d=unname(dd[paste(locus, a, tip)]), tw=unname(dd[paste(locus, tip[1], tip)]), first=row_number() == 1) %>% filter(!is.na(d), first | (!is.na(tw) & tw > .4)) %>% summarise(k=n(), near=min(d)) %>% ungroup() %>% filter(k > 1)  # .4: not a recent twin of the first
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
cat("figure 4: loci that kept every copy\n"); OS <- c("regia","binata","paradoxa","scorpioides","capensis"); LV <- c("AAA","AAB","ABB","BBB"); FULL <- list(regia=c(2,1), binata=c(2,1), paradoxa=c(2,1), scorpioides=c(2,1), capensis=c(4,2))  # A and B copies if nothing is lost
COP <- LOC %>% filter(genome %in% DROS) %>% distinct(genome, locus, tip, .keep_all=TRUE) %>% inner_join(PB %>% transmute(genome, gene, label, u=paste(region, chr, label)), by=c("genome","gene")) %>% transmute(sp=sub("Drosera_", "", genome), locus, label, u) %>% arrange(sp, locus)
T3 <- rd("DR21c_2_shuffle.csv") %>% filter(k==3, panel %in% OS[1:4]) %>% transmute(panel=as.character(panel), loci, comp=as.character(comp), observed, lo, hi, p_hi); big <- T3 %>% filter(comp=="AAB")
# D. capensis doubled again: nothing lost means six copies. The same shuffle as for the others: labels change places among the segments
six <- COP %>% filter(sp=="capensis") %>% group_by(locus) %>% filter(n() == 6) %>% ungroup(); UL <- PB %>% filter(genome=="Drosera_capensis") %>% distinct(region, chr, label) %>% mutate(u=paste(region, chr, label))
if (nrow(six)) { M <- matrix(match(six$u, UL$u), ncol=6, byrow=TRUE); comp6 <- function(lab) rev(tabulate(rowSums(matrix(lab[M] == "A", ncol=6)) + 1, 7)); obs <- comp6(UL$label); set.seed(4); PM <- t(replicate(2000, comp6(sample(UL$label))))  # 6 A first
  T3 <- bind_rows(T3, data.frame(panel="capensis", loci=nrow(M), comp=paste0(6:0, "A", 0:6, "B"), observed=obs, lo=apply(PM, 2, quantile, .025), hi=apply(PM, 2, quantile, .975), p_hi=(colSums(sweep(PM, 2, obs, ">=")) + 1)/2001)) }
write_csv(T3, "DR/out/DR28_all_copies_kept.csv"); ca <- T3[T3$comp=="4A2B", ]; ok4 <- nrow(big) == 4 && all(big$p_hi < .05) && all(big$observed/big$loci > .5); ok5 <- nrow(ca) == 1 && ca$p_hi < .05 && ca$observed/ca$loci > .5
open_png("4_all_copies_kept.png", 13.4, 5.5); page()
text(.01, .984, if (ok4 && ok5) "Where every copy was kept, the locus reads AAB" else if (ok4) "Where a hexaploid Drosera kept all three copies, they read AAB" else "What do loci read that kept every copy?", adj=c(0,1), font=2, cex=1.35, col=INK)
text(.01, .930, "Bars: share of the loci.  Grey bracket: 95% of 2,000 rounds in which the labels were shuffled among the segments of the species.", adj=c(0,1), cex=.9, col=SUB)
PX <- .0359; GAP <- .0185; x0 <- .058; for (j in 1:5) { cap <- j == 5; lv <- if (cap) paste0(6:0, "A", 0:6, "B") else LV; key <- if (cap) "4A2B" else "AAB"; nb <- length(lv); x1 <- x0 + (nb + .2)*PX; d <- T3 %>% filter(panel==OS[j]) %>% slice(match(lv, comp)); if (!nrow(d)) next
  panel(x0, x1, .175, .705, c(.4, nb + .6), c(0, 111)); gy(seq(0, 100, 25)); y <- 100*d$observed/d$loci; i <- seq_len(nb); rect(i-.31, 0, i+.09, y, col=ifelse(lv==key, INK, "#8A8882"), border=NA); segments(i+.27, 100*d$lo/d$loci, i+.27, 100*d$hi/d$loci, lwd=2, col=GR)
  for (e in c("lo","hi")) segments(i+.19, 100*d[[e]]/d$loci, i+.35, 100*d[[e]]/d$loci, lwd=2, col=GR); text(i-.11, y, ifelse(y > 0 & y < 1, "<1", sprintf("%.0f", y)), pos=3, offset=.3, cex=.82, col=INK, font=ifelse(lv==key, 2, 1))
  if (cap) { text(i-.03, -6, paste0(6:0, "A"), font=2, cex=.86, col=CA); text(i-.03, -13.5, paste0(0:6, "B"), font=2, cex=.86, col=CB) } else for (r in i) for (q in 1:3) { ch <- substr(lv[r], q, q); text(r - .06 + (q-2)*.23, -7, ch, font=2, cex=.92, col=CL[ch]) }
  mtext(paste0("D. ", OS[j]), 3, line=1.0, font=4, cex=.88, col=INK); pv <- d$p_hi[lv==key]; mtext(sprintf("%s loci, %s: p %s", fmt(d$loci[1]), if (cap) "4A + 2B" else "AAB", if (pv < .001) "< 0.001" else sprintf("= %.2g", pv)), 3, line=.1, cex=.74, col=SUB)
  if (j == 1) { ax(2, seq(0, 100, 25), paste0(seq(0, 100, 25), "%"), -.75); mtext("share of loci", 2, line=2.5, cex=.85, col=INK) }; if (j == 4) e4 <- x1; if (cap) { s5 <- x0; e5 <- x1 }; x0 <- x1 + GAP }
page(); segments(c(.058, s5), .826, c(e4, e5), .826, col=GR, lwd=1.4); text(c((.058 + e4)/2, (s5 + e5)/2), .849, c("hexaploid: loci that kept all 3 copies", "doubled again: loci that kept all 6 copies"), cex=.9, col=INK); text(.525, .035, "labels of the copies at one locus", cex=.9, col=INK); note(); invisible(dev.off())
cat(" ", paste(sprintf("%s: AAB %.1f%% of %d", big$panel, 100*big$observed/big$loci, big$loci), collapse=" | "), "\n"); if (nrow(ca)) { z <- T3 %>% filter(panel=="capensis"); cat(sprintf("  capensis, all six copies kept, %d loci: %s; 4A2B: %.0f%%, shuffled %.0f to %.0f%%, p = %.2g\n", ca$loci, paste(z$comp[z$observed > 0], z$observed[z$observed > 0], collapse=", "), 100*ca$observed/ca$loci, 100*ca$lo/ca$loci, 100*ca$hi/ca$loci, ca$p_hi)) }

# --------------------------------------------------------------------------- S4
cat("figure S4: every combination of copies\n"); CO <- COP %>% group_by(sp, locus) %>% summarise(A=sum(label=="A"), B=sum(label=="B")) %>% ungroup()
# losses only take copies away: whatever is left has to fit into the full set. How many loci do not, and how many with the labels shuffled among the segments?
fit <- bind_rows(lapply(OS, function(o) { q <- COP %>% filter(sp==o); if (!nrow(q)) return(NULL); f <- FULL[[o]]; U <- PB %>% filter(genome==paste0("Drosera_", o)) %>% distinct(region, chr, label) %>% mutate(u=paste(region, chr, label)); i <- match(q$u, U$u); l <- match(q$locus, unique(q$locus)); n <- max(l); tot <- tabulate(l, n)
  out <- function(lab, f) { x <- tabulate(l[lab[i]=="A"], n); 100*mean(x > f[1] | tot - x > f[2]) }; set.seed(5); r <- replicate(1000, out(sample(U$label), f)); o1 <- out(U$label, f)
  data.frame(sp=o, loci=n, kept_all=100*mean(tot == sum(f)), copies_left=100*mean(tot)/sum(f), outside=o1, shuffled_lo=quantile(r, .025), shuffled_hi=quantile(r, .975), p=(sum(r <= o1) + 1)/1001, outside_if_mirrored=out(U$label, rev(f))) })); write_csv(CO %>% count(sp, A, B, name="loci"), "DR/out/DR28_combinations.csv")
u <- .40; H4 <- 4.45; W4 <- 13.4; open_png("S4_every_combination.png", W4, H4); page()
text(.01, .984, if (all(fit$p < .05) && all(fit$outside < 5)) "Many copies are lost, but almost no locus holds more than AAB allows" else "How many A and B copies did each locus keep?", adj=c(0,1), font=2, cex=1.35, col=INK)
text(.01, .918, c("Number of loci with so many A and B copies.  Box: everything AAB can leave behind when copies are lost (2 A + 1 B; D. capensis doubled again: 4 A + 2 B). Its top right corner lost nothing."), adj=c(0,1), cex=.86, col=SUB)
x0 <- .62; for (o in OS) { f <- FULL[[o]]; na <- if (o=="capensis") 6 else 4; nb <- if (o=="capensis") 4 else 3; q <- CO %>% filter(sp==o) %>% mutate(A=pmin(A, na), B=pmin(B, nb)) %>% count(A, B); if (!nrow(q)) next; w <- (na + 1)*u; e <- fit[fit$sp==o, ]
  panel(x0/W4, (x0 + w)/W4, .82/H4, (.82 + (nb + 1)*u)/H4, c(-.5, na + .5), c(-.5, nb + .5)); full <- expand.grid(A=0:na, B=0:nb) %>% filter(A + B > 0); rect(full$A-.5, full$B-.5, full$A+.5, full$B+.5, col="white", border=GRID)
  v <- colorRampPalette(c("#F1F0EC", INK))(101)[1 + round(100*sqrt(q$n/max(q$n)))]; rect(q$A-.5, q$B-.5, q$A+.5, q$B+.5, col=v, border="white", lwd=.8); text(q$A, q$B, fmt(q$n), cex=.74, col=on_(v)); rect(-.5, -.5, f[1]+.5, f[2]+.5, border=INK, lwd=3.2)
  axis(1, 0:na, tick=FALSE, line=-.85, cex.axis=.82, col.axis=CA, font=2); axis(2, 0:nb, tick=FALSE, line=-.85, las=1, cex.axis=.82, col.axis=CB, font=2); mtext("A copies", 1, line=1.05, cex=.8, col=CA, font=2); if (o == OS[1]) mtext("B copies", 2, line=1.5, cex=.8, col=CB, font=2)
  page(); yt <- (.82 + 5*u + .12)/H4; text(x0/W4, yt + .148, paste0("D. ", o), adj=c(0,0), font=4, cex=1.02, col=INK); text(x0/W4, yt + .092, sprintf("%s loci, %.0f%% of their copies left", fmt(e$loci), e$copies_left), adj=c(0,0), cex=.74, col=SUB); text(x0/W4, yt + .046, sprintf("outside the box: %.1f%%", e$outside), adj=c(0,0), cex=.78, font=2, col=INK); text(x0/W4, yt, sprintf("(labels shuffled: %.0f to %.0f%%)", e$shuffled_lo, e$shuffled_hi), adj=c(0,0), cex=.74, col=SUB); x0 <- x0 + w + .40 }
note(); invisible(dev.off()); pr(fit %>% transmute(species=sp, loci, `copies left %`=round(copies_left), `kept all %`=round(kept_all, 1), `outside the box %`=round(outside, 1), shuffled=sprintf("%.1f to %.1f", shuffled_lo, shuffled_hi), p=signif(p, 2), `outside ABB's box %`=round(outside_if_mirrored, 1)))

# ---------------------------------------------------------------------------- 5
cat("figure 5: the edges of the blocks\n"); M <- G %>% arrange(genome, chr, mb); M$b <- block_of(BLK, M$genome, M$chr, M$mb)
M <- M %>% filter(!is.na(b), region == BLK$region[b]); D <- split(M$delta, M$b); o <- order(BLK$genome, BLK$chr, BLK$lo); l <- head(o, -1); r_ <- tail(o, -1); k <- bk[l] == bk[r_] & BLK$hi[l] == BLK$lo[r_] & BLK$label[l] != BLK$label[r_]; E <- data.frame(l=l[k], r=r_[k]) %>% mutate(kind=ifelse(BLK$region[l] == BLK$region[r], "cut", "synteny"))
RE <- 40; prof <- bind_rows(lapply(seq_len(nrow(E)), function(i) { l <- rev(D[[as.character(E$l[i])]]); r <- D[[as.character(E$r[i])]]; if (BLK$label[E$l[i]] == "A") { A <- head(l, RE); B <- head(r, RE) } else { A <- head(r, RE); B <- head(l, RE) }  # both counted from the border outwards
  data.frame(e=i, kind=E$kind[i], side=rep(c("A","B"), c(length(A), length(B))), at=c(-seq_along(A), seq_along(B)), d=c(A, B)) }))
line_ <- function(q) q %>% group_by(at) %>% summarise(m=mean(d), se=sd(d)/sqrt(n()), n=n()) %>% filter(n >= 5) %>% mutate(lo=m - 1.96*se, hi=m + 1.96*se); PR <- line_(prof); PK <- lapply(split(prof, prof$kind), line_); nk <- c(synteny=sum(E$kind=="synteny"), cut=sum(E$kind=="cut"))
edges <- function(q, yl, left=TRUE) { gx(seq(-40, 40, 20)); gy(pretty(yl)); segments(-RE-1, 0, RE+1, 0, col=GR); for (l in c("A","B")) { z <- q %>% filter(if (l == "A") at < 0 else at > 0); if (nrow(z) < 2) next; polygon(c(z$at, rev(z$at)), c(z$lo, rev(z$hi)), col=adjustcolor(CL[l], .22), border=NA); lines(z$at, z$m, lwd=2.4, col=CL[l]) }
  segments(0, yl[1], 0, yl[2], lty=2, col=INK); text(-RE, yl[2]*.86, "A block", adj=0, font=2, cex=1, col=CA); text(RE, yl[1]*.86, "B block", adj=1, font=2, cex=1, col=CB); ax(1, seq(-40, 40, 20), c("40","20","border","20","40"), -.6); if (left) { ax(2, pretty(yl)); mtext("mean \u0394", 2, line=2.4, cex=.9, col=INK) }; mtext("measured genes away from the border", 1, line=1.35, cex=.85, col=INK) }
near <- PR %>% filter(abs(at) <= 3); yl <- c(-1, 1)*max(abs(c(PR$lo, PR$hi)))*1.12
open_png("5_edges.png", 8.6, 5.4); page(); text(.016, .982, if (all(near$hi[near$at < 0] < 0) && all(near$lo[near$at > 0] > 0)) "\u0394 flips where the label changes" else "\u0394 at the borders between A and B blocks", adj=c(0,1), font=2, cex=1.35, col=INK)
text(.016, .926, sprintf("%d borders between an A and a B block, laid on top of each other, A always on the left.  Line: mean \u0394; shading: 95%% interval.", nrow(E)), adj=c(0,1), cex=.8, col=SUB)
panel(.095, .985, .185, .845, c(-RE-1, RE+1), yl); edges(PR, yl); page(); text(.985, .018, sprintf("%d borders are known from synteny, %d are cuts placed where \u0394 changes most", nk[["synteny"]], nk[["cut"]]), adj=1, cex=.76, col=SUB); note(); invisible(dev.off())
sdk <- prof %>% group_by(kind, side) %>% mutate(d=d - mean(d)) %>% group_by(kind) %>% summarise(s=sd(d)); sdk <- setNames(sdk$s, sdk$kind); yl <- c(-1, 1)*max(abs(unlist(lapply(PK, function(q) c(q$lo, q$hi)))))*1.08
hd <- list(synteny=c("Borders known from synteny", "the ancestral chromosome changes here; \u0394 had no say in where the border is"), cut=c("Borders found by a cut in \u0394", "the ancestral chromosome continues; the border is where \u0394 changes most"))
open_png("S5_edges_by_kind.png", 11.4, 5.3); page(); text(.012, .982, "The same borders, by how they were found", adj=c(0,1), font=2, cex=1.35, col=INK)
text(.012, .926, sprintf(if (max(sdk)/min(sdk) < 1.15 && nk[["cut"]] < nk[["synteny"]]) "Single genes scatter alike in both panels (SD %.2f and %.2f). The band on the right is wider because it rests on fewer borders." else "Scatter of single genes: SD %.2f on the left, %.2f on the right.", sdk[["synteny"]], sdk[["cut"]]), adj=c(0,1), cex=.8, col=SUB)
for (j in 1:2) { kd_ <- c("synteny","cut")[j]; if (!nk[[kd_]]) next; x0 <- .075 + (j-1)*.475; panel(x0, x0 + .435, .135, .775, c(-RE-1, RE+1), yl); head_(sprintf("%s (%d)", hd[[kd_]][1], nk[[kd_]]), hd[[kd_]][2]); edges(PK[[kd_]], yl, j == 1) }
note(); invisible(dev.off()); nr <- prof %>% filter(abs(at) <= 3) %>% group_by(kind, side) %>% summarise(m=mean(d)) %>% ungroup(); cat("  mean Delta of the 3 genes next to the border:", paste(sprintf("%s %s %+.2f", nr$kind, nr$side, nr$m), collapse=" | "), "\n")
cat(sprintf("  scatter of single genes around their side's mean: SD %.2f at %d borders from synteny, %.2f at %d cuts\n", sdk[["synteny"]], nk[["synteny"]], sdk[["cut"]], nk[["cut"]]))
