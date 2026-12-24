#!/usr/bin/env Rscript
# ============================================================================
# DR33 -- every stretch decides for itself: what does that change?
#
# Until 24 December 2026 all stretches of one ancestral chromosome on one
# chromosome were read together, so one median could decide for all of them,
# also for a small one whose own genes said the opposite. Now a label comes from
# a block's own genes only (10 at least), a block that cannot decide has no
# label, and the search for cuts counts genes on either side of zero instead of
# comparing means (DR02_label.R). "Before" is made again here, with the old rule.
#
# 1  Was it right to read them together? Neighbouring stretches of one ancestral
#    chromosome on one chromosome, both long enough to decide alone (25 genes):
#    how often do their labels differ?
# 2  Each species, before and now
# 3  The blocks that the other species contradicted: which, and what became of
#    them
# 4  D. paradoxa's A and B copies per 100 loci, next to its relatives
# 5  For the methods. Is the median the right middle, or the mean? And what if
#    the limit were not 10 genes, or cuts were still searched with means?
#
# CONTRADICTED: take a copy in the block, and another species with an A and a B
# copy at that locus. In most of these comparisons the closer one carries the
# other label (under 50%, and further from it than a coin would be, 5% level).
# These distances lie between Drosera genes and never enter Delta.
#
# IN   DR/out/DR02_*.csv, DR/out/pairwise_ks.csv, DR/locus_meta.tsv,
#      ../genespace/results/combBed.txt, DR/phasing_functions.R
# OUT  DR/fig/DR33_each_stretch_decides.png, DR/out/DR33_contradicted.csv
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
options(width=190, dplyr.summarise.inform=FALSE); setwd(Sys.getenv("SUBG_BASE", getwd())); source("DR/phasing_functions.R")
hr <- function(t) cat(sprintf("\n%s\n%s\n%s\n", strrep("=",70), t, strrep("=",70))); pr <- function(d) print(as.data.frame(d), row.names=FALSE)
rd <- function(f) read_csv(file.path("DR/out", f), show_col_types=FALSE); short <- function(g) sub("Drosera_", "", g); anc <- function(r) sub("chr(.*)_dom", "\\1", r); say <- function(a, b, d=0) sprintf("%s -> %s", formatC(a, format="f", digits=d, big.mark=","), formatC(b, format="f", digits=d, big.mark=","))
G <- rd("DR02_gene_delta.csv") %>% select(locus, genome, tip, gene, chr, mid, region, delta, segment=in_segment) %>% mutate(mb=mid/1e6); SS <- rd("DR02_segments.csv"); LOC <- read_tsv("DR/locus_meta.tsv", show_col_types=FALSE); ALL <- read_genes() %>% filter(rep) %>% select(-rep)
NEW <- list(BLK=rd("DR02_blocks.csv"), PB=rd("DR02_propagated_blocks.csv"))

# the old rule: one row per ancestral chromosome and chromosome, whatever lies between its stretches; 5 genes for a cut and a label, 3 for a block
OLD <- local({ g <- G %>% arrange(genome, region, chr, mid); tr <- paste(g$genome, g$region, g$chr); s <- integer(nrow(g))
  for (i in split(seq_len(nrow(g)), factor(tr, unique(tr)))) { set.seed(seed_of(tr[i[1]])); s[i] <- cumsum(seq_along(i) %in% (find_cuts(g$delta[i], 5L, by=identity) + 1L)) }
  g$segment <- paste(g$genome, g$region, g$chr, s, sep="|"); S <- label_segments(g, 5L); g$label <- S$label[match(g$segment, S$segment)]
  B <- g %>% filter(label %in% c("A","B")) %>% arrange(genome, chr, mb) %>% group_by(genome, chr) %>% mutate(run=cumsum(region != lag(region, default="") | label != lag(label, default=""))) %>%
    group_by(genome, chr, run) %>% summarise(region=region[1], label=label[1], nvote=n(), first_mb=min(mb), last_mb=max(mb)) %>% filter(nvote >= 3) %>% arrange(genome, chr, first_mb) %>% group_by(genome, chr) %>%
    mutate(lo=c(0, (head(last_mb, -1) + tail(first_mb, -1))/2)[seq_len(n())], hi=c(tail(lo, -1), Inf)) %>% ungroup()
  list(G=g, SS=S, BLK=B, PB=paint_genes(ALL, B)) })

# the other species as judge: for a copy and another species with both labels at the locus, which of its copies is the closest?
CP <- LOC %>% filter(genome %in% DROS) %>% distinct(locus, tip, .keep_all=TRUE) %>% select(locus, tip, genome, gene)
K <- rd("pairwise_ks.csv") %>% filter(sp1 %in% DROS, sp2 %in% DROS, sp1 != sp2, !is.na(dS), dS >= 0, dS < 5, codons >= 100); K <- bind_rows(K %>% transmute(locus=anchor, tip=seq1, other=seq2, sp=sp2, dS), K %>% transmute(locus=anchor, tip=seq2, other=seq1, sp=sp1, dS)) %>% arrange(dS)
judge <- function(PB, BLK) { C <- CP %>% inner_join(PB %>% select(genome, gene, chr, mb, label), by=c("genome","gene")); lab <- setNames(C$label, paste(C$locus, C$tip))
  q <- K %>% mutate(l=unname(lab[paste(locus, other)])) %>% filter(!is.na(l)) %>% distinct(locus, tip, sp, l, .keep_all=TRUE); k <- paste(q$locus, q$tip, q$sp); d <- duplicated(k); one <- which(k %in% k[d] & !d); two <- which(d)  # nearest A and nearest B copy; the nearer one first
  one <- one[order(k[one])]; two <- two[order(k[two])]; e <- q$dS[one] != q$dS[two]; X <- C %>% inner_join(q[one[e], ] %>% transmute(locus, tip, closest=l), by=c("locus","tip"), relationship="many-to-many"); X$block <- block_of(BLK, X$genome, X$chr, X$mb)
  B <- X %>% group_by(block) %>% summarise(tests=n(), to_A=100*mean(closest == "A"), k=sum(closest == label)) %>% mutate(same=100*k/tests, against=tests >= 10 & same < 50 & 2*pbinom(k, tests, .5) < .05) %>% bind_cols(BLK[.$block, c("genome","region","chr","label","nvote","first_mb","last_mb")])
  list(X=X, B=B) }
JO <- judge(OLD$PB, OLD$BLK); JN <- judge(NEW$PB, NEW$BLK)
now <- setNames(NEW$PB$label, paste(NEW$PB$genome, NEW$PB$gene)); G$now <- unname(now[paste(G$genome, G$gene)])
own <- function(b) G %>% filter(genome == b$genome, chr == b$chr, region == b$region, mb >= b$first_mb - 1e-9, mb <= b$last_mb + 1e-9)  # the measured genes of a block

hr("1. TWO STRETCHES OF ONE ANCESTRAL CHROMOSOME ON ONE CHROMOSOME")
L <- NEW$BLK %>% filter(nvote >= 25) %>% arrange(genome, region, chr, lo) %>% group_by(genome, region, chr) %>% mutate(l2=lead(label), apart=hi < lead(lo)) %>% ungroup() %>% filter(!is.na(l2), apart)
if (nrow(L)) { z <- L %>% group_by(species=factor(short(genome), short(DROS))) %>% summarise(pairs=n(), `different labels`=sum(label != l2)) %>% mutate(species=as.character(species)); pr(z)
  cat(sprintf("\n  %d of %d neighbouring pairs, %.0f%%, carry different labels: reading them together was %s\n", sum(L$label != L$l2), nrow(L), 100*mean(L$label != L$l2), if (mean(L$label != L$l2) > .05) "wrong for these" else "mostly harmless")) } else cat("  no such pairs\n")

hr("2. EACH SPECIES, BEFORE -> NOW")
three <- function(PB) LOC %>% filter(genome %in% DROS) %>% distinct(genome, locus, tip, .keep_all=TRUE) %>% inner_join(PB %>% select(genome, gene, label), by=c("genome","gene")) %>% group_by(genome, locus) %>% summarise(A=sum(label == "A"), n=n()) %>% filter(n == 3) %>% group_by(genome) %>% summarise(loci=n(), AAB=100*mean(A == 2))
tab <- function(D, J) D$BLK %>% count(genome, name="blocks") %>% left_join(J$B %>% group_by(genome) %>% summarise(against=sum(against)), by="genome") %>% left_join(J$X %>% group_by(genome) %>% summarise(agree=100*mean(closest == label)), by="genome") %>%
  left_join(D$PB %>% count(genome, name="lab") %>% left_join(ALL %>% count(genome, name="all"), by="genome") %>% transmute(genome, none=100*(1 - lab/all)), by="genome") %>% left_join(D$PB %>% group_by(genome) %>% summarise(pA=100*mean(label == "A")), by="genome") %>% left_join(three(D$PB), by="genome")
o <- tab(OLD, JO); n <- tab(NEW, JN); o <- o[match(DROS, o$genome), ]; n <- n[match(DROS, n$genome), ]; hex <- DROS != "Drosera_capensis"
pr(data.frame(species=short(DROS), blocks=say(o$blocks, n$blocks), contradicted=say(o$against, n$against), `others agree %`=say(o$agree, n$agree, 1), `genes without a label %`=say(o$none, n$none, 1), `A share %`=say(o$pA, n$pA, 1), `three-copy loci`=ifelse(hex, say(o$loci, n$loci), ""), `AAB %`=ifelse(hex, say(o$AAB, n$AAB, 1), ""), check.names=FALSE))
j <- OLD$PB %>% select(genome, gene, before=label) %>% left_join(NEW$PB %>% select(genome, gene, now=label), by=c("genome","gene")); cat(sprintf("\n  of the genes labelled before: %.1f%% keep their label, %.1f%% get the other one, %.1f%% have none now\n", 100*mean(j$now == j$before & !is.na(j$now)), 100*mean(j$now != j$before & !is.na(j$now)), 100*mean(is.na(j$now))))
sg <- function(D) { V <- cross_species(D$PB, LOC, rd("pairwise_ks.csv")); sprintf("A %.1f%%, B %.1f%%", 100*mean(V$right[V$copy == "A"]), 100*mean(V$right[V$copy == "B"])) }; cat(sprintf("  the test of figure 3: %s -> %s\n", sg(OLD), sg(NEW)))

hr("3. BLOCKS UNDER 50% BEFORE, AND WHAT BECAME OF THEM")
OV <- bind_rows(lapply(seq_len(nrow(OLD$BLK)), function(i) { b <- OLD$BLK[i, ]; g <- own(b); if (median(g$delta)*(if (b$label == "A") -1 else 1) < 0) data.frame(row=paste(b$genome, b$region, b$chr), genes=nrow(g), turned=sum(g$now %in% c("A","B") & g$now != b$label)) }))
cat(sprintf("  before, %d of %d blocks had a label from the other side of zero than their own median (%d measured genes); now none can\n\n", nrow(OV), nrow(OLD$BLK), sum(OV$genes)))
T <- JO$B %>% filter(tests >= 10, same < 50) %>% arrange(desc(against), desc(tests)); T3 <- bind_rows(lapply(seq_len(nrow(T)), function(i) { b <- T[i, ]; g <- own(b); s <- OLD$G %>% filter(gene %in% g$gene, genome == b$genome); S <- OLD$SS[match(names(sort(table(s$segment), decreasing=TRUE))[1], OLD$SS$segment), ]
  w <- table(factor(ifelse(is.na(g$now), "none", g$now), c("A","B","none"))); data.frame(species=short(b$genome), ancestral=anc(b$region), chromosome=sub("_collapsed", "", b$chr), Mb=sprintf("%.1f-%.1f", b$first_mb, b$last_mb), genes=nrow(g), `their median`=sprintf("%+.2f", median(g$delta)), `read together with`=S$n - nrow(g), `median together`=sprintf("%+.2f", S$med_delta), before=b$label,
    `other species say`=sprintf("%.0f%% %s of %d", max(b$to_A, 100 - b$to_A), if (b$to_A >= 50) "A" else "B", b$tests), now=if (max(w) == sum(w)) names(w)[which.max(w)] else paste(names(w)[w > 0], w[w > 0], collapse=", "), check.names=FALSE) }))
if (nrow(T)) { pr(T3); write_csv(T3, "DR/out/DR33_contradicted.csv") } else cat("  none\n")
N <- JN$B %>% filter(tests >= 10, same < 50) %>% arrange(desc(against), desc(tests)); cat(sprintf("\n  now under 50%%: %d of %d blocks, with %.1f%% of all labelled genes; %d contradicted\n", nrow(N), sum(JN$B$tests >= 10), 100*mean(block_of(NEW$BLK, NEW$PB$genome, NEW$PB$chr, NEW$PB$mb) %in% N$block), sum(N$against)))
if (nrow(N)) pr(N %>% transmute(species=short(genome), ancestral=anc(region), chromosome=sub("_collapsed", "", chr), Mb=sprintf("%.1f-%.1f", first_mb, last_mb), genes=nvote, label, `other species say`=sprintf("%.0f%% %s of %d", pmax(to_A, 100 - to_A), ifelse(to_A >= 50, "A", "B"), tests), contradicted=ifelse(against, "yes", "not clearly")))

hr("4. D. PARADOXA: A AND B COPIES PER 100 LOCI")
NL <- LOC %>% filter(genome == "Nepenthes_gracilis") %>% distinct(locus, .keep_all=TRUE) %>% transmute(locus, region=chr); nl <- NL %>% count(region, name="loci")
per <- function(PB, sp) { x <- LOC %>% filter(genome %in% sp) %>% distinct(genome, locus, tip, .keep_all=TRUE) %>% inner_join(PB %>% select(genome, gene, label), by=c("genome","gene")) %>% inner_join(NL, by="locus") %>% count(region, label) %>% complete(region=nl$region, label=c("A","B"), fill=list(n=0L)); x$v <- 100*x$n/nl$loci[match(x$region, nl$region)]/length(sp); setNames(x$v, paste(x$region, x$label)) }
RL <- c("Drosera_binata","Drosera_scorpioides"); a <- per(OLD$PB, "Drosera_paradoxa"); b <- per(NEW$PB, "Drosera_paradoxa"); r <- per(NEW$PB, RL); rg <- nl$region[order(as.numeric(gsub("\\D", "", nl$region)))]
pr(data.frame(ancestral=anc(rg), `A paradoxa`=say(a[paste(rg, "A")], b[paste(rg, "A")]), `A relatives`=round(r[paste(rg, "A")]), `B paradoxa`=say(a[paste(rg, "B")], b[paste(rg, "B")]), `B relatives`=round(r[paste(rg, "B")]), check.names=FALSE)); cat("\n  relatives = mean of binata and scorpioides, new labels\n")

hr("5. MEDIAN OR MEAN? AND THE OTHER CHOICES, CHANGED ONE AT A TIME")
sure <- JN$B %>% filter(tests >= 10, same >= 75, nvote >= 25); g <- G %>% arrange(genome, chr, mb); g$b <- block_of(NEW$BLK, g$genome, g$chr, g$mb); g <- g[!is.na(g$b) & g$b %in% sure$block & g$region == NEW$BLK$region[g$b], ]; D <- split(g$delta*ifelse(NEW$BLK$label[g$b] == "A", -1, 1), g$b)  # turned so that right is above 0
W <- function(k, f) round(100*mean(unlist(lapply(D, function(v) vapply(seq_len(length(v) - k + 1), function(i) f(v[i:(i+k-1)]), 0))) > BAND)); ks <- c(1, 3, 5, 10, 15, 25)
cat(sprintf("  %d blocks of 25 genes or more that the other species confirm (75%% or more). How often do k neighbouring genes give the right label?\n\n", length(D))); pr(data.frame(`k genes`=ks, `by median %`=vapply(ks, W, 0, f=median), `by mean %`=vapply(ks, W, 0, f=mean), check.names=FALSE))
way <- function(nm, m, by) { x <- find_segments(G, side=m, by=by); B <- make_blocks(x, label_segments(x, side=m)); P <- paint_genes(ALL, B); J <- judge(P, B); data.frame(rule=nm, cuts=n_distinct(x$segment) - nrow(distinct(x, genome, region, chr, stretch)), blocks=nrow(B), contradicted=sum(J$B$against), `others agree %`=round(100*mean(J$X$closest == J$X$label), 1), `genes without a label %`=round(100*(1 - nrow(P)/nrow(ALL)), 1), check.names=FALSE) }
cat("\n"); pr(bind_rows(way("as it is now: 10 genes, cuts by counting", 10L, sign), way("5 genes", 5L, sign), way("15 genes", 15L, sign), way("25 genes", 25L, sign), way("10 genes, cuts by comparing means", 10L, identity)))

# ---- the figure: two chromosomes where a stretch was outvoted. x = the measured genes in order, so that width = number of votes
INK <- "#262624"; SUB <- "#66645F"; CL <- c(A="#1D9E75", B="#D85A30"); NOTE <- Sys.getenv("FIG_NOTE"); OG <- OLD$G %>% select(genome, gene, seg0=segment, was=label); H <- G %>% left_join(OG, by=c("genome","gene")) %>% mutate(st=sub("\\|[^|]*$", "", segment), row=paste(genome, region, chr)) %>% group_by(st) %>% filter(n() >= MINRUN) %>% ungroup()
ex <- H %>% group_by(row) %>% summarise(k=n_distinct(st)) %>% inner_join(OV %>% group_by(row) %>% summarise(turned=sum(turned)), by="row") %>% filter(turned > 0, k >= 2, k <= 7) %>% arrange(desc(turned)) %>% head(2)
if (nrow(ex)) { nr <- nrow(ex); PH <- 3.95; HH <- .55 + PH*nr + .30; png("DR/fig/DR33_each_stretch_decides.png", width=11.5*160, height=HH*160, res=160, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK); plot.new()
  pan <- function(x0, x1, top, h, xl, yl) { par(fig=c(x0, x1, 1 - (top + h)/HH, 1 - top/HH), new=TRUE); plot(NA, xlim=xl, ylim=yl, axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i") }
  pan(0, 1, 0, HH, 0:1, 0:1); text(.012, 1 - .12/HH, "Before, a big stretch could decide for a small one. Now each decides for itself", adj=c(0,1), font=2, cex=1.3, col=INK); if (nzchar(NOTE)) text(.995, 1 - .06/HH, NOTE, adj=c(1,1), col="#B3261E", font=2, cex=.9)
  for (e in seq_len(nr)) { h <- H %>% filter(row == ex$row[e]) %>% arrange(mb); ids <- unique(h$st); n <- as.integer(table(factor(h$st, ids))); w <- pmax(n, .13*sum(n)); gap <- .05*sum(w); x0 <- cumsum(c(0, head(w + gap, -1))); XM <- max(x0 + w); top <- .55 + (e-1)*PH
    i <- match(h$st, ids); h$x <- x0[i] + (ave(seq_along(i), i, FUN=seq_along) - .5)*w[i]/n[i]
    pan(.125, .988, top + .72, 1.75, c(0, XM), c(-1.05, 1.05)); mtext(sprintf("%s %s: the measured genes of ancestral chromosome %s, in order", sub("Drosera_", "D. ", h$genome[1]), sub("_collapsed", "", h$chr[1]), anc(h$region[1])), 3, line=2.15, adj=0, font=2, cex=.92, col=INK, at=0)
    rect(x0, -1.05, x0 + w, 1.05, col="#F6F5F2", border=NA); segments(x0, 0, x0 + w, 0, col="#A9A7A0"); points(h$x, h$delta, pch=19, cex=.55, col=adjustcolor(ifelse(h$delta < 0, CL["A"], CL["B"]), .6)); if (length(ids) > 1) text(x0[-1] - gap/2, 0, "\u2026", cex=1.3, col=SUB)
    for (s in unique(na.omit(h$seg0))) { q <- h[h$seg0 %in% s, ]; m <- median(OLD$G$delta[OLD$G$segment == s]); segments(min(q$x), m, max(q$x), m, lty=2, lwd=1.6, col=INK) }  # the old median, over all that was read together
    for (s in seq_along(ids)) { v <- h[h$st == ids[s], ]; for (g_ in unique(v$segment)) { u <- v[v$segment == g_, ]; segments(min(u$x), median(u$delta), max(u$x), median(u$delta), lwd=4.5, lend=1, col=INK) }; text(x0[s] + w[s]/2, 1.05, sprintf("%d genes\n%.1f-%.1f Mb", n[s], min(v$mb), max(v$mb)), pos=3, offset=.25, cex=.72, col=SUB) }
    axis(2, c(-1, 0, 1), c("A", "0", "B"), tick=FALSE, las=1, line=-.6, cex.axis=.8, col.axis=SUB); mtext("\u0394", 2, line=2.2, las=1, cex=.95, col=INK)
    bar <- function(t_, col1, name) { pan(.125, .988, t_, .30, c(0, XM), 0:1); r <- rle(paste(i, col1)); en <- cumsum(r$lengths); be <- c(1, head(en, -1) + 1); hw <- (w/n)[i]/2; rect(h$x[be] - hw[be], .04, h$x[en] + hw[en], .96, col=ifelse(col1[be] %in% names(CL), CL[col1[be]], "#C9C7C1"), border="white", lwd=1.5); text((h$x[be] + h$x[en])/2, .5, ifelse(col1[be] %in% names(CL), col1[be], "\u2013"), col="white", font=2, cex=.85); mtext(name, 2, line=.4, at=.5, las=1, cex=.78, col=INK) }
    bar(top + 2.54, ifelse(is.na(h$was), "none", h$was), "before"); bar(top + 2.88, ifelse(is.na(h$now), "none", h$now), "now")
    pan(.125, .988, top + 3.22, .30, c(0, XM), 0:1); mtext("other Drosera", 2, line=.4, at=.5, las=1, cex=.78, col=INK); JX <- JO$X %>% filter(genome == h$genome[1])
    for (v in split(h, paste(i, cumsum(paste(i, h$now) != lag(paste(i, h$now), default=""))))) { z <- JX %>% filter(gene %in% v$gene); if (nrow(z) < 5) next; a <- 100*mean(z$closest == "A"); text(mean(range(v$x)), .5, sprintf("%.0f%% %s", max(a, 100 - a), if (a >= 50) "A" else "B"), cex=.8, font=2, col=CL[if (a >= 50) "A" else "B"]) } }
  pan(0, 1, 0, HH, 0:1, 0:1); text(.012, c(.27, .09)/HH, c("Dots: \u0394 of single genes.  Black bar: median of the block's own genes.  Dashed: median of all that was read together before.", "\u2026: other ancestral chromosomes lie in between.  Other Drosera: how often their A or their B copy is the closer one."), adj=c(0,0), cex=.74, col=SUB); invisible(dev.off()); cat("\n  wrote DR/fig/DR33_each_stretch_decides.png\n") }
