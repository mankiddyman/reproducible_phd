#!/usr/bin/env Rscript
# ============================================================================
# DR31 -- are the labels right block by block, and how much hangs on the two
#         size limits?
#
# The test of figure 3, asked of single blocks: take a copy in the block, and
# another Drosera species that has both an A and a B copy at that locus. Does
# the closest of them carry the same label? In a block with the right label it
# mostly does, in a block with the wrong one it mostly does not. These dS lie
# between Drosera genes and never enter Delta.
#
# 1  Every block; also as a figure, DR/fig/paper/S6_every_block_checked.png
# 2  The segments that got no label: are they closer to A or to B copies?
# 3  D. paradoxa where it has B copies to spare (chr6_dom) or too few
#    (chr9_dom): does its label hold there?
# 4  For the methods: the size limits, changed one at a time (5 genes on each
#    side of a cut, 3 genes in a block). How many genes get another label?
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
options(width=170, dplyr.summarise.inform=FALSE); setwd(Sys.getenv("SUBG_BASE", getwd())); source("DR/phasing_functions.R")
hr <- function(t) cat(sprintf("\n%s\n%s\n%s\n", strrep("=",70), t, strrep("=",70))); pr <- function(d) print(as.data.frame(d), row.names=FALSE)
rd <- function(f) read_csv(file.path("DR/out", f), show_col_types=FALSE); short <- function(g) sub("Drosera_", "", g)
G <- rd("DR02_gene_delta.csv") %>% rename(segment=in_segment); SS <- rd("DR02_segments.csv"); BLK <- rd("DR02_blocks.csv"); PB <- rd("DR02_propagated_blocks.csv"); LOC <- read_tsv("DR/locus_meta.tsv", show_col_types=FALSE)

# every labelled copy at a locus, with the block it sits in
PB$block <- NA_integer_; key <- paste(PB$genome, PB$chr); for (k in unique(key)) { j <- which(paste(BLK$genome, BLK$chr) == k); j <- j[order(BLK$lo[j])]; w <- key == k; PB$block[w] <- j[findInterval(PB$mb[w], BLK$lo[j])] }
C <- LOC %>% filter(genome %in% DROS) %>% distinct(locus, tip, .keep_all=TRUE) %>% select(locus, tip, genome, gene) %>% inner_join(PB %>% select(genome, gene, chr, mb, region, label, block), by=c("genome","gene"))
# one row per copy and other species with both labels there: which of that species' copies is the closest?
K <- rd("pairwise_ks.csv") %>% filter(sp1 %in% DROS, sp2 %in% DROS, sp1 != sp2, !is.na(dS), dS >= 0, dS < 5, codons >= 100)
O <- bind_rows(K %>% transmute(locus=anchor, tip=seq1, other=seq2, sp=sp2, dS), K %>% transmute(locus=anchor, tip=seq2, other=seq1, sp=sp1, dS)) %>% inner_join(C %>% select(locus, other=tip, lab2=label), by=c("locus","other")) %>%
  group_by(locus, tip, sp) %>% summarise(dA=suppressWarnings(min(dS[lab2 == "A"])), dB=suppressWarnings(min(dS[lab2 == "B"]))) %>% ungroup() %>% filter(is.finite(dA), is.finite(dB), dA != dB) %>% mutate(closest=ifelse(dA < dB, "A", "B"))
X <- C %>% inner_join(O, by=c("locus","tip"))

hr("1. EVERY BLOCK AGAINST THE OTHER SPECIES")
B <- X %>% group_by(block) %>% summarise(tests=n(), same=100*mean(label == closest)) %>% mutate(genome=BLK$genome[block], region=BLK$region[block], chr=BLK$chr[block], label=BLK$label[block], from=BLK$first_mb[block], to=BLK$last_mb[block], measured=BLK$nvote[block])
T1 <- B %>% filter(tests >= 10); cat(sprintf("  %s comparisons; the closest copy carries the same label in %.1f%% (chance: 50%%)\n\n", format(nrow(X), big.mark=","), 100*mean(X$label == X$closest)))
pr(T1 %>% group_by(species=factor(short(genome), short(DROS))) %>% summarise(blocks=n(), `same label closer: median %`=round(median(same)), `blocks under 50%`=sum(same < 50)))
bad <- T1 %>% filter(same < 50) %>% arrange(desc(tests)); cat(sprintf("\n  tested: %d of %d blocks (10 comparisons or more). Under 50%%: %d blocks, with %.1f%% of all labelled genes\n", nrow(T1), nrow(BLK), nrow(bad), 100*mean(PB$block %in% bad$block)))
if (nrow(bad)) pr(bad %>% transmute(species=short(genome), ancestral=region, chromosome=chr, from_Mb=round(from, 1), to_Mb=round(to, 1), label, `measured genes`=measured, comparisons=tests, `same label closer %`=round(same)) %>% head(25))

# the same as a figure: one dot per block
INK <- "#262624"; SUB <- "#66645F"; GRID <- "#E9E8E4"; CL <- c(A="#1D9E75", B="#D85A30"); W <- .182; xl <- c(8, max(T1$tests)*1.6); at <- c(10, 30, 100, 300, 1000, 3000); at <- at[at < xl[2]]; NOTE <- Sys.getenv("FIG_NOTE"); dir.create("DR/fig/paper", showWarnings=FALSE, recursive=TRUE)
png("DR/fig/paper/S6_every_block_checked.png", width=13.4*160, height=4.9*160, res=160, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK); plot.new(); page <- function() { par(fig=c(0,1,0,1), new=TRUE); plot(NA, xlim=0:1, ylim=0:1, axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i") }; page()
text(.01, .982, if (nrow(bad) < .1*nrow(T1)) "Block by block, the other species agree with the labels" else "Do the other species agree with the label of each block?", adj=c(0,1), font=2, cex=1.35, col=INK)
text(.01, .918, "One dot per block.  Height: how often the closest copy in another species, where that species has both an A and a B copy, carries the same label. A wrong label would fall below the dashed line.", adj=c(0,1), cex=.86, col=SUB)
for (j in 1:5) { x0 <- .058 + (j-1)*(W + .0065); q <- T1 %>% filter(genome == DROS[j]) %>% arrange(desc(tests)); par(fig=c(x0, x0 + W - .012, .165, .76), new=TRUE); plot(NA, xlim=xl, ylim=c(0, 102), log="x", axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i")
  abline(v=at, col=GRID, xpd=FALSE); abline(h=c(0, 25, 75, 100), col=GRID, xpd=FALSE); abline(h=50, lty=2, col=INK, xpd=FALSE); points(q$tests, q$same, pch=21, cex=1.35, bg=CL[q$label], col="white", lwd=.7)
  mtext(sub("Drosera_", "D. ", DROS[j]), 3, line=1.0, font=4, cex=.88, col=INK); mtext(sprintf("%d of %d blocks above 50%%", sum(q$same > 50), nrow(q)), 3, line=.1, cex=.74, col=SUB); axis(1, at, tick=FALSE, line=-.75, cex.axis=.8, col.axis=SUB)
  if (j == 1) { axis(2, seq(0, 100, 25), paste0(seq(0, 100, 25), "%"), tick=FALSE, line=-.6, las=1, cex.axis=.8, col.axis=SUB); mtext("same label is closer", 2, line=2.6, cex=.85, col=INK) } }
page(); text(.525, .062, "comparisons per block", cex=.9, col=INK); points(c(.012, .062), rep(.062, 2), pch=21, bg=CL, col="white", cex=1.6); text(c(.021, .071), .062, c("A block", "B block"), adj=0, cex=.8, col=INK); if (nzchar(NOTE)) text(.995, .992, NOTE, adj=c(1,1), col="#B3261E", font=2, cex=.95); invisible(dev.off())

hr("2. SEGMENTS WITHOUT A LABEL: CLOSER TO A OR TO B COPIES?")
none <- SS %>% filter(n >= MINSEG, label == "ambiguous") %>% arrange(desc(n))
if (nrow(none)) { q <- G %>% filter(segment %in% none$segment) %>% select(locus, tip, genome, gene, segment) %>% left_join(PB %>% select(genome, gene, now=label), by=c("genome","gene")) %>% left_join(O %>% select(locus, tip, closest), by=c("locus","tip"), relationship="many-to-many")
  pr(none %>% left_join(q %>% group_by(segment) %>% summarise(a=sum(closest == "A", na.rm=TRUE), b=sum(closest == "B", na.rm=TRUE), nA=n_distinct(gene[now %in% "A"]), nB=n_distinct(gene[now %in% "B"])), by="segment") %>%
    transmute(species=short(genome), ancestral=region, chromosome=chr, from_Mb=round(mb_lo, 1), to_Mb=round(mb_hi, 1), genes=n, median=sprintf("%+.2f", med_delta), comparisons=a + b, `closer to A %`=round(100*a/pmax(a + b, 1)), `closer to B %`=round(100*b/pmax(a + b, 1)), `label now, by block`=sprintf("A %d, B %d", nA, nB))) } else cat("  none\n")

hr("3. D. PARADOXA ON chr6_dom (B COPIES TO SPARE) AND chr9_dom (B COPIES MISSING)")
bed <- read.table("../genespace/results/combBed.txt", header=TRUE, sep="\t", quote="", comment.char="", stringsAsFactors=FALSE) %>% filter(genome == "Nepenthes_gracilis") %>% transmute(gene=id, npos=start)
NL <- LOC %>% filter(genome == "Nepenthes_gracilis") %>% distinct(locus, .keep_all=TRUE) %>% transmute(locus, gene, anc=chr) %>% inner_join(bed, by="gene") %>% group_by(anc) %>% mutate(step=ceiling(10*rank(npos, ties.method="first")/n())) %>% ungroup() %>% select(-gene)
P <- C %>% filter(genome == "Drosera_paradoxa") %>% inner_join(NL, by="locus") %>% left_join(O %>% group_by(locus, tip) %>% summarise(a=sum(closest == "A"), b=sum(closest == "B")) %>% ungroup(), by=c("locus","tip")) %>% mutate(a=coalesce(a, 0L), b=coalesce(b, 0L))
for (w in list(list("chr6_dom", 5:10), list("chr9_dom", 8:10))) { z <- P %>% filter(anc == w[[1]], step %in% w[[2]]); if (!nrow(z)) next
  cat(sprintf("\n  %s, steps %d to %d of ten: paradoxa's copies there, against the other species\n", w[[1]], min(w[[2]]), max(w[[2]])))
  pr(z %>% group_by(chromosome=chr, `label now`=label) %>% summarise(copies=n(), comparisons=sum(a + b), `closer to A %`=round(100*sum(a)/max(sum(a + b), 1)), `closer to B %`=round(100*sum(b)/max(sum(a + b), 1))) %>% arrange(desc(copies)) %>% head(8)) }

hr("4. THE TWO SIZE LIMITS, CHANGED ONE AT A TIME: % OF GENES WITH ANOTHER LABEL")
ALL <- read_genes() %>% filter(rep) %>% select(-rep); now <- setNames(PB$label, paste(PB$genome, PB$gene)); GG <- G %>% select(genome, region, chr, mid, delta, segment); changed <- function(p) 100*mean(p$label != now[paste(p$genome, p$gene)], na.rm=TRUE)
cat("  smallest block allowed (now 3 genes):      ", paste(vapply(c(3,5,10,25,50), function(m) sprintf("%d: %.1f", m, changed(paint_genes(ALL, make_blocks(GG, SS, m)))), ""), collapse="   "), "\n")
cat("  genes needed on each side of a cut (now 5): ", paste(vapply(c(3,5,10,25,50), function(m) { x <- find_segments(GG, side=as.integer(m)); sprintf("%d: %.1f", m, changed(paint_genes(ALL, make_blocks(x, label_segments(x, side=as.integer(m)))))) }, ""), collapse="   "), "\n")
