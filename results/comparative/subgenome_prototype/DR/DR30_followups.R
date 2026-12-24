#!/usr/bin/env Rscript
# ============================================================================
# DR30 -- three questions the new figures left open. Prints only
#
# 1  What did measuring Delta on trees change for a single gene? Genes measured
#    both times, old against new value; then both through the same test: k
#    neighbouring genes on their own, against the rest of their block
# 2  Which segments get no label, before and now?
# 3  D. paradoxa: where an ancestral chromosome still has too many or too few
#    copies, along which stretch is that, and are two copies there the same
#    piece twice (dS near 0) or two old ones (dS near 1)?
#
# BEFORE = DR/before (yn00, D. paradoxa hap1)   NOW = DR/out
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
options(width=150, dplyr.summarise.inform=FALSE); setwd(Sys.getenv("SUBG_BASE", getwd())); source("DR/phasing_functions.R")
hr <- function(t) cat(sprintf("\n%s\n%s\n%s\n", strrep("=",70), t, strrep("=",70))); pr <- function(d) print(as.data.frame(d), row.names=FALSE)
rd <- function(...) read_csv(file.path(...), show_col_types=FALSE); short <- function(g) sub("Drosera_", "", g)
# genes with their segment (found again from the positions), and the blocks made from them
load_ <- function(out) { if (!file.exists(file.path(out, "DR02_segments.csv"))) return(NULL); SS <- rd(out, "DR02_segments.csv")
  G <- rd(out, "DR02_gene_delta.csv") %>% select(locus, genome, gene, chr, mid, region, delta) %>% inner_join(SS %>% select(genome, region, chr, segment, label, mb_lo, mb_hi), by=c("genome","region","chr"), relationship="many-to-many") %>%
    filter(mid/1e6 >= mb_lo - 1e-9, mid/1e6 <= mb_hi + 1e-9) %>% distinct(genome, gene, locus, .keep_all=TRUE); list(G=G, SS=SS, BLK=make_blocks(G, SS)) }
NEW <- load_("DR/out"); OLD <- load_("DR/before/out")

hr("1. OLD DELTA (dS) AGAINST NEW DELTA (TREES), GENE BY GENE")
if (!is.null(OLD)) { J <- OLD$G %>% select(genome, gene, old=delta) %>% distinct(genome, gene, .keep_all=TRUE) %>% inner_join(NEW$G %>% select(genome, gene, new=delta) %>% distinct(genome, gene, .keep_all=TRUE), by=c("genome","gene"))
  pr(bind_rows(J %>% mutate(genome="all"), J %>% mutate(genome=short(genome))) %>% group_by(species=factor(genome, c(short(DROS), "all"))) %>% summarise(`genes measured twice`=n(), `moved by over 0.1, %`=round(100*mean(abs(old - new) > .1), 1), `same side of zero, %`=round(100*mean((old < 0) == (new < 0)), 1),
    `old beyond 1, %`=round(100*mean(abs(old) > 1), 1), `new beyond 1, %`=round(100*mean(abs(new) > 1), 1)))
  cat("\n  k neighbouring genes on their own: % that say the same as the rest of their block\n") }
alone <- function(D, ks=c(1, 3, 5, 10, 25)) {
  V <- D$G %>% filter(label %in% c("A","B")) %>% mutate(mb=mid/1e6, ch=paste(genome, chr)) %>% arrange(ch, mb); B <- D$BLK; bk <- paste(B$genome, B$chr); V$b <- NA_integer_
  for (c_ in unique(V$ch)) { j <- which(bk == c_); if (length(j)) { j <- j[order(B$lo[j])]; w <- V$ch == c_; V$b[w] <- j[findInterval(V$mb[w], B$lo[j])] } }
  V <- V %>% filter(!is.na(b)) %>% filter(region == B$region[b], label == B$label[b]); call <- function(m) ifelse(m < -BAND, "A", ifelse(m > BAND, "B", "-")); L <- split(V$delta, V$b)
  vapply(ks, function(k) { r <- vapply(L, function(v) { n <- length(v); if (n < k + 5) return(c(0, 0)); at <- unique(round(seq(1, n-k+1, length.out=min(40, n-k+1))))
    x <- vapply(at, function(i) { w <- i:(i+k-1); c(median(v[w]), median(v[-w])) }, numeric(2)); ok <- call(x[2, ]) != "-"; c(sum((call(x[1, ]) == call(x[2, ]))[ok]), sum(ok)) }, numeric(2)); 100*sum(r[1, ])/sum(r[2, ]) }, 0) }
n1 <- alone(NEW); T1 <- data.frame(genes=c(1, 3, 5, 10, 25)); if (!is.null(OLD)) T1$`old Delta %` <- round(alone(OLD), 1); T1$`new Delta %` <- round(n1, 1); pr(T1)

hr("2. SEGMENTS WITHOUT A LABEL (5 genes or more, median within 0.05 of zero)")
none <- function(D) D$SS %>% filter(n >= MINSEG, label == "ambiguous"); a <- none(NEW)
cnt <- function(D) { z <- none(D) %>% count(genome); paste(sprintf("%s %d", short(DROS), ifelse(is.na(z$n[match(DROS, z$genome)]), 0L, z$n[match(DROS, z$genome)])), collapse=", ") }
if (!is.null(OLD)) cat("  before:", cnt(OLD), "\n"); cat("  now:   ", cnt(NEW), "\n"); cat(sprintf("  now they hold %d of %s measured genes. Their genes take the label of the block they fall into\n\n", sum(a$n), format(sum(NEW$SS$n), big.mark=",")))
if (nrow(a)) pr(a %>% arrange(desc(n)) %>% transmute(species=short(genome), `ancestral chr.`=region, chromosome=chr, from_Mb=round(mb_lo, 1), to_Mb=round(mb_hi, 1), genes=n, median=sprintf("%+.2f", med_delta)))

hr("3. D. PARADOXA, WHERE THE NUMBER OF COPIES IS STILL ODD")
REL <- c("Drosera_binata","Drosera_scorpioides"); LOC <- read_tsv("DR/locus_meta.tsv", show_col_types=FALSE); PB <- rd("DR/out", "DR02_propagated_blocks.csv")
bed <- read.table("../genespace/results/combBed.txt", header=TRUE, sep="\t", quote="", comment.char="", stringsAsFactors=FALSE) %>% filter(genome == "Nepenthes_gracilis") %>% transmute(gene=id, npos=start)
NL <- LOC %>% filter(genome == "Nepenthes_gracilis") %>% distinct(locus, .keep_all=TRUE) %>% transmute(locus, gene, region=chr) %>% inner_join(bed, by="gene") %>% group_by(region) %>% mutate(step=ceiling(10*rank(npos, ties.method="first")/n())) %>% ungroup() %>% select(-gene)
C <- LOC %>% filter(genome %in% c("Drosera_paradoxa", REL)) %>% distinct(locus, tip, .keep_all=TRUE) %>% select(locus, tip, gene, genome) %>% inner_join(PB %>% select(genome, gene, chr, label), by=c("genome","gene")) %>% inner_join(NL, by="locus")
size <- NL %>% count(region, step, name="loci")
per <- C %>% count(genome, region, step, label) %>% complete(genome, nesting(region, step), label, fill=list(n=0L)) %>% inner_join(size, by=c("region","step"))
tot <- per %>% group_by(genome, region, label) %>% summarise(x=100*sum(n)/sum(loci)) %>% group_by(region, label) %>% summarise(par=x[genome == "Drosera_paradoxa"], rel=mean(x[genome != "Drosera_paradoxa"])) %>% ungroup() %>% mutate(r=par/rel) %>% filter(r > 1.4 | r < .7)
if (!nrow(tot)) cat("  nowhere\n")
KS <- if (nrow(tot)) rd("DR/out", "pairwise_ks.csv") %>% filter(sp1 == "Drosera_paradoxa", sp2 == "Drosera_paradoxa", !is.na(dS), dS >= 0, dS < 5, codons >= 100)
for (i in seq_len(nrow(tot))) { R <- tot$region[i]; L <- tot$label[i]; z <- per %>% filter(region == R, label == L) %>% mutate(x=100*n/loci)
  cat(sprintf("  %s, %s copies per 100 loci: paradoxa %.0f, relatives %.0f\n    along the ancestral chromosome, in ten steps\n      paradoxa  %s\n      relatives %s\n", R, L, tot$par[i], tot$rel[i],
    paste(sprintf("%4.0f", (z %>% filter(genome == "Drosera_paradoxa") %>% arrange(step))$x), collapse=""), paste(sprintf("%4.0f", (z %>% filter(genome != "Drosera_paradoxa") %>% group_by(step) %>% summarise(x=mean(x)) %>% arrange(step))$x), collapse="")))
  q <- C %>% filter(genome == "Drosera_paradoxa", region == R, label == L) %>% select(locus, tip, chr); d <- KS %>% select(locus=anchor, seq1, seq2, dS) %>% inner_join(q, by=c("locus", seq1="tip")) %>% inner_join(q, by=c("locus", seq2="tip"), suffix=c("1","2"))
  if (nrow(d)) { cat(sprintf("    where paradoxa has two %s copies:\n", L)); pr(d %>% group_by(on=paste(pmin(chr1, chr2), "+", pmax(chr1, chr2))) %>% summarise(loci=n_distinct(locus), `dS between them`=round(median(dS), 2)) %>% arrange(desc(loci)) %>% head(4)) }
  cat("\n") }
