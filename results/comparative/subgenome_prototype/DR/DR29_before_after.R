#!/usr/bin/env Rscript
# ============================================================================
# DR29 -- what did the new Delta and the new D. paradoxa change?
#
# 1  each species, before and now: measured genes, three-copy loci that read
#    AAB, and how often other species' copies agree with the labels
# 2  D. paradoxa, one ancestral chromosome at a time: A and B copies per 100
#    loci, next to its closest relatives. A piece that is in twice shows as too
#    many copies, a missing piece as too few
# 3  THE LOCUS SHIFT, once, as a check. If one of Dionaea's two copies evolved
#    faster at a locus, the middle of the path is not quite the A/B split there,
#    and every gene at that locus is off by the same amount. The amount is read
#    from the other species' copies and from Nepenthes (Tukey's median polish; a
#    gene's own species has no say), taken out, and the labels are made again.
#    If the A share of each ancestral chromosome stays the same, that is one
#    sentence in the supplement
#
# BEFORE = DR/before (yn00, D. paradoxa hap1)   NOW = DR/out
# OUT  DR/out/DR29_before_after.csv, DR/out/DR29_locus_shift.csv
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
options(width=150, dplyr.summarise.inform=FALSE); setwd(Sys.getenv("SUBG_BASE", getwd())); source("DR/phasing_functions.R")
hr <- function(t) cat(sprintf("\n%s\n%s\n%s\n", strrep("=",70), t, strrep("=",70))); pr <- function(d) print(as.data.frame(d), row.names=FALSE)
load_ <- function(out, meta) { if (!file.exists(file.path(out, "DR02_propagated_blocks.csv"))) return(NULL); r <- function(f) read_csv(file.path(out, f), show_col_types=FALSE)
  list(G=r("DR02_gene_delta.csv") %>% rename(any_of(c(segment="in_segment"))), PB=r("DR02_propagated_blocks.csv"), KS=r("pairwise_ks.csv"), LOC=read_tsv(meta, show_col_types=FALSE)) }
NEW <- load_("DR/out", "DR/locus_meta.tsv"); OLD <- load_("DR/before/out", "DR/before/locus_meta.tsv")
short <- function(g) factor(sub("Drosera_", "", g), sub("Drosera_", "", DROS))

copies <- function(PB, LOC) LOC %>% filter(genome %in% DROS) %>% inner_join(PB %>% select(genome, gene, label), by=c("genome","gene")) %>% count(genome, locus, label) %>%
  pivot_wider(names_from=label, values_from=n, values_fill=0L)
three <- function(PB, LOC) copies(PB, LOC) %>% filter(A + B == 3, genome != "Drosera_capensis") %>% group_by(genome) %>% summarise(three_copy_loci=n(), AAB=100*mean(A == 2))
agree <- function(X) bind_rows(X %>% transmute(genome=sp1, copy, right), X %>% transmute(genome=sp2, copy, right)) %>% group_by(genome=paste0("Drosera_", genome), copy) %>% summarise(p=100*mean(right)) %>% pivot_wider(names_from=copy, values_from=p, names_prefix="agree_")
table_ <- function(D) D$G %>% count(genome, name="measured") %>% left_join(three(D$PB, D$LOC), by="genome") %>% left_join(agree(cross_species(D$PB, D$LOC, D$KS)), by="genome") %>%
  left_join(D$PB %>% group_by(genome) %>% summarise(labelled=n(), pct_A=100*mean(label == "A")), by="genome")

hr("1. EACH SPECIES, BEFORE -> NOW")
n1 <- table_(NEW); one <- function(v, d=0) formatC(v, format="f", digits=d, big.mark=",")
if (!is.null(OLD)) {
  o1 <- table_(OLD); T1 <- inner_join(o1, n1, by="genome", suffix=c("_before","_now")); write_csv(T1, "DR/out/DR29_before_after.csv"); a <- function(c_, d=0) paste(one(T1[[paste0(c_, "_before")]], d), "->", one(T1[[paste0(c_, "_now")]], d))
  pr(data.frame(species=short(T1$genome), measured=a("measured"), `three-copy loci`=a("three_copy_loci"), `AAB %`=a("AAB", 1), `others agree, A %`=a("agree_A", 1), `B %`=a("agree_B", 1), check.names=FALSE) %>% arrange(species))
  cat("\n  others agree = the independent check: the other species' copy with the same label is the closer one. Chance is 50%\n")
  same <- OLD$PB %>% inner_join(NEW$PB, by=c("genome","gene","chr"), suffix=c("_o","_n")) %>% group_by(genome) %>% summarise(p=100*mean(label_o == label_n))
  cat("\n  genes that kept their label:", paste(sprintf("%s %.1f%%", short(same$genome), same$p), collapse=", "), "\n")
} else { cat("  no DR/before to compare with\n"); pr(n1) }

hr("2. D. PARADOXA: A AND B COPIES PER 100 LOCI")
REL <- c("Drosera_binata","Drosera_scorpioides")
per100 <- function(D) { NL <- D$LOC %>% filter(genome == "Nepenthes_gracilis") %>% distinct(locus, .keep_all=TRUE) %>% transmute(locus, region=chr); n <- NL %>% count(region, name="loci")
  D$LOC %>% filter(genome %in% c("Drosera_paradoxa", REL)) %>% inner_join(D$PB %>% select(genome, gene, label), by=c("genome","gene")) %>% inner_join(NL, by="locus") %>% count(genome, region, label) %>%
    complete(genome, region, label=c("A","B"), fill=list(n=0L)) %>% left_join(n, by="region") %>% mutate(x=100*n/loci, who=ifelse(genome == "Drosera_paradoxa", "paradoxa", "relatives")) %>% group_by(region, loci, label, who) %>% summarise(x=mean(x)) %>% ungroup() %>% pivot_wider(names_from=c(label, who), values_from=x) }
N2 <- per100(NEW); if (!is.null(OLD)) N2 <- N2 %>% left_join(per100(OLD) %>% select(region, A_before=A_paradoxa, B_before=B_paradoxa), by="region") else N2 <- N2 %>% mutate(A_before=NA_real_, B_before=NA_real_)
N2 <- N2 %>% arrange(as.numeric(gsub("\\D", "", region))) %>% mutate(odd=paste0(ifelse(A_paradoxa/A_relatives > 1.4, "A high ", ifelse(A_paradoxa/A_relatives < .7, "A low ", "")), ifelse(B_paradoxa/B_relatives > 1.4, "B high", ifelse(B_paradoxa/B_relatives < .7, "B low", ""))))
pr(N2 %>% transmute(`ancestral chr.`=region, loci, `A before`=one(A_before), `A now`=one(A_paradoxa), `A relatives`=one(A_relatives), `B before`=one(B_before), `B now`=one(B_paradoxa), `B relatives`=one(B_relatives), `still odd`=odd))
cat("\n  relatives = mean of binata and scorpioides. odd = 1.4 times theirs or more, or under 0.7\n")

hr("3. DOES IT MATTER THAT ZERO MOVES A LITTLE FROM LOCUS TO LOCUS?")
# medians of x within groups 1..n
gmed <- function(x, g, n) { k <- tabulate(g, n); s <- x[order(g, x, method="radix")]; e <- cumsum(k); a <- e - k; m <- rep(NA_real_, n); i <- k > 0
  m[i] <- (s[a[i] + (k[i]+1L) %/% 2L] + s[a[i] + k[i] %/% 2L + 1L]) / 2; m }
# the shift of each gene's locus: usual places of the segments and shifts of the loci are fitted in turns until nothing moves
locus_shift <- function(G, nep) {
  id <- function(v) match(v, unique(v)); y <- G$delta; l <- id(G$locus); s <- id(G$segment); r <- id(G$region); nl <- max(l); ns <- max(s); nr <- max(r)
  nv <- unname(nep[unique(G$locus)]); lr <- r[match(seq_len(nl), l)]; hn <- which(!is.na(nv)); q <- id(paste(l, G$genome)); nq <- max(q); ql <- l[match(seq_len(nq), q)]   # q = one species at one locus
  by <- split(seq_along(y), l); P <- lapply(seq_len(nq), function(k) { v <- by[[ql[k]]]; v[q[v] != k] }); vi <- unlist(P); n2 <- which(ql %in% hn); g <- c(rep(seq_len(nq), lengths(P)), n2); K <- tabulate(g, nq); S <- gmed(y, s, ns)
  for (it in 1:300) { e <- y - S[s]; k <- gmed((nv - gmed(e, l, nl))[hn], lr[hn], nr); k[is.na(k)] <- 0; e <- e + k[r]                            # Nepenthes' usual place is 0
    z <- gmed(c(e[vi], nv[ql[n2]]), g, nq); z[K == 0] <- 0; z[K == 1] <- z[K == 1]/2; S2 <- gmed(y - z[q], s, ns); d <- max(abs(S2 - S)); S <- if (it <= 20) S2 else (S + S2)/2; if (d < 1e-4) break }
  z[q] }
nep <- read_csv("DR/out/DR02a_small_trees.csv", show_col_types=FALSE) %>% filter(genome == "Nepenthes_gracilis"); nep <- setNames(nep$delta, nep$locus)
G0 <- NEW$G %>% mutate(delta=delta_raw); G1 <- G0; lab <- function(G) { S <- label_segments(G); S$label[match(G$segment, S$segment)] }; L <- lab(G0)
for (i in 1:8) { z <- locus_shift(G0 %>% mutate(segment=G1$segment), nep); w <- G0 %>% mutate(delta=delta_raw - z, k=row_number()); f <- find_segments(w); G1 <- f[order(f$k), ]; L2 <- lab(G1); ch <- sum(L2 != L); L <- L2; if (ch == 0) break }
P1 <- paint_genes(read_genes() %>% filter(rep) %>% select(-rep), make_blocks(G1, label_segments(G1)))
j <- NEW$PB %>% inner_join(P1, by=c("genome","gene"), suffix=c("","_s")); rg <- j %>% group_by(genome, region) %>% summarise(genes=n(), now=100*mean(label == "A"), shifted=100*mean(label_s == "A")) %>% ungroup() %>% mutate(change=shifted - now)
write_csv(rg, "DR/out/DR29_locus_shift.csv"); a3 <- three(P1, NEW$LOC); b3 <- three(NEW$PB, NEW$LOC)
cat(sprintf("  the middle of the path is off by more than %.2f at half of the loci; the labels settled after %d round%s\n", median(abs(tapply(z, G0$locus, median))), i, if (i > 1) "s" else ""))
cat(sprintf("  genes that would get the other label: %.1f%%\n", 100*mean(j$label != j$label_s)))
cat(sprintf("  A share of all labelled genes: %.1f%% -> %.1f%%\n", 100*mean(j$label == "A"), 100*mean(j$label_s == "A")))
cat("  three-copy loci that read AAB:", paste(sprintf("%s %.1f%% -> %.1f%%", short(b3$genome), b3$AAB, a3$AAB[match(b3$genome, a3$genome)]), collapse=", "), "\n")
bg <- rg %>% filter(abs(change) > 10) %>% arrange(desc(abs(change))); cat(sprintf("  species x ancestral chromosome whose A share moves by over 10 points: %d of %d\n", nrow(bg), nrow(rg)))
if (nrow(bg)) pr(bg %>% transmute(species=short(genome), `ancestral chr.`=region, genes, `A % now`=round(now, 1), `A % with the shift taken out`=round(shifted, 1)))
