#!/usr/bin/env Rscript
# ============================================================================
# DR53 -- the stretches of Dionaea in which B kept more genes than A: did pieces of A
#         and B change places there, and does any result hang on them?
#
# Six stretches (DR50, figure S0). The labels are not corrected for them.
#
# 1 DID THEY CHANGE PLACES? Then every sundew gene that is compared with these copies
#   gets the wrong letter, in all species alike. Where a block lies inside the stretch,
#   its label is wrong: one copy in three says A instead of two, and a locus with all
#   three copies reads ABB instead of AAB. Where a block reaches beyond the stretch, its
#   label is right, but the genes inside lie on the wrong side of zero. The share of
#   copies labelled A is compared with every other place that has as many loci.
# 2 DOES IT MATTER? The copies at a locus (AAB) and the closest relatives of regia's
#   copies, once with all loci and once without those in the stretches.
#
# A locus sits where its Nepenthes gene sits. A locus without one sits where the nearest
# gene of Dionaea with a known place sits.
#
# IN   DR/out/DR50_stretches.csv, DR50_genes.csv, DR02_gene_delta.csv, DR02_blocks.csv,
#      DR21_copynumber.csv, DR44_votes.csv, DR/locus_meta.tsv,
#      ../genespace/results/combBed.txt, DR/phasing_functions.R
# OUT  DR/out/DR53_without_the_stretches.csv
# RUN  Rscript DR/DR53_without_the_stretches.R    a few seconds
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr) }); options(width=170, dplyr.summarise.inform=FALSE)
setwd(Sys.getenv("SUBG_BASE", getwd())); source("DR/phasing_functions.R"); DIO <- "Dionaea_muscipula"; HEX <- c("regia", "binata", "paradoxa", "scorpioides")
rd <- function(f) read_csv(file.path("DR/out", f), show_col_types=FALSE); pc <- function(x, n) ifelse(n > 0, sprintf("%.1f%%", 100*x/n), "-"); pr <- function(d) print(as.data.frame(d), row.names=FALSE)
if (!file.exists("DR/out/DR50_stretches.csv")) { cat("  no such stretches in Dionaea, nothing to check\n"); quit(status=0) }
ST <- rd("DR50_stretches.csv"); VOTE <- rd("DR50_genes.csv"); BED <- all_genes(); L <- read_tsv("DR/locus_meta.tsv", show_col_types=FALSE) %>% distinct(tip, .keep_all=TRUE); CN <- rd("DR21_copynumber.csv"); G <- rd("DR02_gene_delta.csv"); BLK <- rd("DR02_blocks.csv")
ST$nep_chr <- VOTE$nep_chr[match(ST$pair, VOTE$pair)]; PAIR <- distinct(VOTE, pair, nep_chr)

# ---------------- where does each locus sit?
NP <- BED %>% filter(genome == "Nepenthes_gracilis", chr %in% PAIR$nep_chr); W <- tibble(locus=unique(L$locus)); i <- match(W$locus, NP$gene); W$chr <- NP$chr[i]; W$mb <- NP$mb[i]
D <- L %>% filter(genome == DIO) %>% select(locus, gene) %>% inner_join(BED %>% filter(genome == DIO) %>% transmute(gene, dchr=chr, dmb=mb), by="gene") %>% mutate(want=PAIR$nep_chr[match(sub("_sg[0-9]+_s[0-9]+$", "", dchr), PAIR$pair)]) %>% left_join(W, by="locus")
known <- D %>% filter(!is.na(mb), chr == want); lost <- D %>% filter(is.na(mb), !is.na(want)) %>% distinct(locus, .keep_all=TRUE)
for (r in seq_len(nrow(lost))) { k <- known[known$dchr == lost$dchr[r], ]; if (nrow(k)) { j <- which.min(abs(k$dmb - lost$dmb[r])); q <- match(lost$locus[r], W$locus); W$chr[q] <- k$chr[j]; W$mb[q] <- k$mb[j] } }
W$st <- 0L; for (s in seq_len(nrow(ST))) W$st[!is.na(W$mb) & W$chr == ST$nep_chr[s] & W$mb >= ST$from_mb[s] & W$mb <= ST$to_mb[s]] <- s
st_of <- function(locus) { s <- W$st[match(locus, W$locus)]; ifelse(is.na(s), 0L, s) }

# ---------------- 1. did pieces change places?
CN$st <- st_of(CN$locus); G$label <- paint_genes(G %>% transmute(genome, gene, chr, mb=mid/1e6, k=row_number()), BLK) %>% { .$label[match(seq_len(nrow(G)), .$k)] }; G$st <- st_of(G$locus)
Q <- CN %>% group_by(locus, st) %>% summarise(a=sum(A), b=sum(B)) %>% ungroup() %>% left_join(W %>% select(locus, chr, mb), by="locus") %>% filter(!is.na(mb), a + b > 0) %>% arrange(chr, mb)
few <- function(s) { q <- Q[Q$st == s, ]; k <- nrow(q); if (k < 1) return(NA); sh <- sum(q$a)/sum(q$a + q$b); w <- unlist(lapply(split(Q[Q$st == 0, ], Q$chr[Q$st == 0]), function(z) { if (nrow(z) < k) return(NULL); x <- c(0, cumsum(z$a)); y <- c(0, cumsum(z$a + z$b)); e <- seq_len(nrow(z) - k + 1); (x[e + k] - x[e])/(y[e + k] - y[e]) })); 100*mean(w <= sh) }
row1 <- function(s) { q <- Q[Q$st == s, ]; h <- CN[CN$st == s & CN$sp %in% HEX & CN$A + CN$B == 3, ]; g <- G[G$st == s & !is.na(G$label), ]
  tibble(stretch=if (s == 0) "elsewhere" else sprintf("pair %s, %.1f-%.1f Mb", sub("chr", "", ST$pair[s]), ST$from_mb[s], ST$to_mb[s]), loci=nrow(q), copies=sum(q$a + q$b), label_A=pc(sum(q$a), sum(q$a + q$b)), places_with_as_few_A=if (s == 0) "" else sprintf("%.1f%%", few(s)), all_three_kept=nrow(h), AAB=sum(h$A == 2), ABB=sum(h$A == 1), scored=nrow(g), on_the_side_of_their_label=pc(sum((g$delta < 0) == (g$label == "A")), nrow(g))) }
cat("\n  1. The sundews in the stretches in which Dionaea's B kept more. If A and B had changed places there: about half as many copies with label A,\n     ABB instead of AAB, or scored genes on the wrong side of their label\n\n"); T1 <- bind_rows(lapply(c(seq_len(nrow(ST)), 0), row1)); pr(T1)

# ---------------- 2. does it matter?
line <- function(what, n, x, n2, x2) tibble(result=what, loci=n, all=x, loci_without=n2, without=x2); aab <- function(s, k, a) { d <- CN[CN$sp == s & CN$A + CN$B == k, ]; e <- d[d$st == 0, ]; line(sprintf("%s: loci with all %d copies that read %s", s, k, if (k == 3) "AAB" else "4A+2B"), nrow(d), pc(sum(d$A == a), nrow(d)), nrow(e), pc(sum(e$A == a), nrow(e))) }
T2 <- bind_rows(lapply(HEX, aab, k=3, a=2), aab("capensis", 6, 4))
if (file.exists("DR/out/DR44_votes.csv")) { V <- rd("DR44_votes.csv"); V$st <- st_of(V$locus); vt <- function(d) if (nrow(d)) paste(sprintf("%.0f", 100*tabulate(d$vote, 3)/nrow(d)), collapse=" / ") else "-"
  for (p in c("A", "Ap", "B", "B apart")) { d <- V[V$part == sub(" apart", "", p), ]; if (p == "B apart") d <- d[d$apart, ]; e <- d[d$st == 0, ]; T2 <- bind_rows(T2, line(sprintf("regia's %s next to Dionaea / core / neither, %%", c(A="A", Ap="A'", B="B", `B apart`="B (A and B apart in the tree)")[[p]]), nrow(d), vt(d), nrow(e), vt(e))) } } else cat("\n  no votes yet (DR44), so only the copies\n")
cat(sprintf("\n  2. The results with all loci and without the %d of %d loci (%s) in these stretches\n\n", sum(W$st > 0), nrow(W), pc(sum(W$st > 0), nrow(W)))); pr(T2)
write_csv(T2, "DR/out/DR53_without_the_stretches.csv"); cat("\n  wrote DR/out/DR53_without_the_stretches.csv\n")
