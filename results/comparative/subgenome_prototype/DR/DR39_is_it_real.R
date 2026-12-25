#!/usr/bin/env Rscript
# ============================================================================
# DR39 -- two results that speed could fake, put to the test
#
# 1 regia's A' sits next to the core species' A' (one second A for all Drosera)
# 2 regia sits next to Dionaea, not next to the core species, in A and in B
#
# A tree can put two copies together only because both changed a lot (long
# branches attract each other). Such a result grows with the speed of the
# locus. A real one is there at slow loci too, and is clearer the longer the
# alignment. How fast a locus is, is read from the distances between the core
# species, far away from the branches in question. (Distances to the outside
# would not do: they depend on who is next to whom.)
#
# At every locus the gene tree joins four copies in one of three ways. With no
# signal each way comes up at one locus in three (33%).
#
# IN   DR/out/DR35_copies.csv, DR/out/DR34_distances.csv, DR/tree/all_copies.tsv
# OUT  DR/out/DR39_is_it_real.csv
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
options(width=170, dplyr.summarise.inform=FALSE); setwd(Sys.getenv("SUBG_BASE", getwd()))
hr <- function(t) cat(sprintf("\n%s\n%s\n%s\n", strrep("=",70), t, strrep("=",70))); pr <- function(d) print(as.data.frame(d), row.names=FALSE)
core <- c("capensis","binata","paradoxa","scorpioides"); TIE <- 5e-4
C <- read_csv("DR/out/DR35_copies.csv", show_col_types=FALSE) %>% filter(!is.na(sub)) %>% select(locus, tip, sub, home); LEN <- read_tsv("DR/tree/all_copies.tsv", show_col_types=FALSE) %>% select(locus, codons)
D <- read_csv("DR/out/DR34_distances.csv", show_col_types=FALSE); E <- bind_rows(D, D %>% rename(a=b, b=a)) %>% inner_join(C %>% select(locus, a=tip, sa=sub), by=c("locus","a")) %>% inner_join(C %>% select(locus, b=tip, sb=sub), by=c("locus","b"))
# distance between two units at a locus (mean over the copies: capensis has twins)
W <- E %>% group_by(locus, sa, sb) %>% summarise(d=mean(d)) %>% ungroup(); key <- paste(W$locus, W$sa, W$sb); dd <- function(l, a, b) W$d[match(paste(l, a, b), key)]
bt <- function(k, n) if (n < 5) "" else { q <- 100*binom.test(k, n)$conf.int; sprintf("%.0f to %.0f", q[1], q[2]) }
mean_ <- function(m) { v <- rowMeans(m, na.rm=TRUE); v[!is.finite(v)] <- NA; v }

# which way do four copies pair? 1 = (w x)(y z), 2 = (w y)(x z), 3 = (w z)(x y), NA = no way or a tie
pairing <- function(l, w, x, y, z) { s <- cbind(dd(l, w, x) + dd(l, y, z), dd(l, w, y) + dd(l, x, z), dd(l, w, z) + dd(l, x, y)); m <- pmin(s[,1], s[,2], s[,3]); n <- rowSums(s < m + TIE); r <- max.col(-s, ties.method="first"); ifelse(is.na(n) | n != 1, NA, r) }
L <- sort(unique(C$locus)); HOME <- C$home[match(L, C$locus)]; COD <- LEN$codons[match(L, LEN$locus)]
# one answer per locus: the way that most of its species combinations give
vote <- function(X) { X <- X[!is.na(X$r), ]; if (!nrow(X)) return(X); X %>% count(locus, r) %>% group_by(locus) %>% filter(n == max(n)) %>% filter(n() == 1) %>% ungroup() }
sumup <- function(V, ways) { n <- nrow(V); k <- tabulate(V$r, 3); data.frame(loci=n, a=round(100*k[1]/n), b=round(100*k[2]/n), c=round(100*k[3]/n), r=bt(k[1], n)) %>% setNames(c("loci", paste0(ways, " %"), "95% range of the first")) }
# the same, for the loci split into three equal parts by x
thirds <- function(V, ways, x, parts) { x <- x[match(V$locus, L)]; V <- V[!is.na(x), ]; x <- x[!is.na(x)]; if (nrow(V) < 60) return(cat("  too few loci\n")); g <- cut(rank(x, ties.method="first")/length(x), c(0, 1/3, 2/3, 1), labels=parts); pr(bind_rows(lapply(parts, function(p) cbind(part=p, sumup(V[g == p, ], ways))))) }
# how far two core species are from each other within a subgenome, over the usual distance of those two (log2)
within <- function(l) mean_(apply(combn(core, 2), 2, function(q) { d <- dd(L, paste0(q[1], "_", l), paste0(q[2], "_", l)); log2(pmax(d, 1e-3)/median(d, na.rm=TRUE)) }))
LONG <- c("short alignments","middle","long alignments")

hr("1. IS THE SECOND A SHARED?")
cat("  how fast is A' against A, in the same species at the same locus? (distance to Nepenthes and the B copies, A' over A)\n\n")
out <- function(u) mean_(cbind(dd(L, u, "Nepenthes"), dd(L, u, "Dionaea_B"), dd(L, u, "regia_B")))
pr(bind_rows(lapply(c("regia", core), function(s) { x <- out(paste0(s, "_Ap"))/out(paste0(s, "_A")); x <- x[is.finite(x)]; data.frame(species=s, loci=length(x), `A' over A`=round(median(x), 3), `A' is the faster one at %`=round(100*mean(x > 1)), check.names=FALSE) })))
V1 <- vote(bind_rows(lapply(core, function(s) data.frame(locus=L, r=pairing(L, "regia_A", paste0(s, "_A"), paste0(s, "_Ap"), "regia_Ap")))))              # 1: A with A and A' with A'. 2: crosswise. 3: regia's two together
ways <- c("A-A, A'-A'", "crosswise", "each species' own two"); fast <- mean_(cbind(within("A"), within("Ap")))
cat("\n  regia's two A copies and a core species' two: who pairs with whom? If each had made its own second A, the last way would lead\n\n"); pr(sumup(V1, ways))
cat("\n  by the speed of the locus:\n\n"); thirds(V1, ways, fast, c("slow loci","middle","fast loci"))
cat("\n  by the speed of A' against A at the locus:\n\n"); thirds(V1, ways, within("Ap") - within("A"), c("A' slower","alike","A' faster"))
cat("\n  by the length of the alignment:\n\n"); thirds(V1, ways, COD, LONG)
cat("\n  by ancestral chromosome:\n\n"); pr(bind_rows(lapply(sort(unique(HOME[!is.na(HOME)])), function(h) { v <- V1[V1$locus %in% L[HOME %in% h], ]; if (nrow(v) < 5) NULL else cbind(chromosome=h, sumup(v, ways)) })))

hr("2. IS REGIA NEXT TO DIONAEA?")
res <- list(V1 %>% mutate(test="regia and core, two A copies each")); ways <- c("regia-Dionaea", "regia-core", "Dionaea-core")
for (l in c("A","B")) { o <- if (l == "A") c("Dionaea_B","Nepenthes","regia_B") else c("regia_Ap","Nepenthes","regia_A"); u <- function(s) paste0(s, "_", l)
  V <- vote(bind_rows(lapply(core, function(s) bind_rows(lapply(o, function(z) data.frame(locus=L, r=pairing(L, u("regia"), u("Dionaea"), u(s), z)))))))
  far <- function(s) mean_(vapply(o, function(z) dd(L, u(s), z), numeric(length(L)))); x <- mean_(vapply(core, far, numeric(length(L))))/((far("regia") + far("Dionaea"))/2)
  cat(sprintf("\n  %s: the core species are %.0f%% further from the outside than regia and Dionaea (median)\n\n", l, 100*(median(x, na.rm=TRUE) - 1))); pr(sumup(V, ways))
  cat("\n  by the speed of the locus in the core species:\n\n"); thirds(V, ways, within(l), c("slow loci","middle","fast loci")); cat("\n  by the length of the alignment:\n\n"); thirds(V, ways, COD, LONG); res[[length(res)+1]] <- V %>% mutate(test=paste("regia, Dionaea, core in", l)) }
write_csv(bind_rows(res), "DR/out/DR39_is_it_real.csv"); cat("\n  wrote DR/out/DR39_is_it_real.csv\n")
