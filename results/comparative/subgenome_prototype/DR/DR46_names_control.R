#!/usr/bin/env Rscript
# ============================================================================
# DR46 -- does regia's A' sit with the core species' A' only because of the names?
#
# The worry (Aaryan): we named regia's two A copies, and the names could make the
# match. So the names are made again, in three ways, and the same trees are read:
#   at random      every block of regia is called A or A' by a coin, 1,000 times
#   other genes    the loci are split in two halves. One half makes all the names,
#                  by the rules of DR35. Only the other half is counted, which had
#                  no say in them. Then the halves change places
#   as used        the names of DR35, from all loci
# What is counted: loci where regia and a core species both kept two A copies.
# In the gene tree, who pairs with whom?
#   matched        A with A, and A' with A'
#   crosswise      A with A', and A' with A
#   own two        the two copies of one plant sit together. Needs no names
# If the names made the match, "other genes" would look like "at random".
# The names of the core species lean on regia's names. So once more, with Dionaea's A alone
# naming both, regia's copies and the two lineages of the core species (printed only).
#
# The rules of DR35, for the names: regia's A is the copy nearer to Dionaea's A
# (block by block; two blocks that share loci are different copies). The core
# species' A is the lineage on the side of regia's A and Dionaea's A (one choice
# per ancestral chromosome). That the core species have two lineages, and which
# block carries which, comes from the core species alone.
#
# IN   DR/out/DR35_copies.csv, DR34_distances.csv, DR02_blocks.csv
# OUT  DR/out/DR46_names.csv, DR/fig/trees/9_names_from_other_genes.png
# RUN  Rscript DR/DR46_names_control.R        under a minute
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
options(width=170, dplyr.summarise.inform=FALSE); setwd(Sys.getenv("SUBG_BASE", getwd())); source("DR/phasing_functions.R"); dir.create("DR/fig/trees", showWarnings=FALSE, recursive=TRUE); set.seed(46)
pr <- function(d) print(as.data.frame(d), row.names=FALSE); CORE <- c("Drosera_capensis","Drosera_binata","Drosera_paradoxa","Drosera_scorpioides"); TIE <- 5e-4; NOTE <- Sys.getenv("FIG_NOTE")
C <- read_csv("DR/out/DR35_copies.csv", show_col_types=FALSE) %>% filter(!is.na(unit)); BLK <- read_csv("DR/out/DR02_blocks.csv", show_col_types=FALSE); D <- read_csv("DR/out/DR34_distances.csv", show_col_types=FALSE)
E <- bind_rows(D, D %>% rename(a=b, b=a)) %>% inner_join(C %>% select(locus, a=tip, ua=unit), by=c("locus","a")) %>% inner_join(C %>% select(locus, b=tip, ub=unit), by=c("locus","b"))
OUT <- E %>% filter(ub == "Nepenthes" | grepl("_B$", ub)) %>% group_by(locus, a) %>% summarise(o=mean(d)) %>% ungroup()                              # mean distance to the outgroups, so that a fast copy does not count as far
KR <- C %>% filter(unit == "regia_A") %>% mutate(piece=paste(home, chr, block_of(BLK, genome, chr, mb), sep="|")) %>% select(locus, tip, home, piece, used=lineage)
KD <- C %>% filter(unit == "Dionaea_A") %>% transmute(locus, tip, home, piece=paste(home, chr, sep="|")); LN <- C %>% filter(genome %in% CORE, label == "A", !is.na(lineage)) %>% transmute(locus, tip, genome, s=ifelse(lineage == "A", 1, -1))

# ---- the votes behind the names (as in DR35)
side_of <- function(Z) E %>% inner_join(Z, by=c("locus", a="tip")) %>% inner_join(LN, by=c("locus", b="tip")) %>% inner_join(OUT, by=c("locus", b="a")) %>% group_by(locus, a, home, piece, s) %>% summarise(q=mean(d - o)) %>% ungroup() %>% pivot_wider(names_from=s, values_from=q) %>% filter(!is.na(`1`), !is.na(`-1`), abs(`1` - `-1`) > TIE) %>% transmute(locus, home, piece, v=ifelse(`1` < `-1`, 1, -1))
VR <- side_of(KR %>% select(-used)); VD <- side_of(KD)                                                                                            # +1: nearer to the lineage called A now, -1: to the one called A'
RD <- E %>% filter(ua == "regia_A", ub == "Dionaea_A") %>% inner_join(OUT, by=c("locus","a")) %>% transmute(locus, tip=a, q=d - o) %>% inner_join(KR %>% select(locus, tip, home, piece), by=c("locus","tip")) %>% group_by(locus) %>% filter(n_distinct(piece) >= 2, max(q) - min(q) > TIE) %>% mutate(v=ifelse(q < min(q) + TIE, 1, ifelse(q > max(q) - TIE, -1, 0))) %>% ungroup() %>% filter(v != 0) %>% select(locus, home, piece, v)
two_sides <- function(W, pull, tries=60) { n <- nrow(W) + 1; W <- rbind(cbind(W, pull), c(pull, 0)); diag(W) <- 0; best <- NULL; top <- -Inf
  for (t in 0:tries) { s <- if (t == 0) ifelse(eigen(W, symmetric=TRUE)$vectors[,1] >= 0, 1, -1) else sample(c(-1,1), n, TRUE); repeat { g <- s*drop(W %*% s); i <- which.min(g); if (g[i] >= 0) break; s[i] <- -s[i] }; v <- sum(W*outer(s, s)); if (v > top + 1e-9) { top <- v; best <- s } }
  (best*best[n])[-n] }
names_from <- function(loci) { regia <- NULL                                                                                                      # all names again, from the votes of these loci only
  for (h in unique(KR$home)) { k <- KR[KR$home == h, ]; ids <- sort(unique(k$piece)); W <- matrix(0, length(ids), length(ids)); x <- k %>% select(locus, piece) %>% inner_join(k %>% select(locus, q=piece), by="locus", relationship="many-to-many") %>% filter(piece < q) %>% count(piece, q)
    if (nrow(x)) { i <- match(x$piece, ids); j <- match(x$q, ids); W[cbind(i, j)] <- -x$n; W[cbind(j, i)] <- -x$n }
    y <- RD %>% filter(home == h, locus %in% loci) %>% group_by(piece) %>% summarise(v=sum(v)); p <- y$v[match(ids, y$piece)]; p[is.na(p)] <- 0; regia <- c(regia, setNames(ifelse(two_sides(W, p) > 0, 1, -1), ids)) }
  z <- bind_rows(VR %>% transmute(home, locus, v=v*regia[piece]), VD %>% select(home, locus, v)) %>% filter(locus %in% loci) %>% group_by(home) %>% summarise(m=sign(sum(v))); list(regia=regia, core=setNames(z$m, z$home)) }      # core -1: A and A' of the core species change names on this ancestral chromosome

# ---- who pairs with whom? One answer per locus, no names needed yet
PA <- KR %>% distinct(locus, home, piece) %>% group_by(locus) %>% filter(n() == 2) %>% arrange(locus, piece) %>% summarise(home=home[1], p1=piece[1], p2=piece[2]) %>% ungroup()
RC <- E %>% filter(ua == "regia_A") %>% inner_join(KR %>% select(locus, a=tip, piece), by=c("locus","a")) %>% inner_join(LN, by=c("locus", b="tip")) %>% group_by(locus, genome, piece, s) %>% summarise(d=mean(d)) %>% ungroup()
RR <- E %>% filter(ua == "regia_A", ub == "regia_A") %>% inner_join(KR %>% select(locus, a=tip, pa=piece), by=c("locus","a")) %>% inner_join(KR %>% select(locus, b=tip, pb=piece), by=c("locus","b")) %>% filter(pa != pb) %>% group_by(locus) %>% summarise(rr=mean(d))
CC <- E %>% inner_join(LN, by=c("locus", a="tip")) %>% inner_join(LN, by=c("locus", b="tip", "genome"), suffix=c("a","b")) %>% filter(sa == 1, sb == -1) %>% group_by(locus, genome) %>% summarise(cc=mean(d)) %>% ungroup()
get <- function(l, g, p, side) RC$d[match(paste(l, g, p, side), paste(RC$locus, RC$genome, RC$piece, RC$s))]
Q <- PA %>% inner_join(RR, by="locus") %>% inner_join(CC, by="locus", relationship="one-to-many") %>% mutate(s1=get(locus, genome, p1, 1) + get(locus, genome, p2, -1), s2=get(locus, genome, p1, -1) + get(locus, genome, p2, 1), s3=rr + cc) %>% filter(!is.na(s1 + s2)) %>% mutate(m=pmin(s1, s2, s3), n=(s1 < m + TIE) + (s2 < m + TIE) + (s3 < m + TIE)) %>% filter(n == 1) %>% mutate(way=ifelse(s1 == m, 1L, ifelse(s2 == m, 2L, 3L)))
Q <- Q %>% count(locus, home, p1, p2, way) %>% group_by(locus) %>% filter(n == max(n)) %>% filter(n() == 1) %>% ungroup()                      # 1: the first copy with the lineage called A now, the second with A'. 2: the other way round. 3: own two
read_as <- function(q, nm) { a <- nm$regia[q$p1]; b <- nm$regia[q$p2]; f <- nm$core[q$home]; ifelse(q$way == 3, "own two", ifelse(is.na(f) | f == 0 | a == b, NA, ifelse((q$way == 1) == (a*f > 0), "matched", "crosswise"))) }
KEY <- c("matched","crosswise","own two"); share <- function(x) { x <- x[!is.na(x)]; tabulate(match(x, KEY), 3) }

all_ <- sort(unique(KR$locus)); one <- all_[c(TRUE, FALSE)]; used <- names_from(all_)
now <- KR %>% distinct(piece, used) %>% filter(!is.na(used)); same <- mean(ifelse(used$regia[now$piece] > 0, "A", "Ap") == now$used); if (same < .95 || any(used$core < 0)) cat(sprintf("  *** the names made here differ from those of DR35: regia's blocks %.0f%% the same, core species turned on %d ancestral chromosomes ***\n", 100*same, sum(used$core < 0)))
n1 <- names_from(one); n2 <- names_from(setdiff(all_, one)); other <- c(read_as(Q[!Q$locus %in% one, ], n1), read_as(Q[Q$locus %in% one, ], n2))
RND <- t(replicate(1000, { r <- used; r$regia[] <- sample(c(-1, 1), length(r$regia), TRUE); k <- share(read_as(Q, r)[Q$way < 3]); own <- mean(Q$way == 3); if (sum(k) == 0) rep(NA, 3) else c((1 - own)*k[1:2]/sum(k), own) })); RND <- RND[!is.na(RND[,1]), ]
T_ <- rbind(random=colMeans(RND), other=share(other)/sum(share(other)), used=share(read_as(Q, used))/sum(share(read_as(Q, used)))); N <- c(NA, sum(share(other)), sum(share(read_as(Q, used)))); k <- share(other)
bt <- binom.test(k[1], k[1] + k[2])
cat("\n  REGIA'S TWO A COPIES AND A CORE SPECIES' TWO: WHO PAIRS WITH WHOM?\n  the same gene trees, read with names from three sources\n\n")
pr(data.frame(`names made`=c("at random, block by block","from the other half of the loci","as used, from all loci"), loci=c(nrow(Q), N[2], N[3]), `A-A, A'-A' %`=round(100*T_[,1]), `crosswise %`=round(100*T_[,2]), `own two %`=round(100*T_[,3]), check.names=FALSE))
cat(sprintf("\n  names from the other half: %d matched, %d crosswise. Matched among these: %.0f%% (%.0f to %.0f). If the names made the match: 50%%. p = %.0e\n", k[1], k[2], 100*bt$estimate, 100*bt$conf.int[1], 100*bt$conf.int[2], bt$p.value))
# ---- who names the two lineages of the core species? regia's copies and Dionaea's A vote on every ancestral chromosome. And if Dionaea's A does it alone?
by_ <- function(V) V %>% group_by(home) %>% summarise(loci=n_distinct(locus), a=100*mean(v > 0)) %>% ungroup(); n0 <- by_(bind_rows(VR %>% mutate(v=v*used$regia[piece]), VD)); n1_ <- by_(VR %>% mutate(v=v*used$regia[piece])); n2_ <- by_(VD); g_ <- function(x, w) x[[w]][match(n0$home, x$home)]
cat("\n  THE NAMES OF THE CORE SPECIES' TWO LINEAGES: votes for the one that is called A, on each ancestral chromosome\n\n"); pr(data.frame(chromosome=n0$home, loci=n0$loci, `all votes %`=round(n0$a), `regia: loci`=g_(n1_, "loci"), `%`=round(g_(n1_, "a")), `Dionaea: loci`=g_(n2_, "loci"), `% `=round(g_(n2_, "a")), check.names=FALSE))
alone <- function(loci) { n <- names_from(loci); z <- VD %>% filter(locus %in% loci) %>% group_by(home) %>% summarise(m=sign(sum(v))); n$core <- setNames(z$m, z$home); n }
a1 <- alone(one); a2 <- alone(setdiff(all_, one)); dio <- share(c(read_as(Q[!Q$locus %in% one, ], a1), read_as(Q[Q$locus %in% one, ], a2))); same_ <- 100*mean(n1$regia == n2$regia)
cat(sprintf("\n  Dionaea's A alone gives the same name on %d of %d chromosomes. Labels of regia's blocks from the two halves of the loci: the same for %.0f%%\n  who pairs with whom, all names from Dionaea's A in the other half of the loci: A with A %.1f%%, crosswise %.1f%%, own two %.1f%% (%d loci)\n", sum(g_(n2_, "a") > 50, na.rm=TRUE), nrow(n0), same_, 100*dio[1]/sum(dio), 100*dio[2]/sum(dio), 100*dio[3]/sum(dio), sum(dio)))
write_csv(data.frame(names=c(rownames(T_), "dionaea"), loci=c(nrow(Q), N[2], N[3], sum(dio)), matched=c(T_[,1], dio[1]/sum(dio)), crosswise=c(T_[,2], dio[2]/sum(dio)), own_two=c(T_[,3], dio[3]/sum(dio))), "DR/out/DR46_names.csv")

# ---- the figure
INK <- "#262624"; SUB <- "#66645F"; CA <- "#1D9E75"; CP <- "#86CDB2"; COL <- c("#2F6B57", "#C9C6BD", "#E9E7E1"); W <- 10.4; H <- 4.55
png("DR/fig/trees/9_names_from_other_genes.png", width=W*160, height=H*160, res=160, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK); plot(NA, xlim=c(0, W), ylim=c(H, 0), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i")
tx <- function(x, y, s, col=INK, cex=.85, adj=0, ...) text(x, y, s, col=col, cex=cex, adj=c(adj, .5), ...)
tx(.25, .32, "Do the names make the match?", cex=1.25, font=2); tx(.25, .64, sprintf("regia and a core species, both with two A copies: %s genes. Who sits with whom in the gene tree?", format(nrow(Q), big.mark=",")), SUB, .82); if (nzchar(NOTE)) tx(W - .2, .32, NOTE, "#B3261E", .85, 1, font=2)
# three small trees: matched, crosswise, own two together
tree <- function(x, y, tips, cols) { h <- .15; yy <- y + h*(0:3); segments(x, mean(yy[2:3]), x + .16, mean(yy[2:3]), lwd=1.4); for (k in c(1, 3)) { ym <- mean(yy[k:(k+1)]); segments(x + .16, mean(yy[2:3]), x + .16, ym, lwd=1.4); segments(x + .16, ym, x + .36, ym, lwd=1.4); segments(x + .36, yy[k], x + .36, yy[k+1], lwd=1.4); segments(x + .36, yy[k:(k+1)], x + .54, yy[k:(k+1)], lwd=1.4) }
  for (k in 1:4) { rect(x + .59, yy[k] - .05, x + .69, yy[k] + .05, col=cols[k], border=NA); tx(x + .75, yy[k], tips[k], cex=.66) } }
x0 <- 3.05; x1 <- W - .35; X <- function(s) x0 + (x1 - x0)*s; tl <- c(x0, x0 + 2.52, x0 + 4.98)
tree(tl[1], 1.08, c("regia A","core A","regia A\u2032","core A\u2032"), c(CA, CA, CP, CP)); tree(tl[2], 1.08, c("regia A","core A\u2032","regia A\u2032","core A"), c(CA, CP, CP, CA)); tree(tl[3], 1.08, c("regia A","regia A\u2032","core A","core A\u2032"), c(CA, CP, CA, CP))
for (j in 1:3) { rect(tl[j], 1.74, tl[j] + .15, 1.87, col=COL[j], border=if (j == 3) "#C9C6BD" else NA); tx(tl[j] + .22, 1.805, c("the names match","crosswise","each plant's own two")[j], cex=.8) }
lab <- list(c("Names at random","each block by a coin, mean of 1,000"), c("Names from other genes","one half names, the other half is counted"), c("Names as used","from all genes")); yb <- c(2.42, 3.12, 3.82)
for (r in 1:3) { s <- c(0, cumsum(T_[r, ])); tx(.25, yb[r] - .09, lab[[r]][1], cex=.92, font=2); tx(.25, yb[r] + .13, lab[[r]][2], SUB, .7); for (j in 1:3) { rect(X(s[j]), yb[r] - .22, X(s[j+1]), yb[r] + .22, col=COL[j], border="white", lwd=1.5); tx(X((s[j] + s[j+1])/2), yb[r], sprintf("%.0f%%", 100*T_[r, j]), if (j == 1) "white" else INK, .95, .5, font=2) } }
tx(x0, 4.24, "If the names made the match, the second bar would look like the first.", SUB, .8); invisible(dev.off()); cat("\n  wrote DR/out/DR46_names.csv, DR/fig/trees/9_names_from_other_genes.png\n")
