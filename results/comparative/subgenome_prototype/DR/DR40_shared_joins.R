#!/usr/bin/env Rscript
# ============================================================================
# DR40 -- do regia and the core species share rearrangements? No tree needed
#
# In Nepenthes and in Dionaea every ancestral chromosome is still in one piece.
# In Drosera they were broken and put together anew. A JOIN is a place where
# pieces of two ancestral chromosomes meet. Two species have the same join if
# the same two ancestral chromosomes meet at the same two points. Then it was
# made once, in an ancestor of both.
#
# WHAT IT TELLS   the trees say that regia and the core species share the second
#      A, but that regia's A and B sit next to Dionaea. If so, joins that regia
#      and the core species share must lie on A' in both. Shared joins on A or B
#      would speak against the trees
#
# 1 JOINS     from the blocks of DR02. The point where a block ends is read from
#             the places that its last eight genes have in Nepenthes (0 = one
#             end of the ancestral chromosome, 1 = the other): a line through
#             them, drawn on to the border. Blocks of a few genes that got no
#             label may lie in between
# 2 THE SAME  both points within 5% of the length of the chromosome, and on both
#             sides the same copy (A, A' or B)
# 3 CHANCE    the same broken ends, joined at random: how many joins would two
#             species then have in common?
#
# IN   DR/out/DR02_blocks.csv, DR02_blocks_without_label.csv, DR35_copies.csv
# OUT  DR/out/DR40_joins.csv, DR40_shared_joins.csv
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
options(width=170, dplyr.summarise.inform=FALSE); setwd(Sys.getenv("SUBG_BASE", getwd())); source("DR/phasing_functions.R")
hr <- function(t) cat(sprintf("\n%s\n%s\n%s\n", strrep("=",70), t, strrep("=",70))); pr <- function(d) print(as.data.frame(d), row.names=FALSE)
NEAR <- .05; LAST <- 8L; set.seed(40); core <- c("capensis","binata","paradoxa","scorpioides"); short <- function(g) sub("^[A-Za-z]+_", "", g)

hr("1. JOINS")
C <- read_csv("DR/out/DR35_copies.csv", show_col_types=FALSE)
BL <- bind_rows(read_csv("DR/out/DR02_blocks.csv", show_col_types=FALSE), read_csv("DR/out/DR02_blocks_without_label.csv", show_col_types=FALSE)) %>% arrange(genome, chr, first_mb)
N <- C %>% filter(genome == "Nepenthes_gracilis", chr == home) %>% distinct(locus, .keep_all=TRUE) %>% group_by(chr) %>% arrange(mb, .by_group=TRUE) %>% mutate(p=(row_number() - .5)/n()) %>% ungroup() %>% select(locus, p)
# is every ancestral chromosome whole in Dionaea? the share of each chromosome's genes that come from one ancestral chromosome
w <- C %>% filter(genome == "Dionaea_muscipula") %>% count(chr, home) %>% group_by(chr) %>% summarise(k=max(n)/sum(n)) ; cat(sprintf("  Dionaea: on each of its %d chromosomes %.0f to %.0f%% of the genes come from one ancestral chromosome%s\n\n", nrow(w), 100*min(w$k), 100*max(w$k), if (min(w$k) > .8) ", so it has no joins" else ". *** not whole everywhere: read the rest with care ***"))
K <- C %>% filter(genome %in% DROS) %>% inner_join(N, by="locus"); K$b <- block_of(BL, K$genome, K$chr, K$mb); K <- K[!is.na(K$b) & BL$region[K$b] == K$home, ] %>% arrange(b, mb)
K$copy <- ifelse(K$label == "B", "B", ifelse(is.na(K$lineage), "A?", K$lineage)); K$copy[is.na(K$copy)] <- "?"
end_of <- function(b, right) { k <- K[K$b == b, ]; if (nrow(k) < 3) return(NULL); if (!right) k <- k[rev(seq_len(nrow(k))), ]; k <- tail(k, LAST); y <- k$p; x <- seq_along(y); q <- combn(x, 2)     # now the border is behind the last row
  up <- median((y[q[2,]] - y[q[1,]])/(q[2,] - q[1,])); e <- median(y - up*x) + up*(length(y) + .5); data.frame(p=min(max(e, 0, min(y) - abs(up)), 1, max(y) + abs(up)), copy=names(sort(-table(k$copy)))[1]) }
J <- bind_rows(lapply(split(seq_len(nrow(BL)), paste(BL$genome, BL$chr)), function(i) { out <- NULL; if (length(i) < 2) return(NULL)
  for (s in seq_len(length(i) - 1)) for (e in (s + 1):length(i)) { if (e > s + 1 && any(BL$label[i[(s+1):(e-1)]] != "none")) break; if (BL$label[i[s]] == "none" && e > s + 1 || BL$label[i[e]] == "none" && e > s + 1) next
    a <- end_of(i[s], TRUE); b <- end_of(i[e], FALSE); if (is.null(a) || is.null(b)) next; if (BL$region[i[s]] == BL$region[i[e]] && BL$label[i[s]] == BL$label[i[e]]) next
    x <- data.frame(species=short(BL$genome[i[s]]), chr=BL$chr[i[s]], mb=(BL$last_mb[i[s]] + BL$first_mb[i[e]])/2, r1=BL$region[i[s]], p1=a$p, c1=a$copy, r2=BL$region[i[e]], p2=b$p, c2=b$copy)
    if (x$r1 > x$r2 || x$r1 == x$r2 && x$p1 > x$p2) x <- x %>% transmute(species, chr, mb, r1_=r2, p1_=p2, c1_=c2, r2=r1, p2=p1, c2=c1) %>% rename(r1=r1_, p1=p1_, c1=c1_)
    out <- rbind(out, x) }; out }))
show <- function(x) gsub("Ap", "A'", x); J$copies <- show(ifelse(J$c1 == J$c2, J$c1, paste(J$c1, J$c2, sep="|"))); J$join <- sprintf("%s at %.2f + %s at %.2f", sub("_.*", "", J$r1), J$p1, sub("_.*", "", J$r2), J$p2)
J <- J %>% distinct(species, chr, r1, r2, round(p1, 3), round(p2, 3), .keep_all=TRUE) %>% select(species, chr, mb, r1, p1, c1, r2, p2, c2, copies, join); write_csv(J, "DR/out/DR40_joins.csv")
pr(J %>% group_by(species) %>% summarise(joins=n(), `both sides A`=sum(copies == "A"), `both A'`=sum(copies == "A'"), `both B`=sum(copies == "B"), mixed=sum(grepl("|", copies, fixed=TRUE) & !grepl("?", copies, fixed=TRUE))))

hr("2. WHO SHARES JOINS?")
fits <- function(a, b) outer(a, b, function(a, b) a == b | a == "?" | b == "?" | a == "A?" & b %in% c("A","Ap") | b == "A?" & a %in% c("A","Ap"))                          # a copy without a name can be any
by_place <- function(a, b) abs(outer(a, b, "-")) <= NEAR
same <- function(X, Y, copies=TRUE) { r <- outer(X$r1, Y$r1, "==") & outer(X$r2, Y$r2, "=="); a <- by_place(X$p1, Y$p1) & by_place(X$p2, Y$p2); b <- X$r1 == X$r2 & by_place(X$p1, Y$p2) & by_place(X$p2, Y$p1)     # b: two copies of one ancestral chromosome meet, either way round
  if (copies) { a <- a & fits(X$c1, Y$c1) & fits(X$c2, Y$c2); b <- b & fits(X$c1, Y$c2) & fits(X$c2, Y$c1) }; r & (a | b) }
count_ <- function(X, Y, ...) if (!nrow(X) || !nrow(Y)) 0 else sum(rowSums(same(X, Y, ...)) > 0)
# the ends of X, each with its copy, joined at random
by_chance <- function(X, Y, n) { e <- data.frame(r=c(X$r1, X$r2), p=c(X$p1, X$p2), c=c(X$c1, X$c2)); k <- nrow(X); vapply(seq_len(n), function(i) { a <- e[sample(2*k), ]; b <- a[k + 1:k, ]; a <- a[1:k, ]; s <- a$r > b$r; u <- a; u[s, ] <- b[s, ]; v <- b; v[s, ] <- a[s, ]; count_(data.frame(r1=u$r, p1=u$p, c1=u$c, r2=v$r, p2=v$p, c2=v$c), Y) }, 0) }
S <- c("regia", core); PP <- bind_rows(lapply(combn(S, 2, simplify=FALSE), function(q) { X <- J[J$species == q[1], ]; Y <- J[J$species == q[2], ]; if (!nrow(X) || !nrow(Y)) return(NULL); k <- count_(X, Y); z <- by_chance(X, Y, 499); data.frame(pair=paste(q, collapse="-"), joins=nrow(X), shared=k, `by chance`=round(mean(z), 1), p=(1 + sum(z >= k))/500, check.names=FALSE) }))
cat("  joins of the first species that the second one has too, and how many there would be if the same ends were joined at random:\n\n"); pr(PP)
X <- J[J$species == "regia", ]; Y <- J[J$species %in% core, ]; k <- count_(X, Y); z <- by_chance(X, Y, 999)
cat(sprintf("\n  regia against the four core species together: %d of its %d joins are shared. By chance %.1f, p = %.3f\n", k, nrow(X), mean(z), (1 + sum(z >= k))/1000))
who <- function(o, rows) { T_ <- X[rows, ] %>% transmute(join, `on regia's`=sprintf("%s, %.0f Mb", sub("_.*", "", chr), mb), regia=copies); for (s in core) T_[[s]] <- vapply(rows, function(i) { y <- Y[o[i, ] & Y$species == s, ]; if (!nrow(y)) "-" else paste(sort(unique(y$copies)), collapse=" and ") }, ""); T_ }
if (nrow(X) && nrow(Y)) { o <- same(X, Y); r <- which(rowSums(o) > 0); if (length(r)) { cat("\n  these joins, and the copy that carries them (A' = both sides are A'):\n\n"); pr(who(o, r)); write_csv(who(o, r), "DR/out/DR40_shared_joins.csv") }
  o <- same(X, Y, FALSE); r <- setdiff(which(rowSums(o) > 0), r); if (length(r)) { cat("\n  the same place, but on another copy (chance, or a wrong name):\n\n"); pr(who(o, r)) } }
cat("\n  wrote DR/out/DR40_joins.csv\n")
