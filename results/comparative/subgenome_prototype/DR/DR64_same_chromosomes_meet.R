#!/usr/bin/env Rscript
# DR64 -- the same chromosomes meet in two species: is it the same rearrangement?
#
# In the riparian regia and the core species often show the same two colours side by side. That
# is one rearrangement only if three things are the same: the two ancestral chromosomes, the
# subgenome on either side, and the two break points. DR40 asked for all three (break points
# within 5% of the chromosome) and found none that regia shares. Here are the near misses: the
# first two things are the same, and how far apart are the break points?
#
# A break point is a place on the ancestral chromosome, 0 = one end, 100 = the other
#
# IN   DR/out/DR40_joins.csv
# OUT  DR/out/DR64_same_chromosomes_meet.csv
# RUN  Rscript DR/DR64_same_chromosomes_meet.R (a few seconds)
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr) }); options(width=220); setwd(Sys.getenv("SUBG_BASE", getwd())); set.seed(64)
J <- as.data.frame(read_csv("DR/out/DR40_joins.csv", show_col_types=FALSE)); CORE <- c("capensis","binata","paradoxa","scorpioides"); ROUNDS <- 2000
J$u1 <- paste0(sub("\\D*(\\d+).*", "\\1", J$r1), "-", sub("Ap", "A'", J$c1)); J$u2 <- paste0(sub("\\D*(\\d+).*", "\\1", J$r2), "-", sub("Ap", "A'", J$c2)); s <- J$u1 > J$u2; J[s, c("u1","p1","u2","p2")] <- J[s, c("u2","p2","u1","p1")]; J$what <- paste(J$u1, "+", J$u2); J$chrom <- sub("\\D*(\\d+).*", "\\1", J$chr)
J <- J[!grepl("?", J$what, fixed=TRUE), ]; at <- function(p, q) sprintf("%.0f + %.0f", 100*p, 100*q)
# how far apart are two joins of the same two pieces? The larger of the two distances. Where both pieces are the same (two parts of one subgenome's chromosome) either way round
far <- function(a, b) { d <- pmax(abs(a$p1 - b$p1), abs(a$p2 - b$p2)); if (a$u1 == a$u2) d <- pmin(d, pmax(abs(a$p1 - b$p2), abs(a$p2 - b$p1))); 100*d }
best <- function(a, sp) { b <- J[J$species == sp & J$what == a$what, ]; if (!nrow(b)) return(NULL); d <- far(a, b); i <- which.min(d); data.frame(cell=sprintf("chr%s: %s", b$chrom[i], at(b$p1[i], b$p2[i])), d=d[i]) }
R <- J[J$species == "regia", ]; R <- R[order(R$what), ]
cat(sprintf("\n  regia has %d joins with a subgenome on both sides. Which of them bring the same two pieces together as a join in a core species?\n  break points in %% of the ancestral chromosome, * = all three things are the same (within 5%%)\n\n", nrow(R)))
OUT <- bind_rows(lapply(seq_len(nrow(R)), function(i) { x <- data.frame(regia=paste0("chr", R$chrom[i]), pieces=R$what[i], `break points`=at(R$p1[i], R$p2[i]), check.names=FALSE); for (s in CORE) { b <- best(R[i, ], s); x[[s]] <- if (is.null(b)) "-" else paste0(b$cell, if (b$d <= 5) " *" else "") }; x$closest <- suppressWarnings(min(vapply(CORE, function(s) { b <- best(R[i, ], s); if (is.null(b)) Inf else b$d }, 0))); x }))
print(OUT %>% filter(is.finite(closest)) %>% mutate(closest=sprintf("%.0f", closest)) %>% rename(`closest, %`=closest), row.names=FALSE, right=FALSE); write_csv(OUT, "DR/out/DR64_same_chromosomes_meet.csv")
# the same pieces by chance: regia's ends, joined at random
K <- unique(J$what[J$species %in% CORE]); n <- sum(R$what %in% K); e <- c(R$u1, R$u2); by_chance <- replicate(ROUNDS, { v <- matrix(sample(e), 2); sum(paste(pmin(v[1, ], v[2, ]), "+", pmax(v[1, ], v[2, ])) %in% K) })
cat(sprintf("\n  the same two pieces: %d of regia's %d joins. If its broken ends were joined at random: %.1f (%.0f to %.0f), p = %.2f\n", n, nrow(R), mean(by_chance), quantile(by_chance, .025), quantile(by_chance, .975), (1 + sum(by_chance >= n))/(ROUNDS + 1)))
three <- c("regia","paradoxa","scorpioides"); two <- c("binata","capensis"); W <- Reduce(intersect, lapply(three, function(s) unique(J$what[J$species == s]))); W2 <- setdiff(W, J$what[J$species %in% two])
cat(sprintf("\n  the same two pieces in regia, paradoxa and scorpioides: %s\n  and not in binata or capensis: %s\n", if (length(W)) paste(W, collapse=", ") else "none", if (length(W2)) paste(W2, collapse=", ") else "none"))
P <- J[J$species == "paradoxa", ]; S <- J[J$species == "scorpioides", ]; same <- P[vapply(seq_len(nrow(P)), function(i) { b <- S[S$what == P$what[i], ]; nrow(b) > 0 && min(far(P[i, ], b)) <= 5 }, NA), ]; lone <- same[!same$what %in% J$what[J$species %in% two], ]
cat(sprintf("  paradoxa and scorpioides share %d joins with the same break points, %d of them bring pieces together that never meet in binata or capensis%s\n", nrow(same), nrow(lone), if (nrow(lone)) paste0(": ", paste(sprintf("%s (paradoxa chr%s, %s)", lone$what, lone$chrom, at(lone$p1, lone$p2)), collapse="; ")) else ""))
