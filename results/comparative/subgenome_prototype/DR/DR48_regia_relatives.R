#!/usr/bin/env Rscript
# ============================================================================
# DR48 -- two figures from the votes of DR44 (one per gene, from its gene tree)
#
# 10  for the text: who is the closest relative of regia's A, A' and B? A plain
#     split with slow sorting gives one winner and two equal losers. Two winners
#     mean two sources. For A' Dionaea's A stands in: Dionaea has no A'
# 11  for the supplement: which history gives the shares of regia's B? Next to the
#     real ones those of made-up genomes with a known history (DR45), once with
#     all genes and once with only the trees that keep A and B apart. The second
#     column is needed: where Dionaea's A has overwritten a part of its B, all genes
#     together look like a mix, and only there they do not
#
# IN   DR/out/DR44_votes.csv, DR45_votes.csv
# OUT  DR/fig/trees/10_regia_closest_relatives.png, 11_which_history.png
# RUN  Rscript DR/DR48_regia_relatives.R        a second
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
setwd(Sys.getenv("SUBG_BASE", getwd())); dir.create("DR/fig/trees", showWarnings=FALSE, recursive=TRUE); NOTE <- Sys.getenv("FIG_NOTE")
V <- read.csv("DR/out/DR44_votes.csv", stringsAsFactors=FALSE); P <- c("A","Ap","B"); NAME <- c("A","A\u2032","B"); K <- lapply(P, function(p) tabulate(V$vote[V$part == p], 3))
INK <- "#262624"; SUB <- "#66645F"; CL <- c("#1D9E75","#86CDB2","#D85A30"); WHO <- c("#6A4C93","#2E6FB0","#B9B6AD"); W <- 10.6; H <- 4.75
png("DR/fig/trees/10_regia_closest_relatives.png", width=W*160, height=H*160, res=160, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK); plot(NA, xlim=c(0, W), ylim=c(H, 0), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i")
tx <- function(x, y, s, col=INK, cex=.88, adj=0, ...) text(x, y, s, col=col, cex=cex, adj=c(adj, .5), ...)
tx(.25, .32, "Every subgenome of regia has another closest relative", cex=1.25, font=2); tx(.25, .64, "Share of genes. One vote per gene, from the gene tree with every copy. Thin lines: 95%. Dashed: one in three, no preference", SUB, .8); if (nzchar(NOTE)) tx(W - .2, .32, NOTE, "#B3261E", .85, 1, font=2)
y <- c(1.98, 2.82, 3.66); x0 <- c(3.85, 6.10, 8.35); full <- 1.95; top <- 60                                              # 60% = the full width of a column
tree <- function(x, y, tips) { h <- .19; yy <- y + h*(-1:1); segments(x, y - h/4, x + .16, y - h/4, lwd=1.6); segments(x + .16, mean(yy[1:2]), x + .16, yy[3], lwd=1.6); segments(x + .16, yy[3], x + .62, yy[3], lwd=1.6); segments(x + .16, mean(yy[1:2]), x + .40, mean(yy[1:2]), lwd=1.6); segments(x + .40, yy[1], x + .40, yy[2], lwd=1.6); segments(x + .40, yy[1:2], x + .62, yy[1:2], lwd=1.6)
  for (k in 1:3) tx(x + .69, yy[k], tips[k], cex=.78, font=if (tips[k] == "core species") 1 else 3) }
lab <- list(c("next to","Dionaea"), c("next to the","core species"), c("next to","neither")); tips <- list(c("regia","Dionaea","core species"), c("regia","core species","Dionaea"), c("Dionaea","core species","regia"))
for (r in 1:3) { tree(.30, y[r], tips[[r]]); tx(2.20, y[r] - .11, lab[[r]][1], c(WHO[1:2], SUB)[r], .85, font=2); tx(2.20, y[r] + .11, lab[[r]][2], c(WHO[1:2], SUB)[r], .85, font=2) }
for (j in 1:3) { k <- K[[j]]; n <- sum(k); rect(x0[j], 1.10, x0[j] + .18, 1.28, col=CL[j], border=NA); tx(x0[j] + .27, 1.19, paste0("regia's ", NAME[j]), cex=1.0, font=2); tx(x0[j] + .27, 1.43, paste(format(n, big.mark=","), "genes"), SUB, .74); segments(x0[j], 1.62, x0[j], 4.02, col=INK, lwd=1.2)
  for (r in 1:3) { q <- 100*k[r]/n; ci <- 100*binom.test(k[r], n)$conf.int; rect(x0[j], y[r] - .22, x0[j] + full*q/top, y[r] + .22, col=WHO[r], border=NA); segments(x0[j] + full*ci[1]/top, y[r], x0[j] + full*ci[2]/top, y[r], lwd=1.6); tx(x0[j] + .09, y[r], sprintf("%.0f%%", q), if (r == 3) INK else "white", .98, font=2) }
  segments(x0[j] + full/3*100/top, 1.62, x0[j] + full/3*100/top, 4.02, lty=2) }
tx(x0[1], 4.32, "Dionaea's side", WHO[1], .92, font=2); tx(x0[2], 4.32, "the core species' side", WHO[2], .92, font=2); tx(x0[3], 4.32, "both sides", INK, .92, font=2); invisible(dev.off())
two <- function(k) { s <- sort(k, decreasing=TRUE); binom.test(s[2], s[2] + s[3])$p.value }; cat(sprintf("  second against third share: A p = %.2g, A' p = %.1g, B p = %.1g\n  A against B: p = %.1g\n  wrote DR/fig/trees/10_regia_closest_relatives.png\n", two(K[[1]]), two(K[[2]]), two(K[[3]]), chisq.test(rbind(K[[1]], K[[3]]))$p.value))

# ---- 11: the real B next to made-up plants
if (!file.exists("DR/out/DR45_votes.csv")) { cat("  no made-up plants (DR45), no figure 11\n"); quit(status=0) }
S <- read.csv("DR/out/DR45_votes.csv", stringsAsFactors=FALSE); S <- S[S$part == "B", ]; HIS <- list(c("both", "half of its genes from each side", ""), c("flytrap", "every gene from Dionaea's side", ""), c("sundew", "every gene from the core species' side", ""), c("overwritten", "every gene from Dionaea's side,", "and Dionaea's A has overwritten some of its B"), c("star", "no sides: all three parted at once", ""))
b <- V[V$part == "B", ]; ap <- b$apart %in% c(TRUE, "TRUE", "True", "true"); R <- list(list("D. regia's B", "", tabulate(b$vote, 3), tabulate(b$vote[ap], 3)))
for (h in HIS) { z <- function(w) { q <- S[S$history == h[1] & S$trees == w, ]; if (nrow(q)) c(sum(q$dionaea), sum(q$core), sum(q$neither)) else c(0, 0, 0) }; R <- c(R, list(list(h[2], h[3], z("all"), z("apart")))) }
W <- 10.6; H <- 5.55; png("DR/fig/trees/11_which_history.png", width=W*160, height=H*160, res=160, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK); plot(NA, xlim=c(0, W), ylim=c(H, 0), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i")
tx(.25, .32, "Which history gives regia's B?", cex=1.25, font=2); tx(.25, .64, "Share of genes. The real B, and simulated genomes in which the history of B is known", SUB, .8); if (nzchar(NOTE)) tx(W - .2, .32, NOTE, "#B3261E", .85, 1, font=2)
xb <- c(3.95, 7.35); wb <- 2.95; tx(xb[1], 1.12, "all genes", font=2); tx(xb[2], 1.12, "only trees that keep A and B apart", font=2); yy <- 1.58 + c(0, .78, 1.36, 1.94, 2.52, 3.10); segments(.25, yy[1] + .42, W - .25, yy[1] + .42, col="#D5D2C9")
for (i in seq_along(R)) { r <- R[[i]]; if (nzchar(r[[2]])) { tx(.25, yy[i] - .09, r[[1]], cex=.84); tx(.25, yy[i] + .11, r[[2]], cex=.84) } else tx(.25, yy[i], r[[1]], cex=if (i == 1) 1 else .84, font=if (i == 1) 2 else 1)
  for (k in 1:2) { q <- r[[2 + k]]; if (sum(q) == 0) next; s <- c(0, cumsum(q/sum(q))); for (j in 1:3) { rect(xb[k] + wb*s[j], yy[i] - .19, xb[k] + wb*s[j+1], yy[i] + .19, col=WHO[j], border="white", lwd=1.5); tx(xb[k] + wb*(s[j] + s[j+1])/2, yy[i], sprintf("%.0f", 100*q[j]/sum(q)), if (j == 3) INK else "white", .85, .5, font=2) } } }
x <- c(xb[1], xb[1] + 1.55, xb[1] + 3.55); rect(x, 5.12, x + .16, 5.28, col=WHO, border=NA); tx(x + .24, 5.20, c("next to Dionaea", "next to the core species", "next to neither"), cex=.8); tx(.25, 5.20, sprintf("%s genes; %s with A and B apart", format(sum(R[[1]][[3]]), big.mark=","), format(sum(R[[1]][[4]]), big.mark=",")), SUB, .74); invisible(dev.off()); cat("  wrote DR/fig/trees/11_which_history.png\n")
