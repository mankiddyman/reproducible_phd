#!/usr/bin/env Rscript
# DR60 -- is D. regia a hybrid? What three histories would give, next to its real genes
#
# In the gene tree, who is next to regia's A, A' and B: Dionaea, the core species or
# neither? One vote per gene (DR44). Above, the same votes in simulated genes with a known
# history (DR59):
#   one AAB for all sundews   regia sits with the core species in A, A' and B
#   an AAB of its own         with Dionaea in all three
#   a hybrid                  A with Dionaea, A' with the core species, B with both
# Below, the real genes: all of them, and selections that leave out what could mislead
#   without the fastest third       long branches attract each other
#   without older duplicates        loci where one copy is far too different (DR56). Printed, not drawn
#   only trees with A and B apart   no wrong label, no copy overwritten by the other half
#
# Printed as well: has regia's A overwritten its A' in some genes? Then its own two copies
# sit together more often than crosswise. Dionaea's A and a core A' are the other two copies
#
# And: how different were the partners when they met? B came from both sides and mixed, A and
# A' did not. The flytrap side's A against the sundew side's A' (Dionaea's A, core A'), and its
# B against the sundew side's B (Dionaea's B, core B). Every distance is divided by the way of
# the two copies to Nepenthes. The plants are the same in both, so their speeds cancel
#
# IN   DR/out/DR44_votes.csv, DR56_older_duplicates.csv, DR59_histories.csv, DR35_copies.csv, DR34_distances.csv
# OUT  DR/fig/paper/is_regia_a_hybrid.png
# RUN  Rscript DR/DR60_is_regia_a_hybrid.R (ten seconds)
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr) }); setwd(Sys.getenv("SUBG_BASE", getwd())); dir.create("DR/fig/paper", showWarnings=FALSE, recursive=TRUE); NOTE <- Sys.getenv("FIG_NOTE")
rd <- function(f) as.data.frame(read_csv(file.path("DR/out", f), show_col_types=FALSE)); fmt <- function(n) format(n, big.mark=",", trim=TRUE); PART <- c("A","Ap","B"); TIE <- 5e-4
V <- rd("DR44_votes.csv"); O <- rd("DR56_older_duplicates.csv"); H <- rd("DR59_histories.csv"); V$older <- O$older[match(V$locus, O$locus)]
made <- function(h) t(sapply(PART, function(p) unlist(H[H$history == h & H$what == p, c("first","second","third")]))); real <- function(k) t(sapply(PART, function(p) tabulate(V$vote[V$part == p & k %in% TRUE], 3)))
ROWS <- list(list("One AAB for all sundews", made("shared")), list("An AAB of its own", made("own")), list("A hybrid", made("hybrid")),
  list("All genes", real(rep(TRUE, nrow(V)))), list("Without the fastest third", real(V$third %in% c("slow","middle"))), list("Without older duplicates", real(!V$older)), list("Only trees with A and B apart", real(V$apart)))
cat("\n  IS D. REGIA A HYBRID? Next to Dionaea / the core species / neither, % (genes)\n\n"); cat(sprintf("  %-32s%26s%26s%26s\n", "", "A", "A'", "B"))
for (i in seq_along(ROWS)) cat(if (i == 1) "  simulated genes\n" else if (i == 4) "  the real genes\n", sprintf("  %-32s", ROWS[[i]][[1]]), sprintf("%26s", apply(ROWS[[i]][[2]], 1, function(k) sprintf("%s (%s)", paste(sprintf("%.0f", 100*k/sum(k)), collapse=" / "), fmt(sum(k))))), "\n", sep="")
k <- colSums(ROWS[[4]][[2]][1:2, ]); cat(sprintf("\n  if A and A' were one: %s (%s), B: %s\n", paste(sprintf("%.0f", 100*k/sum(k)), collapse=" / "), fmt(sum(k)), paste(sprintf("%.0f", 100*ROWS[[4]][[2]][3, ]/sum(ROWS[[4]][[2]][3, ])), collapse=" / ")))
fit <- sapply(1:3, function(i) sum(ROWS[[4]][[2]]*log(ROWS[[i]][[2]]/rowSums(ROWS[[i]][[2]])))); cat(sprintf("\n  how well does each history explain the %s real votes? Log-likelihood, difference to the best one: one AAB %.0f, its own %.0f, a hybrid %.0f\n", fmt(sum(ROWS[[4]][[2]])), fit[1] - max(fit), fit[2] - max(fit), fit[3] - max(fit)))

# ---- has regia's A overwritten its A'? Four copies: regia's A and A', Dionaea's A, the A' of a core species
CORE <- c("capensis","binata","paradoxa","scorpioides"); C <- rd("DR35_copies.csv") %>% filter(sub %in% c("Nepenthes", "Dionaea_A", "Dionaea_B", "regia_A", "regia_Ap", paste0(rep(CORE, 2), rep(c("_Ap","_B"), each=4)))) %>% select(locus, tip, sub); D <- rd("DR34_distances.csv"); D <- bind_rows(D, D %>% rename(a=b, b=a))
E <- D %>% inner_join(C %>% rename(a=tip, sa=sub), by=c("locus","a")) %>% inner_join(C %>% rename(b=tip, sb=sub), by=c("locus","b")) %>% group_by(locus, sa, sb) %>% summarise(d=mean(d), .groups="drop"); key <- paste(E$locus, E$sa, E$sb); dd <- function(l, a, b) E$d[match(paste(l, a, b), key)]
L <- unique(E$locus); W <- bind_rows(lapply(paste0(CORE, "_Ap"), function(p) { s <- cbind(dd(L, "regia_A", "Dionaea_A") + dd(L, "regia_Ap", p), dd(L, "regia_A", "regia_Ap") + dd(L, "Dionaea_A", p), dd(L, "regia_A", p) + dd(L, "regia_Ap", "Dionaea_A")); m <- pmin(s[,1], s[,2], s[,3]); data.frame(locus=L, w=ifelse(is.na(m) | rowSums(s < m + TIE) != 1, NA, max.col(-replace(s, is.na(s), 1e9), ties.method="first"))) })) %>%
  filter(!is.na(w)) %>% count(locus, w) %>% group_by(locus) %>% filter(n == max(n)) %>% filter(n() == 1) %>% ungroup() %>% mutate(older=O$older[match(locus, O$locus)])
say <- function(what, k) cat(sprintf("  %-28s%5.0f%6.0f%6.0f  (%s loci)\n", what, 100*k[1]/sum(k), 100*k[2]/sum(k), 100*k[3]/sum(k), fmt(sum(k))))
cat("\n  has regia's A overwritten its A'? Its A with Dionaea's and its A' with the core's / its own two / crosswise, %\n\n"); say("all genes", tabulate(W$w, 3)); say("without older duplicates", tabulate(W$w[W$older %in% FALSE], 3)); say("simulated hybrid, none is", unlist(H[H$history == "hybrid" & H$what == "overwritten", 3:5]))

# ---- how different were the partners? 1 = the two pairs parted at the same time
apart <- function(x, half) { v <- rowMeans(sapply(CORE, function(s) dd(L, x, paste0(s, half))/(dd(L, "Nepenthes", x) + dd(L, "Nepenthes", paste0(s, half)))), na.rm=TRUE); ifelse(is.finite(v), v, NA) }
a <- apart("Dionaea_A", "_Ap"); b <- apart("Dionaea_B", "_B"); set.seed(60); ratio <- function(ok) { x <- a[ok & !is.na(a)]; y <- b[ok & !is.na(b)]; z <- replicate(2000, median(sample(x, replace=TRUE))/median(sample(y, replace=TRUE))); sprintf("%.2f (95%%: %.2f to %.2f; %s and %s loci)", median(x)/median(y), quantile(z, .025), quantile(z, .975), fmt(length(x)), fmt(length(y))) }
cat("\n  how different were the partners? A against A', over B against B:\n\n  all genes                 ", ratio(rep(TRUE, length(L))), "\n  without older duplicates  ", ratio(O$older[match(L, O$locus)] %in% FALSE), "\n", sep="")

# ---- the figure
ROWS <- ROWS[vapply(ROWS, function(r) r[[1]] != "Without older duplicates", NA)]
INK <- "#262624"; SUB <- "#66645F"; WHO <- c("#6A4C93","#2E6FB0","#B9B6AD"); CL <- c("#1D9E75","#86CDB2","#D85A30"); W_ <- 9.4; HT <- 4.62; PR <- "\u2032"
png("DR/fig/paper/is_regia_a_hybrid.png", width=W_*220, height=HT*220, res=220, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK, lend=1); plot(NA, xlim=c(0, W_), ylim=c(HT, 0), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i")
tx <- function(x, y, s, col=INK, cex=.85, adj=0, ...) text(x, y, s, col=col, cex=cex, adj=c(adj, .5), ...); mix <- function(x, y, s, font, col=INK, cex=.85) { w <- mapply(function(s, f) strwidth(s, cex=cex, font=f), s, font); for (i in seq_along(s)) tx(x + c(0, cumsum(w))[i], y, s[i], col, cex, font=font[i]) }
mix(.25, .32, c("Is ", "D. regia", " a hybrid?"), c(2, 4, 2), cex=1.35); tx(.25, .62, "Who is next to its genes in the gene tree? Share of genes, one vote per gene", SUB, .88); if (nzchar(NOTE)) tx(W_ - .2, .32, NOTE, "#B3261E", .9, 1, font=2)
x0 <- c(2.95, 5.12, 7.29); wd <- 1.52; y <- c(1.72, 2.05, 2.38, 3.09, 3.42, 3.75); tx(.25, 1.42, "Three histories, simulated genomes", cex=.92, font=2); mix(.25, 2.79, c("The real ", "D. regia"), c(2, 4), cex=.92)
for (j in 1:3) { rect(x0[j], 1.00, x0[j] + .16, 1.16, col=CL[j], border=NA); tx(x0[j] + .24, 1.08, paste("its", c("A", paste0("A", PR), "B")[j]), cex=1.0, font=2) }
for (i in seq_along(ROWS)) { tx(.25, y[i], ROWS[[i]][[1]], cex=.88); for (j in 1:3) { k <- ROWS[[i]][[2]][j, ]; s <- c(0, cumsum(k/sum(k))); for (w in 1:3) { rect(x0[j] + wd*s[w], y[i] - .13, x0[j] + wd*s[w+1], y[i] + .13, col=WHO[w], border="white", lwd=1.2); if (k[w] > .07*sum(k)) tx(x0[j] + wd*(s[w] + s[w+1])/2, y[i], sprintf("%.0f", 100*k[w]/sum(k)), if (w == 3) INK else "white", .84, .5, font=if (k[w] == max(k)) 2 else 1) }
  if (i > 3) tx(x0[j] + wd + .06, y[i], fmt(sum(k)), SUB, .72) } }
tx(x0 + wd + .06, 2.79, "genes", SUB, .72); lx <- c(.25, 1.95, 4.10); rect(lx, 4.23, lx + .15, 4.38, col=WHO, border=NA); mix(lx[1] + .22, 4.305, c("next to ", "Dionaea"), c(1, 3), cex=.86); mix(lx[2] + .22, 4.305, c("next to core ", "Drosera"), c(1, 3), cex=.86); tx(lx[3] + .22, 4.305, "next to neither", cex=.86)
invisible(dev.off()); cat("\n  wrote DR/fig/paper/is_regia_a_hybrid.png\n")
