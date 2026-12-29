#!/usr/bin/env Rscript
# ============================================================================
# DR50 -- Dionaea has two subgenomes: on every pair of chromosomes one kept more
#         of the ancestral genes (A), the other fewer (B)
#
# Ancestral gene: a gene that Nepenthes has exactly once, on a chromosome of its
#   dominant subgenome. Each of these 8 chromosomes belongs to one of the 8 pairs of
#   Dionaea; the pair is learned from the genes that Dionaea kept twice. Tandem copies
#   count once (GENESPACE's arrays).
# Vote: an ancestral gene that is left on only one chromosome of its pair is a vote
#   for that chromosome. More votes = A.
# Shuffle: every vote gets a random side, 100,000 rounds. A second time with ten
#   neighbours moving together, because neighbours can be lost together.
# Label: it belongs to the chromosome. Every gene on it takes it, also those that have
#   no partner in Nepenthes.
# Stretches: windows of 25 votes, 12 further each time (the rule of September, AB02).
#   B kept more there, and it differs from the rest of the pair (binomial, 5% after
#   correction). Drawn only if shuffled gene orders rarely have one that long. The
#   labels are not changed there.
#
# A and B are those of fractionation_by_chrpair.csv, which every other script uses.
# The counts are made again here from the genes and must be the same
#
# IN   ../genespace/results/combBed.txt, fractionation_by_chrpair.csv
# OUT  DR/fig/paper/0a_dionaea_A_and_B.png
#      DR/fig/paper/S0_dionaea_along_the_chromosomes.png
#      DR/tables/T1_dionaea.csv      the table of the paper, LaTeX reads it
#      DR/out/DR50_genes.csv         every ancestral gene: kept on both, on A or on B
#      DR/out/DR50_stretches.csv
# RUN  Rscript DR/DR50_dionaea.R     half a minute
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr) }); options(width=170, dplyr.summarise.inform=FALSE)
setwd(Sys.getenv("SUBG_BASE", getwd())); for (d in c("DR/fig/paper", "DR/tables", "DR/out")) dir.create(d, showWarnings=FALSE, recursive=TRUE); NOTE <- Sys.getenv("FIG_NOTE"); set.seed(1)
CA <- "#1D9E75"; CB <- "#D85A30"; PA <- "#BFE3D6"; PB <- "#F4CDBF"; INK <- "#262624"; SUB <- "#66645F"; GR <- "#C9C5BB"; fmt <- function(x) format(x, big.mark=",", trim=TRUE, scientific=FALSE)

# ---------------- 1. the genes
bed <- read.table("../genespace/results/combBed.txt", header=TRUE, sep="\t", quote="", comment.char="", stringsAsFactors=FALSE) %>% filter(genome %in% c("Nepenthes_gracilis", "Dionaea_muscipula"))
allD <- sum(bed$genome == "Dionaea_muscipula"); b <- bed %>% mutate(rep=as.logical(isArrayRep)) %>% filter(is.na(rep) | rep)
nep <- b %>% filter(genome == "Nepenthes_gracilis", grepl("_dom$", chr)) %>% group_by(globHOG) %>% filter(n() == 1) %>% ungroup() %>% transmute(globHOG, gene=id, nep_chr=chr, nep_mb=(start + end)/2e6)
dio <- b %>% filter(genome == "Dionaea_muscipula") %>% mutate(pair=sub("_sg[0-9]+_s[0-9]+$", "", chr))
D <- dio %>% group_by(globHOG) %>% summarise(n=n(), pairs=paste(sort(unique(pair)), collapse=";"), on=chr[1]); X <- inner_join(nep, D, by="globHOG")
cal <- X %>% filter(n == 2, !grepl(";", pairs)) %>% count(nep_chr, pairs, name="k") %>% group_by(nep_chr) %>% slice_max(k, n=1, with_ties=FALSE) %>% ungroup(); stopifnot(nrow(cal) == 8, !any(duplicated(cal$pairs)))
FR <- read_csv("fractionation_by_chrpair.csv", show_col_types=FALSE) %>% mutate(A=retained_more, B=ifelse(retained_more == chrA, chrB, chrA), more=pmax(kA, kB), fewer=pmin(kA, kB)); FR$nep_chr <- cal$nep_chr[match(FR$exp_pair, cal$pairs)]; FR <- FR[order(FR$exp_pair), ]
X <- X %>% mutate(pair=cal$pairs[match(nep_chr, cal$nep_chr)], state=case_when(n == 2 & pairs == pair ~ "both", n == 1 & on == FR$A[match(pair, FR$exp_pair)] ~ "A", n == 1 & on == FR$B[match(pair, FR$exp_pair)] ~ "B"))
G <- X %>% filter(!is.na(state)) %>% arrange(pair, nep_mb) %>% group_by(pair) %>% mutate(i=row_number()) %>% ungroup() %>% select(gene, nep_chr, nep_mb, pair, i, state); write_csv(G, "DR/out/DR50_genes.csv")
K <- G %>% group_by(exp_pair=pair) %>% summarise(genes=n(), both=sum(state == "both"), a=sum(state == "A"), b=sum(state == "B")); K <- left_join(select(FR, exp_pair, nep_chr, A, B, more, fewer, n_1to2), K, by="exp_pair")
bad <- K$a != K$more | K$b != K$fewer | K$both != K$n_1to2
if (any(bad)) { cat("  *** the counts are not those of fractionation_by_chrpair.csv: send me this ***\n"); print(as.data.frame(K)); quit(status=1) }
N <- c(all=nrow(dio), onA=sum(dio$chr %in% K$A), onB=sum(dio$chr %in% K$B), votesA=sum(K$a), votesB=sum(K$b), both=sum(K$both)); stopifnot(N[["onA"]] + N[["onB"]] == N[["all"]])
gone <- sum(!nep$globHOG %in% D$globHOG); other <- nrow(X) - nrow(G)
pc <- function(x, y) sprintf("%.1f%%", 100*x/y)
cat(sprintf("\n  Dionaea: %s genes (%s with tandem copies), all on the 16 chromosomes: %s on A, %s on B\n  ancestral genes: %s in Nepenthes, %s of them left in Dionaea at the expected pair (%s are gone, %s have copies elsewhere)\n    kept on both %s | only on A %s | only on B %s  -> votes %s = %s of Dionaea's genes; the other %s take the label of their chromosome\n    of the %s, A kept %s and B kept %s\n",
  fmt(N[["all"]]), fmt(allD), fmt(N[["onA"]]), fmt(N[["onB"]]), fmt(nrow(nep)), fmt(nrow(G)), fmt(gone), fmt(other), fmt(N[["both"]]), fmt(N[["votesA"]]), fmt(N[["votesB"]]), fmt(N[["votesA"]] + N[["votesB"]]), pc(N[["votesA"]] + N[["votesB"]], N[["all"]]), pc(N[["all"]] - N[["votesA"]] - N[["votesB"]], N[["all"]]), fmt(nrow(G)), pc(N[["votesA"]] + N[["both"]], nrow(G)), pc(N[["votesB"]] + N[["both"]], nrow(G))))

# ---------------- 2. shuffled: every vote gets a random side; then ten neighbours together
R <- 1e5; K <- K %>% mutate(votes=a + b, keptA=(a + both)/genes, keptB=(b + both)/genes)
sh <- lapply(K$votes, function(n) rbinom(R, n, .5)); K$lo <- mapply(function(s, m, g) quantile((s + m)/g, .025), sh, K$both, K$genes); K$hi <- mapply(function(s, m, g) quantile((s + m)/g, .975), sh, K$both, K$genes)
p_sh <- function(s, a, b) (1 + sum(abs(2*s - a - b) >= a - b))/(1 + R); K$p1 <- mapply(p_sh, sh, K$a, K$b); K$p <- mapply(function(a, n) binom.test(a, n)$p.value, K$a, K$votes)
K$p10 <- sapply(seq_len(nrow(K)), function(j) { v <- (G$state[G$pair == K$exp_pair[j] & G$state != "both"] == "A")*2 - 1; g <- (seq_along(v) - 1) %/% 10; w <- as.vector(tapply(v, g, sum)); s <- matrix(sample(c(-1, 1), length(w)*2e4, TRUE), nrow=length(w)); (1 + sum(abs(colSums(s*w)) >= sum(v)))/(1 + 2e4) })
tot <- Reduce(`+`, lapply(seq_along(sh), function(j) abs(2*sh[[j]] - K$votes[j]))); cat(sprintf("\n  shuffled, %s rounds: the gap of all 8 pairs together is %s votes, at most %s in a shuffle. Largest p of a pair: %.2g one by one, %.2g with ten neighbours together\n\n", fmt(R), fmt(sum(K$a - K$b)), fmt(max(tot)), max(K$p1), max(K$p10)))

# ---------------- 3. stretches in which B kept more
W <- 25; STEP <- 12; runs <- function(v, m, ps) { n <- length(v); if (n < W) return(NULL); s <- seq(1, n - W + 1, by=STEP); k <- c(0, cumsum(v)); k <- k[s + W] - k[s]; f <- k < W/2 & p.adjust(ps[k + 1], "BH") < .05; if (!any(f)) return(NULL); r <- cumsum(c(TRUE, diff(f) != 0))[f]; from <- tapply(s[f], r, min); to <- tapply(s[f], r, max) + W - 1; data.frame(from=as.vector(from), to=as.vector(to)) }
ST <- bind_rows(lapply(seq_len(nrow(K)), function(j) { g <- G[G$pair == K$exp_pair[j] & G$state != "both", ]; v <- g$state == "A"; m <- mean(v); ps <- sapply(0:W, function(k) binom.test(k, W, m)$p.value); o <- runs(v, m, ps); if (is.null(o)) return(NULL)
  mx <- replicate(2000, { r <- runs(sample(v), m, ps); if (is.null(r)) 0 else max(r$to - r$from + 1) }); o %>% mutate(pair=K$exp_pair[j], votes=to - from + 1, from_gene=g$i[from], to_gene=g$i[to], from_mb=g$nep_mb[from], to_mb=g$nep_mb[to], votes_A=mapply(function(x, y) sum(v[x:y]), from, to), p=sapply(votes, function(l) mean(mx >= l))) }))
if (nrow(ST)) { ST <- ST %>% mutate(real=p < .05); write_csv(select(ST, pair, votes, votes_A, from_gene, to_gene, from_mb, to_mb, p), "DR/out/DR50_stretches.csv")
  cat(sprintf("  stretches in which B kept more: %d with %d votes (%s); longer than in shuffled gene orders (p < 0.05): %d with %d votes (%s)\n", nrow(ST), sum(ST$votes), pc(sum(ST$votes), sum(K$votes)), sum(ST$real), sum(ST$votes[ST$real]), pc(sum(ST$votes[ST$real]), sum(K$votes)))); print(as.data.frame(ST %>% transmute(pair, votes, votes_A, genes=paste(from_gene, to_gene, sep="-"), nepenthes_mb=sprintf("%.1f-%.1f", from_mb, to_mb), p=round(p, 4))), row.names=FALSE) } else { ST <- data.frame(pair=character(), from_gene=integer(), to_gene=integer(), real=logical()); cat("  no stretch in which B kept more\n") }

# ---------------- 4. the table. Chromosomes by number, as in the riparian; full names at the end
num <- function(x) sub(".*_s", "", x); tex <- function(p) sub("(.*)e([-+]?)0*(\\d+)", "$\\1\\\\times10^{\\2\\3}$", sprintf("%.1e", p))
write_csv(K %>% transmute(pair=sub("chr", "", exp_pair), nepenthes=sub("chr(\\d+)_dom", "\\1", nep_chr), chrA=num(A), chrB=num(B), genes, both, onlyA=a, onlyB=b, keptA=sprintf("%.1f", 100*keptA), keptB=sprintf("%.1f", 100*keptB), p=tex(p), nameA=A, nameB=B), "DR/tables/T1_dionaea.csv", quote="none")
cat("\n  DR/tables/T1_dionaea.csv\n"); print(as.data.frame(K %>% transmute(pair=sub("chr", "", exp_pair), nepenthes=nep_chr, A, B, genes, both, only_A=a, only_B=b, kept_A=round(100*keptA, 1), kept_B=round(100*keptB, 1), p=signif(p, 2), p_ten_neighbours=signif(p10, 2))), row.names=FALSE)

# ---------------- 5. the figure
W0 <- 10.6; H0 <- 6.45; png("DR/fig/paper/0a_dionaea_A_and_B.png", width=W0*200, height=H0*200, res=200, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK); plot(NA, xlim=c(0, W0), ylim=c(H0, 0), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i")
tx <- function(x, y, s, col=INK, cex=.88, adj=0, ...) text(x, y, s, col=col, cex=cex, adj=c(adj, .5), ...)
tx(.25, .32, "Dionaea has two subgenomes: A kept more of the ancestral genes, B fewer", cex=1.25, font=2); tx(.25, .64, "Eight pairs of chromosomes, each pair compared with its chromosome in Nepenthes", SUB, .8); if (nzchar(NOTE)) tx(W0 - .2, .32, NOTE, "#B3261E", .85, 1, font=2)
tx(.25, 1.12, "1  Every ancestral gene votes once", font=2); tx(.25, 1.36, "Is it still there on the two chromosomes of a pair?", SUB, .76)
y <- c(1.92, 2.52, 3.12, 3.72); on <- list(c(1, 1), c(1, 0), c(0, 1), c(0, 0)); s1 <- c("kept on both", "only on A", "only on B", "gone from both"); s2 <- c(sprintf("%s genes, no vote", fmt(N[["both"]])), sprintf("%s votes for A", fmt(N[["votesA"]])), sprintf("%s votes for B", fmt(N[["votesB"]])), sprintf("%s genes, no vote", fmt(gone)))
for (r in 1:4) { for (k in 1:2) rect(.27 + (k - 1)*.62, y[r] - .17, .27 + (k - 1)*.62 + .52, y[r] + .17, col=if (on[[r]][k]) c(CA, CB)[k] else NA, border=c(CA, CB)[k], lty=if (on[[r]][k]) 1 else 3, lwd=1.2); tx(1.56, y[r] - .10, s1[r], cex=.84); tx(1.56, y[r] + .11, s2[r], c(SUB, "#0F6E56", "#993C1D", SUB)[r], .78, font=if (r %in% 2:3) 2 else 1) }
tx(4.05, 1.12, "2  Sixteen chromosomes, two kinds", font=2); tx(4.05, 1.36, "Of the ancestral genes still in Dionaea, the share each chromosome kept. Grey: 95% of the shuffles", SUB, .76)
px <- c(4.62, 9.72); py <- c(4.02, 1.72); yl <- c(.2, .85); gy <- function(v) py[1] + (v - yl[1])/diff(yl)*diff(py); gx <- function(j) px[1] + (j - .5)/8*diff(px)
for (v in seq(.2, .8, .2)) { segments(px[1], gy(v), px[2], gy(v), col="#E9E8E4"); tx(px[1] - .08, gy(v), sprintf("%d%%", round(100*v)), SUB, .76, 1) }
for (j in 1:8) { rect(gx(j) - .15, gy(K$lo[j]), gx(j) + .15, gy(K$hi[j]), col="#D9D6CE", border=NA); segments(gx(j), gy(K$keptA[j]), gx(j), gy(K$keptB[j]), col="#8F8C84", lwd=1.1); points(rep(gx(j), 2), gy(c(K$keptA[j], K$keptB[j])), pch=21, bg=c(CA, CB), col="white", cex=1.9, lwd=1.2)
  tx(gx(j), 4.26, sub("chr", "", K$exp_pair[j]), cex=.84, adj=.5); tx(gx(j) - .04, 4.50, num(K$A[j]), "#0F6E56", .76, 1); tx(gx(j) + .04, 4.50, num(K$B[j]), "#993C1D", .76, 0) }
tx(px[1] - .08, 4.26, "pair", SUB, .76, 1); tx(px[1] - .08, 4.50, "chromosomes", SUB, .76, 1); tx(px[2] + .06, gy(mean(range(K$keptA))), "A", "#0F6E56", 1, font=2); tx(px[2] + .24, gy(mean(range(K$keptA))), "kept more", "#0F6E56", .76); tx(px[2] + .06, gy(mean(range(K$keptB))), "B", "#993C1D", 1, font=2); tx(px[2] + .24, gy(mean(range(K$keptB))), "fewer", "#993C1D", .76)
tx(.25, 5.02, "3  Every gene takes the label of its chromosome", font=2); tx(.25, 5.26, sprintf("%s genes. Dark: the votes, %.0f%% of all genes. Pale: all others", fmt(N[["all"]]), 100*(N[["votesA"]] + N[["votesB"]])/N[["all"]]), SUB, .76)
u <- (W0 - .85 - 1.25)/max(N[["onA"]], N[["onB"]]); for (k in 1:2) { yb <- c(5.62, 6.04)[k]; n <- c(N[["onA"]], N[["onB"]])[k]; v <- c(N[["votesA"]], N[["votesB"]])[k]; tx(.32, yb, c("A", "B")[k], c("#0F6E56", "#993C1D")[k], 1, font=2); rect(.60, yb - .15, .60 + u*n, yb + .15, col=c(PA, PB)[k], border=NA); rect(.60, yb - .15, .60 + u*v, yb + .15, col=c(CA, CB)[k], border=NA); tx(.60 + u*v - .08, yb, fmt(v), "white", .82, 1, font=2); tx(.60 + u*n + .08, yb, paste(fmt(n), "genes"), cex=.82) }
invisible(dev.off())

# ---------------- 6. the supplement: along every pair
w <- 50; win <- function(g) { k <- seq(1, nrow(g) - w + 1, by=2); run <- function(z) { z <- c(0, cumsum(z)); (z[k + w] - z[k])/w }; list(mid=k + (w - 1)/2, run=run) }; ahead <- unlist(lapply(K$exp_pair, function(q) { g <- G[G$pair == q, ]; r <- win(g)$run; r(g$state != "B") > r(g$state != "A") }))
H1 <- 8.15; png("DR/fig/paper/S0_dionaea_along_the_chromosomes.png", width=W0*200, height=H1*200, res=200, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK); plot(NA, xlim=c(0, W0), ylim=c(H1, 0), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i")
tx(.25, .32, sprintf("Along the chromosomes of Dionaea: A is ahead in %.0f%% of the windows", 100*mean(ahead)), cex=1.25, font=2); tx(.25, .62, sprintf("Share of the ancestral genes kept, in windows of %d neighbours. Grey: 95%% of the windows when every vote gets a random side", w), SUB, .8); if (nzchar(NOTE)) tx(W0 - .2, .32, NOTE, "#B3261E", .85, 1, font=2)
x <- c(.25, 1.05, 1.85); rect(x[1:2], .88, x[1:2] + .3, 1.02, col=c(CA, CB), border=NA); tx(x[1] + .38, .95, "A", cex=.84); tx(x[2] + .38, .95, "B", cex=.84); segments(x[3], .95, x[3] + .3, .95, lwd=4, lend=1); tx(x[3] + .38, .95, "B kept more, in a stretch longer than chance gives", cex=.84)
mx <- max(K$genes); for (j in 1:8) { cl <- (j - 1) %% 2; rw <- (j - 1) %/% 2; x0 <- .72 + cl*5.05; full <- 4.62; yt <- 1.60 + rw*1.62; yb <- yt + .98; g <- G[G$pair == K$exp_pair[j], ]; n <- nrow(g); sx <- function(i) x0 + (i - 1)/(n - 1)*full; sy <- function(v) yb - v*(yb - yt)
  q0 <- win(g); mid <- q0$mid; run <- q0$run; shw <- replicate(300, { s <- g$state; q <- s != "both"; s[q] <- sample(c("A", "B"), sum(q), TRUE); run(s != "B") }); bd <- quantile(shw, c(.025, .975))
  rect(sx(1), sy(bd[2]), sx(n), sy(bd[1]), col="#E4E1D9", border=NA); for (v in c(0, .5, 1)) { segments(x0, sy(v), x0 + full, sy(v), col="#E9E8E4", lwd=if (v == .5) .8 else 1); tx(x0 - .06, sy(v), sprintf("%d%%", round(100*v)), SUB, .7, 1) }
  lines(sx(mid), sy(run(g$state != "A")), col=CB, lwd=1.8); lines(sx(mid), sy(run(g$state != "B")), col=CA, lwd=1.8); z <- ST[ST$pair == K$exp_pair[j] & ST$real, ]; if (nrow(z)) segments(sx(z$from_gene), yb + .07, sx(z$to_gene), yb + .07, lwd=4, lend=1)
  at <- seq(0, n, by=if (n > 600) 200 else 100); at[1] <- 1; tx(sx(at), yb + .19, at, SUB, .66, .5); tx(x0, yt - .17, sprintf("Pair %s", sub("chr", "", K$exp_pair[j])), cex=.88, font=2); tx(x0 + .62, yt - .17, sprintf("chromosomes %s (A) and %s (B), %s genes: A kept %.0f%%, B %.0f%%", num(K$A[j]), num(K$B[j]), fmt(n), 100*K$keptA[j], 100*K$keptB[j]), SUB, .76) }
tx(.72 + 5.05/2 + 2.1, H1 - .16, "ancestral genes, in the order of their chromosome in Nepenthes", SUB, .78, .5); invisible(dev.off())
cat(sprintf("\n  windows of %d ancestral genes: A ahead in %.1f%%", w, 100*mean(ahead))); cat("\n  wrote DR/fig/paper/0a_dionaea_A_and_B.png, S0_dionaea_along_the_chromosomes.png\n")
