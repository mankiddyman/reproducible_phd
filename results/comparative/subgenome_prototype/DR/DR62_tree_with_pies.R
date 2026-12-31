#!/usr/bin/env Rscript
# DR62 -- the tree of all subgenomes, with a pie at every branch
#
# The tree is ASTRAL-Pro's (DR36), the lengths are those of all genes joined end to end.
# A branch has four sides: its two daughters, their sister, and the rest. Four copies can be
# joined in three ways. The pie shows how often the gene trees do it like the branch (q1, dark,
# and the number beside the pie) and in the two other ways (q2, q3).
#
# ARE THE TWO OTHERS EQUAL?   Slow sorting alone (ILS) makes them equally frequent. If one of
#      them is ahead, something else is at work: a cross, gene flow, one copy that overwrote
#      another, or long branches that attract each other. One vote per gene, binomial test,
#      Holm's correction for the number of branches. A star marks p below 0.01
#
# ASTRAL-Pro writes the same shares (q1, q2, q3) but not which of the two others is which. So
# they are counted here once more: every quartet of copies at a locus, from the distances
# along its gene tree, mean over the loci. Pies and numbers show this count. The largest
# difference to ASTRAL's q1 is printed
#
# IN   DR/out/DR36_draw.csv, DR34_distances.csv, DR35_copies.csv
# OUT  DR/out/DR62_quartets.csv, DR/fig/trees/13_tree_with_pies.png
# RUN  Rscript DR/DR62_tree_with_pies.R (a minute)
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr) }); options(width=200); setwd(Sys.getenv("SUBG_BASE", getwd())); dir.create("DR/fig/trees", showWarnings=FALSE, recursive=TRUE); NOTE <- Sys.getenv("FIG_NOTE")
rd <- function(f) as.data.frame(read_csv(file.path("DR/out", f), show_col_types=FALSE)); TIE <- 5e-4; PR <- "\u2032"
T_ <- rd("DR36_draw.csv") %>% filter(tree == "super") %>% mutate(name=ifelse(is.na(name), "", name)); kids <- split(T_$node, T_$parent); tips <- function(k) if (is.null(kids[[as.character(k)]])) T_$name[T_$node == k] else unlist(lapply(kids[[as.character(k)]], tips)); up <- function(k) T_$parent[match(k, T_$node)]
CORE <- c("capensis","binata","paradoxa","scorpioides"); G <- c(list(A=c("Dionaea_A", "regia_A", paste0(CORE, "_A")), Ap=c("regia_Ap", paste0(CORE, "_Ap")), B=c("Dionaea_B", "regia_B", paste0(CORE, "_B"))), setNames(lapply(c("_A","_Ap","_B"), function(l) paste0(CORE, l)), paste("core", c("A","Ap","B"))))
say <- function(s) { out <- NULL; for (n in names(G)) if (all(G[[n]] %in% s)) { out <- c(out, n); s <- setdiff(s, G[[n]]) }; gsub("Ap", "A'", paste(c(out, sub("_", " ", s)), collapse=" + ")) }

# ---- the four sides of every branch, and the quartets of every locus
BR <- lapply(T_$node[T_$name == "" & T_$parent > 0], function(k) { ch <- kids[[as.character(k)]]; ch <- ch[order(vapply(ch, function(i) match(tips(i)[1], T_$name), 0L))]; sis <- setdiff(kids[[as.character(up(k))]], k); s <- unlist(lapply(sis, tips)); o <- setdiff(T_$name[T_$name != ""], c(tips(k), s)); if (length(o)) list(node=k, L=tips(ch[1]), R=tips(ch[2]), S=s, O=o) }); BR <- BR[lengths(BR) > 0]
C <- rd("DR35_copies.csv") %>% filter(sub %in% T_$name) %>% select(locus, tip, sub); D <- rd("DR34_distances.csv") %>% filter(locus %in% C$locus); D <- split(D, D$locus); C <- split(C, C$locus)[names(D)]
SH <- array(NA_real_, c(length(D), length(BR), 3))
for (i in seq_along(D)) { u <- setNames(C[[i]]$sub, C[[i]]$tip); d <- D[[i]]; d <- d[d$a %in% names(u) & d$b %in% names(u), ]; if (nrow(d) < 6) next; u <- u[names(u) %in% c(d$a, d$b)]; M <- matrix(0, length(u), length(u), dimnames=list(names(u), names(u))); M[cbind(d$a, d$b)] <- d$d; M[cbind(d$b, d$a)] <- d$d
  for (j in seq_along(BR)) { b <- BR[[j]]; w <- lapply(b[c("L","R","S","O")], function(s) which(u %in% s)); if (min(lengths(w)) == 0) next; g <- as.matrix(expand.grid(w)); m <- function(x, y) M[g[, c(x, y), drop=FALSE]]
    s <- cbind(m("L","R") + m("S","O"), m("L","S") + m("R","O"), m("R","S") + m("L","O")); k <- s < pmin(s[,1], s[,2], s[,3]) + TIE; k <- k[rowSums(k) == 1, , drop=FALSE]; if (nrow(k)) SH[i, j, ] <- colMeans(k) } }
Q <- bind_rows(lapply(seq_along(BR), function(j) { x <- SH[, j, ]; x <- x[!is.na(x[, 1]), , drop=FALSE]; q <- colMeans(x); v <- x == pmax(x[,1], x[,2], x[,3]); n <- colSums(v[rowSums(v) == 1, , drop=FALSE]); b <- BR[[j]]; o <- if (q[2] >= q[3]) 2:3 else 3:2; who <- c("", paste(say(b$L), "with", say(b$S)), paste(say(b$R), "with", say(b$S)))
  data.frame(node=b$node, branch=paste(say(b$L), "with", say(b$R)), loci=nrow(x), q1=q[1], q2=q[o[1]], q3=q[o[2]], second=who[o[1]], third=who[o[2]], votes2=n[o[1]], votes3=n[o[2]], p=if (sum(n[2:3]) > 0) binom.test(n[o[1]], n[2] + n[3])$p.value else 1) }))
Q$p_holm <- p.adjust(Q$p, "holm"); Q$star <- Q$p_holm < .01; Q$astral <- T_$q1[match(Q$node, T_$node)]; write_csv(Q, "DR/out/DR62_quartets.csv")
cat("\n  THE THREE WAYS TO JOIN THE FOUR SIDES OF A BRANCH, %. * = the two rarer ones are not equal (one vote per gene, p below 0.01 after Holm's correction)\n\n")
print(Q %>% transmute(branch, loci, `like the branch`=round(100*q1), `second`=round(100*q2), `third`=round(100*q3), ` `=ifelse(star, "*", ""), votes=paste(votes2, votes3, sep=" : "), p=ifelse(p_holm < 1e-4, sprintf("%.0e", p_holm), sprintf("%.4f", p_holm)), `the second is`=Q$second), row.names=FALSE, right=FALSE)
cat(sprintf("\n  the first share against ASTRAL-Pro's q1: largest difference %.2f\n", max(abs(Q$q1 - Q$astral), na.rm=TRUE)))

# ---- the figure
INK <- "#262624"; SUB <- "#66645F"; CL <- c(A="#1D9E75", Ap="#86CDB2", B="#D85A30", mix="#8A8880"); PIE <- c("#33322F", "#A9A69D", "#EFEDE7"); W <- 8.8; H <- 6.9; R <- .155; WIDE <- 6.05
rk <- function(x) min(10*match(ifelse(grepl("_", x), sub(".*_", "", x), ""), c("","A","Ap","B")) + match(sub("_.*", "", x), c("Nepenthes","Dionaea","regia"), nomatch=4)); y0 <- 0; T_$y <- 0; walk <- function(k) { ch <- kids[[as.character(k)]]; v <- if (is.null(ch)) (y0 <<- y0 + 1) else mean(vapply(ch[order(vapply(ch, function(i) rk(tips(i)), 0))], walk, 0)); T_$y[T_$node == k] <<- v; v }; invisible(walk(T_$node[T_$parent == 0]))
T_$x <- 0; for (i in seq_len(nrow(T_))) if (T_$parent[i] > 0) T_$x[i] <- T_$x[match(T_$parent[i], T_$node)] + T_$length[i]; X <- function(x) .35 + x/max(T_$x)*WIDE; Y <- function(y) 1.06 + (y - 1)*.288; T_$k <- vapply(T_$node, function(k) { s <- unique(sub(".*_", "", tips(k))); if (length(s) == 1 && s %in% names(CL)) s else "mix" }, "")
png("DR/fig/trees/13_tree_with_pies.png", width=W*300, height=H*300, res=300, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK); plot(NA, xlim=c(0, W), ylim=c(H, 0), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i")
tx <- function(x, y, s, col=INK, cex=.85, adj=0, ...) text(x, y, s, col=col, cex=cex, adj=c(adj, .5), ...); mix <- function(x, y, s, font, col=INK, cex=.85) { w <- mapply(function(s, f) strwidth(s, cex=cex, font=f), s, font); for (i in seq_along(s)) tx(x + c(0, cumsum(w))[i], y, s[i], col, cex, font=font[i]) }
pie_ <- function(x, y, r, q) { a <- c(0, cumsum(q/sum(q)))*2*pi; for (i in 3:1) { t <- seq(a[i], a[i+1], length.out=80); polygon(x + r*c(0, sin(t)), y - r*c(0, cos(t)), col=PIE[i], border=PIE[i], lwd=.3) }; t <- seq(0, 2*pi, length.out=120); polygon(x + r*sin(t), y - r*cos(t), col=NA, border="white", lwd=2.4); polygon(x + r*sin(t), y - r*cos(t), col=NA, border=INK, lwd=.8) }
tx(.25, .32, "Every subgenome as a tip of its own", cex=1.25, font=2); if (nzchar(NOTE)) tx(W - .2, .32, NOTE, "#B3261E", .9, 1, font=2); tx(.25, .60, "Pies: the three ways to join the four sides of a branch, and how often the gene trees do it", SUB, .84)
i <- T_$parent > 0; segments(X(T_$x[match(T_$parent[i], T_$node)]), Y(T_$y[i]), X(T_$x[i]), Y(T_$y[i]), col=CL[T_$k[i]], lwd=3.4, lend=1); for (k in names(kids)) if (k != "0") { z <- T_$y[T_$parent == as.integer(k)]; n <- match(as.integer(k), T_$node); segments(X(T_$x[n]), Y(min(z)), X(T_$x[n]), Y(max(z)), col=CL[T_$k[n]], lwd=3.4, lend=2) }
e <- T_[T_$name != "", ]; sp <- sub("_.*", "", e$name); tx(X(e$x) + .07, Y(e$y), ifelse(sp %in% c("Dionaea","Nepenthes"), sp, paste("D.", sp)), cex=.88, font=3)
for (s in c("A","Ap","B")) { z <- e$y[grepl(paste0("_", s, "$"), e$name)]; segments(8.02, Y(min(z)) - .09, 8.02, Y(max(z)) + .09, col=CL[s], lwd=4, lend=1); tx(8.17, Y(mean(range(z))), c(A="A", Ap=paste0("A", PR), B="B")[s], cex=1.35, font=2) }
q1_ <- function(x, y, q, up=1, star=FALSE) { tx(x - R - .03, y - up*.115, sprintf("%.0f%%", 100*q), cex=.92, adj=1, font=2); if (star) tx(x + R + .05, y + .035, "*", cex=1.6, font=2) }      # on the outer side of the branch
for (j in seq_len(nrow(Q))) { n <- match(Q$node[j], T_$node); x <- X(T_$x[n]); y <- Y(T_$y[n]); pie_(x, y, R, unlist(Q[j, c("q1","q2","q3")])); q1_(x, y, Q$q1[j], sign(T_$y[match(T_$parent[n], T_$node)] - T_$y[n]), Q$star[j]) }
yl <- H - .60; segments(.25, yl, .80, yl, col=CL["mix"], lwd=3.4, lend=1); pie_(.80, yl, R, c(.5, .3, .2)); q1_(.80, yl, .5); xl <- c(1.17, 3.62, 5.46); rect(xl, yl - .07, xl + .14, yl + .07, col=PIE, border=c(NA, NA, "#BDBAB0")); tx(xl + .20, yl, c("q1, like the branch (number)", "q2, the next best way", "q3, the third way"), cex=.82)
tx(1.17, yl + .29, "* q2 and q3 are not equal. Incomplete lineage sorting alone would make them equal", SUB, .82); s <- .05/max(T_$x)*WIDE; segments(8.12 - s, yl, 8.12, yl, lwd=2); tx(8.12 - s/2, yl + .17, "0.05 substitutions per site", SUB, .72, .5)
invisible(dev.off()); cat("  wrote DR/fig/trees/13_tree_with_pies.png\n")
