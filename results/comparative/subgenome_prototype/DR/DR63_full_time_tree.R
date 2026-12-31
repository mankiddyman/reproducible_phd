#!/usr/bin/env Rscript
# DR63 -- the full time tree: every subgenome of every species, how sure each age is, and
# what the dating rests on
#
# HILLS   The age of a split is not one number. MCMCtree (DR37) draws it many thousand times,
#         and the draws pile up where age, sequences and calibrations fit best. The hill is that
#         pile (the posterior distribution), the dark part holds the shortest 95% of it, the dot
#         is the mean. The four core species parted once, so the three nodes of A, A' and B
#         have one age and the same hill
# BOXES   The two calibrations: uniform priors, with 2.5% beyond either end. What comes out, the
#         posterior, is not uniform. No fossil of our own is used. Both ages come from the
#         dated tree of Yao et al. 2019 (BEAST, 95% range, nodes 132 and 133), which stands on
#         ten fossils: Nepenthes from Droseraceae 67.2 to 100.3 Ma, first split in Droseraceae
#         46.0 to 73.2 Ma. The second one sits in B, see DR37
# regia's B came from both sides (DR44) and is not dated: dotted, as in DR47
#
# IN   DR/dating_cross/nodes.csv, DR/dating_cross/shared_*/mcmc.txt (DR37)
# OUT  DR/fig/trees/14_full_time_tree.png
# RUN  Rscript DR/DR63_full_time_tree.R (a minute)
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr) }); setwd(Sys.getenv("SUBG_BASE", getwd())); dir.create("DR/fig/trees", showWarnings=FALSE, recursive=TRUE); NOTE <- Sys.getenv("FIG_NOTE"); D <- "DR/dating_cross"
CAL <- list(root=c(67.2, 100.3), crown=c(46.0, 73.2))
N <- as.data.frame(read_csv(file.path(D, "nodes.csv"), show_col_types=FALSE)) %>% mutate(name=ifelse(is.na(name), "", name), calibrated=ifelse(is.na(calibrated), "", calibrated)); IN <- N[N$kind != "tip", ]; IN$col <- paste0("t_n", IN$node)
f <- Sys.glob(file.path(D, "shared_[0-9]*", "mcmc.txt")); f <- f[file.size(f) > 1e4]; if (!length(f)) stop("no draws in ", D, ": DR37 first"); X <- 100*do.call(rbind, lapply(f, function(p) as.matrix(suppressWarnings(read_tsv(p, show_col_types=FALSE, progress=FALSE))[, IN$col])))
hpd <- function(x) { x <- sort(x); m <- ceiling(.95*length(x)); i <- which.min(x[m:length(x)] - x[seq_len(length(x) - m + 1)]); c(x[i], x[i + m - 1]) }
IN$m <- colMeans(X); q <- apply(X, 2, hpd); IN$lo <- q[1, ]; IN$hi <- q[2, ]; HILL <- lapply(IN$col, function(k) { d <- density(X[, k], n=512); y <- d$y/max(d$y); w <- range(which(y > .01)); w <- w[1]:w[2]; list(x=d$x[w], y=y[w]) })
cat(sprintf("  %s draws from %d chains\n\n", format(nrow(X), big.mark=","), length(f))); print(IN %>% distinct(event, .keep_all=TRUE) %>% arrange(desc(m)) %>% transmute(split=event, `mean, Ma`=sprintf("%.1f", m), `95%`=sprintf("%.1f to %.1f", lo, hi)), row.names=FALSE, right=FALSE)

# ---- rows from top to bottom: Nepenthes, then A, A' and B, and in each of them Dionaea, regia, the core species
INK <- "#262624"; SUB <- "#66645F"; CL <- c(A="#1D9E75", Ap="#86CDB2", B="#D85A30", mix="#8A8880"); PR <- "\u2032"; W <- 10.4; H <- 9.55; L0 <- .30; R0 <- 8.02; OLD <- 105; ROW <- .315; TOP <- 1.22
kids <- split(N$node, N$parent); tips <- function(k) if (is.null(kids[[as.character(k)]])) N$name[N$node == k] else unlist(lapply(kids[[as.character(k)]], tips)); at <- function(k) match(k, N$node)
rk <- function(x) min(10*match(ifelse(grepl("_", x), sub(".*_", "", x), ""), c("","A","Ap","B")) + match(sub("_.*", "", x), c("Nepenthes","Dionaea","regia"), nomatch=4)); N$y <- 0; r <- 0; last <- ""
walk <- function(k) { ch <- kids[[as.character(k)]]; if (is.null(ch)) { s <- N$name[at(k)]; h <- if (grepl("_", s)) sub(".*_", "", s) else ""; r <<- r + 1 + (last != h)*.55 + (last == "B" && s != "Dionaea_B" && !had); if (h == "B" && s != "Dionaea_B") had <<- TRUE; last <<- h; v <- r } else v <- mean(vapply(ch[order(vapply(ch, function(i) rk(tips(i)), 0))], walk, 0)); N$y[at(k)] <<- v; v }; had <- FALSE; invisible(walk(N$node[N$parent == 0]))
Y <- function(y) TOP + (y - 1)*ROW; Xt <- function(a) R0 - a/OLD*(R0 - L0); N$k <- vapply(N$node, function(k) { s <- unique(sub(".*_", "", tips(k))); if (length(s) == 1 && s %in% names(CL)) s else "mix" }, ""); N$age <- 0; N$age[match(IN$node, N$node)] <- IN$m; bot <- Y(max(N$y)) + .30
png("DR/fig/trees/14_full_time_tree.png", width=W*300, height=H*300, res=300, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK); plot(NA, xlim=c(0, W), ylim=c(H, 0), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i")
tx <- function(x, y, s, col=INK, cex=.85, adj=0, ...) text(x, y, s, col=col, cex=cex, adj=c(adj, .5), ...); rim <- function(x, y, s, cex, adj, ...) { for (a in seq(0, 2*pi, length.out=17)[-1]) tx(x + .022*cos(a), y + .022*sin(a), s, "white", cex, adj, ...); tx(x, y, s, INK, cex, adj, ...) }
tx(.22, .30, "The full time tree", cex=1.25, font=2); tx(.22, .58, "Hills: the posterior of every age, dark: 95%. Boxes: the two calibrations, uniform priors from Yao et al. 2019", SUB, .84); if (nzchar(NOTE)) tx(W - .2, .30, NOTE, "#B3261E", .9, 1, font=2)
g <- seq(0, 100, 20); segments(Xt(g), TOP - .22, Xt(g), bot, col="#EAE8E2"); E <- data.frame(from=c(OLD, 66, 56, 33.9, 23.03, 5.33), to=c(66, 56, 33.9, 23.03, 5.33, 0), name=c("Cretaceous","Paleocene","Eocene","Oligocene","Miocene","")); rect(Xt(E$from), bot, Xt(E$to), bot + .20, col=c("#EFEDE7","#E2DFD6"), border="white", lwd=1); tx((Xt(E$from) + Xt(E$to))/2, bot + .10, E$name, SUB, .70, .5)
tx(Xt(g), bot + .33, g, SUB, .82, .5); tx((L0 + R0)/2, bot + .54, "million years ago", SUB, .84, .5)

# ---- calibrations, branches, hills
hh <- function(k) { ch <- kids[[as.character(k)]]; min(.92, .88*(N$y[at(k)] - min(N$y[at(ch)])))*ROW }                          # a hill stays below the next branch
for (w in names(CAL)) { i <- which(IN$calibrated == w); y <- Y(N$y[at(IN$node[i])]); h <- hh(IN$node[i])*1.12; b <- CAL[[w]]; rect(Xt(b[2]), y - h, Xt(b[1]), y, col="#FBF3D0", border="#A08A2E", lwd=1) }
for (i in seq_len(nrow(IN))) { y <- Y(N$y[at(IN$node[i])]); h <- hh(IN$node[i]); d <- HILL[[i]]; k <- d$x >= IN$lo[i] & d$x <= IN$hi[i]; polygon(Xt(c(d$x, rev(range(d$x)))), c(y - h*d$y, y, y), col="#26262426", border=NA); polygon(Xt(c(d$x[k], max(d$x[k]), min(d$x[k]))), c(y - h*d$y[k], y, y), col="#26262455", border=NA); lines(Xt(d$x), y - h*d$y, col=INK, lwd=.9) }
z <- N[N$parent > 0, ]; segments(Xt(N$age[at(z$parent)]), Y(z$y), Xt(z$age), Y(z$y), col=CL[z$k], lwd=3.2, lend=1); for (k in names(kids)) if (k != "0") { v <- N$y[N$parent == as.integer(k)]; n <- at(as.integer(k)); segments(Xt(N$age[n]), Y(min(v)), Xt(N$age[n]), Y(max(v)), col=CL[N$k[n]], lwd=3.2, lend=2) }
a <- c(IN$m[match("Dionaea from regia, A", IN$event)], IN$m[match("regia from the core species, A'", IN$event)]); cr <- which(IN$calibrated == "crown"); a <- pmin(a, .98*IN$m[cr]); b <- N$y[N$parent == IN$node[cr]]; b <- c(min(b), max(b)); yr <- N$y[N$name == "Dionaea_B"] + 1; u <- seq(0, 1, .02); if (!anyNA(a)) for (j in 1:2) lines(Xt(a[j]*(1 - u)), Y(b[j] + (yr - b[j])*(3*u^2 - 2*u^3)), col=CL[["B"]], lwd=2.6, lty="11")
for (i in seq_len(nrow(IN))) { y <- Y(N$y[at(IN$node[i])]); sub <- IN$kind[i] == "subgenomes"; points(Xt(IN$m[i]), y, pch=if (sub) 23 else 21, bg=if (sub) INK else "white", col=if (sub) "white" else INK, cex=if (sub) 1.5 else 1, lwd=1.2); rim(Xt(IN$m[i]) - .07, y + .105, sprintf("%.0f", round(IN$m[i], 1)), .82, 1, font=2) }
ring <- function(x, y, s) { points(x, y, pch=21, bg="#A08A2E", col="white", cex=2.1, lwd=1); tx(x, y, s, "white", .72, .5, font=2) }; for (w in names(CAL)) { i <- which(IN$calibrated == w); ring(Xt(CAL[[w]][1]) - .13, Y(N$y[at(IN$node[i])]) - hh(IN$node[i])*1.12 + .13, match(w, names(CAL))) }

# ---- right: species, subgenomes. Below: what the signs mean
e <- N[N$name != "", ]; sp <- sub("_.*", "", e$name); tx(R0 + .08, Y(e$y), ifelse(sp %in% c("Dionaea","Nepenthes"), sp, paste("D.", sp)), cex=.88, font=3); tx(R0 + .08, Y(yr), "D. regia", cex=.88, font=3); tx(R0 + .62, Y(yr), "from both sides", SUB, .72)
for (s in c("A","Ap","B")) { v <- e$y[grepl(paste0("_", s, "$"), e$name)]; segments(9.62, Y(min(v)) - .10, 9.62, Y(max(v)) + .10, col=CL[s], lwd=4, lend=1); tx(9.76, Y(mean(range(v))), c(A="A", Ap=paste0("A", PR), B="B")[s], cex=1.35, font=2) }
yl <- bot + .92; points(.36, yl, pch=21, bg="white", col=INK, cex=1, lwd=1.2); tx(.48, yl, "two species part", cex=.80); points(1.82, yl, pch=23, bg=INK, col="white", cex=1.5); tx(1.94, yl, "two subgenomes part", cex=.80); segments(3.56, yl, 3.90, yl, col=CL[["B"]], lwd=2.6, lty="11"); tx(3.98, yl, "not dated", cex=.80); rect(4.86, yl - .07, 5.10, yl + .07, col="#FBF3D0", border="#A08A2E"); tx(5.18, yl, "calibration, a uniform prior (2.5% beyond either end)", cex=.80)
ring(.36, yl + .33, 1); tx(.52, yl + .33, "Nepenthes from Droseraceae, 67.2 to 100.3 million years", cex=.80); ring(4.94, yl + .33, 2); tx(5.10, yl + .33, "first split in Droseraceae, 46.0 to 73.2 million years", cex=.80)
tx(.30, yl + .62, "Both from the dated tree of Yao et al. 2019 (Mol. Phylogenet. Evol. 134: 74-86), which stands on ten fossils. We used no fossil of our own", SUB, .78)
tx(.30, yl + .88, "The four core species parted once, so the dating gives their splits one age in A, A\u2032 and B", SUB, .78)
invisible(dev.off()); cat("\n  wrote DR/fig/trees/14_full_time_tree.png\n")
