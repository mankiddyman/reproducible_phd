#!/usr/bin/env Rscript
# ============================================================================
# DR51 -- what Delta measures: the formula and three gene trees on one scale
#
#   Delta = [ d(Gene_Drosera, Dio_A) - d(Gene_Drosera, Dio_B) ] / d(Dio_A, Dio_B)
#
# d is the distance along the gene tree. The gene's own branch is in both terms and
# cancels, the gene's speed is in every term and divides out. What is left is the
# place where the sundew gene leaves the path between the two copies of Dionaea:
# -1 at its A copy, +1 at its B copy, 0 where A and B part or before that.
#
# A drawing, no data. The trees are drawn to scale, so each stands above the Delta
# that it really has. It replaces PF_delta.R of the talks
#
# OUT  DR/fig/paper/0b_what_delta_measures.png
# RUN  Rscript DR/DR51_what_delta_measures.R     a second
# ============================================================================
setwd(Sys.getenv("SUBG_BASE", getwd())); dir.create("DR/fig/paper", showWarnings=FALSE, recursive=TRUE); INK <- "#262624"; SUB <- "#66645F"; CA <- "#1D9E75"; CB <- "#D85A30"; TA <- "#0F6E56"; TB <- "#993C1D"
W <- 10.6; H <- 6.1; png("DR/fig/paper/0b_what_delta_measures.png", width=W*200, height=H*200, res=200, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK); plot(NA, xlim=c(0, W), ylim=c(H, 0), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i")
tx <- function(x, y, s, col=INK, cex=.9, adj=0, ...) text(x, y, s, col=col, cex=cex, adj=c(adj, .5), ...); GENE <- expression(Gene[italic(Drosera)]); DA <- expression(Dio[A]); DB <- expression(Dio[B])
tx(.25, .32, expression(bold(paste(Delta, " says where a sundew gene leaves the path between the two copies of Dionaea"))), cex=1.2)
tx(W/2, 1.18, expression(Delta == frac(d(Gene[italic(Drosera)], Dio[A]) - d(Gene[italic(Drosera)], Dio[B]), d(Dio[A], Dio[B]))), cex=1.2, adj=.5); tx(W/2, 1.72, "d = distance along the gene tree", SUB, .8, .5)

xl <- 1.5; xr <- 9.1; dx <- function(d) xl + (d + 1)/2*(xr - xl); ay <- 4.95; S <- 1.5; ty <- 2.35    # S: from the root to a tip, in inches
seg <- function(o, x0, y0, x1, y1) segments(o + x0*S, ty + y0, o + x1*S, ty + y1, lwd=1.9, lend=2)
tree <- function(d) { o <- dx(d) - .95; yy <- c(0, .27, .54, .98); ab <- .5; join <- if (d == 0) .3 else ab + (1 - ab)*abs(d); seg(o, -.10, .72, 0, .72)
  tip <- function(k, s, col, x0) { seg(o, x0, yy[k], 1, yy[k]); tx(o + S + .09, ty + yy[k], s, col, .98) }
  if (d == 0) { tip(1, DA, TA, ab); tip(2, DB, TB, ab); tip(3, GENE, INK, join); m <- mean(yy[1:2]); seg(o, ab, yy[1], ab, yy[2]); seg(o, join, m, ab, m); seg(o, join, m, join, yy[3]); top <- mean(c(m, yy[3])) } else {
    near <- if (d < 0) 1:2 else 2:3; far <- if (d < 0) 3 else 1; own <- if (d < 0) 1 else 2; gene <- if (d < 0) 2 else 3; tip(own, if (d < 0) DA else DB, if (d < 0) TA else TB, join); tip(gene, GENE, INK, join); tip(far, if (d < 0) DB else DA, if (d < 0) TB else TA, ab); m <- mean(yy[near]); seg(o, join, yy[near[1]], join, yy[near[2]]); seg(o, ab, m, join, m); seg(o, ab, m, ab, yy[far]); top <- mean(c(m, yy[far])) }
  tip(4, "Nepenthes", SUB, 0); seg(o, 0, top, 0, yy[4]); seg(o, 0, top, if (d == 0) join else ab, top) }
rect(dx(-1), ay - .09, dx(0), ay + .09, col="#CFE8DF", border=NA); rect(dx(0), ay - .09, dx(1), ay + .09, col="#F6D9CE", border=NA); segments(xl, ay, xr, ay, lwd=1.3); segments(dx(c(-1, 0, 1)), ay - .16, dx(c(-1, 0, 1)), ay + .16, lwd=1.3)
for (d in c(-.75, 0, .75)) { tree(d); k <- if (d < 0) 1 else if (d > 0) 3 else 2; tx(dx(d), 3.86, list(expression(Delta == -0.75), expression(Delta == 0), expression(Delta == "+0.75"))[[k]], c(TA, SUB, TB)[k], 1.15, .5); segments(dx(d), 4.08, dx(d), ay - .16, lty=3, col="#A9A7A0"); points(dx(d), ay, pch=21, bg=c(CA, "#8F8C84", CB)[k], col="white", cex=2.3, lwd=1.5) }
tx(dx(-1), ay + .38, "\u22121", cex=1, adj=.5); tx(dx(0), ay + .38, "0", cex=1, adj=.5); tx(dx(1), ay + .38, "+1", cex=1, adj=.5); tx(dx(-1), ay + .66, "at Dionaea's A copy", TA, .88, .5, font=2); tx(dx(1), ay + .66, "at Dionaea's B copy", TB, .88, .5, font=2); tx(dx(0), ay + .66, "older than both, like Nepenthes", SUB, .88, .5)
invisible(dev.off()); cat("  wrote DR/fig/paper/0b_what_delta_measures.png\n")
