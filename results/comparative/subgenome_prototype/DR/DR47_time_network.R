#!/usr/bin/env Rscript
# ============================================================================
# DR47 -- the time tree: when the subgenomes parted, and where they came together
#
# A tree can date where two lines PART. It cannot date where lines COME TOGETHER
# (a cross, a hexaploidy). It only sets limits:
#   not older   than the last split that lies before it. The A of the core species
#               can only have joined them after it left the line of Dionaea's and
#               regia's A. regia's cross came after its A had left Dionaea's A
#   not younger than the first split that lies after it. All four core species
#               carry the same A, A' and B, so these were together before the four
#               parted. For regia there is no such split (one plant)
# The figure draws these limits as grey funnels, not as points.
#
# Two core species doubled their whole genome once more on their own: D. capensis
# (each of A, A' and B is there twice) and D. scorpioides (tetraploid, 2n = 16,
# config/species.csv). That is only written beside their names. It is not dated here
#
# IN   DR/out/DR38_ages.csv (DR38: mean and 95% of every split)
# OUT  DR/fig/trees/4_time_tree.png
# RUN  Rscript DR/DR47_time_network.R        a second
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
setwd(Sys.getenv("SUBG_BASE", getwd())); dir.create("DR/fig/trees", showWarnings=FALSE, recursive=TRUE); NOTE <- Sys.getenv("FIG_NOTE")
T_ <- read.csv("DR/out/DR38_ages.csv", check.names=FALSE, stringsAsFactors=FALSE)
age <- function(e) { s <- T_[["age (95%)"]][match(e, T_$split)]; if (is.na(s)) stop("DR38_ages.csv has no split called: ", e); as.numeric(regmatches(s, gregexpr("[0-9.]+", s))[[1]]) }      # mean, low, high
S <- list(root=age("Nepenthes from Droseraceae"), AB=age("A from B"), AA=age("A from A'"), B=age("Dionaea from the core species, B"), Ap=age("regia from the core species, A'"),
          Ac=age("Dionaea and regia from the core species, A"), Ar=age("Dionaea from regia, A"), c1=age("capensis from binata and paradoxa and scorpioides"), c2=age("binata from paradoxa and scorpioides"), c3=age("paradoxa from scorpioides"))
m <- vapply(S, `[`, 0, 1); INK <- "#262624"; SUB <- "#66645F"; FUN <- "#EFEDE7"; CL <- c(A="#1D9E75", Ap="#86CDB2", B="#D85A30"); OLD <- "#8A8880"
LATER <- c("capensis","scorpioides"); core_old <- min(m[["Ac"]], m[["Ap"]]); regia_old <- min(m[["Ar"]], m[["Ap"]]); core_young <- m[["c1"]]    # the limits

# rows, from top to bottom
y <- c(nep=1, A=2.15, Bf=2.85, rB1=4.05, rA=4.42, r=5.0, rAp=5.58, rB2=5.95, Ac=7.15, Ap=7.85, Bs=8.55); sp <- c(capensis=7.2, binata=7.95, paradoxa=8.7, scorpioides=9.45); yc3 <- mean(sp[3:4]); yc2 <- mean(c(sp[[2]], yc3)); yc <- mean(c(sp[[1]], yc2)); ySA <- mean(y[c("A","Ap")]); ySB <- mean(y[c("Bf","Bs")])
XL <- max(vapply(S, max, 0))*1.02; W <- 12; H <- 6.9; png("DR/fig/trees/4_time_tree.png", width=W*160, height=H*160, res=160, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK)
plot(NA, xlim=c(-1.03*XL, .36*XL), ylim=c(11.15, -1.05), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i"); g <- pretty(c(0, XL), 6); g <- g[g < XL]
funnel <- function(x0, x1, top, bottom, tip) { u <- seq(0, 1, .02); s <- 3*u^2 - 2*u^3; x <- -(x0 + (x1 - x0)*u); polygon(c(x, rev(x)), c(top + (tip - top)*s, rev(bottom + (tip - bottom)*s)), col=FUN, border=NA) }
bend <- function(x0, y0, x1, y1, col, lty=1, lwd=3.6) { u <- seq(0, 1, .02); xx <- -(x0 + (x1 - x0)*u); yy <- y0 + (y1 - y0)*(3*u^2 - 2*u^3); if (lty == 1) lines(xx, yy, col="white", lwd=lwd + 3.2); lines(xx, yy, col=col, lwd=lwd, lty=lty) }
ln <- function(x0, y0, x1, y1, col, over=FALSE) { if (over) segments(-x0, y0, -x1, y1, col="white", lwd=8.5, lend=1); segments(-x0, y0, -x1, y1, col=col, lwd=3.6, lend=2) }
stubc <- core_young + .13*(core_old - core_young); stubr <- .07*regia_old                                                                            # the lines meet inside the funnel, then one dark line: a plant
segments(-g, .45, -g, 10.05, col="#EAE8E2")
funnel(core_old, core_young, y[["Ac"]] - .30, y[["Bs"]] + .30, yc); funnel(regia_old, 0, y[["rB1"]] - .25, y[["rB2"]] + .25, y[["r"]])
bars <- function(e, yy) rect(-S[[e]][3], yy - .075, -S[[e]][2], yy + .075, col="#26262422", border=NA)
bars("root", mean(c(1, mean(c(ySA, ySB))))); bars("AB", mean(c(ySA, ySB))); bars("AA", ySA); bars("B", ySB); bars("Ap", y[["Ap"]]); bars("Ac", y[["A"]] - .16); bars("Ar", y[["A"]] + .16); bars("c1", yc); bars("c2", yc2); bars("c3", yc3)

# before the crosses: one line per subgenome
yR <- mean(c(ySA, ySB)); ln(m[["root"]], 1, 0, 1, OLD); ln(m[["root"]], 1, m[["root"]], yR, OLD); ln(m[["root"]], yR, m[["AB"]], yR, OLD); ln(m[["AB"]], ySA, m[["AB"]], ySB, OLD)
ln(m[["AB"]], ySB, m[["B"]], ySB, CL[["B"]]); ln(m[["B"]], y[["Bf"]], m[["B"]], y[["Bs"]], CL[["B"]]); ln(m[["AB"]], ySA, m[["AA"]], ySA, CL[["A"]])
ln(m[["AA"]], ySA, m[["AA"]], y[["A"]], CL[["A"]]); ln(m[["AA"]], ySA, m[["AA"]], y[["Ap"]], CL[["Ap"]], TRUE); ln(m[["B"]], y[["Bf"]], 0, y[["Bf"]], CL[["B"]])
ln(m[["AA"]], y[["Ap"]], core_old, y[["Ap"]], CL[["Ap"]], TRUE); ln(m[["B"]], y[["Bs"]], core_old, y[["Bs"]], CL[["B"]]); ln(m[["AA"]], y[["A"]], 0, y[["A"]], CL[["A"]])
# to regia: one parent brings A and B from the line of Dionaea, the other A' and B from the line of the core species. When its two Bs left is not dated (dotted), they are drawn next to A and A'
nx <- .0125*XL; dash <- function(...) segments(..., col=CL[["B"]], lwd=3, lty="11", lend=1); q <- m[["Ar"]] - nx; dash(-q, y[["Bf"]], -q, y[["rB1"]]); bend(q, y[["rB1"]], stubr, y[["r"]], CL[["B"]], "11", 3)
q <- m[["Ap"]] - nx; dash(-q, y[["Bs"]], -q, y[["rB2"]]); dash(-q, y[["rB2"]], -regia_old, y[["rB2"]]); bend(regia_old, y[["rB2"]], stubr, y[["r"]], CL[["B"]], "11", 3); ln(m[["Ap"]], y[["Ap"]], core_old, y[["Ap"]], CL[["Ap"]], TRUE)
ln(m[["Ar"]], y[["A"]], m[["Ar"]], y[["rA"]], CL[["A"]], TRUE); bend(m[["Ar"]], y[["rA"]], stubr, y[["r"]], CL[["A"]]); ln(m[["Ap"]], y[["Ap"]], m[["Ap"]], y[["rAp"]], CL[["Ap"]]); ln(m[["Ap"]], y[["rAp"]], regia_old, y[["rAp"]], CL[["Ap"]]); bend(regia_old, y[["rAp"]], stubr, y[["r"]], CL[["Ap"]])
# to the core species: their A joins A' and B
ln(m[["Ac"]], y[["A"]], m[["Ac"]], y[["Ac"]], CL[["A"]], TRUE); ln(m[["Ac"]], y[["Ac"]], core_old, y[["Ac"]], CL[["A"]]); bend(core_old, y[["Bs"]], stubc, yc, CL[["B"]]); bend(core_old, y[["Ap"]], stubc, yc, CL[["Ap"]]); bend(core_old, y[["Ac"]], stubc, yc, CL[["A"]])
ln(stubc, yc, m[["c1"]], yc, INK); ln(m[["c1"]], sp[[1]], m[["c1"]], yc2, INK); ln(m[["c1"]], sp[[1]], 0, sp[[1]], INK); ln(m[["c1"]], yc2, m[["c2"]], yc2, INK); ln(m[["c2"]], sp[[2]], m[["c2"]], yc3, INK); ln(m[["c2"]], sp[[2]], 0, sp[[2]], INK); ln(m[["c2"]], yc3, m[["c3"]], yc3, INK); ln(m[["c3"]], sp[[3]], m[["c3"]], sp[[4]], INK); for (k in 3:4) ln(m[["c3"]], sp[[k]], 0, sp[[k]], INK)
ln(stubr, y[["r"]], 0, y[["r"]], INK)

# the splits and their ages
rim <- function(x, yy, s, ...) { for (a in seq(0, 2*pi, length.out=13)[-1]) text(x + .14*cos(a)*strwidth("M"), yy + .20*sin(a)*strheight("M"), s, col="white", ...); text(x, yy, s, col=INK, ...) }
dot <- function(e, yy, pch=21, side=-1) { points(-m[[e]], yy, pch=pch, bg=if (pch == 23) INK else "white", col=if (pch == 23) "white" else INK, cex=if (pch == 23) 1.7 else 1.05, lwd=1.4); rim(-m[[e]] + side*.011*XL, yy - .20, sprintf("%.0f", m[[e]]), adj=c(if (side < 0) 1 else 0, .5), cex=.92, font=2) }
dot("root", mean(c(1, yR))); dot("AB", yR, 23); dot("AA", ySA, 23); dot("B", ySB); dot("Ap", y[["Ap"]]); dot("Ac", y[["A"]]); dot("Ar", y[["A"]], side=1); dot("c1", yc, side=1); dot("c2", yc2, side=1); dot("c3", yc3, side=1)
tx <- function(x, yy, s, col=INK, cex=.88, adj=.5, ...) text(x, yy, s, col=col, cex=cex, adj=c(adj, .5), ...)
tx(-.78*regia_old, y[["r"]] - .17, "regia becomes hexaploid", cex=.84); tx(-.78*regia_old, y[["r"]] + .19, sprintf("any time after %.0f", regia_old), SUB, .78)
tx(-(core_old + core_young)/2, y[["Bs"]] + .64, "the core species become hexaploid, once", cex=.84); tx(-(core_old + core_young)/2, y[["Bs"]] + 1.00, sprintf("between %.0f and %.0f", core_old, core_young), SUB, .78)
tx(-(m[["Ar"]] - 2.2*nx), mean(y[c("Bf","rB1")]), "from the flytrap side", SUB, .76, 0); tx(-(m[["Ac"]] - .9*nx), mean(c(y[["rB2"]] + .25, y[["Ac"]] - .30)), "from the sundew side", SUB, .76, 0)

# right: the plants of today, and what they carry
box <- function(x, yy, k) rect(x, yy - .15, x + .017*XL, yy + .15, col=CL[[k]], border=NA); who <- function(yy, name, sets, small="", font=3) { for (j in seq_along(sets)) box(.012*XL + (j - 1)*.020*XL, yy, sets[j]); tx(.085*XL, yy, name, cex=1.05, adj=0, font=font); if (nzchar(small)) tx(.085*XL, yy + .36, small, SUB, .74, 0) }
tx(.012*XL, 1, "Nepenthes", cex=1.05, adj=0, font=3); who(mean(y[c("A","Bf")]), "Dionaea", c("A","B")); who(y[["r"]], "D. regia", c("A","Ap","B"), "B from both sides"); for (k in names(sp)) who(sp[[k]], paste("D.", k), c("A","Ap","B"), if (k %in% LATER) "doubled again later, not dated" else "")
segments(.318*XL, sp[[1]] - .2, .318*XL, sp[[4]] + .2, col=SUB); tx(.332*XL, mean(sp[c(1,4)]), "core species", SUB, .8, .5, srt=90)
text(-g, 10.35, g, cex=.85, col=SUB); tx(-XL/2, 10.80, "million years ago", SUB, .88)
key <- c("A","A\u2032","B"); for (j in 1:3) { x <- (.012 + .055*(j - 1))*XL; rect(x, -.62, x + .017*XL, -.32, col=CL[[j]], border=NA); tx(x + .022*XL, -.47, key[j], cex=.95, adj=0, font=2) }
tx(-XL, -.62, "When the subgenomes parted, and where they came together", cex=1.3, adj=0, font=2); tx(-XL, -.12, "Dots: two lines part (million years, bars 95%). Funnels: lines come together somewhere in here. Trees cannot date that, only set limits", SUB, .80, 0)
if (nzchar(NOTE)) tx(.35*XL, -.12, NOTE, "#B3261E", .8, 1, font=2); invisible(dev.off())
cat(sprintf("  regia's cross: after %.0f Ma. Hexaploidy of the core species: between %.0f and %.0f Ma\n  wrote DR/fig/trees/4_time_tree.png\n", regia_old, core_old, core_young))
