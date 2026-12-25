#!/usr/bin/env Rscript
# ============================================================================
# DR44 -- the two pictures of where regia comes from, drawn from DR43's files
#
# 7 along regia's chromosomes: one tick per gene of A, A' and B. Up = next to
#   the core species, down = next to Dionaea. Taken from the trees whose fourth
#   copy is regia's own: its pull goes to the third answer, which has no tick,
#   so neither side is favoured. Dionaea has no A'; for A' it stands with its A
# 8 which side each part comes from, without the pull (DR43_sides.csv)
#
# Prints whether neighbouring genes give the same answer (stretches).
#
# IN   DR/out/DR43_fourth_copy.csv, DR43_sides.csv, DR35_copies.csv,
#      DR02_blocks.csv, DR02_blocks_without_label.csv
# OUT  DR/fig/trees/7_regia_along_the_chromosomes.png, 8_which_side.png
# RUN  Rscript DR/DR44_regia_figures.R        about 20 seconds
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
options(width=170, dplyr.summarise.inform=FALSE); setwd(Sys.getenv("SUBG_BASE", getwd())); source("DR/phasing_functions.R"); dir.create("DR/fig/trees", showWarnings=FALSE, recursive=TRUE); set.seed(42)
INK <- "#262624"; SUB <- "#66645F"; COR <- "#2E6FB0"; DIO <- "#6A4C93"; MID <- "#B9B6AD"; CL <- c(A="#1D9E75", Ap="#86CDB2", B="#D85A30"); PARTS <- c("A","Ap","B"); NAME <- c(A="A", Ap="A\u2032", B="B"); NOTE <- Sys.getenv("FIG_NOTE")
num <- function(c) as.integer(sub("\\D*(\\d+).*", "\\1", c)); pr <- function(d) print(as.data.frame(d), row.names=FALSE)
F4 <- read_csv("DR/out/DR43_fourth_copy.csv", show_col_types=FALSE); SI <- read_csv("DR/out/DR43_sides.csv", show_col_types=FALSE); C <- read_csv("DR/out/DR35_copies.csv", show_col_types=FALSE)
R <- bind_rows(read_csv("DR/out/DR02_blocks.csv", show_col_types=FALSE), read_csv("DR/out/DR02_blocks_without_label.csv", show_col_types=FALSE)) %>% filter(genome == "Drosera_regia") %>% arrange(chr, first_mb)

# ---- one answer per gene: -1 next to Dionaea, +1 next to the core species, 0 neither. Two core species that disagree give none
P <- F4 %>% filter(fourth == "regia", answer > 0) %>% group_by(locus, part) %>% filter(n_distinct(answer) == 1) %>% slice(1) %>% ungroup() %>% transmute(locus, part, x=c(-1, 1, 0)[answer]) %>%
  inner_join(C %>% filter(genome == "Drosera_regia", sub %in% paste0("regia_", PARTS)) %>% transmute(locus, part=sub("regia_", "", sub), chr, mb) %>% arrange(locus, part, mb) %>% distinct(locus, part, .keep_all=TRUE), by=c("locus","part")) %>% mutate(block=block_of(R, "Drosera_regia", chr, mb)) %>% arrange(part, chr, mb)
alike <- function(x, b) { x <- x - mean(x); n <- length(x); s <- 0; m <- 0; for (k in 1:10) if (n > k) { i <- seq_len(n - k); ok <- b[i] == b[i + k] & !is.na(b[i]) & !is.na(b[i + k]); s <- s + sum(x[i][ok]*x[i + k][ok]); m <- m + sum(ok) }; s/m/mean(x^2) }
cat("\n  do neighbouring genes of regia give the same answer? (likeness up to 10 votes apart; 0 = mixed like shuffled cards)\n\n")
pr(bind_rows(lapply(PARTS, function(p) { q <- P[P$part == p, ]; if (nrow(q) < 40) return(NULL); o <- alike(q$x, q$block); z <- vapply(1:999, function(i) alike(sample(q$x), q$block), 0); data.frame(part=sub("p", "'", p), genes=nrow(q), `next to Dionaea %`=round(100*mean(q$x < 0)), `next to the core %`=round(100*mean(q$x > 0)), likeness=round(o, 3), `if shuffled`=sprintf("%.3f to %.3f", quantile(z, .025), quantile(z, .975)), p=(1 + sum(z >= o))/1000, check.names=FALSE) })))

# ---- a check without any core species: is regia's distance to Dionaea shorter in A than in B? If regia's A comes from Dionaea's side and its B does not, it is
DS <- read_csv("DR/out/DR34_distances.csv", show_col_types=FALSE); U <- C %>% filter(!is.na(sub)) %>% select(locus, tip, sub); E <- bind_rows(DS, DS %>% rename(a=b, b=a)) %>% inner_join(U %>% rename(a=tip, sa=sub), by=c("locus","a")) %>% inner_join(U %>% rename(b=tip, sb=sub), by=c("locus","b"))
WD <- E %>% group_by(locus, sa, sb) %>% summarise(d=mean(d)) %>% ungroup(); LO <- unique(WD$locus); key <- paste(WD$locus, WD$sa, WD$sb); dd <- function(a, b) vapply(b, function(z) WD$d[match(paste(LO, a, z), key)], numeric(length(LO)))
core <- c("capensis","binata","paradoxa","scorpioides"); ratio <- function(what, x, y) { v <- rowMeans(log(x/y), na.rm=TRUE); v <- v[is.finite(v)]; if (length(v) < 40) return(NULL); b <- replicate(999, median(sample(v, replace=TRUE))); data.frame(distance=what, loci=length(v), ratio=round(exp(median(v)), 3), `95% range`=sprintf("%.3f to %.3f", exp(quantile(b, .025)), exp(quantile(b, .975))), check.names=FALSE) }
cat("\n  distances at the same loci, 1 = equally old in both:\n\n"); pr(bind_rows(ratio("regia to Dionaea, in A over in B", dd("regia_A", "Dionaea_A"), dd("regia_B", "Dionaea_B")), ratio("core species to Dionaea, in A over in B (control)", dd("Dionaea_A", paste0(core, "_A")), dd("Dionaea_B", paste0(core, "_B"))), ratio("regia to core species, in A over in B", dd("regia_A", paste0(core, "_A")), dd("regia_B", paste0(core, "_B"))), ratio("regia to core species, in A over in A'", dd("regia_A", paste0(core, "_A")), dd("regia_Ap", paste0(core, "_Ap")))))

# ---- 7: along the chromosomes
R$sub <- R$label; m <- C %>% filter(genome == "Drosera_regia", !is.na(lineage)) %>% mutate(b=block_of(R, genome, chr, mb)) %>% filter(!is.na(b)) %>% count(b, lineage) %>% arrange(b, desc(n)) %>% distinct(b, .keep_all=TRUE); R$sub[m$b] <- m$lineage
ch <- unique(R$chr); ch <- ch[order(num(ch), ch)]; end <- max(R$last_mb); at <- function(f) (f*1.11 - .09)*end
png("DR/fig/trees/7_regia_along_the_chromosomes.png", width=1600, height=(1.75 + .42*length(ch))*160, res=160, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK)
plot(NA, xlim=c(-.09, 1.02)*end, ylim=c(length(ch) + 1.1, -2.8), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i"); text(at(.012), -2.35, "Who is next to each gene of D. regia?", adj=c(0,.5), font=2, cex=1.15, col=INK)
for (i in 1:3) { x <- at(c(.012, .062, .118)[i]); rect(x, -1.75, x + .014*end, -1.47, col=CL[i], border=NA); text(x + .018*end, -1.61, NAME[i], adj=c(0,.5), cex=.8, col=INK) }
for (i in 1:2) { x <- at(c(.20, .47)[i]); segments(x, -1.84, x, -1.38, col=c(COR, DIO)[i], lwd=2.5); text(x + .008*end, -1.61, c("up: next to the core species", "down: next to Dionaea")[i], adj=c(0,.5), cex=.8, col=INK) }
text(at(.012), -.95, "Dionaea has no A\u2032. For A\u2032, down means next to Dionaea's A.", adj=c(0,.5), cex=.75, col=SUB)
for (i in seq_along(ch)) { u <- R[R$chr == ch[i], ]; text(-.012*end, i, sub("_.*", "", ch[i]), adj=c(1,.5), cex=.7, col=SUB); rect(u$first_mb, i - .08, u$last_mb, i + .08, col=ifelse(is.na(CL[u$sub]), "#E4E2DC", CL[u$sub]), border=NA); q <- P[P$chr == ch[i] & P$x != 0, ]; if (nrow(q)) segments(q$mb, i - sign(q$x)*.11, q$mb, i - sign(q$x)*.40, col=ifelse(q$x > 0, COR, DIO), lwd=1.1, lend=1) }
s <- pretty(c(0, end/4), 2)[2]; segments(.98*end - s, length(ch) + .85, .98*end, length(ch) + .85, lwd=1.5, col=SUB); text(.97*end - s, length(ch) + .85, paste(s, "Mb"), adj=c(1,.5), cex=.7, col=SUB); if (nzchar(NOTE)) text(1.01*end, -2.35, NOTE, adj=c(1,.5), col="#B3261E", font=2, cex=.8); invisible(dev.off())

# ---- 8: which side
png("DR/fig/trees/8_which_side.png", width=1536, height=1120, res=160, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK); plot(NA, xlim=c(0, 96), ylim=c(70, 0), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i")
text(2, 3.2, "Which side does each part of D. regia come from?", adj=c(0,.5), font=2, cex=1.3, col=INK); text(2, 6.4, "Share of genes that give each answer. Dashed line: 33%, nothing to find. Thin lines: 95% range", adj=c(0,.5), cex=.82, col=SUB)
X <- c(18, 38, 58); W <- 13; S <- .17; line <- function(x0, y0, x1, y1) segments(x0, y0, x1, y1, lwd=2.4, col=INK, lend=2)
for (i in 1:3) { x <- X[i] + 1; y <- 13; ys <- y + c(-2.2, 0, 2.2); line(x + 2.3, ys[1], x + 4.4, ys[1]); line(x + 2.3, ys[2], x + 4.4, ys[2]); line(x + 2.3, ys[1], x + 2.3, ys[2]); line(x + .6, y - 1.1, x + 2.3, y - 1.1); line(x + .6, y - 1.1, x + .6, ys[3]); line(x + .6, ys[3], x + 4.4, ys[3]); t <- list(c("regia","Dionaea","core"), c("regia","core","Dionaea"), c("Dionaea","core","regia"))[[i]]; text(x + 5.1, ys, t, adj=c(0,.5), cex=.82, font=ifelse(t == "core", 1, 3), col=INK) }
for (j in 1:3) { p <- PARTS[j]; y <- c(28.5, 45.5, 62)[j]; k <- SI[SI$part == p, ]; if (nrow(k) < 3) next; v <- 100*k$share; lo <- 100*k$low; hi <- 100*k$high; b <- which.max(v); sure <- k$redraws[1] >= .975
  rect(2, y - 6.2, 3.2, y - .6, col=CL[p], border=NA); text(4.4, y - 4.7, NAME[p], adj=c(0,.5), font=2, cex=1.25, col=INK); text(4.4, y - 1.7, paste(format(k$loci[1], big.mark=","), "genes"), adj=c(0,.5), cex=.82, col=SUB)
  rect(X, y - v*S, X + W, y, col=ifelse(seq_along(v) == b & sure, c(DIO, COR, INK)[b], MID), border=NA); segments(X[1] - 1.5, y, X[3] + W + 1.5, y, col=INK); segments(X[1] - 1.5, y - 100/3*S, X[3] + W + 1.5, y - 100/3*S, lty=3, col=INK); segments(X + W/2, y - lo*S, X + W/2, y - hi*S, lwd=1.6, col=INK); text(X + W/2, y + 1.7, sprintf("%.0f%%", v), font=2, cex=.95, col=INK)
  text(76, y - 4, if (!sure) "No clear answer" else c("From Dionaea's side","From the core species'\nside","Dionaea and the core\nspecies together")[b], adj=c(0,.5), cex=.9, font=2, col=if (sure) c(DIO, COR, INK)[b] else SUB) }
text(2, 67.6, "Dionaea has no A\u2032. In that row it stands with its A.", adj=c(0,.5), cex=.78, col=SUB); if (nzchar(NOTE)) text(94, 3.2, NOTE, adj=c(1,.5), col="#B3261E", font=2, cex=.8); invisible(dev.off())
cat("\n  wrote DR/fig/trees/7_regia_along_the_chromosomes.png, 8_which_side.png\n")
