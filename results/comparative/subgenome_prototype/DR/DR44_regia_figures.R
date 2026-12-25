#!/usr/bin/env Rscript
# ============================================================================
# DR44 -- who is next to regia's A, A' and B? One vote per gene
#
# The trees are the ones that went into ASTRAL (DR34): one per locus, with every
# copy of every species. In such a tree, who is next to regia's B copy: Dionaea's
# B, the core species' B, or neither (those two sit together, regia outside)?
# The outgroup is the whole other half of the tree: all A and A' copies and
# Nepenthes. For regia's A and A' it is all B copies and Nepenthes.
# Dionaea has no A'. For A' the question is: next to the core species' A' or next
# to Dionaea's A?
# A tree holds up to four core species and many outgroup copies. Every
# combination is asked, and what most of them say is the vote of the gene.
#
# HOW TO READ IT  a plain split with slow sorting gives one winner and two equal
#             losers. Two winners and one loser is what a mix gives: some genes
#             from one side, some from the other. Two errors can look like that,
#             so the shares are given three times:
#   all genes
#   without the fastest third      at fast loci the copies of the core species drift
#             outwards in the tree and leave regia and Dionaea as a pair. Speed:
#             how far the core species are from each other (as in DR39)
#   only trees with A and B apart  one branch has all A and A' copies on one side
#             and all B copies on the other. If Dionaea's A has overwritten its B
#             (gene conversion), that B sits among the A copies, outside the B
#             half, and leaves regia with the core species. Those trees are out
#             here, and so are wrong labels
# PALE PARTS  a block is drawn from its first to its last gene that has a Delta.
#             Genes beyond it, up to half-way to the next block, carry its label
#             as well. Are those labels as good as the others? Test: is the copy
#             closer to a core species' copies with the same label?
#
# IN   DR/out/DR34_distances.csv, DR35_copies.csv, DR02_blocks.csv,
#      DR02_blocks_without_label.csv, DR/in_silico_votes.csv (the same votes in
#      made-up genomes)
# OUT  DR/out/DR44_votes.csv
#      DR/fig/trees/7_regia_along_the_chromosomes.png, 8_which_side.png
# RUN  Rscript DR/DR44_regia_figures.R        under a minute
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
options(width=170, dplyr.summarise.inform=FALSE); setwd(Sys.getenv("SUBG_BASE", getwd())); source("DR/phasing_functions.R"); dir.create("DR/fig/trees", showWarnings=FALSE, recursive=TRUE); set.seed(44)
pr <- function(d) print(as.data.frame(d), row.names=FALSE); num <- function(c) as.integer(sub("\\D*(\\d+).*", "\\1", c)); NOTE <- Sys.getenv("FIG_NOTE"); TIE <- 5e-4
core <- c("capensis","binata","paradoxa","scorpioides"); PARTS <- c("A","Ap","B"); NAME <- c(A="A", Ap="A\u2032", B="B"); PLAIN <- c(A="A", Ap="A'", B="B")
C <- read_csv("DR/out/DR35_copies.csv", show_col_types=FALSE) %>% filter(!is.na(sub)); D <- read_csv("DR/out/DR34_distances.csv", show_col_types=FALSE)
BLK <- read_csv("DR/out/DR02_blocks.csv", show_col_types=FALSE) %>% filter(genome == "Drosera_regia"); NOL <- read_csv("DR/out/DR02_blocks_without_label.csv", show_col_types=FALSE) %>% filter(genome == "Drosera_regia")

# ---- path lengths in the gene trees, unit against unit (mean over capensis' twins): d[locus, unit, unit]
E <- D %>% inner_join(C %>% select(locus, a=tip, sa=sub), by=c("locus","a")) %>% inner_join(C %>% select(locus, b=tip, sb=sub), by=c("locus","b")); E <- bind_rows(E, E %>% rename(sa=sb, sb=sa)) %>% group_by(locus, sa, sb) %>% summarise(d=mean(d)) %>% ungroup()
L <- sort(unique(E$locus)); U <- sort(unique(C$sub)); d <- array(NA_real_, c(length(L), length(U), length(U)), list(NULL, U, U)); d[cbind(match(E$locus, L), match(E$sa, U), match(E$sb, U))] <- E$d; has <- function(u) L %in% C$locus[C$sub %in% u]
# four copies in a tree: which two pairs? 1 = regia + Dionaea, 2 = regia + core, 3 = Dionaea + core, NA = one of them is missing, or a tie
pairs_of <- function(r, x, y, z) { s <- cbind(d[, r, x] + d[, y, z], d[, r, y] + d[, x, z], d[, x, y] + d[, r, z]); m <- pmin(s[,1], s[,2], s[,3]); one <- rowSums(s < m + TIE); w <- max.col(-replace(s, is.na(s), 1e9), ties.method="first"); ifelse(is.na(one) | one != 1, NA, w) }
half <- function(p) intersect(c("Nepenthes", if (p == "B") c("Dionaea_A", paste0(rep(c("regia", core), each=2), c("_A","_Ap"))) else paste0(c("Dionaea","regia", core), "_B")), U)
vote <- function(p, species=core, only=rep(TRUE, length(L))) { n <- matrix(0, length(L), 3); for (s in species) for (z in half(p)) { w <- pairs_of(paste0("regia_", p), if (p == "B") "Dionaea_B" else "Dionaea_A", paste0(s, "_", p), z); i <- which(!is.na(w) & only); n[cbind(i, w[i])] <- n[cbind(i, w[i])] + 1 }
  top <- pmax(n[,1], n[,2], n[,3]); ifelse(top > 0 & rowSums(n == top) == 1, max.col(n, ties.method="first"), NA) }
speed <- function(p) { k <- combn(core, 2); rowMeans(apply(k, 2, function(q) { x <- d[, paste0(q[1], "_", p), paste0(q[2], "_", p)]; log2(pmax(x, 1e-3)/median(x, na.rm=TRUE)) }), na.rm=TRUE) }
V <- bind_rows(lapply(PARTS, function(p) data.frame(locus=L, part=p, vote=vote(p), speed=speed(p)) %>% filter(!is.na(vote)) %>% mutate(speed=ifelse(is.finite(speed), speed, NA), third=c("slow","middle","fast")[pmin(3, 1 + floor(3*(rank(speed, ties.method="first", na.last="keep") - .5)/sum(!is.na(speed))))])))
# trees with A and B apart: for any two A copies and any two B copies, the A copies pair up and the B copies pair up
AA <- intersect(c("Dionaea_A", paste0(rep(c("regia", core), each=2), c("_A","_Ap"))), U); BB <- intersect(paste0(c("Dionaea","regia", core), "_B"), U); apart <- rep(TRUE, length(L)); ka <- combn(AA, 2); kb <- combn(BB, 2)
for (i in seq_len(ncol(ka))) for (j in seq_len(ncol(kb))) { a <- ka[, i]; b <- kb[, j]; x <- pmin(d[, a[1], b[1]] + d[, a[2], b[2]], d[, a[1], b[2]] + d[, a[2], b[1]]) - d[, a[1], a[2]] - d[, b[1], b[2]]; apart <- apart & (is.na(x) | x > TIE) }
V$apart <- apart[match(V$locus, L)]; write_csv(V, "DR/out/DR44_votes.csv")

# ---- the numbers
tally3 <- function(v) tabulate(v, 3); pc <- function(k) round(100*k/sum(k)); pf <- function(p) ifelse(p < .001, sprintf("%.0e", p), sprintf("%.3f", p)); losers <- function(k) { s <- sort(k, decreasing=TRUE); pf(binom.test(s[2], s[2] + s[3])$p.value) }
row <- function(name, v) { k <- tally3(v); if (sum(k) < 20) return(NULL); q <- pc(k); data.frame(genes_of_regia=name, genes=sum(k), `next to Dionaea %`=q[1], `next to the core %`=q[2], `next to neither %`=q[3], `p: second = third?`=losers(k), check.names=FALSE) }
cat("\n  WHO IS NEXT TO EACH GENE OF REGIA? One vote per gene, from the gene tree of its locus\n  a plain split gives one winner and two equal losers (last p not small). Two winners: a mix, or an error\n\n")
pr(bind_rows(lapply(PARTS, function(p) { v <- V[V$part == p, ]; bind_rows(row(paste0(PLAIN[p], ", all"), v$vote), row(paste0(PLAIN[p], ", without the fastest third"), v$vote[v$third %in% c("slow","middle")]), row(paste0(PLAIN[p], ", only trees with A and B apart"), v$vote[v$apart])) })))
ab <- function(k) pf(suppressWarnings(chisq.test(rbind(tally3(V$vote[V$part == "A" & k]), tally3(V$vote[V$part == "B" & k])))$p.value))
cat(sprintf("\n  A and B sit in the same plants, so a plain split gives both the same three shares. Do they have them?\n  p = %s for all genes, %s without the fastest third, %s for trees with A and B apart\n", ab(TRUE), ab(V$third %in% c("slow","middle")), ab(V$apart)))
# two plants with an A and a B copy each: A with A and B with B is right. Each plant's own two side by side: overwritten, or alike. Crosswise: noise, which makes both errors equally often
own <- function(P, Q) { u <- function(p, l) if (p == "core") paste0(core, l) else paste0(p, l); n <- matrix(0, length(L), 3); for (p in u(P, "")) for (q in u(Q, "")) for (a in intersect(paste0(p, c("_A","_Ap")), U)) for (b in intersect(paste0(q, c("_A","_Ap")), U)) { w <- pairs_of(a, b, paste0(p, "_B"), paste0(q, "_B")); i <- which(!is.na(w)); n[cbind(i, w[i])] <- n[cbind(i, w[i])] + 1 }
  top <- pmax(n[,1], n[,2], n[,3]); k <- tally3(ifelse(top > 0 & rowSums(n == top) == 1, max.col(n, ties.method="first"), NA)); data.frame(plants=paste(P, "and", Q), genes=sum(k), `A with A, B with B %`=round(100*k[1]/sum(k), 1), `own two side by side %`=round(100*k[2]/sum(k), 1), `crosswise %`=round(100*k[3]/sum(k), 1), check.names=FALSE) }
O <- bind_rows(own("Dionaea","regia"), own("Dionaea","core"), own("regia","core")); x <- O[[4]] - O[[5]]; cat("\n  has a plant's A copy overwritten its B copy, or the other way round? Then its own two sit side by side, more often than crosswise:\n\n"); pr(O)
cat(sprintf("\n  too often side by side: Dionaea %.0f%%, regia %.0f%%, core species %.0f%%. Dionaea in made-up plants: -1 to 6%% without overwriting, 11%% where 12%% of its B copies are overwritten\n", (x[1] + x[2] - x[3])/2, (x[1] + x[3] - x[2])/2, (x[2] + x[3] - x[1])/2))

# ---- where the copies are, and which of them carry a label from next door
G <- C %>% filter(genome == "Drosera_regia") %>% mutate(part=sub("regia_", "", sub), i=block_of(BLK, genome, chr, mb), inside=mb >= BLK$first_mb[i] & mb <= BLK$last_mb[i])
ok <- vapply(seq_len(nrow(G)), function(j) { k <- match(G$locus[j], L); if (is.na(k)) return(NA_real_); r <- G$sub[j]; m <- vapply(core, function(s) { a <- suppressWarnings(min(d[k, r, paste0(s, c("_A","_Ap"))], na.rm=TRUE)); b <- d[k, r, paste0(s, "_B")]; if (!is.finite(a) || is.na(b) || abs(a - b) < TIE) NA else (a < b) == (G$part[j] != "B") }, NA); if (all(is.na(m))) NA else mean(m, na.rm=TRUE) }, 0)
cat("\n  are the labels in the pale parts of figure 7 as good? Copies that are closer to a core species' copies with the same label (50% = by chance):\n\n"); pr(G %>% mutate(ok=ok) %>% filter(!is.na(ok), !is.na(inside), ok != .5) %>% group_by(where=ifelse(inside, "between a block's first and last gene with a Delta", "beyond them (pale)")) %>% summarise(copies=n(), `same label is closer %`=round(100*mean(ok > .5), 1)))

# ---- the drawings
INK <- "#262624"; SUB <- "#66645F"; COR <- "#2E6FB0"; DIO <- "#6A4C93"; NO <- "#D9D6CE"; CL <- c(A="#1D9E75", Ap="#86CDB2", B="#D85A30"); pale <- function(x) vapply(x, function(k) if (is.na(k)) "#F0EEE9" else { z <- col2rgb(k); rgb(t(255 - (255 - z)*.32), maxColorValue=255) }, "")
P <- V %>% inner_join(G %>% arrange(locus, part, mb) %>% distinct(locus, part, .keep_all=TRUE) %>% select(locus, part, chr, mb), by=c("locus","part"))
BLK$part <- BLK$label; m <- G %>% filter(!is.na(i)) %>% count(i, part) %>% arrange(i, desc(n)) %>% distinct(i, .keep_all=TRUE); BLK$part[m$i] <- m$part
ends <- all_genes() %>% filter(genome == "Drosera_regia") %>% group_by(chr) %>% summarise(from=min(mb), to=max(mb)); R <- (if (nrow(NOL)) bind_rows(BLK, NOL %>% mutate(part=NA_character_)) else BLK) %>% inner_join(ends, by="chr") %>% mutate(lo=pmax(lo, from), hi=pmin(hi, to)) %>% arrange(chr, first_mb)
ch <- unique(R$chr); ch <- ch[order(num(ch), ch)]; n <- length(ch); far <- max(R$hi); H <- 1.42 + .40*n + 2.18
png("DR/fig/trees/7_regia_along_the_chromosomes.png", width=12.6*160, height=H*160, res=160, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK); plot(NA, xlim=c(0, 12.6), ylim=c(H, 0), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i")
tx <- function(x, y, s, col=INK, cex=.8, adj=0, ...) text(x, y, s, col=col, cex=cex, adj=c(adj, .5), ...); X <- function(mb) .75 + mb/far*6.95; Y <- function(k) 1.42 + .40*(k - .5)
tx(.2, .27, "Who is next to each gene of D. regia?", cex=1.25, font=2); if (nzchar(NOTE)) tx(7.6, .27, NOTE, "#B3261E", .9, 1, font=2)
for (k in 1:3) { x <- c(.2, .62, 1.10)[k]; rect(x, .62, x + .16, .76, col=CL[k], border=NA); tx(x + .22, .69, NAME[k]) }
rect(c(1.58, 1.66), .62, c(1.66, 1.74), .76, col=pale(CL[c("A","B")]), border=NA); tx(1.80, .69, "pale: too few genes with a \u0394, label taken from the nearest block"); rect(6.42, .62, 6.58, .76, col="#C9C6BD", border=NA); tx(6.64, .69, "no label")
segments(c(.24, 3.05), .95, c(.24, 3.05), 1.15, col=c(COR, DIO), lwd=2.6); tx(.34, 1.05, "up: next to the core species"); tx(3.15, 1.05, "down: next to Dionaea")
bx <- c(8.30, 9.73, 11.16); bw <- 1.0; bar <- function(j, y, v, h, big=FALSE) { k <- tally3(v); if (sum(k) < 5) return(invisible()); s <- k/sum(k); x <- bx[j]; rect(x, y - h, x + bw, y + h, col=NO, border=NA); rect(x, y - h, x + s[1]*bw, y + h, col=DIO, border=NA); rect(x + (1 - s[2])*bw, y - h, x + bw, y + h, col=COR, border=NA); segments(x + bw*c(1, 2)/3, y - h, x + bw*c(1, 2)/3, y + h, col="white", lwd=1, lty=3)
  tx(x + bw + .05, y, format(sum(k), big.mark=","), SUB, .62); if (big) { q <- pc(k); tx(x + .05, y, q[1], "white", .8, font=2); tx(x + bw - .05, y, q[2], "white", .8, 1, font=2); tx(x + bw*(s[1] + (1 - s[1] - s[2])/2), y, q[3], INK, .8, .5) } }
tx(bx[1], .27, "The votes, chromosome by chromosome", cex=1, font=2); for (j in 1:3) { rect(bx[j], .60, bx[j] + .16, .74, col=CL[j], border=NA); tx(bx[j] + .22, .67, NAME[j], cex=1, font=2); tx(bx[j], 1.05, "Dionaea", DIO, .7); tx(bx[j] + bw, 1.05, "core", COR, .7, 1) }
for (k in seq_along(ch)) { r <- R[R$chr == ch[k], ]; y <- Y(k); tx(.62, y, sub("_.*", "", ch[k]), SUB, .72, 1); co <- unname(CL[r$part]); rect(X(r$lo), y - .032, X(r$hi), y + .032, col=pale(co), border=NA); rect(X(r$first_mb), y - .032, X(r$last_mb), y + .032, col=ifelse(is.na(co), "#C9C6BD", co), border=NA)
  q <- P[P$chr == ch[k] & P$vote < 3, ]; if (nrow(q)) { s <- ifelse(q$vote == 2, -1, 1); segments(X(q$mb), y + s*.045, X(q$mb), y + s*.155, col=ifelse(q$vote == 2, COR, DIO), lwd=1, lend=1) }; for (j in 1:3) bar(j, y, P$vote[P$chr == ch[k] & P$part == PARTS[j]], .075) }
s <- pretty(c(0, far/4), 2)[2]; y <- Y(n) + .42; segments(X(far - s), y, X(far), y, lwd=1.5, col=SUB); tx(X(far - s) - .08, y, paste(s, "Mb"), SUB, .7, 1)
y <- Y(n) + c(.62, 1.02, 1.42); segments(8.0, y[1] - .28, 12.45, y[1] - .28, col=MID <- "#B9B6AD"); tx(8.18, y[1], "All genes, %", INK, .8, 1); tx(8.18, y[2], "Without the fastest third, %", INK, .8, 1); tx(8.18, y[3], "Only trees with A and B apart, %", INK, .8, 1); for (j in 1:3) { v <- V[V$part == PARTS[j], ]; bar(j, y[1], v$vote, .13, TRUE); bar(j, y[2], v$vote[v$third %in% c("slow","middle")], .13, TRUE); bar(j, y[3], v$vote[v$apart], .13, TRUE) }
tx(8.30, y[3] + .36, "Grey: next to neither, the core species and Dionaea sit together. Dotted: 33%, by chance.", SUB, .62); tx(8.30, y[3] + .54, "Dionaea has no A\u2032. For A\u2032 it stands with its A.", SUB, .62); invisible(dev.off())

# ---- 8: the shares, next to what made-up genomes give
S <- read_csv("DR/in_silico_votes.csv", comment="#", show_col_types=FALSE)
png("DR/fig/trees/8_which_side.png", width=11*160, height=6.6*160, res=160, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK); plot(NA, xlim=c(0, 11), ylim=c(6.6, 0), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i")
tx(.2, .3, "Where do the three parts of D. regia come from?", cex=1.25, font=2); tx(.2, .62, "Share of genes that give each answer, only trees that keep A and B apart. Dashed: 33%, by chance", SUB, .8); if (nzchar(NOTE)) tx(10.8, .3, NOTE, "#B3261E", .9, 1, font=2)
ln <- function(x0, y0, x1, y1) segments(x0, y0, x1, y1, lwd=2, col=INK, lend=2); icon <- function(x, y, t) { ln(x + .2, y - .16, x + .36, y - .16); ln(x + .2, y, x + .36, y); ln(x + .2, y - .16, x + .2, y); ln(x + .05, y - .08, x + .2, y - .08); ln(x + .05, y - .08, x + .05, y + .16); ln(x + .05, y + .16, x + .36, y + .16); for (i in 1:3) tx(x + .41, y + c(-.16, 0, .16)[i], t[i], cex=.66, font=ifelse(t[i] == "core", 1, 3)) }
three <- list(c("regia","Dionaea","core"), c("regia","core","Dionaea"), c("Dionaea","core","regia")); bars <- function(x0, y, k) { q <- 100*k/sum(k); x <- x0 + c(0, 1.15, 2.3); rect(x, y - q*.0205, x + .85, y, col=c(DIO, COR, "#B9B6AD"), border=NA); segments(x0 - .1, y, x0 + 3.25, y, col=INK); segments(x0 - .1, y - 100/3*.0205, x0 + 3.25, y - 100/3*.0205, lty=2, col=INK); tx(x + .425, y + .13, sprintf("%.0f%%", q), cex=.85, adj=.5, font=2) }
XL <- 1.55; XR <- 7.15; tx(XL - .1, 1.02, "D. regia", cex=1, font=4); tx(5.25, 1.02, "Made-up plants with a known origin", cex=1, font=2); segments(5.0, .95, 5.0, 6.3, col="#D5D2C9"); for (i in 1:3) { icon(XL + c(0, 1.15, 2.3)[i] - .12, 1.45, three[[i]]); icon(XR + c(0, 1.15, 2.3)[i] - .12, 1.45, three[[i]]) }
for (j in 1:3) { y <- 2.95 + (j - 1)*1.5; v <- V[V$part == PARTS[j] & V$apart, ]; rect(.2, y - .62, .32, y, col=CL[j], border=NA); tx(.42, y - .47, NAME[j], cex=1.25, font=2); tx(.42, y - .12, paste(format(nrow(v), big.mark=","), "genes"), SUB, .75); if (nrow(v)) bars(XL, y, tally3(v$vote))
  s <- S[j, ]; tx(XR - 1.9, y - .56, strsplit(s$history, "|", fixed=TRUE)[[1]][1], cex=.8); tx(XR - 1.9, y - .36, strsplit(s$history, "|", fixed=TRUE)[[1]][2], cex=.8); bars(XR, y, c(s$dionaea, s$core, s$neither)) }
invisible(dev.off()); cat("\n  wrote DR/out/DR44_votes.csv, DR/fig/trees/7_regia_along_the_chromosomes.png, 8_which_side.png\n")
