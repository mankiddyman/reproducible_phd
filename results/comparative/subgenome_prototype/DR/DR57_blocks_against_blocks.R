#!/usr/bin/env Rscript
# ============================================================================
# DR57 -- figure S10: how the A copies are sorted into A and A'
#
# Shows what DR35 does, in its own order. No label is made here.
#
# 1 TREE    if no copy were lost, the gene tree of a locus would have two halves, each
#           with all four core species: A and A' are older than the species (a sketch)
# 2 LOSS    at most loci copies are lost. Of two genes that are left one can only say
#           whether they are the same kind (near) or not (far) (a sketch)
# 3 BORDER  the distances between the A genes of two species have two peaks, near and far.
#           Substitutions per site along the gene tree with all copies (DR34), over the speed
#           of the locus
# 4 BLOCKS  every A block against every other one of its ancestral chromosome: how many of
#           the genes that both have are near? Rows and columns are sorted by the label
#           (DR35), the squares are the measured shares. Two kinds of A give two dark
#           squares, four kinds would give four
#
# If every species had made its second A by itself, both copies of one species would be
# equally far from both copies of the other: one peak in part 3, and no squares in part 4.
#
# IN   DR/out/DR35_copies.csv, DR34_distances.csv, DR02_blocks.csv, DR/phasing_functions.R,
#      DR/out/DR56_older_duplicates.csv (drawn as open bars in part 3, used like all others)
# OUT  DR/fig/paper/S10_two_kinds_of_A.png, DR/out/DR57_block_pairs.csv
# RUN  Rscript DR/DR57_blocks_against_blocks.R    half a minute
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr) }); options(width=170, dplyr.summarise.inform=FALSE)
setwd(Sys.getenv("SUBG_BASE", getwd())); source("DR/phasing_functions.R"); dir.create("DR/fig/paper", showWarnings=FALSE, recursive=TRUE); NOTE <- Sys.getenv("FIG_NOTE"); SHARED <- 5
CORE <- c("Drosera_capensis","Drosera_binata","Drosera_paradoxa","Drosera_scorpioides"); own <- function(s) sub("Drosera_", "", s); fmt <- function(x) format(x, big.mark=",", trim=TRUE); show <- function(d) print(as.data.frame(d), row.names=FALSE)
CP <- read_csv("DR/out/DR35_copies.csv", show_col_types=FALSE) %>% mutate(unit=ifelse(genome == "Dionaea_muscipula", paste0("Dionaea_", label), unit)) %>% filter(!is.na(unit)); BLK <- read_csv("DR/out/DR02_blocks.csv", show_col_types=FALSE)
A <- CP %>% filter(genome %in% CORE, label == "A"); A$block <- paste(A$genome, A$home, A$chr, block_of(BLK, A$genome, A$chr, A$mb), A$lineage, sep="|")

# ---------------- 1. the distances, as in DR35: over the speed of the locus. Speed: from its core A copies to regia, Dionaea and Nepenthes, over the same distance at the median locus
D <- read_csv("DR/out/DR34_distances.csv", show_col_types=FALSE); D <- bind_rows(D, D %>% rename(a=b, b=a)); K <- CP %>% select(locus, tip, genome, unit)
SPEED <- D %>% inner_join(A %>% select(locus, a=tip), by=c("locus","a")) %>% inner_join(K %>% filter(!genome %in% CORE) %>% rename(b=tip), by=c("locus","b")) %>% group_by(unit) %>% mutate(x=d/median(d)) %>% group_by(locus) %>% summarise(speed=median(x)) %>% filter(speed > 0)
k <- A %>% select(locus, tip, genome, home, chr, mb, block, lineage)
Z <- D %>% filter(a < b) %>% inner_join(k %>% rename(a=tip, ga=genome, ca=chr, ma=mb, pa=block, la=lineage), by=c("locus","a")) %>% inner_join(k %>% select(-home) %>% rename(b=tip, gb=genome, cb=chr, mbb=mb, pb=block, lb=lineage), by=c("locus","b")) %>% inner_join(SPEED, by="locus") %>% filter(!(ga == gb & ca == cb & abs(ma - mbb) < .5)) %>% mutate(r=d/speed, y=log(pmax(r, 1e-3)), one=la == lb, i=pmin(match(ga, CORE), match(gb, CORE)), j=pmax(match(ga, CORE), match(gb, CORE)))
OLDER <- if (file.exists("DR/out/DR56_older_duplicates.csv")) read_csv("DR/out/DR56_older_duplicates.csv", show_col_types=FALSE) %>% filter(older) %>% pull(locus) else character(0)    # only to show them in part 3
N <- nrow(Z); Z <- Z %>% filter(!is.na(one), pa != pb)
border <- function(y, one) { m <- tapply(y, one, median); s <- tapply(y, one, mad); w <- mean(one); g <- seq(m[["TRUE"]], m[["FALSE"]], length.out=400); g[which.min(abs(w*dnorm(g, m[["TRUE"]], s[["TRUE"]]) - (1 - w)*dnorm(g, m[["FALSE"]], s[["FALSE"]])))] }
H <- Z %>% filter(i < j) %>% group_by(i, j) %>% summarise(pairs=n(), near=exp(median(y[one])), border=exp(border(y, one)), far=exp(median(y[!one])), right=100*mean((r < border) == one)) %>% ungroup()
inside <- sapply(1:4, function(s) min(H$border[H$i == s | H$j == s])); Z$near <- Z$r < ifelse(Z$i == Z$j, inside[Z$i], H$border[match(paste(Z$i, Z$j), paste(H$i, H$j))])    # two copies of one species: near only for the twins of D. capensis
cat(sprintf("\n  pairs of A genes of the core species at one locus: %s\n  near and far: substitutions per site, over the speed of the locus. right: pairs on the side of the border where their labels put them\n\n", fmt(N))); show(H %>% transmute(species=paste(own(CORE[i]), own(CORE[j]), sep=" - "), pairs, near=round(near, 2), border=round(border, 2), far=round(far, 2), `right %`=round(right, 1)))
le <- A %>% group_by(genome, locus) %>% summarise(k=n_distinct(ifelse(is.na(lineage), "?", lineage))) %>% group_by(genome) %>% summarise(loci=n(), one=round(100*mean(k == 1))) %>% arrange(match(genome, CORE)); cat("\n  loci with an A copy, and at how many of them only one of the two kinds is left:\n\n"); show(le %>% transmute(species=own(genome), loci, `one left %`=one))

# ---------------- 2. block against block: the share of near ones among the genes that both have
B <- A %>% filter(!is.na(lineage)) %>% distinct(home, genome, block, lineage) %>% arrange(home, lineage, match(genome, CORE), block); no <- A %>% filter(is.na(lineage)); q <- function(x) pmin(match(x$pa, B$block), match(x$pb, B$block))
Q <- Z %>% mutate(p=q(Z), q=pmax(match(pa, B$block), match(pb, B$block))) %>% group_by(home, p, q, locus) %>% summarise(near=mean(near)) %>% group_by(home, p, q) %>% summarise(genes=n(), near=mean(near)) %>% ungroup() %>% mutate(same=B$lineage[p] == B$lineage[q])
write_csv(Q %>% transmute(ancestral=home, block1=B$block[p], block2=B$block[q], same_label=same, genes, near=round(near, 3)), "DR/out/DR57_block_pairs.csv"); Q <- Q %>% filter(genes >= SHARED); ok <- ifelse(Q$same, Q$near > .5, Q$near < .5)
cat(sprintf("\n  A blocks with a label: %d. Without one (too few genes): %d, with %d of %s A copies\n  pairs of blocks with %d shared genes or more: %s\n    same label:      %s pairs, near in %.0f%% of the genes (half of the pairs: %.0f to %.0f%%)\n    different label: %s pairs, near in %.0f%% of the genes (half of the pairs: %.0f to %.0f%%)\n    pairs on the wrong side of 50%%: %d\n",
  nrow(B), n_distinct(no$block), nrow(no), fmt(nrow(A)), SHARED, fmt(nrow(Q)), fmt(sum(Q$same)), 100*median(Q$near[Q$same]), 100*quantile(Q$near[Q$same], .25), 100*quantile(Q$near[Q$same], .75), fmt(sum(!Q$same)), 100*median(Q$near[!Q$same]), 100*quantile(Q$near[!Q$same], .25), 100*quantile(Q$near[!Q$same], .75), sum(!ok)))
both <- B %>% distinct(home, genome, lineage) %>% count(home, genome); cat(sprintf("  the core species have both A and A' on every ancestral chromosome: %d of %d times\n", sum(both$n == 2), 4*n_distinct(B$home)))
if (any(!ok)) { cat("\n"); show(Q[!ok, ] %>% transmute(ancestral=home, block1=sub("Drosera_", "", B$block[p]), block2=sub("Drosera_", "", B$block[q]), genes, `near %`=round(100*near)) %>% arrange(desc(genes)) %>% head(8)) }

# ---------------- 3. the figure
CA <- "#1D9E75"; CP_ <- "#86CDB2"; INK <- "#262624"; SUB <- "#66645F"; LOST <- "#D9D6CE"; PR <- "\u2032"; ramp <- colorRampPalette(c("#EDEBE5", "#A9A69D", "#262624"))(101); shade <- function(v) ramp[1 + round(100*v)]
W <- 10.6; homes <- unique(B$home); homes <- homes[order(as.integer(sub("\\D*(\\d+).*", "\\1", homes)))]; rows <- ceiling(length(homes)/4); S <- 1.80; HGT <- 4.55 + rows*(S + .50) + .35
png("DR/fig/paper/S10_two_kinds_of_A.png", width=W*200, height=HGT*200, res=200, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK); plot(NA, xlim=c(0, W), ylim=c(HGT, 0), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i")
tx <- function(x, y, s, col=INK, cex=.86, adj=0, ...) text(x, y, s, col=col, cex=cex, adj=c(adj, .5), ...); box_ <- function(x, y, col) rect(x, y - .055, x + .11, y + .055, col=col, border=NA); sg <- function(x0, y0, x1, y1, col=INK) segments(x0, y0, x1, y1, lwd=1.7, lend=2, col=col)
tx(.25, .32, sprintf("Two kinds of A in the core species: A and A%s", PR), cex=1.25, font=2); if (nzchar(NOTE)) tx(W - .2, .32, NOTE, "#B3261E", .85, 1, font=2)

# 1 and 2: the same tree, whole and with losses. Halves: A above, A' below. Species in the order in which they split off
tree <- function(x, y, left=1:8) { X <- x + c(0, 1.05, 1.32, 1.50, 1.75); yy <- y + c(0:3, 4.5:7.5)*.20; g <- function(k) if (any(k %in% left)) INK else LOST; tips <- function(i) i[i %in% left]
  line <- function(k, x0, x1, at) sg(x0, at, x1, at, g(k)); up <- function(x0, k1, y1, k2, y2) { both <- any(k1 %in% left) && any(k2 %in% left); sg(x0, y1, x0, y2, if (both) INK else LOST) }
  for (h in c(0, 4)) { y3 <- mean(yy[h + 3:4]); y2 <- mean(c(yy[h + 2], y3)); y1 <- mean(c(yy[h + 1], y2)); up(X[4], h + 3, yy[h + 3], h + 4, yy[h + 4]); up(X[3], h + 2, yy[h + 2], h + 3:4, y3); up(X[2], h + 1, yy[h + 1], h + 2:4, y2)
    line(h + 3, X[4], X[5], yy[h + 3]); line(h + 4, X[4], X[5], yy[h + 4]); line(h + 3:4, X[3], X[4], y3); line(h + 2, X[3], X[5], yy[h + 2]); line(h + 2:4, X[2], X[3], y2); line(h + 1, X[2], X[5], yy[h + 1]); line(h + 1:4, X[1], X[2], y1); if (h) sg(X[1], y0, X[1], y1); y0 <- y1 }
  sg(X[1] - .12, mean(c(y0, y0 - 4.5*.20)), X[1], mean(c(y0, y0 - 4.5*.20))); for (i in 1:8) tx(X[5] + .24, yy[i], own(CORE)[(i - 1) %% 4 + 1], if (i %in% left) INK else "#C4C1B8", .80, font=3); list(x=X[5], y=yy) }
T1 <- 1.72; tx(.25, .80, "1  If no copy were lost", cex=.95, font=2); tx(.25, 1.05, "The gene tree would show it: two halves,", SUB, .76); tx(.25, 1.23, "and each has all four species", SUB, .76)
t1 <- tree(.45, T1); for (i in 1:8) box_(t1$x + .07, t1$y[i], if (i < 5) CA else CP_); for (h in 0:1) { a <- t1$y[1 + 4*h] - .05; b <- t1$y[4 + 4*h] + .05; segments(t1$x + 1.06, a, t1$x + 1.06, b, lwd=1.3, col=SUB); tx(t1$x + 1.14, (a + b)/2, c("A", paste0("A", PR))[h + 1], cex=1, font=2) }
x2 <- 3.72; tx(x2, .80, "2  At most loci copies are lost", cex=.95, font=2); tx(x2, 1.05, "Two genes that are left are near (the same kind)", SUB, .76); tx(x2, 1.23, "or far (one is A, the other A\u2032)", SUB, .76)
t2 <- tree(x2 + .12, T1, c(1, 7, 8)); arc <- function(i, j, off, s, col) { xx <- t2$x + off; segments(c(xx - .07, xx - .07, xx), t2$y[c(i, j, i)], c(xx, xx, xx), t2$y[c(i, j, j)], lwd=2.2, col=col); tx(xx + .08, mean(t2$y[c(i, j)]), s, cex=.86, font=2) }; arc(7, 8, 1.04, "near", shade(.95)); arc(1, 7, 1.50, "far", shade(.30))

# 3: near and far, for the two species that parted last
h <- H[H$i == 3 & H$j == 4, ]; z <- Z %>% filter(i == 3, j == 4) %>% mutate(old=locus %in% OLDER); x3 <- 7.72; tx(x3, .80, "3  Near or far?", cex=.95, font=2); tx(x3, 1.05, "Every pair of A genes at one locus,", SUB, .76); tx(x3, 1.23, sprintf("%s and %s (%s pairs)", own(CORE[3]), own(CORE[4]), fmt(nrow(z))), SUB, .76)
br <- seq(0, 1, .025); ct <- function(v) hist(pmin(v, .999), br, plot=FALSE)$counts; n <- ct(z$r); nn <- ct(z$r[!z$old]); yb <- 3.22; px <- function(v) x3 + .02 + v*2.55; u <- 1.45/max(n); m <- head(br, -1) + .0125; rect(px(head(br, -1)), yb, px(br[-1]), yb - nn*u, col=ifelse(m < h$border, shade(.95), shade(.30)), border="white", lwd=.4)
o <- which(n > nn); if (length(o)) { rect(px(br[o]) + .006, yb - nn[o]*u, px(br[o + 1]) - .006, yb - n[o]*u, col="white", border="#8F8C84", lwd=.8); rect(px(.60), 1.67, px(.60) + .11, 1.78, col="white", border="#8F8C84", lwd=.8); tx(px(.60) + .17, 1.725, "older duplicates", SUB, .74) }; segments(px(0), yb, px(1), yb, lwd=.8)
segments(px(h$border), yb, px(h$border), yb - 1.62, lty=2, lwd=1.2, col="#B3261E"); tx(px(h$border), yb - 1.70, "border", "#B3261E", .76, .5); top <- function(w) yb - max(n[w])*u - .10; tx(px(h$near), top(m < h$border), "near", adj=.5, font=2, cex=.86); tx(px(h$far), top(m > h$border & m < .97), "far", adj=.5, font=2, cex=.86); for (v in c(0, .25, .5, .75, 1)) tx(px(v), yb + .13, if (v == 1) ">1" else sprintf("%g", v), SUB, .72, .5); tx(px(.5), yb + .32, "distance, corrected for the speed of the locus", SUB, .74, .5)

# 4: all blocks against all blocks
y4 <- 3.98; tx(.25, y4, "4  All A blocks against all A blocks, for each ancestral chromosome", cex=.95, font=2)
tx(.25, y4 + .25, sprintf("Every row and every column is one block. A square: of the genes that the two blocks share, how many are near?   White: they share fewer than %d", SHARED), SUB, .76); gx <- W - 2.32; for (v in 0:50) rect(gx + v*.022, y4 - .07, gx + (v + 1)*.022, y4 + .07, col=shade(v/50), border=NA); tx(gx - .07, y4, "0%, all far", SUB, .74, 1); tx(gx + 51*.022 + .07, y4, "100%, all near", SUB, .74)
for (w in seq_along(homes)) { b <- which(B$home == homes[w]); nb <- length(b); s <- S/nb; xl <- .98 + ((w - 1) %% 4)*2.45; yt <- y4 + .82 + ((w - 1) %/% 4)*(S + .50); tx(xl, yt - .24, sprintf("Chromosome %s", sub("\\D*(\\d+).*", "\\1", homes[w])), cex=.84, font=2)
  d <- Q %>% filter(home == homes[w]) %>% mutate(p=p - b[1], q=q - b[1]); for (f in 0:1) { cc <- if (f) d$q else d$p; rr <- if (f) d$p else d$q; rect(xl + cc*s, yt + rr*s, xl + (cc + 1)*s, yt + (rr + 1)*s, col=shade(d$near), border="white", lwd=.5) }
  for (l in c("A", "Ap")) { r <- range(which(B$lineage[b] == l)); if (any(!is.finite(r))) next; cl <- if (l == "A") CA else CP_; rect(xl - .11, yt + (r[1] - 1)*s + .01, xl - .04, yt + r[2]*s - .01, col=cl, border=NA); rect(xl + (r[1] - 1)*s + .01, yt - .11, xl + r[2]*s - .01, yt - .04, col=cl, border=NA) }
  g <- paste(B$lineage[b], B$genome[b]); for (e in unique(g)) { r <- range(which(g == e)); tx(xl - .16, yt + mean(c(r[1] - 1, r[2]))*s, own(sub(".* ", "", e)), SUB, .56, 1, font=3); if (r[1] > 1) segments(xl - .12, yt + (r[1] - 1)*s, xl - .03, yt + (r[1] - 1)*s, lwd=.6, col="white") } }
yk <- HGT - .20; tx(.25, yk, "Colour bars:", SUB, .78); box_(1.08, yk, CA); tx(1.24, yk, "A, the group closer to Dionaea's A", INK, .78); box_(3.58, yk, CP_); tx(3.74, yk, sprintf("A%s, the other group", PR), INK, .78)
invisible(dev.off()); cat("\n  wrote DR/fig/paper/S10_two_kinds_of_A.png\n")
