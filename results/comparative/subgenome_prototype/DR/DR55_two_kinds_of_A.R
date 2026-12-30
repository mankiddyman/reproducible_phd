#!/usr/bin/env Rscript
# ============================================================================
# DR55 -- two kinds of A: the same Delta, with a sundew as the reference
#
# To Dionaea both A copies of a sundew are A. So the reference changes. At a locus where
# D. binata still has both of its A copies, is the A gene of another sundew closer to the
# one or to the other?
#
#   Delta = [ d(gene, binata 1) - d(gene, binata 2) ] / d(binata 1, binata 2)
#
# 1 REFERENCE  two A blocks of D. binata that hold the same loci are two different copies.
#              So its A blocks on an ancestral chromosome fall into copy 1 and copy 2
# 2 GENE       Delta of every A gene of the other three species at these loci (distances
#              along the gene tree with all copies, DR34). Below zero: closer to copy 1
# 3 BLOCK      the median of its genes, if there are 10 or more
#
# If every species had made its second A by itself, binata's two copies would be sisters
# and Delta of the others would lie around zero, once above and once below. D. capensis
# shows how that looks: it doubled once more by itself, so its twins are the CONTROL.
#
# THE LABELS ARE NOT MADE HERE. DR35 asks all four species at once. So loci where a species
# has one A copy left count too, and small blocks get a label. DR35 needs a border between
# near and far for that. The second figure shows its distances and the border. Here
# nothing of that is used, so this is a test of its labels: do both ways agree? D. paradoxa
# and D. scorpioides take their turn as the reference as well.
#
# IN   DR/out/DR35_copies.csv, DR34_distances.csv, DR02_blocks.csv, DR/phasing_functions.R
# OUT  DR/fig/paper/S10_two_kinds_of_A.png, S11_near_or_far.png, DR/out/DR55_genes.csv
# RUN  Rscript DR/DR55_two_kinds_of_A.R    half a minute
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr) }); options(width=170, dplyr.summarise.inform=FALSE)
setwd(Sys.getenv("SUBG_BASE", getwd())); source("DR/phasing_functions.R"); dir.create("DR/fig/paper", showWarnings=FALSE, recursive=TRUE); NOTE <- Sys.getenv("FIG_NOTE")
CORE <- c("Drosera_capensis","Drosera_binata","Drosera_paradoxa","Drosera_scorpioides"); REF <- "Drosera_binata"; name <- function(s) sub("Drosera_", "D. ", s); fmt <- function(x) format(x, big.mark=",", trim=TRUE); show <- function(d) print(as.data.frame(d), row.names=FALSE)
CP <- read_csv("DR/out/DR35_copies.csv", show_col_types=FALSE); D <- read_csv("DR/out/DR34_distances.csv", show_col_types=FALSE); BLK <- read_csv("DR/out/DR02_blocks.csv", show_col_types=FALSE)
A <- CP %>% filter(genome %in% CORE, label == "A", !is.na(unit)); A$block <- paste(A$genome, A$home, A$chr, block_of(BLK, A$genome, A$chr, A$mb), sep="|")
D <- bind_rows(D, D %>% rename(a=b, b=a)); dist <- local({ pair <- paste(D$locus, D$a, D$b); function(l, a, b) D$d[match(paste(l, a, b), pair)] })

# ---------------- 1. the reference: its A blocks on one ancestral chromosome, in two groups, so that the two copies of a locus lie in different groups
two_groups <- function(r) { ids <- names(sort(table(r$block), decreasing=TRUE)); n <- min(length(ids), 16L); W <- matrix(0, n, n); for (l in split(match(r$block, ids), r$locus)) { l <- unique(l[l <= n]); if (length(l) > 1) W[l, l] <- W[l, l] + 1 }; diag(W) <- 0
  s <- rep(1, n); top <- -1; if (n > 1) for (k in 0:(2^(n - 1) - 1)) { z <- c(1, ifelse(bitwAnd(k, 2^(seq_len(n - 1) - 1)) > 0, -1, 1)); v <- sum(W*(outer(z, z) < 0)); if (v > top) { top <- v; s <- z } }
  g <- seq_len(n); repeat { o <- g; for (i in seq_len(n)) g[i] <- min(g[c(i, which(W[i, ] > 0))]); if (all(o == g)) break }    # blocks that share no loci, not even through others: which group is which stays open
  i <- match(r$block, ids); r$copy <- s[i]; r$part <- paste(r$home, g[i]); r[!is.na(r$copy), ] }

# ---------------- 2. Delta of the A genes of the others
score <- function(R) {
  r <- bind_rows(lapply(split(A[A$genome == R, ], A$home[A$genome == R]), two_groups)) %>% distinct(locus, copy, .keep_all=TRUE); P <- inner_join(r %>% filter(copy == 1) %>% select(locus, part, t1=tip, l1=lineage), r %>% filter(copy == -1) %>% select(locus, part, t2=tip, l2=lineage), by=c("locus","part"))
  P$d12 <- dist(P$locus, P$t1, P$t2); P <- P %>% filter(d12 > 0)
  # which copy is drawn on the left: the one that DR35 calls A. One free choice for each ancestral chromosome
  P <- P %>% group_by(part) %>% mutate(turn=ifelse(sum(l1 == "A", na.rm=TRUE) + sum(l2 == "Ap", na.rm=TRUE) >= sum(l1 == "Ap", na.rm=TRUE) + sum(l2 == "A", na.rm=TRUE), 1, -1)) %>% ungroup()
  G <- A %>% filter(genome != R) %>% inner_join(P, by="locus") %>% mutate(delta=turn*(dist(locus, tip, t1) - dist(locus, tip, t2))/d12) %>% filter(!is.na(delta)) %>% transmute(reference=R, genome, locus, gene, chr, mb, home, block, lineage, delta)
  B <- G %>% filter(!is.na(lineage)) %>% group_by(genome, home, block, lineage) %>% summarise(genes=n(), median=median(delta)) %>% ungroup() %>% mutate(agrees=ifelse(lineage == "A", median < 0, median > 0))
  list(P=P, G=G, B=B, same=sum(P$l1 == P$l2, na.rm=TRUE)) }
# do the genes of a block agree? Each gene against the median of the others in its block, blocks with 10 genes or more. No label is used. Chance: 50%
together <- function(delta, block) { k <- unlist(lapply(split(delta, block), function(v) if (length(v) >= MINSEG) vapply(seq_along(v), function(i) sign(v[i]) == sign(median(v[-i])), NA))); if (length(k)) 100*mean(k) else NA }
S <- setNames(lapply(c(REF, "Drosera_paradoxa", "Drosera_scorpioides"), score), c(REF, "Drosera_paradoxa", "Drosera_scorpioides")); X <- S[[REF]]
# the control: two copies that D. capensis made by itself, its twins (two A copies of one kind). They are sisters, so all other genes of a locus say the same: one per locus
CAP <- "Drosera_capensis"; k <- A %>% filter(genome == CAP, !is.na(lineage)) %>% select(locus, home, lineage, tip, block); TW <- inner_join(k, k, by=c("locus","home","lineage"), relationship="many-to-many", suffix=c("1","2")) %>% filter(block1 < block2) %>% inner_join(A %>% filter(genome != CAP) %>% distinct(locus, .keep_all=TRUE) %>% select(locus, tip), by="locus")
TW <- TW %>% mutate(d12=dist(locus, tip1, tip2)) %>% filter(d12 > 0) %>% mutate(delta=(dist(locus, tip, tip1) - dist(locus, tip, tip2))/d12, block=paste(block1, block2)) %>% filter(!is.na(delta))
if (nrow(X$G) < 50) stop("only ", nrow(X$G), " genes at loci with both A copies of ", REF, ". Nothing drawn")
write_csv(bind_rows(lapply(S, `[[`, "G")) %>% mutate(delta=round(delta, 4)), "DR/out/DR55_genes.csv")

cat("\n  the same Delta, with a sundew as the reference. Do the genes of a block agree, and does the block get the same label as in DR35?\n  agree with their block: a gene against the median of the others, chance 50%. near zero: between -0.1 and 0.1\n\n")
middle <- function(v) mean(abs(v) < .1); tops <- function(v) mean(abs(abs(v) - median(abs(v))) < .05)    # share of the genes in the middle, and in as wide a part at the two tops
row <- function(R, s=setdiff(CORE, R)) { x <- S[[R]]; b <- x$B %>% filter(genome %in% s, genes >= MINSEG); a <- A %>% filter(genome %in% s, !is.na(lineage)); g <- x$G %>% filter(genome %in% s)
  tibble(reference=name(R), species=if (length(s) > 1) "all three" else name(s), genes=nrow(g), `agree with their block %`=round(together(g$delta, g$block), 1), `near zero %`=round(100*middle(g$delta), 1), `blocks with 10 genes`=nrow(b), `same label as DR35`=sum(b$agrees), `closest to zero`=round(min(abs(b$median)), 2), `with % of the A copies`=round(100*mean(paste(a$block, a$lineage) %in% paste(b$block, b$lineage)))) }
show(bind_rows(lapply(names(S), function(R) bind_rows(bind_rows(lapply(setdiff(CORE, R), function(s) row(R, s))), row(R)))))
cat(sprintf("\n  the control, D. capensis' own twins as the reference: %d loci, %.1f%% agree with their block, %.1f%% near zero\n", nrow(TW), together(TW$delta, TW$block), 100*middle(TW$delta)))
cat(sprintf("\n  loci where the reference has both A copies: %s\n", paste(sapply(names(S), function(R) sprintf("%s %d", name(R), nrow(S[[R]]$P))), collapse=", ")))
cat(sprintf("  of these, both copies with the same label in DR35: %s\n", paste(sapply(S, `[[`, "same"), collapse=", ")))
off <- bind_rows(lapply(names(S), function(R) S[[R]]$B %>% filter(genes >= MINSEG, !agrees) %>% transmute(reference=name(R), species=name(genome), ancestral=home, chr=sub("^[^|]*[|][^|]*[|]([^|]*)[|].*$", "\\1", block), label=sub("Ap", "A'", lineage), genes, median=round(median, 2))))
if (nrow(off)) { cat("\n  blocks that do not agree:\n\n"); show(head(off, 15)) } else cat("  blocks that do not agree: none\n")

# ---------------- 3. near and far, as in DR35: distances between A copies of two species, 1 = an average locus
K <- CP %>% mutate(unit=ifelse(genome == "Dionaea_muscipula", paste0("Dionaea_", label), unit)) %>% filter(!is.na(unit)) %>% select(locus, tip, genome, unit, lineage)
E <- D %>% inner_join(K %>% rename(a=tip, ga=genome, ua=unit, la=lineage), by=c("locus","a")) %>% inner_join(K %>% rename(b=tip, gb=genome, ub=unit, lb=lineage), by=c("locus","b")); core <- function(u, g) g %in% CORE & grepl("_A$", u)
SPEED <- E %>% filter(core(ua, ga), !gb %in% CORE) %>% group_by(ub) %>% mutate(x=d/median(d)) %>% group_by(locus) %>% summarise(speed=median(x))
Z <- E %>% filter(core(ua, ga), core(ub, gb), match(ga, CORE) < match(gb, CORE), !is.na(la), !is.na(lb)) %>% inner_join(SPEED, by="locus") %>% filter(speed > 0) %>% mutate(r=d/speed, y=log(pmax(r, 1e-3)), one=la == lb)
border <- function(y, one) { m <- tapply(y, one, median); s <- tapply(y, one, mad); w <- mean(one); g <- seq(m[["TRUE"]], m[["FALSE"]], length.out=400); g[which.min(abs(w*dnorm(g, m[["TRUE"]], s[["TRUE"]]) - (1 - w)*dnorm(g, m[["FALSE"]], s[["FALSE"]])))] }
H <- Z %>% group_by(ga, gb) %>% summarise(pairs=n(), near=exp(median(y[one])), border=exp(border(y, one)), far=exp(median(y[!one])), right=100*mean((r < border) == one)) %>% ungroup() %>% arrange(match(ga, CORE), match(gb, CORE))
cat("\n  near and far, as in DR35 (1 = an average locus). right: pairs on the side of the border where their labels put them\n\n"); show(H %>% transmute(species=paste(name(ga), name(gb), sep=" - "), pairs, near=round(near, 2), border=round(border, 2), far=round(far, 2), `right %`=round(right, 1)))

# ---------------- 4. figure S10
CA <- "#1D9E75"; CP_ <- "#86CDB2"; CB <- "#D85A30"; INK <- "#262624"; SUB <- "#66645F"; GR <- "#D9D6CE"; GRID <- "#E9E8E4"; DK <- "#8F8C84"; PR <- "\u2032"
sheet <- function(f, w, h) { png(file.path("DR/fig/paper", f), width=w*200, height=h*200, res=200, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK); plot(NA, xlim=c(0, w), ylim=c(h, 0), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i") }
tx <- function(x, y, s, col=INK, cex=.86, adj=0, ...) text(x, y, s, col=col, cex=cex, adj=c(adj, .5), ...); box_ <- function(x, y, col) rect(x, y - .055, x + .11, y + .055, col=col, border=NA)
key <- function(x, y, s, words, cols) { tx(x, y, s, SUB, .78); x <- x + strwidth(s, cex=.78) + .08; for (k in seq_along(words)) { box_(x, y, cols[k]); tx(x + .16, y, words[k], SUB, .78); x <- x + .16 + strwidth(words[k], cex=.78) + .16 } }    # a line of text with coloured boxes after it
W <- 10.6; HGT <- 10.85; sheet("S10_two_kinds_of_A.png", W, HGT); g <- X$G; g$col <- ifelse(is.na(g$lineage), GR, ifelse(g$lineage == "A", CA, CP_)); b10 <- X$B %>% filter(genes >= MINSEG); own <- sub("D. ", "", name(REF)); ap <- paste0("A", PR)
tx(.25, .32, sprintf("Two kinds of A: the same \u0394, with %s as the reference", name(REF)), cex=1.25, font=2); if (nzchar(NOTE)) tx(W - .2, .32, NOTE, "#B3261E", .85, 1, font=2)

# 1: what Delta says, three trees in the order of their Delta
tx(.25, .80, sprintf("1  An A gene of another sundew: is it closer to one or to the other A copy of %s?", name(REF)), cex=.95, font=2)
tx(.25, 1.06, sprintf("%s still has both of its A copies at %s loci. \u0394 is calculated as for A and B, only with these two as the reference:   \u0394 = [ d(gene, %s A) \u2212 d(gene, %s %s) ] / d(%s A, %s %s)", name(REF), fmt(nrow(X$P)), own, own, ap, own, own, ap), SUB, .72)
XL <- 2.55; XR <- 8.75; dx <- function(d) XL + (d + 1)/2*(XR - XL); LEN <- .95; yy <- 1.50 + c(0, .23, .46); seg <- function(x0, y0, x1, y1) segments(x0, y0, x1, y1, lwd=1.9, lend=2)
tree <- function(mid, d) { o <- mid - .85; at <- function(k) o + k*LEN; p <- .30; j <- if (d == 0) .80 else p + (1 - p)*abs(d); k <- if (d == 0) c(1, 2, 3) else c(1, 3, 2)    # 1, 2: the reference's copies, 3: the gene
  for (i in 1:3) { if (k[i] < 3) box_(at(1) + .07, yy[i], c(CA, CP_)[k[i]]); tx(at(1) + if (k[i] < 3) .24 else .08, yy[i], c(paste(own, "A"), paste(own, ap), "gene")[k[i]], if (k[i] == 3) INK else SUB, .84, font=if (k[i] == 3) 2 else 1) }
  two <- if (d > 0) 2:3 else 1:2; one <- setdiff(1:3, two); m <- mean(yy[two]); for (i in two) seg(at(j), yy[i], at(1), yy[i]); seg(at(j), yy[two[1]], at(j), yy[two[2]]); seg(at(p), m, at(j), m); seg(at(p), yy[one], at(1), yy[one]); seg(at(p), m, at(p), yy[one]); seg(at(p) - .1, mean(c(m, yy[one])), at(p), mean(c(m, yy[one]))) }
TX <- c(2.10, 5.65, 9.20); for (i in 1:3) { d <- c(-.58, 0, .58)[i]; tree(TX[i], d); tx(TX[i], 2.27, c(sprintf("gene and %s A are the same kind", own), "every species made its second A by itself", sprintf("gene and %s %s are the same kind", own, ap))[i], SUB, .8, .5); tx(TX[i], 2.51, c("\u0394 below zero", "\u0394 around zero", "\u0394 above zero")[i], cex=.92, adj=.5, font=2) }

# 2: what the genes say. The control below them
two <- all(sapply(setdiff(CORE, REF), function(s) { v <- g$delta[g$genome == s]; middle(v) < tops(v)/2 })); tx(.25, 2.98, if (two) "2  The genes fall into two groups" else "2  What the genes say", cex=.95, font=2); key(.25, 3.23, "Colour: the label of the block that the gene sits in", c("A", ap), c(CA, CP_)); tx(XR + .15, 3.10, "agree with the", SUB, .72); tx(XR + .15, 3.24, "rest of their block", SUB, .72)
br <- seq(-1, 1, .1); hh <- .50; y0 <- 3.95 + c(0, .66, 1.32, 2.28); segments(dx(seq(-1, 1, .5)), 3.40, dx(seq(-1, 1, .5)), y0[4], col=c(GRID, GRID, "#A9A7A0", GRID, GRID), lty=c(1, 1, 2, 1, 1)); cut_ <- function(v) hist(pmin(pmax(v, -.999), .999), br, plot=FALSE)$counts
bars <- function(y, n, base, u, col) rect(dx(head(br, -1)) + .01, y - base*u, dx(br[-1]) - .01, y - (base + n)*u, col=col, border=NA); side <- function(y, t, n, p) { tx(XL - .2, y - .31, t, adj=1, font=if (grepl("^D", t)) 3 else 1); tx(XL - .2, y - .11, n, SUB, .74, 1); tx(XR + .15, y - .22, sprintf("%.0f%%", p), cex=1.05, font=2) }
for (i in 1:3) { s <- setdiff(CORE, REF)[i]; z <- g[g$genome == s & !is.na(g$lineage), ]; a <- cut_(z$delta[z$lineage == "A"]); p <- cut_(z$delta[z$lineage == "Ap"]); u <- hh/max(a + p, 1); bars(y0[i], a, 0, u, CA); bars(y0[i], p, a, u, CP_); segments(XL, y0[i], XR, y0[i], lwd=.8, col="#A9A7A0"); side(y0[i], name(s), sprintf("%s genes", fmt(nrow(z))), together(z$delta, z$block)) }
if (nrow(TW)) { n <- cut_(TW$delta); bars(y0[4], n, 0, hh/max(n), DK); side(y0[4], "control", sprintf("%s loci", fmt(nrow(TW))), together(TW$delta, TW$block)); tx(XR + .62, y0[4] - .22, "(chance: 50%)", SUB, .72); tx(XL + .06, y0[4] - .66, "The same with a pair that the others do not have: the twins of D. capensis, from its own later doubling", SUB, .74) }; segments(XL, y0[4], XR, y0[4], lwd=.8, col="#A9A7A0")
for (d in seq(-1, 1, .5)) tx(dx(d), y0[4] + .14, if (d == 0) "0" else sprintf("%s%g", if (d < 0) "\u2212" else "+", abs(d)), SUB, .76, .5); tx(dx(-1), y0[4] + .33, "at the first copy", INK, .8, .5); tx(dx(1), y0[4] + .33, "at the second copy", INK, .8, .5); tx(dx(0), y0[4] + .33, "\u0394", INK, .95, .5)

# 3: along the chromosomes of one species, as in figure 1
one <- "Drosera_scorpioides"; ch <- BLK %>% filter(genome == one) %>% distinct(chr) %>% mutate(n=as.integer(sub("\\D*(\\d+).*", "\\1", chr))) %>% arrange(n) %>% pull(chr) %>% head(4); far_ <- function(c_) max(CP$mb[CP$genome == one & CP$chr == c_], na.rm=TRUE); END <- max(sapply(ch, far_)); x0 <- 1.05; ux <- (W - .35 - x0)/END
yt <- 7.05; tx(.25, yt, sprintf("3  %s: the %d chromosomes of %s", if (isTRUE(together(g$delta[g$genome == one], g$block[g$genome == one]) > 80)) "The genes of a block are on the same side" else "The genes along the blocks", length(ch), name(one)), cex=.95, font=2); key(.25, yt + .25, "One dot is one gene, at its place on the chromosome. The bar below it shows the blocks", c("A", ap, "B", "no label"), c(CA, CP_, CB, GR))
hr <- .74; k <- .23; for (i in seq_along(ch)) { m <- yt + .82 + (i - 1)*hr; e <- far_(ch[i]); rect(x0, m - k, x0 + e*ux, m + k, col="#F6F5F2", border=NA); segments(x0, m, x0 + e*ux, m, lty=2, col="#A9A7A0"); tx(x0 - .34, m, sub("_.*", "", ch[i]), INK, .84, 1); for (v in -1:1) tx(x0 - .06, m - v*(k - .03), c("\u22121", "0", "+1")[v + 2], SUB, .62, 1)
  strip <- function(a, b, col) rect(x0 + a*ux, m + k + .05, x0 + b*ux, m + k + .15, col=col, border="white", lwd=.6); strip(0, e, GR); p <- A %>% filter(genome == one, chr == ch[i], !is.na(lineage)) %>% arrange(mb)
  for (j in which(BLK$genome == one & BLK$chr == ch[i])) { lo <- BLK$lo[j]; hi <- min(BLK$hi[j], e); if (BLK$label[j] == "B") { strip(lo, hi, CB); next }; w <- p[p$mb >= lo & p$mb <= hi, ]; if (!nrow(w)) next; r <- cumsum(w$lineage != c("", head(w$lineage, -1))); mid <- (head(tapply(w$mb, r, max), -1) + tail(tapply(w$mb, r, min), -1))/2; strip(c(lo, mid), c(mid, hi), ifelse(w$lineage[match(unique(r), r)] == "A", CA, CP_)) }
  z <- g[g$genome == one & g$chr == ch[i], ]; points(x0 + z$mb*ux, m - pmin(pmax(z$delta, -1), 1)*k, pch=21, bg=z$col, col="white", lwd=.4, cex=.74) }
yb <- yt + .82 + (length(ch) - 1)*hr + .60; bar <- c(1, 2, 5, 10, 20, 50, 100); bar <- max(bar[bar <= END*.15], 1); segments(W - .35 - bar*ux, yb, W - .35, yb, lwd=1.4, col=SUB); tx(W - .43 - bar*ux, yb, sprintf("%g Mb", bar), SUB, .76, 1)
tx(.25, yb, sprintf("All three species: %d of %d blocks with %d genes or more have the same label as in figure 3", sum(b10$agrees), nrow(b10), MINSEG), INK, .84); invisible(dev.off())

# ---------------- 5. figure S11: the distances behind the labels
W <- 10.6; HGT <- 6.0; sheet("S11_near_or_far.png", W, HGT); DK <- "#4A4843"; LT <- "#B9B5AA"
tx(.25, .32, "Two A copies of two species are near or far", cex=1.25, font=2); if (nzchar(NOTE)) tx(W - .2, .32, NOTE, "#B3261E", .85, 1, font=2)
tx(.25, .66, "Every pair of A copies at one locus. Distance along the gene tree, 1 = an average locus. Dashed: the border between near and far, for these two species", SUB, .8); q <- .25; for (k in 1:2) { rect(q, .86, q + .12, .96, col=c(DK, LT)[k], border=NA); w <- c(sprintf("both A, or both A%s", PR), sprintf("one A, one A%s", PR))[k]; tx(q + .18, .91, w, INK, .82); q <- q + .18 + strwidth(w, cex=.82) + .3 }
br <- seq(0, 1, .025); pw <- 2.95; for (i in seq_len(nrow(H))) { h <- H[i, ]; xl <- .45 + ((i - 1) %% 3)*(pw + .5); y <- 3.10 + ((i - 1) %/% 3)*2.35; z <- Z %>% filter(ga == h$ga, gb == h$gb); ct <- function(v) hist(pmin(v, .999), br, plot=FALSE)$counts; a <- ct(z$r[z$one]); f <- ct(z$r[!z$one]); u <- 1.35/max(a, f); px <- function(v) xl + v*pw
  rect(px(head(br, -1)), y, px(br[-1]), y - f*u, col=adjustcolor(LT, .8), border="white", lwd=.3); rect(px(head(br, -1)), y, px(br[-1]), y - a*u, col=adjustcolor(DK, .75), border="white", lwd=.3); segments(xl, y, xl + pw, y, lwd=.8); segments(px(h$border), y, px(h$border), y - 1.45, lty=2, lwd=1.3, col="#B3261E")
  tx(xl, y - 1.72, sprintf("%s and %s", name(h$ga), name(h$gb)), font=3, cex=.9); tx(px(h$border) + .06, y - 1.40, sprintf("border %.2f", h$border), "#B3261E", .76); tx(xl + pw, y - .95, sprintf("%.0f%% on the", h$right), INK, .8, 1); tx(xl + pw, y - .79, "right side", INK, .8, 1); for (v in seq(0, 1, .25)) tx(px(v), y + .13, sprintf("%g", v), SUB, .72, .5) }
invisible(dev.off()); cat("\n  wrote DR/fig/paper/S10_two_kinds_of_A.png, S11_near_or_far.png\n")
