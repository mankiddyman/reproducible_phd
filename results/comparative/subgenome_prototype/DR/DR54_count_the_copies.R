#!/usr/bin/env Rscript
# ============================================================================
# DR54 -- how many copies of the ancestral genome does each genome hold?
#
# Dotplots against Nepenthes, tidied up: every stretch of a chromosome that has the same
# genes in the same order is cut out and moved into a strip of its own, so that the copies
# can be counted.
#
# WHY NOT GENESPACE'S OWN HITS. GENESPACE was told how many copies to expect
# (config/genespace.csv: 2, 3 and 6) and keeps no more than that. Here the copies are
# counted from OrthoFinder's gene families (tree-based, globHOG) and the order of the
# genes. No number is given.
#
# PLACE  a gene on one of the 8 chromosomes of Nepenthes' dominant subgenome. Tandem copies
#        count once. Left out: families with over 3 genes there, and in each other genome
#        the families with over 12 genes (mostly transposable elements)
# COPY   take the 50 genes on either side of the place. A stretch of a chromosome is a copy
#        if it holds at least 8 of them, no more than 100 genes apart, on both sides of
#        the place
# PIECE  the same copy from place to place. Pieces of under 15 places are left out
# TWINS  D. capensis doubled once more. Two pieces above the same place are twins if their
#        genes are nearly the same (median dS under 0.25 as in DR07, three genes or more)
#
# WHICH CHROMOSOMES. One set for each species, as in all later analyses (genespace.csv).
#   D. scorpioides  12-ploid. Its assembly holds four nearly equal sets, one is used
#   D. binata, D. paradoxa  phased into two sets, one is used
#   D. regia, D. capensis, Dionaea  unphased, the assembly holds one set
# Sets in the plant = chromosome number (2n) / chromosomes in a set. Ploidy = sets x copies
#
# IN   ../genespace/results/combBed.txt, DR/out/pairwise_ks.csv (for the twins),
#      config/species.csv, config/external_genomes.csv (2n)
# OUT  DR/fig/paper/S0b_count_the_copies.png, DR/out/DR54_copies.csv, DR54_pieces.csv
# RUN  Rscript DR/DR54_count_the_copies.R    about a minute
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr) }); options(width=170, dplyr.summarise.inform=FALSE)
setwd(Sys.getenv("SUBG_BASE", getwd())); source("DR/phasing_functions.R"); dir.create("DR/fig/paper", showWarnings=FALSE, recursive=TRUE); NOTE <- Sys.getenv("FIG_NOTE")
SIDE <- 50L; LEAST <- 8L; GAP <- 100L; SHORT <- 15L; TWIN <- .25; MAXN <- 3L; MAXS <- 12L
NEP <- "Nepenthes_gracilis"; CAP <- "Drosera_capensis"; DIO <- "Dionaea_muscipula"; SP <- c(DIO, DROS); fmt <- function(x) format(x, big.mark=",", trim=TRUE); pc <- function(x) sprintf("%.0f%%", 100*x)
num <- function(x) as.integer(ifelse(grepl("_s[0-9]+$", x), sub(".*_s", "", x), sub("\\D*(\\d+).*", "\\1", x))); name <- function(s) sub("_muscipula", "", sub("Drosera_", "D. ", s)); short <- function(s) sub("D. ", "", name(s))

# ---------------- 1. the genes in their order
B <- read.table("../genespace/results/combBed.txt", header=TRUE, sep="\t", quote="", comment.char="", stringsAsFactors=FALSE) %>%
  transmute(genome, gene=id, chr, start, og=globOG, hog=globHOG, rep=is.na(as.logical(isArrayRep)) | as.logical(isArrayRep)) %>% filter(rep, genome %in% c(NEP, SP), genome != NEP | grepl("_dom$", chr)) %>%
  arrange(genome, chr, start) %>% group_by(genome) %>% mutate(r=row_number() + 1e6*match(chr, unique(chr))) %>% ungroup()
missing <- setdiff(c(NEP, SP), B$genome); if (length(missing)) stop("not in combBed.txt: ", paste(missing, collapse=", "), ". Nothing written")
places <- function(fam) { n <- B[B$genome == NEP, ]; n$f <- n[[fam]]; k <- table(n$f); n %>% filter(f %in% names(k)[k <= MAXN], f %in% B[[fam]][B$genome != NEP]) %>% arrange(num(chr), start) %>% group_by(chr) %>% mutate(i=row_number()) %>% ungroup() %>% select(nchr=chr, i, f) }
hits <- function(s, fam, X) { b <- B[B$genome == s, ]; f <- b[[fam]]; ok <- f %in% names(which(table(f) <= MAXS)); inner_join(X, tibble(f=f[ok], r=b$r[ok]), by="f", relationship="many-to-many") }

# ---------------- 2. the copies at every place, and the pieces they make up
count_one <- function(H, n) {    # H: genes of one genome (order r) at the places i of one Nepenthes chromosome with n places
  H <- H[order(H$r), ]; at <- split(seq_len(nrow(H)), factor(H$i, seq_len(n))); P <- list(); live <- NULL
  for (x in seq_len(n)) { k <- sort(unlist(at[max(1, x - SIDE):min(n, x + SIDE)], use.names=FALSE)); now <- NULL
    if (length(k) >= LEAST) for (q in split(k, cumsum(c(TRUE, diff(H$r[k]) > GAP)))) if (length(unique(H$i[q])) >= LEAST && min(H$i[q]) <= x && max(H$i[q]) >= x) now <- rbind(now, c(H$r[q[1]], H$r[q[length(q)]], 0))
    if (!is.null(now)) {    # which of them were there at the place before?
      if (!is.null(live)) { o <- outer(seq_len(nrow(now)), seq_len(nrow(live)), function(a, b) pmin(now[a, 2], live[b, 2]) - pmax(now[a, 1], live[b, 1]))
        while (max(o) >= 0) { w <- arrayInd(which.max(o), dim(o)); now[w[1], 3] <- live[w[2], 3]; o[w[1], ] <- -1; o[, w[2]] <- -1 } }
      for (a in seq_len(nrow(now))) if (now[a, 3] == 0) { P[[length(P) + 1L]] <- c(x, x, now[a, 1:2]); now[a, 3] <- length(P) } else { p <- P[[now[a, 3]]]; P[[now[a, 3]]] <- c(p[1], x, min(p[3], now[a, 1]), max(p[4], now[a, 2])) } }
    live <- now }
  if (!length(P)) return(NULL); P <- as.data.frame(do.call(rbind, P)); names(P) <- c("from","to","r1","r2"); P[P$to - P$from + 1 >= SHORT, ] }
pieces <- function(fam, X) bind_rows(lapply(SP, function(s) { H <- hits(s, fam, X); bind_rows(lapply(unique(X$nchr), function(q) { p <- count_one(H[H$nchr == q, ], sum(X$nchr == q)); if (is.null(p) || !nrow(p)) NULL else mutate(p, genome=s, nchr=q, .before=1) })) }))
cover <- function(from, to, n) cumsum(tabulate(from, n + 1) - tabulate(to + 1, n + 1))[seq_len(n)]
depth <- function(P, X) bind_rows(lapply(SP, function(s) bind_rows(lapply(unique(X$nchr), function(q) { n <- sum(X$nchr == q); p <- P[P$genome == s & P$nchr == q, ]; tibble(genome=s, nchr=q, i=seq_len(n), copies=as.integer(cover(p$from, p$to, n))) }))))
usual <- function(v) which.max(tabulate(v + 1)) - 1L; is_usual <- function(v) mean(v == usual(v))
X <- places("hog"); P <- pieces("hog", X); P$id <- seq_len(nrow(P)); P$chr <- B$chr[match(paste(P$genome, P$r1), paste(B$genome, B$r))]; D <- depth(P, X); of <- function(s) D$copies[D$genome == s]

# ---------------- 3. twins in D. capensis
P$pair <- P$id; E <- NULL
if (file.exists("DR/out/pairwise_ks.csv")) { b <- B[B$genome == CAP, ]; p <- P[P$genome == CAP, ]; at <- function(tip) b$r[match(sub("^[^@]*@", "", tip), b$gene)]
  k <- read_csv("DR/out/pairwise_ks.csv", show_col_types=FALSE) %>% filter(startsWith(seq1, CAP), startsWith(seq2, CAP), !is.na(dS), dS >= 0, dS < 5, codons >= 100) %>% mutate(a=at(seq1), b=at(seq2)) %>% filter(!is.na(a), !is.na(b)); within <- function(r, z) r >= z$r1 & r <= z$r2
  for (w in split(seq_len(nrow(p)), p$nchr)) if (length(w) > 1) for (j in seq_along(w)[-1]) for (l in seq_len(j - 1)) { u <- p[w[j], ]; v <- p[w[l], ]; if (min(u$to, v$to) < max(u$from, v$from)) next
    h <- within(k$a, u) & within(k$b, v) | within(k$b, u) & within(k$a, v); if (sum(h) > 2) E <- rbind(E, data.frame(a=u$id, b=v$id, genes=sum(h), dS=median(k$dS[h]))) }
  if (!is.null(E)) repeat { o <- P$pair; for (j in which(E$dS < TWIN)) { z <- P$pair %in% P$pair[c(E$a[j], E$b[j])]; P$pair[z] <- min(P$pair[z]) }; if (all(o == P$pair)) break } }
once <- unlist(lapply(unique(X$nchr), function(q) { n <- sum(X$nchr == q); p <- P[P$genome == CAP & P$nchr == q, ]; Reduce(`+`, lapply(split(p, p$pair), function(z) as.integer(cover(z$from, z$to, n) > 0)), integer(n)) })); PAIRS <- any(E$dS < TWIN)

# ---------------- 4. print
SM <- bind_rows(lapply(SP, function(s) { v <- of(s); q <- round(100*tabulate(pmin(v, 8) + 1, 9)/length(v), 1); names(q) <- c(0:7, "8+"); bind_cols(tibble(genome=name(s), chromosomes=n_distinct(B$chr[B$genome == s]), pieces=sum(P$genome == s), usual=usual(v)), as.data.frame(t(q))) }))
cat(sprintf("\n  %s places on %d chromosomes of Nepenthes. Copies found, in %% of the places (no number given)\n\n", fmt(nrow(X)), n_distinct(X$nchr))); print(as.data.frame(SM), row.names=FALSE)
if (PAIRS) { tw <- E$dS < TWIN; six <- of(CAP) == 6; cat(sprintf("\n  D. capensis, twins counted once: %d copies at %s of the places%s\n    pairs of pieces above the same place: %d twins, median dS %.2f, at most %.2f | %d others, median dS %.2f, at least %.2f\n", usual(once), pc(is_usual(once)), if (any(six)) sprintf(". Where it has six copies, they are three pairs of twins at %s", pc(mean(once[six] == 3))) else "", sum(tw), median(E$dS[tw]), max(E$dS[tw]), sum(!tw), median(E$dS[!tw]), min(E$dS[!tw]))) } else cat("\n  *** no twins found in D. capensis ***\n")
X2 <- places("og"); D2 <- depth(pieces("og", X2), X2); cat(sprintf("\n  with OrthoFinder's first families instead, made without trees (%s places): %s\n", fmt(nrow(X2)), paste(sapply(SP, function(s) { v <- D2$copies[D2$genome == s]; sprintf("%s %d at %s", short(s), usual(v), pc(is_usual(v))) }), collapse=", ")))

# ---------------- 5. the strips: one for each copy. What exceeds the usual number goes above them. Ends may overlap by TOL places
K <- sapply(SP, function(s) usual(of(s))); if (PAIRS) K[CAP] <- 2L*usual(once); TOL <- 60L
strips <- function(from, to, K) { cut <- pmin(TOL/2, (to - from)/2); f <- from + cut; t <- to - cut; out <- logical(length(f)); lane <- integer(length(f)); over <- function(x) which(!out & f <= x & t >= x)
  repeat { d <- sapply(f, function(x) length(over(x))); if (max(d) <= K) break; w <- over(f[which.max(d)]); out[w[which.min((to - from)[w])]] <- TRUE }
  for (g in list(which(!out), which(out))) { end <- numeric(0); for (j in g[order(f[g])]) { free <- which(end < f[j]); b <- if (length(free)) free[which.max(end[free])] else length(end) + 1L; end[b] <- t[j]; lane[j] <- b + if (out[j]) K else 0L } }; lane }
P$strip <- 0L; for (s in SP) for (q in unique(X$nchr)) { w <- which(P$genome == s & P$nchr == q); if (!length(w)) next
  if (s != CAP || !PAIRS) { P$strip[w] <- strips(P$from[w], P$to[w], K[[s]]); next }
  g <- split(w, P$pair[w]); g <- g[lengths(g) > 1]; k <- K[[s]]    # twins share a pair of strips
  if (length(g)) { slot <- strips(sapply(g, function(z) min(P$from[z])), sapply(g, function(z) max(P$to[z])), k/2); for (j in which(slot <= k/2)) { l <- strips(P$from[g[[j]]], P$to[g[[j]]], 2); P$strip[g[[j]]] <- ifelse(l > 2, 0L, 2L*(slot[j] - 1L) + l) } }
  left <- w[P$strip[w] == 0L]; for (z in left[order(P$from[left] - P$to[left])]) {    # the rest goes where there is room, long ones first
    clash <- sapply(seq_len(k), function(l) { o <- w[P$strip[w] == l]; if (length(o)) max(pmin(P$to[o], P$to[z]) - pmax(P$from[o], P$from[z])) else -1 }); P$strip[z] <- if (min(clash) <= min(TOL, (P$to[z] - P$from[z])/2)) which.min(clash) else k + 1L } }
write_csv(D, "DR/out/DR54_copies.csv"); write_csv(P %>% transmute(genome, nepenthes=nchr, first_place=from, last_place=to, chr, first_gene=B$gene[match(paste(genome, r1), paste(B$genome, B$r))], last_gene=B$gene[match(paste(genome, r2), paste(B$genome, B$r))], piece=id, pair, strip), "DR/out/DR54_pieces.csv")
HIT <- bind_rows(lapply(SP, function(s) { H <- hits(s, "hog", X); p <- P[P$genome == s, ]; bind_rows(lapply(seq_len(nrow(p)), function(j) { z <- p[j, ]; h <- H[H$nchr == z$nchr & H$i >= z$from & H$i <= z$to & H$r >= z$r1 & H$r <= z$r2, ]; tibble(id=z$id, genome=s, nchr=z$nchr, i=h$i, y=(h$r - z$r1)/max(1, z$r2 - z$r1)) })) }))

# ---------------- 6. draw
CHR <- unique(X$nchr); LEN <- sapply(CHR, function(q) sum(X$nchr == q)); INK <- "#262624"; SUB <- "#66645F"; GR <- "#CFCBC2"; RED <- "#B3261E"
UNIT <- setNames(colorRampPalette(c("#C4645C","#F5915C","#FFC765","#FCF8D5","#BEF3F9","#66B8FF","#6666FF","#9C63E1","#F4BDFF"))(8), paste0("chr", c(2:7, 9, 10), "_dom"))    # GENESPACE's colours of the ancestral chromosomes, as in figures 1 and 3
if (!all(CHR %in% names(UNIT))) UNIT <- setNames(rep_len(UNIT, length(CHR)), CHR); PALE <- sapply(UNIT, function(z) { v <- col2rgb(z)[, 1]/255; a <- .30 + .62*sum(v*c(.3, .6, .1)); rgb(1 - a*(1 - v[1]), 1 - a*(1 - v[2]), 1 - a*(1 - v[3])) })
W <- 10.6; HGT <- 8.95; png("DR/fig/paper/S0b_count_the_copies.png", width=W*200, height=HGT*200, res=200, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK); plot(NA, xlim=c(0, W), ylim=c(HGT, 0), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i")
tx <- function(x, y, s, col=INK, cex=.86, adj=0, ...) text(x, y, s, col=col, cex=cex, adj=c(adj, .5), ...); anc <- function(q) sub("chr(.*)_dom", "\\1", q)
three <- all(K[setdiff(DROS, CAP)] == 3) && PAIRS && K[[CAP]] == 6
t1 <- if (three) "All sundews are mesohexaploids" else "How many copies of the ancestral genome each genome holds"; tx(.25, .32, t1, cex=1.25, font=2); if (three) tx(.25 + strwidth(paste0(t1, " "), cex=1.25, font=2), .32, "(three copies of the ancestral genome, D. capensis 2 \u00d7 3)", cex=1.1); if (nzchar(NOTE)) tx(W - .2, .32, NOTE, RED, .85, 1, font=2)

# 1: one chromosome as a dotplot, the one where the usual numbers are found most often
full <- sapply(CHR, function(q) mean(sapply(SP, function(s) mean(D$copies[D$genome == s & D$nchr == q] == K[[s]])))); best <- CHR[which.max(full)]; n <- LEN[[best]]; ok <- Reduce(`&`, lapply(SP, function(s) D$copies[D$genome == s & D$nchr == best] == K[[s]])); edge <- sort(unique(unlist(P[P$nchr == best, c("from", "to")]))); far <- sapply(seq_len(n), function(x) min(abs(x - edge))); at <- if (any(ok)) which.max(ifelse(ok, far, -1)) else round(n/2)    # counted where no box ends nearby
tx(.25, .78, sprintf("1  One chromosome of Nepenthes (chr %s) against each species", anc(best)), cex=.95, font=2)
for (k in 1:3) tx(.25, 1.03 + .2*(k - 1), c("Left to right: the genes along this chromosome. Each dot is a gene, each box a stretch of a chromosome with the same genes in the same order.", "Bottom to top: the matching stretches, one chromosome of the species after the other (small numbers). The rest of its genome is cut out.", "Go up from any gene and count the lines: that is the number of copies.")[k], SUB, .78)
x0 <- .45; pw <- 1.36; pg <- .31; base <- 3.38; u <- .335/n
for (k in seq_along(SP)) { s <- SP[k]; p <- P[P$genome == s & P$nchr == best, ] %>% arrange(num(chr), r1); xl <- x0 + (k - 1)*(pw + pg); len <- p$to - p$from + 1; top <- cumsum(len); bot <- top - len; h <- HIT[HIT$genome == s & HIT$nchr == best, ]; j <- match(h$id, p$id); xa <- xl + pw*(at - .5)/n
  tx(xl + pw/2, base + .17, name(s), adj=.5, font=3); segments(xl, base, xl + pw, base, lwd=1); if (!nrow(p)) next
  rect(xl + pw*(p$from - 1)/n, base - bot*u, xl + pw*p$to/n, base - top*u, col=PALE[best], border=NA); points(xl + pw*(h$i - .5)/n, base - (bot[j] + h$y*len[j])*u, pch=16, cex=.17, col=INK)
  e <- c(which(p$chr[-1] != p$chr[-nrow(p)]), nrow(p)); b <- c(0, head(top[e], -1)); segments(xl, base - top[head(e, -1)]*u, xl + pw, base - top[head(e, -1)]*u, col=GR, lwd=.8); big <- (top[e] - b)*u > .09; tx(xl + pw + .04, base - (top[e] + b)[big]/2*u, num(p$chr[e])[big], SUB, .64)
  y1 <- base - max(top)*u - .07; segments(xa, base, xa, y1, col=RED, lwd=1); w <- which(p$from <= at & p$to >= at); tx(xa, y1 - .11, length(w), RED, 1, .5, font=2)
  for (j in w) { z <- h[h$id == p$id[j], ]; z <- z[order(abs(z$i - at))[seq_len(min(5, nrow(z)))], ]; points(xa, base - (bot[j] + median(z$y)*len[j])*u, pch=21, bg="white", col=RED, cex=.8, lwd=1.2) } }

# 2: all chromosomes in strips
tx(.25, 3.92, "2  All eight chromosomes, one strip for each copy", cex=.95, font=2); tx(.25, 4.16, "The same boxes, moved into strips. One set of chromosomes for each species. White: no copy found. Thin lines above: more copies than usual", SUB, .78); tx(9.05, 3.92, "Copies found", cex=.95, font=2); tx(9.05, 4.16, "at each Nepenthes gene", SUB, .78)
xs <- 2.12; gap <- .09; uu <- (8.72 - xs - gap*(length(CHR) - 1))/sum(LEN); X0 <- setNames(xs + c(0, head(cumsum(LEN), -1))*uu + gap*(seq_along(CHR) - 1), CHR); y <- 4.55; tx(xs - .22, y - .13, "Nepenthes chr", SUB, .72, 1)
for (q in CHR) { rect(X0[q], y - .045, X0[q] + LEN[q]*uu, y + .015, col=UNIT[q], border=NA); tx(X0[q] + LEN[q]*uu/2, y - .13, anc(q), SUB, .74, .5) }
two_n <- unlist(lapply(c("species.csv", "external_genomes.csv"), function(f) { f <- file.path("../../../config", f); if (!file.exists(f)) return(NULL); t <- read.csv(f, stringsAsFactors=FALSE); setNames(t[[grep("^chr_number", names(t))[1]]], t$species_id) }))
word <- function(n) { w <- c("4"="tetraploid", "6"="hexaploid", "8"="octoploid", "10"="decaploid", "12"="dodecaploid")[as.character(n)]; if (is.na(w)) paste0(n, "-ploid") else w[[1]] }
what <- lapply(setNames(SP, SP), function(s) { ch <- unique(B$chr[B$genome == s]); sets <- unname(two_n[s])/length(ch); c(if (length(sets) && !is.na(sets) && sets == round(sets)) sprintf("%s: %d sets \u00d7 %d copies", word(sets*K[[s]]), as.integer(sets), as.integer(K[[s]])) else sprintf("%d chromosomes", length(ch)), if (!any(grepl("_hap", ch))) "unphased" else if (length(sets) && sets %in% 2) "phased, one of 2 sets used" else if (length(sets) && sets %in% 3:12) sprintf("one of %d sets used", as.integer(sets)) else "one set used") })
bars <- function(v, yb, hh, k, note="") { v <- tabulate(pmin(v, 7) + 1, 8)/length(v); hx <- 9.05; hb <- .15; rect(hx + 0:7*hb + .012, yb - hh*v, hx + 1:8*hb - .012, yb, col=ifelse(0:7 == k, INK, "#B9B6AE"), border=NA); segments(hx, yb, hx + 8*hb, yb, lwd=.8)
  tx(hx + (0:7 + .5)*hb, yb + .075, 0:7, ifelse(0:7 == k, INK, "#9B988F"), ifelse(0:7 == k, .76, .66), .5, font=ifelse(0:7 == k, 2, 1)); l <- k < 5; tx(hx + (k + .5)*hb + (if (l) .11 else -.11), if (l) yb - hh*v[k + 1] + .05 else yb - hh*max(v[k + 1] - .05/hh, v[k] + .08/hh), pc(v[k + 1]), cex=.76, adj=if (l) 0 else 1, font=2); if (nzchar(note)) tx(hx + 4*hb, yb + .23, note, SUB, .70, .5) }
y <- y + .15; if (PAIRS) what[[CAP]] <- append(what[[CAP]], sprintf("%d copies = %d pairs of twins", as.integer(K[[CAP]]), as.integer(K[[CAP]]/2)), 1)    # twins share a number at the strips and count once in the bars
for (s in SP) { k <- K[[s]]; pr <- s == CAP && PAIRS; h <- if (pr) .10 else .12; off <- cumsum(c(0, rep_len(h + (if (pr) c(.012, .045) else .03), k))); H1 <- off[k] + h; HR <- max(H1, if (pr) .74 else .44); y0 <- y + .08 + (HR + H1)/2; p <- P[P$genome == s, ]; up <- p$strip > k; ya <- ifelse(up, y0 - H1 - .025, y0 - off[pmin(p$strip, k)])
  rect(X0[p$nchr] + (p$from - 1)*uu, ya - ifelse(up, .025, h), X0[p$nchr] + p$to*uu, ya, col=ifelse(up, UNIT[p$nchr], PALE[p$nchr]), border=NA); z <- HIT[HIT$genome == s, ]; m <- match(z$id, p$id); z <- z[!up[m], ]; m <- m[!up[m]]; points(X0[z$nchr] + (z$i - .5)*uu, ya[m] - h*(.09 + .82*z$y), pch=16, cex=.10, col=INK)
  ym <- y0 - H1/2; yt <- ym - .085*(length(what[[s]]) - 2); tx(.25, yt - .175, name(s), font=3, cex=.92); for (j in seq_along(what[[s]])) tx(.25, yt - .165 + .17*j, what[[s]][j], SUB, .70)
  m <- if (pr) seq_len(k/2) else seq_len(k); tx(xs - .07, if (pr) y0 - off[2*m - 1] - h - .006 else y0 - off[m] - h/2, m, SUB, .70, 1)
  if (pr) bars(once, ym + .10, .36, usual(once), "twins counted once") else bars(of(s), y0 - .03, H1 - .03, k); y <- ym + HR/2 + .14 }
invisible(dev.off()); cat(sprintf("\n  part 1 shows chr %s (usual number of copies at %s of its places, others %s to %s), counted at place %d of %d\n  above the strips: %s\n  wrote DR/fig/paper/S0b_count_the_copies.png\n", anc(best), pc(max(full)), pc(min(full)), pc(sort(full, decreasing=TRUE)[2]), at, n, paste(sapply(SP, function(s) sprintf("%s %d of %d pieces", short(s), sum(P$genome == s & P$strip > K[[s]]), sum(P$genome == s))), collapse=", ")))
