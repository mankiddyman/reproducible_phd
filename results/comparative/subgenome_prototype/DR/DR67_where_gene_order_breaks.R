#!/usr/bin/env Rscript
# DR67 -- where along the chromosomes did gene order break?
#
# In many plants crossovers crowd at the chromosome ends. Do the places where chromosomes broke
# do that too, and does it hang on the kind of centromere? No ancestor has to be known for this:
#
# BREAK    five genes on the left, five on the right, and in no other genome is one of the first
#          five a neighbour (within 20 genes) of one of the second five. What another species has
#          as well is older than the split of the two and does not count. So these are the
#          species' own breaks. If the old order goes on after a gap, genes were lost there and
#          nothing broke. A break that D. capensis has on two twin chromosomes is older than its own
#          doubling and counts once
# FUSION   both sides are chromosome ends in another genome: two ends were joined, nothing broke
# INVERSION two breaks that would fit together again if the piece between them were turned round
# WHERE    from one end of today's chromosome to the other, counted in GENES, not in Mb. Counted in
#          Mb every genome with its genes at the chromosome ends shows more breaks there, also when
#          they fall anywhere, because a break is only seen between genes
# CHANCE   the same inversions and breaks thrown at random places of the same genome
#
# Own breaks have had different time to gather: since the split from the nearest relative here (AGE,
# million years, from the time tree).
# The centromere types are read from config/. The three genomes of a type are also looked at
# together, with the same weight. Six genomes with common ancestors are few independent cases: this
# describes them, it proves no rule. A species' own breaks include the errors of its assembly.
# Turned pieces of fewer than about 40 genes are not seen.
#
# TESTED on made-up genomes of this size with known breaks. 99.8% of 2,476 breaks found are real, 90%
# of them the species' own, the others older. Three genomes together: breaks three times denser at the
# ends were found in 23 of 24 sets, twice as dense in 12 of 24. Where they were spread evenly over the
# genes, "more at the ends" came out in 1 of 156 tests. "Fewer at the ends" came out in 15, so
# that one needs a ratio below 0.4 to be believed. All this with about 50 breaks a genome. With
# 15 to 20, as Dionaea and D. binata have here, three times denser was found in only 11 of 24 sets
#
# IN   ../genespace/results/combBed.txt, config/species.csv, config/external_genomes.csv
# OUT  DR/out/DR67_breaks.csv, DR67_species.csv, DR/fig/trees/18_where_gene_order_breaks.png
# RUN  Rscript DR/DR67_where_gene_order_breaks.R        under a minute
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages(library(dplyr)); options(width=200, dplyr.summarise.inform=FALSE); setwd(Sys.getenv("SUBG_BASE", getwd())); set.seed(67); NOTE <- Sys.getenv("FIG_NOTE")
SP <- c("Dionaea_muscipula","Drosera_binata","Drosera_capensis","Drosera_regia","Drosera_paradoxa","Drosera_scorpioides"); ALL <- c("Nepenthes_gracilis", SP); SIDE <- 5; NEAR <- 20; GAP <- 100; MOST <- 6; ROUNDS <- as.integer(Sys.getenv("ROUNDS", 1000))
conf <- bind_rows(lapply(file.path(Sys.getenv("CONFIG", "../../../config"), c("species.csv","external_genomes.csv")), function(f) read.csv(f, colClasses="character")[, c("species_id","centromere")])); TYPE <- setNames(conf$centromere[match(SP, conf$species_id)], SP); if (anyNA(TYPE)) stop("no centromere type in config/ for ", paste(SP[is.na(TYPE)], collapse=", "))
name <- function(g) sub("Drosera_", "D. ", sub("_muscipula", "", g)); AGE <- c(Dionaea_muscipula=58.1, Drosera_regia=58.1, Drosera_capensis=40.8, Drosera_binata=30.0, Drosera_paradoxa=21.5, Drosera_scorpioides=21.5); KINDS <- c("monocentric","holocentric"); SP <- SP[order(match(TYPE[SP], KINDS))]

# ---- 1. genes in their order, and their families. Tandem copies count once, and big families not at all
B <- read.table("../genespace/results/combBed.txt", header=TRUE, sep="\t", quote="", comment.char="", stringsAsFactors=FALSE); if (length(miss <- setdiff(ALL, B$genome))) stop("not in combBed.txt: ", paste(miss, collapse=", "))
B <- B[B$genome %in% ALL & (is.na(as.logical(B$isArrayRep)) | as.logical(B$isArrayRep)), c("genome","chr","start","id","globHOG")]; B <- B[order(match(B$genome, ALL), B$chr, B$start), ]; B$key <- paste(B$genome, B$chr); B$fam <- match(B$globHOG, unique(B$globHOG)); B$fam[is.na(B$globHOG) | B$globHOG == ""] <- NA
B$place <- seq_len(nrow(B)) + 1000*match(B$key, unique(B$key))                                    # so that the ends of two chromosomes are never neighbours
few <- ave(B$place, B$genome, B$fam, FUN=length) <= MOST*ifelse(B$genome %in% c("Drosera_capensis","Nepenthes_gracilis"), 2, 1); GEN <- match(B$genome, ALL); there <- few & !is.na(B$fam); there <- there & ave(GEN, B$fam, FUN=function(v) length(unique(v))) > 1
code <- function(a, b) pmin(a, b)*1e6 + pmax(a, b); ROW <- split(which(there), B$fam[there])
PAIRS <- lapply(setNames(ALL, ALL), function(g) { w <- which(B$genome == g); f <- ifelse(there[w], B$fam[w], NA); p <- B$place[w]; n <- length(w); unique(unlist(lapply(seq_len(NEAR), function(d) { i <- seq_len(n - d); ok <- p[i + d] - p[i] == d & !is.na(f[i]) & !is.na(f[i + d]); code(f[i][ok], f[i + d][ok]) }))) })     # every two families within NEAR genes of each other

# ---- 2. the breaks of one genome
find_breaks <- function(g) { near <- sort(unique(unlist(PAIRS[setdiff(ALL, g)]))); is_near <- function(a, b) { x <- code(a, b); i <- findInterval(x, near); a == b | i > 0 & near[pmax(i, 1)] == x }; me <- match(g, ALL)
  m <- B[B$genome == g & there, ]; n <- nrow(m); f <- m$fam; u <- match(m$key, unique(m$key)); k <- seq_len(n - 1); link <- integer(n - 1); full <- rep(TRUE, n - 1)
  for (a in 0:(SIDE - 1)) for (b in 1:SIDE) { i <- k - a; j <- k + b; ok <- i >= 1 & j <= n; ok[ok] <- u[i[ok]] == u[j[ok]]; full <- full & ok; link[ok] <- link[ok] + is_near(f[i[ok]], f[j[ok]]) }
  i <- seq_len(n - 2); skip <- c(u[i] == u[i + 2] & is_near(f[i], f[i + 2]), FALSE, FALSE); good <- c(u[-1] == u[-n] & is_near(f[-n], f[-1]), FALSE) | skip                                   # on either side the genes must be neighbours of each other elsewhere
  steps <- function(i) { z <- integer(n - 1); ok <- i >= 1 & i <= n; z[ok] <- good[i[ok]]; z }; left <- Reduce(`+`, lapply(1:(SIDE - 1), function(a) steps(k - a))); right <- Reduce(`+`, lapply(1:(SIDE - 1), function(b) steps(k + b))); judged <- full & left >= SIDE - 2 & right >= SIDE - 2
  hit <- which(judged & link == 0); if (length(hit)) hit <- vapply(split(hit, cumsum(c(TRUE, diff(hit) > SIDE))), function(w) w[which.max((left + right)[w])], 0L)
  at <- function(x) { r <- ROW[[as.character(x)]]; B$place[r[GEN[r] != me]] }
  goes_on <- function(k) { l <- lapply(f[k:(k - SIDE + 1)], at); r <- lapply(f[(k + 1):(k + SIDE)], at); for (i in 1:2) for (j in 1:2) for (p in l[[i]]) for (q in r[[j]]) if (p != q && abs(q - p) <= GAP) { d <- sign(q - p); on <- function(v, from, to) any((v - from)*d > 0 & (v - to)*d <= 0)
    if (sum(vapply(l[-(1:i)], on, NA, from=p - d*GAP, to=p)) >= 2 && sum(vapply(r[-(1:j)], on, NA, from=q, to=q + d*GAP)) >= 2) return(TRUE) }; FALSE }
  hit <- unname(hit); if (length(hit)) hit <- hit[!vapply(hit, goes_on, NA)]; list(m=m, u=u, hit=hit, full=which(full), judged=sum(judged), is_near=is_near) }
F <- lapply(setNames(SP, SP), find_breaks); FIRST <- tapply(B$place, B$key, min); LAST <- tapply(B$place, B$key, max)
old_end <- function(g, k, left) { m <- F[[g]]$m; me <- match(g, ALL); r <- lapply(m$fam[if (left) k:(k - SIDE + 1) else (k + 1):(k + SIDE)], function(x) { v <- ROW[[as.character(x)]]; v[GEN[v] != me] })
  for (i in 1:2) for (v in r[[i]]) { p <- B$place[v]; o <- unlist(r[-(1:i)]); o <- B$place[o][B$key[o] == B$key[v]]; o <- o[abs(o - p) <= GAP]; if (length(o) > 1 && (median(o) < p && LAST[[B$key[v]]] - p <= NEAR || median(o) > p && p - FIRST[[B$key[v]]] <= NEAR)) return(TRUE) }; FALSE }
K <- bind_rows(lapply(SP, function(g) { h <- F[[g]]; k <- h$hit; if (!length(k)) return(NULL); d <- data.frame(genome=g, chr=h$m$chr[k], mb=(h$m$start[k] + h$m$start[k + 1])/2e6, left=h$m$id[k], right=h$m$id[k + 1], k=k, mate=NA); d$kind <- ifelse(vapply(k, function(x) old_end(g, x, TRUE) && old_end(g, x, FALSE), NA), "fusion", "break")
  L <- function(x) x:(x - SIDE + 1); R <- function(x) (x + 1):(x + SIDE); fit <- function(a, b) { x <- expand.grid(a, b); any(h$is_near(h$m$fam[x[, 1]], h$m$fam[x[, 2]])) }
  for (i in seq_len(nrow(d))) if (d$kind[i] == "break") for (j in which(d$chr == d$chr[i] & seq_len(nrow(d)) > i & d$kind == "break")) if (fit(L(d$k[i]), L(d$k[j])) && fit(R(d$k[i]), R(d$k[j]))) { d$mate[c(i, j)] <- c(j, i); d$kind[c(i, j)] <- "inversion"; break }
  fam <- function(x) unique(h$m$fam[x[x >= 1 & x <= nrow(h$m)]]); lf <- lapply(d$k, function(x) fam(x - 0:9)); rf <- lapply(d$k, function(x) fam(x + 1:10)); alike <- function(a, b) length(intersect(a, b)); drop <- logical(nrow(d))                        # the same genes on both sides
  for (i in seq_len(nrow(d))[-1]) for (j in seq_len(i - 1)) if (!drop[j] && !drop[i]) { v <- rbind(c(alike(lf[[i]], lf[[j]]), alike(rf[[i]], rf[[j]])), c(alike(lf[[i]], rf[[j]]), alike(rf[[i]], lf[[j]]))); drop[i] <- any(pmin(v[, 1], v[, 2]) >= 1 & rowSums(v) >= 3) }
  d$kind[drop] <- "twin"; d$kind[d$kind == "inversion" & drop[ifelse(is.na(d$mate), 1, d$mate)]] <- "break"; d }))

# ---- 3. where they lie, and where they would lie by chance
ends <- function(f) { d <- pmin(f, 1 - f); (mean(d < .1)/.2)/max(mean(d >= .2)/.6, 1e-9) }; depth <- function(f) mean(pmin(f, 1 - f)); tenth <- function(f) tabulate(pmin(10, floor(10*f) + 1), 10)/length(f)*10       # ends: how dense the outer 20% against the inner 60%
two <- function(z, x) min(1, 2*min((1 + sum(z <= x))/(length(z) + 1), (1 + sum(z >= x))/(length(z) + 1))); W <- list()
for (g in SP) { h <- F[[g]]; d <- K[K$genome == g, ]; w <- which(d$kind %in% c("break","inversion")); n <- length(w); if (n < 2) { cat(sprintf("\n  *** %s has %d breaks of its own. Left out where places are compared ***\n", name(g), n)); next }; u <- h$u; size <- tabulate(u); from <- cumsum(c(0, size)); f_ <- function(k) (k - from[u[k]])/size[u[k]]; fits <- logical(length(u)); fits[h$full] <- TRUE
  i <- which(d$kind == "inversion" & !is.na(d$mate) & d$mate > seq_len(nrow(d))); len <- d$k[d$mate[i]] - d$k[i]; one <- sum(d$kind == "break")
  spots <- lapply(len, function(l) { k <- seq_len(length(u) - l); k[u[k] == u[k + l] & fits[k] & fits[k + l]] }); pick <- function(v) v[sample.int(length(v), 1)]
  throw <- function() { got <- integer(0); free <- function(k) all(abs(outer(got, k, "-")) >= SIDE); for (j in seq_along(len)) for (try in 1:200) { k <- pick(spots[[j]]) + c(0, len[j]); if (free(k) || try == 200) { got <- c(got, k); break } }
    for (j in seq_len(one)) for (try in 1:200) { k <- pick(h$full); if (free(k) || try == 200) { got <- c(got, k); break } }; f_(got) }
  z <- matrix(replicate(ROUNDS, throw()), nrow=n); W[[g]] <- list(f=f_(d$k[w]), z=z, r=apply(z, 2, ends), d=apply(z, 2, depth), t=apply(z, 2, tenth), fusions=sum(d$kind == "fusion"), inversions=length(len), judged=h$judged) }
S <- bind_rows(lapply(SP, function(g) { w <- W[[g]]; if (is.null(w)) return(data.frame(species=name(g), centromere=TYPE[[g]], genes=F[[g]]$judged, breaks=sum(K$genome == g & K$kind != "fusion"), fusions=sum(K$genome == g & K$kind == "fusion"))); data.frame(species=name(g), centromere=TYPE[[g]], genes=w$judged, breaks=length(w$f), per_time=1000*length(w$f)/w$judged/AGE[[g]]*10, inversions=w$inversions, fusions=w$fusions, ends=ends(w$f), lo=quantile(w$r, .025), hi=quantile(w$r, .975), p=two(w$d, depth(w$f))) }))
SEEN <- intersect(SP, names(W)); P <- bind_rows(lapply(KINDS, function(t) { s <- SEEN[TYPE[SEEN] == t]; if (!length(s)) stop("no ", t, " genome with enough breaks"); m <- function(v) mean(vapply(s, v, 0)); r <- rowMeans(sapply(s, function(g) W[[g]]$r)); d <- rowMeans(sapply(s, function(g) W[[g]]$d)); data.frame(centromere=t, genomes=length(s), breaks=sum(vapply(s, function(g) length(W[[g]]$f), 0L)), ends=m(function(g) ends(W[[g]]$f)), lo=quantile(r, .025), hi=quantile(r, .975), p=two(d, m(function(g) depth(W[[g]]$f)))) }))
write.csv(K[, c("genome","chr","mb","left","right","kind")], "DR/out/DR67_breaks.csv", row.names=FALSE, quote=FALSE); write.csv(bind_rows(S, P %>% mutate(species="three together")), "DR/out/DR67_species.csv", row.names=FALSE, quote=FALSE)
if (nzchar(Sys.getenv("NO_FIG"))) quit(save="no")
n1 <- function(x, k=1) formatC(x, format="f", digits=k); rng <- function(a, b) sprintf("%s to %s", n1(a), n1(b)); pv <- function(p) ifelse(p < .01, sprintf("%.3f", p), sprintf("%.2f", p))
cat("\n  THE BREAKS IN GENE ORDER THAT ONLY ONE GENOME HAS, and where they lie\n  ends / middle: how many times denser they are in the outer 20% of a chromosome than in its inner 60%, counted in genes\n  by chance: the same breaks at random places (95%). It is below 1, because the two ends of an inversion do not fit into one tip\n\n")
print(S %>% transmute(species, centromere, `genes judged`=format(genes, big.mark=","), breaks, `per 1,000 genes in 10 My`=n1(per_time), inversions, `fusions of two ends`=fusions, `ends / middle`=n1(ends), `by chance`=rng(lo, hi), p=pv(p)), row.names=FALSE)
for (g in SP) { d <- K[K$genome == g & K$kind == "fusion", ]; d <- d[order(as.integer(sub("\\D*(\\d+).*", "\\1", d$chr)), d$mb), ]; cat(sprintf("%s  two old ends meet in %-14s: %s\n", if (g == SP[1]) "\n" else "", name(g), if (nrow(d)) paste(sprintf("%s at %.0f Mb", sub("_.*", "", d$chr), d$mb), collapse=", ") else "nowhere")) }
cat("\n  the three genomes of a type together, with the same weight:\n\n"); print(P %>% transmute(centromere, genomes, breaks, `ends / middle`=n1(ends), `by chance`=rng(lo, hi), p=pv(p)), row.names=FALSE)
if (any(P$p < .05 & P$ends < (P$lo + P$hi)/2)) cat("\n  careful with FEWER at the ends: on made-up genomes that came out falsely in 1 of 10 cases. Believe it only below 0.4\n")

# ---- 4. draw. Thick: the three genomes together. Thin: each of them
INK <- "#262624"; SUB <- "#66645F"; BAND <- "#E2DFD7"; THIN <- "#A9A69D"; WD <- 10; HT <- 4.75; V <- lapply(W, function(w) tenth(w$f)); TOP <- max(3, ceiling(max(unlist(V)))); mids <- (1:10 - .5)/10; PW <- 4.05; PH <- 2.35; Y0 <- .78
png("DR/fig/trees/18_where_gene_order_breaks.png", width=WD*300, height=HT*300, res=300, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK); plot(NA, xlim=c(0, WD), ylim=c(0, HT), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i")
tx <- function(x, y, s, col=INK, cex=.85, adj=0, ...) text(x, y, s, col=col, cex=cex, adj=c(adj, .5), ...); tx(.15, HT - .26, "Where gene order broke, from one end of the chromosomes to the other", cex=1.2, font=2); tx(.15, HT - .54, "Breaks that no other genome has, placed by counting genes. 1 = as many as on average. Grey: the same breaks at random places (95%)", SUB, .82); if (nzchar(NOTE)) tx(WD - .15, HT - .26, NOTE, "#B3261E", .85, 1, font=2)
for (r in 1:2) { s <- SEEN[TYPE[SEEN] == KINDS[r]]; q <- P[r, ]; x0 <- c(.85, 5.75)[r]; X <- function(v) x0 + v*PW; Y <- function(v) Y0 + pmin(v, TOP)/TOP*PH; m <- rowMeans(do.call(cbind, V[s])); b <- apply(Reduce(`+`, lapply(W[s], `[[`, "t"))/length(s), 1, quantile, c(.025, .975))
  tx(x0, Y0 + PH + .50, paste0(toupper(substr(KINDS[r], 1, 1)), substring(KINDS[r], 2)), cex=1.05, font=2); tx(x0 + PW, Y0 + PH + .50, sprintf("ends / middle %s, by chance %s, p = %s", n1(q$ends), rng(q$lo, q$hi), pv(q$p)), SUB, .80, 1)
  x <- x0; for (g in s) { v <- name(g); tx(x, Y0 + PH + .22, v, SUB, .80, font=3); x <- x + strwidth(v, cex=.80, font=3) + .05; v <- paste0(length(W[[g]]$f), if (g == s[length(s)]) " breaks" else ","); tx(x, Y0 + PH + .22, v, SUB, .80); x <- x + strwidth(v, cex=.80) + .09 }
  for (k in 1:10) rect(X((k - 1)/10), Y(b[1, k]), X(k/10), Y(b[2, k]), col=BAND, border=NA); segments(x0, Y(1), x0 + PW, Y(1), col=THIN, lwd=.8, lty=3); for (g in s) lines(X(mids), Y(V[[g]]), col=THIN, lwd=1.1); lines(X(mids), Y(m), lwd=2.6); points(X(mids), Y(m), pch=21, bg=INK, col="white", cex=1.25, lwd=.9)
  segments(x0, Y(0), x0 + PW, Y(0), lwd=.9); for (t in 0:TOP) { segments(x0 - .05, Y(t), x0, Y(t), lwd=.9); tx(x0 - .10, Y(t), t, SUB, .82, 1) }; text(x0 - .42, Y0 + PH/2, "breaks, 1 = average", cex=.85, srt=90)
  for (t in c(0, .5, 1)) segments(X(t), Y(0), X(t), Y(0) - .05, lwd=.9); tx(X(0), Y(0) - .18, "one end", SUB, .82, 0); tx(X(.5), Y(0) - .18, "middle", SUB, .82, .5); tx(X(1), Y(0) - .18, "other end", SUB, .82, 1) }
tx(.15, .20, "Thick: the three genomes together, with the same weight. Thin: each of them", SUB, .80)
invisible(dev.off()); cat("\n  wrote DR/fig/trees/18_where_gene_order_breaks.png\n")
