#!/usr/bin/env Rscript
# DR58 -- one figure for the section on A and A': how the two As of a sundew are told
# apart, what comes out, and whether it holds. No label is made here.
#
# a ONE GENE: a real gene tree with both As of all four core species. Two A genes of two
#   species are near (they split with the species) or far (they split before, when the two
#   As split)
# b TWO BLOCKS: one real block of paradoxa against two of scorpioides. Every shared gene is
#   a line, near or far. Mostly near: the same A. Mostly far: the other A
# c ALL BLOCKS: for the core species every pair of blocks with 5 shared genes or more, by
#   the share of near genes (DR57). For regia every A block, by the share of its genes that
#   are closer to Dionaea's A than their partner is (as in DR35)
# d THE TEST: loci where two plants both kept two As. Who sits with whom in the gene tree?
#   The same question for the core species with each other and for regia with the core
#   species. The labels come from one half of the loci, the trees from the other half.
#   Four copies can pair in three ways:
#   - A with A and A' with A': A and A' split before the species did
#   - A with A' and A' with A, crosswise: the same tree with the labels swapped. As
#     frequent as the first if the labels mean nothing (labels by a coin, mean of 1,000)
#   - each plant's own two: A and A' split after the species did, in each one by itself
#   So a label only decides between the first two. The third needs no label
#
# IN   DR/out/DR35_copies.csv, DR34_distances.csv, DR02_blocks.csv, DR46_names.csv (regia
#      in part d), DR57_block_pairs.csv (part c), DR/phasing_functions.R
# OUT  DR/fig/paper/how_A_and_A2_are_told_apart.png, DR/out/DR58_pairing.csv
# RUN  Rscript DR/DR58_two_As_told_apart.R (half a minute)
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr) }); options(width=170, dplyr.summarise.inform=FALSE)
setwd(Sys.getenv("SUBG_BASE", getwd())); source("DR/phasing_functions.R"); dir.create("DR/fig/paper", showWarnings=FALSE, recursive=TRUE); NOTE <- Sys.getenv("FIG_NOTE"); set.seed(58)
CORE <- c("Drosera_capensis","Drosera_binata","Drosera_paradoxa","Drosera_scorpioides"); own <- function(s) sub("Drosera_", "", s); TIE <- 5e-4; rd <- function(f) read_csv(file.path("DR/out", f), show_col_types=FALSE); show <- function(d) print(as.data.frame(d), row.names=FALSE); fmt <- function(n) format(n, big.mark=",", trim=TRUE)
C <- rd("DR35_copies.csv") %>% mutate(unit=ifelse(genome == "Dionaea_muscipula" & is.na(unit), paste0("x", label), unit)) %>% filter(!is.na(unit)); BLK <- rd("DR02_blocks.csv"); D <- rd("DR34_distances.csv"); D <- bind_rows(D, D %>% rename(a=b, b=a))
C$block <- paste(C$genome, C$home, C$chr, block_of(BLK, C$genome, C$chr, C$mb), sep="|"); A <- C %>% filter(genome %in% CORE, label == "A")

# ---------------- near or far for every pair of A genes, as in DR35 and DR57
SPEED <- D %>% inner_join(A %>% select(locus, a=tip), by=c("locus","a")) %>% inner_join(C %>% filter(!genome %in% CORE) %>% transmute(locus, b=tip, unit=sub("^x", "Dionaea_", unit)), by=c("locus","b")) %>% group_by(unit) %>% mutate(x=d/median(d)) %>% group_by(locus) %>% summarise(speed=median(x)) %>% filter(speed > 0)
k <- A %>% select(locus, tip, genome, home, chr, mb, block, lineage)
Z <- D %>% filter(a < b) %>% inner_join(k %>% rename(a=tip, ga=genome, ca=chr, ma=mb, pa=block, la=lineage), by=c("locus","a")) %>% inner_join(k %>% select(-home) %>% rename(b=tip, gb=genome, cb=chr, mbb=mb, pb=block, lb=lineage), by=c("locus","b")) %>% inner_join(SPEED, by="locus") %>% filter(!(ga == gb & ca == cb & abs(ma - mbb) < .5), pa != pb) %>% mutate(y=log(pmax(d/speed, 1e-3)), i=pmin(match(ga, CORE), match(gb, CORE)), j=pmax(match(ga, CORE), match(gb, CORE)), one=la == lb)
border <- function(y, one) { m <- tapply(y, one, median); s <- tapply(y, one, mad); w <- mean(one); g <- seq(m[["TRUE"]], m[["FALSE"]], length.out=400); g[which.min(abs(w*dnorm(g, m[["TRUE"]], s[["TRUE"]]) - (1 - w)*dnorm(g, m[["FALSE"]], s[["FALSE"]])))] }
H <- Z %>% filter(i < j, !is.na(one)) %>% group_by(i, j) %>% summarise(near=median(y[one]), far=median(y[!one]), border=border(y, one)) %>% ungroup(); inside <- sapply(1:4, function(s) min(H$border[H$i == s | H$j == s])); hij <- paste(H$i, H$j)
Z$near <- Z$y < ifelse(Z$i == Z$j, inside[Z$i], H$border[match(paste(Z$i, Z$j), hij)])

# ---------------- d. the test for the core species: blocks sorted with one half of the loci, trees of the other half
two_sides <- function(W, tries=60) { n <- nrow(W); best <- NULL; top <- -Inf; for (t in 0:tries) { s <- if (t == 0) ifelse(eigen(W, symmetric=TRUE)$vectors[,1] >= 0, 1, -1) else sample(c(-1,1), n, TRUE); repeat { g <- s*drop(W %*% s); m <- which.min(g); if (g[m] >= 0) break; s[m] <- -s[m] }; v <- sum(W*outer(s, s)); if (v > top + 1e-9) { top <- v; best <- s } }; best }
sides <- function(z) unlist(lapply(unname(split(z, z$home)), function(z) { ids <- sort(unique(c(z$pa, z$pb))); W <- matrix(0, length(ids), length(ids)); x <- aggregate(v ~ i + j, data.frame(v=ifelse(z$near, 1, -1), i=match(z$pa, ids), j=match(z$pb, ids)), sum); W[cbind(x$i, x$j)] <- x$v; setNames(two_sides(W + t(W)), ids) }))
L <- sort(unique(Z$locus)); h <- setNames(seq_along(L) %% 2, L); G <- list(sides(Z[h[Z$locus] == 1, ]), sides(Z[h[Z$locus] == 0, ])); A$s <- unname(ifelse(h[A$locus] == 0, G[[1]][A$block], G[[2]][A$block]))
U <- A %>% filter(!is.na(s)) %>% distinct(locus, genome, s, .keep_all=TRUE)  # one gene of each kind per species (capensis: one of the twins)
W <- D %>% inner_join(U %>% transmute(locus, a=tip, u=paste(genome, s)), by=c("locus","a")) %>% inner_join(U %>% transmute(locus, b=tip, v=paste(genome, s)), by=c("locus","b")); key <- paste(W$locus, W$u, W$v); dd <- function(l, x, sx, y, sy) W$d[match(paste(l, x, sx, y, sy), key)]
way <- function(s1, s2, s3) { m <- pmin(s1, s2, s3); n <- (s1 < m + TIE) + (s2 < m + TIE) + (s3 < m + TIE); ifelse(is.na(m) | n > 1, NA, ifelse(s1 == m, 1L, ifelse(s2 == m, 2L, 3L))) }  # 1 matched, 2 crosswise, 3 each plant's own two
P <- bind_rows(lapply(combn(CORE, 2, simplify=FALSE), function(q) { l <- L; data.frame(locus=l, x=q[1], y=q[2], way=way(dd(l, q[1], 1, q[2], 1) + dd(l, q[1], -1, q[2], -1), dd(l, q[1], 1, q[2], -1) + dd(l, q[1], -1, q[2], 1), dd(l, q[1], 1, q[1], -1) + dd(l, q[2], 1, q[2], -1))) })) %>% filter(!is.na(way))
one_answer <- function(P) P %>% count(locus, way) %>% group_by(locus) %>% filter(n == max(n)) %>% filter(n() == 1) %>% ungroup(); CC <- one_answer(P); kc <- tabulate(CC$way, 3)
bu <- U$block[match(outer(paste(P$locus, P$x), c(1, -1), paste), paste(U$locus, U$genome, U$s))]; bv <- U$block[match(outer(paste(P$locus, P$y), c(1, -1), paste), paste(U$locus, U$genome, U$s))]; ids <- unique(c(bu, bv)); bu <- matrix(match(bu, ids), ncol=2); bv <- matrix(match(bv, ids), ncol=2)
coin <- rowMeans(replicate(1000, { r <- sample(c(-1, 1), length(ids), TRUE); ok <- r[bu[,1]] != r[bu[,2]] & r[bv[,1]] != r[bv[,2]] & P$way < 3; m <- (P$way == 1) == (r[bu[,1]] == r[bv[,1]]); c(sum(m & ok), sum(!m & ok))/sum(ok) }), na.rm=TRUE)
NM <- rd("DR46_names.csv"); r_ <- function(n) unlist(NM[NM$names == n, c("matched","crosswise","own_two")]); own2 <- kc[3]/sum(kc)
TT <- rbind(core=kc/sum(kc), core_coin=c((1 - own2)*coin, own2), regia=r_("other"), regia_coin=r_("random")); TN <- c(sum(kc), sum(kc), rep(NM$loci[NM$names == "other"], 2))
cat("\n  WHO SITS WITH WHOM? Loci where two plants both kept two As. Labels from one half of the loci, trees from the other half\n\n"); show(data.frame(plants=c("core species with each other","  labels by a coin","regia with a core species","  labels by a coin"), loci=TN, `A-A, A'-A' %`=round(100*TT[,1], 1), `crosswise %`=round(100*TT[,2], 1), `own two %`=round(100*TT[,3], 1), `matched among those that decide %`=round(100*TT[,1]/(TT[,1] + TT[,2]), 1), check.names=FALSE))
cat("\n  the core species pair by pair:\n\n"); show(P %>% group_by(x, y) %>% summarise(loci=n(), matched=round(100*mean(way == 1), 1), crosswise=round(100*mean(way == 2), 1), own_two=round(100*mean(way == 3), 1)) %>% ungroup() %>% mutate(x=own(x), y=own(y)))
cat(sprintf("\n  FOR THE TEXT  core species with each other: A with A %.1f%%, crosswise %.1f%%, own two %.1f%% of %s loci\n  regia with a core species:  A with A %.1f%%, crosswise %.1f%%, own two %.1f%% of %s loci\n", 100*TT[1,1], 100*TT[1,2], 100*TT[1,3], fmt(TN[1]), 100*TT[3,1], 100*TT[3,2], 100*TT[3,3], fmt(TN[3])))
write_csv(data.frame(test=rownames(TT), loci=TN, matched=TT[,1], crosswise=TT[,2], own_two=TT[,3]), "DR/out/DR58_pairing.csv")

# ---------------- c. every pair of blocks (core), every block (regia)
BP <- rd("DR57_block_pairs.csv") %>% filter(genes >= 5)
OUT <- D %>% inner_join(C %>% filter(genome == "Nepenthes_gracilis" | grepl("_B$", unit)) %>% select(locus, b=tip), by=c("locus","b")) %>% group_by(locus, a) %>% summarise(o=mean(d)) %>% ungroup()
RV <- D %>% inner_join(C %>% filter(unit == "regia_A") %>% select(locus, a=tip, block, lineage), by=c("locus","a")) %>% inner_join(C %>% filter(unit == "Dionaea_A") %>% select(locus, b=tip), by=c("locus","b")) %>% inner_join(OUT, by=c("locus","a")) %>% mutate(q=d - o) %>% group_by(locus) %>% filter(n_distinct(block) >= 2, max(q) - min(q) > TIE) %>% mutate(v=ifelse(q < min(q) + TIE, 1, ifelse(q > max(q) - TIE, 0, NA))) %>% ungroup() %>% filter(!is.na(v))
RB <- RV %>% group_by(block) %>% summarise(genes=n(), A=mean(v), lineage=lineage[1]) %>% ungroup(); all_r <- C %>% filter(unit == "regia_A") %>% distinct(block, lineage)
cat(sprintf("\n  regia: %d A blocks (%d called A, %d A'), %d of them have genes that vote, %d genes at %d loci. On the side of their block: %.1f%% of the genes\n", nrow(all_r), sum(all_r$lineage == "A"), sum(all_r$lineage != "A"), nrow(RB), nrow(RV), n_distinct(RV$locus), 100*mean((RV$v == 1) == (RV$lineage == "A")))); show(RB %>% transmute(block=sub("Drosera_regia[|]", "", block), label=sub("Ap", "A'", lineage), genes, `closer to Dionaea's A %`=round(100*A)) %>% arrange(desc(`closer to Dionaea's A %`)))

# ---------------- a. an example gene: as many of the eight copies kept as possible, near and far as usual
med <- H[H$i == 3 & H$j == 4, ]; KIND <- paste(rep(CORE, 2), rep(c("A","Ap"), each=4)); full <- A %>% filter(!is.na(lineage)) %>% mutate(kind=match(paste(genome, lineage), KIND)) %>% distinct(locus, kind, .keep_all=TRUE) %>% group_by(locus) %>% filter(all(c(3, 4, 7, 8) %in% kind)) %>% ungroup() %>% arrange(locus, kind)
dist <- local({ F <- D[D$locus %in% full$locus, ]; q <- paste(F$locus, F$a, F$b); function(l, a, b) F$d[match(paste(l, a, b), q)] })
# the rooted tree of some genes, from their distances along the gene tree, also to an outgroup gene: x of a node = its distance from the outgroup
rooted <- function(l, t, o) { m <- outer(t, t, function(a, b) dist(l, a, b)); diag(m) <- 0; q <- dist(l, t, rep(o, length(t))); if (anyNA(m) || anyNA(q)) return(NULL); g <- (outer(q, q, "+") - m)/2; diag(g) <- max(g); hc <- hclust(as.dist(max(g) - g), method="single"); list(merge=hc$merge, x=max(g) - hc$height, tip=q, m=m) }
EX <- bind_rows(lapply(unique(full$locus), function(l) { f <- full[full$locus == l, ]; o <- C[C$locus == l & (C$genome == "Nepenthes_gracilis" | grepl("_B$", C$unit)), ]; o <- o$tip[order(o$genome != "Nepenthes_gracilis")]; o <- o[!is.na(dist(l, rep(f$tip[1], length(o)), o))]; sp <- SPEED$speed[match(l, SPEED$locus)]; if (!length(o) || is.na(sp)) return(NULL)
  r <- rooted(l, f$tip, o[1]); if (is.null(r)) return(NULL); set <- list(); for (k in seq_len(nrow(r$merge))) set[[k]] <- sort(unlist(lapply(r$merge[k, ], function(i) if (i < 0) f$kind[-i] else set[[i]])))
  want <- lapply(list(1:4, 5:8, 2:4, 6:8, 3:4, 7:8), function(s) f$kind[f$kind %in% s]); good <- mean(vapply(want, function(s) any(vapply(set, identical, TRUE, s)), TRUE)); at <- function(k) which(f$kind == k); near <- r$m[at(3), at(4)]/sp; far <- r$m[at(3), at(8)]/sp
  data.frame(locus=l, out=o[1], copies=nrow(f), good=good, near=near, far=far, off=abs(log(near/exp(med$near))) + abs(log(far/exp(med$far))) + abs(log(r$m[at(7), at(8)]/sp/exp(med$near))) + sd(r$tip)/mean(r$tip) + .3*abs(log(sp))) })) %>% arrange(desc(copies + 3*(good == 1)), off)
cat(sprintf("\n  loci where the core species kept all eight A copies: %d. The example: %s with %d copies, near %.2f, far %.2f (median of paradoxa and scorpioides: %.2f and %.2f)\n", sum(EX$copies == 8), EX$locus[1], EX$copies[1], EX$near[1], EX$far[1], exp(med$near), exp(med$far)))

# ---------------- b. an example block: one of paradoxa, against two of scorpioides
PS <- Z %>% filter(i == 3, j == 4, !is.na(one)) %>% mutate(p=ifelse(ga == CORE[3], pa, pb), s=ifelse(ga == CORE[3], pb, pa), mp=ifelse(ga == CORE[3], ma, mbb), ms=ifelse(ga == CORE[3], mbb, ma))
B2 <- PS %>% group_by(p, s, one) %>% summarise(n=n(), near=sum(near), rho=suppressWarnings(cor(rank(mp), rank(ms)))) %>% ungroup() %>% filter(n >= 12, !is.na(rho)); usual <- tapply(B2$near/B2$n, B2$one, median)
B2 <- B2 %>% mutate(off=2*abs(near/n - usual[as.character(one)]) + (1 - abs(rho)) + abs(log(n/ifelse(one, 45, 28)))/2); BB <- inner_join(B2 %>% filter(one), B2 %>% filter(!one), by="p", suffix=c("1", "2"), relationship="many-to-many") %>% arrange(off1 + off2) %>% slice(1)
short <- function(b) sub("^[^|]*[|][^|]*[|]([^|_]*).*", "\\1", b); cat(sprintf("  the example block: %s; against %s %d of %d shared genes are near, against %s %d of %d\n", BB$p, BB$s1, BB$near1, BB$n1, BB$s2, BB$near2, BB$n2))

# ---------------- the figure
CA <- "#1D9E75"; CP_ <- "#86CDB2"; INK <- "#262624"; SUB <- "#66645F"; NEAR <- "#33322F"; FAR <- "#A9A69D"; PR <- "\u2032"; W <- 9.4; HT <- 8.05
png("DR/fig/paper/how_A_and_A2_are_told_apart.png", width=W*220, height=HT*220, res=220, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK, lend=1); plot(NA, xlim=c(0, W), ylim=c(HT, 0), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i")
tx <- function(x, y, s, col=INK, cex=.85, adj=0, ...) text(x, y, s, col=col, cex=cex, adj=c(adj, .5), ...); box_ <- function(x, y, col) rect(x, y - .06, x + .12, y + .06, col=col, border=NA); sg <- function(x0, y0, x1, y1, col=INK, lwd=1.6, lty=1) segments(x0, y0, x1, y1, col=col, lwd=lwd, lty=lty)
mix <- function(x, y, s, font, col=INK, cex=.85, adj=0) { w <- mapply(function(s, f) strwidth(s, cex=cex, font=f), s, font); x <- x - adj*sum(w); for (i in seq_along(s)) tx(x + c(0, cumsum(w))[i], y, s[i], col, cex, font=font[i]) }  # words in different fonts on one line
head_ <- function(x, y, l, t, s) { tx(x, y, l, cex=1.15, font=2); tx(x + .24, y, t, cex=1.05, font=2); tx(x + .24, y + .23, s, SUB, .84) }
tx(.25, .30, "How the two As of a sundew are told apart", cex=1.35, font=2); if (nzchar(NOTE)) tx(W - .2, .30, NOTE, "#B3261E", .9, 1, font=2); X1 <- .25; X2 <- 4.95; Y1 <- .78; Y2 <- 4.38

# a
head_(X1, Y1, "a", "One gene", "Near: the genes split with the species. Far: they split before"); f <- full[full$locus == EX$locus[1], ]; r <- rooted(EX$locus[1], f$tip, EX$out[1])
ty <- (1.42 + c(0:3, 4.7:7.7)*.265)[f$kind]; n1 <- nrow(f) - 1; xs <- function(v) .46 + 1.51*(v - min(r$x))/(max(r$tip) - min(r$x)); ny <- nx <- numeric(n1); lx <- 2.10
for (k in 1:n1) { c_ <- r$merge[k, ]; cy <- ifelse(c_ < 0, ty[pmax(-c_, 1)], ny[pmax(c_, 1)]); cx <- ifelse(c_ < 0, xs(r$tip[pmax(-c_, 1)]), nx[pmax(c_, 1)]); nx[k] <- xs(r$x[k]); ny[k] <- mean(cy); sg(nx[k], cy, cx, cy); sg(nx[k], cy[1], nx[k], cy[2]) }
sg(.36, ny[n1], nx[n1], ny[n1]); for (h_ in 1:2) { t <- which((f$kind > 4) == (h_ == 2)); tx(nx[n1] - .07, mean(range(ty[t])), c("A", paste0("A", PR))[h_], cex=1, adj=1, font=2) }
for (t in seq_len(nrow(f))) { sg(xs(r$tip[t]) + .03, ty[t], lx - .04, ty[t], "#D9D6CE", 1, 3); box_(lx, ty[t], if (f$kind[t] < 5) CA else CP_); tx(lx + .19, ty[t], own(f$genome[t]), cex=.88, font=3) }
br <- function(x, y0, y1, col, lty) { sg(x - .07, y0, x, y0, col, 1.8); sg(x, y0, x, y1, col, 1.8, lty); sg(x - .07, y1, x, y1, col, 1.8) }; yk <- function(k) ty[f$kind == k]
br(3.32, yk(3), yk(4), NEAR, 1); tx(3.40, (yk(3) + yk(4))/2 - .07, "near", cex=.95, font=2); tx(3.40, (yk(3) + yk(4))/2 + .12, sprintf("%.2f", EX$near[1]), SUB, .84); br(3.98, yk(3) + .04, yk(8), FAR, 2); tx(4.06, (yk(4) + yk(7))/2 - .09, "far", cex=.95, font=2); tx(4.06, (yk(4) + yk(7))/2 + .10, sprintf("%.2f", EX$far[1]), SUB, .84)

# b
head_(X2, Y1, "b", "Two blocks", "Each shared gene is one vote: near (dark) or far (dashed)"); bx <- c(X2 + .24, X2 + 2.86); yb <- c(1.60, 2.55, 3.50); bh <- .13; q1 <- PS[PS$p == BB$p & PS$s == BB$s1, ]; q2 <- PS[PS$p == BB$p & PS$s == BB$s2, ]
allp <- sort(unique(c(q1$mp, q2$mp))); xp <- function(m) bx[1] + .06 + (bx[2] - bx[1] - .12)*(match(m, allp) - .5)/length(allp); xq <- function(m, rho, v) { u <- (rank(m, ties.method="first") - 1)/(length(m) - 1); if (rho < 0) u <- 1 - u; min(v) + (max(v) - min(v))*u }  # evenly spaced over the stretch that their partners take up
for (z in 1:2) { q <- list(q1, q2)[[z]]; y0 <- c(yb[1] + bh, yb[3] - bh)[z]; y1 <- c(yb[2] - bh, yb[2] + bh)[z]; v <- xp(q$mp); u <- xq(q$ms, c(BB$rho1, BB$rho2)[z], v); for (i in order(q$near)) sg(u[i], y0, v[i], y1, if (q$near[i]) NEAR else FAR, if (q$near[i]) 1.3 else 1.1, if (q$near[i]) 1 else 2) }
la <- vapply(c(BB$s1, BB$p, BB$s2), function(b) names(which.max(table(A$lineage[A$block == b]))), ""); for (z in 1:3) { rect(bx[1], yb[z] - bh, bx[2], yb[z] + bh, col=if (la[z] == "A") CA else CP_, border=NA); tx(mean(bx), yb[z], if (la[z] == "A") "A" else paste0("A", PR), if (la[z] == "A") "white" else INK, .95, .5, font=2) }
mix(bx[1], yb[1] - .24, c("scorpioides", paste0(", ", short(BB$s1))), c(3, 1), cex=.84); mix(bx[2] + .12, yb[2], c("paradoxa", paste0(", ", short(BB$p))), c(3, 1), cex=.84); mix(bx[1], yb[3] + .24, c("scorpioides", paste0(", ", short(BB$s2))), c(3, 1), cex=.84)
for (z in 1:2) { y <- mean(yb[z:(z + 1)]); tx(bx[2] + .12, y - .10, sprintf("%d of %d near", c(BB$near1, BB$near2)[z], c(BB$n1, BB$n2)[z]), cex=.92, font=2); tx(bx[2] + .12, y + .10, c("matched", "separated")[z], SUB, .88) }

# c
head_(X1, Y2, "c", "All blocks", ""); mix(X1 + .24, Y2 + .23, c("Every pair of blocks in core ", "Drosera", ", every block in ", "D. regia"), c(1, 3, 1, 3), SUB, .84); ax <- c(X1 + .30, X1 + 3.95); xx <- function(v) ax[1] + (ax[2] - ax[1])*v
axis_ <- function(y, s, f=1) { sg(ax[1], y, ax[2], y, SUB, 1); for (v in 0:4/4) { sg(xx(v), y, xx(v), y + .05, SUB, 1); tx(xx(v), y + .15, sprintf("%d%%", round(100*v)), SUB, .80, .5) }; mix(mean(ax), y + .36, s, f, SUB, .84, .5) }
br_ <- seq(0, 1, .05); hs <- hist(pmin(BP$near[BP$same_label], .9999), br_, plot=FALSE)$counts; hd <- hist(pmin(BP$near[!BP$same_label], .9999), br_, plot=FALSE)$counts; y0 <- 6.08; sc <- .92/max(hs + hd)
for (i in 1:20) { x0 <- xx(br_[i]) + .012; x1 <- xx(br_[i+1]) - .012; if (hd[i]) rect(x0, y0 - sc*hd[i], x1, y0, col="#CFCBC1", border=NA); if (hs[i]) rect(x0, y0 - sc*(hd[i] + hs[i]), x1, y0 - sc*hd[i], col=NEAR, border=NA) }
axis_(y0, "shared genes that are near"); mix(ax[1], 4.94, c("Core ", "Drosera", sprintf(": %s pairs of blocks", fmt(nrow(BP)))), c(2, 4, 2), cex=.90); tx(xx(.30), 5.24, "separated", SUB, .88, .5); tx(xx(.70), 5.24, "matched", INK, .88, .5)
y0 <- 7.52; mix(ax[1], 6.76, c("D. regia", sprintf(": %d blocks", nrow(RB))), c(4, 2), cex=.90); RB <- RB %>% arrange(A); lev <- integer(nrow(RB)); last <- rep(-Inf, 40); for (i in seq_len(nrow(RB))) { x <- xx(RB$A[i]); j <- which(last + .13 <= x)[1]; lev[i] <- j; last[j] <- x }; up <- min(.12, .55/max(lev))
for (i in seq_len(nrow(RB))) points(xx(RB$A[i]), y0 - .10 - up*(lev[i] - 1), pch=if (RB$lineage[i] == "A") 21 else 24, bg=if (RB$lineage[i] == "A") CA else CP_, col="white", cex=1.25, lwd=.5); axis_(y0, c("genes that vote A: closer to A of ", "Dionaea", " than the other copy"), c(1, 3, 1))
for (l in 1:2) { x <- ax[2] - c(.70, .22)[l]; points(x, 6.76, pch=c(24, 21)[l], bg=c(CP_, CA)[l], col="white", cex=1.25, lwd=.5); tx(x + .12, 6.76, c(paste0("A", PR), "A")[l], cex=.90, font=2) }

# d
head_(X2, Y2, "d", "The test: who sits with whom in the gene tree?", "Loci where both species have two As. Labels from other loci"); COL <- c(NEAR, "#A9A69D", "#EFEDE7"); EDGE <- "#BDBAB0"
mini <- function(x, y, cols, who) { h <- .155; yy <- y + h*(0:3); sg(x, mean(yy[2:3]), x + .08, mean(yy[2:3]), lwd=1.3); for (k in c(1, 3)) { ym <- mean(yy[k:(k+1)]); sg(x + .08, mean(yy[2:3]), x + .08, ym, lwd=1.3); sg(x + .08, ym, x + .19, ym, lwd=1.3); sg(x + .19, yy[k], x + .19, yy[k+1], lwd=1.3); sg(x + .19, yy[k:(k+1)], x + .30, yy[k:(k+1)], lwd=1.3) }
  for (k in 1:4) { box_(x + .34, yy[k], cols[k]); if (who[k] == 1) tx(x + .51, yy[k], "D. regia", SUB, .78, font=3) else mix(x + .51, yy[k], c("core ", "Drosera"), c(1, 3), SUB, .78) } }
mx <- X2 + .24 + c(0, 1.40, 2.80); mini(mx[1], 4.96, c(CA, CA, CP_, CP_), c(1, 2, 1, 2)); mini(mx[2], 4.96, c(CA, CP_, CP_, CA), c(1, 2, 1, 2)); mini(mx[3], 4.96, c(CA, CP_, CA, CP_), c(1, 1, 2, 2))
SAY <- list(c("A with A", paste0("A and A", PR, " split"), "before the species"), c("crosswise", "the same tree, but", "labels swapped"), c("own two", paste0("A and A", PR, " split"), "after the species"))
for (j in 1:3) { rect(mx[j], 5.61, mx[j] + .14, 5.75, col=COL[j], border=if (j == 3) EDGE else NA); for (k in 1:3) tx(mx[j] + .20, c(5.68, 5.87, 6.03)[k], SAY[[j]][k], if (k == 1) INK else SUB, if (k == 1) .90 else .80, font=if (k == 1) 2 else 1) }
yy <- c(6.60, 6.88, 7.44, 7.72); lb <- c("our labels", "random labels", "our labels", "random labels"); bx <- c(X2 + 1.26, W - .25); TB <- TT[c(3, 4, 1, 2), ]
mix(X2 + .24, 6.36, c("D. regia", " and a core ", "Drosera", sprintf(", %s loci", fmt(TN[3]))), c(4, 2, 4, 2), cex=.90); mix(X2 + .24, 7.20, c("Control: two core ", "Drosera", sprintf(", %s loci", fmt(TN[1]))), c(2, 4, 2), cex=.90)
for (q in 1:4) { s <- c(0, cumsum(TB[q, ])); tx(X2 + .24, yy[q], lb[q], if (q %% 2) INK else SUB, .84); for (j in 1:3) { a <- bx[1] + (bx[2] - bx[1])*s[j]; b <- bx[1] + (bx[2] - bx[1])*s[j+1]; rect(a, yy[q] - .12, b, yy[q] + .12, col=COL[j], border="white", lwd=1.2); if (b - a > .26) tx((a + b)/2, yy[q], sprintf("%.0f%%", 100*TB[q, j]), if (j == 1) "white" else INK, .84, .5, font=if (q %% 2) 2 else 1) } }
invisible(dev.off()); cat("\n  wrote DR/fig/paper/how_A_and_A2_are_told_apart.png, DR/out/DR58_pairing.csv\n")
