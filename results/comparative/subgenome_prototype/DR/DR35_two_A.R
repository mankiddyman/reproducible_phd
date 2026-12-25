#!/usr/bin/env Rscript
# ============================================================================
# DR35 -- the two A copies of Drosera: A and A'
#
# Every Drosera is AAB: two A copies and one B copy. Delta cannot tell the two
# A copies apart, both are "A" to Dionaea. The other species can.
#
# 1 NEAR OR FAR   two A copies of two core species at one locus are either near
#                 (the same copy, parted when the species parted) or far (A in
#                 one species, A' in the other). Distances from the gene trees
#                 (DR34), divided by how fast the locus evolves. The border is
#                 the valley between the two hills, for each pair of species. It
#                 is placed once from the distances alone and then again from the
#                 blocks as sorted, until nothing moves
# 2 VOTE          every locus that two blocks share is one vote: same lineage or
#                 not. The blocks of an ancestral chromosome get A or A' so that
#                 most votes fit
# 3 CUT           a block can turn from A into A' half-way. The same search as
#                 for A and B, on the votes along the block (find_cuts)
# 4 LABEL         at least 10 voting genes, 70% of them for the same lineage
#
# CHECK  half of the loci decide, the other half votes on the result. If there
#        were no two lineages, half of those votes would fit
# SHARED? the same check for regia's A copies, for Dionaea's A copy (are they
#        on the side of A or of A' ?), and for Dionaea's A copy between regia's
#        two. Rate-free: the copies are compared through an outgroup
#
# NAMES  regia: A is the copy on Dionaea's side. Core species: A is the lineage
#        on the side of regia's A and of Dionaea's A. If a test finds nobody on
#        a side, A is the copy that kept more genes, a free choice on every
#        ancestral chromosome
#
# IN   DR/out/DR34_distances.csv, DR/out/DR02_blocks.csv, DR/locus_meta.tsv,
#      fractionation_by_chrpair.csv, ../genespace/results/combBed.txt
# OUT  DR/out/DR35_copies.csv   every copy at every locus and its unit
#      DR/out/DR35_pieces.csv   the A blocks with their lineage
#      DR/out/DR35_shared.csv   who shares which lineage
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
options(width=170, dplyr.summarise.inform=FALSE); setwd(Sys.getenv("SUBG_BASE", getwd())); source("DR/phasing_functions.R")
hr <- function(t) cat(sprintf("\n%s\n%s\n%s\n", strrep("=",70), t, strrep("=",70))); pr <- function(d) print(as.data.frame(d), row.names=FALSE)
short <- function(g) sub("^[A-Za-z]+_", "", g)
CORE <- c("Drosera_capensis","Drosera_binata","Drosera_paradoxa","Drosera_scorpioides"); REGIA <- "Drosera_regia"; DIO <- "Dionaea_muscipula"; NEP <- "Nepenthes_gracilis"
MINFIT <- .70

hr("1. COPIES AND DISTANCES")
LOC <- read_tsv("DR/locus_meta.tsv", show_col_types=FALSE) %>% distinct(locus, tip, .keep_all=TRUE) %>% select(locus, tip, genome, gene, chr)
BLK <- read_csv("DR/out/DR02_blocks.csv", show_col_types=FALSE); P <- read_csv("fractionation_by_chrpair.csv", show_col_types=FALSE)
SIDE <- c(setNames(ifelse(P$retained_more == P$chrA, "A", "B"), P$chrA), setNames(ifelse(P$retained_more == P$chrA, "B", "A"), P$chrB))
# where a copy sits decides its label; a tandem array counts once at a locus
CP <- one_per_array(LOC %>% inner_join(all_genes() %>% select(-chr), by=c("genome","gene")))
b <- block_of(BLK, CP$genome, CP$chr, CP$mb); CP$region <- BLK$region[b]; CP$label <- BLK$label[b]
CP$label[CP$genome == DIO] <- unname(SIDE[CP$chr[CP$genome == DIO]]); CP$label[CP$genome == NEP] <- "N"; CP <- CP %>% filter(!is.na(label))
own <- CP %>% filter(genome == NEP) %>% distinct(locus, .keep_all=TRUE) %>% select(locus, home=chr) # the ancestral chromosome of a locus: Nepenthes', else that of most copies
own <- bind_rows(own, CP %>% filter(genome %in% DROS, !locus %in% own$locus) %>% count(locus, region) %>% arrange(locus, desc(n), region) %>% distinct(locus, .keep_all=TRUE) %>% select(locus, home=region))
# a copy that sits in a block of another ancestral chromosome has moved there by itself: the block's label says nothing about it
CP <- CP %>% left_join(own, by="locus") %>% mutate(ok=!genome %in% DROS | region == home, unit=ifelse(!ok, NA, ifelse(genome == NEP, "Nepenthes", paste0(ifelse(genome == DIO, "Dionaea", short(genome)), "_", label))))
D <- read_csv("DR/out/DR34_distances.csv", show_col_types=FALSE); K <- CP %>% filter(ok) %>% transmute(locus, tip, unit, genome, chr, mb, home)
E <- bind_rows(D, D %>% rename(a=b, b=a)) %>% inner_join(K %>% rename(ua=unit, ga=genome, ca=chr, ma=mb), by=c("locus", a="tip")) %>% inner_join(K %>% transmute(locus, tip, ub=unit, gb=genome, cb=chr, mbb=mb), by=c("locus", b="tip"))
isA <- function(u, g) g %in% CORE & grepl("_A$", u)
# how fast is a locus? core A copies against everything outside the core, each kind over its own median
SP <- E %>% filter(isA(ua, ga), !gb %in% CORE) %>% group_by(ub) %>% mutate(x=d/median(d)) %>% group_by(locus) %>% summarise(speed=median(x))
# Dionaea's A and B copy nearly the same gene: one has overwritten the other. There they say nothing about A and B, so both are left out (as in DR02a)
same <- E %>% filter(ua == "Dionaea_A", ub == "Dionaea_B") %>% inner_join(SP, by="locus") %>% filter(speed > 0) %>% mutate(x=d/speed) %>% filter(x < .32*median(x)) %>% pull(locus)
gone <- function(l, g) l %in% same & g == DIO; other <- sum(!CP$ok); CP$ok[gone(CP$locus, CP$genome)] <- FALSE; K <- K[!gone(K$locus, K$genome), ]; E <- E[!gone(E$locus, E$ga) & !gone(E$locus, E$gb), ]
Z <- E %>% filter(isA(ua, ga), isA(ub, gb), a < b, !(ga == gb & ca == cb & abs(ma - mbb) < .5)) %>% inner_join(SP, by="locus") %>% filter(speed > 0) %>% mutate(r=d/speed)
cat(sprintf("  copies with a label: %s at %s loci | pairs of core A copies at one locus: %s\n  left out: %d copies in a block of another ancestral chromosome; Dionaea's two copies at %d loci where they are nearly the same gene\n", format(sum(CP$ok), big.mark=","), format(n_distinct(CP$locus), big.mark=","), format(nrow(Z), big.mark=","), other, length(unique(same))))

# Where is the far hill? The two copies of ONE species show it: they are A and A' (capensis' recent twins aside, they are near). Between two species it lies in
# the middle of theirs. The near hill is fitted. The border: as likely one as the other. This is the start, for a share of near pairs between 40 and 65%
Z <- Z %>% mutate(s1=pmin(short(ga), short(gb)), s2=pmax(short(ga), short(gb)), pair=paste(s1, s2, sep="-"), y=log(pmax(r, 1e-3)))
IN <- Z %>% filter(s1 == s2) %>% group_by(s1) %>% filter(y > quantile(y, .9) - log(2)) %>% summarise(m=median(y), s=mad(y), n=n()) %>% ungroup()
if (nrow(IN) < 4 || min(IN$n) < 20 || n_distinct(Z$pair) < 10) { print(as.data.frame(Z %>% count(pair)), row.names=FALSE); cat("  *** too few loci where the core species kept two A copies ***\n"); quit(status=1) }
hills <- function(y, far, sdf) { m <- quantile(y, .25, names=FALSE); s <- sdf; w <- .5
  for (i in 1:300) { f1 <- w*dnorm(y, m, s); f2 <- (1-w)*dnorm(y, far, sdf); p <- f1/(f1+f2+1e-300); w <- min(max(mean(p), .40), .65); m <- min(sum(p*y)/sum(p), far - .05); s <- min(max(sqrt(sum(p*(y-m)^2)/sum(p)), .08), 1.5*sdf) }
  valley(m, s, far, sdf, w) }
valley <- function(m, s, far, sdf, w) { g <- seq(m, far, length.out=400); k <- g[which.min(abs(w*dnorm(g, m, s) - (1-w)*dnorm(g, far, sdf)))]; c(near=exp(m), far=exp(far), border=exp(k), apart=(far-m)/sqrt((s^2+sdf^2)/2), pnear=w) }
H <- Z %>% filter(s1 != s2) %>% group_by(pair, s1, s2) %>% group_modify(function(x, k) { i <- match(c(k$s1, k$s2), IN$s1); as.data.frame(as.list(c(n=nrow(x), hills(x$y, log(mean(exp(IN$m[i]))), mean(IN$s[i]))))) }) %>% ungroup()
is_near <- function(Z, H) { inside <- setNames(vapply(short(CORE), function(s) min(H$border[H$s1 == s | H$s2 == s]), 0), short(CORE))  # two copies of one species: capensis' twins are near
  Z$r < ifelse(Z$s1 == Z$s2, inside[Z$s1], H$border[match(Z$pair, H$pair)]) }
Z$near <- is_near(Z, H); H0 <- H

hr("2. VOTES, CUTS, LINEAGES")
# +1 or -1 for every piece, so that most votes fit (W: votes for "same" minus votes for "different"; pull: votes from outside)
two_sides <- function(W, pull=NULL, tries=60) { n <- nrow(W); if (n == 0) return(numeric(0)); if (!is.null(pull)) { W <- rbind(cbind(W, pull), c(pull, 0)); n <- n + 1 }; diag(W) <- 0; best <- NULL; top <- -Inf
  for (t in 0:tries) { s <- if (t == 0) ifelse(eigen(W, symmetric=TRUE)$vectors[,1] >= 0, 1, -1) else sample(c(-1,1), n, TRUE)
    repeat { g <- s*drop(W %*% s); i <- which.min(g); if (g[i] >= 0) break; s[i] <- -s[i] }
    v <- sum(W*outer(s, s)); if (v > top + 1e-9) { top <- v; best <- s } }
  if (!is.null(pull)) best <- (best*best[n])[-n]; best }
votes <- function(Z, ids) { i <- match(Z$pa, ids); j <- match(Z$pb, ids); W <- matrix(0, length(ids), length(ids)); x <- aggregate(v ~ i + j, data.frame(v=ifelse(Z$near, 1, -1), i=pmin(i, j), j=pmax(i, j)), sum); W[cbind(x$i, x$j)] <- x$v; W + t(W) }
sides <- function(Z) { s <- numeric(0); for (h in unique(Z$home)) { z <- Z[Z$home == h, ]; ids <- sort(unique(c(z$pa, z$pb))); s <- c(s, setNames(two_sides(votes(z, ids)), ids)) }; s }
KA <- K %>% filter(isA(unit, genome)) %>% mutate(piece=paste(genome, home, chr, block_of(BLK, genome, chr, mb), sep="|"), block=piece) %>% arrange(genome, chr, mb)
set.seed(35)
for (round in 1:8) {
  pc <- setNames(KA$piece, paste(KA$locus, KA$tip)); Z$pa <- unname(pc[paste(Z$locus, Z$a)]); Z$pb <- unname(pc[paste(Z$locus, Z$b)]); Q <- Z %>% filter(pa != pb)
  S <- sides(Q)
  # the borders again, now that the blocks are sorted: near = both blocks in one lineage
  H <- Q %>% filter(s1 != s2) %>% mutate(one=S[pa]*S[pb] > 0) %>% group_by(pair, s1, s2) %>% group_modify(function(x, k) as.data.frame(as.list(c(n=nrow(x), valley(median(x$y[x$one]), mad(x$y[x$one]), median(x$y[!x$one]), mad(x$y[!x$one]), mean(x$one)))))) %>% ungroup()
  old <- Z$near; Z$near <- is_near(Z, H); moved <- mean(old != Z$near); Q <- Z %>% filter(pa != pb); S <- sides(Q)
  G <- bind_rows(Q %>% transmute(locus, tip=a, v=ifelse(near, 1, -1)*S[pb]), Q %>% transmute(locus, tip=b, v=ifelse(near, 1, -1)*S[pa])) %>% group_by(locus, tip) %>% summarise(v=sign(sum(v))) %>% ungroup()
  KA$v <- G$v[match(paste(KA$locus, KA$tip), paste(G$locus, G$tip))]; new <- 0; if (round == 8) break
  for (i in split(seq_len(nrow(KA)), KA$piece)) { i <- i[!is.na(KA$v[i]) & KA$v[i] != 0]; if (length(i) < 2*MINSEG) next; set.seed(seed_of(KA$piece[i[1]])); k <- find_cuts(KA$v[i]); if (!length(k)) next
    all <- which(KA$piece == KA$piece[i[1]]); at <- (KA$mb[i[k]] + KA$mb[i[k + 1L]])/2; KA$piece[all] <- paste(KA$piece[all], findInterval(KA$mb[all], at), sep="|"); new <- new + length(k) }
  if (!new && moved < .001) break }
KA$s <- unname(S[KA$piece])
cat("  near and far, in units of an average locus:\n\n"); pr(H %>% transmute(species=pair, pairs=n, near=round(near,2), border=round(border,2), `border at the start`=round(H0$border[match(pair, H0$pair)],2), far=round(far,2), `near ones %`=round(100*pnear), `hills apart (SD)`=round(apart,1))); cat("\n")
# pieces that share no loci with the others of their ancestral chromosome are a group of their own: which side is which is free in every group
e <- Q %>% mutate(x=pmin(pa, pb), y=pmax(pa, pb)) %>% count(x, y) %>% filter(n >= 3); ids <- sort(unique(KA$piece)); GR <- setNames(seq_along(ids), ids)
repeat { m <- pmin(GR[e$x], GR[e$y]); if (all(GR[e$x] == m & GR[e$y] == m)) break; for (i in seq_along(m)) GR[c(e$x[i], e$y[i])] <- min(GR[c(e$x[i], e$y[i])]) }; KA$group <- paste0("g", GR[KA$piece])
PC <- KA %>% group_by(genome, home, chr, piece) %>% summarise(genes=n(), voting=sum(!is.na(v) & v != 0), fit=mean((v == s)[!is.na(v) & v != 0]), s=s[1], group=group[1], from=min(mb), to=max(mb)) %>% ungroup() %>% mutate(sure=voting >= MINSEG & !is.na(fit) & fit >= MINFIT)
turns <- KA %>% filter(piece %in% PC$piece[PC$sure]) %>% group_by(block) %>% summarise(two=n_distinct(s) > 1)
cat(sprintf("  A blocks in the core species: %d; %d of them turn from A into A' somewhere\n", n_distinct(KA$block), sum(turns$two)))
cat(sprintf("  with a lineage: %d pieces with %.1f%% of the A copies; votes that fit: %.1f%%\n", sum(PC$sure), 100*sum(PC$genes[PC$sure])/sum(PC$genes), 100*weighted.mean(PC$fit[PC$sure], PC$voting[PC$sure])))

# the check: every second locus decides, the others vote on it
loci <- sort(unique(Z$locus)); first <- loci[c(TRUE, FALSE)]; Q <- Z %>% filter(pa != pb); S1 <- sides(Q %>% filter(locus %in% first)); T_ <- Q %>% filter(!locus %in% first, s1 != s2) %>% mutate(e=S1[pa]*S1[pb]) %>% filter(!is.na(e)) %>% mutate(right=near == (e > 0))
bt <- function(k, n) { q <- binom.test(k, n); sprintf("%.0f to %.0f", 100*q$conf.int[1], 100*q$conf.int[2]) }
CK <- T_ %>% group_by(pair) %>% summarise(votes=n(), right=sum(right)) %>% ungroup()
cat("\n  the check: half of the loci decide, the other half votes. Votes that fit (50% if there were no two lineages):\n\n"); pr(CK %>% mutate(`fit %`=round(100*right/votes, 1), `95% range`=mapply(bt, right, votes)) %>% select(-right))

hr("3. WHO SHARES A AND A'?")
sure <- PC$piece[PC$sure]; LN <- KA %>% filter(piece %in% sure) %>% transmute(locus, tip, s, group)
OUTG <- E %>% filter(gb == NEP | grepl("_B$", ub)); mout <- OUTG %>% group_by(locus, a) %>% summarise(o=mean(d)) %>% ungroup()     # mean distance to the outgroups: Nepenthes and all B copies
TIE <- 5e-4                        # where the two copies are sisters, both distances are the same up to rounding. Such a locus takes no side and does not vote
# is a copy z nearer to core lineage +1 or -1? d(z, x) - d(outgroups, x), so that a fast x does not count as far
side_of <- function(Zt) E %>% inner_join(Zt, by=c("locus", a="tip")) %>% inner_join(LN, by=c("locus", b="tip")) %>% inner_join(mout, by=c("locus", b="a")) %>% group_by(locus, a, piece, group, s) %>% summarise(q=mean(d - o)) %>% ungroup() %>% pivot_wider(names_from=s, values_from=q) %>% filter(!is.na(`1`), !is.na(`-1`), abs(`1` - `-1`) > TIE) %>% mutate(v=ifelse(`1` < `-1`, 1, -1), at=piece, piece=paste(piece, group)) %>% select(locus, tip=a, piece, at, group, v)
KR <- K %>% filter(genome == REGIA, unit == "regia_A") %>% mutate(piece=paste(home, chr, block_of(BLK, genome, chr, mb), sep="|")) %>% arrange(chr, mb)
KD <- K %>% filter(unit == "Dionaea_A") %>% mutate(piece=paste(home, chr, sep="|"))
VR <- side_of(KR %>% select(locus, tip, piece)); VD <- side_of(KD %>% select(locus, tip, piece))
# regia's two A copies at a locus: which one is nearer to Dionaea's A?
RD <- E %>% filter(ua == "regia_A", ub == "Dionaea_A") %>% inner_join(mout, by=c("locus", a="a")) %>% transmute(locus, tip=a, q=d - o) %>% inner_join(KR %>% select(locus, tip, piece), by=c("locus","tip")) %>% group_by(locus) %>% filter(n_distinct(piece) >= 2, max(q) - min(q) > TIE) %>% mutate(v=ifelse(q < min(q) + TIE, 1, ifelse(q > max(q) - TIE, -1, 0))) %>% ungroup() %>% filter(v != 0) %>% select(locus, tip, piece, v)
# the votes of one locus are not independent (they share copies), so a locus counts once: do most of its votes fit?
count_loci <- function(x, what) { x <- x %>% group_by(locus) %>% summarise(f=sum(fit)) %>% filter(f != 0); k <- sum(x$f > 0); n <- nrow(x)
  if (n < 20) data.frame(question=what, loci=n, fit=NA, range="", p=NA) else data.frame(question=what, loci=n, fit=round(100*k/n, 1), range=bt(k, n), p=signif(binom.test(k, n, alternative="greater")$p.value, 2)) }
held <- function(V, what) { V <- V %>% mutate(one=locus %in% sort(unique(V$locus))[c(TRUE, FALSE)]); m <- V %>% filter(one) %>% group_by(piece) %>% summarise(m=sign(sum(v)), n=n()) %>% filter(m != 0, n >= 5)
  count_loci(V %>% filter(!one) %>% inner_join(m, by="piece") %>% transmute(locus, fit=v*m), what) }
SH <- bind_rows(count_loci(T_ %>% transmute(locus, fit=ifelse(right, 1, -1)), "core species: the same two lineages?"),
                held(VR, "regia's A copies: on the side of core A or A'?"), held(VD, "Dionaea's A: on the side of core A or A'?"), held(RD, "Dionaea's A: nearer to one of regia's two?"))
cat("  half of the loci decide on which side each piece is, the other half votes. 50% = on no side, not shared\n\n"); pr(SH %>% rename(`fit %`=fit, `95% range`=range)); write_csv(SH, "DR/out/DR35_shared.csv")
# the order in time, species by species: A, A' and Dionaea's A. Which two are next to each other in the gene tree, seen from the outgroups (four-point rule)?
TW <- bind_rows(KA %>% inner_join(LN, by=c("locus","tip","s","group")) %>% transmute(locus, genome, tip, side=s), KR %>% group_by(locus) %>% filter(n() == 2, n_distinct(piece) == 2) %>% mutate(side=c(1, -1)) %>% ungroup() %>% transmute(locus, genome, tip, side)) %>% distinct(locus, genome, side, .keep_all=TRUE) %>% pivot_wider(names_from=side, values_from=tip) %>% filter(!is.na(`1`), !is.na(`-1`)) %>% rename(x=`1`, y=`-1`)
DA <- KD %>% distinct(locus, .keep_all=TRUE) %>% transmute(locus, z=tip); far <- function(l, a, b) E$d[match(paste(l, a, b), paste(E$locus, E$a, E$b))]; og <- function(l, a) mout$o[match(paste(l, a), paste(mout$locus, mout$a))]
TW <- TW %>% inner_join(DA, by="locus") %>% mutate(s1=far(locus, x, y) + og(locus, z), s2=far(locus, x, z) + og(locus, y), s3=far(locus, y, z) + og(locus, x)) %>% filter(!is.na(s1 + s2 + s3)) %>% mutate(lo=pmin(s1, s2, s3), n=(s1 < lo + TIE) + (s2 < lo + TIE) + (s3 < lo + TIE)) %>% filter(n == 1)
TW <- TW %>% transmute(locus, species=short(genome), v=ifelse(s1 == lo, 1, -1)); TW <- bind_rows(TW, TW %>% filter(species != "regia") %>% group_by(locus) %>% summarise(v=sign(sum(v))) %>% filter(v != 0) %>% mutate(species="the four core species together"))
W3 <- TW %>% mutate(species=factor(species, unique(species)[order(unique(species) == "the four core species together", unique(species))])) %>% group_by(species) %>% summarise(loci=n(), k=sum(v > 0)) %>% mutate(`A next to A' %`=round(100*k/loci), `95% range`=mapply(bt, k, loci), `so A and A' parted`=mapply(function(k, n) { q <- 100*binom.test(k, n, 1/3)$conf.int; if (q[1] > 100/3) "after Dionaea's A left" else if (q[2] < 100/3) "before Dionaea's A left" else "open" }, k, loci)) %>% select(-k)
cat("\n  before or after Dionaea? At loci with A, A' and Dionaea's A: are A and A' next to each other? One in three (33%) if the three parted at once\n\n"); pr(W3)
yes <- function(i) !is.na(SH$p[i]) & SH$p[i] < .001 & SH$fit[i] >= 55

hr("4. NAMES")
kept <- KA %>% filter(piece %in% sure) %>% distinct(home, group, genome, locus, s) %>% group_by(home, group) %>% summarise(up=sum(s > 0), down=sum(s < 0)) %>% ungroup(); flip <- setNames(ifelse(kept$up >= kept$down, 1, -1), kept$group)
# regia: two pieces that share loci are different copies; votes from outside, if there are any, say which is A
name_regia <- function(V) { rg <- NULL; for (h in unique(KR$home)) { k <- KR[KR$home == h, ]; ids <- sort(unique(k$piece)); W <- matrix(0, length(ids), length(ids)); x <- k %>% select(locus, piece) %>% inner_join(k %>% select(locus, q=piece), by="locus", relationship="many-to-many") %>% filter(piece < q) %>% count(piece, q)
  if (nrow(x)) { i <- match(x$piece, ids); j <- match(x$q, ids); W[cbind(i, j)] <- -x$n; W[cbind(j, i)] <- -x$n }
  pull <- if (is.null(V)) NULL else { y <- V %>% group_by(at) %>% summarise(v=sum(v)); v <- y$v[match(ids, y$at)]; ifelse(is.na(v), 0, v) }
  s <- two_sides(W, pull); if (is.null(pull)) { n1 <- sum(k$piece %in% ids[s > 0]); if (n1 < nrow(k)/2) s <- -s }; rg <- c(rg, setNames(ifelse(s > 0, "A", "Ap"), ids)) }; rg }
turn <- function(V) { m <- V %>% group_by(group) %>% summarise(m=sign(sum(v))) %>% filter(m != 0); flip[m$group] <<- m$m }
if (yes(4)) { rg <- name_regia(RD %>% select(at=piece, v)); cat("  regia: A is the copy on Dionaea's side\n")
  NV <- bind_rows(if (yes(2)) VR %>% transmute(group, locus, v=v*ifelse(rg[at] == "A", 1, -1)), if (yes(3)) VD %>% select(group, locus, v)); if (nrow(NV)) turn(NV)
} else { NV <- if (yes(3)) VD %>% select(group, locus, v) else tibble(); if (nrow(NV)) turn(NV); rg <- name_regia(if (yes(2)) VR %>% transmute(at, v=v*flip[group]) else NULL)
  cat(if (yes(2)) "  regia: A is the copy on the side of core A\n" else "  regia: A is the copy that kept more genes. A free choice on every ancestral chromosome\n") }
cat(if (nrow(NV)) paste0("  core species: A is the lineage on the side of ", paste(c(if (yes(4) && yes(2)) "regia's A", if (yes(3)) "Dionaea's A"), collapse=" and "), "\n") else "  core species: A is the lineage that kept more genes. A free choice on every ancestral chromosome\n")
# did the lineage called A also keep more genes? If the name comes from regia or Dionaea, this is a result and not a choice
KP <- kept %>% mutate(A=ifelse(flip[group] > 0, up, down), Ap=ifelse(flip[group] > 0, down, up)); if (nrow(NV)) KP <- KP %>% left_join(NV %>% group_by(group) %>% summarise(loci=n_distinct(locus), agree=100*mean(v == flip[group])), by="group")
cat("\n  copies that the four core species kept, by ancestral chromosome", if (nrow(NV)) " (loci, agree: the votes behind the name)", ":\n\n", sep=""); pr(KP %>% transmute(chromosome=home, A, `A'`=Ap, `A kept more`=ifelse(A > Ap, "yes", "NO"), loci=if (nrow(NV)) loci else NULL, `agree %`=if (nrow(NV)) round(agree) else NULL))
KA$lineage <- ifelse(KA$piece %in% sure, ifelse(KA$s*flip[KA$group] > 0, "A", "Ap"), NA)
if ((ng <- n_distinct(PC$group[PC$sure])) > n_distinct(PC$home)) cat(sprintf("  (the pieces of the %d ancestral chromosomes form %d groups that share no loci)\n", n_distinct(PC$home), ng))
KR$lineage <- unname(rg[KR$piece])
L <- bind_rows(KA %>% select(locus, tip, lineage), KR %>% select(locus, tip, lineage)); CP$lineage <- L$lineage[match(paste(CP$locus, CP$tip), paste(L$locus, L$tip))]
CP$sub <- ifelse(CP$genome %in% DROS & CP$label == "A", ifelse(is.na(CP$lineage), NA, paste0(short(CP$genome), "_", CP$lineage)), CP$unit)
CP$sub[!CP$ok] <- NA; CP$unit[!CP$ok] <- NA; write_csv(CP %>% select(locus, tip, genome, gene, chr, mb, home, region, label, lineage, unit, sub), "DR/out/DR35_copies.csv")
write_csv(PC %>% mutate(lineage=ifelse(sure, ifelse(s*flip[group] > 0, "A", "Ap"), NA)) %>% select(genome, ancestral=home, chr, from, to, genes, voting, fit, lineage), "DR/out/DR35_pieces.csv")
nl <- CP %>% filter(genome %in% DROS) %>% distinct(locus) %>% nrow(); u <- CP %>% filter(genome %in% DROS, !is.na(sub)) %>% distinct(genome, locus, sub) %>% mutate(copy=sub(".*_", "", sub)) %>% count(genome, copy) %>% mutate(n=round(100*n/nl)) %>% pivot_wider(names_from=copy, values_from=n)
no <- CP %>% filter(genome %in% DROS, label == "A", ok) %>% group_by(genome) %>% summarise(`A copies without a lineage %`=round(100*mean(is.na(lineage)), 1)); cat("\n  copies kept per 100 loci (Ap = A'):\n\n"); pr(u %>% left_join(no, by="genome") %>% mutate(genome=short(genome)))
cat("\n  wrote DR/out/DR35_copies.csv, DR35_pieces.csv, DR35_shared.csv\n")
