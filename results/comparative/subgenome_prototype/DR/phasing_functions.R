# ============================================================================
# phasing_functions.R -- the method itself: from Delta along a chromosome to a
# label for every gene. Read by DR02_label.R and by every script that re-makes
# labels with one choice changed, so that there is one definition of each step.
#
# A gene table has one row per measured gene: genome, region (the ancestral
# chromosome), chr, mid (position, bp) and delta.
# ============================================================================
suppressPackageStartupMessages(library(dplyr))
DROS <- c("Drosera_regia","Drosera_binata","Drosera_paradoxa","Drosera_scorpioides","Drosera_capensis")
MINSEG <- 10L       # genes on either side of a cut, and in a segment that gets a label
NPERM <- 999L       # shuffled orders a cut has to beat
BAND <- 0.05        # a segment median inside +-BAND is not called
MINRUN <- 3L        # fewer neighbouring genes than this do not interrupt a stretch

# WHERE DOES A TURN INTO B? Genes are counted, not averaged: each is +1 (above zero, the B side) or -1 (below, the A side). One gene in
# four lies on the wrong side, some of them far out, and a mean gives in to those few
# the score of a cut after gene k (k = side ... n-side): the difference between the two sides, weighted by their sizes
cut_scores <- function(v, side=MINSEG) {
  n <- length(v); k <- side:(n-side); cs <- cumsum(v)
  abs(cs[k]/k - (cs[n]-cs[k])/(n-k)) * sqrt(k*(n-k)/n) }
# all cuts of one stretch: keep the best if it beats 95% of the best cuts in shuffled orders, then look at each piece again
# by=identity compares the means of Delta, as before 24 December 2026
find_cuts <- function(v, side=MINSEG, nperm=NPERM, off=0L, depth=0L, by=sign) {
  n <- length(v); if (depth > 3 || n < 2*side) return(integer(0))
  v <- by(v); s <- cut_scores(v, side); b <- which.max(s) + side - 1L
  shuffled <- vapply(seq_len(nperm), function(i) max(cut_scores(sample(v), side)), 0)
  if (mean(shuffled >= max(s) - 1e-9) > 0.05) return(integer(0))
  c(find_cuts(v[1:b], side, nperm, off, depth+1L, by), off + b, find_cuts(v[(b+1):n], side, nperm, off + b, depth+1L, by)) }
# one seed per stretch, so that no species can change another's cuts
seed_of <- function(key) { u <- utf8ToInt(key); sum(u*seq_along(u)) }

# A STRETCH: neighbouring measured genes that belong to one ancestral chromosome. Two stretches of the same ancestral chromosome on
# one chromosome can come from different subgenomes, so each is read on its own. Runs of one or two genes do not interrupt a stretch.
# They belong to no stretch themselves (own number), unless they lie inside one of their own kind. So a stretch is always in one piece:
# where two stretches meet and single genes alternate (2 2 9 2 9 9), those belong to neither
find_stretches <- function(G, least=MINRUN) {
  G <- G %>% arrange(genome, chr, mid); key <- paste(G$genome, G$chr, G$region, sep="|"); runs <- function(k) cumsum(k != c("", head(k, -1)))
  r <- runs(key); big <- which(tabulate(r)[r] >= least); few <- setdiff(seq_along(r), big); s <- integer(nrow(G)); s[big] <- runs(key[big])
  p <- findInterval(few, big); ok <- p > 0 & p < length(big); few <- few[ok]; left <- big[p[ok]]; right <- big[p[ok] + 1L]                  # the stretches on either side
  ok <- s[left] == s[right] & key[left] == key[few]; s[few[ok]] <- s[left[ok]]
  s[s == 0L] <- max(s, 0L) + r[s == 0L]; G$stretch <- ave(s, key, FUN=function(x) match(x, unique(x))); G }
find_segments <- function(G, side=MINSEG, nperm=NPERM, salt=0, by=sign) {           # salt: other shuffles, to see how much hangs on them
  G <- find_stretches(G); st <- paste(G$genome, G$region, G$chr, G$stretch, sep="|"); seg <- integer(nrow(G))
  for (i in split(seq_len(nrow(G)), factor(st, unique(st)))) { set.seed(seed_of(st[i[1]]) + salt); seg[i] <- cumsum(seq_along(i) %in% (find_cuts(G$delta[i], side, nperm, by=by) + 1L)) }
  G$segment <- paste(st, seg, sep="|"); G }

label_segments <- function(G, side=MINSEG, band=BAND)
  G %>% group_by(genome, region, chr, segment) %>%
    summarise(n=n(), med_delta=median(delta), mad_delta=mad(delta), mb_lo=min(mid)/1e6, mb_hi=max(mid)/1e6, .groups="drop") %>%
    mutate(se=mad_delta/sqrt(n), label=ifelse(n < side, "unresolved", ifelse(med_delta < -band, "A", ifelse(med_delta > band, "B", "ambiguous"))),
           conf=round(abs(med_delta)/pmax(se, 1e-6), 2))

# blocks: segments side by side with the same ancestral chromosome and label. Blocks meet half-way, also with a neighbour that has no
# label; that one keeps its place, so that its genes do not take a label from next door. all=TRUE lists those too, as "none"
make_blocks <- function(G, SS, least=MINRUN, all=FALSE)
  G %>% mutate(mb=mid/1e6, label=SS$label[match(segment, SS$segment)], label=ifelse(label %in% c("A","B"), label, "none")) %>%
    group_by(genome, region, chr, stretch) %>% filter(n() >= least) %>% ungroup() %>% arrange(genome, chr, mb) %>% group_by(genome, chr) %>%
    mutate(run=cumsum(region != lag(region, default="") | label != lag(label, default=""))) %>%
    group_by(genome, chr, run) %>% summarise(region=region[1], label=label[1], nvote=n(), med_delta=median(delta), first_mb=min(mb), last_mb=max(mb), .groups="drop") %>%
    arrange(genome, chr, first_mb) %>% group_by(genome, chr) %>%
    mutate(lo=c(0, (head(last_mb, -1) + tail(first_mb, -1))/2)[seq_len(n())], hi=c(tail(lo, -1), Inf)) %>% ungroup() %>% select(-run) %>% filter(all | label != "none")

# the block each position lies in (row of BLK), NA between blocks
block_of <- function(BLK, genome, chr, mb) { out <- rep(NA_integer_, length(mb)); bk <- paste(BLK$genome, BLK$chr); w <- split(seq_along(mb), paste(genome, chr))
  for (k in intersect(names(w), bk)) { j <- which(bk == k); j <- j[order(BLK$lo[j])]; i <- findInterval(mb[w[[k]]], BLK$lo[j]); x <- j[pmax(i, 1L)]; out[w[[k]]] <- ifelse(i > 0 & mb[w[[k]]] < BLK$hi[x], x, NA_integer_) }; out }
# every gene in a block takes its ancestral chromosome and its label; genes outside have none and are left out
paint_genes <- function(ALL, BLK) { i <- block_of(BLK, ALL$genome, ALL$chr, ALL$mb); ALL$region <- BLK$region[i]; ALL$label <- BLK$label[i]; ALL[!is.na(i), ] %>% arrange(genome, chr) }

# all genes GENESPACE saw, with their position in Mb. rep: does the gene count? Tandem arrays count once
all_genes <- function(f="../genespace/results/combBed.txt")
  read.table(f, header=TRUE, sep="\t", quote="", comment.char="", stringsAsFactors=FALSE) %>%
    transmute(genome, gene=id, chr, mb=(start+end)/2e6, ord, array=arrayID, rep=is.na(as.logical(isArrayRep)) | as.logical(isArrayRep))
# copies of one species at one locus are one array if GENESPACE gives them one number or if they lie within 100 genes of each other (its own rule, synBuff).
# An array counts once: the gene that GENESPACE chose, if it is among them, else the first
one_per_array <- function(x, near=100L) { x <- x[order(x$locus, x$genome, x$chr, x$ord), ]; k <- paste(x$locus, x$genome, x$chr); n <- nrow(x); a <- x$array; one <- !is.na(a[-1]) & !is.na(a[-n]) & a[-1] == a[-n]
  run <- cumsum(c(TRUE, k[-1] != k[-n] | (x$ord[-1] - x$ord[-n] > near & !one))); o <- order(run, !x$rep); x[o, ][!duplicated(run[o]), ] }
# the Drosera genes. About one copy in 50 at our loci is a gene that GENESPACE does not count. It votes, so it counts here too
read_genes <- function(f="../genespace/results/combBed.txt", loci="DR/locus_meta.tsv") { b <- all_genes(f) %>% filter(genome %in% DROS); l <- read.delim(loci, quote="", stringsAsFactors=FALSE)[, c("locus","genome","gene")]
  x <- one_per_array(inner_join(distinct(l), b, by=c("genome","gene"))); b$rep <- b$rep | paste(b$genome, b$gene) %in% paste(x$genome, x$gene); select(b, -ord, -array) }

# THE INDEPENDENT CHECK. Two Drosera species at one locus, each with an A and a B copy: is the first one's A copy closer to the
# other's A copy than to its B copy? And its B copy to the other's B copy? These dS (yn00) never enter Delta; chance is 50%.
# One row per comparison. shuffle=TRUE swaps the labels among the copies each species has at a locus.
cross_species <- function(PB, LOC, KS, shuffle=FALSE) {
  L <- LOC %>% filter(genome %in% DROS) %>% inner_join(PB %>% select(genome, gene, label), by=c("genome","gene"))
  if (shuffle) L <- L %>% group_by(locus, genome) %>% mutate(label=label[sample.int(n())]) %>% ungroup()
  W <- L %>% group_by(locus, genome) %>% summarise(A=tip[match("A", label)], B=tip[match("B", label)], .groups="drop") %>% filter(!is.na(A), !is.na(B)) %>% mutate(o=match(genome, DROS))
  K <- KS %>% filter(!is.na(dS), dS >= 0, dS < 5, codons >= 100)
  d <- c(setNames(K$dS, paste(K$anchor, K$seq1, K$seq2)), setNames(K$dS, paste(K$anchor, K$seq2, K$seq1)))
  M <- inner_join(W, W, by="locus", suffix=c("1","2"), relationship="many-to-many") %>% filter(o1 < o2)
  g <- function(x, y) unname(d[paste(M$locus, x, y)])
  one <- function(same, other, s) M %>% transmute(locus, sp1=sub("Drosera_","",genome1), sp2=sub("Drosera_","",genome2), copy=s, same=same, other=other) %>%
    filter(!is.na(same), !is.na(other), same != other) %>% mutate(right=same < other)
  bind_rows(one(g(M$A1, M$A2), g(M$A1, M$B2), "A"), one(g(M$B1, M$B2), g(M$B1, M$A2), "B")) }
