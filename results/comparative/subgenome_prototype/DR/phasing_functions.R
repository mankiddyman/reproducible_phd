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
MINSEG <- 5L        # genes on either side of a cut, and in a segment that gets a label
NPERM <- 999L       # shuffled orders a cut has to beat
BAND <- 0.05        # a segment median inside +-BAND is not called
MINBLOCK <- 3L      # measured genes in a block

# the score of a cut after gene k (k = side ... n-side): the difference between the means of the two sides, weighted by their sizes
cut_scores <- function(v, side=MINSEG) {
  n <- length(v); k <- side:(n-side); cs <- cumsum(v)
  abs(cs[k]/k - (cs[n]-cs[k])/(n-k)) * sqrt(k*(n-k)/n) }
# all cuts of one track: keep the best if it beats 95% of the best cuts in shuffled orders, then look at each piece again
find_cuts <- function(v, side=MINSEG, nperm=NPERM, off=0L, depth=0L) {
  n <- length(v); if (depth > 3 || n < 2*side) return(integer(0))
  s <- cut_scores(v, side); b <- which.max(s) + side - 1L
  shuffled <- vapply(seq_len(nperm), function(i) max(cut_scores(sample(v), side)), 0)
  if (mean(shuffled >= max(s)) > 0.05) return(integer(0))
  c(find_cuts(v[1:b], side, nperm, off, depth+1L), off + b, find_cuts(v[(b+1):n], side, nperm, off + b, depth+1L)) }
# one seed per track, so that no species can change another's cuts
seed_of <- function(key) { u <- utf8ToInt(key); sum(u*seq_along(u)) }

find_segments <- function(G, side=MINSEG, nperm=NPERM, salt=0) {           # salt: other shuffles, to see how much hangs on them
  G <- G %>% arrange(genome, region, chr, mid); tr <- paste(G$genome, G$region, G$chr)
  seg <- unlist(lapply(split(seq_len(nrow(G)), factor(tr, unique(tr))), function(i) {
    set.seed(seed_of(tr[i[1]]) + salt); cumsum(seq_along(i) %in% (find_cuts(G$delta[i], side, nperm) + 1L)) }), use.names=FALSE)
  G$segment <- paste(G$genome, G$region, G$chr, seg, sep="|"); G }

label_segments <- function(G, side=MINSEG, band=BAND)
  G %>% group_by(genome, region, chr, segment) %>%
    summarise(n=n(), med_delta=median(delta), mad_delta=mad(delta), mb_lo=min(mid)/1e6, mb_hi=max(mid)/1e6, .groups="drop") %>%
    mutate(se=mad_delta/sqrt(n), label=ifelse(n < side, "unresolved", ifelse(med_delta < -band, "A", ifelse(med_delta > band, "B", "ambiguous"))),
           conf=round(abs(med_delta)/pmax(se, 1e-6), 2))

# runs of neighbouring measured genes with the same ancestral chromosome and label; blocks meet half-way
make_blocks <- function(G, SS, least=MINBLOCK)
  G %>% mutate(mb=mid/1e6, label=SS$label[match(segment, SS$segment)]) %>% filter(label %in% c("A","B")) %>%
    arrange(genome, chr, mb) %>% group_by(genome, chr) %>%
    mutate(run=cumsum(region != lag(region, default="") | label != lag(label, default=""))) %>%
    group_by(genome, chr, run) %>% summarise(region=region[1], label=label[1], nvote=n(), first_mb=min(mb), last_mb=max(mb), .groups="drop") %>%
    filter(nvote >= least) %>% arrange(genome, chr, first_mb) %>% group_by(genome, chr) %>%
    mutate(lo=c(0, (head(last_mb, -1) + tail(first_mb, -1))/2)[seq_len(n())], hi=c(tail(lo, -1), Inf)) %>% ungroup() %>% select(-run)

# every gene takes the ancestral chromosome and the label of the block it sits in
paint_genes <- function(ALL, BLK) {
  b <- split(BLK, paste(BLK$genome, BLK$chr))
  bind_rows(lapply(split(ALL, paste(ALL$genome, ALL$chr)), function(z) {
    k <- b[[paste(z$genome[1], z$chr[1])]]; if (is.null(k)) return(NULL)
    i <- findInterval(z$mb, k$lo); z$region <- k$region[i]; z$label <- k$label[i]; z })) }

# all genes GENESPACE saw (tandem arrays counted once), with their position in Mb
read_genes <- function(f="../genespace/results/combBed.txt")
  read.table(f, header=TRUE, sep="\t", quote="", comment.char="", stringsAsFactors=FALSE) %>% filter(genome %in% DROS) %>%
    transmute(genome, gene=id, chr, mb=(start+end)/2e6, rep=is.na(as.logical(isArrayRep)) | as.logical(isArrayRep))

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
