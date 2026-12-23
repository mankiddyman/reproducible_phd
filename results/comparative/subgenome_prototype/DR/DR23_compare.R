#!/usr/bin/env Rscript
# ============================================================================
# DR23_compare -- is Delta from a tree better than Delta from pairwise dS?
#
# Same genes for every method. now = yn00 as in DR02; yn_own = yn00 on the
# gene + Dio_A + Dio_B alone; tree = ML tree of those three (+ Nepenthes);
# tree3 = the same from third codon positions; alltree = every copy at the locus.
#
# CHECKS THAT USE NO A/B LABEL
#   impossible   |Delta| > 1 cannot happen for distances that fit on a tree
#   twins        two capensis copies that split long after Dionaea must get the
#                same Delta (alltree: the same by construction, so no test)
#   neighbours   rank correlation between neighbouring genes on a chromosome
#   Nepenthes    must sit at 0
# CHECKS THAT USE THE CURRENT SEGMENTS (cut with the current Delta, so they
# favour "now")
#   noise        spread of genes around their own segment's median
#   A to B       distance between the genes of B segments and of A segments
#   own sign     genes whose own Delta has the sign of their segment
#   few genes    n random genes of a big segment: how often do they alone give
#                that segment's label? = how short a segment can be
# Each method's Nepenthes centre is subtracted first, as DR02 does.
#
# IN   DR/out/DR23_tree_delta.csv, DR/out/DR02_segments.csv, DR/out/pairwise_ks.csv
# OUT  DR/out/DR23_scores.csv, DR23_few_genes.csv, DR23_segments.csv
# FIG  DR/fig/DR23_tree_delta.png
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({library(dplyr); library(readr); library(tidyr); library(ggplot2)})
setwd(Sys.getenv("SUBG_BASE", getwd())); options(width=150)
hr <- function(t) cat(sprintf("\n%s\n%s\n%s\n", strrep("=",70), t, strrep("=",70)))
M <- c("now","yn_own","tree","tree3","alltree"); MINSEG <- 20
rsd <- function(x) 1.4826*median(abs(x), na.rm=TRUE)

D  <- read_csv("DR/out/DR23_tree_delta.csv", col_types=cols(.default="d", locus="c", genome="c",
                                                            tip="c", chr="c", region="c"))
NE <- D %>% filter(genome=="Nepenthes_gracilis")
G  <- D %>% filter(genome!="Nepenthes_gracilis") %>% mutate(mb=as.numeric(mid)/1e6)
have <- vapply(M, function(m) mean(!is.na(G[[m]])), 0)
if (any(have < 0.3)) cat("  left out, too few genes have it:", paste(M[have < 0.3], collapse=", "), "\n")
M <- M[have >= 0.3]; ALL <- "alltree" %in% M

hr("1. HOW MUCH OF EACH ALIGNMENT DOES yn00 USE NOW?")
cat(sprintf("  median codons: %.0f in the alignment | %.0f used now | %.0f shared by the gene and Dionaea's two copies\n",
            median(G$codons_aln), median(G$codons_now), median(G$codons_own)))
cat(sprintf("  genes whose current Delta rests on fewer than 100 codons: %.0f%% | fewer than 50: %.0f%%\n",
            100*mean(G$codons_now<100), 100*mean(G$codons_now<50)))

hr("2. THE FIVE VERSIONS ON THE SAME GENES")
off <- vapply(M, function(m) median(NE[[m]], na.rm=TRUE), 0)
SEG <- read_csv("DR/out/DR02_segments.csv", show_col_types=FALSE) %>%
  select(genome, region, chr, segment, label, mb_lo, mb_hi)
C <- G %>% filter(if_all(all_of(M), ~ !is.na(.x))) %>%
  inner_join(SEG, by=c("genome","region","chr"), relationship="many-to-many") %>%
  filter(mb >= mb_lo-1e-6, mb <= mb_hi+1e-6) %>%
  group_by(locus, tip) %>% slice(1) %>% ungroup() %>%
  add_count(segment, name="nseg") %>% arrange(genome, chr, mb)
raw <- C[M]
for (m in M) C[[m]] <- C[[m]] - off[[m]]
cat(sprintf("  genes with all five: %d of %d\n\n", nrow(C), nrow(G)))
big <- C$label %in% c("A","B") & C$nseg >= MINSEG
sgn <- ifelse(C$label=="A", -1, 1)
nb  <- which(C$chr[-1]==C$chr[-nrow(C)] & C$genome[-1]==C$genome[-nrow(C)])

per_species <- function(x, use) bind_rows(lapply(unique(C$genome[use]), function(g) {
  k <- use & C$genome==g
  if (!any(k & sgn<0) || !any(k & sgn>0)) return(NULL)
  s <- rsd(x[k] - ave(x[k], C$segment[k], FUN=median))
  a <- median(x[k & sgn>0]) - median(x[k & sgn<0])
  tibble(species=sub("Drosera_","",g), n=sum(k), noise=s, AB=a)
}))
neigh <- function(x, idx) {
  y <- x - ave(x, C$genome, C$region, FUN=function(z) median(z, na.rm=TRUE))
  cor(y[idx], y[idx+1], method="spearman", use="complete.obs")
}
K <- read_csv("DR/out/pairwise_ks.csv", show_col_types=FALSE,
              col_types=cols_only(anchor="c", seq1="c", seq2="c", sp1="c", sp2="c", dS="d"))
TW <- K %>% filter(sp1=="Drosera_capensis", sp2=="Drosera_capensis", !is.na(dS), dS<0.25) %>%
  group_by(anchor) %>% slice_min(dS, n=1, with_ties=FALSE) %>% ungroup()
i1 <- match(paste(TW$anchor, TW$seq1), paste(C$locus, C$tip))
i2 <- match(paste(TW$anchor, TW$seq2), paste(C$locus, C$tip))
tk <- !is.na(i1) & !is.na(i2)

S <- bind_rows(lapply(M, function(m) {
  x <- C[[m]]; p <- per_species(x, big); w <- function(v) weighted.mean(v, p$n)
  tibble(method=m, impossible_pct=100*mean(abs(raw[[m]])>1),
         twins_differ=if (m=="alltree") NA else median(abs(x[i1[tk]]-x[i2[tk]])),
         neighbours=neigh(x, nb), nep_centre=off[[m]], nep_spread=rsd(NE[[m]]-off[[m]]),
         noise=w(p$noise), A_to_B=w(p$AB),
         own_sign_pct=100*mean(sign(x[big])==sgn[big]))
}))
TB <- as.data.frame(t(as.matrix(S[-1]))); names(TB) <- S$method
print(cbind(` `=c("impossible values, %","capensis twins differ by","neighbours agree (rank corr.)",
  "Nepenthes centre (true: 0)","Nepenthes spread","noise per gene","A to B distance",
  "genes with own segment's sign, %"),
  TB %>% mutate(across(everything(), ~ formatC(.x, digits=2, format="f")))), row.names=FALSE)
cat(sprintf("\n  twin pairs: %d | neighbour pairs: %d, so chance is within +-%.3f\n", sum(tk), length(nb), 2/sqrt(length(nb))))
write_csv(S, "DR/out/DR23_scores.csv")

hr("3. PER SPECIES: NOISE AND A TO B DISTANCE")
P <- bind_rows(lapply(intersect(c("now","tree","alltree"), M), function(m) per_species(C[[m]], big) %>% mutate(method=m)))
print(as.data.frame(P %>% mutate(across(c(noise,AB), ~round(.x,3))) %>%
  pivot_wider(id_cols=c(species,n), names_from=method, values_from=c(noise,AB))), row.names=FALSE)

hr("4. HOW FEW GENES STILL GIVE THE SEGMENT'S LABEL?")
hn <- !is.na(C$nep_tree) & (!ALL | !is.na(C$nep_alltree)); ub <- big & hn
nn <- sort(table(C$segment[ub]), decreasing=TRUE); sg <- names(nn)[nn>=40]; if (length(sg)<10) sg <- names(nn)[seq_len(min(10,length(nn)))]
cat(sprintf("  %d big segments, loci with Nepenthes only, so every column uses the same genes.\n", length(sg)))
cat("  n random genes from one segment, 400 draws each: % of draws that give the segment's current label.\n")
cat("  'from Nepenthes' measures from Nepenthes' point on the path instead of the middle, which removes\n")
cat("  a real speed difference between Dionaea's two copies. Median for now, mean for the trees.\n\n")
KS <- lapply(sg, function(s) which(ub & C$segment==s))
few <- function(x, n, f) 100*mean(vapply(KS, function(k) { m <- replicate(400, f(x[k[sample.int(length(k), min(n,length(k)))]]))
  mean(ifelse(m==0, .5, sign(m)==sgn[k[1]])) }, 0))
set.seed(1)
V <- list(now=C$now, tree=C$tree, `tree, from Nepenthes`=raw$tree-C$nep_tree)
if (ALL) V <- c(V, list(alltree=C$alltree, `alltree, from Nepenthes`=raw$alltree-C$nep_alltree))
FW <- sapply(names(V), function(v) sapply(c(5,10,20), function(n) few(V[[v]], n, if (v=="now") median else mean)))
nbn <- nb[hn[nb] & hn[nb+1]]
FT <- rbind(round(FW,1), round(sapply(V, function(x) neigh(x, nbn)), 2))
rownames(FT) <- c("5 genes, %","10 genes, %","20 genes, %","neighbours agree"); print(as.data.frame(FT))
write_csv(as_tibble(FT, rownames="measure"), "DR/out/DR23_few_genes.csv")

hr("5. WOULD ANY SEGMENT CHANGE ITS LABEL?")
call <- function(x) ifelse(x < -0.05, "A", ifelse(x > 0.05, "B", "ambiguous"))
SG <- C %>% group_by(genome, chr, region, segment, label) %>%
  summarise(n=n(), now_med=median(now), tree_med=median(tree), all_med=if (ALL) median(alltree) else NA_real_,
            tree_se=1.25*rsd(tree-median(tree))/sqrt(n()), .groups="drop") %>%
  filter(n>=5, label %in% c("A","B","ambiguous")) %>% mutate(tree_label=call(tree_med), all_label=call(all_med))
cat("  segments, current label (rows) against the label from the small trees:\n")
print(with(SG, table(now=label, tree=tree_label)))
cat("\n  the same, counting measured genes:\n"); print(xtabs(n ~ label + tree_label, SG))
FL <- SG %>% filter(label!="ambiguous", tree_label!="ambiguous", label!=tree_label) %>% arrange(desc(n))
if (nrow(FL)) { cat("\n  segments that would switch between A and B:\n")
  print(as.data.frame(FL %>% transmute(genome=sub("Drosera_","",genome), chr, region, n, now_med=round(now_med,2),
    tree_med=round(tree_med,2), tree_se=round(tree_se,2), all_med=round(all_med,2)) %>% head(25)), row.names=FALSE)
} else cat("\n  no segment switches between A and B.\n")
write_csv(SG, "DR/out/DR23_segments.csv")

hr("6. FIGURE")
FM <- c(now="now: yn00, pair by pair", tree="tree: gene, Dio_A, Dio_B, Nepenthes", alltree="tree: every copy at the locus")
FM <- FM[names(FM) %in% M]
COL <- c(A="#1D9E75", B="#D85A30", other="grey60")
LG <- C %>% mutate(lab=ifelse(label %in% c("A","B"), label, "other")) %>%
  pivot_longer(all_of(names(FM)), names_to="m", values_to="d") %>%
  mutate(m=factor(FM[m], levels=FM), d=pmax(pmin(d,1.5),-1.5))
pick <- C %>% filter(big) %>% count(genome, chr, label) %>% pivot_wider(names_from=label, values_from=n, values_fill=0) %>%
  mutate(k=pmin(A,B)) %>% slice_max(k, n=1, with_ties=FALSE)
one <- LG %>% filter(genome==pick$genome, chr==pick$chr)
MED <- one %>% filter(lab!="other") %>% group_by(m, segment, lab) %>%
  summarise(x=min(mb), xend=max(mb), y=median(d), .groups="drop")
TH <- theme_minimal(11) + theme(legend.position="top", panel.grid.minor=element_blank(),
  strip.text.y=element_text(angle=0, hjust=0), plot.title=element_text(size=12))
p1 <- ggplot(LG %>% filter(lab!="other", nseg>=MINSEG), aes(d, fill=lab, colour=lab)) +
  geom_vline(xintercept=0, colour="grey60") + geom_density(alpha=.35, adjust=.8, linewidth=.5) +
  facet_grid(m ~ ., scales="free_y") + scale_fill_manual(values=COL, name="segment now") +
  scale_colour_manual(values=COL, name="segment now") + coord_cartesian(xlim=c(-1.5,1.5)) +
  labs(title="Single genes in A and in B segments", x=expression(Delta~"(beyond"~""%+-%""*"1.5 drawn at the edge)"), y=NULL) + TH +
  theme(axis.text.y=element_blank(), strip.text.y=element_blank())
p2 <- ggplot(one, aes(mb, d, colour=lab)) + geom_hline(yintercept=0, colour="grey60") +
  geom_point(size=1.1, alpha=.7) + geom_segment(data=MED, aes(x=x, xend=xend, y=y, yend=y), linewidth=1.1) +
  facet_grid(m ~ .) + scale_colour_manual(values=COL, name="segment now") + coord_cartesian(ylim=c(-1.5,1.5)) +
  labs(title=sprintf("One chromosome: %s %s", sub("Drosera_","D. ",pick$genome), pick$chr), x="Mb", y=expression(Delta)) + TH
g <- cbind(ggplotGrob(p1), ggplotGrob(p2), size="max")
ggsave("DR/fig/DR23_tree_delta.png", g, width=13, height=8, dpi=170, bg="white")
cat("  wrote DR/fig/DR23_tree_delta.png\n")

hr("7. IN SHORT")
z <- function(m, v) S[[v]][S$method==m]
cat(sprintf("  noise per gene       %.2f now -> %.2f with small trees\n", z("now","noise"), z("tree","noise")))
cat(sprintf("  A to B distance      %.2f now -> %.2f\n", z("now","A_to_B"), z("tree","A_to_B")))
cat(sprintf("  10 genes give their segment's label  %.0f%% now -> %.0f%% (from Nepenthes %.0f%%)\n", FW[2,"now"], FW[2,"tree"], FW[2,"tree, from Nepenthes"]))
cat(sprintf("  neighbours agree     %.2f now -> %.2f\n", z("now","neighbours"), z("tree","neighbours")))
cat(sprintf("  genes in A or B segments whose segment would switch: %d of %d\n", sum(FL$n), sum(SG$n[SG$label!="ambiguous"])))
