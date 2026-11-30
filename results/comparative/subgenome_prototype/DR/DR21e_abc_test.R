#!/usr/bin/env Rscript
# ============================================================================
# DR21e — AAB or ABC? Four ways a third subgenome would show itself
#
# WHY Δ CANNOT SEE C GENE BY GENE
#   Δ = (d(gene_Drosera, Dio_A) - d(gene_Drosera, Dio_B)) / d(Dio_A, Dio_B)
#   projects every Drosera copy onto Dionaea's A-B axis. A third progenitor
#   lineage C that branched off at or below the A/B split is equally far from
#   Dio_A and Dio_B, so every C gene has true Δ = 0 -- where per-gene noise
#   (sd ~0.6) also puts a quarter to a third of all A and B genes.
#   But a subgenome is inherited as whole chromosome tracts, and the tracks
#   (region x chromosome) are defined by synteny before Δ is used. So C would
#   be whole segments at Δ = 0, where averaging over genes removes the noise.
#
# PREDICTIONS
#   test                    AAB (A' on A branch)   ABC star (C at node)   ABC (C outside)
#   1 FUNNEL  segments      ~none                  ~1/3 of segments       ~1/3
#             at Δ = 0
#   2 V PLOT  third copy    on the A arm           at the vertex          below the vertex
#                           (Δ < 0, F > 0)         (Δ ~ 0, F ~ 0)         (Δ ~ 0, F < 0)
#   3 REGIONS AAB vs ABB    AAB nearly everywhere  coin flip per region   coin flip per region
#   4 SISTERS closest pair  the two A copies       each pair 1/3          the A and B copies
#             of 3 copies   (> 1/3)                                       (A-A pair < 1/3)
#   Test 4 uses no Dionaea distance (three Drosera copies + Nepenthes).
#   Test 3 also covers a third progenitor that was itself an A x B hybrid:
#   its regions would read A or B by which parent each came from.
#
# THE V (test 2)
#   A copy whose lineage joined A (or B) a height h above the A/B split has
#   four-point gap F = h (the DR08c gap) and Δ = -h/half (or +h/half), with
#   half = d(Dio_A, Dio_B)/2. So A and B segments sit near F = half x |Δ|.
#   F uses the SUM of the distances to the two Dionaea copies, Δ their
#   DIFFERENCE; with equal noise on both, the two axes are close to independent.
#
# IN   DR/out/DR02_gene_delta.csv, DR/out/DR02_segments.csv, DR/locus_meta.tsv,
#      fractionation_by_chrpair.csv, DR/out/pairwise_ks.csv
# OUT  DR/out/DR21e_segments.csv, DR/out/DR21e_regions.csv, DR/out/DR21e_sisters.csv
# FIG  DR/fig/DR21e_1_funnel.png, DR/fig/DR21e_2_vplot.png, DR/fig/DR21e_3_regions.png
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(ggplot2)
})
setwd(Sys.getenv("SUBG_BASE", getwd()))
set.seed(1)
NB <- 1000; DSMAX <- 3
HEX <- c("regia","binata","paradoxa","scorpioides")
COL <- c(A="#1D9E75", B="#D85A30", ambiguous="grey55")
hr <- function(t) cat(sprintf("\n%s\n%s\n%s\n", strrep("=",70), t, strrep("=",70)))

hr("0. INPUTS")
G  <- read_csv("DR/out/DR02_gene_delta.csv", show_col_types=FALSE)
SS <- read_csv("DR/out/DR02_segments.csv", show_col_types=FALSE) %>%
      filter(label %in% c("A","B","ambiguous"))
GS <- G %>% mutate(mb=mid/1e6) %>%
  inner_join(SS %>% select(genome, region, chr, segment, label, mb_lo, mb_hi),
             by=c("genome","region","chr"), relationship="many-to-many") %>%
  filter(mb >= mb_lo, mb <= mb_hi) %>%
  mutate(sp=sub("^Drosera_", "", genome))
multi <- GS %>% count(tip) %>% filter(n > 1) %>% nrow()
cat(sprintf("  measured genes on segments: %d | genes on >1 segment: %d (must be 0)\n",
            nrow(GS), multi))
stopifnot(multi == 0)
cat(sprintf("  genes clipped at |Δ| = 1: %.1f%%\n", 100*mean(abs(GS$delta) >= 1)))

hr("1. FUNNEL: how many segments are consistent with Δ = 0?")
cat("  Null for a segment of n genes whose true Δ is 0: the median of n genes\n")
cat("  drawn from this species' own noise (each gene's Δ minus its segment median).\n\n")
GS <- GS %>% group_by(segment) %>% mutate(res = delta - median(delta)) %>% ungroup()
SEG <- GS %>% group_by(sp, segment, label) %>%
  summarise(n=n(), med=median(delta), .groups="drop")
null_meds <- function(pool, n) replicate(NB, median(sample(pool, n, replace=TRUE)))
F1 <- list(); BAND <- list()
for (s in sort(unique(SEG$sp))) {
  pool <- GS$res[GS$sp == s]
  d <- SEG %>% filter(sp == s)
  d$p0 <- vapply(seq_len(nrow(d)), function(i) {
    m <- null_meds(pool, d$n[i]); mean(abs(m) >= abs(d$med[i])) }, numeric(1))
  F1[[s]] <- d
  ng <- unique(round(10^seq(log10(max(5, min(d$n))), log10(max(d$n)), length.out=25)))
  BAND[[s]] <- bind_rows(lapply(ng, function(n) {
    m <- null_meds(pool, n)
    tibble(sp=s, n=n, lo=unname(quantile(m, .025)), hi=unname(quantile(m, .975))) }))
}
F1 <- bind_rows(F1); BAND <- bind_rows(BAND)
S1 <- F1 %>% group_by(sp) %>%
  summarise(segments=n(), at_zero=sum(p0 > 0.05), abc_expects=round(n()/3, 1),
            p_abc=signif(pbinom(sum(p0 > 0.05), n(), 0.95/3), 2), .groups="drop")
print(as.data.frame(S1), row.names=FALSE)
cat("\n  at_zero: segments whose median is inside the null band (p > 0.05).\n")
cat("  p_abc: chance of this few at zero if one subgenome in three sat at Δ = 0.\n")
p1 <- ggplot() +
  geom_ribbon(data=BAND, aes(n, ymin=lo, ymax=hi), fill="grey85") +
  geom_hline(yintercept=0, colour="grey40", linewidth=0.3) +
  geom_point(data=F1, aes(n, med, colour=label), size=2) +
  geom_text(data=S1, aes(x=Inf, y=Inf,
            label=sprintf("%d of %d at 0\nABC expects ~%.0f", at_zero, segments, abc_expects)),
            hjust=1.05, vjust=1.3, size=3) +
  scale_x_log10() + scale_colour_manual(values=COL) +
  facet_wrap(~sp, nrow=1) +
  labs(x="measured genes in segment (log scale)", y="segment median Δ", colour=NULL,
       title="Test 1: a third subgenome would put ~1/3 of segments inside the grey band",
       subtitle="Grey: 95% range of the median of n genes when the true Δ is 0, from each species' own noise.") +
  theme_bw(11) + theme(legend.position="top")
ggsave("DR/fig/DR21e_1_funnel.png", p1, width=14, height=4.2, dpi=200)

hr("2. V PLOT: four-point gap F against Δ, per segment")
LOC <- read_tsv("DR/locus_meta.tsv", show_col_types=FALSE) %>%
       group_by(tip) %>% slice(1) %>% ungroup()
P <- read_csv("fractionation_by_chrpair.csv", show_col_types=FALSE)
PAIR <- c(setNames(seq_len(nrow(P)), P$chrA), setNames(seq_len(nrow(P)), P$chrB))
K <- read_csv("DR/out/pairwise_ks.csv", show_col_types=FALSE) %>%
     filter(!is.na(dS), dS > 0, dS < DSMAX, codons >= 100)
dm <- c(setNames(K$dS, paste(K$anchor, K$seq1, K$seq2)),
        setNames(K$dS, paste(K$anchor, K$seq2, K$seq1)))
g <- function(l, x, y) unname(dm[paste(l, x, y)])
dio <- LOC %>% filter(genome == "Dionaea_muscipula") %>%
  mutate(pair=unname(PAIR[chr])) %>% filter(!is.na(pair)) %>%
  group_by(locus) %>%
  filter(n() == 2, n_distinct(chr) == 2, n_distinct(pair) == 1) %>%
  summarise(P1=first(tip), P2=last(tip), .groups="drop")
nep <- LOC %>% filter(genome == "Nepenthes_gracilis") %>%
  group_by(locus) %>% slice(1) %>% ungroup() %>% transmute(locus, Nep=tip)
QF <- GS %>% select(sp, segment, label, locus, tip, delta) %>%
  inner_join(dio, by="locus") %>% inner_join(nep, by="locus") %>%
  mutate(d12=g(locus,P1,P2), dtN=g(locus,tip,Nep),
         d1t=g(locus,P1,tip), d2N=g(locus,P2,Nep),
         d2t=g(locus,P2,tip), d1N=g(locus,P1,Nep)) %>%
  filter(!is.na(d12), !is.na(dtN), !is.na(d1t), !is.na(d2N), !is.na(d2t), !is.na(d1N)) %>%
  mutate(Fgap=(d12 + dtN) - ((d1t + d2N) + (d2t + d1N))/2)
cat(sprintf("  genes with a four-point gap: %d of %d\n", nrow(QF), nrow(GS)))
HALF <- QF %>% group_by(sp) %>% summarise(half=median(d12)/2, .groups="drop")
SEGF <- QF %>% group_by(segment) %>%
  summarise(nF=n(), medF=median(Fgap), .groups="drop") %>%
  inner_join(F1, by="segment") %>% filter(nF >= 5)
S2 <- SEGF %>% group_by(sp, label) %>%
  summarise(segments=n(), median_F=round(median(medF), 3),
            median_delta=round(median(med), 3), .groups="drop")
print(as.data.frame(S2), row.names=FALSE)
SL <- SEGF %>% filter(label %in% c("A","B")) %>% group_by(sp) %>%
  summarise(fitted_slope=round(sum(medF*abs(med))/sum(med^2), 3), .groups="drop") %>%
  inner_join(HALF %>% mutate(half=round(half, 3)), by="sp")
cat("\n  The V's arms have slope 'half'. A fitted slope (F on |Δ|, through the\n")
cat("  origin) well below 'half' means segment Δ runs larger than the gap\n")
cat("  implies: a calibration question about Δ, not evidence for C.\n")
print(as.data.frame(SL), row.names=FALSE)
VL <- bind_rows(lapply(seq_len(nrow(HALF)), function(i)
  tibble(sp=HALF$sp[i], x=c(-0.5, 0, 0.5), y=HALF$half[i]*c(0.5, 0, 0.5))))
p2 <- ggplot(SEGF, aes(med, medF)) +
  annotate("rect", xmin=-0.08, xmax=0.08, ymin=-Inf, ymax=0, fill="grey88") +
  geom_hline(yintercept=0, colour="grey40", linewidth=0.3) +
  geom_vline(xintercept=0, colour="grey40", linewidth=0.3) +
  geom_line(data=VL, aes(x, y), linetype=2, colour="grey30") +
  geom_point(aes(colour=label, size=nF), alpha=0.8) +
  scale_colour_manual(values=COL) + scale_size_area(max_size=5) +
  coord_cartesian(xlim=c(-0.55, 0.55)) +
  facet_wrap(~sp, nrow=1) +
  labs(x="segment median Δ", y="segment median four-point gap F (dS)",
       colour=NULL, size="genes",
       title="Test 2: where each segment's lineage joined relative to the A/B split",
       subtitle="Dashed V: F = half x |Δ|, where A and B copies sit. A third subgenome at or outside the split would sit in the grey box (Δ ~ 0, F <= 0).") +
  theme_bw(11) + theme(legend.position="top")
ggsave("DR/fig/DR21e_2_vplot.png", p2, width=14, height=4.4, dpi=200)

hr("3. REGIONS: is the third copy's label a coin flip?")
cat("  Hexaploid loci with exactly three copies, all on A or B segments.\n")
cat("  A third subgenome at Δ = 0 would get A or B by chance in each region,\n")
cat("  so regions would read AAB and ABB equally often.\n\n")
T3 <- GS %>% filter(sp %in% HEX) %>%
  group_by(sp, region, locus) %>%
  filter(n() == 3, all(label %in% c("A","B"))) %>%
  summarise(nA=sum(label == "A"), .groups="drop") %>%
  mutate(comp=c("BBB","ABB","AAB","AAA")[nA + 1])
REG <- T3 %>% group_by(sp, region) %>%
  summarise(loci=n(), AAB=sum(comp == "AAB"), ABB=sum(comp == "ABB"),
            AAA=sum(comp == "AAA"), BBB=sum(comp == "BBB"), .groups="drop") %>%
  mutate(frac_AAB=AAB/pmax(AAB + ABB, 1))
R3 <- REG %>% filter(AAB + ABB >= 3)
S3 <- R3 %>% group_by(sp) %>%
  summarise(regions=n(), AAB_majority=sum(frac_AAB > 0.5), .groups="drop") %>%
  mutate(p_coinflip=signif(pbinom(AAB_majority - 1, regions, 0.5, lower.tail=FALSE), 2))
S3 <- bind_rows(S3, tibble(sp="POOLED", regions=sum(S3$regions),
  AAB_majority=sum(S3$AAB_majority),
  p_coinflip=signif(pbinom(sum(S3$AAB_majority) - 1, sum(S3$regions), 0.5,
                           lower.tail=FALSE), 2)))
print(as.data.frame(S3), row.names=FALSE)
cat("\n  regions with < 3 AAB/ABB loci are left out of the test.\n")
p3 <- ggplot(R3, aes(region, factor(sp, levels=rev(HEX)), fill=frac_AAB)) +
  geom_tile(colour="white") +
  geom_text(aes(label=sprintf("%d/%d", AAB, AAB + ABB)), size=3) +
  scale_fill_gradient2(low="#D85A30", mid="white", high="#1D9E75",
                       midpoint=0.5, limits=c(0, 1)) +
  labs(x=NULL, y=NULL, fill="share AAB",
       title="Test 3: AAB or ABB, region by region (three-copy loci)",
       subtitle="A third subgenome at Δ = 0 would be labelled A or B by chance in each region: a random mix of green and orange.\nNumbers: AAB loci / (AAB + ABB) loci.") +
  theme_minimal(11) + theme(axis.text.x=element_text(angle=45, hjust=1))
ggsave("DR/fig/DR21e_3_regions.png", p3, width=10, height=3.8, dpi=200)

hr("4. SISTERS: which two of the three copies are closest? (no Dionaea)")
cat("  Four-point on the three copies + Nepenthes. AAB: the two A copies pair\n")
cat("  (> 1/3). Star: any pair, 1/3. C outside the split: the true A and B pair,\n")
cat("  so the two A-labelled copies pair less than 1/3 of the time.\n")
cat("  Weak for core species: the deciding branch is the same short one as DR08c.\n\n")
TRI <- GS %>% filter(sp %in% HEX) %>%
  group_by(sp, locus) %>%
  filter(n() == 3, all(label %in% c("A","B"))) %>%
  arrange(label, .by_group=TRUE) %>%
  summarise(comp=paste(label, collapse=""), t1=tip[1], t2=tip[2], t3=tip[3],
            .groups="drop") %>%
  filter(comp %in% c("AAB","ABB")) %>%
  inner_join(nep, by="locus") %>%
  mutate(d12=g(locus,t1,t2), d13=g(locus,t1,t3), d23=g(locus,t2,t3),
         d1N=g(locus,t1,Nep), d2N=g(locus,t2,Nep), d3N=g(locus,t3,Nep)) %>%
  filter(!is.na(d12), !is.na(d13), !is.na(d23),
         !is.na(d1N), !is.na(d2N), !is.na(d3N)) %>%
  mutate(win=c("12","13","23")[max.col(-cbind(d12 + d3N, d13 + d2N, d23 + d1N),
                                       ties.method="first")],
         same=ifelse(comp == "AAB", win == "12", win == "23"))
S4 <- TRI %>% group_by(sp, comp) %>%
  summarise(loci=n(), same_label_pair=sum(same), frac=round(mean(same), 3),
            p_vs_third=signif(binom.test(sum(same), n(), 1/3)$p.value, 2),
            .groups="drop")
print(as.data.frame(S4), row.names=FALSE)
cc <- TRI %>% filter(sp != "regia", comp == "AAB")
if (nrow(cc) > 0) {
  b <- binom.test(sum(cc$same), nrow(cc), 1/3)
  cat(sprintf("\n  core species pooled, AAB loci: %d/%d = %.3f (95%% CI %.3f-%.3f), p vs 1/3 = %.2g\n",
              sum(cc$same), nrow(cc), mean(cc$same), b$conf.int[1], b$conf.int[2], b$p.value))
}

write_csv(F1 %>% left_join(SEGF %>% select(segment, nF, medF), by="segment"),
          "DR/out/DR21e_segments.csv")
write_csv(REG, "DR/out/DR21e_regions.csv")
write_csv(TRI, "DR/out/DR21e_sisters.csv")

hr("WHAT WOULD MAKE ME RETHINK AAB")
cat("  1. at_zero near segments/3 in a hexaploid.\n")
cat("  2. a cluster of segments in the grey box of the V plot.\n")
cat("  3. POOLED p_coinflip above 0.05 (regions read AAB and ABB at random).\n")
cat("  4. same-label pair below 1/3 at AAB loci (third copy outside the split).\n")
cat("  Any one of these is worth stopping for; all four pointing to AAB is the result.\n")
