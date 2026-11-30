#!/usr/bin/env Rscript
# ============================================================================
# DR21g — two follow-ups from DR21f
#
# 1. paradoxa chr5_dom reads ABB. Biology, or the hap1 assembly?
#    The phasing uses paradoxa hap1. As assembled, hap1 has a P arm on both
#    chr1_hap1 (after 265.07 Mb) and chr2_hap1 (after 211.26 Mb) and no Q arm
#    (claude/assembly_flags_from_gametes.md). If chr5_dom sits on P and Q,
#    hap1 reads the P copy twice -- two alleles, dS ~0 -- and misses Q.
#    An old exchange or duplicate gives the two B copies a dS well above 0,
#    not tied to the P arms. (The P-arm flag assumes the pass2 coordinates;
#    the dS is the robust part.)
#
# 2. capensis twins that disagree in label: real twins, or converted
#    homeologs? Real twin segments are twinned along their whole length
#    (most gene pairs between the two segments at dS ~0.1). A converted
#    homeolog is one low-dS gene in a segment pair that otherwise sits at
#    homeolog depth (~1.2-1.4).
#
# IN   DR/out/DR02_gene_delta.csv, DR/out/DR02_segments.csv,
#      DR/out/pairwise_ks.csv, DR/out/DR21f_twins.csv
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
setwd(Sys.getenv("SUBG_BASE", getwd()))
hr <- function(t) cat(sprintf("\n%s\n%s\n%s\n", strrep("=",70), t, strrep("=",70)))
G  <- read_csv("DR/out/DR02_gene_delta.csv", show_col_types=FALSE)
SS <- read_csv("DR/out/DR02_segments.csv", show_col_types=FALSE) %>%
      filter(label %in% c("A","B","ambiguous"))
GS <- G %>% mutate(mb=mid/1e6) %>%
  inner_join(SS %>% select(genome, region, chr, segment, label, mb_lo, mb_hi),
             by=c("genome","region","chr"), relationship="many-to-many") %>%
  filter(mb >= mb_lo, mb <= mb_hi) %>% mutate(sp=sub("^Drosera_", "", genome))
K <- read_csv("DR/out/pairwise_ks.csv", show_col_types=FALSE) %>%
     filter(!is.na(dS), dS >= 0, dS < 5, codons >= 100)
dm <- c(setNames(K$dS, paste(K$anchor, K$seq1, K$seq2)),
        setNames(K$dS, paste(K$anchor, K$seq2, K$seq1)))
g <- function(l, x, y) unname(dm[paste(l, x, y)])

hr("1. paradoxa chr5_dom: are the two B copies alleles or old copies?")
onP <- function(chr, mb) (chr == "chr1_hap1" & mb > 265.07) | (chr == "chr2_hap1" & mb > 211.26)
PX <- GS %>% filter(sp == "paradoxa", label %in% c("A","B"))
cat("  where paradoxa's chr5_dom copies sit:\n")
print(as.data.frame(PX %>% filter(region == "chr5_dom") %>%
  group_by(chr, label) %>%
  summarise(genes=n(), from_Mb=round(min(mb), 1), to_Mb=round(max(mb), 1),
            on_P_arm=sum(onP(chr, mb)), .groups="drop")), row.names=FALSE)
L3 <- PX %>% group_by(region, locus) %>% filter(n() == 3) %>% ungroup()
ABB <- L3 %>% group_by(region, locus) %>% filter(sum(label == "B") == 2) %>%
  summarise(b1=tip[label == "B"][1], b2=tip[label == "B"][2],
            chr1=chr[label == "B"][1], mb1=mb[label == "B"][1],
            chr2=chr[label == "B"][2], mb2=mb[label == "B"][2], .groups="drop") %>%
  mutate(dS_BB=g(locus, b1, b2), both_on_P=onP(chr1, mb1) & onP(chr2, mb2))
AAB <- L3 %>% group_by(region, locus) %>% filter(sum(label == "A") == 2) %>%
  summarise(a1=tip[label == "A"][1], a2=tip[label == "A"][2], .groups="drop") %>%
  mutate(dS_AA=g(locus, a1, a2))
cat("\n  three-copy ABB loci in paradoxa, by region:\n")
print(as.data.frame(ABB %>% group_by(region) %>%
  summarise(loci=n(), both_B_on_P_arms=sum(both_on_P),
            median_dS_BB=round(median(dS_BB, na.rm=TRUE), 3),
            share_dS_BB_below_0.02=round(mean(dS_BB < 0.02, na.rm=TRUE), 3),
            .groups="drop")), row.names=FALSE)
cat(sprintf("\n  for scale, dS between the two A copies at paradoxa AAB loci: median %.3f\n",
            median(AAB$dS_AA, na.rm=TRUE)))
cat("  hap1 artifact: B copies on the two P arms, dS_BB ~0.\n")
cat("  old exchange or duplicate: dS_BB well above 0, not tied to P.\n")

hr("2. capensis twins that disagree: twin segments or converted homeologs?")
TW <- read_csv("DR/out/DR21f_twins.csv", show_col_types=FALSE)
capseg <- GS %>% filter(sp == "capensis") %>% select(tip, segment)
seg_of <- setNames(capseg$segment, capseg$tip)
pkey <- function(a, b) ifelse(a < b, paste(a, b, sep=" || "), paste(b, a, sep=" || "))
BLK <- K %>% filter(sp1 == "Drosera_capensis", sp2 == "Drosera_capensis") %>%
  mutate(s1=unname(seg_of[seq1]), s2=unname(seg_of[seq2])) %>%
  filter(!is.na(s1), !is.na(s2), s1 != s2) %>%
  mutate(pairkey=pkey(s1, s2)) %>%
  group_by(pairkey) %>%
  summarise(gene_pairs=n(), block_median_dS=round(median(dS), 3),
            share_twin_depth=round(mean(dS < 0.25), 3), .groups="drop")
TWS <- TW %>% mutate(pairkey=pkey(segA, segB)) %>%
  group_by(pairkey, agree) %>%
  summarise(twin_pairs=n(), labels=paste(first(labA), first(labB), sep="/"),
            medians=paste(round(first(mA), 2), round(first(mB), 2), sep=" / "),
            .groups="drop") %>%
  left_join(BLK, by="pairkey")
cat("  segment pairs holding DISAGREEING twins:\n")
print(as.data.frame(TWS %>% filter(!agree) %>% arrange(desc(twin_pairs)) %>%
  select(-agree)), row.names=FALSE)
cat("\n  for comparison, block_median_dS of segment pairs holding AGREEING twins:\n")
print(summary(TWS %>% filter(agree) %>% pull(block_median_dS)))
cat("\n  block_median_dS ~0.1, most pairs at twin depth: real twin segments that\n")
cat("  disagree (one segment mislabelled, or an exchange after the recent WGD).\n")
cat("  block_median_dS ~1.2 or more, few pairs at twin depth: converted homeologs.\n")
