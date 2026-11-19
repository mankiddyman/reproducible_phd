#!/usr/bin/env Rscript
# ============================================================================
# DR08c — Did A and B split before Dionaea split from each Drosera lineage?
# Label-free, clock-free, calibration-free; per Drosera species; with a control.
#
# QUARTET  Dio_1, Dio_2  Dionaea's two copies at a locus, one on each member of
#                        a chromosome pair. Which one is "A" is NOT used.
#          gene_Drosera  every copy of the focal species at that locus
#          Nep           Nepenthes, the outgroup
# FOUR-POINT CONDITION: of the three ways to split four tips into two pairs,
# the true pairing has the smallest sum of within-pair distances. Each tip
# appears once in every sum, so a fast lineage adds the same to all three.
#   S_sis = d(Dio_1,Dio_2)        + d(gene_Drosera,Nep)   Dionaea copies sisters
#   S_1   = d(Dio_1,gene_Drosera) + d(Dio_2,Nep)          Drosera between them
#   S_2   = d(Dio_2,gene_Drosera) + d(Dio_1,Nep)          Drosera between them
# STATISTICS (mean over the species' copies at a locus = one value per locus)
#   sister rate  share of quartets where S_sis is smallest
#                > 1/3 Dionaea duplicated on its own; = 1/3 both splits at once;
#                < 1/3 A/B split first
#   gap          S_sis - (S_1 + S_2)/2, in dS: the branch between the two
#                splits if A/B came first; 0 if at once; negative if not
#   gap / half   gap / (d(Dio_1,Dio_2)/2) = the |Δ| a perfectly measured copy
#                would have
# CONTROL  capensis's recent duplicate pairs (dS < 0.25 apart; its own WGD sits
#          at ~0.1) in place of Dionaea's pair, binata as gene_Drosera. Known
#          sisters: must read sister rate >> 1/3 and gap < 0.
# Dionaea exchange tracts are left in; they can only push toward "sisters".
# 95% CI: 2000 bootstrap resamples of loci.
#
# IN   DR/locus_meta.tsv, fractionation_by_chrpair.csv, DR/out/pairwise_ks.csv
# OUT  DR/out/DR08c_sisters_by_species.csv
# FIG  DR/fig/DR08c_sisters_by_species.{png,pdf}
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(ggplot2)
})
setwd(Sys.getenv("SUBG_BASE", getwd()))
set.seed(1)
DSMAX <- 3; COLLAPSE <- 0.25; B <- 2000
CTRL <- "control: capensis recent duplicates"
hr <- function(t) cat(sprintf("\n%s\n%s\n%s\n", strrep("=",70), t, strrep("=",70)))

hr("0. INPUTS")
LOC <- read_tsv("DR/locus_meta.tsv", show_col_types=FALSE) %>%
       group_by(tip) %>% slice(1) %>% ungroup()
P <- read_csv("fractionation_by_chrpair.csv", show_col_types=FALSE)
PAIR <- c(setNames(seq_len(nrow(P)), P$chrA), setNames(seq_len(nrow(P)), P$chrB))
K <- read_csv("DR/out/pairwise_ks.csv", show_col_types=FALSE) %>%
     filter(!is.na(dS), dS>0, dS<DSMAX, codons>=100)
dm <- c(setNames(K$dS, paste(K$anchor, K$seq1, K$seq2)),
        setNames(K$dS, paste(K$anchor, K$seq2, K$seq1)))
g <- function(l, x, y) unname(dm[paste(l, x, y)])
cat(sprintf("  dS pairs kept (0 < dS < %g, codons >= 100): %d\n", DSMAX, nrow(K)))

dio <- LOC %>% filter(genome=="Dionaea_muscipula") %>%
  mutate(pair=unname(PAIR[chr])) %>% filter(!is.na(pair)) %>%
  group_by(locus) %>%
  filter(n()==2, n_distinct(chr)==2, n_distinct(pair)==1) %>%
  summarise(P1=first(tip), P2=last(tip), .groups="drop")
nep <- LOC %>% filter(genome=="Nepenthes_gracilis") %>%
  group_by(locus) %>% slice(1) %>% ungroup() %>% transmute(locus, Nep=tip)
drt <- LOC %>% filter(grepl("^Drosera_", genome)) %>%
  transmute(locus, tip, sp=sub("^Drosera_", "", genome))
capt <- drt %>% filter(sp=="capensis") %>% select(locus, tip)
cap <- capt %>%
  inner_join(capt, by="locus", suffix=c("1","2"), relationship="many-to-many") %>%
  filter(tip1 < tip2) %>% mutate(d=g(locus, tip1, tip2)) %>%
  filter(!is.na(d), d < COLLAPSE) %>%
  group_by(locus) %>% slice_min(d, n=1, with_ties=FALSE) %>% ungroup() %>%
  transmute(locus, P1=tip1, P2=tip2)
cat(sprintf("  loci with a Dionaea homeolog pair: %d (with Nepenthes: %d)\n",
            nrow(dio), sum(dio$locus %in% nep$locus)))
cat(sprintf("  loci with a recent capensis duplicate pair: %d\n", nrow(cap)))

quartets <- function(pairs, targets) {
  pairs %>% inner_join(nep, by="locus") %>%
    inner_join(targets, by="locus", relationship="many-to-many") %>%
    filter(tip != P1, tip != P2) %>%
    mutate(d12=g(locus,P1,P2),  dtN=g(locus,tip,Nep),
           d1t=g(locus,P1,tip), d2N=g(locus,P2,Nep),
           d2t=g(locus,P2,tip), d1N=g(locus,P1,Nep)) %>%
    filter(!is.na(d12), !is.na(dtN), !is.na(d1t),
           !is.na(d2N), !is.na(d2t), !is.na(d1N)) %>%
    mutate(S_sis=d12+dtN, S_1=d1t+d2N, S_2=d2t+d1N,
           sis=as.numeric(S_sis < pmin(S_1, S_2)),
           gap=S_sis-(S_1+S_2)/2)
}
Q <- bind_rows(quartets(dio, drt) %>% mutate(group=sp),
               quartets(cap, drt %>% filter(sp=="binata")) %>% mutate(group=CTRL))

hr("1. PER SPECIES: are Dionaea's two copies sisters?")
LQ <- Q %>% group_by(group, locus) %>%
  summarise(sis=mean(sis), gap=mean(gap), half=first(d12)/2, nq=n(), .groups="drop")
bt <- function(x, f) unname(quantile(replicate(B, f(sample(x, replace=TRUE))), c(.025,.975)))
S <- LQ %>% group_by(group) %>% group_modify(function(d, k) {
  cs <- bt(d$sis, mean); cg <- bt(d$gap, median)
  tibble(loci=nrow(d), quartets=sum(d$nq),
         sister_rate=mean(d$sis), sis_lo=cs[1], sis_hi=cs[2],
         gap=median(d$gap), gap_lo=cg[1], gap_hi=cg[2],
         half_pair_dS=median(d$half))
}) %>% ungroup() %>%
  mutate(gap_over_half=ifelse(group==CTRL, NA, gap/half_pair_dS),
         verdict=case_when(sis_hi < 1/3 & gap_lo > 0 ~ "A/B split first",
                           sis_lo > 1/3 & gap_hi < 0 ~ "sisters",
                           TRUE ~ "no clear gap"))
ORD <- c("regia","capensis","binata","paradoxa","scorpioides",CTRL)
S <- S %>% arrange(match(group, ORD))
print(as.data.frame(S %>% mutate(across(where(is.double), ~round(.x, 3)))), row.names=FALSE)
write_csv(S, "DR/out/DR08c_sisters_by_species.csv")

hr("2. FIGURE")
ST <- c("sister rate (1/3 = no gap)", "gap between the splits, dS (0 = no gap)")
L <- bind_rows(
  S %>% transmute(group, stat=ST[1], est=sister_rate, lo=sis_lo, hi=sis_hi),
  S %>% transmute(group, stat=ST[2], est=gap, lo=gap_lo, hi=gap_hi)) %>%
  mutate(group=factor(group, levels=rev(ORD)), stat=factor(stat, levels=ST),
         ctrl=group==CTRL)
REF <- tibble(stat=factor(ST, levels=ST), x=c(1/3, 0))
p <- ggplot(L, aes(est, group, colour=ctrl)) +
  geom_vline(data=REF, aes(xintercept=x), linetype=2, colour="grey40") +
  geom_pointrange(aes(xmin=lo, xmax=hi)) +
  facet_wrap(~stat, scales="free_x") +
  scale_colour_manual(values=c(`FALSE`="black", `TRUE`="grey55"), guide="none") +
  labs(x=NULL, y=NULL,
       title="Did A and B split before Dionaea split from each Drosera lineage?",
       subtitle=paste0(
         "Four-point test on Dio_1, Dio_2, gene_Drosera, Nepenthes: no A/B labels, no clock, no calibrations.\n",
         "A/B split first = sister rate below 1/3 and gap above 0. Grey = control (known sisters).\n",
         "Point: mean (sister rate) or median (gap) over loci; bar: 95% bootstrap over loci.")) +
  theme_bw(base_size=12)
ggsave("DR/fig/DR08c_sisters_by_species.png", p, width=11, height=4.8, dpi=200)
ggsave("DR/fig/DR08c_sisters_by_species.pdf", p, width=11, height=4.8)
cat("  wrote DR/fig/DR08c_sisters_by_species.{png,pdf}\n")

hr("HOW TO READ")
cat("  'A/B split first' in every species: the assumption holds without labels.\n")
cat("  regia should show the biggest gap: it is sister to Dionaea.\n")
cat("  The control must read 'sisters'; if not, the test cannot say no.\n")
cat("  gap_over_half: the |Δ| a perfectly measured copy would have.\n")
