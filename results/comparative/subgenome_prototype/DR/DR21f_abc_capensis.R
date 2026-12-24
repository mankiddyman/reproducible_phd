#!/usr/bin/env Rscript
# ============================================================================
# DR21f — AAB or ABC, second round: test 1 as an estimate, the circularity
#         check, and D. capensis tested properly
#
# WHAT DR21e LEFT OPEN
#   1. Test 1 counted segments inside the Δ = 0 band. Small segments land
#      there whatever their true Δ, so capensis (84 segments, many small,
#      noisiest genes) gave 26 of 84: no power, not evidence for ABC.
#      NOW: estimate π0, the share of segments at Δ = 0, with a mixture model
#      that weights each segment by its own noise. All five species.
#   2. Is the V plot circular? Δ uses the DIFFERENCE of the distances to the
#      two Dionaea copies; F uses their SUM minus d(Dio_1, Dio_2) and the
#      Nepenthes terms, so every terminal branch cancels out of F and only
#      the internal branch is left. NOW: within each segment, does a gene
#      with larger |Δ| than its segment also have larger F?
#   3. capensis was left out of tests 3 and 4: in a 12x genome a three-copy
#      locus is any three of six copies. NOW, four capensis tests:
#      a. TWINS. capensis's own recent WGD (dS ~0.1) made a twin of every
#         copy on another chromosome, with its own segment and label. Twins
#         must agree. Twins of a C at Δ = 0 get two independent coin flips:
#         about 1 pair in 6 would disagree, near Δ = 0.
#      b. COLLAPSE twins (dS < 0.25, as in DR07), then tests 3 and 4.
#      c. DOUBLED SIDE per region. Doubled AAB has 4 A-side copies and 2 B;
#         a C labelled B in a region would give 4 B-side copies. Which side
#         reaches 3+ copies is a coin flip under ABC and always A under AAB.
#         Hexaploids use 2+ copies.
#      d. ORTHOLOGS. capensis shares the core hexaploidy (DR07), so every
#         capensis copy should have an ortholog in binata/paradoxa/scorpioides
#         at speciation depth (~0.5 dS) on a segment with the same label,
#         including capensis segments near Δ = 0. A capensis-only C would have
#         no ortholog: its nearest core copy would sit at homeolog depth.
#
# IN   DR/out/DR02_gene_delta.csv, DR/out/DR02_segments.csv, DR/locus_meta.tsv,
#      fractionation_by_chrpair.csv, DR/out/pairwise_ks.csv
# OUT  DR/out/DR21f_pi0.csv, DR21f_twins.csv, DR21f_doubled_side.csv,
#      DR21f_orthologs.csv
# FIG  DR/fig/DR21f_1_pi0.png, DR21f_2_twins.png, DR21f_3_orthologs.png,
#      DR21f_4_doubled_side.png
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(ggplot2)
})
setwd(Sys.getenv("SUBG_BASE", getwd()))
set.seed(1)
NB <- 1000; DSMAX <- 3; COLLAPSE <- 0.25; ORTHO <- 0.85; NEAR0 <- 0.1
CORE3 <- c("binata","paradoxa","scorpioides")
KMIN <- c(regia=2, binata=2, paradoxa=2, scorpioides=2, capensis=3)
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
stopifnot(!any(duplicated(GS$tip)))
GS <- GS %>% group_by(segment) %>% mutate(res=delta - median(delta)) %>% ungroup()
SEG <- GS %>% group_by(sp, segment, label) %>%
  summarise(n=n(), med=median(delta), .groups="drop")
LOC <- read_tsv("DR/locus_meta.tsv", show_col_types=FALSE) %>%
       group_by(tip) %>% slice(1) %>% ungroup()
P <- read_csv("fractionation_by_chrpair.csv", show_col_types=FALSE)
PAIR <- c(setNames(seq_len(nrow(P)), P$chrA), setNames(seq_len(nrow(P)), P$chrB))
K <- read_csv("DR/out/pairwise_ks.csv", show_col_types=FALSE) %>%
     filter(!is.na(dS), dS > 0, dS < DSMAX, codons >= 100)
dm <- c(setNames(K$dS, paste(K$anchor, K$seq1, K$seq2)),
        setNames(K$dS, paste(K$anchor, K$seq2, K$seq1)))
g <- function(l, x, y) unname(dm[paste(l, x, y)])
nep <- LOC %>% filter(genome == "Nepenthes_gracilis") %>%
  group_by(locus) %>% slice(1) %>% ungroup() %>% transmute(locus, Nep=tip)
cat(sprintf("  measured genes on segments: %d | segments: %d\n", nrow(GS), nrow(SEG)))

hr("1. TEST 1 AS AN ESTIMATE: what share of segments sits at Δ = 0?")
cat("  Each segment median comes from Δ = 0 (share π0) or from an A or B\n")
cat("  level (−μA, +μB) with between-segment spread τ. Each segment's own noise\n")
cat("  s comes from resampling n genes of the species' noise, so small segments\n")
cat("  count for little.\n\n")
SEG$s <- NA_real_
for (sp_ in unique(SEG$sp)) {
  pool <- GS$res[GS$sp == sp_]
  for (i in which(SEG$sp == sp_))
    SEG$s[i] <- sd(replicate(NB, median(sample(pool, SEG$n[i], replace=TRUE))))
}
nll <- function(par, m, s, pi0) {
  rho <- plogis(par[1]); muA <- exp(par[2]); muB <- exp(par[3]); tau <- exp(par[4])
  sd1 <- sqrt(s^2 + tau^2)
  L <- pi0*dnorm(m, 0, s) +
       (1 - pi0)*(rho*dnorm(m, -muA, sd1) + (1 - rho)*dnorm(m, muB, sd1))
  -sum(log(pmax(L, 1e-300)))
}
fit_at <- function(m, s, pi0)
  optim(c(qlogis(0.6), log(0.25), log(0.22), log(0.05)), nll, m=m, s=s, pi0=pi0,
        control=list(maxit=5000))$value
GRID <- sort(unique(c(seq(0, 0.6, by=0.01), 1/3)))
PROF <- bind_rows(lapply(sort(unique(SEG$sp)), function(sp_) {
  d <- SEG %>% filter(sp == sp_)
  tibble(sp=sp_, pi0=GRID,
         nll=vapply(GRID, function(p) fit_at(d$med, d$s, p), numeric(1)))
})) %>% group_by(sp) %>% mutate(dev=2*(nll - min(nll))) %>% ungroup()
S1 <- PROF %>% group_by(sp) %>%
  summarise(pi0_hat=round(pi0[which.min(nll)], 2),
            ci_low=round(min(pi0[dev <= 3.84]), 2),
            ci_high=round(max(pi0[dev <= 3.84]), 2),
            logLR_ABC_vs_AAB=round(nll[pi0 == 0] - nll[abs(pi0 - 1/3) < 1e-9], 2),
            .groups="drop")
print(as.data.frame(S1), row.names=FALSE)
cat("\n  logLR_ABC_vs_AAB: log-likelihood with one subgenome in three at Δ = 0,\n")
cat("  minus that with none. Below -2 the data favour AAB; above +2, ABC.\n")
write_csv(PROF, "DR/out/DR21f_pi0.csv")
p1 <- ggplot(PROF, aes(pi0, dev)) +
  geom_hline(yintercept=3.84, linetype=2, colour="grey40") +
  geom_vline(xintercept=1/3, colour="#D85A30") +
  geom_line(linewidth=0.8) +
  facet_wrap(~sp, nrow=1) + coord_cartesian(ylim=c(0, 25)) +
  labs(x="share of segments at Δ = 0 (π0)", y="deviance from best fit",
       title="Test 1 as an estimate: how much of each genome could sit at Δ = 0?",
       subtitle="Each segment weighted by its own noise. Below the dashed line: 95% confidence interval. Orange: one subgenome in three (ABC).") +
  theme_bw(11)
ggsave("DR/fig/DR21f_1_pi0.png", p1, width=14, height=3.8, dpi=200)

hr("2. IS THE V PLOT CIRCULAR? gene-level F and Δ within segments")
dio <- LOC %>% filter(genome == "Dionaea_muscipula") %>%
  mutate(pair=unname(PAIR[chr])) %>% filter(!is.na(pair)) %>%
  group_by(locus) %>%
  filter(n() == 2, n_distinct(chr) == 2, n_distinct(pair) == 1) %>%
  summarise(P1=first(tip), P2=last(tip), .groups="drop")
QF <- GS %>% select(sp, segment, locus, tip, delta) %>%
  inner_join(dio, by="locus") %>% inner_join(nep, by="locus") %>%
  mutate(d12=g(locus,P1,P2), dtN=g(locus,tip,Nep),
         d1t=g(locus,P1,tip), d2N=g(locus,P2,Nep),
         d2t=g(locus,P2,tip), d1N=g(locus,P1,Nep)) %>%
  filter(!is.na(d12), !is.na(dtN), !is.na(d1t), !is.na(d2N), !is.na(d2t), !is.na(d1N)) %>%
  mutate(Fgap=(d12 + dtN) - ((d1t + d2N) + (d2t + d1N))/2)
IND <- QF %>% group_by(segment) %>% filter(n() >= 5) %>%
  mutate(dF=Fgap - median(Fgap), dD=delta - median(delta),
         dAbs=abs(delta) - median(abs(delta))) %>% ungroup() %>%
  group_by(sp) %>%
  summarise(genes=n(),
            r_F_vs_delta=round(cor(dF, dD, method="spearman"), 3),
            r_F_vs_absdelta=round(cor(dF, dAbs, method="spearman"), 3),
            .groups="drop")
print(as.data.frame(IND), row.names=FALSE)
cat("\n  If F were Δ in disguise, a gene with larger |Δ| than its segment would\n")
cat("  also have larger F: r_F_vs_absdelta would be strongly positive.\n")

hr("3a. capensis TWINS: do the two copies from its recent WGD share a label?")
capt <- GS %>% filter(sp == "capensis") %>%
  select(locus, tip, chr, region, segment, label) %>%
  left_join(SEG %>% select(segment, med), by="segment")
TWALL <- K %>% filter(sp1 == "Drosera_capensis", sp2 == "Drosera_capensis",
                      dS < COLLAPSE) %>%
  transmute(locus=anchor, a=seq1, b=seq2, dS) %>%
  filter(a %in% capt$tip, b %in% capt$tip)
TW <- TWALL %>%
  inner_join(capt %>% select(locus, a=tip, segA=segment, labA=label, mA=med),
             by=c("locus","a")) %>%
  inner_join(capt %>% select(locus, b=tip, segB=segment, labB=label, mB=med),
             by=c("locus","b")) %>%
  filter(segA != segB, labA %in% c("A","B"), labB %in% c("A","B")) %>%
  mutate(agree=labA == labB,
         where=ifelse(abs(mA) < NEAR0 | abs(mB) < NEAR0, "a twin near Δ = 0", "both clear"))
print(as.data.frame(TW %>% group_by(where) %>%
  summarise(pairs=n(), disagree=sum(!agree), disagree_share=round(mean(!agree), 3),
            .groups="drop")), row.names=FALSE)
cat(sprintf("\n  all twin pairs on different segments: %d, disagreeing %.1f%% (ABC: >= ~17%%)\n",
            nrow(TW), 100*mean(!TW$agree)))
write_csv(TW, "DR/out/DR21f_twins.csv")
TP <- bind_rows(TW %>% transmute(x=mA, y=mB, agree), TW %>% transmute(x=mB, y=mA, agree))
p2 <- ggplot(TP, aes(x, y, colour=ifelse(agree, "same label", "different label"))) +
  annotate("rect", xmin=-NEAR0, xmax=NEAR0, ymin=-NEAR0, ymax=NEAR0, fill="grey90") +
  geom_hline(yintercept=0, colour="grey40", linewidth=0.3) +
  geom_vline(xintercept=0, colour="grey40", linewidth=0.3) +
  geom_point(alpha=0.5, size=1.6) +
  scale_colour_manual(values=c("same label"="grey25", "different label"="#C0392B")) +
  coord_equal(xlim=c(-0.6, 0.6), ylim=c(-0.6, 0.6)) +
  labs(x="segment median Δ, twin 1", y="segment median Δ, twin 2", colour=NULL,
       title="capensis twins: both copies of each recent duplicate pair",
       subtitle="Twins descend from one subgenome copy and must agree.\nA C at Δ = 0 would fill the grey square with pairs in all four quadrants.\nEach pair is plotted both ways round.") +
  theme_bw(11) + theme(legend.position="top")
ggsave("DR/fig/DR21f_2_twins.png", p2, width=6.5, height=7, dpi=200)

hr("3b. capensis COLLAPSED to one copy per twin set, then tests 3 and 4")
TWL <- split(TWALL, TWALL$locus)
CL <- capt %>% group_by(locus) %>% group_modify(function(d, key) {
  e <- TWL[[as.character(key$locus)]]
  if (!is.null(e)) e <- e[e$a %in% d$tip & e$b %in% d$tip, ]   # a gene can sit at two loci and be measured at one of them
  cl <- seq_len(nrow(d)); names(cl) <- d$tip
  if (!is.null(e)) for (k in seq_len(nrow(e))) {
    x <- cl[[e$a[k]]]; y <- cl[[e$b[k]]]
    if (x != y) cl[cl == y] <- x
  }
  d$cluster <- unname(cl); d
}) %>% ungroup()
CR <- CL %>% group_by(locus, region, cluster) %>%
  summarise(tip=tip[1], med=med[1], copies=n(),
            labs=paste(sort(unique(label[label %in% c("A","B")])), collapse=""),
            .groups="drop") %>%
  mutate(clabel=case_when(labs == "A" ~ "A", labs == "B" ~ "B",
                          labs == "AB" ~ "conflict", TRUE ~ "ambiguous"))
cat("  collapsed capensis copies by consensus label:\n"); print(table(CR$clabel))
C3 <- CR %>% group_by(region, locus) %>%
  filter(n() == 3, all(clabel %in% c("A","B"))) %>%
  summarise(nA=sum(clabel == "A"), .groups="drop") %>%
  mutate(comp=c("BBB","ABB","AAB","AAA")[nA + 1])
C3R <- C3 %>% group_by(region) %>%
  summarise(loci=n(), AAB=sum(comp == "AAB"), ABB=sum(comp == "ABB"), .groups="drop") %>%
  mutate(frac_AAB=round(AAB/pmax(AAB + ABB, 1), 3))
cat("\n  test 3, collapsed capensis, by region:\n")
print(as.data.frame(C3R), row.names=FALSE)
r3 <- C3R %>% filter(AAB + ABB >= 3)
cat(sprintf("  AAB-majority regions: %d of %d, p(coin flip) = %.2g\n",
            sum(r3$frac_AAB > 0.5), nrow(r3),
            pbinom(sum(r3$frac_AAB > 0.5) - 1, nrow(r3), 0.5, lower.tail=FALSE)))
C4 <- CR %>% group_by(locus) %>%
  filter(n() == 3, all(clabel %in% c("A","B"))) %>%
  arrange(clabel, .by_group=TRUE) %>%
  summarise(comp=paste(clabel, collapse=""), t1=tip[1], t2=tip[2], t3=tip[3],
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
cat("\n  test 4, collapsed capensis (no Dionaea):\n")
if (nrow(C4) > 0) print(as.data.frame(C4 %>% group_by(comp) %>%
  summarise(loci=n(), same_label_pair=sum(same), frac=round(mean(same), 3),
            p_vs_third=signif(binom.test(sum(same), n(), 1/3)$p.value, 2),
            .groups="drop")), row.names=FALSE)

hr("3c. DOUBLED SIDE per region, all five species")
cat("  Hexaploid AAB lets A reach 2 copies, B only 1. Doubled AAB (capensis)\n")
cat("  lets A reach 4, B only 2. A C labelled B in a region would let B reach\n")
cat("  those numbers instead. Per region: loci where A reaches k vs where B does\n")
cat("  (k = 2 in hexaploids, 3 in capensis).\n\n")
DS <- GS %>% filter(label %in% c("A","B")) %>%
  group_by(sp, region, locus) %>%
  summarise(nA=sum(label == "A"), nB=sum(label == "B"), .groups="drop") %>%
  mutate(k=unname(KMIN[sp])) %>%
  group_by(sp, region) %>%
  summarise(A_over=sum(nA >= k), B_over=sum(nB >= k), .groups="drop") %>%
  mutate(share_A=A_over/pmax(A_over + B_over, 1))
D3 <- DS %>% filter(A_over + B_over >= 3) %>% group_by(sp) %>%
  summarise(regions=n(), A_side_doubled=sum(share_A > 0.5), .groups="drop") %>%
  mutate(p_coinflip=signif(pbinom(A_side_doubled - 1, regions, 0.5, lower.tail=FALSE), 2))
print(as.data.frame(D3), row.names=FALSE)
write_csv(DS, "DR/out/DR21f_doubled_side.csv")
p4 <- ggplot(DS %>% filter(A_over + B_over >= 3),
             aes(region, factor(sp, levels=rev(names(KMIN))), fill=share_A)) +
  geom_tile(colour="white") +
  geom_text(aes(label=sprintf("%d/%d", A_over, A_over + B_over)), size=3) +
  scale_fill_gradient2(low="#D85A30", mid="white", high="#1D9E75",
                       midpoint=0.5, limits=c(0, 1)) +
  labs(x=NULL, y=NULL, fill="share A side",
       title="Doubled side, region by region (all copy numbers, capensis included)",
       subtitle="Loci where A exceeds its single-side ceiling vs loci where B does (2+ copies in hexaploids, 3+ in capensis).\nAAB: green everywhere. A C at Δ = 0: a coin flip of green and orange.") +
  theme_minimal(11) + theme(axis.text.x=element_text(angle=45, hjust=1))
ggsave("DR/fig/DR21f_4_doubled_side.png", p4, width=10, height=4.2, dpi=200)

hr("3d. capensis ORTHOLOGS in binata, paradoxa and scorpioides")
cat(sprintf("  For each collapsed capensis copy, the nearest labelled core copy at the\n"))
cat(sprintf("  same locus. Ortholog depth: dS < %.2f (core speciation ~0.5, homeologs ~1.3).\n\n", ORTHO))
CORE <- GS %>% filter(sp %in% CORE3, label %in% c("A","B")) %>%
  select(locus, ytip=tip, ysp=sp, ylab=label, yseg=segment) %>%
  left_join(SEG %>% select(yseg=segment, ymed=med), by="yseg")
NN <- CR %>% filter(clabel %in% c("A","B","ambiguous")) %>%
  select(locus, tip, med, clabel) %>%
  inner_join(CORE, by="locus", relationship="many-to-many") %>%
  mutate(d=g(locus, tip, ytip)) %>% filter(!is.na(d)) %>%
  group_by(tip) %>% slice_min(d, n=1, with_ties=FALSE) %>% ungroup() %>%
  mutate(where=ifelse(abs(med) < NEAR0, "capensis segment near Δ = 0", "capensis segment clear"),
         depth=ifelse(d < ORTHO, "ortholog depth", "homeolog depth"))
print(as.data.frame(NN %>% group_by(where) %>%
  summarise(copies=n(), share_ortholog_depth=round(mean(d < ORTHO), 3),
            median_dS=round(median(d), 3),
            ortholog_on_clear_segment=round(mean(abs(ymed[d < ORTHO]) >= NEAR0), 3),
            label_agree=round(mean((clabel == ylab)[d < ORTHO & clabel %in% c("A","B")]), 3),
            .groups="drop")), row.names=FALSE)
cat("\n  share_ortholog_depth: capensis copies with a core ortholog.\n")
cat("  ortholog_on_clear_segment: of those, orthologs sitting on a clear A/B segment.\n")
cat("  label_agree: capensis label = ortholog label (copies with an A/B label).\n")
write_csv(NN, "DR/out/DR21f_orthologs.csv")
p3 <- ggplot(NN, aes(med, ymed, colour=depth)) +
  annotate("rect", xmin=-NEAR0, xmax=NEAR0, ymin=-Inf, ymax=Inf, fill="grey92") +
  geom_hline(yintercept=0, colour="grey40", linewidth=0.3) +
  geom_vline(xintercept=0, colour="grey40", linewidth=0.3) +
  geom_point(alpha=0.5, size=1.6) +
  scale_colour_manual(values=c("ortholog depth"="grey20", "homeolog depth"="#C0392B")) +
  coord_cartesian(xlim=c(-0.6, 0.6), ylim=c(-0.6, 0.6)) +
  labs(x="capensis segment median Δ", y="segment median Δ of its nearest core copy",
       colour=NULL,
       title="capensis copies against their orthologs in binata, paradoxa, scorpioides",
       subtitle="Shared AAB: points in the two same-sign quadrants; copies in the grey band have orthologs at ±0.25.\nA capensis-only C: grey-band copies without orthologs (red) and random partners.") +
  theme_bw(11) + theme(legend.position="top")
ggsave("DR/fig/DR21f_3_orthologs.png", p3, width=7.5, height=7, dpi=200)

hr("WHAT WOULD MAKE ME ACCEPT A THIRD SUBGENOME IN CAPENSIS")
cat("  1. a π0 interval covering 1/3, with logLR_ABC_vs_AAB above +2.\n")
cat("  2. twins disagreeing well above the both-clear rate, concentrated near Δ = 0.\n")
cat("  3. collapsed test 3 or the doubled side near a coin flip across regions.\n")
cat("  4. capensis copies near Δ = 0 without core orthologs, or with orthologs that\n")
cat("     also sit near Δ = 0.\n")
