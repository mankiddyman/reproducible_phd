#!/usr/bin/env Rscript
# ============================================================================
# DR21h — one figure: is there a third subgenome in any of the five genomes?
#
# THE QUESTION
#   A third subgenome C that split off at or below the A/B split is equally
#   far from Dio_A and Dio_B, so its segments sit at Δ = 0. If one subgenome
#   in three were C, about a third of each genome's genes would sit on
#   segments with a median Δ near 0. Under AAB only noise puts genes there.
#
# THE FIGURE (one row per species, in phylogenetic order)
#   a  each measured gene placed at the median Δ of its segment (grey bars),
#      and the distribution expected if one segment in three sat at Δ = 0
#      (purple line: median of 200 simulated genomes, ABC best fit).
#      Shaded band: |Δ| < 0.1.
#   b  share of genes in the band: observed (dot) against 90% of simulated
#      genomes without (AAB, grey bar) and with (ABC, purple bar) a third
#      subgenome. Right column: likelihood ratio of the AAB and ABC best fits
#      of the segment-median mixture model (from DR21f).
#   The simulations reuse each species' own segments, gene counts and noise
#   (each gene's Δ minus its segment median, resampled), so the only thing
#   that differs between AAB and ABC is the share of segments at Δ = 0.
#   One accent colour (purple) marks the rejected hypothesis; purple is used
#   because green and orange already mean A and B in the other figures.
#   Title and subtitle are chosen from the numbers, so they cannot claim more
#   than the data show.
#
# IN   DR/out/DR02_gene_delta.csv, DR/out/DR02_segments.csv, DR/out/DR21f_pi0.csv
# OUT  DR/out/DR21h_no_C_summary.csv
# FIG  DR/fig/DR21h_no_C.png, DR/fig/DR21h_no_C.pdf  (PDF via cairo, so Δ prints)
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(ggplot2); library(grid)
})
options(warn=1)                                  # print warnings where they happen
setwd(Sys.getenv("SUBG_BASE", getwd())); set.seed(1)
NB <- 1000; R <- 200
BR <- round(seq(-0.70, 0.70, by=0.04), 2); MID <- head(BR, -1) + 0.02
CENTRAL <- abs(MID) <= 0.081                     # the five bins covering |Δ| < 0.1
ORD <- c("regia", "capensis", "binata", "paradoxa", "scorpioides")   # row order, top to bottom
hr <- function(t) cat(sprintf("\n%s\n%s\n%s\n", strrep("=",70), t, strrep("=",70)))

# ---- data: identical to the first version, so the numbers do not change ----
G  <- read_csv("DR/out/DR02_gene_delta.csv", show_col_types=FALSE)
SS <- read_csv("DR/out/DR02_segments.csv", show_col_types=FALSE) %>% filter(label %in% c("A","B","ambiguous"))
GS <- G %>% mutate(mb=mid/1e6) %>%
  inner_join(SS %>% select(genome, region, chr, segment, mb_lo, mb_hi),
             by=c("genome","region","chr"), relationship="many-to-many") %>%
  filter(mb >= mb_lo, mb <= mb_hi) %>% mutate(sp=sub("^Drosera_", "", genome)) %>%
  group_by(segment) %>% mutate(res=delta - median(delta)) %>% ungroup()
SEG  <- GS %>% group_by(sp, segment) %>% summarise(n=n(), med=median(delta), .groups="drop")
PROF <- read_csv("DR/out/DR21f_pi0.csv", show_col_types=FALSE)

whist <- function(x, w) { b <- cut(pmin(pmax(x, -0.6999), 0.6999), BR, include.lowest=TRUE)
  h <- tapply(w, b, sum); h[is.na(h)] <- 0; as.numeric(h)/sum(w) }
nll <- function(par, m, s, pi0) { rho <- plogis(par[1]); muA <- exp(par[2]); muB <- exp(par[3]); tau <- exp(par[4])
  sd1 <- sqrt(s^2 + tau^2)
  L <- pi0*dnorm(m, 0, s) + (1 - pi0)*(rho*dnorm(m, -muA, sd1) + (1 - rho)*dnorm(m, muB, sd1))
  -sum(log(pmax(L, 1e-300))) }
fit <- function(m, s, pi0) optim(c(qlogis(0.6), log(0.25), log(0.22), log(0.05)), nll,
                                 m=m, s=s, pi0=pi0, control=list(maxit=5000))$par
simulate <- function(d, NM, pi0, par) { rho <- plogis(par[1]); muA <- exp(par[2]); muB <- exp(par[3]); tau <- exp(par[4]); k <- nrow(d)
  t(vapply(seq_len(R), function(r) {
    comp  <- sample(c("C","A","B"), k, replace=TRUE, prob=c(pi0, (1 - pi0)*rho, (1 - pi0)*(1 - rho)))
    ctr   <- ifelse(comp == "C", 0, ifelse(comp == "A", -muA, muB) + rnorm(k, 0, tau))
    noise <- vapply(seq_len(k), function(i) sample(NM[[i]], 1), numeric(1))
    whist(ctr + noise, d$n) }, numeric(length(MID)))) }

RIB <- list(); OBS <- list(); SUM <- list()
for (s_ in sort(unique(SEG$sp))) {
  d <- SEG %>% filter(sp == s_); pool <- GS$res[GS$sp == s_]
  NM  <- lapply(d$n, function(n) replicate(NB, median(sample(pool, n, replace=TRUE))))
  sdv <- vapply(NM, sd, numeric(1))
  for (sc in c("AAB", "ABC")) { p0 <- if (sc == "AAB") 0 else 1/3
    sims <- simulate(d, NM, p0, fit(d$med, sdv, p0))
    RIB[[paste(s_, sc)]] <- tibble(sp=s_, scenario=sc, mid=MID, lo=apply(sims, 2, quantile, 0.05),
                                   med=apply(sims, 2, median), hi=apply(sims, 2, quantile, 0.95))
    cs <- rowSums(sims[, CENTRAL, drop=FALSE])
    SUM[[paste(s_, sc)]] <- tibble(sp=s_, scenario=sc, central_med=median(cs),
                                   central_lo=unname(quantile(cs, 0.05)), central_hi=unname(quantile(cs, 0.95))) }
  ob <- whist(d$med, d$n); OBS[[s_]] <- tibble(sp=s_, mid=MID, share=ob)
  SUM[[paste(s_, "obs")]] <- tibble(sp=s_, scenario="observed", central_med=sum(ob[CENTRAL]),
                                    central_lo=NA_real_, central_hi=NA_real_)
  cat(sprintf("  %s done (%d segments)\n", s_, nrow(d))) }
RIB <- bind_rows(RIB); OBS <- bind_rows(OBS); SUM <- bind_rows(SUM)
PI <- PROF %>% group_by(sp) %>%
  summarise(pi0_hat=pi0[which.min(nll)], ci_high=max(pi0[dev <= 3.84]),
            logLR=nll[pi0 == 0] - nll[abs(pi0 - 1/3) < 1e-9], .groups="drop")

# ---- numbers ----
ORD <- c(intersect(ORD, unique(SEG$sp)), setdiff(sort(unique(SEG$sp)), ORD))
WIDE <- SUM %>% select(sp, scenario, central_med, central_lo, central_hi) %>%
  pivot_wider(names_from=scenario, values_from=c(central_med, central_lo, central_hi)) %>%
  left_join(PI, by="sp") %>%
  mutate(inside_AAB=central_med_observed >= central_lo_AAB & central_med_observed <= central_hi_AAB,
         below_ABC=central_med_observed < central_lo_ABC,
         ratio=exp(abs(logLR)), sp=factor(sp, ORD)) %>% arrange(sp)
big <- function(x) vapply(x, function(v) if (is.na(v)) "" else if (v < 1000) format(signif(v, 2), trim=TRUE) else
  format(round(v, -2), big.mark=",", scientific=FALSE, trim=TRUE), "")

hr("GENES WHOSE SEGMENT MEDIAN IS WITHIN ±0.1 OF Δ = 0 (% of measured genes)")
print(as.data.frame(WIDE %>% transmute(
  sp, observed=sprintf("%.1f", 100*central_med_observed),
  AAB_expected=sprintf("%.1f (%.1f-%.1f)", 100*central_med_AAB, 100*central_lo_AAB, 100*central_hi_AAB),
  ABC_expected=sprintf("%.1f (%.1f-%.1f)", 100*central_med_ABC, 100*central_lo_ABC, 100*central_hi_ABC),
  inside_AAB, below_ABC)), row.names=FALSE)
cat("\n  expected: median (5th-95th percentile) of 200 simulated genomes\n")
hr("SHARE OF SEGMENTS AT Δ = 0 (DR21f mixture model)")
print(as.data.frame(WIDE %>% transmute(
  sp, pi0=sprintf("%.2f", pi0_hat), upper_95=sprintf("%.2f", ci_high), logLR=round(logLR, 2),
  likelihood_ratio=paste0(big(ratio), "x ", ifelse(logLR < 0, "for AAB", "for ABC")))), row.names=FALSE)
write_csv(SUM %>% left_join(PI, by="sp"), "DR/out/DR21h_no_C_summary.csv")

# ---- figure ----
hr("FIGURE")
INK <- "#2C2C2A"; INK2 <- "#5F5E5A"; INK3 <- "#888780"; GRID <- "#E5E3DC"
OBS_COL <- "#5F5E5A"; AAB_COL <- "#C2C0B6"; ABC_COL <- "#7F77DD"; BAND <- "#F1EFE8"
NUM <- c("one","two","three","four","five","six","seven","eight")[length(ORD)]
NUM <- if (is.na(NUM)) as.character(length(ORD)) else NUM
SPN <- setNames(paste0("D. ", ORD), ORD)
LRL <- with(WIDE, setNames(ifelse(is.na(logLR), "",
         sprintf("ABC %s× %s likely", big(ratio), ifelse(logLR < 0, "less", "more"))), as.character(sp)))
no_C <- all(WIDE$ci_high < 1/3, na.rm=TRUE) && all(WIDE$below_ABC)
TITLE <- if (no_C) sprintf("No third subgenome in any of the %s genomes", NUM) else "Is there a third subgenome?"
THIRD <- round(100*median(WIDE$central_med_ABC))
SUBT <- paste0(sprintf("A third subgenome would sit at Δ = 0 and put about %d%% of each genome's genes in the shaded band (|Δ| < 0.1).", THIRD), "\n",
               if (all(WIDE$inside_AAB) && all(WIDE$below_ABC))
                 sprintf("In all %s, the band holds only what noise puts there without one.", NUM)
               else "Compare each observed share (dot) with what noise alone puts there (grey) and with a third subgenome (purple).")
CAP <- paste(strwrap(paste(
  "a: each measured gene placed at the median Δ of its synteny segment, in bins of 0.04.",
  "Purple line: median of 200 genomes simulated from the same segments, gene counts and per-species noise",
  "(each gene's Δ minus its segment median, resampled), with one segment in three at Δ = 0 (ABC, best fit).",
  "b: dot, observed share of genes in the band; bars, 90% of 200 simulated genomes without (AAB, grey) and with (ABC, purple)",
  "a third subgenome. Right: likelihood ratio of the best fits without and with a third subgenome (segment-median mixture model, DR21f)."),
  width=200), collapse="\n")

OBSp <- OBS %>% mutate(sp=factor(sp, ORD), pct=100*share)
ABCp <- RIB %>% filter(scenario == "ABC") %>% mutate(sp=factor(sp, ORD), pct=100*med) %>%
  group_by(sp) %>% filter(row_number() >= min(which(pct >= 0.1)), row_number() <= max(which(pct >= 0.1))) %>%
  ungroup()                                      # drop the empty tails so the line does not trace the axis
TOPV <- max(OBSp$pct, ABCp$pct); YB <- pretty(c(0, TOPV), n=2); YB <- YB[YB <= TOPV]
TH <- theme_minimal(base_size=11) + theme(
  plot.title=element_text(size=11.5, face="bold", colour=INK, margin=margin(b=8)),
  plot.title.position="plot",
  axis.title.x=element_text(size=10, colour=INK2, margin=margin(t=6)),
  axis.text=element_text(size=9, colour=INK2),
  panel.grid=element_blank(), panel.spacing.y=unit(12, "pt"),
  strip.background=element_blank(), plot.margin=margin(4, 12, 4, 8))

pA <- ggplot() +
  annotate("rect", xmin=-0.1, xmax=0.1, ymin=-Inf, ymax=Inf, fill=BAND) +
  geom_hline(yintercept=0, colour="#D3D1C7", linewidth=0.3) +
  geom_col(data=OBSp, aes(mid, pct), width=0.034, fill=OBS_COL) +
  geom_line(data=ABCp, aes(mid, pct), colour=ABC_COL, linewidth=0.9, lineend="round") +
  facet_grid(sp ~ ., switch="y", labeller=as_labeller(SPN)) +
  scale_x_continuous(breaks=c(-0.6, -0.3, 0, 0.3, 0.6)) +
  scale_y_continuous(breaks=YB, labels=function(b) paste0(b, "%")) +
  coord_cartesian(xlim=c(-0.7, 0.7), ylim=c(0, TOPV*1.06), expand=FALSE) +
  labs(title="a   Where each measured gene sits", x="median Δ of the gene's segment   (A < 0 < B)", y=NULL) +
  TH + theme(strip.placement="outside",
             strip.text.y.left=element_text(angle=0, hjust=1, face="italic", size=11, colour=INK, margin=margin(r=8)))

RNG <- SUM %>% filter(scenario %in% c("AAB","ABC")) %>% mutate(sp=factor(sp, ORD))
OBC <- SUM %>% filter(scenario == "observed") %>% mutate(sp=factor(sp, ORD))
LAB_SP <- as.character(WIDE$sp[which.max(WIDE$central_hi_AAB - WIDE$central_lo_AAB)])  # row with room for labels
LB <- bind_rows(
  RNG %>% filter(sp == LAB_SP) %>% transmute(sp, x=100*central_lo, y=0.38, lab=scenario, hj=0, vj=0),
  OBC %>% filter(sp == LAB_SP) %>% transmute(sp, x=100*central_med, y=-0.38, lab="observed", hj=0.5, vj=1))
XMAX <- max(60, 10*ceiling(10*max(RNG$central_hi)))
pB <- ggplot() +
  geom_segment(data=RNG, aes(x=100*central_lo, xend=100*central_hi, y=0, yend=0, colour=scenario),
               linewidth=3.4, lineend="round") +
  geom_point(data=OBC, aes(100*central_med, 0), shape=21, size=3.3, fill=INK, colour="white", stroke=0.9) +
  geom_text(data=LB, aes(x, y, label=lab, hjust=hj, vjust=vj), size=3.2, colour=INK2) +
  scale_colour_manual(values=c(AAB=AAB_COL, ABC=ABC_COL), guide="none") +
  facet_grid(sp ~ ., labeller=as_labeller(LRL)) +
  scale_x_continuous(limits=c(0, XMAX), breaks=seq(0, XMAX, 20), labels=function(b) paste0(b, "%"),
                     expand=expansion(mult=c(0.03, 0.03))) +
  scale_y_continuous(limits=c(-1, 1), breaks=NULL) +
  labs(title="b   How many genes sit in the band", x="observed vs expected (90% of simulated genomes)", y=NULL) +
  TH + theme(panel.grid.major.x=element_line(colour=GRID, linewidth=0.3),
             strip.text.y.right=element_text(angle=0, hjust=0, size=9, colour=INK2, margin=margin(l=8)))

draw_key <- function() {
  items <- list(c(OBS_COL, "observed"),
                c(ABC_COL, "expected with a third subgenome at Δ = 0 (ABC)"),
                c(AAB_COL, "expected without one (AAB)"))
  x <- unit(0.18, "in")
  for (it in items) {
    grid.roundrect(x, unit(0.5, "npc"), width=unit(0.24, "in"), height=unit(0.12, "in"), r=unit(0.03, "in"),
                   just=c("left", "centre"), gp=gpar(fill=it[1], col=NA))
    tg <- textGrob(it[2], x + unit(0.32, "in"), unit(0.5, "npc"), just=c("left", "centre"), gp=gpar(fontsize=10, col=INK))
    grid.draw(tg); x <- x + unit(0.32, "in") + grobWidth(tg) + unit(0.4, "in")
  }
}
draw <- function() {
  grid.newpage()
  pushViewport(viewport(layout=grid.layout(5, 2,
    heights=unit(c(0.5, 0.5, 0.36, 1, 0.68), c("in", "in", "in", "null", "in")),
    widths=unit(c(0.6, 0.4), "null"))))
  at <- function(r, c) viewport(layout.pos.row=r, layout.pos.col=c)
  grid.text(TITLE, unit(0.18, "in"), unit(0.1, "in"), just=c("left", "bottom"),
            gp=gpar(fontsize=15, fontface="bold", col=INK), vp=at(1, 1:2))
  grid.text(SUBT, unit(0.18, "in"), unit(1, "npc") - unit(0.04, "in"), just=c("left", "top"),
            gp=gpar(fontsize=10.5, col=INK2, lineheight=1.15), vp=at(2, 1:2))
  pushViewport(at(3, 1:2)); draw_key(); popViewport()
  print(pA, vp=at(4, 1)); print(pB, vp=at(4, 2))
  grid.text(CAP, unit(0.18, "in"), unit(1, "npc") - unit(0.1, "in"), just=c("left", "top"),
            gp=gpar(fontsize=8.5, col=INK3, lineheight=1.15), vp=at(5, 1:2))
  popViewport()
}
dir.create("DR/fig", showWarnings=FALSE)
W <- 11; H <- 7.8
if (capabilities("cairo")) png("DR/fig/DR21h_no_C.png", width=W, height=H, units="in", res=200, type="cairo") else
  png("DR/fig/DR21h_no_C.png", width=W, height=H, units="in", res=200)
draw(); invisible(dev.off())
if (capabilities("cairo")) cairo_pdf("DR/fig/DR21h_no_C.pdf", width=W, height=H) else
  pdf("DR/fig/DR21h_no_C.pdf", width=W, height=H)
draw(); invisible(dev.off())
cat(sprintf("  title: %s\n  label row in b: %s\n  wrote DR/fig/DR21h_no_C.png / .pdf, DR/out/DR21h_no_C_summary.csv\n", TITLE, LAB_SP))
