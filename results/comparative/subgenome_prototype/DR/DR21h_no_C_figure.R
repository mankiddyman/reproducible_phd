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
#   bars   observed: each measured gene placed at the median Δ of its segment
#   lines  what the same genome would look like under each hypothesis:
#          purple, solid  AAB, every segment at the A or the B level
#          black, dashed  ABC, one segment in three at Δ = 0
#   Each line is the same genome re-simulated 200 times (same segments, same
#   gene counts, same gene-to-gene noise; segment levels fitted under each
#   hypothesis), median per bin. The reader only has to compare the bars with
#   two lines. The formal numbers (π0, likelihood ratio) are printed below and
#   saved to the CSV, for the text.
#   Colours: blue data, purple AAB (supported), black dashed ABC (rejected).
#   Green and orange are kept for A and B, as in every other figure.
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

# ---- numbers (for the text; not on the figure) ----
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

# ---- figure: blue bars = observed, purple line = AAB, black dashed line = ABC ----
hr("FIGURE")
INK <- "#2C2C2A"; INK2 <- "#5F5E5A"; INK3 <- "#888780"
OBS_COL <- "#85B7EB"                             # light blue, so both lines read on top of the bars
AAB_COL <- "#534AB7"; ABC_COL <- "#2C2C2A"
NUM <- c("one","two","three","four","five","six","seven","eight")[length(ORD)]
NUM <- if (is.na(NUM)) as.character(length(ORD)) else NUM
SPN <- setNames(paste0("D. ", ORD), ORD)
no_C <- all(WIDE$ci_high < 1/3, na.rm=TRUE) && all(WIDE$below_ABC)
TITLE <- if (no_C) sprintf("No third subgenome in any of the %s genomes", NUM) else "Is there a third subgenome?"
THIRD <- round(100*median(WIDE$central_med_ABC))
SUBT <- paste0(sprintf("A third subgenome (ABC) would put about %d%% of each genome's genes within 0.1 of Δ = 0: the dashed peak.", THIRD), "\n",
               if (all(WIDE$inside_AAB) && all(WIDE$below_ABC))
                 sprintf("In all %s genomes the bars follow the purple AAB line instead: the middle holds only what noise puts there.", NUM)
               else "Compare the bars with the two lines.")
CAP <- paste(strwrap(paste(
  "Bars: each measured gene placed at the median Δ of its synteny segment (bins of 0.04).",
  "Lines: the same genome re-simulated 200 times with its own segments, gene counts and gene-to-gene noise,",
  "every segment at the A or B level (AAB) or one segment in three at Δ = 0 (ABC); median per bin."),
  width=160), collapse="\n")

OBSp <- OBS %>% mutate(sp=factor(sp, ORD), pct=100*share)
EXPp <- RIB %>% mutate(sp=factor(sp, ORD), scenario=factor(scenario, c("ABC", "AAB")), pct=100*med) %>%   # AAB drawn on top
  group_by(sp, scenario) %>%
  filter(row_number() >= min(which(pct >= 0.1)), row_number() <= max(which(pct >= 0.1))) %>%
  ungroup()                                      # drop the empty tails so the lines do not trace the axis
TOPV <- max(OBSp$pct, EXPp$pct); YB <- pretty(c(0, TOPV), n=2); YB <- YB[YB <= TOPV]

p <- ggplot() +
  geom_hline(yintercept=0, colour="#D3D1C7", linewidth=0.3) +
  geom_col(data=OBSp, aes(mid, pct), width=0.034, fill=OBS_COL) +
  geom_line(data=EXPp, aes(mid, pct, colour=scenario, linetype=scenario, linewidth=scenario)) +
  scale_colour_manual(values=c(AAB=AAB_COL, ABC=ABC_COL), guide="none") +
  scale_linetype_manual(values=c(AAB="solid", ABC="22"), guide="none") +
  scale_linewidth_manual(values=c(AAB=1.0, ABC=0.7), guide="none") +
  facet_grid(sp ~ ., switch="y", labeller=as_labeller(SPN)) +
  scale_x_continuous(breaks=c(-0.6, -0.3, 0, 0.3, 0.6)) +
  scale_y_continuous(breaks=YB, labels=function(b) paste0(b, "%")) +
  coord_cartesian(xlim=c(-0.7, 0.7), ylim=c(0, TOPV*1.06), expand=FALSE) +
  labs(x="median Δ of the gene's segment   (A < 0 < B)", y=NULL) +
  theme_minimal(base_size=11) +
  theme(axis.title.x=element_text(size=10, colour=INK2, margin=margin(t=6)),
        axis.text=element_text(size=9, colour=INK2),
        panel.grid=element_blank(), panel.spacing.y=unit(12, "pt"),
        strip.background=element_blank(), strip.placement="outside",
        strip.text.y.left=element_text(angle=0, hjust=1, face="italic", size=11, colour=INK, margin=margin(r=8)),
        plot.margin=margin(4, 16, 4, 8))

draw_key <- function() {
  items <- list(list("bar",  OBS_COL, "observed", 1, 0),
                list("line", AAB_COL, "expected if AAB", 1, 2.8),
                list("line", ABC_COL, "expected if ABC (a third subgenome at Δ = 0)", "22", 2.0))
  x <- unit(0.18, "in"); y <- unit(0.5, "npc")
  for (it in items) {
    if (it[[1]] == "bar") {
      grid.roundrect(x, y, width=unit(0.26, "in"), height=unit(0.13, "in"), r=unit(0.02, "in"),
                     just=c("left", "centre"), gp=gpar(fill=it[[2]], col=NA))
    } else {
      grid.segments(x, y, x + unit(0.3, "in"), y, gp=gpar(col=it[[2]], lty=it[[4]], lwd=it[[5]], lineend="butt"))
    }
    tg <- textGrob(it[[3]], x + unit(0.34, "in"), y, just=c("left", "centre"), gp=gpar(fontsize=10, col=INK))
    grid.draw(tg); x <- x + unit(0.34, "in") + grobWidth(tg) + unit(0.38, "in")
  }
}
draw <- function() {
  grid.newpage()
  pushViewport(viewport(layout=grid.layout(5, 1,
    heights=unit(c(0.5, 0.52, 0.36, 1, 0.62), c("in", "in", "in", "null", "in")))))
  at <- function(r) viewport(layout.pos.row=r, layout.pos.col=1)
  grid.text(TITLE, unit(0.18, "in"), unit(0.1, "in"), just=c("left", "bottom"),
            gp=gpar(fontsize=15, fontface="bold", col=INK), vp=at(1))
  grid.text(SUBT, unit(0.18, "in"), unit(1, "npc") - unit(0.04, "in"), just=c("left", "top"),
            gp=gpar(fontsize=10.5, col=INK2, lineheight=1.15), vp=at(2))
  pushViewport(at(3)); draw_key(); popViewport()
  print(p, vp=at(4))
  grid.text(CAP, unit(0.18, "in"), unit(1, "npc") - unit(0.1, "in"), just=c("left", "top"),
            gp=gpar(fontsize=8.5, col=INK3, lineheight=1.15), vp=at(5))
  popViewport()
}
dir.create("DR/fig", showWarnings=FALSE)
W <- 9; H <- 8.6
if (capabilities("cairo")) png("DR/fig/DR21h_no_C.png", width=W, height=H, units="in", res=200, type="cairo") else
  png("DR/fig/DR21h_no_C.png", width=W, height=H, units="in", res=200)
draw(); invisible(dev.off())
if (capabilities("cairo")) cairo_pdf("DR/fig/DR21h_no_C.pdf", width=W, height=H) else
  pdf("DR/fig/DR21h_no_C.pdf", width=W, height=H)
draw(); invisible(dev.off())
cat(sprintf("  title: %s\n  wrote DR/fig/DR21h_no_C.png / .pdf, DR/out/DR21h_no_C_summary.csv\n", TITLE))
