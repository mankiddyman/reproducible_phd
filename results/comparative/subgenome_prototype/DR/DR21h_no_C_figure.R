#!/usr/bin/env Rscript
# ============================================================================
# DR21h — one figure: is there a third subgenome anywhere?
#
# A third subgenome C that branched off at or below the A/B split would put
# about a third of each genome's segments at Δ = 0. Each panel shows where
# the measured genes actually sit (bars, by the median Δ of their segment),
# against 200 genomes simulated from the same segments -- same gene counts,
# same empirical per-gene noise -- under the best-fitting AAB model (π0 = 0)
# and the best-fitting model with one subgenome in three at Δ = 0 (π0 = 1/3).
# Uses Δ only: no A/B labels.
#
# IN   DR/out/DR02_gene_delta.csv, DR/out/DR02_segments.csv,
#      DR/out/DR21f_pi0.csv (likelihood profile from DR21f)
# OUT  DR/out/DR21h_no_C_summary.csv
# FIG  DR/fig/DR21h_no_C.png, DR/fig/DR21h_no_C.pdf
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(ggplot2)
})
setwd(Sys.getenv("SUBG_BASE", getwd()))
set.seed(1)
NB <- 1000; R <- 200
BR <- round(seq(-0.70, 0.70, by=0.04), 2); MID <- head(BR, -1) + 0.02
CENTRAL <- abs(MID) <= 0.081            # bins covering |Δ| < 0.1
hr <- function(t) cat(sprintf("\n%s\n%s\n%s\n", strrep("=",70), t, strrep("=",70)))

G  <- read_csv("DR/out/DR02_gene_delta.csv", show_col_types=FALSE)
SS <- read_csv("DR/out/DR02_segments.csv", show_col_types=FALSE) %>%
      filter(label %in% c("A","B","ambiguous"))
GS <- G %>% mutate(mb=mid/1e6) %>%
  inner_join(SS %>% select(genome, region, chr, segment, mb_lo, mb_hi),
             by=c("genome","region","chr"), relationship="many-to-many") %>%
  filter(mb >= mb_lo, mb <= mb_hi) %>%
  mutate(sp=sub("^Drosera_", "", genome)) %>%
  group_by(segment) %>% mutate(res=delta - median(delta)) %>% ungroup()
SEG <- GS %>% group_by(sp, segment) %>% summarise(n=n(), med=median(delta), .groups="drop")
PROF <- read_csv("DR/out/DR21f_pi0.csv", show_col_types=FALSE)

whist <- function(x, w) {
  b <- cut(pmin(pmax(x, -0.6999), 0.6999), BR, include.lowest=TRUE)
  h <- tapply(w, b, sum); h[is.na(h)] <- 0
  as.numeric(h)/sum(w)
}
nll <- function(par, m, s, pi0) {
  rho <- plogis(par[1]); muA <- exp(par[2]); muB <- exp(par[3]); tau <- exp(par[4])
  sd1 <- sqrt(s^2 + tau^2)
  L <- pi0*dnorm(m, 0, s) +
       (1 - pi0)*(rho*dnorm(m, -muA, sd1) + (1 - rho)*dnorm(m, muB, sd1))
  -sum(log(pmax(L, 1e-300)))
}
fit <- function(m, s, pi0)
  optim(c(qlogis(0.6), log(0.25), log(0.22), log(0.05)), nll, m=m, s=s, pi0=pi0,
        control=list(maxit=5000))$par
simulate <- function(d, NM, pi0, par) {
  rho <- plogis(par[1]); muA <- exp(par[2]); muB <- exp(par[3]); tau <- exp(par[4])
  k <- nrow(d)
  t(vapply(seq_len(R), function(r) {
    comp <- sample(c("C","A","B"), k, replace=TRUE,
                   prob=c(pi0, (1 - pi0)*rho, (1 - pi0)*(1 - rho)))
    ctr <- ifelse(comp == "C", 0, ifelse(comp == "A", -muA, muB) + rnorm(k, 0, tau))
    noise <- vapply(seq_len(k), function(i) sample(NM[[i]], 1), numeric(1))
    whist(ctr + noise, d$n)
  }, numeric(length(MID))))
}

hr("SIMULATING AAB AND ABC GENOMES FROM EACH SPECIES' OWN SEGMENTS")
RIB <- list(); OBS <- list(); SUM <- list()
for (s_ in sort(unique(SEG$sp))) {
  d <- SEG %>% filter(sp == s_)
  pool <- GS$res[GS$sp == s_]
  NM <- lapply(d$n, function(n) replicate(NB, median(sample(pool, n, replace=TRUE))))
  sdv <- vapply(NM, sd, numeric(1))
  for (sc in c("AAB", "ABC")) {
    p0 <- if (sc == "AAB") 0 else 1/3
    sims <- simulate(d, NM, p0, fit(d$med, sdv, p0))
    RIB[[paste(s_, sc)]] <- tibble(sp=s_, scenario=sc, mid=MID,
      lo=apply(sims, 2, quantile, 0.05), med=apply(sims, 2, median),
      hi=apply(sims, 2, quantile, 0.95))
    cs <- rowSums(sims[, CENTRAL, drop=FALSE])
    SUM[[paste(s_, sc)]] <- tibble(sp=s_, scenario=sc, central_med=median(cs),
      central_lo=unname(quantile(cs, 0.05)), central_hi=unname(quantile(cs, 0.95)))
  }
  ob <- whist(d$med, d$n)
  OBS[[s_]] <- tibble(sp=s_, mid=MID, share=ob)
  SUM[[paste(s_, "obs")]] <- tibble(sp=s_, scenario="observed",
    central_med=sum(ob[CENTRAL]), central_lo=NA_real_, central_hi=NA_real_)
  cat(sprintf("  %s done (%d segments)\n", s_, nrow(d)))
}
RIB <- bind_rows(RIB); OBS <- bind_rows(OBS); SUM <- bind_rows(SUM)
PI <- PROF %>% group_by(sp) %>%
  summarise(pi0_hat=pi0[which.min(nll)], ci_high=max(pi0[dev <= 3.84]),
            logLR=nll[pi0 == 0] - nll[abs(pi0 - 1/3) < 1e-9], .groups="drop")

hr("SHARE OF MEASURED GENES WITHIN ±0.1 OF ZERO (%)")
print(as.data.frame(SUM %>% mutate(across(starts_with("central"), ~round(100*.x, 1)))),
      row.names=FALSE)
print(as.data.frame(PI %>% mutate(across(c(pi0_hat, ci_high, logLR), ~round(.x, 2)))),
      row.names=FALSE)
write_csv(SUM %>% left_join(PI, by="sp"), "DR/out/DR21h_no_C_summary.csv")

FL <- c()
for (s_ in sort(unique(SEG$sp))) {
  v <- function(sc, col) 100*SUM[[col]][SUM$sp == s_ & SUM$scenario == sc]
  pr <- PI[PI$sp == s_, ]
  FL[s_] <- sprintf(paste0("%s\nwithin ±0.1 of zero: observed %.0f%%\n",
                           "expected: AAB %.0f%% (%.0f–%.0f), ABC %.0f%% (%.0f–%.0f)\n",
                           "π0 = %.2f (upper 95%% %.2f); ABC %s× less likely"),
    s_, v("observed", "central_med"),
    v("AAB", "central_med"), v("AAB", "central_lo"), v("AAB", "central_hi"),
    v("ABC", "central_med"), v("ABC", "central_lo"), v("ABC", "central_hi"),
    pr$pi0_hat, pr$ci_high, format(round(exp(-pr$logLR), -2), big.mark=","))
}
SC  <- c(AAB="#1D9E75", ABC="#D85A30")
LAB <- c(AAB="AAB (best fit)", ABC="one subgenome in three at Δ = 0 (best fit)")
p <- ggplot() +
  annotate("rect", xmin=-0.1, xmax=0.1, ymin=-Inf, ymax=Inf, fill="grey93") +
  geom_col(data=OBS, aes(mid, share), width=0.036, fill="grey25") +
  geom_ribbon(data=RIB, aes(mid, ymin=lo, ymax=hi, fill=scenario), alpha=0.3) +
  geom_line(data=RIB, aes(mid, med, colour=scenario), linewidth=0.7) +
  scale_fill_manual(values=SC, labels=LAB) + scale_colour_manual(values=SC, labels=LAB) +
  facet_wrap(~sp, nrow=1, labeller=as_labeller(FL)) +
  coord_cartesian(xlim=c(-0.7, 0.7)) +
  labs(x="median Δ of the segment a gene sits on", y="share of measured genes",
       fill="expected if", colour="expected if",
       title="No third subgenome: the middle of the Δ distribution is empty in all five genomes",
       subtitle=paste0("Bars: measured genes by the median Δ of their segment. Ribbons: 90% range of 200 genomes simulated from the same segments (same gene counts, same noise).\n",
                       "A subgenome sitting at Δ = 0 would fill the grey band. Uses Δ only, no A/B labels.")) +
  theme_bw(11) +
  theme(legend.position="top", strip.text=element_text(size=7.5, hjust=0))
ggsave("DR/fig/DR21h_no_C.png", p, width=17, height=5.2, dpi=200)
ggsave("DR/fig/DR21h_no_C.pdf", p, width=17, height=5.2)
cat("\n  wrote DR/fig/DR21h_no_C.{png,pdf}\n")
