#!/usr/bin/env Rscript
# ============================================================================
# DR24 -- where is zero? Four places to measure Delta from, on the same genes
#
# Delta is the point where a gene's branch leaves the path between Dio_A and
# Dio_B. Zero should be the A/B split itself. The middle of the path is only the
# A/B split if Dio_A and Dio_B changed equally fast since then.
#
#   middle      the middle of the path, one correction for all loci (as now)
#   Nepenthes   the point where Nepenthes' branch leaves the path. True zero at
#               that locus, but only loci with a Nepenthes gene have it
#   Nep/middle  Nepenthes where there is one, the middle elsewhere
#   own zero    every copy at a locus is measured against the same two Dionaea
#               genes, so a fast (or badly predicted) Dionaea copy moves all of
#               them the same way. That common shift, read from the copies of
#               the OTHER species (and Nepenthes), is subtracted. No A/B label
#               goes in, and a species never helps to set its own zero.
#
# 1  DOES ZERO MOVE?  at one locus, A copies and B copies are different genes.
#    If the middle were right everywhere, their errors would be unrelated. If
#    zero moves, both miss their usual place in the same direction.
# 2  WHICH ZERO IS BEST?
#    neighbours   rank correlation between neighbouring genes (different loci);
#                 uses no label and no segment
#    pieces       every big segment cut into pieces of 5, 10, 20 neighbouring
#                 genes: % of pieces that give the segment's label (only
#                 segments where yn00 and the trees agree on the label)
#    A piece is called by the median of its genes, or by their mean with no gene
#    counting for more than 0.5, whichever serves that way of measuring better.
#
# IN   DR/out/DR23_tree_delta.csv, DR/out/DR23_segments.csv, DR/out/DR02_segments.csv
# OUT  DR/out/DR24_zero.csv, DR/out/DR24_gene_delta.csv
# FIG  DR/fig/DR24_zero.png
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({library(dplyr); library(readr); library(tidyr); library(ggplot2)})
setwd(Sys.getenv("SUBG_BASE", getwd())); options(width=150)
hr <- function(t) cat(sprintf("\n%s\n%s\n%s\n", strrep("=",70), t, strrep("=",70)))
med <- function(x) median(x, na.rm=TRUE)
rho <- function(a, b) cor(a, b, method="spearman", use="complete.obs")

D  <- read_csv("DR/out/DR23_tree_delta.csv", col_types=cols(.default="d", locus="c", genome="c",
                                                            tip="c", chr="c", region="c"))
NE <- D %>% filter(genome=="Nepenthes_gracilis")
SEG <- read_csv("DR/out/DR02_segments.csv", show_col_types=FALSE) %>%
  select(genome, region, chr, segment, label, mb_lo, mb_hi)
AG <- read_csv("DR/out/DR23_segments.csv", show_col_types=FALSE) %>% transmute(segment, agree=label==tree_label)
C <- D %>% filter(genome!="Nepenthes_gracilis") %>% mutate(mb=mid/1e6) %>%
  filter(!is.na(now), !is.na(tree), !is.na(tree3)) %>%
  inner_join(SEG, by=c("genome","region","chr"), relationship="many-to-many") %>%
  filter(mb >= mb_lo-1e-6, mb <= mb_hi+1e-6) %>%
  group_by(locus, tip) %>% slice(1) %>% ungroup() %>%
  left_join(AG, by="segment") %>% add_count(segment, name="nseg") %>% arrange(genome, chr, mb)
sgn <- ifelse(C$label=="A", -1, ifelse(C$label=="B", 1, NA))
nb  <- which(C$chr[-1]==C$chr[-nrow(C)] & C$genome[-1]==C$genome[-nrow(C)] & C$locus[-1]!=C$locus[-nrow(C)])
hn  <- !is.na(C$nep_tree) & !is.na(C$nep_tree3)
cat(sprintf("  %d Drosera genes at %d loci | %d genes at %d loci with Nepenthes\n",
            nrow(C), n_distinct(C$locus), sum(hn), n_distinct(C$locus[hn])))

# the own zero: other species' copies at the locus, each corrected for its segment's level, plus Nepenthes
own_zero <- function(y, nep) {
  s <- tapply(y, C$segment, med); L <- split(seq_along(y), C$locus); z <- rep(0, length(y))
  nl <- nep[match(names(L), names(nep))]
  for (it in 1:6) {
    r <- y - s[C$segment]
    zl <- vapply(L, function(i) med(r[i]), 0)
    k  <- tapply(nl - zl, C$region[vapply(L, `[`, 0L, 1L)], med)          # Nepenthes fixes the level per region
    k[is.na(k)] <- 0; r <- r + k[C$region]
    for (j in seq_along(L)) { i <- L[[j]]; g <- C$genome[i]
      for (u in unique(g)) { v <- c(r[i[g!=u]], nl[[j]]); v <- v[!is.na(v)]
        z[i[g==u]] <- if (length(v) >= 2) median(v) else if (length(v)) v/2 else 0 } }
    s <- tapply(y - z, C$segment, med)
  }
  z
}

hr("1. DOES ZERO MOVE FROM LOCUS TO LOCUS?")
cat("  Error of a gene = its Delta minus its segment's median, small trees, zero in the middle.\n\n")
err <- function(y) y - ave(y, C$segment, FUN=med)
E <- list(`all sites`=err(C$tree), `third positions`=err(C$tree3), yn00=err(C$now))
LE <- lapply(E, function(e) tibble(locus=C$locus, e, s=sgn) %>% filter(!is.na(s)) %>% group_by(locus, s) %>%
  summarise(e=median(e), .groups="drop") %>% pivot_wider(names_from=s, values_from=e) %>%
  transmute(locus, A=`-1`, B=`1`) %>% filter(!is.na(A), !is.na(B)))
npv <- list(`all sites`=setNames(NE$tree, NE$locus), `third positions`=setNames(NE$tree3, NE$locus), yn00=setNames(NE$now, NE$locus))
cat("  rank correlation at the same locus (0 = the middle is right everywhere, 1 = all of the error is zero moving)\n")
print(data.frame(` `=names(E), `A copies with B copies`=vapply(LE, function(d) round(rho(d$A, d$B),2), 0),
  `A copies with Nepenthes`=mapply(function(d, n) round(rho(d$A, n[d$locus]),2), LE, npv),
  `B copies with Nepenthes`=mapply(function(d, n) round(rho(d$B, n[d$locus]),2), LE, npv),
  loci=vapply(LE, nrow, 0L), check.names=FALSE), row.names=FALSE)
far <- hn & abs(C$tree) > .7; e1 <- sign(C$tree)
cat(sprintf("\n  genes near an end of the path, |Delta| > 0.7: %.1f%%. Where the locus has Nepenthes, Nepenthes is\n", 100*mean(abs(C$tree) > .7)))
cat(sprintf("  beyond 0.5 at the same end in %.0f%% of them, at the other end in %.0f%%.\n",
            100*mean(C$nep_tree[far]*e1[far] > .5), 100*mean(C$nep_tree[far]*e1[far] < -.5)))
cat("\n  Nepenthes' median per Dionaea chromosome pair (should be 0; +- 2 SE):\n")
print(as.data.frame(NE %>% filter(!is.na(tree3)) %>% group_by(region) %>% summarise(loci=n(),
  all_sites=sprintf("%+.2f +- %.2f", median(tree), 2*1.25*mad(tree)/sqrt(n())),
  third=sprintf("%+.2f +- %.2f", median(tree3), 2*1.25*mad(tree3)/sqrt(n())), .groups="drop")), row.names=FALSE)

hr("2. WHICH ZERO IS BEST?")
mk <- function(y, nepcol, nepl, tag) { nl <- setNames(nepl, NE$locus); m <- y - med(nepl); n <- y - nepcol
  setNames(list(m, n, ifelse(is.na(n), m, n), y - own_zero(y, nl)), paste0(tag, c(", middle",", Nepenthes",", Nep/middle",", own zero"))) }
W <- c(list(`yn00, middle (now)`=C$now - med(NE$now)), mk(C$tree, C$nep_tree, NE$tree, "all sites"),
       mk(C$tree3, C$nep_tree3, NE$tree3, "third positions"))
neigh <- function(x, i) { y <- x - ave(x, C$genome, C$region, FUN=med); rho(y[i], y[i+1]) }
use <- which(C$label %in% c("A","B") & C$agree %in% TRUE & C$nseg >= 40)
pieces <- lapply(c(5,10,20), function(n) unlist(lapply(split(use, C$segment[use]), function(i)
  split(i, ceiling(seq_along(i)/n))[seq_len(length(i) %/% n)]), recursive=FALSE))
CALL <- list(median=median, mean=function(v) mean(pmax(pmin(v,.5),-.5)))
right <- function(x, P, f) 100*mean(vapply(P, function(i) { v <- x[i]; v <- v[!is.na(v)]
  m <- if (length(v)) f(v) else 0; if (m==0) .5 else as.numeric(sign(m)==sgn[i[1]]) }, 0))
both <- nb[hn[nb] & hn[nb+1]]
R <- bind_rows(lapply(names(W), function(w) { x <- W[[w]]
  f <- names(which.max(vapply(CALL, function(g) right(x, pieces[[1]], g), 0))); if (!length(f)) f <- "median"
  tibble(way=w, genes=sum(!is.na(x)), neighbours=neigh(x, nb), neighbours_nep_loci=neigh(x, both),
         p5=right(x, pieces[[1]], CALL[[f]]), p10=right(x, pieces[[2]], CALL[[f]]), p20=right(x, pieces[[3]], CALL[[f]]), by=f) }))
cat(sprintf("  %d segments of 40 or more genes, cut into %d / %d / %d pieces\n\n", n_distinct(C$segment[use]),
            length(pieces[[1]]), length(pieces[[2]]), length(pieces[[3]])))
print(as.data.frame(R %>% mutate(across(starts_with("neigh"), ~sprintf("%.2f", .x)), across(c(p5,p10,p20), ~sprintf("%.1f", .x))) %>%
  rename(`neighbours agree`=neighbours, `same, Nep loci only`=neighbours_nep_loci,
         `5 genes, %`=p5, `10 genes, %`=p10, `20 genes, %`=p20, `called by`=by)), row.names=FALSE)
cat(sprintf("\n  neighbour pairs: %d, of which %d with Nepenthes at both; chance is within +-%.2f and +-%.2f\n",
            length(nb), length(both), 2/sqrt(length(nb)), 2/sqrt(length(both))))
write_csv(R, "DR/out/DR24_zero.csv")
write_csv(bind_cols(C %>% select(locus, genome, tip, chr, mid, region, segment, label), as_tibble(W)), "DR/out/DR24_gene_delta.csv")

hr("3. FIGURE")
COL <- c(A="#1D9E75", B="#D85A30", other="grey60")
nz <- setNames(R$neighbours, R$way); bs <- if (nz[["all sites, own zero"]] >= nz[["third positions, own zero"]]) "all sites" else "third positions"
cat(sprintf("  small trees shown with %s (neighbours agree best with the own zero)\n", bs))
FM <- setNames(c("now: yn00, zero = middle", "small trees, zero = middle", "small trees, zero = Nepenthes", "small trees, own zero per locus"),
               c("yn00, middle (now)", paste0(bs, c(", middle", ", Nepenthes", ", own zero"))))
pick <- C %>% filter(label %in% c("A","B"), nseg>=20) %>% count(genome, chr, label) %>%
  pivot_wider(names_from=label, values_from=n, values_fill=0) %>% mutate(k=pmin(A,B)) %>% slice_max(k, n=1, with_ties=FALSE)
k <- C$genome==pick$genome & C$chr==pick$chr
one <- bind_rows(lapply(names(FM), function(w) tibble(m=FM[[w]], mb=C$mb[k], d=W[[w]][k], segment=C$segment[k],
  lab=ifelse(C$label[k] %in% c("A","B"), C$label[k], "other")))) %>% filter(!is.na(d)) %>%
  mutate(m=factor(m, levels=FM), d=pmax(pmin(d,1.5),-1.5))
MED <- one %>% filter(lab!="other") %>% group_by(m, segment, lab) %>% summarise(x=min(mb), xend=max(mb), y=median(d), .groups="drop")
TH <- theme_minimal(11) + theme(legend.position="top", panel.grid.minor=element_blank(),
  strip.text.y=element_text(angle=0, hjust=0), plot.title=element_text(size=12), plot.subtitle=element_text(size=9.5, colour="grey35"))
q <- LE[[bs]]
p1 <- ggplot(q, aes(A, B)) + geom_hline(yintercept=0, colour="grey60") + geom_vline(xintercept=0, colour="grey60") +
  geom_point(size=1.2, alpha=.4, colour="#534AB7") + coord_equal(xlim=c(-1.3,1.3), ylim=c(-1.3,1.3)) +
  labs(title="Does zero move?", subtitle=sprintf("One dot per locus. If zero stayed in the middle: a round cloud.\nIf it moves: a rising diagonal. Rank correlation %.2f", rho(q$A, q$B)),
       x="A copies: distance from their usual place", y="B copies: distance from their usual place") + TH
p2 <- ggplot(one, aes(mb, d, colour=lab)) + geom_hline(yintercept=0, colour="grey60") + geom_point(size=1, alpha=.7) +
  geom_segment(data=MED, aes(x=x, xend=xend, y=y, yend=y), linewidth=1.1) + facet_grid(m ~ .) +
  scale_colour_manual(values=COL, name="segment now") + coord_cartesian(ylim=c(-1.5,1.5)) +
  labs(title=sprintf("One chromosome: %s %s", sub("Drosera_","D. ",pick$genome), pick$chr), x="Mb", y=expression(Delta)) + TH
g <- gtable::gtable(widths=unit(c(1,1.75),"null"), heights=unit(1,"null"))
g <- gtable::gtable_add_grob(g, list(ggplotGrob(p1), ggplotGrob(p2)), t=1, l=1:2)
ggsave("DR/fig/DR24_zero.png", g, width=14, height=8.4, dpi=170, bg="white")
cat("  wrote DR/fig/DR24_zero.png\n")

hr("4. IN SHORT")
v <- function(w, col) R[[col]][R$way==w]; o <- paste0(bs, c(", middle", ", Nepenthes", ", own zero"))
cat(sprintf("  does zero move?          %.2f   (0 = no, 1 = all of the error is zero moving)\n", rho(q$A, q$B)))
cat(sprintf("  %-24s %8s %14s %14s %14s\n", "", "yn00 now", "trees, middle", "Nepenthes only", "own zero"))
for (r in list(c("neighbours agree","neighbours","%.2f"), c("5 genes give the label","p5","%.0f%%"), c("10 genes give the label","p10","%.0f%%")))
  cat(sprintf("  %-24s %8s %14s %14s %14s\n", r[1], sprintf(r[3], v("yn00, middle (now)", r[2])), sprintf(r[3], v(o[1], r[2])),
              sprintf(r[3], v(o[2], r[2])), sprintf(r[3], v(o[3], r[2]))))
