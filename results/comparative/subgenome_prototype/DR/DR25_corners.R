#!/usr/bin/env Rscript
# ============================================================================
# DR25 -- the loci in the corners of DR24's left panel: are their two Dionaea
#         genes older duplicates than A and B?
#
# If a gene had already been duplicated long before the A/B split, and Dionaea
# kept one old copy on its A and the other on its B chromosome, then Dio_A and
# Dio_B at that locus are not each other's A/B partner. They must be far more
# different from each other than at a normal locus.
#
# 1  dS between Dio_A and Dio_B in the main cloud and in each corner
# 2  does it help to leave out loci above an upper limit of that dS?
#    (own zero, small trees, all sites; same pieces of 5 and 10 genes as DR24)
#
# IN   DR/DR24_zero.R (its data and its own_zero), DR/out/DR02_gene_delta.csv
# OUT  DR/out/DR25_corners.csv    FIG  DR/fig/DR25_corners.png
# ============================================================================
src <- readLines(file.path(Sys.getenv("SUBG_BASE", "."), "DR/DR24_zero.R"))
eval(parse(text=src[seq_len(grep("1. DOES ZERO MOVE FROM", src, fixed=TRUE)-1)]))
AX <- read_csv("DR/out/DR02_gene_delta.csv", show_col_types=FALSE) %>% distinct(locus, dAB)
C$dAB <- AX$dAB[match(C$locus, AX$locus)]

hr("1. HOW DIFFERENT ARE THE TWO DIONAEA GENES?")
GR <- c("main cloud","lower left: all copies at Dio_A","upper right: all copies at Dio_B",
        "upper left: A at Dio_A, B at Dio_B","lower right: A at Dio_B, B at Dio_A")
q <- C %>% mutate(e=tree-ave(tree, segment, FUN=med), s=sgn) %>% filter(!is.na(s)) %>% group_by(locus, dAB, s) %>%
  summarise(e=median(e), .groups="drop") %>% pivot_wider(names_from=s, values_from=e) %>%
  transmute(locus, dAB, A=`-1`, B=`1`, nep=NE$tree[match(locus, NE$locus)]) %>% filter(!is.na(A), !is.na(B)) %>%
  mutate(group=factor(case_when(A < -.42 & B < -.6 ~ GR[2], A > .5 & B > .45 ~ GR[3], A < -.42 & B > .42 ~ GR[4],
                                A > .5 & B < -.5 ~ GR[5], TRUE ~ GR[1]), levels=GR))
print(as.data.frame(q %>% group_by(group) %>% summarise(loci=n(), `dS Dio_A-Dio_B`=sprintf("%.2f", median(dAB)),
  `middle half`=sprintf("%.2f-%.2f", quantile(dAB,.25), quantile(dAB,.75)),
  `Nepenthes at Dio_A end, %`=round(100*mean(nep < -.5, na.rm=TRUE)), `at Dio_B end, %`=round(100*mean(nep > .5, na.rm=TRUE)))), row.names=FALSE)
write_csv(q, "DR/out/DR25_corners.csv")

hr("2. LEAVE OUT LOCI WHERE THEY ARE TOO DIFFERENT?")
nl <- setNames(NE$tree, NE$locus); AG1 <- which(C$label %in% c("A","B") & C$agree %in% TRUE & C$nseg >= 40)
PC <- lapply(c(5,10), function(n) unlist(lapply(split(AG1, C$segment[AG1]), function(i)
  split(i, ceiling(seq_along(i)/n))[seq_len(length(i) %/% n)]), recursive=FALSE))
right <- function(x, P) 100*mean(vapply(P, function(i) { m <- med(x[i]); if (is.na(m) || m==0) .5 else as.numeric(sign(m)==sgn[i[1]]) }, 0))
C0 <- C
R <- bind_rows(lapply(c(Inf, 2, 1.5, 1.25, 1), function(lim) {
  k <- C0$dAB <= lim; C <<- C0[k,]; x <- rep(NA_real_, nrow(C0)); x[k] <- C$tree - own_zero(C$tree, nl)
  y <- x - ave(x, C0$genome, C0$region, FUN=med)
  tibble(`upper limit`=if (is.finite(lim)) format(lim) else "none (now)", loci=n_distinct(C$locus), genes=nrow(C),
         `neighbours agree`=sprintf("%.2f", rho(y[nb], y[nb+1])), `5 genes, %`=sprintf("%.1f", right(x, PC[[1]])), `10 genes, %`=sprintf("%.1f", right(x, PC[[2]])))
}))
C <- C0; print(as.data.frame(R), row.names=FALSE)

p <- ggplot(q, aes(pmin(dAB,4), factor(group, levels=rev(GR)))) +
  geom_point(position=position_jitter(height=.22, width=0, seed=1), size=1.3, alpha=.45, colour="#534AB7") +
  stat_summary(fun=median, geom="crossbar", width=.6, colour="#2C2C2A", linewidth=.4) +
  labs(title="How different are Dionaea's two genes at each locus?", x="dS between Dio_A and Dio_B (above 4 drawn at 4)", y=NULL) +
  theme_minimal(12) + theme(panel.grid.minor=element_blank(), plot.title.position="plot")
ggsave("DR/fig/DR25_corners.png", p, width=9.5, height=4, dpi=170, bg="white")
cat("\n  wrote DR/fig/DR25_corners.png\n")
