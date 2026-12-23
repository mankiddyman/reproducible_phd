#!/usr/bin/env Rscript
# ============================================================================
# DR26 -- is the own zero circular? A judge that Delta has never seen
#
# The own zero reads how far zero moved at a locus from the other species'
# copies. Could the labels then agree only because they were made from each
# other? This test cannot be fooled by that:
#
#   LABEL   a gene gets its label only from its 4 neighbours on the chromosome
#           (2 on each side, other loci). Its own locus is not used.
#   JUDGE   at the gene's own locus: is it closer, in dS between two Drosera
#           species, to the other species' A copy or to its B copy? No
#           Drosera-Drosera distance ever goes into Delta or into a zero.
#   SCORE   how often label and judge agree. 50% = the labels are noise. Best
#           possible = the same judge with the label of the gene's whole segment
#           (the judge makes mistakes too).
#
# Every way of measuring is judged on exactly the same genes. The control deals
# the own zeros to the wrong loci: if the gain came from the arithmetic alone,
# the control would gain as well.
#
# IN   DR/DR24_zero.R (its data and its own_zero), DR/out/pairwise_ks.csv,
#      DR/out/DR02_gene_delta.csv
# OUT  DR/out/DR26_judge.csv, DR26_segments.csv      FIG  DR/fig/DR26_judge.png
# ============================================================================
src <- readLines(file.path(Sys.getenv("SUBG_BASE", "."), "DR/DR24_zero.R"))
eval(parse(text=src[seq_len(grep("1. DOES ZERO MOVE FROM", src, fixed=TRUE)-1)]))
set.seed(1); LIMIT <- 1.25; nl <- setNames(NE$tree, NE$locus); n0 <- med(NE$tree)
AX <- read_csv("DR/out/DR02_gene_delta.csv", show_col_types=FALSE) %>% distinct(locus, dAB)
C$dAB <- AX$dAB[match(C$locus, AX$locus)]

z  <- own_zero(C$tree, nl)
C0 <- C; k <- C0$dAB <= LIMIT; C <- C0[k,]; zk <- own_zero(C$tree, nl); C <- C0
lim <- rep(NA_real_, nrow(C)); lim[k] <- C$tree[k] - zk
key <- paste(C$region, C$locus); one <- !duplicated(key)                       # one zero per locus, dealt out again within the region
sw  <- ave(seq_along(z)[one], C$region[one], FUN=function(i) i[sample.int(length(i))])
zw  <- z[sw][match(key, key[one])]
W <- list("yn00, zero in the middle (now)"=C$now-med(NE$now), "small trees, zero in the middle"=C$tree-n0,
          "small trees, zero at Nepenthes"=C$tree-C$nep_tree, "small trees, own zero"=C$tree-z,
          "small trees, own zero, dS limit 1.25"=lim, "control: own zeros of the wrong loci"=C$tree-zw)

hr("1. LABELS FROM THE NEIGHBOURS ONLY")
o <- order(C$genome, C$region, C$chr, C$mb); tr <- paste(C$genome, C$region, C$chr)[o]; lo <- C$locus[o]; n <- length(o)
from <- function(y) { y <- y[o]; V <- sapply(c(-2,-1,1,2), function(d) { i <- seq_len(n)+d; i[i<1 | i>n] <- NA
  v <- y[i]; v[is.na(i) | tr[i]!=tr | lo[i]==lo] <- NA; v })
  p <- numeric(n); p[o] <- apply(V, 1, function(v) if (all(is.na(v))) 0 else sign(median(v, na.rm=TRUE))); p }
PR <- lapply(W, from)
cat(sprintf("  genes: %d | labelled from 4 neighbours of the same region and chromosome\n", n))

hr("2. THE JUDGE: dS BETWEEN TWO DROSERA SPECIES")
C$i <- seq_len(nrow(C)); ok <- C$label %in% c("A","B") & C$agree %in% TRUE
g <- C[ok,] %>% select(i, locus, genome, tip, label)
Q <- g %>% rename(x=tip, S=genome, own=label) %>%
  inner_join(g %>% filter(label=="A") %>% select(locus, T=genome, a=tip), by="locus", relationship="many-to-many") %>% filter(T!=S) %>%
  inner_join(g %>% filter(label=="B") %>% select(locus, T=genome, b=tip), by=c("locus","T"), relationship="many-to-many")
K <- read_csv("DR/out/pairwise_ks.csv", show_col_types=FALSE, col_types=cols_only(anchor="c", seq1="c", seq2="c", dS="d")) %>%
  filter(anchor %in% Q$locus, !is.na(dS), dS>=0, dS<5)
dk <- c(paste(K$anchor, K$seq1, K$seq2), paste(K$anchor, K$seq2, K$seq1)); dv <- c(K$dS, K$dS)
Q$da <- dv[match(paste(Q$locus, Q$x, Q$a), dk)]; Q$db <- dv[match(paste(Q$locus, Q$x, Q$b), dk)]
Q <- Q %>% filter(!is.na(da), !is.na(db), da!=db) %>% mutate(near=ifelse(da<db, -1, 1))
hit <- function(p) ifelse(p==0, .5, as.numeric(p==Q$near))
H <- c(lapply(PR, function(p) hit(p[Q$i])), list("best possible: label of the whole segment"=hit(ifelse(Q$own=="A", -1, 1))))
G <- as_tibble(H) %>% mutate(locus=Q$locus, i=Q$i) %>% group_by(locus, i) %>% summarise(across(everything(), mean), .groups="drop")
M <- as.matrix(G[names(H)]); sl <- rowsum(M, G$locus); nlg <- as.numeric(table(factor(G$locus, levels=rownames(sl))))
B <- replicate(1000, { j <- sample.int(nrow(sl), replace=TRUE); 100*colSums(sl[j,])/sum(nlg[j]) })
R <- tibble(way=names(H), right=100*colMeans(M), lo=apply(B,1,quantile,.025), hi=apply(B,1,quantile,.975))
cat(sprintf("  %d genes at %d loci judged, %d comparisons\n\n", nrow(G), nrow(sl), nrow(Q)))
print(as.data.frame(R %>% transmute(way, `label and judge agree, %`=sprintf("%.1f", right), `95% CI`=sprintf("%.1f-%.1f", lo, hi))), row.names=FALSE)
cmp <- function(a, b) { d <- B[a,]-B[b,]; cat(sprintf("  %s\n    minus %s: %+.1f points (95%% CI %+.1f to %+.1f)\n", a, b, R$right[R$way==a]-R$right[R$way==b], quantile(d,.025), quantile(d,.975))) }
cat("\n"); cmp("small trees, own zero", "small trees, zero in the middle"); cmp("small trees, own zero", "yn00, zero in the middle (now)")
cmp("small trees, own zero, dS limit 1.25", "small trees, own zero"); cmp("control: own zeros of the wrong loci", "small trees, zero in the middle")
write_csv(R, "DR/out/DR26_judge.csv")

hr("3. WHICH SEGMENTS WOULD CHANGE THEIR LABEL?")
call <- function(x) ifelse(x < -0.05, "A", ifelse(x > 0.05, "B", "ambiguous"))
SW <- C %>% mutate(own=lim) %>% filter(!is.na(own), label %in% c("A","B","ambiguous")) %>% group_by(genome, chr, region, segment, now=label) %>%
  summarise(genes=n(), yn00=median(W[[1]][i]), own_zero=median(own), se=1.4826*1.25*median(abs(own-median(own)))/sqrt(n()), .groups="drop") %>%
  filter(genes >= 5) %>% mutate(new=call(own_zero))
cat("  small trees, own zero, dS limit 1.25 against the labels of today, segments of 5 or more genes:\n"); print(with(SW, table(today=now, new=new)))
CH <- SW %>% filter(now!=new) %>% arrange(desc(genes))
if (nrow(CH)) print(as.data.frame(CH %>% transmute(genome=sub("Drosera_","",genome), chr, region, genes, today=now, new, yn00=round(yn00,2), own_zero=round(own_zero,2), se=round(se,2)) %>% head(30)), row.names=FALSE)
write_csv(SW, "DR/out/DR26_segments.csv")

best <- R$right[grepl("^best", R$way)]; edge <- max(R$hi) + .04*diff(range(c(R$lo, R$hi)))
p <- ggplot(R %>% filter(!grepl("^best", way)), aes(right, factor(way, levels=rev(names(W))))) +
  geom_vline(xintercept=best, linetype="dashed", colour="#2C2C2A") + annotate("text", x=best, y=6.62, label="best possible", hjust=1.08, size=3.4, colour="#2C2C2A") +
  geom_linerange(aes(xmin=lo, xmax=hi), colour="#534AB7", linewidth=.8) + geom_point(size=3, colour="#534AB7") +
  geom_text(aes(x=edge, label=sprintf("%.1f%%", right)), hjust=0, size=3.5) + scale_y_discrete(expand=expansion(add=c(.6,.95))) +
  scale_x_continuous(expand=expansion(mult=c(.04,.09))) +
  labs(title="Do labels from the neighbours alone agree with a distance that was never used?",
       x="genes whose label agrees with the Drosera-Drosera dS, % (50 = noise, bars = 95% CI)", y=NULL) +
  theme_minimal(12) + theme(panel.grid.minor=element_blank(), panel.grid.major.y=element_blank(), plot.title.position="plot")
ggsave("DR/fig/DR26_judge.png", p, width=9.5, height=4.6, dpi=170, bg="white")
cat("\n  wrote DR/fig/DR26_judge.png\n")
