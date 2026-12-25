#!/usr/bin/env Rscript
# ============================================================================
# DR42 -- how many hybridisations do regia, Dionaea and the core species share?
#
# 1 TRACTS    In some genes regia sits next to Dionaea, in others next to the
#             core species. If that is only slow sorting, the two kinds lie mixed
#             along regia's chromosomes. If regia is a cross between the two
#             sides, whole stretches come from one side: neighbouring genes give
#             the same answer more often than shuffled ones, and the change-overs
#             may lie where the chromosomes were rebuilt
# 2 LOST COPIES   After a hybridisation genes lose copies. Two species that go
#             back to the same hybrid inherit the losses made before they
#             parted: they lack the same copy more often than chance. Two
#             hybridisations lose copies independently.
#             The control: losses in the core species made AFTER they parted from
#             each other cannot be shared with regia. If those match as well, the
#             reason is not ancestry but that the same copy is easier to lose
#
# A copy counts as lost only where its neighbours are still there (at least 3 of
# the 30 nearest loci of the ancestral chromosome), so a piece of chromosome that
# is missing or has no label is not taken for lost genes. Chance: the lost copies
# of one species shuffled among the loci of the same ancestral chromosome
#
# IN   DR/out/DR39_is_it_real.csv, DR35_copies.csv, DR02_blocks.csv,
#      DR02_blocks_without_label.csv, DR/locus_meta.tsv
# OUT  DR/out/DR42_tracts.csv, DR42_lost_copies.csv
#      DR/fig/trees/7_regia_along_the_chromosomes.png
# RUN  Rscript DR/DR42_tracts_and_losses.R        about a minute
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
options(width=170, dplyr.summarise.inform=FALSE); setwd(Sys.getenv("SUBG_BASE", getwd())); source("DR/phasing_functions.R"); dir.create("DR/fig/trees", showWarnings=FALSE, recursive=TRUE)
hr <- function(t) cat(sprintf("\n%s\n%s\n%s\n", strrep("=",70), t, strrep("=",70))); pr <- function(d) print(as.data.frame(d), row.names=FALSE)
core <- c("capensis","binata","paradoxa","scorpioides"); short <- function(g) sub("^[A-Za-z]+_", "", g); NPERM_ <- 999L; set.seed(42)
C <- read_csv("DR/out/DR35_copies.csv", show_col_types=FALSE); BL <- read_csv("DR/out/DR02_blocks.csv", show_col_types=FALSE); ALLB <- bind_rows(BL, read_csv("DR/out/DR02_blocks_without_label.csv", show_col_types=FALSE)) %>% arrange(genome, chr, first_mb)
V <- read_csv("DR/out/DR39_is_it_real.csv", show_col_types=FALSE) %>% filter(grepl("^regia, Dionaea", test)) %>% mutate(l=sub(".* ", "", test), x=ifelse(r == 1, -1, ifelse(r == 2, 1, 0)))      # -1 next to Dionaea, +1 next to the core species

hr("1. TRACTS: DO NEIGHBOURING GENES OF REGIA GIVE THE SAME ANSWER?")
P <- C %>% filter(genome == "Drosera_regia", sub %in% c("regia_A","regia_B")) %>% mutate(l=sub("regia_", "", sub), block=block_of(BL, genome, chr, mb)) %>% arrange(locus, l, mb) %>% distinct(locus, l, .keep_all=TRUE) %>% select(locus, l, chr, mb, home, block) %>% inner_join(V %>% select(locus, l, x), by=c("locus","l")) %>% arrange(l, chr, block, mb)
# how alike are loci up to 10 votes apart in one block? 0 = not at all
alike <- function(x, b) { x <- x - mean(x); n <- length(x); s <- 0; m <- 0; for (k in 1:10) if (n > k) { i <- seq_len(n - k); ok <- b[i] == b[i + k]; s <- s + sum(x[i][ok]*x[i + k][ok]); m <- m + sum(ok) }; s/m/mean(x^2) }
T1 <- bind_rows(lapply(c("A","B"), function(l) { q <- P[P$l == l, ]; o <- alike(q$x, q$block); z <- vapply(seq_len(NPERM_), function(i) alike(sample(q$x), q$block), 0); w <- vapply(seq_len(NPERM_), function(i) alike(ave(q$x, q$block, FUN=function(v) v[sample.int(length(v))]), q$block), 0)
  data.frame(copy=l, loci=nrow(q), `next to Dionaea %`=round(100*mean(q$x < 0)), `next to the core %`=round(100*mean(q$x > 0)), likeness=round(o, 3), `if shuffled`=sprintf("%.3f to %.3f", quantile(z, .025), quantile(z, .975)), p=(1 + sum(z >= o))/(NPERM_ + 1), `p, shuffled inside each block`=(1 + sum(w >= o))/(NPERM_ + 1), check.names=FALSE) }))
cat("  likeness of loci up to 10 votes apart (0 = mixed like shuffled cards, 1 = always the same answer):\n\n"); pr(T1)
# what would the test notice? The same loci, with stretches of a given length that come from the core species' side: one answer in n is the odd one, the other two go to the side of the stretch with m
q <- P[P$l == "B", ]; n_ <- mean(q$x == 0); m_ <- 1 - 2*n_; f_ <- min(max((mean(q$x > 0) - n_)/(m_ - n_), .1), .9); step <- sum(C$genome == "Drosera_regia" & C$sub %in% "regia_B")/nrow(q)          # genes of regia's B per vote
found <- vapply(c(50, 100, 200, 400), function(len) mean(vapply(1:60, function(i) { st <- unlist(lapply(split(seq_len(nrow(q)), q$block), function(j) { s <- runif(1) < f_; out <- logical(length(j)); for (a in seq_along(j)) { if (a > 1 && runif(1) < 1 - exp(-step/len)) s <- runif(1) < f_; out[a] <- s }; out })); u <- runif(nrow(q)); x <- ifelse(u < n_, 0, ifelse((u < n_ + n_) == st, -1, 1)); o <- alike(x, q$block); mean(vapply(1:99, function(k) alike(sample(x), q$block), 0) >= o) <= .05 }, TRUE)), 0)
cat(sprintf("\n  would it notice stretches in B? Found in %s of made-up cases with stretches of about %s genes\n", paste0(round(100*found), "%", collapse=", "), paste(c(50, 100, 200, 400), collapse=", ")))
# the blocks one by one
BB <- P %>% group_by(l, chr, block, ancestral=home) %>% summarise(from=min(mb), to=max(mb), loci=n(), dio=sum(x < 0), core=sum(x > 0)) %>% ungroup()
for (k in c("B","A")) { b <- BB %>% filter(l == k, loci >= 15); m <- sum(b$core)/sum(b$core + b$dio); b$p <- mapply(function(a, d) signif(binom.test(a, a + d, m)$p.value, 2), b$core, b$dio)
  cat(sprintf("\n  regia's %s, block by block (15 loci or more; p = different from the %s average of %.0f%% core among the two):\n\n", k, k, 100*m)); pr(b %>% transmute(chr, `Mb`=sprintf("%.0f to %.0f", from, to), ancestral=sub("_.*", "", ancestral), loci, `next to Dionaea %`=round(100*dio/loci), `next to the core %`=round(100*core/loci), p)) }
# do the core-like loci lie near the joins, where pieces of two ancestral chromosomes meet?
R <- ALLB[ALLB$genome == "Drosera_regia", ]; JN <- R %>% group_by(chr) %>% mutate(at=(last_mb + lead(first_mb))/2, new=region != lead(region)) %>% ungroup() %>% filter(!is.na(at), new) %>% select(chr, at)
if (nrow(JN) >= 3) { near <- function(q) vapply(seq_len(nrow(q)), function(i) { a <- JN$at[JN$chr == q$chr[i]]; if (length(a)) min(abs(a - q$mb[i])) else NA_real_ }, 0); P$dist <- near(P)
  cat("\n  distance to the nearest join on the same chromosome, median Mb (only chromosomes that have one):\n\n"); pr(bind_rows(lapply(c("A","B"), function(k) { q <- P[P$l == k & !is.na(P$dist) & P$x != 0, ]; if (nrow(q) < 20) return(NULL); o <- median(q$dist[q$x > 0]) - median(q$dist[q$x < 0]); z <- vapply(seq_len(NPERM_), function(i) { s <- sample(q$x); median(q$dist[s > 0]) - median(q$dist[s < 0]) }, 0); data.frame(copy=k, loci=nrow(q), `next to the core`=round(median(q$dist[q$x > 0]), 1), `next to Dionaea`=round(median(q$dist[q$x < 0]), 1), p=round((1 + sum(abs(z) >= abs(o)))/(NPERM_ + 1), 3), check.names=FALSE) }))) }
write_csv(P, "DR/out/DR42_tracts.csv")

hr("2. LOST COPIES: DO REGIA AND THE CORE SPECIES LACK THE SAME ONE?")
LOC <- read_tsv("DR/locus_meta.tsv", show_col_types=FALSE); anchored <- if ("set" %in% names(LOC)) unique(LOC$locus[LOC$set %in% c("N","both")]) else unique(LOC$locus)     # loci found through Nepenthes. The others were chosen because Dionaea kept both copies
N <- C %>% filter(genome == "Nepenthes_gracilis", chr == home, locus %in% anchored) %>% distinct(locus, .keep_all=TRUE) %>% arrange(home, mb) %>% select(locus, home)
U <- list(regia=c("regia_A","regia_Ap","regia_B"), Dionaea=c("Dionaea_A","Dionaea_B")); for (s in core) U[[s]] <- paste0(s, c("_A","_Ap","_B")); has <- sapply(unname(unlist(U)), function(u) N$locus %in% C$locus[C$sub %in% u])
# where a species has a copy that carries no name (it moved, or its block has no label), nobody knows which one is missing
odd <- sapply(names(U), function(s) N$locus %in% C$locus[short(C$genome) == s & is.na(C$sub) | C$genome == "Dionaea_muscipula" & s == "Dionaea" & is.na(C$sub)])
round30 <- function(v, g) ave(as.numeric(v), g, FUN=function(z) { n <- length(z); cs <- c(0, cumsum(z)); hi <- pmin(n, seq_len(n) + 15); lo <- pmax(1, seq_len(n) - 15); cs[hi + 1] - cs[lo] - z }); there <- apply(has, 2, round30, g=N$home) >= 3
short_ <- function(u) sub(".*_", "", u); ok <- function(s) rowSums(!there[, U[[s]], drop=FALSE]) == 0 & !odd[, s]
# which copy is missing, if exactly one is
one <- function(H, ab=FALSE) { if (ab) H <- H[, colnames(H) != "Ap", drop=FALSE]; r <- max.col(!H, ties.method="first"); ifelse(rowSums(!H) == 1, colnames(H)[r], NA) }
get <- function(s) { h <- has[, U[[s]], drop=FALSE]; colnames(h) <- short_(U[[s]]); h[!ok(s), ] <- NA; h }
H <- lapply(setNames(names(U), names(U)), get); cok <- rowSums(sapply(core, function(s) !is.na(H[[s]][, 1]))) >= 3                                       # at least three core species can be judged
any_core <- sapply(c("A","Ap","B"), function(k) { m <- sapply(core, function(s) H[[s]][, k]); rowSums(m, na.rm=TRUE) > 0 }); any_core[!cok, ] <- NA
same <- function(a, b, g, what) { i <- !is.na(a) & !is.na(b); a <- a[i]; b <- b[i]; g <- g[i]; if (length(a) < 30) return(data.frame(what, loci=length(a), `the same copy %`=NA, `by chance %`=NA, p=NA, check.names=FALSE)); o <- mean(a == b); z <- vapply(seq_len(NPERM_), function(k) mean(ave(a, g, FUN=function(v) v[sample.int(length(v))]) == b), 0)
  data.frame(what, loci=length(a), `the same copy %`=round(100*o, 1), `by chance %`=round(100*mean(z), 1), p=(1 + sum(z >= o))/(NPERM_ + 1), check.names=FALSE) }
rl <- one(H$regia); cl <- one(any_core); late <- lapply(core, function(s) { m <- H[[s]]; m[is.na(rowSums(any_core)) | rowSums(any_core) < 3, ] <- NA; one(m) }); lt <- function(x, ab=FALSE) { a <- unlist(late); b <- rep(x, length(core)); g <- rep(N$home, length(core)); if (ab) a[a == "Ap"] <- NA; list(b, a, g) }
rab <- one(H$regia, TRUE); dab <- one(H$Dionaea, TRUE); cab <- one(any_core, TRUE); L <- lt(rl); LD <- lt(dab, TRUE)
RS <- bind_rows(same(one(H$paradoxa), one(H$binata), N$home, "binata, paradoxa (surely one hybrid)"),
                same(rl, cl, N$home, "regia, core species (lost before those parted)"), same(L[[1]], L[[2]], L[[3]], "  control: regia, core species (lost later)"),
                same(dab, rab, N$home, "Dionaea, regia (A or B)"), same(dab, cab, N$home, "Dionaea, core species (A or B)"), same(LD[[1]], LD[[2]], LD[[3]], "  control: Dionaea, core species (lost later)"))
names(RS)[1] <- "who, and which losses"; cat("  loci where both have lost exactly one copy. Is it the same one?\n\n"); pr(RS)
i <- !is.na(rl) & !is.na(cl); if (sum(i) >= 30) { t <- table(factor(rl[i], c("A","Ap","B")), factor(cl[i], c("A","Ap","B"))); e <- outer(rowSums(t), colSums(t))/sum(t); z <- replicate(NPERM_, { a <- ave(rl[i], N$home[i], FUN=function(v) v[sample.int(length(v))]); c(sum(a == "A" & cl[i] == "A"), sum(a == "Ap" & cl[i] == "Ap"), sum(a == "B" & cl[i] == "B")) })
  cat("\n  regia and the core species, copy by copy:\n\n"); pr(data.frame(`both lost`=c("A","A'","B"), loci=diag(t), `by chance`=round(rowMeans(z), 1), p=(1 + rowSums(z >= diag(t)))/(NPERM_ + 1), check.names=FALSE)) }
write_csv(RS, "DR/out/DR42_lost_copies.csv")

if (!"figure" %in% commandArgs(TRUE)) quit(status=0)                      # the figure is now drawn by DR44, with A' and with trees in which neither side is favoured
# ---- the figure: regia's chromosomes; above the line a tick for every locus next to the core species, below it one for every locus next to Dionaea
INK <- "#262624"; SUB <- "#66645F"; CL <- c(A="#1D9E75", Ap="#86CDB2", B="#D85A30"); COR <- "#2E6FB0"; DIO <- "#6A4C93"; num <- function(c) as.integer(sub("\\D*(\\d+).*", "\\1", c)); NOTE <- Sys.getenv("FIG_NOTE")
R$sub <- R$label; m <- C %>% filter(genome == "Drosera_regia", !is.na(lineage)) %>% mutate(b=block_of(R, genome, chr, mb)) %>% filter(!is.na(b)) %>% count(b, lineage) %>% arrange(b, desc(n)) %>% distinct(b, .keep_all=TRUE); R$sub[m$b] <- m$lineage
ch <- unique(R$chr); ch <- ch[order(num(ch), ch)]; end <- max(R$last_mb); png("DR/fig/trees/7_regia_along_the_chromosomes.png", width=10*160, height=(1.6 + .42*length(ch))*160, res=160, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK)
plot(NA, xlim=c(-.09, 1.02)*end, ylim=c(length(ch) + 1.1, -2.4), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i"); text(-.085*end, -2.0, "Who is next to regia's A and B, gene by gene", adj=c(0,.5), font=2, cex=1.15, col=INK)
k <- c("A","A\u2032","B"); x <- c(0, .05, .105)*end - .085*end; rect(x, -1.42, x + .014*end, -1.14, col=CL, border=NA); text(x + .018*end, -1.28, k, adj=c(0,.5), cex=.8, col=INK); segments(.12*end, -1.5, .12*end, -1.05, col=COR, lwd=2.5); text(.128*end, -1.28, "up: next to the core species", adj=c(0,.5), cex=.8, col=INK); segments(.44*end, -1.5, .44*end, -1.05, col=DIO, lwd=2.5); text(.448*end, -1.28, "down: next to Dionaea", adj=c(0,.5), cex=.8, col=INK)
for (i in seq_along(ch)) { u <- R[R$chr == ch[i], ]; text(-.012*end, i, sub("_.*", "", ch[i]), adj=c(1,.5), cex=.7, col=SUB); rect(u$first_mb, i - .08, u$last_mb, i + .08, col=ifelse(is.na(CL[u$sub]), "#E4E2DC", CL[u$sub]), border=NA); q <- P[P$chr == ch[i] & P$x != 0, ]; if (nrow(q)) segments(q$mb, i - sign(q$x)*.11, q$mb, i - sign(q$x)*.40, col=ifelse(q$x > 0, COR, DIO), lwd=1.1, lend=1) }
s <- pretty(c(0, end/4), 2)[2]; segments(.98*end - s, length(ch) + .85, .98*end, length(ch) + .85, lwd=1.5, col=SUB); text(.97*end - s, length(ch) + .85, paste(s, "Mb"), adj=c(1,.5), cex=.7, col=SUB); if (nzchar(NOTE)) text(1.01*end, -2.0, NOTE, adj=c(1,.5), col="#B3261E", font=2, cex=.8); invisible(dev.off())
cat("\n  wrote DR/out/DR42_tracts.csv, DR42_lost_copies.csv, DR/fig/trees/7_regia_along_the_chromosomes.png\n")
