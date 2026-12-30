#!/usr/bin/env Rscript
# ============================================================================
# DR56 -- older duplicates: at some loci two copies are not each other's partner
#
# GENESPACE puts genes into one locus if they lie at the same place and belong to one
# gene family. A family can be old. Where the real A' copy is lost, an old relative of the
# gene nearby can stand in its place. Such a copy left the others long before Nepenthes
# did. In figure S11 it makes the outer peaks: A and A' are far too different there.
#
# THE TEST  Nepenthes split off before A, A' and B parted. So all copies of a locus must be
#   about equally far from its Nepenthes gene. Every distance is taken against the usual
#   distance of that species and subgenome, so that slow and fast plants compare. Then
#   the median for each group (A, A' and B of the four core species together, of regia, A
#   and B of Dionaea). A locus has an older duplicate if one group is more than twice as
#   far as another. A locus without a Nepenthes gene cannot be tested
#
# 1 IS THAT WHAT THEY ARE?  Then A and A' of a flagged locus lie in different gene families
#   of OrthoFinder's trees (globHOG), and their dS is far higher
# 2 DOES IT MATTER?  Every result that is counted locus by locus, with all tested loci and
#   without the flagged ones. Labels do not hang on it: a block has dozens of genes, and
#   an older duplicate votes for the right side as well
#
# DR36 leaves the flagged loci out of the matrix for the dating: there they stretch the
# way from A to A'.
#
# IN   DR/out/DR35_copies.csv, DR34_distances.csv, pairwise_ks.csv, DR21_copynumber.csv,
#      DR39_is_it_real.csv, DR44_votes.csv, ../genespace/results/combBed.txt
# OUT  DR/out/DR56_older_duplicates.csv (locus, how much farther, which group, older)
# RUN  Rscript DR/DR56_older_duplicates.R    half a minute
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr) }); options(width=170, dplyr.summarise.inform=FALSE); setwd(Sys.getenv("SUBG_BASE", getwd()))
LIMIT <- 2; NEP <- "Nepenthes_gracilis"; CORE <- c("Drosera_capensis","Drosera_binata","Drosera_paradoxa","Drosera_scorpioides"); TIE <- 5e-4
rd <- function(f) read_csv(file.path("DR/out", f), show_col_types=FALSE); have <- function(f) file.exists(file.path("DR/out", f)); pr <- function(d) print(as.data.frame(d), row.names=FALSE); fmt <- function(x) format(x, big.mark=",", trim=TRUE); short <- function(s) sub("^[A-Za-z]+_", "", s); say <- function(g) sub("Ap", "A'", sub("_", " ", g))
C <- rd("DR35_copies.csv") %>% filter(!is.na(sub)); D <- rd("DR34_distances.csv"); D <- bind_rows(D, D %>% rename(a=b, b=a)); dist <- local({ k <- paste(D$locus, D$a, D$b); function(l, a, b) D$d[match(paste(l, a, b), k)] })
C$grp <- ifelse(C$genome %in% CORE, sub("^[a-z]+", "core", C$sub), C$sub)

# ---------------- the test
N <- C %>% filter(genome == NEP) %>% distinct(locus, .keep_all=TRUE) %>% select(locus, n=tip)
R <- C %>% filter(genome != NEP) %>% inner_join(N, by="locus") %>% mutate(d=dist(locus, n, tip)) %>% filter(!is.na(d)) %>% group_by(sub) %>% mutate(r=pmax(d, 1e-3)/median(d)) %>% group_by(locus, grp) %>% summarise(r=median(r)) %>% ungroup()
FL <- R %>% group_by(locus) %>% filter(n() > 1) %>% summarise(times=max(r)/min(r), far=grp[which.max(r)]) %>% mutate(older=times > LIMIT); write_csv(FL %>% mutate(times=round(times, 2)), "DR/out/DR56_older_duplicates.csv")
flag <- function(l) FL$older[match(l, FL$locus)]
cat(sprintf("\n  OLDER DUPLICATES: loci where some copies are more than twice as far from the Nepenthes gene as others\n\n  loci that can be tested: %s. With an older duplicate: %s (%.0f%%)\n", fmt(nrow(FL)), fmt(sum(FL$older)), 100*mean(FL$older)))
w <- R %>% inner_join(FL %>% select(locus, older), by="locus") %>% group_by(locus) %>% mutate(low=min(r)) %>% ungroup() %>% group_by(grp) %>% summarise(loci=n(), pct=100*mean(older & r > LIMIT*low)); cat("  the far copy is in: ", paste(sprintf("%s %.0f%%", say(w$grp), w$pct), collapse=", "), " (% of the loci where that group has a copy)\n", sep="")

# ---------------- 1. is that what they are? A and A' of one species at one locus
P <- inner_join(C %>% filter(genome %in% c(CORE, "Drosera_regia"), lineage == "A") %>% distinct(locus, genome, .keep_all=TRUE) %>% select(locus, genome, x=tip, gx=gene), C %>% filter(lineage == "Ap") %>% distinct(locus, genome, .keep_all=TRUE) %>% select(locus, genome, y=tip, gy=gene), by=c("locus","genome"))
P <- P %>% inner_join(N, by="locus") %>% mutate(dx=dist(locus, n, x), dy=dist(locus, n, y), far=pmax(dx, dy)/pmax(pmin(dx, dy), 1e-3) > LIMIT) %>% filter(!is.na(far))
B <- read.table("../genespace/results/combBed.txt", header=TRUE, sep="\t", quote="", comment.char="", stringsAsFactors=FALSE); if ("globHOG" %in% names(B)) { h <- setNames(B$globHOG, paste(B$genome, B$id)); P$same <- h[paste(P$genome, P$gx)] == h[paste(P$genome, P$gy)] } else P$same <- NA
P$dS <- NA_real_; if (have("pairwise_ks.csv")) { K <- rd("pairwise_ks.csv") %>% filter(!is.na(dS), dS >= 0, codons >= 100); k <- c(setNames(K$dS, paste(K$anchor, K$seq1, K$seq2)), setNames(K$dS, paste(K$anchor, K$seq2, K$seq1))); P$dS <- unname(k[paste(P$locus, P$x, P$y)]) }
cat("\n  1. Is that what they are? A and A' of one species at one locus. far: one of them more than twice as far from the Nepenthes gene\n\n")
pr(P %>% mutate(species=ifelse(genome %in% CORE, "core species", "regia"), `A and A'`=ifelse(far, "far", "as expected")) %>% group_by(species, `A and A'`) %>% summarise(pairs=n(), `in the same gene family %`=round(100*mean(same, na.rm=TRUE)), `median dS`=round(median(dS, na.rm=TRUE), 2)) %>% ungroup() %>% group_by(species) %>% mutate(`% of the pairs`=round(100*pairs/sum(pairs))) %>% ungroup())

# ---------------- 2. does it matter?
row <- function(what, l, v, lab) { ok <- !is.na(flag(l)); l <- l[ok]; v <- v[ok]; s <- function(i) if (sum(i)) paste(sprintf("%.0f", 100*tabulate(v[i], length(lab))/sum(i)), collapse=" / ") else "-"; o <- flag(l); tibble(result=what, `in %`=paste(lab, collapse=" / "), loci=length(l), all=s(rep(TRUE, length(l))), loci_without=sum(!o), without=s(!o), only_flagged=s(o)) }
T <- NULL; add <- function(x) T <<- bind_rows(T, x)
if (have("DR21_copynumber.csv")) { Q <- rd("DR21_copynumber.csv"); for (s in c("regia","binata","paradoxa","scorpioides")) { q <- Q[Q$sp == s & Q$A + Q$B == 3, ]; add(row(paste0(s, ": loci with all three copies"), q$locus, ifelse(q$A == 2, 1L, 2L), c("AAB", "other"))) } }
ways <- c("A-A and A'-A'", "crosswise", "each its own two"); near <- c("Dionaea", "core", "neither")
if (have("DR39_is_it_real.csv")) { Q <- rd("DR39_is_it_real.csv"); q <- Q[Q$test == "regia and core, two A copies each", ]; add(row("regia's two As and the core's two: who pairs with whom", q$locus, q$r, ways)) }
if (have("DR44_votes.csv")) { Q <- rd("DR44_votes.csv"); for (p in c("A","Ap","B")) { q <- Q[Q$part == p, ]; add(row(sprintf("regia's %s is next to", sub("Ap", "A'", p)), q$locus, q$vote, near)) } }
# A, A' and Dionaea's A: which two are next to each other, seen from the outgroups (Nepenthes and all B copies)? As in DR35, part 3
O <- D %>% inner_join(C %>% filter(genome == NEP | label == "B") %>% select(locus, b=tip), by=c("locus","b")) %>% group_by(locus, a) %>% summarise(o=mean(d)) %>% ungroup(); og <- function(l, a) O$o[match(paste(l, a), paste(O$locus, O$a))]
TW <- P %>% select(locus, genome, x, y) %>% bind_rows(anti_join(inner_join(C %>% filter(lineage == "A") %>% distinct(locus, genome, .keep_all=TRUE) %>% select(locus, genome, x=tip), C %>% filter(lineage == "Ap") %>% distinct(locus, genome, .keep_all=TRUE) %>% select(locus, genome, y=tip), by=c("locus","genome")), P, by=c("locus","genome"))) %>%
  inner_join(C %>% filter(sub == "Dionaea_A") %>% distinct(locus, .keep_all=TRUE) %>% select(locus, z=tip), by="locus") %>% mutate(s1=dist(locus, x, y) + og(locus, z), s2=dist(locus, x, z) + og(locus, y), s3=dist(locus, y, z) + og(locus, x)) %>% filter(!is.na(s1 + s2 + s3)) %>% mutate(lo=pmin(s1, s2, s3), n=(s1 < lo + TIE) + (s2 < lo + TIE) + (s3 < lo + TIE)) %>% filter(n == 1) %>% mutate(v=ifelse(s1 == lo, 1L, ifelse(s2 == lo, 2L, 3L)))
three <- c("A with A'", "A with Dionaea", "A' with Dionaea"); q <- TW[TW$genome == "Drosera_regia", ]; add(row("regia's A and A', Dionaea's A: who pairs", q$locus, q$v, three))
q <- TW %>% filter(genome %in% CORE) %>% count(locus, v) %>% group_by(locus) %>% filter(n == max(n)) %>% filter(n() == 1) %>% ungroup(); add(row("the core's A and A', Dionaea's A: who pairs", q$locus, q$v, three))
cat("\n  2. Does it matter? Results locus by locus, with all tested loci and without those with an older duplicate\n\n"); pr(T)

# ---------------- 3. the matrix behind the time tree: loci with 9 of the 18 units or more. Joined end to end, sites are averaged and not distances: so the
# distances become shares of changed sites first (Jukes-Cantor), and their mean becomes a distance again
U <- C %>% distinct(locus, sub) %>% group_by(locus) %>% summarise(units=n(), nep=any(sub == "Nepenthes")) %>% filter(units >= 9, nep) %>% mutate(older=flag(locus)) %>% filter(!is.na(older))
S <- function(l) { m <- function(a, b) { x <- C %>% filter(locus %in% l, sub == a) %>% distinct(locus, .keep_all=TRUE) %>% select(locus, x=tip) %>% inner_join(C %>% filter(sub == b) %>% distinct(locus, .keep_all=TRUE) %>% select(locus, y=tip), by="locus"); d <- dist(x$locus, x$x, x$y); -.75*log(1 - mean(1 - exp(-4*d/3), na.rm=TRUE)) }
  c(mean(c(m("binata_A","binata_Ap"), m("paradoxa_A","paradoxa_Ap"), m("scorpioides_A","scorpioides_Ap"))), mean(c(m("capensis_A","binata_A"), m("capensis_A","paradoxa_A"), m("capensis_A","scorpioides_A"))), mean(c(m("capensis_Ap","binata_Ap"), m("capensis_Ap","paradoxa_Ap"), m("capensis_Ap","scorpioides_Ap")))) }
a <- S(U$locus); b <- S(U$locus[!U$older]); cat(sprintf("\n  3. The matrix behind the time tree: %s loci with 9 of the 18 units or more, %s of them (%.0f%%) with an older duplicate\n     the way from A to A' in the core species, against the way between capensis and the other three: %.2f with all loci, %.2f without them\n", fmt(nrow(U)), fmt(sum(U$older)), 100*mean(U$older), 2*a[1]/(a[2] + a[3]), 2*b[1]/(b[2] + b[3])))
cat("\n  wrote DR/out/DR56_older_duplicates.csv\n")
