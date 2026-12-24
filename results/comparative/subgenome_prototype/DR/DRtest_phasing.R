#!/usr/bin/env Rscript
# ============================================================================
# DRtest_phasing -- must hold before anything reads the A/B labels
#
# RULES  the product must agree with the segment calls it was made from. Any
#        FAIL stops the run (exit 1). Rules 1 to 5 are the bug of September
#        2026, when a join without the region gave genes to the wrong segment.
# FACTS  what the labels looked like before. A change is printed, not failed:
#        new input may move them, but it should be seen.
#
# IN  DR/out/DR02_segments.csv, DR02_gene_delta.csv, DR02_propagated_blocks.csv
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr) })
setwd(Sys.getenv("SUBG_BASE", getwd()))
bad <- 0
rule <- function(cond, msg, why="") { cat(sprintf("  %s  %s\n", if (isTRUE(cond)) "PASS" else "FAIL", msg)); if (!isTRUE(cond)) { bad <<- bad + 1; if (nzchar(why)) cat("        ", why, "\n") } }
fact <- function(cond, msg) cat(sprintf("  %s  %s\n", if (isTRUE(cond)) "same   " else "CHANGED", msg))
S  <- read_csv("DR/out/DR02_segments.csv", show_col_types=FALSE)
GD <- read_csv("DR/out/DR02_gene_delta.csv", show_col_types=FALSE) %>% mutate(mb=mid/1e6)
PB <- read_csv("DR/out/DR02_propagated_blocks.csv", show_col_types=FALSE)
AB <- S %>% filter(label %in% c("A","B")); big <- AB %>% filter(n >= 10)
key <- c("genome","chr","region")

cat("\n=== RULES ===\n")
miss <- big %>% anti_join(PB %>% distinct(genome, chr, region, label), by=c(key, "label"))
rule(nrow(miss) <= 0.03*nrow(big), sprintf("called segments that reach the genes: %d of %d", nrow(big)-nrow(miss), nrow(big)), paste(head(miss$segment, 5), collapse="  "))
new <- PB %>% distinct(genome, chr, region, label) %>% anti_join(AB, by=c(key, "label"))
rule(nrow(new) == 0, "no gene has a label that no segment of its ancestral chromosome has there", paste(head(paste(new$genome, new$chr, new$region, new$label), 5), collapse=" | "))
rule(!anyDuplicated(PB[c("genome","gene")]), "every gene has one label")
mm <- GD %>% inner_join(AB %>% select(all_of(key), mb_lo, mb_hi), by=key, relationship="many-to-many") %>% filter(mb >= mb_lo, mb <= mb_hi) %>% count(tip)
rule(all(mm$n == 1), "no measured gene falls into two segments of its ancestral chromosome", sprintf("%d do", sum(mm$n > 1)))
own <- GD %>% mutate(seg=AB$label[match(in_segment, AB$segment)]) %>% filter(!is.na(seg)) %>% inner_join(PB %>% select(genome, gene, label), by=c("genome","gene"))
rule(mean(own$seg == own$label) > 0.98, sprintf("measured genes whose block says the same as their segment: %.1f%%", 100*mean(own$seg == own$label)))
B  <- read_csv("DR/out/DR02_blocks.csv", show_col_types=FALSE)
B$own <- vapply(seq_len(nrow(B)), function(i) median(GD$delta[GD$genome == B$genome[i] & GD$chr == B$chr[i] & GD$region == B$region[i] & GD$mb > B$first_mb[i] - 1e-6 & GD$mb < B$last_mb[i] + 1e-6]), 0)
rule(all(B$own*ifelse(B$label == "A", -1, 1) > 0), sprintf("blocks whose own genes have their median on the side of the label: %d of %d", sum(B$own*ifelse(B$label == "A", -1, 1) > 0), nrow(B)))
cv <- PB %>% count(genome)
rule(nrow(cv) == 5 && all(cv$n > 5000), "all five species have over 5,000 labelled genes", paste(cv$genome, cv$n, collapse="  "))

cat("\n=== FACTS FROM SEPTEMBER ===\n")
labs <- function(g, ch) unique(PB$label[PB$genome==g & PB$chr==ch])
fact(setequal(labs("Drosera_regia", "chr5_collapsed"), c("A","B")), "regia chr5_collapsed carries A and B")
fact(n_distinct(PB$region[PB$genome=="Drosera_binata" & PB$chr=="chr5_hap1"]) >= 2, "binata chr5_hap1 carries two ancestral chromosomes")
r3 <- AB %>% group_by(genome, region) %>% summarise(n=n(), A=sum(label=="A"), .groups="drop") %>% filter(n == 3)
fact(nrow(r3) == 19 && sum(r3$A == 2) == 18, sprintf("regions with three segments: %d, of which 2 A + 1 B: %d (were 19 and 18)", nrow(r3), sum(r3$A == 2)))
cat(sprintf("\n  %s\n", if (bad) sprintf("*** %d RULE%s BROKEN ***", bad, if (bad > 1) "S" else "") else "all rules hold"))
quit(status=as.integer(bad > 0))
