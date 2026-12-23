#!/usr/bin/env Rscript
# ============================================================================
# DR00b — does every piece of every chromosome go into the phasing once?
#
# WHY
#   The phasing reads one chromosome set per species (config/genespace.csv).
#   Copies per locus only mean something if every piece of the genome is in
#   that set once: a piece that is in with both haplotypes doubles its copies,
#   a piece that is in with neither loses them. D. paradoxa's hap1 does both,
#   because its haplotypes join the chromosome arms differently.
#
# WHAT IT SHOWS
#   1  every chromosome of the species with separate haplotypes (paradoxa,
#      binata, scorpioides), from gene families with one gene per haplotype:
#      how many of a family's alleles are in the set? 1 = once, 2 = twice,
#      0 = never. Read along each chromosome in bins of 40 genes (more if the
#      data are noisy), each called by a clear majority. paradoxa is tested with
#      the current and the new set.
#   2  the same question from dS, for all five Drosera, current input: pairs of
#      chromosomes sharing many loci at allele-level dS. Alleles sit at ~0.02,
#      capensis's own recent polyploidy at ~0.1, old homeologs at ~1.3.
#   3  what it does to the result: A and B copies per 100 loci, paradoxa as it
#      is and with the doubled piece counted once, next to binata and
#      scorpioides; and which regions the never-in piece carries.
#   Reads only. DR00b_doubled_arms.csv lists every problem; the GENESPACE
#   launcher does not start while it holds one that the new set leaves open.
#
# IN   ../../../config/genespace.csv, DR/locus_meta.tsv, DR/out/pairwise_ks.csv,
#      DR/out/DR02_propagated_blocks.csv, ../genespace/results/combBed.txt,
#      ../orthofinder/out/Results_drosera/Orthogroups/Orthogroups.tsv (all
#      haplotypes), ../../<species>/annotation/final/<species>.final.gff3
# OUT  DR/out/DR00b_doubled_arms.csv, DR/out/DR00b_copies_by_region.csv
# FIG  DR/fig/DR00b_chromosomes.png, DR/fig/DR00b_copies.png
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr); library(ggplot2) })
options(width=170, dplyr.summarise.inform=FALSE, warn=1)
setwd(Sys.getenv("SUBG_BASE", getwd()))
NEW <- "^(chr1_hap2|chr2_hap1|chr[3-6]_hap1)$"              # the new set for paradoxa
SIZES <- c(40, 80, 160); ALLELE <- 0.05; TWIN <- 0.25; MINLOCI <- 20
SPP <- c("regia", "binata", "scorpioides", "paradoxa", "capensis")
HAP <- c("Drosera_paradoxa", "Drosera_binata", "Drosera_scorpioides")
OGF <- "../orthofinder/out/Results_drosera/Orthogroups/Orthogroups.tsv"
gff <- function(sp) sprintf("../../%s/annotation/final/%s.final.gff3", sp, sp)
CFG <- read.csv("../../../config/genespace.csv", stringsAsFactors=FALSE); RX <- setNames(CFG$chr_regex, CFG$species_id)
need <- c(OGF, gff(HAP)); if (any(!file.exists(need))) stop("not found: ", paste(need[!file.exists(need)], collapse=" "))
hr <- function(t) cat(sprintf("\n%s\n%s\n%s\n", strrep("=",70), t, strrep("=",70)))
pr <- function(d) print(as.data.frame(d), row.names=FALSE)
natural <- function(x) x[order(as.numeric(gsub("^chr|_.*$", "", x)), x)]

hr("1. EVERY CHROMOSOME: IN ONCE, TWICE OR NEVER?")
h <- sub("\r$", "", strsplit(readLines(OGF, 1), "\t")[[1]])
ix <- match(c("Orthogroup", HAP, "Nepenthes_gracilis"), h); if (anyNA(ix)) stop("Orthogroups.tsv lacks a column: ", paste(h, collapse=" "))
OG <- read_tsv(OGF, col_types=cols(.default=col_character()), col_select=all_of(ix)) %>% setNames(c("og", HAP, "nep"))
one <- lapply(regmatches(OG$nep, gregexpr("chr[0-9]+_dom", OG$nep)), unique)
OG$region <- NA_character_; k1 <- !is.na(OG$nep) & lengths(one) == 1; OG$region[k1] <- unlist(one[k1])
genes_of <- function(sp) {                                  # every gene of the species with its family and position
  POS <- read.delim(pipe(sprintf("awk -F'\\t' '$3 == \"gene\" { n = split($9, a, \";\"); for (i = 1; i <= n; i++) if (a[i] ~ /^ *ID=/) { sub(/^ *ID=/, \"\", a[i]); print a[i] \"\\t\" $1 \"\\t\" ($4+$5)/2e6; break } }' '%s'", gff(sp))),
                    header=FALSE, col.names=c("gene", "chr", "mb"), stringsAsFactors=FALSE) %>% filter(grepl("_hap[0-9]+$", chr))
  G <- OG %>% select(og, region, id=all_of(sp)) %>% filter(!is.na(id)) %>% separate_rows(id, sep=", ") %>%
    mutate(gene=sub("\\.t[0-9]+$", "", sub("^.*[|@]", "", trimws(id)))) %>% select(-id)
  hit <- mean(G$gene %in% POS$gene); if (hit < 0.8) stop(sprintf("%s: only %.0f%% of OrthoFinder's genes are in its GFF3", sp, 100*hit))
  list(G=inner_join(G, POS, by="gene"), end=tapply(POS$mb, POS$chr, max))
}
alleles <- function(G) { H <- n_distinct(sub("^.*_hap", "", G$chr))   # one gene per haplotype, on different chromosomes,
  G %>% group_by(og) %>% filter(n() >= max(2, H - 1), n() <= H, n_distinct(chr) == n(), any(grepl("_rnasupp$", gene))) %>% ungroup() }   # at least one with RNA support
settle <- function(v) { u <- v == "unclear"; one <- which(u & !c(FALSE, head(u, -1)) & !c(tail(u, -1), FALSE))   # a lone mixed bin (a border)
  if (length(v) > 1) for (i in one) v[i] <- if (i > 1) v[i - 1] else v[i + 1]; v }                                # takes its neighbour's call
need_share <- function(n) 0.5 + 1.1/sqrt(n)                          # a random mix passes this in ~1% of bins (40 genes: 67%, 160: 59%)
bins <- function(X, A, rx, size) A %>% mutate(inn=grepl(rx, chr)) %>% group_by(og) %>% mutate(k=sum(inn)) %>% ungroup() %>%
  arrange(chr, mb) %>% group_by(chr) %>% mutate(bin=pmin((row_number() - 1) %/% size, max(n() %/% size - 1, 0))) %>%
  group_by(chr, bin) %>% summarise(lo=min(mb), hi=max(mb), genes=n(), never=mean(k == 0), once=mean(k == 1), twice=mean(k > 1)) %>%
  group_by(chr) %>% mutate(from=ifelse(bin == min(bin), 0, (lo + lag(hi))/2), to=ifelse(bin == max(bin), X$end[chr], (hi + lead(lo))/2)) %>%
  mutate(m=need_share(genes), call=settle(ifelse(twice > m, "twice", ifelse(never > m, "never", ifelse(once > m, "once", "unclear"))))) %>%
  ungroup() %>% mutate(goes_in=grepl(rx, chr))
lost <- function(B) with(B, 100*sum((to - from)[call == "unclear"])/sum(to - from))
size_for <- function(X, A, rx) { for (z in SIZES) if (lost(bins(X, A, rx, z)) <= 5) break; z }   # wider bins if the data are noisy
pieces <- function(B) B %>% arrange(chr, bin) %>% group_by(chr) %>% mutate(run=cumsum(call != lag(call, default=first(call)))) %>%
  group_by(chr, goes_in, run, call) %>% summarise(from=min(from), to=max(to), genes=sum(genes), nbin=n()) %>% ungroup() %>%
  mutate(share=100*(to - from)/sum((to - from)[goes_in]))
line <- function(P) P %>% arrange(chr, run) %>% group_by(chr, goes_in) %>%
  summarise(txt=if (n() == 1) paste("all", call) else paste(sprintf("%s %.0f-%.0f", call, from, to), collapse=", ")) %>% ungroup()
bad   <- function(P) P %>% filter(call %in% c("twice", "never"), share >= 1)              # at least 1% of the set: must be fixed first
minor <- function(P) P %>% filter(call == "unclear" | (call != "once" & share < 1))       # small or not resolved: listed, not blocking
span  <- function(P) paste(sprintf("%s %s %.0f-%.0f Mb", P$call, P$chr, P$from, P$to), collapse=", ")
PROB <- list(); note <- function(P, name) PROB[[length(PROB) + 1]] <<- bad(P) %>%
  transmute(species=name, problem=call, where=sprintf("%s %.0f-%.0f Mb", chr, from, to), genes=as.integer(genes))
XP <- genes_of(HAP[1]); AP <- alleles(XP$G); if (!nrow(AP)) stop("no paradoxa families with one gene per haplotype in ", OGF)
Z <- size_for(XP, AP, NEW); B_now <- bins(XP, AP, RX[[HAP[1]]], Z); B_new <- bins(XP, AP, NEW, Z); P_now <- pieces(B_now); P_new <- pieces(B_new)
agree <- function(B) 100*median(pmax(B$once, B$twice, B$never))
note(P_now, "paradoxa"); note(P_new, "paradoxa_new_set")
if (lost(B_new) > 5) PROB[[length(PROB) + 1]] <- tibble(species="paradoxa_new_set", problem="unclear",
  where=sprintf("%.0f%% of the 12 chromosomes cannot be called", lost(B_new)), genes=nrow(AP))   # too noisy to give a green light
cat(sprintf("  D. paradoxa, all %d chromosomes, Mb (%d genes from families with one gene per haplotype, read in bins\n  of %d; in a typical bin %.0f%% of them agree):\n\n",
            n_distinct(AP$chr), nrow(AP), Z, agree(B_new)))
T1 <- full_join(line(P_now) %>% transmute(chr, now=ifelse(goes_in, "IN", "-"), pieces_now=txt),
                line(P_new) %>% transmute(chr, new=ifelse(goes_in, "IN", "-"), pieces_new=txt), by="chr")
pr(T1[match(natural(T1$chr), T1$chr), ])
cat("\n  IN = goes into the phasing. For a chromosome left out, 'once' means that its other copy is in.\n\n")
UNT <- character(0)
for (sp in HAP[-1]) { X <- genes_of(sp); A <- alleles(X$G)
  if (!nrow(A)) { UNT <- c(UNT, sub("Drosera_", "", sp)); cat("  ", sp, ": only one haplotype in the OrthoFinder table, cannot be tested here\n", sep=""); next }
  P <- pieces(bins(X, A, RX[[sp]], size_for(X, A, RX[[sp]]))); s <- sub("Drosera_", "", sp); note(P, s)
  cat(sprintf("  %s, set %s, all %d chromosomes (%d genes): %s\n", s, RX[[sp]], n_distinct(A$chr), nrow(A),
              if (nrow(bad(P))) paste("PROBLEM:", span(bad(P))) else "every piece in once"))
  if (nrow(minor(P))) cat("     small (< 1% of the set) or unclear, not blocking:", span(minor(P)), "\n") }

hr("2. THE SAME FROM dS: ALL FIVE DROSERA, CURRENT INPUT")
BED <- read.table("../genespace/results/combBed.txt", header=TRUE, sep="\t", quote="", comment.char="",
                  stringsAsFactors=FALSE) %>% transmute(tip=paste0(genome, "@", id), chr, mb=(start+end)/2e6)
K <- read_csv("DR/out/pairwise_ks.csv", show_col_types=FALSE) %>%
  filter(sp1 == sp2, grepl("^Drosera_", sp1), !is.na(dS), dS >= 0, dS < TWIN, codons >= 100) %>%
  inner_join(BED %>% rename(seq1=tip, chr1=chr, mb1=mb), by="seq1") %>%
  inner_join(BED %>% rename(seq2=tip, chr2=chr, mb2=mb), by="seq2") %>%
  filter(chr1 != chr2 | abs(mb1 - mb2) > 5)                 # not tandem copies
sw <- K$chr1 > K$chr2
K <- K %>% mutate(species=sub("^Drosera_", "", sp1), X=ifelse(sw, chr2, chr1), x=ifelse(sw, mb2, mb1),
                  Y=ifelse(sw, chr1, chr2), y=ifelse(sw, mb1, mb2))
PAIR <- K %>% group_by(species, X, Y) %>%
  summarise(loci=n_distinct(anchor), median_dS=round(median(dS), 3),
            X_Mb=sprintf("%.0f-%.0f", quantile(x, .02), quantile(x, .98)),
            Y_Mb=sprintf("%.0f-%.0f", quantile(y, .02), quantile(y, .98))) %>% ungroup() %>% filter(loci >= MINLOCI)
DBL <- PAIR %>% filter(median_dS < ALLELE)
cat(sprintf("  chromosome pairs sharing >= %d loci at median dS < %.2f:\n", MINLOCI, ALLELE))
for (s in SPP) {
  d <- DBL %>% filter(species == s); r <- PAIR %>% filter(species == s, median_dS >= ALLELE)
  if (nrow(d)) { cat(sprintf("\n  %s: %d pair(s) holding the same piece twice\n", s, nrow(d))); pr(d); cat("\n") }
  else cat(sprintf("  %s: none%s\n", s, if (nrow(r)) sprintf(
    " (%d pairs at median dS %.2f: recent polyploidy, not alleles)", nrow(r), median(r$median_dS)) else ""))
}
PROB[[length(PROB) + 1]] <- DBL %>% transmute(
  species=as.character(ifelse(species == "paradoxa" & grepl(NEW, X) & grepl(NEW, Y), "paradoxa_new_set", species)),
  problem="twice (dS)", where=paste(X, X_Mb, "=", Y, Y_Mb, "Mb"), genes=as.integer(loci))
PROB <- bind_rows(PROB); write_csv(PROB, "DR/out/DR00b_doubled_arms.csv")

hr("3. WHAT IT DOES TO THE RESULT")
DROP <- bad(P_now) %>% filter(call == "twice", goes_in, !grepl(NEW, chr))    # the doubled piece the new set leaves out
GAP  <- bad(P_now) %>% filter(call == "never")                              # pieces the current set misses
inside <- function(P, ch, mb) { r <- rep(FALSE, length(ch)); for (i in seq_len(nrow(P))) r <- r | (ch == P$chr[i] & mb >= P$from[i] & mb <= P$to[i]); r }
LOC <- read_tsv("DR/locus_meta.tsv", show_col_types=FALSE) %>% distinct(locus, tip, .keep_all=TRUE)
PB  <- read_csv("DR/out/DR02_propagated_blocks.csv", show_col_types=FALSE) %>% transmute(tip=paste0(genome, "@", gene), label)
NLOC <- LOC %>% filter(grepl("^chr[0-9]+_dom-", locus)) %>% distinct(locus) %>%
  mutate(region=sub("-.*$", "", locus)) %>% count(region, name="loci")
lev <- natural(NLOC$region)
TIP <- LOC %>% mutate(sp=sub("^Drosera_", "", genome), region=sub("-.*$", "", locus)) %>%
  filter(sp %in% c("binata", "scorpioides", "paradoxa"), region %in% lev) %>%
  inner_join(PB, by="tip") %>% inner_join(BED %>% select(tip, mb), by="tip")
dup <- TIP$sp == "paradoxa" & inside(DROP, TIP$chr, TIP$mb)
SETS <- bind_rows(TIP, TIP[TIP$sp == "paradoxa" & !dup, ] %>% mutate(sp="counted_once"))
CN <- SETS %>% count(sp, region, label) %>%
  complete(sp, region=lev, label=c("A", "B"), fill=list(n=0)) %>%
  inner_join(NLOC, by="region") %>% mutate(per100=100*n/loci) %>%
  select(region, label, loci, sp, per100) %>% pivot_wider(names_from=sp, values_from=per100) %>%
  mutate(relatives=(binata + scorpioides)/2, r_now=paradoxa/relatives, r_once=counted_once/relatives,
         twice=r_now - r_once > 0.2, missing=r_once < 0.75,
         note=ifelse(twice & missing, "TWICE, and still short", ifelse(twice, "TWICE", ifelse(missing, "MISSING", ""))),
         region=factor(region, lev)) %>% arrange(label, region)
cat("  labelled copies per 100 Nepenthes-anchored loci. counted_once: paradoxa with the doubled piece\n")
cat("  counted once. r_now, r_once: paradoxa relative to the mean of binata and scorpioides (1 = like them).\n\n")
pr(CN %>% transmute(region, label, loci, binata=round(binata, 1), scorpioides=round(scorpioides, 1), paradoxa=round(paradoxa, 1),
                    counted_once=round(counted_once, 1), r_now=sprintf("%.2f", r_now), r_once=sprintf("%.2f", r_once), note))
three <- function(s) { d <- SETS %>% filter(sp == s) %>% count(locus, label) %>%
    pivot_wider(names_from=label, values_from=n, values_fill=0) %>% filter(A + B == 3)
  sprintf("%-13s %4d three-copy loci: AAB %5.1f%%  ABB %5.1f%%  AAA %5.1f%%   | all labelled copies A:B = %.2f",
          s, nrow(d), 100*mean(d$A == 2), 100*mean(d$A == 1), 100*mean(d$A == 3),
          sum(SETS$sp == s & SETS$label == "A") / sum(SETS$sp == s & SETS$label == "B")) }
cat("\n"); for (s in c("binata", "scorpioides", "paradoxa", "counted_once")) cat("  ", three(s), "\n", sep="")
write_csv(CN, "DR/out/DR00b_copies_by_region.csv")
QT <- bind_rows(lapply(seq_len(nrow(GAP)), function(i) XP$G %>% filter(!is.na(region), inside(GAP[i, ], chr, mb)) %>% count(region) %>%
  mutate(piece=sprintf("%s %.0f-%.0f", GAP$chr[i], GAP$from[i], GAP$to[i]), share=100*n/sum(n))))
if (nrow(QT)) { cat("\n  the pieces that are never in: which Nepenthes chromosome their genes belong to (%)\n\n")
  pr(QT %>% group_by(piece) %>% mutate(genes=sum(n)) %>% ungroup() %>% transmute(piece, genes, region=factor(region, lev), share=round(share)) %>%
       filter(!is.na(region)) %>% arrange(region) %>% pivot_wider(names_from=region, values_from=share, values_fill=0) %>% arrange(piece)) }

hr("READING")
say <- function(name) { p <- PROB %>% filter(species == name)
  if (!nrow(p)) ifelse(name %in% c("regia", "capensis", UNT), "nothing in twice (no second haplotype to look for missing pieces)", "every piece in once") else paste(sprintf("%s: %s", p$problem, p$where), collapse="; ") }
cat("  paradoxa now    :", say("paradoxa"), "\n  paradoxa new set:", say("paradoxa_new_set"), "\n")
for (s in setdiff(SPP, "paradoxa")) cat(sprintf("  %-16s: %s\n", s, say(s)))
MISS <- CN %>% filter(missing)
for (i in seq_len(nrow(MISS))) { rg <- as.character(MISS$region[i]); q <- if (nrow(QT)) QT %>% filter(region == rg) %>% pull(share) else numeric(0)
  cat(sprintf("  %s, %s copies at %.0f%% of its relatives; %s\n", rg, MISS$label[i], 100*MISS$r_once[i],
              if (length(q)) sprintf("the never-in pieces carry it (%s of their genes)", paste(sprintf("%.0f%%", q), collapse=" / ")) else "NOT on a never-in piece")) }
open <- PROB %>% filter(species != "paradoxa"); mn <- minor(P_new)
if (nrow(mn)) cat("  new set, small or unclear, not blocking:", span(mn), "\n")
cat(sprintf("\n  >>> %s\n", if (nrow(open)) "STOP: something is still open with the new set (above). The launcher will not start." else
  "GO: with the new set every piece of paradoxa's chromosomes goes in once, and no other species needs a fix."))

# ---- figure 1: the chromosomes ----
ch <- rev(natural(unique(B_now$chr)))
M <- bind_rows(B_now %>% mutate(set="now: hap1"), B_new %>% mutate(set="new: chr1_hap2 instead of chr1_hap1")) %>%
  mutate(set=factor(set, unique(set)), y=match(chr, ch), call=factor(call, c("once", "twice", "never", "unclear")))
if (identical(RX[[HAP[1]]], NEW)) M <- M %>% filter(set == levels(set)[2])
p1 <- ggplot(M) + geom_rect(aes(xmin=from, xmax=to, ymin=y - .34, ymax=y + .34, fill=call)) +
  geom_rect(data=~filter(.x, call == "unclear"), aes(xmin=from, xmax=to, ymin=y - .34, ymax=y + .34), fill="white", colour="#888780", linewidth=.3) +
  geom_point(data=~distinct(filter(.x, goes_in), set, y), aes(x=-14, y=y), size=2.6, colour="#2C2C2A") +
  scale_fill_manual(values=c(once="#D3D1C7", twice="#534AB7", never="#D4537E", unclear="#FFFFFF"), drop=TRUE, name="this piece goes in",
                    guide=guide_legend(override.aes=list(colour="#888780", linewidth=.2))) +
  scale_y_continuous(breaks=seq_along(ch), labels=ch, expand=expansion(add=.4)) +
  scale_x_continuous(expand=expansion(mult=c(.02, .02))) + facet_wrap(~set) +
  labs(title="Does every piece of D. paradoxa go into the phasing once?",
       subtitle="dot = this chromosome goes in; colour from gene families with one gene per haplotype", x="Mb", y=NULL) +
  theme_minimal(11) + theme(legend.position="top", legend.justification="left", panel.grid=element_blank(),
                            strip.text=element_text(hjust=0, face="bold"), plot.title=element_text(face="bold"), plot.title.position="plot")
ggsave("DR/fig/DR00b_chromosomes.png", p1, width=9.5, height=4.8, dpi=170, bg="white")

# ---- figure 2: copies per region; open circle = now, filled = counted once (one filled point where they agree) ----
F1 <- CN %>% mutate(lo=pmin(binata, scorpioides), hi=pmax(binata, scorpioides), panel=paste(label, "copies"),
                    x=as.numeric(region), moved=abs(paradoxa - counted_once) > 0.03*pmax(paradoxa, 1))
top <- F1 %>% group_by(panel) %>% summarise(ymax=max(hi, paradoxa)) %>% ungroup()
F1 <- F1 %>% left_join(top, by="panel") %>% mutate(pad=0.012*ymax)
S1 <- "now"; S2 <- "doubled piece counted once"
p2 <- ggplot(F1, aes(x)) +
  geom_rect(aes(xmin=x - .32, xmax=x + .32, ymin=lo - pad, ymax=hi + pad), fill="#D3D1C7") +
  geom_segment(data=~filter(.x, moved), aes(xend=x, y=paradoxa, yend=counted_once), colour="#888780", linewidth=0.5) +
  geom_point(data=~filter(.x, moved), aes(y=paradoxa, colour=label, shape=S1), fill="white", size=3.4, stroke=1.2) +
  geom_point(aes(y=counted_once, colour=label, shape=S2), size=3.4) +
  geom_text(data=~filter(.x, twice), aes(y=paradoxa, label="in twice"), hjust=0, nudge_x=.2, size=3.3, colour="#444441") +
  geom_text(data=~filter(.x, missing), aes(y=counted_once, label="missing"), hjust=0, nudge_x=.2, size=3.3, colour="#444441") +
  scale_colour_manual(values=c(A="#1D9E75", B="#D85A30"), guide="none") +
  scale_shape_manual(values=setNames(c(21, 16), c(S1, S2)), breaks=c(S1, S2), name="D. paradoxa",
                     guide=guide_legend(override.aes=list(colour="#444441", fill="white"))) +
  scale_x_continuous(breaks=seq_along(lev), labels=lev, expand=expansion(add=c(.5, .9))) +
  facet_wrap(~panel, ncol=1, scales="free_y") + expand_limits(y=0) +
  labs(title="What that does to D. paradoxa's copy counts, region by region",
       subtitle="grey box: its relatives D. binata and D. scorpioides (region = Nepenthes chromosome)",
       x=NULL, y="labelled copies per 100 loci") +
  theme_minimal(11) + theme(legend.position="top", legend.justification="left", panel.grid.minor=element_blank(),
                            panel.grid.major.x=element_blank(), strip.text=element_text(hjust=0, face="bold"),
                            plot.title=element_text(face="bold"), plot.title.position="plot")
ggsave("DR/fig/DR00b_copies.png", p2, width=8.5, height=6.2, dpi=170, bg="white")
cat("\n  wrote DR/fig/DR00b_chromosomes.png, DR/fig/DR00b_copies.png, DR/out/DR00b_doubled_arms.csv, DR/out/DR00b_copies_by_region.csv\n")
