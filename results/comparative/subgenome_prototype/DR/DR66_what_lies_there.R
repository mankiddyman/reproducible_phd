#!/usr/bin/env Rscript
# DR66 -- what lies in the rearrangements that D. regia shares with the core species?
#
# SETS     DR65 finds the chromosomes of regia on which two ancestral chromosomes are joined that
#          are joined in all four core species too
#   shared      the same two subgenomes meet in all five sundews
#   look-alikes the same two chromosomes, but other subgenomes
#   near        the 100 genes on either side of these joins
#   core-like B regia's B genes that sit next to the core species in their gene tree, wherever they are
# 1 GENE TREES  Had a joined chromosome come over from the core species, its genes would sit next to
#          them more often than regia's other genes. One vote per gene (DR44). And if any stretch of
#          the genome had come over, neighbouring genes would vote alike
# 2 FUNCTION    Four groups, fixed before the first look:
#   centromere    the 48 genes of the gene scan's panel: centromere, kinetochore, checkpoint, cohesion
#   digestion     enzymes of the classes found in the trap fluid of Dionaea (Schulze et al. 2012,
#                 doi:10.1074/mcp.M112.021006): proteases, chitinase, glucanase, RNase T2, phosphatase
#   traps         leaf, trichome and upper/lower side development. A trap is a leaf, tentacles are glands
#   regulation    transcription factors
#          and after them every GO term with 10 to 500 genes (5 to 500 for the core-like B genes)
# CONTROL  as many genes, but from random places of regia's genome, in stretches of 200 neighbours:
#          neighbours often do the same, so a single cluster of genes must not make a set look special.
#          For the core-like B genes: the votes shuffled among B genes that evolve at the same speed
# CORRECTED p   groups: Holm, over all sets and groups. GO terms: how often the best of all terms of a
#          random set looks at least as good, times five, for the five sets. A result is a corrected
#          p below 0.05, nothing else
#
# GO terms: FANTASIA gives a protein the terms of the most similar protein with a known function.
# None of them was tested in a sundew. A gene also has all terms above its own. Tandem copies count once
#
# IN   DR/out/DR65_joins.csv, DR44_votes.csv, DR35_copies.csv, DR/locus_meta.tsv, ../genespace/results/combBed.txt,
#      results/Drosera_regia/annotation (final proteins, FANTASIA), results/comparative/gene_scan/analysis/panel/members.tsv,
#      DR/ext/go-basic.obo (fetched once, if it is not there)
# OUT  DR/out/DR66_sets.csv, DR66_go_terms.csv, DR66_genes.csv, DR/fig/trees/17_what_lies_there.png
# RUN  Rscript DR/DR66_what_lies_there.R          under a minute
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr) }); options(width=200, dplyr.summarise.inform=FALSE, timeout=300)
setwd(Sys.getenv("SUBG_BASE", getwd())); source("DR/phasing_functions.R"); NOTE <- Sys.getenv("FIG_NOTE"); set.seed(66); ROUNDS <- 1000; NEAR <- 100; LONG <- 200; ME <- "Drosera_regia"
ANN <- file.path("../..", ME, "annotation"); PANEL <- "../gene_scan/analysis/panel/members.tsv"; OBO <- "DR/ext/go-basic.obo"; core <- c("binata","paradoxa","scorpioides","capensis")
rd <- function(f) as.data.frame(read_csv(file.path("DR/out", f), show_col_types=FALSE)); nr <- function(v) as.integer(sub("\\D*(\\d+).*", "\\1", v)); fmt <- function(x) format(x, big.mark=",", trim=TRUE); say <- function(v) if (length(v)) paste(v, collapse=", ") else "none"
ROOTS <- list(digestion=c("GO:0004190","GO:0004197","GO:0004185","GO:0004568","GO:0042973","GO:0033897","GO:0003993"), traps=c("GO:0048366","GO:2000024","GO:0010026","GO:0009955","GO:2000011"), regulation="GO:0003700")
GROUP <- c(centromere="centromere, kinetochore, cohesion", digestion="digestive enzymes", traps="leaf and gland development", regulation="transcription factors")

# ---- 1. the joins that regia shares
J <- rd("DR65_joins.csv"); all4 <- function(v) Reduce(intersect, lapply(core, function(s) setdiff(unique(v[J$species == s]), NA)))
R <- J[J$species == "regia" & J$ancestral %in% all4(J$ancestral), ]; R$same <- R$subgenomes %in% all4(J$subgenomes); by_nr <- function(v) { v <- unique(v); v[order(nr(v))] }
SHARED <- by_nr(R$chr[R$same]); ALIKE <- setdiff(by_nr(R$chr[!R$same]), SHARED); if (!length(SHARED) || !length(ALIKE)) stop("DR65 has no chromosome of one of the two kinds")
on_chr <- function(k) paste0("chr", say(nr(k))); cat(sprintf("\n  shared: %s (%s)\n  look-alikes: %s (%s)\n", on_chr(SHARED), say(unique(R$subgenomes[R$chr %in% SHARED & R$same])), on_chr(ALIKE), say(unique(R$subgenomes[R$chr %in% ALIKE]))))

# ---- 2. the gene trees
C <- rd("DR35_copies.csv") %>% filter(genome == ME, !is.na(sub)) %>% mutate(part=sub("regia_", "", sub)) %>% arrange(locus, part, mb) %>% distinct(locus, part, .keep_all=TRUE)
V <- rd("DR44_votes.csv") %>% inner_join(C %>% select(locus, part, gene, chr, mb), by=c("locus","part")); three <- function(w) tabulate(V$vote[w], 3)      # 1 next to Dionaea, 2 next to the core species, 3 neither
W1 <- bind_rows(lapply(list(c("B","s"), c("Ap","s"), c("A","s"), c("B","l"), c("Ap","l"), c("A","l")), function(x) { p <- V$part == x[1]; k <- if (x[2] == "s") SHARED else ALIKE; a <- three(p & V$chr %in% k); b <- three(p & !V$chr %in% k); if (sum(a) < 10) return(NULL)
  data.frame(set=if (x[2] == "s") "shared" else "look-alikes", part=x[1], chr=on_chr(intersect(k, V$chr[p])), genes=sum(a), dio=a[1]/sum(a), core=a[2]/sum(a), genes_e=sum(b), dio_e=b[1]/sum(b), core_e=b[2]/sum(b), p=fisher.test(rbind(a, b)[, 1:2])$p.value) })); W1$holm <- p.adjust(W1$p, "holm")
cat("\n  1. WHO IS NEXT TO REGIA'S GENES THERE? % next to Dionaea / next to the core species, and on all other chromosomes\n     p: Dionaea against core species, and corrected for all tests\n\n")
pc <- function(x) sprintf("%.0f", 100*x); print(W1 %>% transmute(set, `regia's genes`=paste0(sub("Ap", "A'", part), " on ", chr), n=genes, there=paste(pc(dio), pc(core), sep=" / "), elsewhere=paste(pc(dio_e), pc(core_e), sep=" / "), p=sprintf("%.2f", p), corrected=sprintf("%.2f", holm)), row.names=FALSE)

# does the signal sit in stretches at all? Then neighbouring B genes would give the same answer more often than shuffled ones
b <- V[V$part == "B", ]; b <- b[order(nr(b$chr), b$chr, b$mb), ]; alike <- function(v) { s <- c(0, 0); for (k in 1:10) if (nrow(b) > k) { i <- seq_len(nrow(b) - k); ok <- b$chr[i] == b$chr[i + k]; s <- s + c(sum(v[i][ok] == v[i + k][ok]), sum(ok)) }; s[1]/s[2] }; z <- replicate(ROUNDS, alike(ave(b$vote, b$chr, FUN=function(v) v[sample.int(length(v))])))
cat(sprintf("\n     do neighbouring B genes agree (up to 10 votes apart)? %.1f%% of the pairs, shuffled %.1f%% (%.1f to %.1f), p = %.3f\n     B genes next to the core species: %d. Next to neither: %d. So slow sorting alone explains about %d of the first, and about %d are too many\n", 100*alike(b$vote), 100*mean(z), 100*quantile(z, .025), 100*quantile(z, .975), (1 + sum(z >= alike(b$vote)))/(ROUNDS + 1), sum(b$vote == 2), sum(b$vote == 3), min(sum(b$vote == 3), sum(b$vote == 2)), max(0, sum(b$vote == 2) - sum(b$vote == 3))))

# ---- 3. regia's genes, their terms and groups
G <- read_genes() %>% filter(genome == ME, rep) %>% arrange(nr(chr), chr, mb) %>% as.data.frame(); N <- nrow(G)
hd <- grep("^>", readLines(file.path(ANN, "final", paste0(ME, ".final.proteins.fa"))), value=TRUE); tx <- sub("^>(\\S+).*", "\\1", hd); gn <- ifelse(grepl("gene=", hd), sub(".*gene=(\\S+).*", "\\1", hd), NA)
to_gene <- function(id) { g <- gn[match(id, tx)]; ifelse(!is.na(g), g, ifelse(id %in% gn, id, sub("\\.(t|p|mRNA)?\\d+$", "", id))) }; G$g <- to_gene(G$gene)
f <- file.path(ANN, "function/fantasia", paste0(ME, ".results.csv")); FA <- as.data.frame(read_csv(f, col_select=any_of(c("query_accession","accession","go_id")), col_types=cols(.default="c"), progress=FALSE)); FA$id <- trimws(FA[[intersect(c("query_accession","accession"), names(FA))[1]]]); FA <- FA[grepl("GO:", FA$go_id), ]
u <- unique(FA$id); FA$i <- match(to_gene(u)[match(FA$id, u)], G$g); FA <- FA[!is.na(FA$i), ]; one <- grepl("^GO:\\d{7}$", FA$go_id); more <- strsplit(gsub("[^GO:0-9]+", " ", FA$go_id[!one]), " +"); FA <- unique(rbind(data.frame(i=FA$i[one], go=FA$go_id[one]), data.frame(i=rep(FA$i[!one], lengths(more)), go=unlist(more)))); FA <- FA[grepl("^GO:\\d{7}$", FA$go), ]
if (length(unique(FA$i)) < .3*N) stop(sprintf("only %d of %d genes found in FANTASIA's table. Names there: %s. In GENESPACE: %s", length(unique(FA$i)), N, paste(head(u, 3), collapse=" "), paste(head(G$gene, 3), collapse=" ")))
# the GO tree: a term's parents (is_a, part_of), its name, and new numbers for old ones
if (!file.exists(OBO)) { dir.create("DR/ext", showWarnings=FALSE); t_ <- paste0(OBO, ".part"); for (w in c("https://current.geneontology.org/ontology/go-basic.obo", "https://purl.obolibrary.org/obo/go/go-basic.obo", "https://raw.githubusercontent.com/geneontology/go-ontology/master/src/ontology/go-edit.obo")) {
  if (file.exists(OBO)) break; try(download.file(w, t_, method="curl", quiet=TRUE, extra="-fsSL -m 280"), silent=TRUE); if (file.exists(t_) && file.size(t_) > 1e7) { file.rename(t_, OBO); cat("\n  fetched the GO tree from", w, "\n") } } }
if (!file.exists(OBO)) stop("the GO tree could not be fetched. Put go-basic.obo (geneontology.org) into ", normalizePath("DR/ext"), " and run this again")
o <- readLines(OBO); b <- cumsum(substr(o, 1, 1) == "["); w <- startsWith(o, "id: GO:"); id <- rep(NA_character_, max(b)); id[b[w]] <- substr(o[w], 5, 14); at <- function(key, from) { w <- startsWith(o, key) & b > 0; w[w] <- !is.na(id[b[w]]); data.frame(go=id[b[w]], x=if (is.na(from)) substring(o[w], nchar(key) + 1) else substr(o[w], from, from + 9)) }
UP <- rbind(at("is_a: GO:", 7), at("relationship: part_of GO:", 23)); NM <- at("name: ", NA); ALT <- at("alt_id: GO:", 9); DEAD <- at("is_obsolete: true", NA)$go; KIND <- at("namespace: ", NA); now <- ALT$go[match(FA$go, ALT$x)]; FA$go <- ifelse(is.na(now), FA$go, now); FA <- FA[FA$go %in% setdiff(NM$go, DEAD), ]
PA <- list2env(split(UP$x, UP$go)); ME_UP <- new.env(); above <- function(t) { v <- ME_UP[[t]]; if (is.null(v)) { v <- unique(c(t, unlist(lapply(PA[[t]], above)))); assign(t, v, ME_UP) }; v }
raw <- unique(FA$go); A <- lapply(raw, above); TERM <- unique(unlist(A)); A <- lapply(A, match, TERM); j <- match(FA$go, raw); code <- unique(rep(as.numeric(FA$i), lengths(A)[j])*1e6 + unlist(A[j])); TT <- data.frame(i=code %/% 1e6, t=code %% 1e6); rm(code, o, b, w)
G$go <- seq_len(N) %in% TT$i; has <- function(roots) seq_len(N) %in% TT$i[TT$t %in% match(roots, TERM)]
P <- as.data.frame(read_tsv(PANEL, show_col_types=FALSE, col_types=cols(.default="c"))) %>% filter(species == ME); G$unit <- P$unit[match(G$g, P$gene)]; G$centromere <- !is.na(G$unit); for (k in names(ROOTS)) G[[k]] <- has(ROOTS[[k]])
cat(sprintf("\n  regia: %s genes, %s with a GO term (%.0f%%), %s terms with the ones above them, GO tree %s\n  in the four groups: %s\n", fmt(N), fmt(sum(G$go)), 100*mean(G$go), fmt(length(unique(TT$t))), sub(".*releases/", "of ", c(grep("^data-version", readLines(OBO, 40), value=TRUE), "without a date")[1]), paste(sprintf("%s %s", vapply(names(GROUP), function(k) fmt(sum(G[[k]])), ""), GROUP), collapse="; ")))
if (sum(G$centromere) < 10) cat("  *** fewer than 10 genes of the panel found: do the names in", PANEL, "fit? e.g.", say(head(P$gene, 3)), "***\n")

# ---- 4. the sets
as_set <- function(i) { v <- rep(FALSE, N); v[i] <- TRUE; v }; near <- function(chr) { on <- rep(FALSE, N); for (r in which(R$chr %in% chr & R$same == (R$chr %in% SHARED))) { w <- which(G$chr == R$chr[r]); m <- sum(G$mb[w] < R$mb[r]); on[w[seq_along(w) > m - NEAR & seq_along(w) <= m + NEAR]] <- TRUE }; on }
B <- V[V$part == "B", ]; B$i <- match(to_gene(B$gene), G$g); B <- B[!is.na(B$i) & !duplicated(B$i), ]; B$third[is.na(B$third)] <- "none"
SETS <- list(shared=G$chr %in% SHARED, near_shared=near(SHARED), alike=G$chr %in% ALIKE, near_alike=near(ALIKE), like_B=as_set(B$i[B$vote == 2])); NAME <- c(shared="shared joins", near_shared="near them", alike="look-alikes", near_alike="near them", like_B="core-like B")

# ---- 5. count, and count again in random sets
# a random set is a choice of units. Unit: a stretch of 200 neighbours (cut anew in every tenth of the rounds), or a single B gene
draws <- function(s, rounds) { if (s == "like_B") return(list(list(unit=match(seq_len(N), B$i), pick=t(replicate(rounds, ave(B$vote, B$third, FUN=function(v) v[sample.int(length(v))]) == 2)) + 0)))
  lapply(1:10, function(k) { u <- (seq_len(N) + sample.int(LONG, 1)) %/% LONG + 1; full <- which(tabulate(u) >= LONG/2); m <- max(1, round(sum(SETS[[s]])/LONG)); list(unit=u, pick=t(replicate(rounds/10, seq_len(max(u)) %in% full[sample.int(length(full), m)])) + 0) }) }
per_unit <- function(d, i, t=rep(1, length(i)), nt=1) { n <- ncol(d$pick); u <- d$unit[i]; ok <- !is.na(u); d$pick %*% matrix(tabulate(u[ok] + (t[ok] - 1)*n, n*nt), n) }                                # rows: random sets, columns: terms
hyper <- function(k, K, n, N) phyper(k - 1, K, N - K, n, lower.tail=FALSE)
test <- function(s) { on <- SETS[[s]]; all <- if (s == "like_B") as_set(B$i) else rep(TRUE, N); a <- all & G$go; X <- TT[a[TT$i], ]; K <- tabulate(X$t, length(TERM)); keep <- which(K >= (if (s == "like_B") 5 else 10) & K <= 500); X <- X[X$t %in% keep, ]; X$t <- match(X$t, keep); K <- K[keep]; M <- sum(a); m <- sum(on & a)
  k <- tabulate(X$t[on[X$i]], length(keep)); p <- hyper(k, K, m, M); best <- unlist(lapply(draws(s, ROUNDS), function(d) { z <- per_unit(d, X$i, X$t, length(keep)); n <- as.vector(per_unit(d, which(a))); apply(matrix(hyper(z, rep(K, each=nrow(z)), rep(n, length(K)), M), nrow(z)), 1, min) }))
  terms <- data.frame(set=s, go=TERM[keep], name=NM$x[match(TERM[keep], NM$go)], kind=KIND$x[match(TERM[keep], KIND$go)], found=k, expected=round(K*m/M, 1), genes_in_all=K, p=p, corrected=pmin(1, length(SETS)*(1 + rowSums(outer(p, best, ">=")))/(ROUNDS + 1))) %>% arrange(p)
  D <- draws(s, 10*ROUNDS); gr <- bind_rows(lapply(names(GROUP), function(g) { u <- if (g == "centromere") all else a; if (!any(u & G[[g]])) return(data.frame(set=s, group=g, found=0, expected=0, low=0, high=0, p=1)); f <- unlist(lapply(D, function(d) per_unit(d, which(u & G[[g]]))/per_unit(d, which(u))))/(sum(u & G[[g]])/sum(u)); x <- sum(on & u & G[[g]]); e <- sum(on & u)*sum(u & G[[g]])/sum(u); data.frame(set=s, group=g, found=x, expected=e, low=unname(quantile(f, .025)), high=unname(quantile(f, .975)), p=(1 + sum(f >= x/e - 1e-9))/(length(f) + 1)) }))
  list(terms=terms, groups=gr) }
Z <- lapply(setNames(names(SETS), names(SETS)), test); GR <- bind_rows(lapply(Z, `[[`, "groups")); GR$corrected <- p.adjust(GR$p, "holm"); write_csv(GR, "DR/out/DR66_sets.csv"); GO <- bind_rows(lapply(Z, `[[`, "terms")); write_csv(GO, "DR/out/DR66_go_terms.csv")
IN <- as.data.frame(SETS); w <- rowSums(G[names(GROUP)]) > 0; write_csv(cbind(G[w, c("gene","chr","mb","unit",names(GROUP))], IN[w, ]), "DR/out/DR66_genes.csv"); above_chance <- function(s) sum(GO$corrected[GO$set == s] < .05); tested <- function(s) fmt(sum(GO$set == s))

# ---- 6. print
size <- vapply(SETS, sum, 0); cell <- function(g, s) { r <- GR[GR$group == g & GR$set == s, ]; sprintf("%d for %.0f (%.0f-%.0f)%s", r$found, r$expected, r$low*r$expected, r$high*r$expected, if (r$corrected < .05) " *" else "") }
TB <- rbind(vapply(names(SETS), function(s) paste(fmt(size[[s]]), "genes"), ""), t(vapply(names(GROUP), function(g) vapply(names(SETS), function(s) cell(g, s), ""), rep("", length(SETS)))), vapply(names(SETS), function(s) sprintf("%d of %s%s", above_chance(s), tested(s), if (above_chance(s)) " *" else ""), ""))
dimnames(TB) <- list(c("", GROUP, "GO terms above chance"), trimws(sprintf("%s %s", NAME, c(on_chr(SHARED), "", on_chr(ALIKE), "", "")))); cat(sprintf("\n  2. WHAT DO THE GENES THERE DO? Genes found, for genes expected, and in brackets what 95%% of the random sets hold\n     * = corrected p below 0.05\n\n")); print(noquote(format(TB, justify="left")), right=FALSE)
cat("\n  the best GO terms of each set (corrected p: how often the best term of a random set is as good, times five sets)\n")
for (s in names(SETS)) { t <- GO[GO$set == s, ]; mine <- which(SETS[[s]] & G$go); cat(sprintf("   %s %s\n", NAME[[s]], if (s == "near_shared") on_chr(SHARED) else if (s == "near_alike") on_chr(ALIKE) else "")); used <- list()
  for (r in seq_len(min(60, nrow(t)))) { g <- intersect(TT$i[TT$t == match(t$go[r], TERM)], mine); if (any(vapply(used, function(v) length(intersect(v, g)) > .5*min(length(v), length(g)), NA))) next; used <- c(used, list(g)); cat(sprintf("     %-66s %3d for %5.1f   corrected p %.3f\n", substr(t$name[r], 1, 66), t$found[r], t$expected[r], t$corrected[r])); if (length(used) == 3) break } }
u <- G[G$centromere & G$chr %in% c(SHARED, ALIKE), ]; cat("\n  which centromere genes lie there (every chromosome has some):\n"); for (k in c(SHARED, ALIKE)) cat(sprintf("    chr%-3d %s\n", nr(k), say(sort(unique(u$unit[u$chr == k])))))

# ---- 7. draw: a the gene trees, b the four groups
INK <- "#262624"; SUB <- "#66645F"; DIO <- "#6A4C93"; COR <- "#2E6FB0"; NO <- "#D9D6CE"; BAND <- "#DAD7CF"; W <- 10.4; H <- 4.55; dir.create("DR/fig/trees", showWarnings=FALSE, recursive=TRUE)
png("DR/fig/trees/17_what_lies_there.png", width=W*300, height=H*300, res=300, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK); plot(NA, xlim=c(0, W), ylim=c(H, 0), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i")
tx <- function(x, y, s, col=INK, cex=.85, adj=0, ...) text(x, y, s, col=col, cex=cex, adj=c(adj, .5), ...); mark <- function(x, y, s) if (s == "like_B") points(x, y, pch=21, bg=COR, col=INK, cex=1.25, lwd=.9) else polygon(x + c(-.068, .068, 0), y + c(-.062, -.062, .068), col=if (s == "shared") INK else "white", border=INK, lwd=1.1)
tx(.12, .26, "What lies in the rearrangements that D. regia shares?", cex=1.15, font=2); if (nzchar(NOTE)) tx(W - .15, .26, NOTE, "#B3261E", .85, 1, font=2)
tx(.12, .72, "a", cex=1.1, font=2); tx(.36, .72, "Who is next to regia's B genes?", cex=.95, font=2); tx(4.02, .72, "b", cex=1.1, font=2); tx(4.26, .72, "What do the genes there do?", cex=.95, font=2)
x0 <- 1.42; bw <- 1.75; bars <- list(list("shared", on_chr(SHARED), three(V$part == "B" & V$chr %in% SHARED)), list("alike", on_chr(intersect(ALIKE, V$chr[V$part == "B"])), three(V$part == "B" & V$chr %in% ALIKE)), list("", "all others", three(V$part == "B" & !V$chr %in% c(SHARED, ALIKE))))
for (r in seq_along(bars)) { z <- bars[[r]]; y <- 1.42 + (r - 1)*.55; if (nzchar(z[[1]])) mark(.25, y, z[[1]]); tx(.42, y, z[[2]], cex=.85); k <- z[[3]]; if (!sum(k)) next; s <- k/sum(k); at <- x0 + bw*c(0, s[1], s[1] + s[3], 1); rect(at[1:3], y - .15, at[2:4], y + .15, col=c(DIO, NO, COR), border=NA); tx((at[1:3] + at[2:4])/2, y, sprintf("%.0f", 100*s[c(1, 3, 2)]), c("white", INK, "white"), .85, .5, font=2); tx(x0 + bw + .07, y, fmt(sum(k)), SUB, .72) }
tx(x0, 1.09, "% of the genes", SUB, .72); tx(x0 + bw + .07, 1.09, "genes", SUB, .72); y <- 1.42 + 3*.55 + .02; for (k in 1:3) { v <- c("next to Dionaea", "next to neither", "next to core Drosera")[k]; rect(x0, y + (k - 1)*.23 - .06, x0 + .14, y + (k - 1)*.23 + .06, col=c(DIO, NO, COR)[k], border=NA); tx(x0 + .21, y + (k - 1)*.23, v, cex=.78) }
cx <- c(shared=5.62, alike=7.24, like_B=8.86); cw <- 1.28; top <- max(2, ceiling(2*1.05*max(with(GR[GR$set %in% names(cx), ], c(high, found/pmax(expected, 1e-9)))))/2); top <- min(top, 5); X <- function(s, v) cx[[s]] + cw*pmin(v, top)/top; yy <- 1.62 + (0:3)*.47
for (s in names(cx)) { mark(cx[[s]] + .07, 1.02, s); tx(cx[[s]] + .20, 1.02, c(shared="shared joins", alike="look-alikes", like_B="core-like B genes")[[s]], cex=.85, font=2); tx(cx[[s]] + .20, 1.22, if (s == "like_B") "wherever they are" else on_chr(if (s == "shared") SHARED else ALIKE), SUB, .74); segments(X(s, 1), yy[1] - .20, X(s, 1), yy[4] + .22, col="#A8A59C", lwd=.9)
  for (g in 1:4) { r <- GR[GR$set == s & GR$group == names(GROUP)[g], ]; rect(X(s, r$low), yy[g] - .075, X(s, r$high), yy[g] + .075, col=BAND, border=NA); segments(X(s, 1), yy[g] - .075, X(s, 1), yy[g] + .075, col="#A8A59C", lwd=.9); mark(X(s, r$found/pmax(r$expected, 1e-9)), yy[g], s); tx(cx[[s]] + cw, yy[g] - .155, paste0(r$found, if (r$found == 1) " gene" else " genes", if (r$corrected < .05) " *" else ""), SUB, .68, 1) }
  y <- yy[4] + .27; segments(cx[[s]], y, cx[[s]] + cw, y, col=SUB, lwd=.8); a <- 0:floor(top); segments(X(s, a), y, X(s, a), y + .04, col=SUB, lwd=.8); tx(X(s, a), y + .12, paste0(a, "x"), SUB, .70, .5); tx(cx[[s]], y + .44, sprintf("%d of %s%s", above_chance(s), tested(s), if (above_chance(s)) " *" else ""), cex=.85, font=2) }
tx(rep(5.46, 4), yy, sub(", kinetochore", ",\nkinetochore", sub("leaf and gland ", "leaf and gland\n", GROUP)), cex=.80, adj=1); tx(5.46, yy[4] + .27 + .44, "GO terms\nabove chance", cex=.80, adj=1)
rect(4.26, H - .52, 4.46, H - .40, col=BAND, border=NA); tx(4.53, H - .46, "95% of the random sets: as many genes from random places of regia's genome", SUB, .72); tx(4.53, H - .27, "(core-like B genes: the votes shuffled). Line: as many as expected. *: p < 0.05, corrected", SUB, .72); invisible(dev.off())
cat("\n  wrote DR/out/DR66_sets.csv, DR66_go_terms.csv, DR66_genes.csv, DR/fig/trees/17_what_lies_there.png\n")
