#!/usr/bin/env Rscript
# ============================================================================
# DR38 -- the dates in numbers, and the figures of the trees
#
# 1 CHAINS    do they agree? Several chains per run, started apart. Rhat compares
#             the scatter between chains with the scatter within them (1.00 =
#             the same, up to 1.05 is fine). ESS = independent draws that all
#             chains together are worth (200 at least)
# 2 AGES      mean and the shortest interval that holds 95%, next to what the
#             calibrations alone say (prior) and to the other runs of DR37
# 3 THREE CLOCKS   the run in which every node has its own age: do A, A' and B
#             date the same speciation alike?
#
# These are ages at which gene copies parted. Where lineages sorted slowly (low
# q1), the species parted somewhat later than their genes.
#
# IN   DR/dating_super/ (DR37), DR/out/DR36_draw.csv, DR35_pieces.csv,
#      DR35_copies.csv, DR39_is_it_real.csv
# OUT  DR/out/DR38_ages.csv, DR/fig/trees/*.png
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
options(width=190, dplyr.summarise.inform=FALSE); setwd(Sys.getenv("SUBG_BASE", getwd())); dir.create("DR/fig/trees", showWarnings=FALSE, recursive=TRUE)
hr <- function(t) cat(sprintf("\n%s\n%s\n%s\n", strrep("=",70), t, strrep("=",70))); pr <- function(d) print(as.data.frame(d), row.names=FALSE)
INK <- "#262624"; SUB <- "#66645F"; CL <- c(A="#1D9E75", Ap="#86CDB2", B="#D85A30", mix="#8A8880"); NOTE <- Sys.getenv("FIG_NOTE"); W <- "DR/dating_super"
canvas <- function(f, w, h) { png(file.path("DR/fig/trees", f), width=w*160, height=h*160, res=160, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK) }
stamp <- function(run=NULL) { bad <- !is.null(run) && !identical(CV$fine[CV$run == run], "yes"); NOTE <- paste(c(NOTE[nzchar(NOTE)], if (bad) "THE CHAINS DO NOT AGREE YET: do not read these ages"), collapse=". "); if (nzchar(NOTE)) { par(fig=c(0,1,0,1), new=TRUE); plot(NA, xlim=0:1, ylim=0:1, axes=FALSE, xlab="", ylab=""); text(.99, .99, NOTE, adj=c(1,1), col="#B3261E", font=2, cex=.8) } }
rim <- function(x, y, s, col=INK, ...) { for (a in seq(0, 2*pi, length.out=13)[-1]) text(x + .11*cos(a)*strwidth("M"), y + .16*sin(a)*strheight("M"), s, col="white", ...); text(x, y, s, col=col, ...) }
kind <- function(tips) { s <- unique(sub(".*_", "", tips[grepl("_", tips)])); if (length(s) == 1 && !any(!grepl("_", tips))) s else "mix" }
below <- function(D) { ch <- split(D$node, D$parent); f <- function(k) if (is.null(ch[[as.character(k)]])) D$name[D$node == k] else unlist(lapply(ch[[as.character(k)]], f)); setNames(lapply(D$node, f), D$node) }
nice <- function(x) { s <- sub("_.*", "", x); l <- ifelse(grepl("_", x), sub(".*_", "", x), ""); list(sp=ifelse(s == "Dionaea", "Dionaea", ifelse(s == "Nepenthes", "Nepenthes", paste0("D. ", s))), sub=c(A="A", Ap="A\u2032", B="B")[l]) }

# ---- figures 1 and 2: the species tree and the super tree, and how sure each branch is
DRAW <- read_csv("DR/out/DR36_draw.csv", show_col_types=FALSE) %>% mutate(name=ifelse(is.na(name), "", name))
draw_tree <- function(which, file, w, h, title, sub, right) {
  D <- DRAW[DRAW$tree == which, ]; at <- function(k) match(k, D$node); TB <- below(D); D$k <- vapply(TB[as.character(D$node)], kind, ""); nt <- sum(D$name != ""); real <- !anyNA(D$length); D$x <- 0
  if (real) for (i in seq_len(nrow(D))) { if (D$parent[i] > 0) D$x[i] <- D$x[at(D$parent[i])] + D$length[i] }                    # a parent stands before its children
  else { up <- setNames(numeric(nrow(D)), D$node); for (i in rev(seq_len(nrow(D)))) if (D$parent[i] > 0) { p <- as.character(D$parent[i]); up[p] <- max(up[p], up[as.character(D$node[i])] + 1) }; D$x <- 1 - unname(up)/max(up) }
  XM <- max(D$x); canvas(file, w, h); plot(NA, xlim=c(-.045, right)*XM, ylim=c(nt + 1.6, -2.1), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i"); z <- D[D$parent > 0, ]; segments(D$x[at(z$parent)], z$y, z$x, z$y, col=CL[z$k], lwd=3.2, lend=1)
  for (k in D$node[D$name == ""]) { y <- D$y[D$parent == k]; segments(D$x[at(k)], min(y), D$x[at(k)], max(y), col=CL[D$k[at(k)]], lwd=3.2, lend=2) }
  tp <- D[D$name != "", ]; q <- nice(tp$name); text(tp$x + .012*XM, tp$y, ifelse(is.na(q$sub), q$sp, paste0(q$sp, "  ", q$sub)), adj=c(0,.5), font=3, cex=.95, col=INK)
  i <- which(D$name == "" & !is.na(D$q1)); rim(D$x[i] - .006*XM, D$y[i] - .13, sprintf("%.2f", D$q1[i]), adj=c(1,0), cex=.78, font=2)
  text(-.02*XM, -1.55, title, adj=c(0,.5), font=2, cex=1.2, col=INK); for (r in seq_along(sub)) text(-.02*XM, -1.05 + .42*(r-1), sub[r], adj=c(0,.5), cex=.68, col=SUB)
  if (real) { segments(0, nt + 1.1, .05, nt + 1.1, lwd=2, col=INK); text(.06, nt + 1.1, "0.05 substitutions per site", cex=.7, col=SUB, adj=c(0,.5)) }; have <- intersect(c("A","Ap","B"), D$k); legend(XM*(right - .16), .2, c(A="A", Ap="A\u2032", B="B")[have], lwd=4, col=CL[have], bty="n", cex=.9); stamp(); invisible(dev.off()); cat("  wrote DR/fig/trees/", file, "\n", sep="") }
draw_tree("species", "1_species_tree.png", 8.4, 6, "Species tree with the new labels, A and B as units", c("ASTRAL-Pro on gene trees with every copy. Number: share of quartets that agree with the branch (0.33 = no signal).", "Branch lengths mean nothing here."), 1.36)
draw_tree("super", "2_super_tree.png", 10, 7.8, "Every subgenome as a tip of its own", c("ASTRAL-Pro on gene trees with every copy. Number: share of quartets that agree with the branch (0.33 = no signal).", "Branch lengths: all loci joined end to end."), 1.36)

# ---- figure 3: A, A' and B along the chromosomes of all five species
PC <- read_csv("DR/out/DR35_pieces.csv", show_col_types=FALSE) %>% select(genome, chr, from, to, lineage); BLK <- read_csv("DR/out/DR02_blocks.csv", show_col_types=FALSE); CP <- read_csv("DR/out/DR35_copies.csv", show_col_types=FALSE)
num <- function(c) as.integer(sub("\\D*(\\d+).*", "\\1", c)); GREY <- "#E4E2DC"; PALE <- "#CFE3DA"; all5 <- c("Drosera_capensis","Drosera_binata","Drosera_regia","Drosera_paradoxa","Drosera_scorpioides")
RP <- BLK %>% filter(genome == "Drosera_regia", label == "A") %>% select(genome, chr, from=first_mb, to=last_mb); RP$lineage <- vapply(seq_len(nrow(RP)), function(i) { k <- CP$lineage[CP$genome == "Drosera_regia" & CP$chr == RP$chr[i] & CP$mb >= RP$from[i] & CP$mb <= RP$to[i]]; k <- k[!is.na(k)]; if (length(k)) names(sort(-table(k)))[1] else NA_character_ }, ""); PC <- bind_rows(PC, RP)
canvas("3_A_and_A2_on_the_chromosomes.png", 11, 8.6); plot.new(); par(fig=c(0,1,0,1), new=TRUE); plot(NA, xlim=0:1, ylim=0:1, axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i"); text(.02, .975, "A, A\u2032 and B along the chromosomes", adj=c(0,.5), font=2, cex=1.2, col=INK)
key <- c("A", "A\u2032", "A or A\u2032, open", "B", "no label"); x0 <- .985 - rev(cumsum(rev(strwidth(key, cex=.8) + .035))); rect(x0, .967, x0 + .014, .983, col=c(CL[["A"]], CL[["Ap"]], PALE, CL[["B"]], GREY), border=NA); text(x0 + .019, .975, key, adj=c(0,.5), cex=.8, col=INK)
nc <- vapply(all5, function(g) n_distinct(BLK$chr[BLK$genome == g]), 0L); cols <- list(1:2, 3:5); box <- list(c(.02,.49,.02,.94), c(.52,.99,.02,.94)); unit <- (.94 - .02)/max(vapply(cols, function(k) sum(nc[k] + 2.2), 0))
for (cc in 1:2) { y1 <- box[[cc]][4]
  for (g in all5[cols[[cc]]]) { h <- (nc[[g]] + 2.2)*unit; b <- BLK[BLK$genome == g, ]; ch <- unique(b$chr); ch <- ch[order(num(ch), ch)]; end <- max(b$last_mb); par(fig=c(box[[cc]][1], box[[cc]][2], y1 - h, y1), new=TRUE); y1 <- y1 - h
    plot(NA, xlim=c(-.09, 1.01)*end, ylim=c(length(ch) + .8, -1.1), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i"); text(-.09*end, -.55, sub("Drosera_", "D. ", g), adj=c(0,.5), font=4, cex=.9, col=INK); s <- pretty(c(0, end/4), 2)[2]; segments(end - s, -.55, end, -.55, lwd=1.5, col=SUB); text(end - s - .01*end, -.55, paste(s, "Mb"), adj=c(1,.5), cex=.62, col=SUB)
    for (i in seq_along(ch)) { u <- b[b$chr == ch[i], ]; stop_ <- max(u$last_mb); text(-.012*end, i, sub("_.*", "", ch[i]), adj=c(1,.5), cex=.58, col=SUB); bar <- function(x0, x1, col) rect(x0, i - .32, pmin(x1, stop_), i + .32, col=col, border=NA); bar(0, stop_, GREY)
      for (r in seq_len(nrow(u))) if (u$label[r] == "B") bar(u$lo[r], u$hi[r], CL[["B"]]) else if (u$label[r] == "A") {                  # an A block: its pieces fill it from border to border
        v <- PC[PC$genome == g & PC$chr == ch[i] & (PC$from + PC$to)/2 >= u$lo[r] & (PC$from + PC$to)/2 <= u$hi[r], ]; v <- v[order(v$from), ]; n <- nrow(v); if (n == 0) { bar(u$lo[r], u$hi[r], PALE); next }
        cut <- if (n > 1) (v$to[-n] + v$from[-1])/2 else numeric(0); bar(c(u$lo[r], cut), c(cut, u$hi[r]), ifelse(is.na(v$lineage), PALE, CL[v$lineage])) } } } }
stamp(); invisible(dev.off()); cat("  wrote DR/fig/trees/3_A_and_A2_on_the_chromosomes.png\n")

# ---- figure 6: what the gene trees say about regia (DR39). Three answers are possible at every locus; one in three each if there is nothing to find
if (file.exists("DR/out/DR39_is_it_real.csv")) { AN <- read_csv("DR/out/DR39_is_it_real.csv", show_col_types=FALSE); K3 <- function(what) tabulate(AN$r[AN$test == what], 3); COR <- "#2E6FB0"; DIO <- "#6A4C93"; MID <- "#8F8D86"; X <- c(20, 40, 60); BW <- 13.5; S <- .165
  canvas("6_who_is_next_to_regia.png", 9.6, 8.2); plot(NA, xlim=c(0, 96), ylim=c(82, 0), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i"); text(2, 3.2, "What the gene trees say about D. regia", adj=c(0,.5), font=2, cex=1.3, col=INK); text(2, 6.3, "Share of loci that give each answer. Dashed line: 33%, what you get when there is nothing to find", adj=c(0,.5), cex=.82, col=SUB)
  line <- function(x0, y0, x1, y1) segments(x0, y0, x1, y1, lwd=2.4, col=INK, lend=2)
  icon <- function(x, y, tips) { ys <- y + c(-2.3, 0, 2.3); line(x + 2.5, ys[1], x + 4.7, ys[1]); line(x + 2.5, ys[2], x + 4.7, ys[2]); line(x + 2.5, ys[1], x + 2.5, ys[2]); line(x + .7, y - 1.15, x + 2.5, y - 1.15); line(x + .7, y - 1.15, x + .7, ys[3]); line(x + .7, ys[3], x + 4.7, ys[3]); text(x + 5.4, ys, tips, adj=c(0,.5), cex=.82, font=ifelse(tips == "core", 1, 3), col=INK) }
  icon4 <- function(x, y, tips) { ys <- y + c(-3.1, -1.03, 1.03, 3.1); for (i in 1:4) line(x + 2.2, ys[i], x + 4.1, ys[i]); for (i in c(1, 3)) { line(x + 2.2, ys[i], x + 2.2, ys[i + 1]); line(x + .5, mean(ys[i + 0:1]), x + 2.2, mean(ys[i + 0:1])) }; line(x + .5, mean(ys[1:2]), x + .5, mean(ys[3:4])); text(x + 4.8, ys, tips, adj=c(0,.5), cex=.82, col=INK) }
  row3 <- function(y, k, cols, chip, big, say) { v <- 100*k/sum(k); rect(2, y - 6.2, 3.2, y - .6, col=chip, border=NA); text(4.4, y - 4.6, big, adj=c(0,.5), font=2, cex=1.2, col=INK); text(4.4, y - 1.7, paste(format(sum(k), big.mark=","), "loci"), adj=c(0,.5), cex=.82, col=SUB); rect(X, y - v*S, X + BW, y, col=cols, border=NA); inside <- v > 20
    segments(X[1] - 1.5, y, X[3] + BW + 1.5, y, col=INK); z <- y - 100/3*S; for (i in 1:3) { l <- X[i] - (if (i == 1) 1.5 else 3.25); r <- X[i] + BW + (if (i == 3) 1.5 else 3.25); if (v[i] < 100/3) segments(l, z, r, z, lty=3, col=INK) else { segments(l, z, X[i], z, lty=3, col=INK); segments(X[i] + BW, z, r, z, lty=3, col=INK) } }
    text(X + BW/2, ifelse(inside, y - v*S + 1.9, y - v*S - 1.5), sprintf("%.0f%%", v), font=2, cex=1, col=ifelse(inside, "white", SUB)); text(77, y - 8.3, say, adj=c(0,1), cex=.8, col=INK) }
  reading <- function(k) { o <- order(-k); who <- c("Next to Dionaea.", "Next to the core species.", "Dionaea and the core\nare next to each other.")[o[1]]; if (binom.test(k[o[1]], sum(k), 1/3)$p.value > .01) "No clear answer." else if (binom.test(k[o[2]], k[o[2]] + k[o[3]])$p.value > .01) paste0(who, "\nThe two other answers\nare equally rare: that is\nslow sorting (ILS).") else "Two answers compete.\nWith slow sorting alone\nthe two smaller bars\nwould be equal." }
  tint <- function(k) { o <- order(-k); two <- binom.test(k[o[2]], k[o[2]] + k[o[3]])$p.value <= .01; z <- rep(MID, 3); z[o[1]] <- c(DIO, COR, INK)[o[1]]; if (two) z[o[2]] <- c(DIO, COR, INK)[o[2]]; z }
  text(2, 11.2, "1  regia, Dionaea and the core species: who is next to whom?", adj=c(0,.5), font=2, cex=1, col=INK); icon(X[1] + .8, 17, c("regia","Dionaea","core")); icon(X[2] + .8, 17, c("regia","core","Dionaea")); icon(X[3] + .8, 17, c("Dionaea","core","regia"))
  for (l in c("A","B")) { k <- K3(paste("regia, Dionaea, core in", l)); if (sum(k) > 20) row3(if (l == "A") 32.5 else 46.5, k, tint(k), CL[[l]], l, reading(k)) }
  text(2, 53.4, "2  regia's two A copies and the two of a core species: who is next to whom?", adj=c(0,.5), font=2, cex=1, col=INK); icon4(X[1] + .8, 60, c("regia A","core A","regia A\u2032","core A\u2032")); icon4(X[2] + .8, 60, c("regia A","core A\u2032","regia A\u2032","core A")); icon4(X[3] + .8, 60, c("regia A","regia A\u2032","core A","core A\u2032"))
  k <- K3("regia and core, two A copies each"); if (sum(k) > 20) { b <- which.max(k); row3(77.5, k, ifelse(1:3 == b, COR, MID), CL[["Ap"]], "A and A\u2032", if (b == 1) "regia's A\u2032 belongs\nwith the core's A\u2032.\nHad regia made its own\nsecond A, the right bar\nwould be the tallest." else if (b == 3) "regia and the core species\nmade their second A\neach on their own." else "No clear answer.") }
  stamp(); invisible(dev.off()); cat("  wrote DR/fig/trees/6_who_is_next_to_regia.png\n") }

if ("pictures" %in% commandArgs(TRUE)) quit(status=0)                     # Rscript DR/DR38_tree_figures.R pictures: only those that need no dates
if (!file.exists(file.path(W, "nodes.csv"))) { cat("  no dating yet\n"); quit(status=0) }
hr("1. DO THE CHAINS AGREE?")
N <- read_csv(file.path(W, "nodes.csv"), show_col_types=FALSE) %>% mutate(name=ifelse(is.na(name), "", name)); IN <- N %>% filter(kind != "tip") %>% mutate(col=paste0("t_n", node))
ess <- function(x) { n <- length(x); if (n < 50 || var(x) == 0) return(0); a <- acf(x, lag.max=min(5000, n-1), plot=FALSE)$acf[-1]; k <- which(a < .05)[1]; if (is.na(k)) k <- length(a); n/(1 + 2*sum(a[seq_len(k)])) }
hpd <- function(x) { x <- sort(x); m <- ceiling(.95*length(x)); i <- which.min(x[m:length(x)] - x[seq_len(length(x) - m + 1)]); c(x[i], x[i + m - 1]) }
runs <- unique(sub("_\\d+$", "", basename(dirname(Sys.glob(file.path(W, "*_*/mcmc.txt"))))))
R <- setNames(lapply(runs, function(r) { f <- Sys.glob(file.path(W, paste0(r, "_[0-9]*"), "mcmc.txt")); f <- f[file.size(f) > 1e4]; lapply(f, function(p) as.matrix(suppressWarnings(read_tsv(p, show_col_types=FALSE, progress=FALSE))[, IN$col])) }), runs); R <- R[lengths(R) > 0]
CV <- bind_rows(lapply(names(R), function(r) { X <- R[[r]]; n <- min(vapply(X, nrow, 0L)); m <- vapply(X, function(x) colMeans(x[seq_len(n), ]), numeric(nrow(IN))); v <- vapply(X, function(x) apply(x[seq_len(n), ], 2, var), numeric(nrow(IN))); W_ <- rowMeans(v); rh <- if (length(X) > 1) sqrt(((n-1)/n*W_ + apply(m, 1, var))/W_) else rep(NA, nrow(IN)); e <- rowSums(vapply(X, function(x) apply(x, 2, ess), numeric(nrow(IN)))); data.frame(run=r, chains=length(X), samples=n, `worst Rhat`=round(max(rh), 3), `lowest ESS`=round(min(e)), `at node`=IN$node[which.min(e)], fine=ifelse(max(rh) < 1.05 & min(e) >= 200, "yes", "NO, do not read its ages"), check.names=FALSE) })); pr(CV)

hr("2. AGES, Ma")
sm <- function(r, unit=100) { X <- do.call(rbind, R[[r]])*unit; q <- t(apply(X, 2, hpd)); data.frame(col=IN$col, m=colMeans(X), lo=q[,1], hi=q[,2]) }
say <- function(d) sprintf("%.1f (%.1f-%.1f)", d$m, d$lo, d$hi); M <- sm("shared"); IN <- IN %>% mutate(m=M$m, lo=M$lo, hi=M$hi)
what <- function(e, k) { s <- strsplit(e, " | ", fixed=TRUE)[[1]]; if (k == "species") { z <- gsub("+", ", ", s, fixed=TRUE); z <- sub("binata, capensis, paradoxa, scorpioides", "core Drosera", z); if (any(z == "Nepenthes")) "Nepenthes from Droseraceae" else paste(z[order(nchar(z))], collapse=" from ") } else { a <- sub(" in .*", "", e); a <- if (a %in% c("B | A", "B | AAp", "AAp | B")) "A | B" else if (a == "Ap | A") "A | A'" else gsub("Ap", "A'", a); w <- sub(".* in ", "", e); w <- sub("binata+capensis+paradoxa+scorpioides", "core Drosera", w, fixed=TRUE); if (nchar(w) > 40) a else paste0(a, " in ", gsub("+", ", ", w, fixed=TRUE)) } }
IN$what <- mapply(what, IN$event, IN$kind); EV <- IN %>% distinct(event, .keep_all=TRUE) %>% arrange(desc(m)); T_ <- data.frame(split=EV$what, `age (95%)`=say(EV), check.names=FALSE)
# the two calibrations carry most of the uncertainty. Against the age of the first split in Droseraceae it cancels out: that is what the sequences themselves say
cr <- IN$col[which(IN$calibrated == "crown")[1]]; X <- do.call(rbind, R[["shared"]]); q <- apply(X[, EV$col]/X[, cr], 2, function(v) c(mean(v), hpd(v))); T_[["over the first Droseraceae split"]] <- sprintf("%.2f (%.2f-%.2f)", q[1,], q[2,], q[3,]); for (r in intersect(c("prior","clock3","rootonly"), names(R))) { s <- sm(r); T_[[r]] <- say(s[match(EV$col, s$col), ]) }; pr(T_); write_csv(T_, "DR/out/DR38_ages.csv")
cat("\n  over the first Droseraceae split = the age divided by the age of that split, in every draw. The calibrations cancel out, this is what the sequences say\n  prior = calibrations without sequences. Where it equals the age, the age comes from the calibration\n  clock3 = rates change step by step; rootonly = without the calibration inside Droseraceae\n")
hr("3. THREE CLOCKS: THE SAME SPECIATION IN A, A' AND B, EACH WITH ITS OWN AGE")
if ("each" %in% names(R)) { s <- sm("each"); EA <- IN %>% select(node, event, what, kind, lineages, col) %>% inner_join(s, by="col") %>% filter(kind == "species", event %in% names(which(table(IN$event) > 1))) %>% mutate(l=recode(gsub("+", "", lineages, fixed=TRUE), Ap="A'", AAp="A and A'"));
  # the wide ranges come from the calibrations, and all three copies share those. So also: the age over A's age, in every draw
  X <- do.call(rbind, R[["each"]]); a <- EA$col[match(paste(EA$event, "A"), paste(EA$event, EA$l))]; EA$over <- mapply(function(k, a) if (is.na(a) || k == a) "" else { v <- X[, k]/X[, a]; q <- hpd(v); sprintf("%.2f (%.2f-%.2f)", mean(v), q[1], q[2]) }, EA$col, a)
  pr(EA %>% transmute(split=what, copy=l, age=say(EA), `over A's age`=over) %>% mutate(split=factor(split, unique(EV$what))) %>% arrange(split, copy)) }

# ---- figure 4: the time tree, and which subgenomes make up each species
D <- N; D$age <- ifelse(D$kind == "tip", 0, IN$m[match(D$node, IN$node)]); TB <- below(D); D$k <- vapply(TB[as.character(D$node)], kind, ""); at <- function(k) match(k, D$node); nt <- sum(D$kind == "tip"); XL <- max(IN$hi)*1.03; canvas("4_time_tree.png", 12, 8); plot(NA, xlim=c(-1.02*XL, .62*XL), ylim=c(nt + 2.6, -2.3), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i")
g <- pretty(c(0, XL), 6); g <- g[g < XL]; segments(-g, .2, -g, nt + .9, col="#EAE8E2"); text(-g, nt + 1.35, g, cex=.8, col=SUB); text(-XL/2, nt + 2.05, "million years ago", cex=.85, col=SUB); i <- D$kind != "tip"; rect(-IN$hi[match(D$node[i], IN$node)], D$y[i] - .17, -IN$lo[match(D$node[i], IN$node)], D$y[i] + .17, col="#26262422", border=NA)
z <- D[D$parent > 0, ]; p <- at(z$parent); segments(-D$age[p], z$y, -z$age, z$y, col=CL[z$k], lwd=3.4, lend=1); for (k in D$node[i]) { y <- D$y[D$parent == k]; segments(-D$age[at(k)], min(y), -D$age[at(k)], max(y), col=CL[D$k[at(k)]], lwd=3.4, lend=2) }
d <- D[i & D$kind == "species", ]; points(-d$age, d$y, pch=21, bg="white", col=INK, cex=.95, lwd=1.3); d <- D[i & D$kind == "subgenomes", ]; points(-d$age, d$y, pch=23, bg=INK, col="white", cex=1.7); w <- IN$what[match(d$node, IN$node)]; rim(-IN$lo[match(d$node, IN$node)] + .008*XL, d$y, sprintf("%s  %.0f Ma", gsub("'", "\u2032", w), d$age), adj=c(0,.5), cex=.78, font=2)
tp <- D[D$kind == "tip", ]; q <- nice(tp$name); sp <- unique(q$sp[q$sp != "Nepenthes"]); ys <- setNames(vapply(sp, function(s) mean(tp$y[q$sp == s]), 0), sp); ys <- sort(ys); ys[] <- seq(min(tp$y) + 2, max(tp$y) - 1.5, length.out=length(ys)); xa <- .035*XL; xb <- .40*XL; for (r in seq_len(nrow(tp))) { text(.008*XL, tp$y[r], ifelse(is.na(q$sub[r]), "", q$sub[r]), adj=c(0,.5), cex=.85, font=2, col=INK); if (q$sp[r] == "Nepenthes") { text(.008*XL, tp$y[r], "Nepenthes", adj=c(0,.5), cex=.9, font=3); next }; u <- seq(0, 1, .02); lines(xa + (xb-xa)*u, tp$y[r] + (ys[q$sp[r]] - tp$y[r])*(3*u^2 - 2*u^3), col=CL[sub(".*_", "", tp$name[r])], lwd=2.4) }; text(xb + .012*XL, ys, names(ys), adj=c(0,.5), font=3, cex=1.05, col=INK)
text(-XL, -1.7, "When the species parted, and when their subgenomes did", adj=c(0,.5), font=2, cex=1.25, col=INK); text(-XL, -1.05, "White dots: species part, one age for all copies. Black diamonds: subgenomes part. Grey bars: 95% range. Right: the subgenomes that make up each species today", adj=c(0,.5), cex=.72, col=SUB); stamp("shared"); invisible(dev.off()); cat("\n  wrote DR/fig/trees/4_time_tree.png\n")

# ---- figure 5: do A, A' and B tell the same time?
if ("each" %in% names(R)) { e <- EV %>% filter(event %in% EA$event); canvas("5_three_clocks.png", 9, 1.6 + .75*nrow(e)); old <- max(EA$hi)*1.04; plot(NA, xlim=c(-1.72, .10)*old, ylim=c(nrow(e) + 1.25, -.8), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i"); g <- pretty(c(0, old), 6); g <- g[g <= old]; segments(-g, .4, -g, nrow(e) + .55, col="#EAE8E2"); text(-g, nrow(e) + .78, g, cex=.75, col=SUB); text(-old/2, nrow(e) + 1.08, "million years ago", cex=.8, col=SUB)
  text(-1.70*old, -.35, "The same speciation, dated by A, A\u2032 and B on their own", adj=c(0,.5), font=2, cex=1.1, col=INK); text(-1.70*old, .02, "Grey: the age when all three must agree", adj=c(0,.5), cex=.72, col=SUB)
  for (r in seq_len(nrow(e))) { text(-1.70*old, r, e$what[r], adj=c(0,.5), cex=.78, font=3, col=INK); rect(-e$hi[r], r - .36, -e$lo[r], r + .36, col="#26262412", border=NA); v <- EA[EA$event == e$event[r], ] %>% arrange(l); o <- seq(-.2, .2, length.out=max(2, nrow(v)))[seq_len(nrow(v))]; k <- c(A="A", `A'`="Ap", B="B", `A and A'`="A")[v$l]
    segments(-v$hi, r + o, -v$lo, r + o, col=CL[k], lwd=3.5, lend=1); points(-v$m, r + o, pch=19, col=CL[k], cex=1.1); text(-v$lo + .012*old, r + o, gsub("'", "\u2032", v$l), adj=c(0,.5), cex=.62, col=SUB) }; stamp("each"); invisible(dev.off()); cat("  wrote DR/fig/trees/5_three_clocks.png\n") }
