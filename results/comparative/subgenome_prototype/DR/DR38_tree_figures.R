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
# regia is a cross. Its B has two origins and is not dated (DR37). The figures draw
# it with two dashed lines: one leaves Dionaea's B when regia's A left Dionaea's
# A, the other leaves the core species' B when regia's A' left theirs. That is how
# it must have been if one plant brought A + B and the other A' + B
#
# These are ages at which gene copies parted. Where lineages sorted slowly (low
# q1), the species parted somewhat later than their genes.
#
# IN   DR/dating_cross/ (DR37), DR/out/DR36_draw.csv, DR35_pieces.csv,
#      DR35_copies.csv
# OUT  DR/out/DR38_ages.csv, DR/fig/trees/*.png
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
options(width=190, dplyr.summarise.inform=FALSE); setwd(Sys.getenv("SUBG_BASE", getwd())); dir.create("DR/fig/trees", showWarnings=FALSE, recursive=TRUE)
hr <- function(t) cat(sprintf("\n%s\n%s\n%s\n", strrep("=",70), t, strrep("=",70))); pr <- function(d) print(as.data.frame(d), row.names=FALSE)
INK <- "#262624"; SUB <- "#66645F"; CL <- c(A="#1D9E75", Ap="#86CDB2", B="#D85A30", mix="#8A8880"); NOTE <- Sys.getenv("FIG_NOTE"); W <- "DR/dating_cross"
canvas <- function(f, w, h) { png(file.path("DR/fig/trees", f), width=w*160, height=h*160, res=160, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK) }
stamp <- function(run=NULL) { bad <- !is.null(run) && !identical(CV$fine[CV$run == run], "yes"); NOTE <- paste(c(NOTE[nzchar(NOTE)], if (bad) "THE CHAINS DO NOT AGREE YET: do not read these ages"), collapse=". "); if (nzchar(NOTE)) { par(fig=c(0,1,0,1), new=TRUE); plot(NA, xlim=0:1, ylim=0:1, axes=FALSE, xlab="", ylab=""); text(.99, .99, NOTE, adj=c(1,1), col="#B3261E", font=2, cex=.8) } }
rim <- function(x, y, s, col=INK, ...) { for (a in seq(0, 2*pi, length.out=13)[-1]) text(x + .11*cos(a)*strwidth("M"), y + .16*sin(a)*strheight("M"), s, col="white", ...); text(x, y, s, col=col, ...) }
kind <- function(tips) { s <- unique(sub(".*_", "", tips[grepl("_", tips)])); if (length(s) == 1 && !any(!grepl("_", tips))) s else "mix" }
below <- function(D) { ch <- split(D$node, D$parent); f <- function(k) if (is.null(ch[[as.character(k)]])) D$name[D$node == k] else unlist(lapply(ch[[as.character(k)]], f)); setNames(lapply(D$node, f), D$node) }
# rows from top to bottom: A, A', B, and in each of them Dionaea, regia, the core species
upright <- function(D) { TB <- below(D); rk <- function(x) min(10*match(ifelse(grepl("_", x), sub(".*_", "", x), ""), c("","A","Ap","B")) + match(sub("_.*", "", x), c("Nepenthes","Dionaea","regia"), nomatch=4)); y <- 0
  walk <- function(k) { ch <- D$node[D$parent == k]; v <- if (length(ch)) mean(vapply(ch[order(vapply(TB[as.character(ch)], rk, 0))], walk, 0)) else (y <<- y + 1); D$y[D$node == k] <<- v; v }; walk(D$node[D$parent == 0]); D }
nice <- function(x) { s <- sub("_.*", "", x); l <- ifelse(grepl("_", x), sub(".*_", "", x), ""); list(sp=ifelse(s == "Dionaea", "Dionaea", ifelse(s == "Nepenthes", "Nepenthes", paste0("D. ", s))), sub=c(A="A", Ap="A\u2032", B="B")[l]) }

# ---- figures 1 and 2: the species tree and the super tree, and how sure each branch is
DRAW <- read_csv("DR/out/DR36_draw.csv", show_col_types=FALSE) %>% mutate(name=ifelse(is.na(name), "", name))
draw_tree <- function(which, file, w, h, title, sub, right) {
  D <- upright(DRAW[DRAW$tree == which, ]); at <- function(k) match(k, D$node); TB <- below(D); D$k <- vapply(TB[as.character(D$node)], kind, ""); nt <- sum(D$name != ""); real <- !anyNA(D$length); D$x <- 0
  if (real) for (i in seq_len(nrow(D))) { if (D$parent[i] > 0) D$x[i] <- D$x[at(D$parent[i])] + D$length[i] }                    # a parent stands before its children
  else { up <- setNames(numeric(nrow(D)), D$node); for (i in rev(seq_len(nrow(D)))) if (D$parent[i] > 0) { p <- as.character(D$parent[i]); up[p] <- max(up[p], up[as.character(D$node[i])] + 1) }; D$x <- 1 - unname(up)/max(up) }
  XM <- max(D$x); canvas(file, w, h); plot(NA, xlim=c(-.045, right)*XM, ylim=c(nt + 1.6, -2.1), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i"); z <- D[D$parent > 0, ]; segments(D$x[at(z$parent)], z$y, z$x, z$y, col=CL[z$k], lwd=3.2, lend=1)
  for (k in D$node[D$name == ""]) { y <- D$y[D$parent == k]; segments(D$x[at(k)], min(y), D$x[at(k)], max(y), col=CL[D$k[at(k)]], lwd=3.2, lend=2) }
  tp <- D[D$name != "", ]; q <- nice(tp$name); text(tp$x + .012*XM, tp$y, ifelse(is.na(q$sub), q$sp, paste0(q$sp, "  ", q$sub)), adj=c(0,.5), font=3, cex=.95, col=INK)
  i <- which(D$name == "" & !is.na(D$q1)); rim(D$x[i] - .006*XM, D$y[i] - .13, sprintf("%.2f", D$q1[i]), adj=c(1,0), cex=.78, font=2)
  text(-.02*XM, -1.55, title, adj=c(0,.5), font=2, cex=1.2, col=INK); for (r in seq_along(sub)) text(-.02*XM, -1.05 + .42*(r-1), sub[r], adj=c(0,.5), cex=.68, col=SUB)
  if (real) { segments(0, nt + 1.1, .05, nt + 1.1, lwd=2, col=INK); text(.06, nt + 1.1, "0.05 substitutions per site", cex=.7, col=SUB, adj=c(0,.5)) }; have <- intersect(c("A","Ap","B"), D$k); legend(XM*(right - .16), .2, c(A="A", Ap="A\u2032", B="B")[have], lwd=4, col=CL[have], bty="n", cex=.9); stamp(); invisible(dev.off()); cat("  wrote DR/fig/trees/", file, "\n", sep="") }
draw_tree("species", "1_species_tree.png", 8.4, 6, "Species tree with the new labels, A and B as units", c("ASTRAL-Pro on gene trees with every copy. Number: share of quartets that agree with the branch (0.33 = no signal).", "Branch lengths mean nothing here. regia's B has two origins (figure 8), a tree can show only one."), 1.36)
draw_tree("super", "2_super_tree.png", 10, 7.8, "Every subgenome as a tip of its own", c("ASTRAL-Pro on gene trees with every copy. Number: share of quartets that agree with the branch (0.33 = no signal).", "Branch lengths: all loci joined end to end. regia's B has two origins (figure 8), a tree can show only one."), 1.36)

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
EV <- IN %>% distinct(event, .keep_all=TRUE) %>% arrange(desc(m)); T_ <- data.frame(split=EV$event, `age (95%)`=say(EV), check.names=FALSE)
# the two calibrations carry most of the uncertainty. Against the age of the first split in Droseraceae it cancels out: that is what the sequences themselves say
cr <- IN$col[which(IN$calibrated == "crown")[1]]; X <- do.call(rbind, R[["shared"]]); q <- apply(X[, EV$col]/X[, cr], 2, function(v) c(mean(v), hpd(v))); T_[["over the first Droseraceae split"]] <- sprintf("%.2f (%.2f-%.2f)", q[1,], q[2,], q[3,]); for (r in intersect(c("prior","clock3","rootonly"), names(R))) { s <- sm(r); T_[[r]] <- say(s[match(EV$col, s$col), ]) }; pr(T_); write_csv(T_, "DR/out/DR38_ages.csv")
FA <- "Dionaea from regia, A"; MO <- "regia from the core species, A'"; if (all(c(FA, MO) %in% IN$event)) { v <- X[, IN$col[match(FA, IN$event)]]*100; w <- X[, IN$col[match(MO, IN$event)]]*100; q <- hpd(pmin(v, w)); cat(sprintf("\n  regia's cross is younger than the split of either parent: than %.1f Ma (%.1f-%.1f). The A parted first in %.0f%% of the draws\n", mean(pmin(v, w)), q[1], q[2], 100*mean(v > w))) }
cat("\n  over the first Droseraceae split = the age divided by the age of that split, in every draw. The calibrations cancel out, this is what the sequences say\n  prior = calibrations without sequences. Where it equals the age, the age comes from the calibration\n  clock3 = rates change step by step; rootonly = without the calibration inside Droseraceae\n")
hr("3. THREE CLOCKS: THE SAME SPECIATION IN A, A' AND B, EACH WITH ITS OWN AGE")
if ("each" %in% names(R)) { s <- sm("each"); EA <- IN %>% select(node, event, kind, lineages, col) %>% inner_join(s, by="col") %>% filter(kind == "species", event %in% names(which(table(IN$event) > 1))) %>% mutate(l=lineages);
  # the wide ranges come from the calibrations, and all three copies share those. So also: the age over A's age, in every draw
  X <- do.call(rbind, R[["each"]]); a <- EA$col[match(paste(EA$event, "A"), paste(EA$event, EA$l))]; EA$over <- mapply(function(k, a) if (is.na(a) || k == a) "" else { v <- X[, k]/X[, a]; q <- hpd(v); sprintf("%.2f (%.2f-%.2f)", mean(v), q[1], q[2]) }, EA$col, a)
  pr(EA %>% transmute(split=event, copy=l, age=say(EA), `over A's age`=over) %>% mutate(split=factor(split, unique(EV$event))) %>% arrange(split, copy)) }

# ---- figure 4: when did every subgenome go its own way? 4: the four core species as one. 4b: every species
time_tree <- function(file, short, h, title, sub) {
  D <- upright(N); D$age <- ifelse(D$kind == "tip", 0, IN$m[match(D$node, IN$node)]); TB <- below(D); D$k <- vapply(TB[as.character(D$node)], kind, ""); CR <- IN$node[which(IN$calibrated == "crown")[1]]; age <- function(e) IN$m[match(e, IN$event)]
  D$wedge <- short & D$kind != "tip" & D$k != "mix" & vapply(TB[as.character(D$node)], function(v) all(sub("_.*", "", v) %in% c("binata","capensis","paradoxa","scorpioides")), NA); up <- function(k) D$parent[match(k, D$node)]
  under <- function(k) { p <- up(k); p > 0 && (D$wedge[match(p, D$node)] || under(p)) }; D <- D[!vapply(D$node, under, NA), ]; D <- D[order(D$y), ]; leaf <- D$kind == "tip" | D$wedge; at <- function(k) match(k, D$node)
  # rows from top to bottom. regia's B gets a row of its own between Dionaea's B and that of the core species
  y <- seq_len(sum(leaf)); d <- which(D$name[leaf] == "Dionaea_B"); dio_first <- any(D$k[leaf][-seq_len(d)] == "B"); row <- if (dio_first) d + 1 else d; y[y >= row] <- y[y >= row] + 1; D$y[leaf] <- y
  place <- function(k) { i <- at(k); if (!leaf[i]) D$y[i] <<- mean(vapply(D$node[D$parent == k], place, 0)); D$y[i] }; place(D$node[D$parent == 0]); nt <- max(D$y)
  XL <- max(IN$hi)*1.03; canvas(file, 12, h); plot(NA, xlim=c(-1.02*XL, .62*XL), ylim=c(nt + 1.75, -1.5 - .05*nt), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i"); g <- pretty(c(0, XL), 6); g <- g[g < XL]; segments(-g, .3, -g, nt + .6, col="#EAE8E2"); text(-g, nt + .95, g, cex=.8, col=SUB); text(-XL/2, nt + 1.4, "million years ago", cex=.85, col=SUB)
  n <- D[D$kind != "tip", ]; m <- match(n$node, IN$node); rect(-IN$hi[m], n$y - .13, -IN$lo[m], n$y + .13, col="#26262422", border=NA); z <- D[D$parent > 0, ]; segments(-D$age[at(z$parent)], z$y, -z$age, z$y, col=CL[z$k], lwd=3.4, lend=1)
  for (k in D$node[!leaf]) { y <- D$y[D$parent == k]; segments(-D$age[at(k)], min(y), -D$age[at(k)], max(y), col=CL[D$k[at(k)]], lwd=3.4, lend=2) }; w <- D[D$wedge, ]; for (i in seq_len(nrow(w))) polygon(-c(w$age[i], 0, 0), w$y[i] + c(0, -.3, .3), col=CL[w$k[i]], border=CL[w$k[i]])
  # the two origins of regia's B leave together with its A (from Dionaea's line) and with its A' (from the core species' line)
  a <- pmin(c(age(FA), age(MO)), .98*IN$m[match(CR, IN$node)]); a[is.na(a)] <- .8*IN$m[match(CR, IN$node)]; q <- D[D$parent == CR, ]; x <- -.84*min(a); segments(-a, c(q$y[q$name == "Dionaea_B"], q$y[q$name != "Dionaea_B"]), x, row, col=CL[["B"]], lwd=2.8, lty="11"); segments(x, row, 0, row, col=CL[["B"]], lwd=3.4, lend=1); points(x, row, pch=19, col=CL[["B"]], cex=.9)
  s <- D[D$kind == "species", ]; points(-s$age, s$y, pch=21, bg="white", col=INK, cex=.95, lwd=1.3); if (short) rim(-s$age - .010*XL, s$y - .13, sprintf("%.0f", s$age), adj=c(1,0), cex=.85, font=2)
  s <- D[D$kind == "subgenomes", ]; points(-s$age, s$y, pch=23, bg=INK, col="white", cex=1.7); rim(-s$age + .010*XL, s$y + .17*(1.05*nt + 3.25)/h, sprintf("%s  %.0f", gsub("'", "\u2032", sub(" from ", " | ", IN$event[match(s$node, IN$node)])), s$age), adj=c(0,.5), cex=.85, font=2)
  # right: the plants, and the subgenomes that each of them has
  tp <- rbind(data.frame(y=D$y[leaf], name=ifelse(D$wedge[leaf], paste0("core species_", D$k[leaf]), D$name[leaf])), data.frame(y=row, name="regia_B")); tp <- tp[order(tp$y), ]; q <- nice(tp$name); q$sp <- sub("D. core", "core", q$sp, fixed=TRUE); sp <- unique(q$sp[q$sp != "Nepenthes"]); ys <- if (short) setNames(sp, sp)[c("Dionaea","D. regia","core species")] else sort(vapply(setNames(sp, sp), function(s) mean(tp$y[q$sp == s]), 0))
  ys <- setNames(seq(2.4, nt - .9, length.out=length(ys)), names(ys)); xa <- .035*XL; xb <- .36*XL; u <- seq(0, 1, .02)
  for (r in seq_len(nrow(tp))) { if (q$sp[r] == "Nepenthes") { text(.008*XL, tp$y[r], "Nepenthes", adj=c(0,.5), cex=.95, font=3, col=INK); next }; text(.008*XL, tp$y[r], q$sub[r], adj=c(0,.5), cex=.88, font=2, col=INK); lines(xa + (xb - xa)*u, tp$y[r] + (ys[[q$sp[r]]] - tp$y[r])*(3*u^2 - 2*u^3), col=CL[sub(".*_", "", tp$name[r])], lwd=if (short) 3.2 else 2.4) }
  text(xb + .012*XL, ys, names(ys), adj=c(0,.5), font=ifelse(names(ys) == "core species", 1, 3), cex=1.1, col=INK); if (short) text(xb + .012*XL, ys + .42, c("A, B", "A, A\u2032, B: the cross", "A, A\u2032, B"), adj=c(0,.5), cex=.78, col=SUB)
  text(-XL, -.95 - .05*nt, title, adj=c(0,.5), font=2, cex=1.25, col=INK); text(-XL, -.42 - .05*nt, sub, adj=c(0,.5), cex=.74, col=SUB); stamp("shared"); invisible(dev.off()); cat("  wrote DR/fig/trees/", file, "\n", sep="") }
cat("\n"); time_tree("4_time_tree.png", TRUE, 6.4, "When every subgenome went its own way", "Dots: two lines of plants part. Diamonds: two subgenomes part. Numbers: million years. Grey bars: 95%. Triangles: the four core species. Dotted: regia's B, from both sides, not dated")
time_tree("4b_time_tree_all_species.png", FALSE, 8, "The same tree with every species", "Dots: species part, one age for all copies. Diamonds: subgenomes part. Grey bars: 95%. Dotted: regia's B, from both sides, not dated")

# ---- figure 5: do A, A' and B tell the same time?
if ("each" %in% names(R)) { e <- EV %>% filter(event %in% EA$event); canvas("5_three_clocks.png", 9, 1.6 + .75*nrow(e)); old <- max(EA$hi)*1.04; plot(NA, xlim=c(-1.72, .10)*old, ylim=c(nrow(e) + 1.25, -.8), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i"); g <- pretty(c(0, old), 6); g <- g[g <= old]; segments(-g, .4, -g, nrow(e) + .55, col="#EAE8E2"); text(-g, nrow(e) + .78, g, cex=.75, col=SUB); text(-old/2, nrow(e) + 1.08, "million years ago", cex=.8, col=SUB)
  text(-1.70*old, -.35, "The same speciation, dated by A, A\u2032 and B on their own", adj=c(0,.5), font=2, cex=1.1, col=INK); text(-1.70*old, .02, "Grey: the age when all three must agree", adj=c(0,.5), cex=.72, col=SUB)
  for (r in seq_len(nrow(e))) { text(-1.70*old, r, e$event[r], adj=c(0,.5), cex=.78, font=3, col=INK); rect(-e$hi[r], r - .36, -e$lo[r], r + .36, col="#26262412", border=NA); v <- EA[EA$event == e$event[r], ] %>% arrange(l); o <- seq(-.2, .2, length.out=max(2, nrow(v)))[seq_len(nrow(v))]; k <- c(A="A", `A'`="Ap", B="B")[v$l]
    segments(-v$hi, r + o, -v$lo, r + o, col=CL[k], lwd=3.5, lend=1); points(-v$m, r + o, pch=19, col=CL[k], cex=1.1); text(-v$lo + .012*old, r + o, gsub("'", "\u2032", v$l), adj=c(0,.5), cex=.62, col=SUB) }; stamp("each"); invisible(dev.off()); cat("  wrote DR/fig/trees/5_three_clocks.png\n") }
