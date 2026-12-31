#!/usr/bin/env Rscript
# DR65 -- which chromosomes are joined in D. regia and in the core species too?
#
# The chromosomes of a sundew are put together from pieces of the eight ancestral ones. Without
# the phasing one can only ask: do the same two ancestral chromosomes meet? With it: do the same
# two SUBGENOMES meet, 6-A' with 9-B and not with 9-A?
#
# DRAWN    every two ancestral chromosomes that meet in regia and in all four core species. The
#          rule picks them, not the eye. Blocks, colours and chromosome numbers are those of the
#          riparian (the first half of DR49 runs here). Ribbons join the same subgenome only
#   15     the same two subgenomes meet in all five
#   16     the same two chromosomes, but not the same subgenomes in all five
# MARKS    black: the two subgenomes that meet here also meet in the other of the two, regia or a core
#          species. White: other subgenomes
# PRINTED  where the two are broken, in % of the chromosome of Dionaea, which has every ancestral
#          chromosome in one piece: 0 and 100 are its ends (for A' the place on Dionaea's A)
#          how many pairs would regia share if its pieces were joined at random?
#          who is next to regia's B genes on these chromosomes, and on all others? (votes of DR44)
#
# IN   what DR49 reads, DR/out/DR40_joins.csv, DR44_votes.csv
# OUT  DR/out/DR65_joins.csv, DR/fig/trees/15_same_subgenomes_meet.png, 16_other_subgenomes_meet.png
# RUN  Rscript DR/DR65_rearrangements.R (a minute)
setwd(Sys.getenv("SUBG_BASE", getwd())); ONLY_DATA <- TRUE; WITHOUT <- "Dionaea_muscipula"; invisible(capture.output(source("DR/DR49_riparian.R"))); options(width=200); set.seed(65)
core <- c("binata","paradoxa","scorpioides","capensis"); LAST <- 8; ROUNDS <- 10000; nr <- function(v) suppressWarnings(as.integer(sub("\\D*(\\d+).*", "\\1", v))); half <- function(p) ifelse(p == "B", "B", "A")
name <- function(r, c) paste0(nr(r), "-", sub("Ap", "A'", c)); at_ <- function(u) 10*nr(u) + match(sub(".*-", "", u), c("A","A'","B"), nomatch=9); pair <- function(a, b) ifelse(at_(a) > at_(b), paste(b, "+", a), paste(a, "+", b))      # the lower number first, 6-A' + 9-B

# ---- 1. the joins of DR40
J <- as.data.frame(rd("DR40_joins.csv"))
J$key <- paste0("Drosera_", J$species, " ", J$chr); J <- J[J$key %in% L$key, ]; J$pos <- mapply(rank_at, J$key, J$mb); J$two <- paste(pmin(nr(J$r1), nr(J$r2)), pmax(nr(J$r1), nr(J$r2)))
# the pieces on either side, as they are drawn, and the break point: where the last genes before the join lie on Dionaea's chromosome, drawn on to the join (as in DR40)
DI <- C %>% filter(genome == "Dionaea_muscipula") %>% group_by(key) %>% mutate(own=home == names(sort(-table(home)))[1]) %>% filter(own) %>% arrange(r, .by_group=TRUE) %>% mutate(p=(row_number() - .5)/n()) %>% ungroup() %>% distinct(locus, part, .keep_all=TRUE); place <- setNames(DI$p, paste(DI$locus, DI$part))
side <- function(key, pos, left) { s <- S[S$key == key & S$part != "N", ]; m <- (s$r0 + s$r1)/2; s <- s[if (left) m < pos else m > pos, ]; if (!nrow(s)) return(c(NA, NA, NA, Inf)); s <- s[if (left) nrow(s) else 1, ]
  k <- C[which(C$strip == s$strip), ]; k <- k[order(k$r), ]; y <- place[paste(k$locus, half(k$part))]; y <- y[!is.na(y)]; if (!left) y <- rev(y); y <- unname(tail(y, LAST)); e <- NA; if (length(y) >= 3) { x <- seq_along(y); q <- combn(x, 2); up <- median((y[q[2,]] - y[q[1,]])/(q[2,] - q[1,])); e <- 100*min(1, max(0, median(y - up*x) + up*(length(y) + .5))) }
  c(name(s$anc, s$part), e, s$strip, if (left) pos - s$r1 else s$r0 - pos) }
X <- as.data.frame(t(mapply(function(k, p) c(side(k, p, TRUE), side(k, p, FALSE)), J$key, J$pos)), row.names=FALSE); names(X) <- c("left","left_at","ls","lg","right","right_at","rs","rg"); J <- cbind(J, X); for (v in c("left_at","right_at","ls","rs","lg","rg")) J[[v]] <- as.numeric(J[[v]])
# an A piece that could not be told from A' has no stripe. Then the next stripe is not the piece of this join: "?"
nl <- nr(J$left); nR <- nr(J$right); a <- nr(J$r1); b <- nr(J$r2); fits <- function(n) !is.na(n) & (n == a | n == b); twice <- fits(nl) & fits(nR) & nl == nR & a != b; wrong_l <- !fits(nl) | twice & J$lg > J$rg; wrong_r <- !fits(nR) | twice & J$lg <= J$rg
J[wrong_l, c("left_at","ls")] <- NA; J$left[wrong_l] <- "?"; J[wrong_r, c("right_at","rs")] <- NA; J$right[wrong_r] <- "?"
J$who <- ifelse(J$left == "?" | J$right == "?", NA, pair(J$left, J$right)); J$chrom <- nr(J$chr); J <- J[order(match(J$species, c("regia", core)), J$chrom, J$pos), ]
has <- function(v, s) setdiff(unique(v[J$species == s]), NA); all4 <- function(v) Reduce(intersect, lapply(core, function(s) has(v, s))); TWO <- intersect(has(J$two, "regia"), all4(J$two)); FOUR <- all4(J$who); MINE <- has(J$who, "regia"); SAME <- intersect(MINE, FOUR); ANY <- intersect(MINE, unlist(lapply(core, function(s) has(J$who, s))))
also <- function(u) { s <- core[vapply(core, function(s) u %in% has(J$who, s), NA)]; if (length(s) == 4) "all core species" else if (length(s)) paste("also", paste("D.", s, collapse=", ")) else "no core species" }
write_csv(J %>% transmute(species, chr, mb, left, left_break=round(left_at, 1), right, right_break=round(right_at, 1), ancestral=two, subgenomes=who), "DR/out/DR65_joins.csv")

# ---- 2. print
pc <- function(v) ifelse(is.na(v), "?", sprintf("%.0f", v)); say <- function(v) if (length(v)) paste(v, collapse=", ") else "none"
walk <- function(j) { o <- ""; at <- NA; for (i in seq_len(nrow(j))) { a <- j[i, ]; o <- paste0(o, if (!is.na(a$ls) && !is.na(at) && at == a$ls) "" else paste0(if (i > 1) "  ..  ", a$left), " (", pc(a$left_at), " | ", pc(a$right_at), ") ", a$right); at <- a$rs }; o }
cat("\n  WHO IS JOINED TO WHOM? Every two ancestral chromosomes that meet in regia and in all four core species\n  in brackets: where each is broken, % of Dionaea's chromosome. 0 and 100 are its ends\n")
for (q in TWO) { w <- unique(na.omit(J$who[J$two == q])); cat(sprintf("\n  %s: %s\n", sub(" ", " and ", q), if (any(w %in% SAME)) paste0("the same subgenomes in all five, ", say(intersect(w, SAME))) else sprintf("regia %s, all core species %s", say(vapply(intersect(w, MINE), function(u) sprintf("%s (%s)", u, also(u)), "")), say(intersect(w, FOUR)))))
  for (s in c("regia", core)) for (h in unique(J$chrom[J$species == s & J$two == q])) cat(sprintf("    %-12s chr%-3d %s\n", s, h, walk(J[J$species == s & J$two == q & J$chrom == h, ]))) }
cat("\n  all joins of regia:\n"); for (h in unique(J$chrom[J$species == "regia"])) cat(sprintf("    chr%-3d %s\n", h, walk(J[J$species == "regia" & J$chrom == h, ])))
e <- function(p) p <= 10 | p >= 90; J$how <- c("middle to middle","end into a middle","end to end")[1 + e(J$left_at) + e(J$right_at)]; cat("\n  how the pieces are joined, all joins (an end: within 10% of it):\n\n"); print(as.data.frame.matrix(table(factor(J$species, c("regia", core)), factor(J$how, c("end to end","end into a middle","middle to middle")))))
z <- unlist(strsplit(MINE, " + ", fixed=TRUE)); by_chance <- replicate(ROUNDS, { v <- matrix(sample(z), 2); length(intersect(unique(pair(v[1, ], v[2, ])), FOUR)) })
cat(sprintf("\n  all four core species have %d pairs of subgenomes in common: %s\n  regia has %d different pairs, %d of them are among those. Joined at random it would be %.2f (95%%: %.0f to %.0f), p = %.3f\n", length(FOUR), say(FOUR), length(MINE), length(SAME), mean(by_chance), quantile(by_chance, .025), quantile(by_chance, .975), (1 + sum(by_chance >= length(SAME)))/(ROUNDS + 1)))
three <- Reduce(intersect, lapply(c("regia","paradoxa","scorpioides"), function(s) has(J$who, s))); cat(sprintf("  only in regia, paradoxa and scorpioides, not in binata and capensis: %s\n", say(setdiff(three, c(has(J$who, "binata"), has(J$who, "capensis"))))))
if (file.exists("DR/out/DR44_votes.csv") && length(SAME)) { g <- C %>% filter(genome == "Drosera_regia", part == "B", !is.na(strip)) %>% distinct(locus, .keep_all=TRUE); V <- rd("DR44_votes.csv") %>% filter(part == "B"); V$key <- g$key[match(V$locus, g$locus)]; V <- V[!is.na(V$key), ]; on <- V$key %in% J$key[J$species == "regia" & J$who %in% SAME]; n <- rbind(tabulate(V$vote[on], 3), tabulate(V$vote[!on], 3)); sh <- round(100*n/rowSums(n))
  cat(sprintf("\n  who is next to regia's B genes? Dionaea / the core species / neither, %%\n    on chr%-12s %d / %d / %d (%d genes)\n    on all others   %d / %d / %d (%d genes), Dionaea against core: p = %.2f\n", paste(unique(J$chrom[J$species == "regia" & J$who %in% SAME]), collapse=" and "), sh[1,1], sh[1,2], sh[1,3], sum(n[1, ]), sh[2,1], sh[2,2], sh[2,3], sum(n[2, ]), fisher.test(n[, 1:2])$p.value)) }

# ---- 3. draw. One panel for every two ancestral chromosomes, rows as in the riparian, without Dionaea
W <- 10.4; LEFT <- 1.32; MID <- .50; GAP <- .10; HB <- .115; AIR <- .028; ROW <- .80; TOP <- 1.58; BOT <- .98; OTHER <- "#E4E2DB"; t_ <- seq(0, pi, length.out=60); curve_ <- (1 - cos(t_))/2; SP <- c("Nepenthes_gracilis", paste0("Drosera_", c("regia", core))); PW <- (W - LEFT - MID - .18)/2
keys <- function(q, k) { a <- paste0("chr", strsplit(q, " ")[[1]], "_dom"); if (k == 1) L$key[L$genome == SP[1] & L$chr %in% a][order(L$x1[L$genome == SP[1] & L$chr %in% a])] else { u <- L[L$key %in% J$key[J$two == q] & L$genome == SP[k], ]; u$key[order(u$x1)] } }
len <- function(k) L$n[match(k, L$key)]; sx <- min(unlist(lapply(TWO, function(q) vapply(seq_along(SP), function(k) { u <- keys(q, k); (PW - GAP*(length(u) - 1))/sum(len(u)) }, 0))))       # inches per gene, the same in every panel
tx <- function(x, y, s, col=INK, cex=.85, adj=0, ...) text(x, y, s, col=col, cex=cex, adj=c(adj, .5), ...)
tri <- function(x, y, full, b=x) polygon(c(b - .058, b + .058, x), c(y + .125, y + .125, y + .012), col=if (full) INK else "white", border=INK, lwd=1.1)
panel <- function(q, x0, H, letter) { a <- paste0("chr", strsplit(q, " ")[[1]], "_dom"); gy <- function(k) H - TOP - (length(SP) - k)*ROW; P <- NULL; w <- J[J$two == q, ]; mine <- unique(na.omit(w$who)); both <- intersect(mine, SAME)
  show <- S$strip[S$part == "N" | S$anc %in% a & (S$strip %in% c(w$ls, w$rs) | name(S$anc, S$part) %in% unlist(strsplit(both, " + ", fixed=TRUE)))]; RP <- R[R$anc %in% a & R$strip1 %in% show & R$strip2 %in% show, ]       # drawn in colour: the pieces that meet, and the other pieces of a pair that all five have
  for (k in seq_along(SP)) { u <- keys(q, k); l <- len(u)*sx; x <- cumsum(c(0, l[-length(l)] + GAP)); wide <- sum(l) + GAP*(length(u) - 1); at <- x0 + (PW - wide)/2; Z <- RP[RP$key2 %in% u & RP$above == SP[k] & RP$key1 %in% P$key, ]                          # a row stands above its ribbons, as far as the panel allows
    if (nrow(Z)) { up <- x[match(Z$key2, u)] + (Z$a2 + Z$b2)/2*sx; lo <- P$x[match(Z$key1, P$key)] + (Z$a1 + Z$b1)/2*sx; at <- min(max(weighted.mean(lo - up, Z$loci), x0), x0 + PW - wide) }; P <- rbind(P, data.frame(key=u, x=at + x, n=len(u), y=gy(k), row=k)) }
  px <- function(key, r) { j <- match(key, P$key); P$x[j] + r*sx }; Z <- RP[RP$key1 %in% P$key & RP$key2 %in% P$key, ]; Z <- Z[order(-(Z$b1 - Z$a1 + Z$b2 - Z$a2)), ]
  for (j in seq_len(nrow(Z))) { z <- Z[j, ]; y0 <- P$y[match(z$key1, P$key)] + HB + AIR; y3 <- P$y[match(z$key2, P$key)] - HB - AIR; st <- .07*(y3 - y0); y <- y0 + st + (y3 - y0 - 2*st)*t_/pi; b <- px(z$key1, c(z$a1, z$b1)); u <- px(z$key2, if (z$turned) c(z$b2, z$a2) else c(z$a2, z$b2)); l <- b[1] + (u[1] - b[1])*curve_; r <- b[2] + (u[2] - b[2])*curve_
    xx <- c(l[1], l, l[60], r[60], rev(r), r[1]); yy <- c(y0, y, y3, y3, rev(y), y0); polygon(xx, yy, col=NA, border=adjustcolor("white", .9), lwd=1.5); polygon(xx, yy, col=adjustcolor(UNIT[[z$anc]], .92), border=dark(UNIT[[z$anc]]), lwd=.45) }
  for (j in seq_len(nrow(P))) { p <- P[j, ]; x1 <- p$x; x2 <- p$x + p$n*sx; s <- S[S$key == p$key & S$strip %in% show, ]; nep <- p$row == 1; for (d in if (nep) 1 else if (p$row == length(SP)) -1 else c(-1, 1)) for (i in seq_len(nrow(s))) { v <- p$y + d*(HB + AIR); rect(px(p$key, s$r0[i]), v, px(p$key, s$r1[i]), v + d*.055, col=UNIT[[s$anc[i]]], border=dark(UNIT[[s$anc[i]]]), lwd=.45) }       # a short end in the colour of the ancestral chromosome, also where no ribbon starts
    rect(x1, p$y - HB, x2, p$y + HB, col="white", border=NA); for (g in list(c(-HB, -HB*.45), c(HB*.45, HB))) { rect(x1, p$y + g[1], x2, p$y + g[2], col=if (nep) UNIT[[s$anc[1]]] else OTHER, border=NA); if (!nep) rect(px(p$key, s$r0), p$y + g[1], px(p$key, s$r1), p$y + g[2], col=CL[s$part], border=NA) }
    rect(x1, p$y - HB, x2, p$y + HB, col=NA, border=INK, lwd=.7); v <- nr(sub("^\\S+ ", "", p$key)); tx((x1 + x2)/2, p$y, v, cex=max(.42, .72*min(1, .94*(x2 - x1)/strwidth(v, cex=.72))), adj=.5)
    m <- w[w$key == p$key, ]; if (nrow(m)) { m <- m[order(m$pos), ]; t <- px(p$key, m$pos); b <- t; for (i in seq_along(b)[-1]) b[i] <- max(b[i], b[i-1] + .135); b <- b - (mean(b) - mean(t)); for (i in order(m$who %in% ANY)) tri(t[i], p$y + HB + AIR, m$who[i] %in% ANY, b[i]) } }
  nice <- function(v) gsub("A'", "A\u2032", gsub(" + ", " with ", v, fixed=TRUE), fixed=TRUE); yt <- H - .92; r1 <- intersect(mine, MINE); c4 <- intersect(mine, FOUR)
  tx(x0, yt, letter, cex=1.15, font=2); tx(x0 + .22, yt, if (length(both)) nice(paste(both, collapse=", ")) else paste("chromosomes", sub(" ", " and ", q)), cex=1.0, font=2)
  if (!length(both)) tx(x0 + .22, yt - .21, sprintf("D. regia: %s. Core: %s", paste(vapply(r1, function(u) sprintf("%s (%s)", nice(u), also(u)), ""), collapse=", "), if (length(c4)) nice(paste(c4, collapse=", ")) else "not the same in all"), SUB, .80)
  gy }
draw <- function(file, qs, title, sub, marks) { if (!length(qs)) { unlink(file.path("DR/fig/trees", file)); cat("  nothing to draw for", file, "\n"); return(invisible()) }; h1 <- TOP + (length(SP) - 1)*ROW + .30; rows <- ceiling(length(qs)/2); H <- h1*rows + BOT - .30
  png(file.path("DR/fig/trees", file), width=W*300, height=H*300, res=300, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK); plot(NA, xlim=c(0, W), ylim=c(0, H), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i"); tx(.12, H - .24, title, cex=1.15, font=2); tx(.12, H - .50, sub, SUB, .78); if (nzchar(NOTE)) tx(W - .15, H - .24, NOTE, "#B3261E", .85, 1, font=2)
  for (i in seq_along(qs)) { r <- (i - 1) %/% 2; gy <- panel(qs[i], LEFT + (i - 1) %% 2*(PW + MID), H - r*h1, letters[i]); if (i %% 2) for (k in seq_along(SP)) tx(LEFT - .14, gy(k), sub("Drosera_", "D. ", sub("_gracilis", "", SP[k])), cex=.92, adj=1, font=3) }
  y <- .40; x <- .12; for (k in 1:4) { rect(x, y - .065, x + .20, y + .065, col=c(CL, OTHER)[k], border=NA); v <- c(NICE, "everything else")[k]; tx(x + .26, y, v, cex=.80); x <- x + .26 + strwidth(v, cex=.80) + .24 }
  for (m in seq_along(marks)) { tri(x + .10, y - .07, names(marks)[m] == "black"); tx(x + .22, y, marks[m], cex=.80); x <- x + .22 + strwidth(marks[m], cex=.80) + .24 }; g <- 1000*sx; rect(.12, .13, .12 + g, .155, col=INK, border=NA); tx(.12 + g + .07, .143, "1,000 genes", SUB, .70)
  invisible(dev.off()); cat("  wrote DR/fig/trees/", file, "\n", sep="") }
same <- vapply(TWO, function(q) any(J$who[J$two == q] %in% SAME), NA); cat("\n")
KEY <- c(black="the same two subgenomes in D. regia and a core species", white="other subgenomes"); about <- "Ribbons: the ancestral chromosome, in the colours of the bottom row. They join the same subgenome only. Chromosome numbers as in the riparian"
draw("15_same_subgenomes_meet.png", TWO[same], "The same two subgenomes meet in D. regia and in all four core species", about, KEY)
draw("16_other_subgenomes_meet.png", TWO[!same], "The same two chromosomes meet, but mostly other subgenomes", about, KEY)
