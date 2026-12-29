#!/usr/bin/env Rscript
# ============================================================================
# DR49 -- the riparian, drawn with A, A' and B
#
# LAYOUT    GENESPACE's own, read from the plot it saved: the same rows, order of
#           chromosomes, gaps, gene order as the scale, and the curve of its
#           ribbons. If that file is missing or holds other chromosomes than the
#           labels, the chromosomes are ordered here by their place on Nepenthes
# BOXES     a chromosome is coloured by its blocks: B from DR02, A and A' from DR35,
#           grey = no label. A Dionaea chromosome is A or B as a whole
# RIBBONS   join two neighbouring rows where both plants have a copy of the same
#           locus in the same subgenome: A with A, A' with A', B with B. Synteny
#           alone also links A with A' and with B (each locus was there three
#           times); those links are left out. That is what the phasing adds.
#           Nepenthes left before A and B parted: each of its chromosomes leads to
#           one A and one B chromosome of Dionaea. Dionaea has no A', so A' starts
#           at regia
# ONE RIBBON  at least MIN loci that lie close together in both plants (no more
#           than NEAR shared loci apart) and inside one block on either side. So a
#           ribbon begins and ends in a block of its own subgenome. Checked below
#
# IN   DR/out/DR35_copies.csv, DR35_pieces.csv, DR02_blocks.csv,
#      ../genespace/results/combBed.txt,
#      ../genespace/riparian/Nepenthes_gracilis_geneOrder_rSourceData.rda
# OUT  DR/fig/trees/12_riparian.png                        ribbons in the colours of A, A', B
#      DR/fig/trees/12b_riparian_ancestral_colours.png     the same ribbons in GENESPACE's colours of the ancestral chromosomes, A, A', B on the boxes only
#      DR/out/DR49_ribbons.csv
# RUN  Rscript DR/DR49_riparian.R          under a minute
# ============================================================================
.p <- grep("micromamba_envs/smk", .libPaths(), value=TRUE); if (length(.p)) .libPaths(.p)
suppressPackageStartupMessages({ library(dplyr); library(readr) })
options(width=170, dplyr.summarise.inform=FALSE); setwd(Sys.getenv("SUBG_BASE", getwd())); dir.create("DR/fig/trees", showWarnings=FALSE, recursive=TRUE); NOTE <- Sys.getenv("FIG_NOTE")
MIN <- 5; NEAR <- 15
CL <- c(A="#1D9E75", Ap="#86CDB2", B="#D85A30"); INK <- "#262624"; SUB <- "#66645F"; GREY <- "#D8D5CD"; NICE <- c(A="A", Ap="A\u2032", B="B")
UNIT <- setNames(colorRampPalette(c("#C4645C","#F5915C","#FFC765","#FCF8D5","#BEF3F9","#66B8FF","#6666FF","#9C63E1","#F4BDFF"))(8), paste0("chr", c(2:7, 9, 10), "_dom"))    # GENESPACE's own (its function gs_colors), as in figure 1
dark <- function(k) { m <- col2rgb(k)*.78/255; rgb(m[1, ], m[2, ], m[3, ]) }; ink_on <- function(k) ifelse(colSums(col2rgb(k)*c(.299, .587, .114)) > 150, INK, "white")
rd <- function(f) read_csv(file.path("DR/out", f), show_col_types=FALSE)

# ---- 1. every gene: its place in the order along its chromosome
B <- read_tsv("../genespace/results/combBed.txt", show_col_types=FALSE) %>% select(chr, start, end, id, ord, genome) %>% mutate(mb=(start + end)/2e6, key=paste(genome, chr)) %>% arrange(key, ord) %>% group_by(key) %>% mutate(r=row_number(), n=n()) %>% ungroup()
C <- rd("DR35_copies.csv") %>% filter(!is.na(sub)) %>% mutate(part=ifelse(label == "N", "N", sub("^.*_", "", sub)), key=paste(genome, chr)); i <- match(paste(C$genome, C$gene), paste(B$genome, B$id)); C$r <- B$r[i]
if (anyNA(C$r) || any(B$key[i] != C$key)) stop("copies that are not in GENESPACE's gene table: labels and genes are from two different runs")
BLK <- rd("DR02_blocks.csv") %>% mutate(key=paste(genome, chr)); PC <- rd("DR35_pieces.csv") %>% mutate(key=paste(genome, chr)); MB <- split(B$mb, B$key); rank_at <- function(k, mb) vapply(seq_along(mb), function(j) sum(MB[[k]] <= mb[j]), 0L)

# ---- 2. the strips: blocks, and inside an A block its pieces (A or A'), from border to border as in figure 3a
strips <- list()
for (j in seq_len(nrow(BLK))) { b <- BLK[j, ]; if (b$label == "B") { strips[[length(strips) + 1]] <- data.frame(key=b$key, from=b$lo, to=b$hi, part="B", anc=b$region); next }
  v <- PC[PC$key == b$key & (PC$from + PC$to)/2 >= b$lo & (PC$from + PC$to)/2 <= b$hi, ]; v <- v[order(v$from), ]
  if (b$genome == "Drosera_regia") { l <- C$part[C$key == b$key & C$mb >= b$first_mb & C$mb <= b$last_mb]; l <- l[l %in% c("A","Ap")]; v <- data.frame(from=b$first_mb, to=b$last_mb, lineage=if (length(l)) names(sort(-table(l)))[1] else NA_character_) }
  if (!nrow(v)) v <- data.frame(from=b$first_mb, to=b$last_mb, lineage=NA_character_); n <- nrow(v); cut <- if (n > 1) (v$to[-n] + v$from[-1])/2 else numeric(0)
  strips[[length(strips) + 1]] <- data.frame(key=b$key, from=c(b$lo, cut), to=c(cut, b$hi), part=v$lineage, anc=b$region) }
S <- bind_rows(strips); S$r0 <- S$r1 <- 0L; for (k in unique(S$key)) { w <- S$key == k; S$r0[w] <- rank_at(k, S$from[w]); S$r1[w] <- rank_at(k, S$to[w]) }
D <- C %>% filter(genome == "Dionaea_muscipula") %>% group_by(key) %>% summarise(part=names(sort(-table(part)))[1], anc=names(sort(-table(home)))[1]) %>% ungroup(); S <- bind_rows(S, D %>% mutate(r0=0L, r1=lengths(MB)[key]))
N <- C %>% filter(genome == "Nepenthes_gracilis") %>% distinct(key, anc=home); S <- bind_rows(S, N %>% mutate(part="N", r0=0L, r1=lengths(MB)[key])) %>% filter(r1 > r0, !is.na(part)) %>% arrange(key, r0) %>% mutate(strip=row_number())
C$strip <- NA_integer_; for (k in unique(C$key)) { w <- which(C$key == k); s <- S[S$key == k, ]; if (!nrow(s)) next; j <- findInterval(C$r[w], s$r0, left.open=TRUE); ok <- j > 0; ok[ok] <- C$r[w][ok] <= s$r1[j[ok]] & C$part[w][ok] == s$part[j[ok]]; C$strip[w][ok] <- s$strip[j[ok]] }
cat(sprintf("  copies: %s with a subgenome, %.1f%% of them on a strip of their own colour (only these are linked)\n", format(nrow(C), big.mark=","), 100*mean(!is.na(C$strip))))

# ---- 3. where the chromosomes stand
ROWS <- c("Nepenthes_gracilis","Dionaea_muscipula","Drosera_regia","Drosera_binata","Drosera_paradoxa","Drosera_scorpioides","Drosera_capensis"); f <- "../genespace/riparian/Nepenthes_gracilis_geneOrder_rSourceData.rda"; L <- NULL
if (file.exists(f)) { e <- new.env(); load(f, envir=e); L <- as.data.frame(e[[ls(e)[1]]]$sourceData$chromosomes); L <- data.frame(genome=as.character(L$genome), chr=as.character(L$chr), x1=L$x1, x2=L$x2, row=(L$y1 + L$y2)/2); L$key <- paste(L$genome, L$chr); from <- "GENESPACE's saved plot"
  u <- C$key[!is.na(C$strip)]; miss <- setdiff(unique(u), L$key); if (length(miss)) { few <- mean(u %in% miss) < .02; cat(sprintf("  GENESPACE's saved plot lacks %d chromosomes with labels (%s), %.1f%% of the copies: %s\n", length(miss), paste(head(miss, 3), collapse=", "), 100*mean(u %in% miss), if (few) "left out" else "not used, own order")); if (!few) L <- NULL } }
if (is.null(L)) { nep <- C %>% filter(genome == "Nepenthes_gracilis") %>% mutate(x=(match(chr, names(UNIT)) + r/max(r))) %>% distinct(locus, x); L <- C %>% inner_join(nep, by="locus") %>% group_by(genome, chr, key) %>% summarise(at=median(x)) %>% ungroup() %>% mutate(row=match(genome, ROWS), len=unname(lengths(MB)[key])) %>% arrange(row, at)
  gap <- .12*max(tapply(L$len, L$genome, sum))/20; L <- L %>% group_by(genome) %>% mutate(x2=cumsum(len + gap) - gap, x1=x2 - len, mid=(max(x2) + min(x1))/2, x1=x1 - mid, x2=x2 - mid) %>% ungroup() %>% as.data.frame(); from <- "their place on Nepenthes (no saved GENESPACE plot that fits)" }
L <- L[L$key %in% names(MB), ]; L$row <- rank(-L$row, ties.method="min"); L$row <- match(L$row, sort(unique(L$row), decreasing=TRUE)); L$n <- unname(lengths(MB)[L$key]); X <- function(key, r) { j <- match(key, L$key); L$x1[j] + r/L$n[j]*(L$x2[j] - L$x1[j]) }                # row 1 = the lowest
least <- .0045*(max(L$x2) - min(L$x1)); for (k in unique(L$row)) { w <- which(L$row == k); w <- w[order(L$x1[w])]; if (length(w) < 2) next; add <- c(0, cumsum(pmax(least - (L$x1[w[-1]] - L$x2[w[-length(w)]]), 0))); L$x1[w] <- L$x1[w] + add - max(add)/2; L$x2[w] <- L$x2[w] + add - max(add)/2 }    # GENESPACE leaves next to no room between the chromosomes of the widest genome. Lengths stay as they are
RG <- L$genome[match(seq_len(max(L$row)), L$row)]; cat(sprintf("  chromosomes: %d in %d rows, order from %s\n  rows, from below: %s\n", nrow(L), max(L$row), from, paste(sub("Drosera_", "D. ", sub("_gracilis|_muscipula", "", RG)), collapse=", ")))

# ---- 4. the ribbons
R <- list(); links <- NULL
for (k in seq_len(length(RG) - 1)) { P <- C %>% filter(genome == RG[k], !is.na(strip), key %in% L$key) %>% select(locus, home, part, key, r, strip); Q <- C %>% filter(genome == RG[k+1], !is.na(strip), key %in% L$key) %>% select(locus, part, key, r, strip)
  Z <- if ("Nepenthes_gracilis" %in% RG[k + 0:1]) inner_join(P, Q, by="locus", suffix=c("1","2"), relationship="many-to-many") %>% mutate(part=ifelse(part1 == "N", part2, part1)) else inner_join(P, Q, by=c("locus","part"), suffix=c("1","2"), relationship="many-to-many")
  if (!nrow(Z)) next; dense <- function(key, r) ave(r, key, FUN=function(v) match(v, sort(unique(v)))); Z$l1 <- dense(Z$key1, Z$r1); Z$l2 <- dense(Z$key2, Z$r2)
  Z$run <- ave(Z$l1, Z$strip1, Z$strip2, FUN=function(v) 0); g <- split(seq_len(nrow(Z)), paste(Z$strip1, Z$strip2)); for (w in g) Z$run[w] <- if (length(w) < MIN) 0 else { cl <- cutree(hclust(dist(cbind(Z$l1[w], Z$l2[w]), "maximum"), "single"), h=NEAR); ifelse(tabulate(cl)[cl] >= MIN, cl, 0) }
  links <- rbind(links, data.frame(below=RG[k], above=RG[k+1], loci=nrow(Z), in_ribbons=sum(Z$run > 0)))
  R[[k]] <- Z %>% filter(run > 0) %>% group_by(strip1, strip2, run, part, key1, key2) %>% summarise(loci=n(), anc=names(sort(-table(home)))[1], a1=min(r1) - 1, b1=max(r1), a2=min(r2) - 1, b2=max(r2), turned=isTRUE(suppressWarnings(cor(l1, l2)) < 0)) %>% ungroup() %>% mutate(row=k) }
R <- bind_rows(R) %>% mutate(x1=X(key1, a1), x2=X(key1, b1), y1=X(key2, ifelse(turned, b2, a2)), y2=X(key2, ifelse(turned, a2, b2)), below=RG[row], above=RG[row+1])
wrong <- function(key, a, b, strip) sum(mapply(function(k, a, b, s) { j <- S[S$key == k & S$r1 > a & S$r0 < b, ]; any(j$strip != s) }, key, a, b, strip)); p1 <- S$part[match(R$strip1, S$strip)]; p2 <- S$part[match(R$strip2, S$strip)]; a1 <- S$anc[match(R$strip1, S$strip)]; a2 <- S$anc[match(R$strip2, S$strip)]
cat(sprintf("  ribbons: %d. Between different subgenomes (homeologs): %d. Ends that touch another block: %d of %d. Between blocks of different ancestral chromosomes: %d\n\n", nrow(R), sum(p1 != p2 & p1 != "N" & p2 != "N"), wrong(R$key1, R$a1, R$b1, R$strip1) + wrong(R$key2, R$a2, R$b2, R$strip2), 2*nrow(R), sum(a1 != a2)))
nm <- function(g) sub("Drosera_", "", sub("_gracilis|_muscipula", "", g)); print(as.data.frame(R %>% group_by(row, below=nm(below), above=nm(above)) %>% summarise(A=sum(part == "A"), Ap=sum(part == "Ap"), B=sum(part == "B")) %>% ungroup() %>% left_join(links %>% mutate(below=nm(below), above=nm(above)), by=c("below","above")) %>% transmute(below, above, `ribbons A`=A, `A'`=Ap, B, `copies linked`=loci, `% in a ribbon`=round(100*in_ribbons/loci))), row.names=FALSE)
write_csv(R %>% select(below, above, part, ancestral=anc, chr_below=key1, chr_above=key2, loci, turned), "DR/out/DR49_ribbons.csv")

# ---- 5. draw
W <- 10.4; H <- 7.3; AIR <- .028; LEFT <- 1.32; TOP <- .98; BOT <- .42; HB <- .115; t_ <- seq(0, pi, length.out=60); curve_ <- (1 - cos(t_))/2    # GENESPACE's curve; HB: half the height of a chromosome, AIR: from there to a ribbon, both in inches
# by="part": ribbons and strips in the colours of A, A', B. by="anc": ribbons in the colours of the ancestral chromosomes, which are the boxes of Nepenthes; A, A', B are on the other boxes only
draw <- function(file, by, title, sub) { anc <- by == "anc"; air <- if (anc) AIR else 0
  png(file.path("DR/fig/trees", file), width=W*300, height=H*300, res=300, type="cairo"); par(mar=c(0,0,0,0), xpd=NA, family="sans", fg=INK); plot(NA, xlim=c(0, W), ylim=c(0, H), axes=FALSE, xlab="", ylab="", xaxs="i", yaxs="i")
  lo <- min(L$x1); sx <- (W - LEFT - .18)/(max(L$x2) - lo); gx <- function(x) LEFT + (x - lo)*sx; nr <- max(L$row); room <- pmin(pmax(sqrt(tabulate(R$row, nr - 1)/median(tabulate(R$row, nr - 1))), .85), 1.4); if (grepl("Nepenthes", RG[1])) room[1] <- .8; yy <- BOT + HB + c(0, cumsum(room))/sum(room)*(H - TOP - BOT - 2*HB); gy <- function(row) yy[row]      # more room where there are more ribbons
  o <- order(-(abs(R$x2 - R$x1) + abs(R$y2 - R$y1))); for (j in o) { q <- R[j, ]; y0 <- gy(q$row) + HB + air; y3 <- gy(q$row + 1) - HB - air; st <- .07*(y3 - y0); y <- y0 + st + (y3 - y0 - 2*st)*t_/pi    # wide ribbons first, so that narrow ones stay visible
    l <- gx(q$x1) + (gx(q$y1) - gx(q$x1))*curve_; r <- gx(q$x2) + (gx(q$y2) - gx(q$x2))*curve_; px <- c(l[1], l, l[60], r[60], rev(r), r[1]); py <- c(y0, y, y3, y3, rev(y), y0); k <- if (anc) adjustcolor(UNIT[[q$anc]], .92) else if (grepl("Nepenthes", q$below)) adjustcolor("#C9C5BB", .75) else adjustcolor(CL[[q$part]], .88)
    polygon(px, py, col=NA, border=adjustcolor("white", if (anc) .9 else .8), lwd=if (anc) 1.5 else 1.1); polygon(px, py, col=k, border=if (anc) dark(UNIT[[q$anc]]) else k, lwd=if (anc) .45 else .35) }    # a white rim keeps neighbours apart; the edge in its own colour keeps a stretched ribbon visible
  for (j in seq_len(nrow(L))) { a <- gx(L$x1[j]); b <- gx(L$x2[j]); y <- gy(L$row[j]); s <- S[S$key == L$key[j] & S$part != "N", ]; rect(a, y - HB, b, y + HB, col="white", border=NA)
    nep <- anc && L$row[j] == 1 && L$chr[j] %in% names(UNIT); for (z in if (anc) list(c(-HB, HB)) else list(c(-HB, -HB*.45), c(HB*.45, HB))) { rect(a, y + z[1], b, y + z[2], col=if (nep) UNIT[[L$chr[j]]] else GREY, border=NA); if (nrow(s)) rect(gx(X(L$key[j], s$r0)), y + z[1], gx(X(L$key[j], s$r1)), y + z[2], col=CL[s$part], border=NA) }
    rect(a, y - HB, b, y + HB, col=NA, border=INK, lwd=.6); v <- if (grepl("_s[0-9]+$", L$chr[j])) sub(".*_s", "", L$chr[j]) else sub("\\D*(\\d+).*", "\\1", L$chr[j]); cx <- max(.36, .6*min(1, .94*(b - a)/strwidth(v, cex=.6)))
    if (anc && !nep) { w <- min(strwidth(v, cex=cx)/2 + .03, (b - a)/2 - .008); h <- strheight(v, cex=cx)/2 + .027; rect((a + b)/2 - w, y - h, (a + b)/2 + w, y + h, col="white", border=NA) }; text((a + b)/2, y, v, cex=cx, col=if (nep) ink_on(UNIT[[L$chr[j]]]) else INK) }
  for (k in seq_len(nr)) text(LEFT - .12, gy(k), sub("Drosera_", "D. ", sub("_gracilis|_muscipula", "", RG[k])), adj=c(1, .5), font=3, cex=.86)
  text(.12, H - .24, title, adj=c(0, .5), font=2, cex=1.15); text(.12, H - .50, sub, adj=c(0, .5), cex=.72, col=SUB); if (nzchar(NOTE)) text(W - .15, H - .24, NOTE, adj=c(1, .5), font=2, cex=.85, col="#B3261E")
  key <- c(NICE, "no label"); x <- W - .15 - rev(cumsum(rev(strwidth(key, cex=.78) + .36))); rect(x, H - .56, x + .17, H - .44, col=c(CL, GREY), border=NA); text(x + .22, H - .50, key, adj=c(0, .5), cex=.78)
  g <- 2000*sx; rect(LEFT, .13, LEFT + g, .155, col=INK, border=NA); text(LEFT + g + .07, .143, "2,000 genes", adj=c(0, .5), cex=.62, col=SUB); invisible(dev.off()); cat("  wrote DR/fig/trees/", file, "\n", sep="") }
cat("\n"); draw("12_riparian.png", "part", "A, A\u2032 and B, followed from species to species", "Ribbons join copies of the same subgenome only. Chromosomes in gene order. A\u2032 starts at D. regia: Dionaea has none")
draw("12b_riparian_ancestral_colours.png", "anc", "Synteny of the subgenomes A, A\u2032 and B", "Boxes: subgenome. Ribbons: ancestral chromosome, in the colours of the bottom row. They join the same subgenome only, no homeologs")
