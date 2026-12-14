#!/usr/bin/env Rscript
# plot_contigs.R -- one Juicebox curation round: GENESPACE's contig/gap/telomere plot of the
# chromosome-scale scaffolds, and a table that puts every telomere cluster in the Juicebox unit
# (ctgNNNNNNNN.1, the names Juicebox shows) that holds it.
#
# Usage: Rscript plot_contigs.R FINAL.fa input.assembly FINAL.agp naming.csv OUT_PREFIX TITLE [MIN_CHR_BP] [KMER]
#   FINAL.fa, FINAL.agp  what `juicer post` wrote from input.assembly
#   naming.csv           old,new scaffold names of the frozen assembly: labels only ("" = none)
#   OUT_PREFIX           writes OUT_PREFIX.pdf and OUT_PREFIX_telomeres.tsv
#   MIN_CHR_BP           scaffolds shorter than this are left out (default 5e7)
#   KMER                 telomere repeat unit (default CCCTAAA; its reverse complement is searched too)
#
# Contigs, gaps and telomere clusters come from GENESPACE::find_contigsGapsTelos with its defaults
# (gap = run of >= 100 N; telomere = >= 200 bp of exact repeat units at >= 75% density, terminal when
# it ends within 10 kb of a scaffold end) and are drawn by GENESPACE::plot_contigs. Added to its plot:
# x ticks every 25 Mb and, next to each telomere that is not terminal-and-right-way-round, its distance
# from the nearest end in Mb, prefixed "inv" when it is on the inverted strand.
#
# Strand: the G-rich strand (TTTAGGG) runs 5'->3' towards the chromosome end. Read on the FASTA
# strand, a left-end telomere is therefore C-rich (CCCTAAA...) and a right-end telomere G-rich
# (...TTTAGGG). A cluster near an end on the other strand sits on an inverted piece: flipping the
# units from that end through the unit that holds it, as one block, brings it to the end.

a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 6)
  stop("usage: plot_contigs.R FINAL.fa input.assembly FINAL.agp naming.csv OUT_PREFIX TITLE [MIN_CHR_BP] [KMER]")
fa <- a[1]; asm <- a[2]; agp <- a[3]; nmf <- a[4]; out <- a[5]; title <- a[6]
minChr <- if (length(a) >= 7 && nzchar(a[7])) as.numeric(a[7]) else 5e7
kmer <- toupper(if (length(a) >= 8 && nzchar(a[8])) a[8] else "CCCTAAA")
GAP <- 100      # juicer post puts 100 N between units (YaHS DEFAULT_AGP_GAP_SIZE)
END_BP <- 1e4   # find_contigsGapsTelos maxDist2end: within this of an end = terminal
OUTER <- 0.15   # a candidate further than this share of its scaffold from the end is flagged "far inside"

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
t0 <- Sys.time()
took <- function() sprintf("%.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))

## 1. the chromosome-scale scaffolds of this round's FASTA
ss <- Biostrings::readDNAStringSet(fa)
names(ss) <- sub("[[:space:]].*$", "", names(ss))
nall <- length(ss)
ss <- ss[BiocGenerics::width(ss) >= minChr]
if (!length(ss)) stop(sprintf("no scaffold in %s is >= %.0f bp", fa, minChr))
len <- setNames(as.numeric(BiocGenerics::width(ss)), names(ss))
cat(sprintf("%s: %d of %d scaffolds are >= %g Mb (%.2f Gb), read in %s\n",
            basename(fa), length(ss), nall, minChr / 1e6, sum(len) / 1e9, took()))

lab <- setNames(names(ss), names(ss))
if (nzchar(nmf) && file.exists(nmf)) {
  nm <- fread(nmf, header = TRUE, colClasses = "character")
  hit <- match(names(ss), nm[[1]])
  lab[!is.na(hit)] <- paste0(names(ss)[!is.na(hit)], "  ", nm[[2]][hit[!is.na(hit)]])
}

## 2. the Juicebox units along each scaffold, laid out from input.assembly as juicer post does:
##    scaffold_N = the Nth non-empty scaffold line, units in line order, 100 N between units,
##    "-" = reverse complement, zero-length units skipped
L <- readLines(asm)
hf <- strsplit(sub("^>", "", L[startsWith(L, ">")]), "[[:space:]]+")
U <- data.table(name = vapply(hf, `[`, "", 1),
                idx = as.integer(vapply(hf, `[`, "", 2)),
                ulen = as.numeric(vapply(hf, `[`, "", 3)))
SL <- trimws(L[!startsWith(L, ">")])
SL <- SL[nzchar(SL)]
units <- list()
sid <- 0L
for (s in SL) {
  id <- as.integer(strsplit(s, "[[:space:]]+")[[1]])
  k <- match(abs(id), U$idx)
  if (anyNA(k)) stop(sprintf("%s: a scaffold line names a unit without a header line", basename(asm)))
  keep <- U$ulen[k] > 0
  id <- id[keep]; k <- k[keep]
  if (!length(id)) next
  sid <- sid + 1L
  sn <- paste0("scaffold_", sid)
  if (!sn %in% names(ss)) next
  st <- cumsum(c(0, head(U$ulen[k] + GAP, -1))) + 1
  units[[sn]] <- data.table(scaffold = sn, rank = seq_along(id), unit = U$name[k],
                            sign = ifelse(id > 0, "+", "-"), ustart = st, uend = st + U$ulen[k] - 1)
}
UN <- rbindlist(units)
if (!nrow(UN)) UN <- data.table(scaffold = character(), rank = integer(), unit = character(),
                                sign = character(), ustart = numeric(), uend = numeric())

# check that layout against the AGP juicer post wrote: same units, same spans, same orientation
G <- fread(text = grep("^#", readLines(agp), value = TRUE, invert = TRUE),
           header = FALSE, sep = "\t", fill = TRUE, colClasses = "character")
W <- G[V5 == "W" & V1 %in% names(ss),
       .(scaffold = V1, astart = as.numeric(V2), aend = as.numeric(V3), aori = V9)]
W[, rank := seq_len(.N), by = scaffold]
chk <- merge(UN, W, by = c("scaffold", "rank"), all = TRUE)
bad <- chk[is.na(ustart) | is.na(astart) | ustart != astart | uend != aend | sign != aori]
ulast <- UN[, .(end = max(uend)), by = scaffold]
badlen <- setdiff(names(ss), ulast[end == len[scaffold], scaffold])
if (!nrow(bad) && !length(badlen)) {
  cat(sprintf("unit layout from %s matches %s on all %d scaffolds (%d units)\n",
              basename(asm), basename(agp), length(ss), nrow(UN)))
} else {
  cat(sprintf("WARNING: unit layout from %s disagrees with %s (%d unit rows, scaffolds %s): unit names in the table may be wrong\n",
              basename(asm), basename(agp), nrow(bad), paste(head(badlen, 5), collapse = " ")))
  print(head(bad, 5))
}

## 3. contigs, gaps and telomere clusters: GENESPACE, defaults unchanged
cgt <- GENESPACE::find_contigsGapsTelos(dnass = ss, teloKmers = Biostrings::DNAStringSet(kmer), minChrSize = 0)
cat(sprintf("find_contigsGapsTelos done (%s)\n", took()))

## 4. each telomere cluster: strand, nearest end, the unit that holds it, and what a flip would do
rc <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(kmer)))
nG <- function(x) sum(strsplit(x, "")[[1]] == "G")
gk <- if (nG(kmer) >= nG(rc)) kmer else rc   # G-rich unit: belongs at right ends
ck <- if (identical(gk, kmer)) rc else kmer   # C-rich unit: belongs at left ends
tg <- cgt$telomeres
TT <- data.table(scaffold = character(), tstart = numeric(), tend = numeric(), genespace_call = character())
if (!is.null(tg) && length(tg))
  TT <- data.table(scaffold = as.character(GenomeInfoDb::seqnames(tg)),
                   tstart = as.numeric(BiocGenerics::start(tg)), tend = as.numeric(BiocGenerics::end(tg)),
                   genespace_call = as.character(tg$position))
TT[, `:=`(slen = len[scaffold], nC = 0L, nG = 0L,
          unit = NA_character_, sign = NA_character_, urank = NA_integer_, ustart = NA_real_, uend = NA_real_,
          suggestion = "")]
for (i in seq_len(nrow(TT))) {
  x <- XVector::subseq(ss[[TT$scaffold[i]]], start = TT$tstart[i], end = TT$tend[i])
  set(TT, i, "nC", Biostrings::countPattern(ck, x))
  set(TT, i, "nG", Biostrings::countPattern(gk, x))
}
TT[, strand := ifelse(nC >= nG, "C-rich", "G-rich")]
TT[, side := ifelse(tstart - 1 <= slen - tend, "left", "right")]
TT[, dist := ifelse(side == "left", tstart - 1, slen - tend)]
TT[, terminal := dist <= END_BP]
TT[, orientation := ifelse((side == "left") == (strand == "C-rich"), "ok", "inverted")]
for (i in seq_len(nrow(TT))) {
  u <- UN[scaffold == TT$scaffold[i]]
  mid <- (TT$tstart[i] + TT$tend[i]) / 2
  j <- which(u$ustart <= mid & u$uend >= mid)
  if (length(j) != 1) next
  set(TT, i, c("unit", "sign", "ustart", "uend"), list(u$unit[j], u$sign[j], u$ustart[j], u$uend[j]))
  set(TT, i, "urank", as.integer(if (TT$side[i] == "left") j else nrow(u) - j + 1))
}
# gap-delimited pieces (GENESPACE's "contigs"): a unit can hold several, joined by RagTag gaps
PC <- if (is.null(cgt$contigs)) data.table(scaffold = character(), pstart = numeric(), pend = numeric()) else
  data.table(scaffold = as.character(GenomeInfoDb::seqnames(cgt$contigs)),
             pstart = as.numeric(BiocGenerics::start(cgt$contigs)), pend = as.numeric(BiocGenerics::end(cgt$contigs)))
# one candidate per end that lacks a terminal, right-way-round telomere: the cluster nearest that end
TT[terminal & orientation == "ok", suggestion := "ok: terminal, right strand"]
done <- TT[suggestion != "", unique(paste(scaffold, side))]
TT[suggestion == "" & paste(scaffold, side) %in% done, suggestion := "this end already has a terminal telomere"]
cand <- if (nrow(TT[suggestion == ""])) TT[suggestion == "", .I[which.min(dist)], by = .(scaffold, side)]$V1 else integer()
TT[setdiff(which(suggestion == ""), cand), suggestion := "deeper than another cluster on this side: interstitial repeat or misjoin"]
unames <- function(v) if (length(v) <= 3) paste(v, collapse = ", ") else paste(v[1], "...", v[length(v)])
for (i in cand) {
  r <- TT[i]
  far <- if (r$dist > OUTER * r$slen) sprintf("far inside (%.0f%% of the scaffold), so possibly a misjoin: ", 100 * r$dist / r$slen) else ""
  msg <- if (is.na(r$urank)) {
    "no unit holds it (see the unit layout check)"
  } else if (r$terminal) {
    "at the end, but on the inverted strand: no flip changes that; look at this end in Juicebox"
  } else {
    u <- UN[scaffold == r$scaffold]
    if (r$side == "right") u <- u[rev(seq_len(nrow(u)))]
    blk <- u[seq_len(r$urank)]
    if (r$orientation == "inverted") {
      # flipping a block [end .. edge] as one: the telomere moves to |edge - its far side| from the end
      ue <- if (r$side == "left") max(blk$uend) else min(blk$ustart)
      au <- if (r$side == "left") ue - r$tend else r$tstart - ue
      pc <- PC[scaffold == r$scaffold & pstart <= (r$tstart + r$tend) / 2 & pend >= (r$tstart + r$tend) / 2]
      pe <- if (!nrow(pc)) NA_real_ else if (r$side == "left") pc$pend[1] else pc$pstart[1]
      ap <- if (is.na(pe)) Inf else if (r$side == "left") pe - r$tend else r$tstart - pe
      bmb <- function(e) if (r$side == "left") e / 1e6 else (r$slen - e + 1) / 1e6
      if (au <= END_BP) {
        sprintf("flip the outer %d unit%s as one block (%s; %.2f Mb): the telomere would end %.1f kb from the end",
                r$urank, if (r$urank > 1) "s" else "", unames(blk$unit), bmb(ue), au / 1e3)
      } else if (ap <= END_BP) {
        sprintf("flip the outer %.2f Mb as one block, to the gap at %.2f Mb: the telomere would end %.1f kb from the end; that gap is inside unit %s, so split it there first",
                bmb(pe), (if (r$side == "left") pe else pe - 1) / 1e6, ap / 1e3, r$unit)
      } else {
        sprintf("inverted, but its unit %s and its gap-delimited piece both run %.1f kb past it: a flip alone will not bring it to the end",
                r$unit, min(au, ap) / 1e3)
      }
    } else if (r$urank == 1) {
      sprintf("right strand, %.1f kb inside its own unit %s: that unit carries sequence beyond the telomere", r$dist / 1e3, r$unit)
    } else {
      nb <- r$urank - 1
      sprintf("right strand but %.1f kb inside: the outer %d unit%s (%s) lie%s beyond it -- a flip will not fix this",
              r$dist / 1e3, nb, if (nb > 1) "s" else "", unames(blk$unit[seq_len(nb)]), if (nb > 1) "" else "s")
    }
  }
  set(TT, i, "suggestion", paste0(far, msg))
}

## 5. the plot: GENESPACE::plot_contigs on the labelled scaffolds
rn <- function(gr) if (is.null(gr)) gr else GenomeInfoDb::renameSeqlevels(gr, lab[GenomeInfoDb::seqlevels(gr)])
pal <- grDevices::colorRampPalette(c("grey92", "#6baed6", "#08519c", "#3f007d"))
grDevices::pdf(NULL)   # plot_contigs prints its plot as it returns it: send that copy nowhere
p <- GENESPACE::plot_contigs(cgt = lapply(cgt, rn), palette = pal)
invisible(grDevices::dev.off())
xmax <- max(len) / 1e6
sub0 <- tryCatch(p$labels$title, error = function(e) NULL)
p <- suppressMessages(
  p + scale_x_continuous(
        name = "Physical position (Mb); * = telomere cluster; number = Mb from the nearest end, inv = inverted strand",
        breaks = seq(0, ceiling(xmax / 25) * 25, 25), expand = expansion(mult = c(0.005, 0.03))) +
      labs(title = title, subtitle = sub0))
LB <- TT[!(terminal & orientation == "ok")]
if (nrow(LB)) {
  y2 <- setNames(seq_along(ss) - 0.6, names(ss))   # plot_contigs: scaffold i spans y = i - 0.6 .. i
  LB[, `:=`(x = (tstart + tend) / 2e6, y = y2[scaffold] - 0.1,
            txt = sprintf("%s%.2f", ifelse(orientation == "inverted", "inv ", ""), dist / 1e6),
            col = ifelse(orientation == "inverted", "yellow", "white"))]
  p <- p + geom_text(data = LB, aes(x = x, y = y, label = txt, colour = col), size = 2.2, vjust = 0) +
    scale_colour_identity()
}
pdf_file <- paste0(out, ".pdf")
grDevices::pdf(pdf_file, width = 14, height = max(6, 1.8 + 0.45 * length(ss)))
print(p)
invisible(grDevices::dev.off())

## 6. the table, and one line per scaffold end
tsv <- paste0(out, "_telomeres.tsv")
TO <- TT[, .(scaffold, label = lab[scaffold], scaffold_Mb = round(slen / 1e6, 3),
             tel_start = tstart, tel_end = tend, tel_kb = round((tend - tstart + 1) / 1e3, 2),
             nearest_end = side, dist_to_end_kb = round(dist / 1e3, 1), nC, nG, strand, orientation,
             genespace_call, unit, unit_sign = sign, unit_rank_from_end = urank,
             unit_start = ustart, unit_end = uend, suggestion)]
setnames(TO, c("nC", "nG"), paste0("n_", c(ck, gk)))
fwrite(TO, tsv, sep = "\t", scipen = 50)

cat(sprintf("\ntelomere ends (%d scaffolds; repeat %s/%s; terminal = within %g kb of the end; unit #1 = the outermost):\n",
            length(ss), ck, gk, END_BP / 1e3))
for (s in names(ss)) {
  for (sd in c("left", "right")) {
    x <- TT[scaffold == s & side == sd]
    st <- if (nrow(x[terminal & orientation == "ok"])) {
      "ok"
    } else if (!nrow(x)) {
      "no telomere cluster on this half"
    } else {
      x <- x[order(dist)][1]
      sprintf("%s (%s) %.2f Mb in, unit %s (%s, #%s): %s",
              x$strand, x$orientation, x$dist / 1e6, x$unit, x$sign, x$urank, x$suggestion)
    }
    cat(sprintf("  %-26s %-5s %s\n", lab[[s]], sd, st))
  }
}
nint <- nrow(TT[startsWith(suggestion, "deeper") | startsWith(suggestion, "this end")])
if (nint) cat(sprintf("  + %d more cluster%s further in (in the table)\n", nint, if (nint > 1) "s" else ""))
cat(sprintf("\nwrote %s\n      %s\n(%s in all)\n", pdf_file, tsv, took()))
