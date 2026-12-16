#!/usr/bin/env Rscript
# GENESPACE v1.3.1 for the holocentricity gene scan: rule scan_genespace_run (gene_scan.smk).
# Args: <wd> <path2mcscanx> <nCores> <refGenome> <genomeID1,...> <ploidy1,...>
# The same run as run_genespace.R (the Droseraceae run's script, which stays as it is), with a guard around
# GENESPACE's last two steps. On 2026-12-15 step 7 crashed twice at the same point, after steps 1-6 had finished:
# a segfault in dbscan::frNN, in a forked worker of phase_blks, while drawing the riparian plots with the third
# one-copy genome as reference; R then stopped. Here each riparian plot (step 7) and each pan-gene set (step 8)
# is made in a forked child process. If the child crashes, fails, or one of its parallel workers fails, that plot
# or pan-gene set is skipped and listed (in the log, on its last line and in <wd>/skipped_steps.txt), the files
# GENESPACE would have written for it are removed rather than left empty or partial, and the run carries on.
# What is not skipped is computed exactly as without the guard. Steps 1-6 run as in a normal run
# (overwrite = TRUE); GENESPACE's own OrthoFinder run is reused, as GENESPACE does by itself when it finds one.
suppressMessages(library(GENESPACE))

args    <- commandArgs(trailingOnly = TRUE)
wd      <- normalizePath(args[1], mustWork = TRUE)
mcscanx <- normalizePath(args[2], mustWork = TRUE)
ncores  <- as.integer(args[3])
refGen  <- args[4]
genomeIDs <- strsplit(args[5], ",")[[1]]
# positional against genomeIDs -- a silent misalignment here truncates real
# homoeologous blocks with no error, so assert and log the pairing
ploidy <- as.integer(strsplit(args[6], ",")[[1]])
stopifnot(length(ploidy) == length(genomeIDs), isFALSE(anyNA(ploidy)), all(ploidy >= 1))

cat("wd:      ", wd, "\nmcscanx: ", mcscanx, "\nnCores:  ", ncores,
    "\nref:     ", refGen, "\n")
cat("genomes (ploidy):\n"); print(stats::setNames(ploidy, genomeIDs))

# fails loudly on a malformed bed/peptide pair rather than deep inside the run
for (g in genomeIDs) check_annotFiles(filepath = wd, genomeIDs = c(g))

gpar <- init_genespace(wd = wd, path2mcscanx = mcscanx,
                       genomeIDs = genomeIDs, ploidy = ploidy, nCores = ncores)
cat("useHOGs resolved to: ", gpar$params$useHOGs, "\n")

# ---- guard for steps 7 and 8 (riparian plots, pan-gene sets) ----
skipped <- character(0)       # what was skipped, in words
placeholders <- character(0)  # files of skipped items: removed once run_genespace returns
# f() runs in a forked child process: if it crashes (a segfault in compiled code) or fails, only the child goes,
# the item is listed as skipped and `fallback` stands in for its result
in_child <- function(label, f, fallback) {
  got <- parallel::mccollect(parallel::mcparallel(f(), silent = FALSE), wait = TRUE)
  res <- if (length(got)) got[[1]] else NULL
  if (is.null(res) || inherits(res, "try-error")) {
    why <- if (is.null(res)) "its process crashed" else gsub("\\s+", " ", trimws(as.character(res)))
    cat(sprintf("\t\t**SKIPPED** %s: %s\n", label, why))
    skipped <<- c(skipped, label)
    return(fallback)
  }
  res
}
# a parallel worker of GENESPACE that crashes only makes mclapply warn and leaves its values out, which would
# give a silently partial result: inside the guard that warning is an error, so the item is skipped instead
strict <- function(expr) withCallingHandlers(expr, warning = function(w)
  if (grepl("did not deliver|in user code", conditionMessage(w)))
    stop("a parallel worker failed (", conditionMessage(w), ")", call. = FALSE))
gs_ns <- asNamespace("GENESPACE")
orig_riparian <- get("plot_riparian", envir = gs_ns)
orig_pangenes <- get("syntenic_pangenes", envir = gs_ns)
safe_riparian <- function(...) {
  a <- list(...)
  bp <- isFALSE(a$useOrder)
  ref <- if (is.null(a$refGenome)) "default" else a$refGenome
  n0 <- length(skipped)
  res <- in_child(sprintf("riparian plot (%s), reference %s", if (bp) "bp" else "gene order", ref),
                  function() strict(do.call(orig_riparian, a)),
                  list(blks = data.table::data.table(blkID = character(0)), plotData = NULL))
  if (length(skipped) > n0 && length(a$pdfFile) > 0) {
    # step 7 still writes these from the empty stand-in (and the PDF may be partial)
    d <- dirname(a$pdfFile)
    placeholders <<- c(placeholders, a$pdfFile, file.path(d, if (bp) sprintf("%s_bp_rSourceData.rda", ref) else
      c(sprintf("%s_geneOrder_rSourceData.rda", ref), sprintf("%s_phasedBlks.csv", ref))))
  }
  res
}
safe_pangenes <- function(...) {
  a <- list(...)
  n0 <- length(skipped)
  res <- in_child(paste("pan-gene set, reference", a$refGenome),
                  function() strict(do.call(orig_pangenes, a)),
                  data.table::data.table(pgID = integer(0), flag = character(0)))
  if (length(skipped) > n0)  # a crash while writing it would leave a partial file
    placeholders <<- c(placeholders, file.path(a$gsParam$paths$pangenes, sprintf("%s_pangenes.txt.gz", a$refGenome)))
  res
}
# run_genespace calls these two by name from inside the GENESPACE namespace, so the guarded versions go there
assignInNamespace("plot_riparian", safe_riparian, ns = "GENESPACE")
assignInNamespace("syntenic_pangenes", safe_pangenes, ns = "GENESPACE")

out <- run_genespace(gpar, overwrite = TRUE)

gone <- placeholders[file.exists(placeholders)]
if (length(gone)) {
  unlink(gone)
  cat("removed the files of skipped steps:", basename(gone), sep = "\n\t")
  cat("\n")
}

# --- white-background riparian (supervisor-facing) and the default dark version, as run_genespace.R draws them,
# --- each in a child process like the guarded steps
ggthemes  <- ggplot2::theme(panel.background = ggplot2::element_rect(fill = "white"))
customPal <- colorRampPalette(c("#D61F27", "#F9AC60", "#FCF7BF", "#ADD8E7", "#307BB5"))
riparian_pdf <- function(pdf_path, ...) {
  a <- list(...)
  n0 <- length(skipped)
  in_child(sprintf("%s, reference %s", basename(pdf_path), refGen), function() {
    grDevices::pdf(file = pdf_path, width = 8, height = 5)
    on.exit(grDevices::dev.off())
    strict(do.call(orig_riparian, a))
  }, NULL)
  if (length(skipped) > n0) unlink(pdf_path)
  invisible(NULL)
}
riparian_pdf(file.path(wd, "riparian_plot_white.pdf"),
             gsParam = out, palette = customPal, addThemes = ggthemes,
             chrFill = "lightgrey", backgroundColor = NULL,
             refGenome = refGen, genomeIDs = genomeIDs)
riparian_pdf(file.path(wd, "riparian_plot_default.pdf"),
             gsParam = out, refGenome = refGen, genomeIDs = genomeIDs)

writeLines(if (length(skipped)) skipped else "none", file.path(wd, "skipped_steps.txt"))
cat(sprintf("=== genespace complete === (skipped %d: %s)\n", length(skipped),
            if (length(skipped)) paste(skipped, collapse = "; ") else "none"))
