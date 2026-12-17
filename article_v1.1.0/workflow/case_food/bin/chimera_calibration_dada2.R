#!/usr/bin/env Rscript
# Score the dada2 de novo bimera tests on the planted-control design of chimera_calibration.py.
#
#   Rscript chimera_calibration_dada2.R <counts.tsv> <control_design.tsv> <out.tsv>
#
# Each control sample is a one-sample table of its real variants plus its planted controls, tested
# by isBimeraDenovoTable, the test removeBimeraDenovo(method = "consensus") applies, at its defaults
# and with allowOneOff = TRUE. A one-sample consensus is that sample's own verdict. Requires dada2
# 1.38.0.
suppressMessages(library(dada2))
a <- commandArgs(TRUE)
if (length(a) != 3L) stop("usage: chimera_calibration_dada2.R <counts.tsv> <control_design.tsv> <out.tsv>")
if (as.character(packageVersion("dada2")) != "1.38.0") stop("dada2 1.38.0 required")
lc <- read.delim(a[1], stringsAsFactors = FALSE); de <- read.delim(a[2], stringsAsFactors = FALSE)
out <- list()
for (smp in sort(unique(de$sample))) {
  r <- lc[lc$sample == smp, ]; d <- de[de$sample == smp, ]
  v <- c(setNames(as.integer(r$count), r$sequence), setNames(as.integer(d$size), d$sequence))
  stopifnot(!anyDuplicated(names(v)))
  m <- matrix(v, nrow = 1, dimnames = list(smp, names(v)))
  f0 <- isBimeraDenovoTable(m); f1 <- isBimeraDenovoTable(m, allowOneOff = TRUE)
  mk <- function(det, f) data.frame(detector = det, sample = smp, planted_id = d$planted_id,
                                    kind = d$kind, size = d$size, n_substitutions = d$n_substitutions,
                                    verdict = ifelse(f[d$sequence], "Y", "N"))
  out[[smp]] <- rbind(mk("dada2_consensus", f0), mk("dada2_consensus_oneoff", f1))
}
o <- do.call(rbind, out)
write.table(o, a[3], sep = "\t", quote = FALSE, row.names = FALSE)
for (det in unique(o$detector)) {
  x <- o[o$detector == det, ]; p <- x[x$kind == "positive", ]; n <- x[x$kind == "negative", ]
  cat(sprintf("%-24s called chimeric by substitutions %s   negatives called by size %s\n", det,
      paste(sapply(0:2, function(k) sprintf("%d:%d/%d", k, sum(p$n_substitutions == k & p$verdict == "Y"), sum(p$n_substitutions == k))), collapse = "  "),
      paste(sapply(c(2, 6, 20), function(k) sprintf("%d:%d/%d", k, sum(n$size == k & n$verdict == "Y"), sum(n$size == k))), collapse = "  ")))
}
