#!/usr/bin/env Rscript
# dada2's de novo bimera tests on one study's count table, one row per variant.
#
#   Rscript chimera_tests_dada2.R <counts.tsv> <out.tsv> [threads]
#
# <counts.tsv> is the long table of export_seqtab.R (sample, sequence, count). Runs
# isBimeraDenovoTable, the test removeBimeraDenovo(method = "consensus") applies, at its defaults
# and with allowOneOff = TRUE, and isBimeraDenovo on the summed table (method "pooled") with and
# without allowOneOff. Read by candidates_by_chimera_test.py. Requires dada2 1.38.0.
suppressMessages(library(dada2))
a <- commandArgs(TRUE)
if (length(a) < 2L) stop("usage: chimera_tests_dada2.R <counts.tsv> <out.tsv> [threads]")
if (as.character(packageVersion("dada2")) != "1.38.0") stop("dada2 1.38.0 required")
thr <- if (length(a) >= 3L) as.integer(a[3]) else 8L
lc <- read.delim(a[1], stringsAsFactors = FALSE, colClasses = c("character", "character", "integer"))
smp <- sort(unique(lc$sample)); sq <- sort(unique(lc$sequence))
st <- matrix(0L, nrow = length(smp), ncol = length(sq), dimnames = list(smp, sq))
st[cbind(match(lc$sample, smp), match(lc$sequence, sq))] <- lc$count
tot <- setNames(as.integer(colSums(st)), sq)
out <- data.frame(sequence = sq, total_reads = tot, n_samples = colSums(st > 0),
                  consensus = isBimeraDenovoTable(st, multithread = thr),
                  consensus_oneoff = isBimeraDenovoTable(st, allowOneOff = TRUE, multithread = thr),
                  pooled = isBimeraDenovo(tot, multithread = thr)[sq],
                  pooled_oneoff = isBimeraDenovo(tot, allowOneOff = TRUE, multithread = thr)[sq],
                  stringsAsFactors = FALSE)
stopifnot(!anyNA(out$consensus), !anyNA(out$pooled), nrow(out) == length(sq))
write.table(out, a[2], sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("variants %d; flagged consensus %d, consensus+oneoff %d, pooled %d, pooled+oneoff %d\n",
            nrow(out), sum(out$consensus), sum(out$consensus_oneoff), sum(out$pooled),
            sum(out$pooled_oneoff)))
