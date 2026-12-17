#!/usr/bin/env Rscript
# Per-sample read counts for every variant of one FoodMicrobionet study, the --seqtab input of
# classify_amplicons.sh.
#
#   Rscript export_seqtab.R <study_mindata.RDS> <out.tsv> [<taxonomy.tsv>]
#
# Reads the study's mindata object from the FoodMicrobionet mindata release and writes a long table
# with the columns sample, sequence and count, one row per variant per sample in which it was
# observed. Every variant is written, inside the family and outside it, because the parent of a
# chimera can belong to any taxon in the sample. The per-study reverse-complement flag is applied
# to the sequences, as build_queries.py's input applies it, so both tables carry one orientation.
# Given a third path, it also writes the study's taxonomy table: one row per variant with the ranks
# the object's taxonomy table carries, the variant's total reads and the number of samples it
# occurs in, ordered by total reads. neighbourhood_tests.py reads it as --taxonomy.
# Requires Biostrings. readRDS restores the phyloseq object's slots as attributes, and the count
# table is read from those, so the phyloseq package is not needed.
suppressMessages(library(Biostrings))
a <- commandArgs(trailingOnly = TRUE)
if (!length(a) %in% c(2L, 3L)) stop("usage: export_seqtab.R <study_mindata.RDS> <out.tsv> [<taxonomy.tsv>]")
m <- readRDS(a[1])
if (is.null(m$physeq)) stop("the object carries no physeq element: ", a[1])
ps <- m$physeq
ot_s4 <- attr(ps, "otu_table")
if (is.null(ot_s4) || is.null(attr(ot_s4, "dim"))) stop("the physeq element carries no OTU table: ", a[1])
ot <- matrix(as.vector(unclass(ot_s4)), nrow = attr(ot_s4, "dim")[1],
             dimnames = attr(ot_s4, "dimnames"))
tr <- attr(ot_s4, "taxa_are_rows")
if (!is.logical(tr) || length(tr) != 1L || is.na(tr))
  stop("the OTU table carries no taxa_are_rows flag, so its orientation is unknown: ", a[1])
if (!tr) ot <- t(ot)
seqs <- rownames(ot)
if (!all(grepl("^[ACGTNacgtn]+$", seqs))) stop("taxa names are not sequences; cannot export")
rc <- if ("rev_compl" %in% names(m)) isTRUE(m$rev_compl) else FALSE
if (rc) seqs <- as.character(reverseComplement(DNAStringSet(seqs)))
if (any(ot != round(ot)) || any(ot < 0)) stop("counts are not non-negative integers")
idx <- which(ot > 0, arr.ind = TRUE)
out <- data.frame(sample = colnames(ot)[idx[, 2]], sequence = seqs[idx[, 1]],
                  count = as.integer(ot[idx]), stringsAsFactors = FALSE)
out <- out[order(out$sample, -out$count, out$sequence), ]
if (anyDuplicated(out[, c("sample", "sequence")])) stop("a sequence occurs twice in one sample")
# The taxonomy table is built and checked before either file is written, so a failure leaves neither.
if (length(a) == 3L) {
  tt_s4 <- attr(ps, "tax_table")
  if (is.null(tt_s4) || is.null(attr(tt_s4, "dim"))) stop("the physeq element carries no taxonomy table: ", a[1])
  tt <- matrix(as.vector(unclass(tt_s4)), nrow = attr(tt_s4, "dim")[1], dimnames = attr(tt_s4, "dimnames"))
  if (!setequal(rownames(tt), rownames(ot)) || nrow(tt) != nrow(ot))
    stop("the taxonomy table and the OTU table name different variants: ", a[1])
  tt <- tt[rownames(ot), , drop = FALSE]
  # Totals are integers, so write.table prints every one in full rather than as 1e+05.
  tax <- data.frame(sequence = seqs, tt, total_reads = as.integer(rowSums(ot)),
                    n_samples = as.integer(rowSums(ot > 0)), stringsAsFactors = FALSE, check.names = FALSE)
  # order() is stable, so variants of equal total reads keep the object's order.
  tax <- tax[order(-tax$total_reads), ]
}
write.table(out, a[2], sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("study %s: %d samples, %d variants, %d nonzero cells, %.0f reads, reverse complement %s\n",
            as.character(m$Study_accn), ncol(ot), nrow(ot), nrow(out), sum(out$count), rc))
if (length(a) == 3L) {
  write.table(tax, a[3], sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("taxonomy table: %d variants, ranks %s\n", nrow(tax), paste(colnames(tt), collapse = ", ")))
}
