#!/usr/bin/env Rscript
# Extract the amplicon sequence variants Parente et al. 2023 examined for their three rare genera,
# from the FoodMicrobionet mindata phyloseq objects.
#
#   Rscript extract_asvs.R <mindata_dir> <out_tsv> <scope: rare_genera|family>
#
# Selection is THEIRS, not ours: with scope rare_genera, variants whose FoodMicrobionet genus label is
# one of the three genera their section 3.3 analysed, read from the SILVA v138.1 set of mindata
# objects, the release they classified against. The genus column is named fmbn_genus_v138_1
# whichever set <mindata_dir> holds, and it carries that set's label. See WIMB/WIMB_lacto/WIMB_ASV/wimb_lactobacillaceae_ASV_v1_2_1.R line 474
# in github.com/ep142/FoodMicrobionet.
#
# This script assigns no taxonomy. The genus label it reads is FoodMicrobionet's own, and it
# serves only to select the queries. Step 1 of the workflow re-assigns them against SILVA v138.2.
#
# Reverse complement: some mindata carry a `rev_compl` flag meaning the stored sequences must be
# reverse-complemented before taxonomic assignment. It was introduced part-way through the
# database's history, so it is absent from older records. Absence is treated as FALSE, which is
# what their own loop does, and the flag state is recorded per row so the assumption is auditable
# rather than silent.
#
# Accounting: the number of objects handed to the reader, the number it could parse, and the number
# it selected are all printed. A shortfall is named, never absorbed.

suppressMessages({
  library(phyloseq)
  library(Biostrings)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("usage: extract_asvs.R <mindata_dir> <out_tsv> <scope: rare_genera|family>")
mindata_dir <- args[1]
out_tsv <- args[2]
scope <- args[3]

# Two selection scopes, one definition each, chosen on the command line so neither is a literal
# buried in the body.
#
#   rare_genera: Parente et al. 2023 section 3.3, the three genera represented by one or very few
#     species that they analysed at variant level. "Holzapfelia" is SILVA v138.1's label; the
#     correct name is Holzapfeliella and both are matched so a relabelled record is not dropped.
#   family: every variant FoodMicrobionet assigns to the family. Measured across the deposit,
#     SILVA v138.1 already carries the post-2020 union under Lactobacillaceae and emits no
#     Leuconostocaceae label, so the single family name is complete. The family label only selects
#     candidates; step 1 re-decides family membership against SILVA v138.2.
TARGET_GENERA <- c("Holzapfelia", "Holzapfeliella", "Schleiferilactobacillus", "Dellaglioa")
TARGET_FAMILIES <- c("Lactobacillaceae", "Leuconostocaceae")
if (!scope %in% c("rare_genera", "family")) stop("scope must be rare_genera or family")

# Declared schema, so the table has its header whether or not it has rows.
COLS <- c("study_accn", "asv_index", "fmbn_genus_v138_1", "rev_compl_flag",
          "seq_len", "has_ambiguous", "sequence")

files <- sort(list.files(mindata_dir, pattern = "_mindata\\.RDS$", full.names = TRUE))
cat(sprintf("handed %d mindata objects from %s\n", length(files), mindata_dir))
if (length(files) == 0L) stop("no mindata objects found; refusing to write an empty result")

rows <- vector("list", length(files))
n_parsed <- 0L
failures <- character(0)

for (i in seq_along(files)) {
  f <- files[i]
  m <- tryCatch(readRDS(f), error = function(e) NULL)
  if (is.null(m) || is.null(m$physeq)) {
    failures <- c(failures, basename(f))
    next
  }
  n_parsed <- n_parsed + 1L
  ps <- m$physeq
  study <- as.character(m$Study_accn)

  # Absent flag means FALSE, matching their own loop; recorded per row either way.
  rc <- if ("rev_compl" %in% names(m)) isTRUE(m$rev_compl) else FALSE

  tt <- as(tax_table(ps), "matrix")
  need <- if (scope == "family") "Family" else "Genus"
  if (!(need %in% colnames(tt))) {
    failures <- c(failures, paste0(basename(f), " (no ", need, " rank)"))
    next
  }
  gen <- if ("Genus" %in% colnames(tt)) tt[, "Genus"] else rep(NA_character_, nrow(tt))
  if (scope == "family") {
    fam <- tt[, "Family"]
    hit <- which(!is.na(fam) & fam %in% TARGET_FAMILIES)
  } else {
    hit <- which(!is.na(gen) & gen %in% TARGET_GENERA)
  }
  if (length(hit) == 0L) next

  seqs <- taxa_names(ps)[hit]
  if (rc) seqs <- as.character(reverseComplement(DNAStringSet(seqs)))
  seqs <- toupper(seqs)

  rows[[i]] <- data.frame(
    study_accn        = study,
    asv_index         = hit,
    fmbn_genus_v138_1 = unname(gen[hit]),
    rev_compl_flag    = rc,
    seq_len           = nchar(seqs),
    has_ambiguous     = !grepl("^[ACGT]+$", seqs),
    sequence          = seqs,
    stringsAsFactors  = FALSE
  )
}

out <- do.call(rbind, rows[!vapply(rows, is.null, logical(1))])
if (is.null(out)) out <- setNames(data.frame(matrix(nrow = 0, ncol = length(COLS))), COLS)
stopifnot(identical(colnames(out), COLS))

cat(sprintf("parsed %d of %d objects\n", n_parsed, length(files)))
if (length(failures) > 0L) {
  cat(sprintf("UNPARSED (%d), named rather than absorbed:\n  %s\n",
              length(failures), paste(failures, collapse = "\n  ")))
} else {
  cat("unparsed: 0\n")
}
cat(sprintf("selected %d variants across %d studies\n",
            nrow(out), length(unique(out$study_accn))))
print(table(out$fmbn_genus_v138_1))
cat(sprintf("carrying a reverse-complement flag: %d\n", sum(out$rev_compl_flag)))
cat(sprintf("carrying an ambiguous base: %d\n", sum(out$has_ambiguous)))

# LF terminators pinned; a stray CR would survive into a FASTA header downstream.
con <- file(out_tsv, open = "wb")
write.table(out, con, sep = "\t", quote = FALSE, row.names = FALSE, eol = "\n")
close(con)
cat(sprintf("wrote %s (%d rows)\n", out_tsv, nrow(out)))
