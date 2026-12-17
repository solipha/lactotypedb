#!/usr/bin/env Rscript
# B3a. DADA2 species assignment per Callahan 2016, through the publisher's own dada2::assignSpecies.
#
# The publisher's own function is called rather than reimplemented. A reimplementation with
# Biostrings::vcountPDict is a lookalike, and diverges from the documented defaults: it tries the
# reverse complement, where assignSpecies defaults to tryRC=FALSE.
#
# The one non-default argument, and why it is required rather than a preference:
#   allowMultiple=TRUE. The default FALSE sets keep<-1 and returns NA whenever more than one species
#   matches. The two axes here are exactly "matched exactly 1" (resolution) and "matched 0" (false
#   novelty), so the default collapses them into one value and destroys the measurement. Measured
#   on 25 real V4 queries: allowMultiple=FALSE gives 9 NAs = 0 zero-matches + 9 multi-matches. It is a
#   documented parameter used to read out a documented quantity, and it is disclosed in the config
#   column of the comparison table.
#
# tryRC stays at its FALSE default, measured identical to tryRC=TRUE on the primer-extracted
# regions, so no deviation is warranted.
#
# Ambiguous queries are excluded rather than stripped. assignSpecies hard-errors on non-ACGT queries
# ("Non-ACGT characters present in the query sequences.") - that is its contract, and a real dada2
# workflow never trips it because ASVs from denoised reads are ACGT-only by construction. Stripping
# IUPAC positions shortens the sequence, and assignSpecies is an exact
# substring match, so stripping silently changes what is matched. Every method is scored on the same
# ACGT-only subset per level and n is carried per row.
suppressMessages(library(dada2))

REPO <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", ".."))
CL   <- file.path(REPO, "outputs", "classifier")
REF  <- file.path(CL, "db", "dada2_species_reference.fasta")     # derived; deposit never patched
OUT  <- file.path(CL, "b3", "dada2"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
LEVELS <- c("full_length", "V1-V2", "V1-V3", "V3", "V3-V4", "V3-V5", "V4", "V4-V5", "V5-V6", "V6")
stopifnot(file.exists(REF))

canon <- read.delim(file.path(CL, "canonical_species.tsv"), stringsAsFactors = FALSE)
acc2sp <- setNames(canon$species_binomial, canon$accession)
# LOOK UP the canonical label; do not reimplement the rules. build_canonical_species.py owns the
# subsp. collapse and the curated rename, and emits this map. A second copy of those rules here -
# in a second language - is exactly the drift one definition prevents.
lmap <- read.delim(file.path(CL, "canonical_label_map.tsv"), stringsAsFactors = FALSE)
lab2sp <- setNames(lmap$species_binomial, lmap$raw_label)
norm_sp <- function(x) {
  y <- unname(lab2sp[trimws(x)])
  if (any(is.na(y))) stop(sprintf("label(s) absent from canonical_label_map.tsv: %s",
                                  paste(utils::head(unique(trimws(x)[is.na(y)]), 3), collapse = ", ")))
  y
}

read_fa <- function(fp) {
  ln <- readLines(fp); ids <- character(); seqs <- character(); cur <- NULL; buf <- ""
  for (x in ln) {
    if (startsWith(x, ">")) {
      if (!is.null(cur)) { ids <- c(ids, cur); seqs <- c(seqs, buf) }
      cur <- sub("^>", "", x); buf <- ""
    } else buf <- paste0(buf, trimws(x))
  }
  if (!is.null(cur)) { ids <- c(ids, cur); seqs <- c(seqs, buf) }
  list(hdr = ids, seq = toupper(seqs))
}

query_fp <- function(axis, lvl) {
  if (axis == "resolution")
    if (lvl == "full_length") file.path(CL, "db", "unassigner_species.fasta")
    else file.path(CL, "regions", paste0(lvl, ".fasta"))
  else
    if (lvl == "full_length") file.path(CL, "validation", "family_conspecifics.fasta")
    else file.path(CL, "validation", "conspecific_regions", paste0(lvl, ".fasta"))
}

all_rows <- list()
for (axis in c("resolution", "falsenovelty")) {
  for (lvl in LEVELS) {
    fp <- query_fp(axis, lvl)
    if (!file.exists(fp)) { cat(sprintf("MISSING %s %s -> %s\n", axis, lvl, fp)); next }
    fa <- read_fa(fp)
    id <- sub("[ \t].*$", "", fa$hdr)
    lab <- ifelse(grepl("[ \t]", fa$hdr), sub("^[^ \t]+[ \t]+", "", fa$hdr), "")
    expected <- if (axis == "resolution") unname(acc2sp[id]) else norm_sp(lab)

    acgt <- !grepl("[^ACGT]", fa$seq)
    keep <- acgt & !is.na(expected) & nzchar(expected)
    n_amb <- sum(!acgt)
    r <- assignSpecies(fa$seq[keep], REF, allowMultiple = TRUE, tryRC = FALSE)
    sp <- r[, "Species"]; gn <- r[, "Genus"]
    matched <- ifelse(is.na(sp), "", paste(gn, sp))
    nsp <- ifelse(is.na(sp), 0L, lengths(strsplit(sp, "/")))

    rows <- data.frame(
      method = "DADA2", config = "assignSpecies allowMultiple=TRUE tryRC=FALSE",
      level = lvl, axis = axis, query_id = id[keep], expected = expected[keep],
      n_matched = nsp, matched = matched, stringsAsFactors = FALSE)
    all_rows[[paste(axis, lvl)]] <- rows
    cat(sprintf("DADA2| %-12s %-11s n=%5d (ambiguous excluded %3d)  matched0=%5d matched1=%5d matched2+=%5d\n",
                axis, lvl, nrow(rows), n_amb, sum(nsp == 0), sum(nsp == 1), sum(nsp >= 2)))
  }
}
res <- do.call(rbind, all_rows)
write.table(res, file.path(OUT, "dada2_raw.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("DADA2| wrote %s rows=%d\n", file.path(OUT, "dada2_raw.tsv"), nrow(res)))
cat("DADA2_EXIT=0\n")
