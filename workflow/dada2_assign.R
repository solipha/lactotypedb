#!/usr/bin/env Rscript
# Standard "run-of-the-mill" DADA2 species assignment, the Parente 2023 method: assignTaxonomy()
# (RDP naive-Bayes, Wang 2007) then addSpecies() (100% exact match) on SILVA v138.2. Emits, per
# query sequence, the genus and species DADA2 assigns. Consumed by dada2_resolution.py, which
# turns it into a per-region species-resolution number comparable to Unassigner's.
#
#   Rscript dada2_assign.R QUERY.fasta silva_nr99_v138.2_toGenus_trainset.fa.gz \
#           silva_v138.2_assignSpecies.fa.gz OUT.tsv
suppressMessages(library(dada2))
a <- commandArgs(trailingOnly = TRUE)
query <- a[1]; trainset <- a[2]; species <- a[3]; out <- a[4]

# read FASTA; id = first whitespace/tab token (the accession)
lines <- readLines(query)
ids <- character(0); seqs <- character(0); cur <- NULL; buf <- ""
for (ln in lines) {
  if (startsWith(ln, ">")) {
    if (!is.null(cur)) { ids <- c(ids, cur); seqs <- c(seqs, buf) }
    cur <- strsplit(substring(ln, 2), "[ \t]")[[1]][1]; buf <- ""
  } else buf <- paste0(buf, trimws(ln))
}
if (!is.null(cur)) { ids <- c(ids, cur); seqs <- c(seqs, buf) }
cat(sprintf("assignTaxonomy on %d sequences ...\n", length(seqs)))

tax <- assignTaxonomy(seqs, trainset, multithread = TRUE, minBoot = 50, tryRC = TRUE)

# addSpecies (assignSpecies) requires ACGT-only; some type-strain refs carry <=1% IUPAC. Run it on
# the ACGT-only subset -- a sequence with an ambiguous base cannot 100%-exact-match a species anyway.
seqs_u <- toupper(seqs)
acgt <- grepl("^[ACGT]+$", seqs_u)
cat(sprintf("addSpecies on %d/%d ACGT-only sequences (%d carry IUPAC -> species unassigned)\n",
            sum(acgt), length(acgt), sum(!acgt)))
sp <- rep(NA_character_, nrow(tax))
if (any(acgt)) {
  sub <- addSpecies(tax[acgt, , drop = FALSE], species, allowMultiple = TRUE, tryRC = TRUE)
  sp[acgt] <- sub[, "Species"]
}
gen <- tax[, "Genus"]
df <- data.frame(id = ids,
                 genus = ifelse(is.na(gen), "", gen),
                 species = ifelse(is.na(sp), "", sp),
                 stringsAsFactors = FALSE)
write.table(df, out, sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("wrote %s (%d rows)\n", out, nrow(df)))
