#!/usr/bin/env Rscript
# Step 1 of the recommended workflow: family and genus, by dada2::assignTaxonomy against SILVA
# v138.2 SSU Ref NR99, used unmodified.
#
#   Rscript step1_family_genus.R QUERY.fasta silva_nr99_v138.2_toGenus_trainset.fa.gz OUT.tsv
#
# Copied from ../dada2_assign.R rather than edited in place, and it differs in exactly one respect:
# it emits the FAMILY column as well as genus. Step 1 decides family membership, and the original
# script was written for the species-resolution comparison, which does not need family. The
# assignTaxonomy call, its arguments and the FASTA reader are unchanged, so the family and genus
# calls here are produced by the same code as the deposited workflow's step 1.
#
# addSpecies is not run. Step 1 decides family and genus alone, species being step 2's
# question and is answered by rule-out, not by exact match.
#
# minBoot = 50 is the reporting threshold step 1 runs, which leaves the per-rank bootstrap
# values intact so a stricter threshold can be applied post hoc without re-running. The bootstraps
# are written out for exactly that reason.

suppressMessages(library(dada2))

a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 3L) stop("usage: step1_family_genus.R QUERY.fasta TRAINSET.fa.gz OUT.tsv")
query <- a[1]; trainset <- a[2]; out <- a[3]

cat("dada2 version:", as.character(packageVersion("dada2")), "\n")
cat("trainset:", trainset, "\n")

# read FASTA; id = first whitespace/tab token
lines <- readLines(query)
ids <- character(0); seqs <- character(0); cur <- NULL; buf <- ""
for (ln in lines) {
  if (startsWith(ln, ">")) {
    if (!is.null(cur)) { ids <- c(ids, cur); seqs <- c(seqs, buf) }
    cur <- strsplit(substring(ln, 2), "[ \t]")[[1]][1]; buf <- ""
  } else buf <- paste0(buf, trimws(ln))
}
if (!is.null(cur)) { ids <- c(ids, cur); seqs <- c(seqs, buf) }
stopifnot(length(ids) == length(seqs), !any(duplicated(ids)))
cat(sprintf("assignTaxonomy on %d sequences ...\n", length(seqs)))

set.seed(100)
res <- assignTaxonomy(seqs, trainset, multithread = TRUE, minBoot = 50,
                      tryRC = TRUE, outputBootstraps = TRUE)
tax <- res$tax
boot <- res$boot

get <- function(m, rank) if (rank %in% colnames(m)) m[, rank] else rep(NA, nrow(m))

df <- data.frame(
  id            = ids,
  family        = ifelse(is.na(get(tax, "Family")), "", get(tax, "Family")),
  genus         = ifelse(is.na(get(tax, "Genus")),  "", get(tax, "Genus")),
  family_boot   = get(boot, "Family"),
  genus_boot    = get(boot, "Genus"),
  stringsAsFactors = FALSE
)

cat("\nfamily calls:\n"); print(table(ifelse(df$family == "", "<unassigned>", df$family)))
cat(sprintf("\nin Lactobacillaceae: %d of %d\n",
            sum(df$family == "Lactobacillaceae"), nrow(df)))
cat("\ngenus calls among those in the family:\n")
print(table(ifelse(df$genus == "", "<unassigned>", df$genus)[df$family == "Lactobacillaceae"]))

con <- file(out, open = "wb")
write.table(df, con, sep = "\t", quote = FALSE, row.names = FALSE, eol = "\n")
close(con)
cat(sprintf("\nwrote %s (%d rows)\n", out, nrow(df)))
