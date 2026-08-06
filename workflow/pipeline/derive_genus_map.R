# Derive the SILVA genus relabel map from data.
#
# SILVA (138.1, and 138.2 to a lesser degree) predates several Lactobacillaceae reclassifications and
# carries placeholder genus labels
# for part of the family. Stage 1 therefore reports a genus that is sometimes not the current name. The
# map corrects that at emit time; the training file is never edited, because two labels for one taxon
# would split the naive-Bayes vote and depress the bootstrap for both.
#
# The map is derived rather than asserted. Each of the 460 type-strain 16S sequences is classified through the
# locked stage-1 invocation, and an entry is written wherever SILVA's genus label disagrees with the
# genus of the type strain that produced the sequence. Every entry therefore carries the evidence that
# generated it -- how many type strains landed on that SILVA label, and which roster genus they belong to.
#
# An entry is written where the mapping is unambiguous, and the test is stricter than it first
# appears. It is not enough that the DISAGREEING strains share one roster genus: the SILVA label must
# receive strains from one roster genus and no other, including strains that AGREE with it. Most of the
# post-Zheng reclassifications SPLIT a genus, so SILVA's legacy label now covers both the retained genus
# and the split-off one -- SILVA `Weissella` receives 20 genuine Weissella and 5 Periweissella. Rewriting
# that label would corrupt the 20 to correct the 5. A label-level map cannot separate a split; only
# sequence-level evidence can, which is why the residual below is irreducible by relabelling.
suppressMessages({library(dada2); library(Biostrings)})

WS  <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])), ".."))
REF <- file.path(Sys.getenv("HOME"), "databases", "SILVA", "silva_nr99_v138.2_toGenus_trainset.fa.gz")
ROSTER <- file.path(dirname(WS), "outputs", "classifier", "db", "unassigner_species.fasta")
OUT    <- file.path(WS, "refs", "silva_genus_map.tsv")
AUDIT  <- file.path(WS, "refs", "silva_genus_map_audit.tsv")

stopifnot(file.exists(REF), file.exists(ROSTER))
ss <- readDNAStringSet(ROSTER)
seqs <- as.character(ss)
# Header is "<accession>\t<Genus species ...>"; the roster genus is the first token of the name field.
nm  <- sub("^[^\t]*\t", "", names(ss))
roster_genus <- sub(" .*$", "", nm)
cat("roster sequences:", length(seqs), " distinct roster genera:", length(unique(roster_genus)), "\n")
stopifnot(length(seqs) == 460)

set.seed(100)
tt <- assignTaxonomy(unname(seqs), refFasta = REF, minBoot = 50, tryRC = TRUE,
                     outputBootstraps = TRUE,
                     taxLevels = c("Kingdom","Phylum","Class","Order","Family","Genus"),
                     multithread = 8L, verbose = FALSE)
stopifnot(nrow(tt$tax) == length(seqs))

silva_genus <- tt$tax[, "Genus"]
silva_boot  <- tt$boot[, "Genus"]

df <- data.frame(accession = sub("\t.*$", "", names(ss)),
                 roster_name = nm, roster_genus = roster_genus,
                 silva_genus = ifelse(is.na(silva_genus), NA_character_, silva_genus),
                 silva_genus_boot = silva_boot,
                 stringsAsFactors = FALSE)
write.table(df, AUDIT, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

resolved   <- sum(!is.na(df$silva_genus))
agree      <- sum(!is.na(df$silva_genus) & df$silva_genus == df$roster_genus)
disagree   <- sum(!is.na(df$silva_genus) & df$silva_genus != df$roster_genus)
cat(sprintf("\nSILVA assigned a genus to %d/%d (%.1f%%)\n", resolved, nrow(df), 100*resolved/nrow(df)))
cat(sprintf("  agrees with the roster : %d\n", agree))
cat(sprintf("  DISAGREES              : %d\n", disagree))
cat(sprintf("  no genus assigned      : %d\n", nrow(df) - resolved))

# Build the map. For each SILVA label, look at every roster strain that lands on it, agreeing or not.
bad <- df[!is.na(df$silva_genus) & df$silva_genus != df$roster_genus, ]
rows <- list()
unmappable <- list()
for (sg in sort(unique(bad$silva_genus))) {
  landing <- df[!is.na(df$silva_genus) & df$silva_genus == sg, ]   # ALL strains, not just disagreeing
  targets <- sort(unique(landing$roster_genus))
  if (length(targets) == 1L) {
    rows[[sg]] <- data.frame(
      silva_genus = sg, corrected_genus = targets,
      n_type_strains = nrow(landing),
      median_boot = as.numeric(stats::median(landing$silva_genus_boot)),
      evidence = paste0("all ", nrow(landing), " roster type strain(s) landing on SILVA label '",
                        sg, "' are ", targets, "; no other genus uses this label"),
      stringsAsFactors = FALSE)
  } else {
    counts <- sort(table(landing$roster_genus), decreasing = TRUE)
    unmappable[[sg]] <- data.frame(
      silva_genus = sg,
      roster_genera = paste(sprintf("%s x%d", names(counts), as.integer(counts)), collapse = "|"),
      n_would_corrupt = sum(counts) - sum(landing$roster_genus != sg & landing$silva_genus == sg),
      n_disagreeing = nrow(landing[landing$roster_genus != sg, ]),
      stringsAsFactors = FALSE)
  }
}
map <- if (length(rows)) do.call(rbind, rows) else
  data.frame(silva_genus = character(), corrected_genus = character(),
             n_type_strains = integer(), median_boot = numeric(), evidence = character())
write.table(map, OUT, sep = "\t", quote = FALSE, row.names = FALSE)

cat(sprintf("\nmap entries written: %d  (covering %d type strains)\n",
            nrow(map), if (nrow(map)) sum(map$n_type_strains) else 0L))
if (nrow(map)) print(map[, c("silva_genus", "corrected_genus", "n_type_strains", "median_boot")], row.names = FALSE)
um <- NULL
if (length(unmappable)) {
  um <- do.call(rbind, unmappable)
  cat("\nUNMAPPABLE -- the SILVA label receives type strains from several roster genera, so rewriting it\n")
  cat("would corrupt the strains that agree with it. These labels are left unchanged:\n")
  print(um, row.names = FALSE)
  cat(sprintf("\n  correct calls a naive rewrite would have corrupted: %d, to fix %d\n",
              sum(um$n_would_corrupt), sum(um$n_disagreeing)))
}
# Residual = strains whose emitted genus is still not their current name: those with no genus at all,
# plus every disagreeing strain sitting under an unmappable label.
residual <- (nrow(df) - resolved) + (if (!is.null(um)) sum(um$n_disagreeing) else 0L)
cat(sprintf("\nresidual after the map: %d/%d = %.2f%% still not resolvable to a current genus\n",
            residual, nrow(df), 100*residual/nrow(df)))
cat("wrote", OUT, "\nwrote", AUDIT, "\n")
