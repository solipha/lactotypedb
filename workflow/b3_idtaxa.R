#!/usr/bin/env Rscript
# B3b. IDTAXA per Murali 2018, via DECIPHER::LearnTaxa + DECIPHER::IdTaxa at its DOCUMENTED DEFAULTS.
# Murali A, Bhargava A, Wright ES. IDTAXA: a novel approach for accurate taxonomic classification of
# microbiome sequences. Microbiome 2018;6:140. doi:10.1186/s40168-018-0521-5
#
#   IdTaxa(test, trainingSet, strand = "both", threshold = 60, processors = N)
#
# threshold=60 and strand="both" are the function's own defaults, verified from formals(). They are
# passed explicitly here only so the invocation is self-documenting in the comparison table.
#
# Thresholding post hoc from a threshold=0 run reproduces a direct threshold=60 run, so the
# scaffolding it needs earns nothing here. The published default is what this run applies, and it
# is passed directly.
#
# SEED. LearnTaxa and IdTaxa bootstrap, so both are random. A seed is REQUIRED for reproducibility -
# without one, two runs of the same configuration disagree and neither is wrong.
#
# TAXONOMY comes from build_canonical_species.py's map - the same ground truth DADA2 and Unassigner
# are scored against. Scoring three methods against three label sets would not be a comparison.
suppressMessages(library(DECIPHER))

SEED <- 42L
PROC <- max(1L, as.integer(Sys.getenv("IDTAXA_PROC", "12")))
REPO <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", ".."))
CL   <- file.path(REPO, "outputs", "classifier")
REF  <- file.path(CL, "db", "unassigner_species.fasta")   # sequences; labels come from the map below
OUT  <- file.path(CL, "b3", "idtaxa"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
LEVELS <- c("full_length", "V1-V2", "V1-V3", "V3", "V3-V4", "V3-V5", "V4", "V4-V5", "V5-V6", "V6")

canon  <- read.delim(file.path(CL, "canonical_species.tsv"), stringsAsFactors = FALSE)
acc2sp <- setNames(canon$species_binomial, canon$accession)
lmap   <- read.delim(file.path(CL, "canonical_label_map.tsv"), stringsAsFactors = FALSE)
lab2sp <- setNames(lmap$species_binomial, lmap$raw_label)

first_tok <- function(x) sub("[ \t].*$", "", x)
rest_lab  <- function(x) ifelse(grepl("[ \t]", x), sub("^[^ \t]+[ \t]+", "", x), "")

ref  <- readDNAStringSet(REF)
racc <- first_tok(names(ref))
spb  <- unname(acc2sp[racc])
stopifnot(!any(is.na(spb)))
genus <- vapply(strsplit(spb, " "), `[`, "", 1)
taxonomy <- paste0("Root;Lactobacillaceae;", genus, ";", spb)
names(ref) <- racc
cat(sprintf("IDTAXA| DECIPHER %s  seed=%d  proc=%d\n", as.character(packageVersion("DECIPHER")), SEED, PROC))
cat(sprintf("IDTAXA| reference: %d seqs  %d species  %d genera\n",
            length(ref), length(unique(spb)), length(unique(genus))))
stopifnot(length(ref) == 460L, length(unique(spb)) == 434L, length(unique(genus)) == 37L)

set.seed(SEED); trainingSet <- LearnTaxa(train = ref, taxonomy = taxonomy); set.seed(NULL)
cat(sprintf("IDTAXA| trained: problem sequences=%d  problem groups=%d\n",
            nrow(trainingSet$problemSequences), length(trainingSet$problemGroups)))

query_fp <- function(axis, lvl) {
  if (axis == "resolution")
    if (lvl == "full_length") REF else file.path(CL, "regions", paste0(lvl, ".fasta"))
  else
    if (lvl == "full_length") file.path(CL, "validation", "family_conspecifics.fasta")
    else file.path(CL, "validation", "conspecific_regions", paste0(lvl, ".fasta"))
}

all_rows <- list()
for (axis in c("resolution", "falsenovelty")) {
  for (lvl in LEVELS) {
    fp <- query_fp(axis, lvl)
    if (!file.exists(fp)) { cat(sprintf("MISSING %s %s\n", axis, lvl)); next }
    q   <- readDNAStringSet(fp)
    qid <- first_tok(names(q))
    expected <- if (axis == "resolution") unname(acc2sp[qid]) else unname(lab2sp[rest_lab(names(q))])
    if (any(is.na(expected))) stop(sprintf("%s/%s: %d queries have no canonical label",
                                           axis, lvl, sum(is.na(expected))))
    names(q) <- qid

    set.seed(SEED)
    ids <- IdTaxa(q, trainingSet, strand = "both", threshold = 60, processors = PROC, verbose = FALSE)
    set.seed(NULL)

    # IdTaxa truncates the path at the first rank below `threshold` confidence. A call reaching the
    # species rank has 4 nodes (Root;Lactobacillaceae;genus;species); anything shorter is the
    # method declining to name a species at 60% confidence, which is its documented behaviour and
    # the analogue of "ruled out / novel" on the false-novelty axis.
    depth   <- vapply(ids, function(z) length(z$taxon), 0L)
    called  <- ifelse(depth >= 4L, vapply(ids, function(z) z$taxon[4], ""), "")
    conf    <- ifelse(depth >= 4L, vapply(ids, function(z) z$confidence[4], 0), NA_real_)

    rows <- data.frame(
      method = "IDTAXA", config = "LearnTaxa + IdTaxa threshold=60 strand=both (defaults)",
      level = lvl, axis = axis, query_id = qid, expected = expected,
      n_matched = as.integer(depth >= 4L), matched = called, confidence = conf,
      stringsAsFactors = FALSE)
    all_rows[[paste(axis, lvl)]] <- rows
    cat(sprintf("IDTAXA| %-12s %-11s n=%5d  species-called=%5d  declined=%5d  correct=%5d\n",
                axis, lvl, nrow(rows), sum(depth >= 4L), sum(depth < 4L),
                sum(called == expected)))
  }
}
res <- do.call(rbind, all_rows)
write.table(res, file.path(OUT, "idtaxa_raw.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("IDTAXA| wrote %s rows=%d\n", file.path(OUT, "idtaxa_raw.tsv"), nrow(res)))
cat("IDTAXA_EXIT=0\n")
