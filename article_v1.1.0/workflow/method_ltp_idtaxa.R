#!/usr/bin/env Rscript
# Completeness experiment: IDTAXA on {ltp_stock, ltp_sub}, both axes, 10 regions.
# Faithful to B3: DECIPHER::LearnTaxa + IdTaxa(strand="both", threshold=60), seeded.
# Difference from B3: the training taxonomy is the whole LTP lineage (Root;Domain;Phylum;Class;Order;
#   Family;Genus;Species, 8 deep) instead of B3's family-rooted 4-deep taxonomy, because LTP is all
#   bacteria. A species therefore sits at no fixed position. It is the deepest node, and it is the only
#   node that is a binomial (contains a space). We extract on that, which is robust to the 2+2 records
#   whose lineage is 7 or 9 deep (verified: 0 non-binomial leaves). This is also the REALISTIC IDTAXA
#   usage (train on a comprehensive DB), and it repairs the B3 unfairness of training on 460 seqs.
suppressMessages(library(DECIPHER))

SEED <- 42
PROC <- as.integer(Sys.getenv("PROC", "24"))
CL   <- Sys.getenv("CLS_DIR",
                   file.path(Sys.getenv("HOME"), "lactotypedb", "outputs", "classifier"))
MI   <- file.path(CL, "method_inputs")
OUT  <- file.path(CL, "method_matrix"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
LEVELS <- c("full_length","V1-V2","V1-V3","V3","V3-V4","V3-V5","V4","V4-V5","V5-V6","V6")
REFS <- strsplit(Sys.getenv("IDTAXA_REFS", "ltp_stock,ltp_sub"), ",")[[1]]

first_tok <- function(x) sub("[ \t].*$", "", x)
rest_lab  <- function(x) ifelse(grepl("[ \t]", x), sub("^[^ \t]+[ \t]+", "", x), "")

canon  <- read.delim(file.path(CL, "canonical_species.tsv"), stringsAsFactors = FALSE)
acc2sp <- setNames(canon$species_binomial, canon$accession)
lmap   <- read.delim(file.path(CL, "canonical_label_map.tsv"), stringsAsFactors = FALSE)
lab2sp <- setNames(lmap$species_binomial, lmap$raw_label)

query_fp <- function(axis, lvl) {
  if (axis == "resolution")
    if (lvl == "full_length") file.path(CL,"db","unassigner_species.fasta") else file.path(CL,"regions",paste0(lvl,".fasta"))
  else
    if (lvl == "full_length") file.path(CL,"validation","family_conspecifics.fasta") else file.path(CL,"validation","conspecific_regions",paste0(lvl,".fasta"))
}

deepest_species <- function(z) {           # species = deepest node that is a binomial
  t <- z$taxon; last <- t[length(t)]
  if (grepl(" ", last)) last else ""
}

all_rows <- list()
for (ref in REFS) {
  t0 <- Sys.time()
  refseqs <- readDNAStringSet(file.path(MI, ref, "dada2_ref.fasta"))   # same seqs; headers ">acc Genus species"
  names(refseqs) <- first_tok(names(refseqs))
  taxdf <- read.delim(file.path(MI, ref, "idtaxa_taxonomy.tsv"), stringsAsFactors = FALSE)
  tax <- setNames(taxdf$taxonomy, taxdf$accession)[names(refseqs)]
  stopifnot(!any(is.na(tax)))
  set.seed(SEED); trainingSet <- LearnTaxa(train = refseqs, taxonomy = unname(tax)); set.seed(NULL)
  cat(sprintf("IDTAXA| %s: trained %d seqs in %.0fs  problem_seqs=%d  problem_groups=%d\n",
              ref, length(refseqs), as.numeric(Sys.time()-t0, units="secs"),
              nrow(trainingSet$problemSequences), length(trainingSet$problemGroups)))
  flush.console()

  for (axis in c("resolution","falsenovelty")) {
    for (lvl in LEVELS) {
      fp <- query_fp(axis, lvl); if (!file.exists(fp)) { cat(sprintf("  MISSING %s %s\n",axis,lvl)); next }
      q <- readDNAStringSet(fp); qid <- first_tok(names(q))
      expected <- if (axis=="resolution") unname(acc2sp[qid]) else unname(lab2sp[rest_lab(names(q))])
      names(q) <- qid
      ta <- Sys.time()
      set.seed(SEED); ids <- IdTaxa(q, trainingSet, strand="both", threshold=60, processors=PROC, verbose=FALSE); set.seed(NULL)
      called <- vapply(ids, deepest_species, "")
      rows <- data.frame(method="IDTAXA", reference=ref, axis=axis, level=lvl,
                         query_id=qid, expected=expected, matched=called, stringsAsFactors=FALSE)
      all_rows[[paste(ref,axis,lvl)]] <- rows
      cat(sprintf("  %-12s %-11s n=%5d  species-called=%5d  declined=%5d  (%.0fs)\n",
                  axis, lvl, nrow(rows), sum(called!=""), sum(called==""),
                  as.numeric(Sys.time()-ta, units="secs"))); flush.console()
    }
  }
}
res <- do.call(rbind, all_rows)
OUTFILE <- Sys.getenv("OUTFILE", "idtaxa_ltp_raw.tsv")
write.table(res, file.path(OUT, OUTFILE), sep="\t", quote=FALSE, row.names=FALSE)
cat(sprintf("IDTAXA| wrote %s rows=%d\n", file.path(OUT, OUTFILE), nrow(res)))
cat("IDTAXA_LTP_EXIT=0\n")
