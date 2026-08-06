#!/usr/bin/env Rscript
# Completeness experiment: DADA2 assignSpecies on {ltp_stock, ltp_sub}, both axes, 10 regions.
# Faithful to B3: dada2::assignSpecies(allowMultiple=TRUE, tryRC=FALSE). The reference is the only change.
# Emits a raw per-query table; scoring (with nomenclature reconciliation) is done in Python, exactly
# as B3->B4, so the LTP names DADA2 returns are reconciled against the canonical names downstream.
suppressMessages(library(dada2))

CL <- Sys.getenv("LTDB_CLASSIFIER_OUT",
                 file.path(Sys.getenv("HOME"), "lactotypedb", "outputs", "classifier"))
MI <- file.path(CL, "method_inputs")
OUT <- file.path(CL, "method_matrix"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
LEVELS <- c("full_length","V1-V2","V1-V3","V3","V3-V4","V3-V5","V4","V4-V5","V5-V6","V6")
REFS <- c("ltp_stock","ltp_sub")

read_fa <- function(fp) {
  ln <- readLines(fp); ids <- character(); seqs <- character(); cur <- NULL; buf <- ""
  for (x in ln) {
    if (startsWith(x, ">")) { if (!is.null(cur)) { ids <- c(ids, cur); seqs <- c(seqs, buf) }; cur <- sub("^>","",x); buf <- "" }
    else buf <- paste0(buf, trimws(x))
  }
  if (!is.null(cur)) { ids <- c(ids, cur); seqs <- c(seqs, buf) }
  list(hdr = ids, seq = toupper(seqs))
}

query_fp <- function(axis, lvl) {
  if (axis == "resolution")
    if (lvl == "full_length") file.path(CL,"db","unassigner_species.fasta") else file.path(CL,"regions",paste0(lvl,".fasta"))
  else
    if (lvl == "full_length") file.path(CL,"validation","family_conspecifics.fasta") else file.path(CL,"validation","conspecific_regions",paste0(lvl,".fasta"))
}

all_rows <- list()
for (ref in REFS) {
  REF <- file.path(MI, ref, "dada2_ref.fasta")
  stopifnot(file.exists(REF))
  cat(sprintf("DADA2| reference %s\n", ref))
  for (axis in c("resolution","falsenovelty")) {
    for (lvl in LEVELS) {
      fp <- query_fp(axis, lvl)
      if (!file.exists(fp)) { cat(sprintf("  MISSING %s %s\n", axis, lvl)); next }
      fa <- read_fa(fp)
      id  <- sub("[ \t].*$","", fa$hdr)
      lab <- ifelse(grepl("[ \t]", fa$hdr), sub("^[^ \t]+[ \t]+","", fa$hdr), "")
      acgt <- !grepl("[^ACGT]", fa$seq)
      r <- assignSpecies(fa$seq[acgt], REF, allowMultiple = TRUE, tryRC = FALSE)
      sp <- r[,"Species"]; gn <- r[,"Genus"]
      matched <- ifelse(is.na(sp), "", paste(gn, sp))            # "Genus sp1/sp2" when multiple
      rows <- data.frame(method="DADA2", reference=ref, axis=axis, level=lvl,
                         query_id=id[acgt], label=lab[acgt], matched=matched,
                         stringsAsFactors = FALSE)
      all_rows[[paste(ref,axis,lvl)]] <- rows
      cat(sprintf("  %-12s %-11s n=%5d  matched0=%5d matched1=%5d matched2+=%5d\n",
                  axis, lvl, nrow(rows), sum(matched==""), sum(matched!="" & !grepl("/", sp)),
                  sum(!is.na(sp) & grepl("/", sp))))
    }
  }
}
res <- do.call(rbind, all_rows)
write.table(res, file.path(OUT, "dada2_ltp_raw.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat(sprintf("DADA2| wrote %s rows=%d\n", file.path(OUT,"dada2_ltp_raw.tsv"), nrow(res)))
cat("DADA2_LTP_EXIT=0\n")
