# Stage 1 -- named taxonomy and the family verdict.
#
# Assigns Kingdom..Genus to amplicon features with the RDP naive-Bayes classifier (Wang 2007) as
# implemented in DADA2, against SILVA 138.2 SSU Ref NR99 in DADA2 training format, and emits a family
# verdict that routes each feature to stage 2 (within Lactobacillaceae) or out of the pipeline.
#
# Usage:
#   Rscript stage1_classify.R --input <fasta> --outdir <dir> [--chunk <id>] [--threads 8]
#                             [--reference <fa.gz>]
#
# Features are classified independently, but dada2's bootstrap draws depend on which features share
# a chunk, so the chunking changes bootstrap values and, at the minBoot thresholds, some family
# verdicts and genus calls (workflow/case_food/README.md gives the measured effect). Repeat runs of
# one chunking differ in the bootstrap values of a few features by one point and changed no verdict.

suppressMessages({library(dada2); library(Biostrings)})

## ---------------------------------------------------------------- locked constants
# Resolve from $HOME: an absolute path baked to one machine's home silently breaks on the other host,
# where it fails late (inside the chunk) rather than at the guard.
REF_DEFAULT <- file.path(Sys.getenv("HOME"), "databases", "SILVA",
                        "silva_nr99_v138.2_toGenus_trainset.fa.gz")
REF_MD5     <- "1764e2a36b4500ccb1c7d5261948a414"   # refuse to run against any other reference
REF_RECORDS <- 452055L
SEED        <- 100L
MIN_BOOT    <- 50L      # reporting threshold. It leaves $boot unchanged, so per-rank thresholds still apply
FAMILY_CUT  <- 50L
GENUS_CUT   <- 80L
RANKS       <- c("Kingdom","Phylum","Class","Order","Family","Genus")
LINEAGE     <- c(Class = "Bacilli", Order = "Lactobacillales", Family = "Lactobacillaceae")

## ---------------------------------------------------------------- arguments
args <- commandArgs(trailingOnly = TRUE)
getarg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i)) return(default)
  if (i == length(args)) stop("missing value for ", flag)
  args[i + 1L]
}
input   <- getarg("--input");  outdir <- getarg("--outdir")
chunk   <- getarg("--chunk", "NA")
threads <- as.integer(getarg("--threads", "8"))
ref     <- getarg("--reference", REF_DEFAULT)
if (is.null(input) || is.null(outdir)) stop("--input and --outdir are required")
if (!file.exists(input)) stop("input not found: ", input)
if (!file.exists(ref))   stop("SILVA reference not found on ", Sys.info()[["nodename"]], ": ", ref,
                              "\n  pass --reference explicitly if it lives elsewhere on this host")
stopifnot(threads >= 1L)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

## ---------------------------------------------------------------- reference integrity
ref_md5 <- unname(tools::md5sum(ref))
if (ref_md5 != REF_MD5)
  stop("reference md5 mismatch: expected ", REF_MD5, " got ", ref_md5,
       "\nThe locked reference defines the taxonomy; a different file is a different method.")

## ---------------------------------------------------------------- input
ss <- readDNAStringSet(input)
if (length(ss) == 0L) stop("input contains no sequences: ", input)

# The feature id is the header's first whitespace-delimited token, which is the key every
# downstream stage uses to look a sequence back up in the query FASTA. readDNAStringSet names a
# record with its whole description line, so a header carrying a description put the id and the
# lookup key in two different key spaces: stage 2 recovered zero sequences and reported the FASTA
# as missing them. Truncating here leaves a bare-id header unchanged and makes the two agree.
names(ss) <- sub("[[:space:]].*$", "", names(ss))
if (anyDuplicated(names(ss)) != 0L) {
  dup <- unique(names(ss)[duplicated(names(ss))])
  stop("input headers are not unique on their first whitespace-delimited token; ",
       length(dup), " duplicated, first: ", paste(head(dup, 3), collapse = ", "))
}

seqs <- as.character(ss)
n_in <- length(seqs)
cat(sprintf("stage1: %d features from %s\n", n_in, basename(input)))

## ---------------------------------------------------------------- classify
set.seed(SEED)
t0 <- proc.time()[["elapsed"]]
tt <- assignTaxonomy(seqs, refFasta = ref, minBoot = MIN_BOOT, tryRC = TRUE,
                     outputBootstraps = TRUE, taxLevels = RANKS,
                     multithread = threads, verbose = FALSE)
elapsed <- round(proc.time()[["elapsed"]] - t0, 1)

## assertions -- each capable of failing
stopifnot(!is.null(tt[["tax"]]), !is.null(tt[["boot"]]))
if (nrow(tt$tax) != n_in)
  stop("row count changed during classification: in ", n_in, " out ", nrow(tt$tax))
if (ncol(tt$tax) != length(RANKS)) stop("unexpected rank count: ", ncol(tt$tax))

tax <- tt$tax; boot <- tt$boot

## ---------------------------------------------------------------- emit-time relabels
# The training file is never edited: two labels for one taxon would split the naive-Bayes vote and
# depress the bootstrap for both. Relabelling after assignment leaves the model untouched.
#
# SILVA 138.2 already carries the LPSN phylum names (Bacillota, Pseudomonadota), so this relabel is a
# no-op against the locked reference and the counter below reports zero. It is retained deliberately:
# it keeps output identical if an older reference is ever passed via --reference, and a non-zero count
# in provenance is then a visible signal that a legacy file was used.
#
# Firmicutes -> Bacillota is a pure rename. LPSN lists Bacillota (Gibbons and Murray 2021) as the
# correct name and Firmicutes as a homotypic synonym, same type genus, with no change to
# circumscription. The GTDB sense differs, the phylum there being additionally split into Bacillota
# plus Bacillota_A/_B/_C/_D; GTDB-Bacillota is a subset. Verified on the locked reference: 138.2
# contains zero records for any of the split names, and its Bacillota count matches 138.1's Firmicutes
# count to within six records, so the label denotes the whole phylum.
phylum_relabelled <- sum(!is.na(tax[,"Phylum"]) & tax[,"Phylum"] == "Firmicutes")
tax[!is.na(tax[,"Phylum"]) & tax[,"Phylum"] == "Firmicutes", "Phylum"] <- "Bacillota"

# No genus relabelling is performed. A genus map was attempted and is not derivable. A SILVA label
# may only be rewritten when every roster type strain landing on it belongs to one genus, including
# the strains that agree with the label. The post-2020 reclassifications split genera, so SILVA's legacy
# label now covers both the retained and the split-off genus -- `Weissella` receives 20 genuine Weissella
# and 5 Periweissella, `Lactobacillus` 54 genuine and 1 Acetilactobacillus. Every candidate rewrite was
# therefore ambiguous, and applying them would have corrupted 183 correct calls to fix 14. A label-level
# map cannot separate a split; only sequence-level evidence can.
#
# The residual is 14/460 = 3.04% of type strains carrying a genus label that is not their current name,
# and it is irreducible by relabelling. It is reported, not silently corrected.
# Evidence: derive_genus_map.R, beside this script and not part of the pipeline, which writes
# refs/silva_genus_map_audit.tsv.
genus_relabelled <- 0L; genus_map_used <- "none_not_derivable"

## ---------------------------------------------------------------- verdict
# Resolve at the deepest assigned rank. A family-only test is wrong because a substantial minority of
# SILVA records carry an empty family field: such a feature gets family=NA at a high bootstrap, which
# means the reference lacks a family NAME, not that the feature is unplaceable. Most of those features
# carry a confident order, and deciding one rank up classifies them correctly instead of discarding
# them. A feature is out_of_family as soon as any assigned rank departs the Lactobacillaceae lineage.
assigned <- function(x, b) !is.na(x) & b >= FAMILY_CUT
fam <- tax[,"Family"]; ord <- tax[,"Order"]; cls <- tax[,"Class"]
verdict <- ifelse(
  assigned(fam, boot[,"Family"]),
    ifelse(fam == LINEAGE[["Family"]], "in_family", "out_of_family"),
  ifelse(assigned(ord, boot[,"Order"]),
    ifelse(ord == LINEAGE[["Order"]], "ambiguous_higher_rank", "out_of_family"),
  ifelse(assigned(cls, boot[,"Class"]),
    ifelse(cls == LINEAGE[["Class"]], "ambiguous_higher_rank", "out_of_family"),
    "unplaced")))

# The genus threshold assigns described genera. It is not a novel-genus detector. When a genus is absent from
# the reference the classifier frequently assigns a sibling at high confidence, so a genus-level
# novelty claim requires phylogenetic placement and cannot be made here.
genus_call <- ifelse(boot[,"Genus"] >= GENUS_CUT, tax[,"Genus"], NA_character_)

if (!all(verdict %in% c("in_family","out_of_family","ambiguous_higher_rank","unplaced")))
  stop("verdict fell through to an unexpected value")

## ---------------------------------------------------------------- outputs
tag <- if (chunk == "NA") "stage1" else paste0("stage1_chunk", chunk)
res <- data.frame(
  feature = names(ss), kingdom = tax[,"Kingdom"], phylum = tax[,"Phylum"],
  class = tax[,"Class"], class_boot = boot[,"Class"],
  order = tax[,"Order"], order_boot = boot[,"Order"],
  family = tax[,"Family"], family_boot = boot[,"Family"],
  genus = tax[,"Genus"], genus_boot = boot[,"Genus"],
  verdict = verdict, genus_call = genus_call,
  stringsAsFactors = FALSE)
res <- res[order(res$feature), ]                       # sorted output, no run-order dependence
out_tsv <- file.path(outdir, paste0(tag, ".tsv"))
write.table(res, out_tsv, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

counts <- table(factor(verdict, levels = c("in_family","out_of_family","ambiguous_higher_rank","unplaced")))
prov <- c(
  sprintf("stage\tstage1_named_taxonomy"),
  sprintf("chunk\t%s", chunk),
  sprintf("input_file\t%s", normalizePath(input)),
  sprintf("input_features\t%d", n_in),
  sprintf("output_rows\t%d", nrow(res)),
  sprintf("reference\t%s", normalizePath(ref)),
  sprintf("reference_md5\t%s", ref_md5),
  sprintf("reference_records_expected\t%d", REF_RECORDS),
  sprintf("classifier\tdada2::assignTaxonomy"),
  sprintf("dada2_version\t%s", as.character(packageVersion("dada2"))),
  sprintf("r_version\t%s", paste(R.version$major, R.version$minor, sep = ".")),
  sprintf("seed\t%d", SEED),
  sprintf("min_boot\t%d", MIN_BOOT),
  sprintf("try_rc\tTRUE"),
  sprintf("multithread\t%d", threads),
  sprintf("family_cutoff\t%d", FAMILY_CUT),
  sprintf("genus_cutoff\t%d", GENUS_CUT),
  sprintf("verdict_rule\tdeepest_assigned_rank"),
  sprintf("phylum_relabelled_firmicutes_to_bacillota\t%d", phylum_relabelled),
  sprintf("genus_map\t%s", genus_map_used),
  sprintf("genus_relabelled\t%d", genus_relabelled),
  sprintf("host\t%s", Sys.info()[["nodename"]]),
  sprintf("elapsed_seconds\t%s", elapsed),
  sprintf("in_family\t%d", counts[["in_family"]]),
  sprintf("out_of_family\t%d", counts[["out_of_family"]]),
  sprintf("ambiguous_higher_rank\t%d", counts[["ambiguous_higher_rank"]]),
  sprintf("unplaced\t%d", counts[["unplaced"]]))
writeLines(prov, file.path(outdir, paste0(tag, ".provenance.tsv")))

cat(sprintf("stage1: %s  in_family=%d out_of_family=%d ambiguous=%d unplaced=%d  (%.1fs)\n",
            tag, counts[["in_family"]], counts[["out_of_family"]],
            counts[["ambiguous_higher_rank"]], counts[["unplaced"]], elapsed))
cat("stage1: wrote", out_tsv, "\n")
