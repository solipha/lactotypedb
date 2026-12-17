#!/usr/bin/env Rscript
# Plots of the method comparison: proportion bars faceted by region, Okabe-Ito palette. Each method
# is run once, at its publisher's documented defaults, so there is no threshold factorial to plot.
#
# Every number comes from comparison.tsv and nowhere else. Labelling an Unassigner column by tau
# alone ("un_res_0.9865") destroys the rate and rule-out dimensions, and two cells at different
# operating points then carry one label. Here the panel label is the configuration.
suppressMessages({library(ggplot2); library(dplyr); library(tidyr); library(readr)})

.a <- commandArgs(trailingOnly = FALSE); .sp <- sub("^--file=", "", .a[grep("^--file=", .a)])
ROOT <- normalizePath(file.path(dirname(.sp), "..", ".."))
CL   <- file.path(ROOT, "outputs", "classifier")
d    <- read_tsv(file.path(CL, "b4", "comparison.tsv"), show_col_types = FALSE)
OUT  <- file.path(CL, "b4"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

LEVELS <- c("full_length", "V1-V2", "V1-V3", "V3", "V3-V4", "V3-V5", "V4", "V4-V5", "V5-V6", "V6")

# Short panel labels. The whole invocation lives in comparison.tsv's config column and in the
# caption; these exist only because a facet strip cannot hold a command line.
short <- function(method, config) {
  ifelse(method == "UNASSIGNER" & grepl("soft_threshold", config), "Unassigner soft (0.991)",
  ifelse(method == "UNASSIGNER",                                   "Unassigner hard (0.975)",
  ifelse(method == "DADA2",  "DADA2 assignSpecies",
                             "IDTAXA threshold=60")))
}
d <- d %>% mutate(panel = short(method, config),
                  level = factor(level, levels = LEVELS),
                  value = as.numeric(value))
ord <- c("Unassigner hard (0.975)", "Unassigner soft (0.991)", "DADA2 assignSpecies", "IDTAXA threshold=60")
d$panel <- factor(d$panel, levels = ord)

## ---- resolution -------------------------------------------------------------------------
# Four exhaustive outcomes per query, summing to 1. "called one but wrong" is required, because IDTAXA
# returns a single label, so it is never ambiguous, and without this category its error rate falls
# into no bar at all, which stops IDTAXA's bars at 82% and silently hides the missing 18%, making
# the weaker method look flawless.
res <- d %>% filter(axis == "resolution",
                    metric %in% c("resolution_correct_singleton", "called_one_but_wrong",
                                  "ambiguous_2plus", "no_call")) %>%
  mutate(category = recode(metric,
                           resolution_correct_singleton = "resolved (exactly 1, correct)",
                           called_one_but_wrong         = "called 1, wrong species",
                           ambiguous_2plus              = "ambiguous (>=2 species)",
                           no_call                      = "no call (0 species)"),
         category = factor(category, levels = c("no call (0 species)",
                                                "called 1, wrong species",
                                                "ambiguous (>=2 species)",
                                                "resolved (exactly 1, correct)")))
n_res <- res %>% group_by(level) %>% summarise(n = max(n), .groups = "drop")

p1 <- ggplot(res, aes(panel, value, fill = category)) +
  geom_col() + facet_wrap(~level, ncol = 5) +
  scale_fill_manual(values = c("no call (0 species)" = "#999999",
                               "called 1, wrong species" = "#D55E00",
                               "ambiguous (>=2 species)" = "#56B4E9",
                               "resolved (exactly 1, correct)" = "#0072B2")) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = "proportion of type-strain queries", fill = NULL,
       title = "Resolution: can the method name exactly one, correct species?",
       subtitle = paste0("Each method at its publisher's documented defaults. n per level is the ",
                         "ACGT-only subset common to all methods (", min(n_res$n), "-", max(n_res$n), ").\n",
                         "The queries are the reference, so this is each method's upper bound, and it ",
                         "flatters them differently: DADA2 exact-matches a type strain to itself and ",
                         "so CANNOT mis-call here (its 0% error is structural, not a general claim), ",
                         "while IDTAXA was trained on these same sequences, making its error a ",
                         "RESUBSTITUTION error.\nIDTAXA returns one label and never declines, so it ",
                         "cannot be ambiguous; where a region cannot discriminate, DADA2 reports the ",
                         "compatible set and IDTAXA names a species anyway.")) +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "top")
ggsave(file.path(OUT, "fig_resolution.png"), p1, width = 13, height = 7.5, dpi = 200)

## ---- novelty ----------------------------------------------------------------------------
# A conspecific is a known species, so all four outcomes are failures except "assigned, correct".
#
# Plotting false_novelty alone inverts the conclusion. At V4, IDTAXA has a lower false-novelty
# rate than DADA2 (10.7% vs 13.1%) - and reaches it by confidently MISASSIGNING 76.1% of known
# organisms rather than declining, against DADA2's 0.67%. A method that never abstains
# always posts a low false-novelty rate. The metric is meaningless without misassignment beside it.
fn <- d %>% filter(axis == "falsenovelty",
                   metric %in% c("false_novelty", "assigned_correct_singleton",
                                 "misassigned_singleton", "ambiguous_2plus")) %>%
  mutate(category = recode(metric,
                           assigned_correct_singleton = "assigned, correct",
                           ambiguous_2plus            = "ambiguous (>=2 species)",
                           misassigned_singleton      = "MISASSIGNED (wrong species)",
                           false_novelty              = "called NOVEL (0 species)"),
         category = factor(category, levels = c("called NOVEL (0 species)",
                                                "MISASSIGNED (wrong species)",
                                                "ambiguous (>=2 species)",
                                                "assigned, correct")))
p2 <- ggplot(fn, aes(panel, value, fill = category)) +
  geom_col() + facet_wrap(~level, ncol = 5) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = c("called NOVEL (0 species)"    = "#999999",
                               "MISASSIGNED (wrong species)" = "#D55E00",
                               "ambiguous (>=2 species)"     = "#56B4E9",
                               "assigned, correct"           = "#0072B2")) +
  labs(x = NULL, y = "proportion of conspecific queries", fill = NULL,
       title = "Novelty: what happens to a described organism that is not the type strain?",
       subtitle = paste0("Queries are ", max(fn$n), " conspecific 16S sequences (ANI >= 95 to a type ",
                         "strain), so every one belongs to a named species and every outcome except ",
                         "'assigned, correct' is an error.\nUnlike the resolution panel, these are ",
                         "not in the reference. Grey = called novel; orange = named the wrong ",
                         "species.")) +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "top")
ggsave(file.path(OUT, "fig_false_novelty.png"), p2, width = 13, height = 7.5, dpi = 200)

cat(sprintf("wrote %s\n", file.path(OUT, "fig_resolution.png")))
cat(sprintf("wrote %s\n", file.path(OUT, "fig_false_novelty.png")))

# Nothing may reach a figure that is not in the table.
stopifnot(nrow(res) > 0, nrow(fn) > 0)
cat("FIGURES_EXIT=0\n")
