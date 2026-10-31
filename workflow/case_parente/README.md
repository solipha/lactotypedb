# Worked example: the published food record at family scope

Parente et al. 2023 flagged a possible novel lineage among the rare *Lactobacillaceae* genera of
FoodMicrobionet. This re-examines those variants against LactoTypeDB, and then repeats the
measurement across every variant FoodMicrobionet assigns to the family.

The code ships here. The derived tables do not, because they are regenerable from it. Each script
below states its own arguments in its header.

## The study

| | |
|---|---|
| citation | Parente E, Zotta T, Giavalisco M, Ricciardi A. 2023. Metataxonomic insights in the distribution of Lactobacillaceae in foods and food environments. Int J Food Microbiol 391-393:110124. https://doi.org/10.1016/j.ijfoodmicro.2023.110124 |
| variant source | FoodMicrobionet mindata release (https://doi.org/10.5281/zenodo.18590893), described by Parente E, Zotta T, Ricciardi A. 2022. FoodMicrobionet v4: a large, integrated, open and transparent database for food bacterial communities. Int J Food Microbiol 372:109696. https://doi.org/10.1016/j.ijfoodmicro.2022.109696 |
| regions | V1-V3 and V3-V4, the two their variant-level and ecological analyses used |
| the flagged case | the V3-V4 variants they flagged as a possibly unknown species, under SILVA v138.1's genus label *Holzapfelia* (correct name *Holzapfeliella*) |

## Inputs you supply

- FoodMicrobionet's mindata phyloseq objects, a Zenodo download from
  [ep142/FoodMicrobionet](https://github.com/ep142/FoodMicrobionet)
- FoodMicrobionet's Studies table, as .xlsx
- SILVA SSU Ref NR99 v138.2 as a DADA2 training set
- the workflow environment, from `bash workflow/env/build_env.sh`. `LTDB_ENV_BIN` overrides where
  the shell scripts look for it

The genus label the selection reads is FoodMicrobionet's own, from SILVA v138.1, which is the
release Parente et al. classified against. It selects the queries and assigns nothing. Step 1
re-assigns them against v138.2.

## Order

    Rscript extract_asvs.R <mindata_dir> <out_tsv> rare_genera  # their selection, applied as theirs
    python  select_queries.py <asvs_tsv> <studies_xlsx> <out_dir>
    Rscript step1_family_genus.R <queries.fasta> <silva_trainset.fa.gz> <out.tsv>
    python  prepare_step2.py <step1_tsv> <occurrences_tsv> <queries_fasta> <out_dir>
    bash    run_step2.sh                                        # species rule-out, rare genera
    python  extract_rrn_copies.py <operons_csv> <genomes_dir> <out_fasta>
    bash    run_cascade.sh <empty_set_fasta> <out_dir>          # the artefact cascade
    python  summarise.py <step1_joined_tsv> <step2_compatible_sets_tsv> <out_dir>

`run_step2_family.sh` and `run_step2_family_oriented.sh` are the same rule-out over every
family-assigned variant rather than the three rare genera. The oriented variant classifies the
reverse-complement-corrected query set.

`probe_vsearch.py` is a measurement rather than a step. It runs Unassigner's own search directly,
to read the alignment rows the patched `HitExtender` accepts.

## What it reports

`summarise.py` writes the case in three of the four mutually exclusive outcomes, resolved,
ambiguous and no call, with the family-scope totals beside them. The fourth, misassigned, is
unscorable here, because these are environmental variants with no known true species, which is the
point of the example.

## Where this differs from `case_food/`

`case_food/` runs the shipped four-step entry point on one study end to end.
This case reproduces the scope of the study it re-examines, so it applies that study's own region
filter and genus filter before step 1, and it drives the stages script by script rather than
through `classify_amplicons.sh`.
