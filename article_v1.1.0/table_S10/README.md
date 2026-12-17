# Table S10 of the article: the scoring table as printed

`lactotypedb-v1.1.0-scoring-table-corrected.tsv` holds the 220 cells of the article's benchmark with the values that Table S10 prints. It
takes the place of the scoring table deposited with v1.1.0, which has other values in 36 of the 220 rows. `changed_rows.tsv`, in this folder
of the repository and of the source archive, lists these rows with the counts of both. `README_SCORING_TABLE.md` in the Zenodo record of v1.1.0 describes the columns.

- **21 rows of LTP+ 02_2026.** That release of LTP+ labels many records with a strain after the species, such as *Oenococcus oeni* DSM 20252 =
  AWRIB129. The scoring script (`workflow/unified_score.py`, through `species_rank.py`) dropped only what follows "subsp.", and so took such
  a label for a species of its own. Right calls counted as wrong. At full length the published LTP+ misassigns 22 of the 9,952 non-type
  sequences, where the first table gave 227. The names are now cut to genus and epithet.
- **15 rows of LTP 08_2023 with LactoTypeDB substituted.** They had been run against an earlier build of that reference, which still held 61
  records of the family from LTP. The largest change is 50 of 9,913 sequences, from ambiguous to resolved (DADA2 at V4).

No number in the main text, the figures or Table 1 of the article rests on a changed value. The script scores the benchmark. It is no part
of the database or of the amplicon workflow, and no name in either carries a strain.
