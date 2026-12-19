# LactoTypeDB v1.1.0: the version in the published article

**This folder is a record of the article and is not updated. For the current database go to the
[front page](../README.md).**

| | |
|---|---|
| Article | Oliphant SA, Gardner JM, Jiranek V, Sumby KM. LactoTypeDB: a regenerable type-strain 16S rRNA gene reference for species-level identification of the *Lactobacillaceae* in foods. *International Journal of Food Microbiology* 466 (2027) 112192. [10.1016/j.ijfoodmicro.2026.112192](https://doi.org/10.1016/j.ijfoodmicro.2026.112192) |
| LPSN, NCBI and INSDC data accessed | **11 July 2026** |
| Released | 31 October 2026 |
| Complete copy | [tag v1.1.0](https://github.com/solipha/lactotypedb/tree/v1.1.0) and Zenodo [10.5281/zenodo.23830750](https://doi.org/10.5281/zenodo.23830750) |

Every file in the first four folders below, and [`CHANGELOG.md`](CHANGELOG.md), is the file of tag v1.1.0, byte for byte.
[`COPYING.GPL-2.0.txt`](COPYING.GPL-2.0.txt) is the licence of the patches in `workflow/patches/`.

| Folder | What it holds | Where it is in tag v1.1.0 |
|---|---|---|
| [`database/`](database/) | the database the article describes: 460 sequences, 434 of 441 species | `outputs/v1.1.0/` |
| [`source_data_2026-07-11/`](source_data_2026-07-11/) | the LPSN, NCBI and INSDC data it was built from | `data/inputs/frozen/2026-07-11/` |
| [`workflow/`](workflow/) | the scripts of the article's genome search, its benchmark and scoring, its comparisons with the Living Tree Project, DADA2 and IDTAXA, its sensitivity analyses, and its two food studies (`case_food/`, `case_parente/`) | `workflow/` |
| [`validation/`](validation/) | the sequences and results of the sensitivity analysis of the 107 type genomes whose first search did not run | `outputs/classifier/validation/` |
| [`table_S10/`](table_S10/README.md) | the scoring table of the article as Table S10 prints it. 36 of its 220 rows differ from the table deposited with v1.1.0 | not in the tag |

## To repeat an analysis of the article

Use the tag, where these scripts stand beside the code and the references they read:

```bash
git clone --branch v1.1.0 https://github.com/solipha/lactotypedb.git lactotypedb_article
```

The instructions are in the `README.md` and `workflow/README.md` of that copy. The scripts are kept here to
be read, and do not run from this folder.
