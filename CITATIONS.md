# Citing LactoTypeDB

If you use the database or its build, please cite the article and the software archive (section 1). If your
work depends on the tools, reference data and published methods behind it, please credit those too (sections 2 to 4).

[`CITATION.cff`](CITATION.cff) holds the citation for reference managers, and GitHub shows it as the "Cite this
repository" button. [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md) has the licences.

This page names what the current build and the amplicon workflow use. What the article's own analyses used is cited in
the article and in `CITATIONS.md` of [tag v1.1.0](https://github.com/solipha/lactotypedb/blob/v1.1.0/CITATIONS.md).

## 1. LactoTypeDB

**Article**

> Oliphant SA, Gardner JM, Jiranek V, Sumby KM. LactoTypeDB: a regenerable type-strain 16S rRNA gene
> reference for species-level identification of the *Lactobacillaceae* in foods. *International Journal
> of Food Microbiology* 466 (2027) 112192. [10.1016/j.ijfoodmicro.2026.112192](https://doi.org/10.1016/j.ijfoodmicro.2026.112192)

The article describes and scores release v1.1.0.

**Software and database archive**

> Oliphant SA, Gardner JM, Jiranek V, Sumby KM. LactoTypeDB: a type-strain 16S rRNA reference
> database for the family *Lactobacillaceae*, version v1.2.0. Zenodo.
> [10.5281/zenodo.25327210](https://doi.org/10.5281/zenodo.25327210).

That DOI leads to this version alone. Release v1.1.0, the release of the article, has the DOI
[10.5281/zenodo.23830750](https://doi.org/10.5281/zenodo.23830750). Release v1.0.0
(DOI [10.5281/zenodo.20673517](https://doi.org/10.5281/zenodo.20673517)) is deprecated. The DOI
[10.5281/zenodo.20673516](https://doi.org/10.5281/zenodo.20673516) leads to whichever version is latest. Cite the
version you used.

## 2. Software

[`environment.yml`](environment.yml), [`workflow/env/environment.yml`](workflow/env/environment.yml) and `src/version.py`
pin the versions, and each tool's version is checked before it runs.

- **DADA2** (amplicon workflow step 1, family and genus call) — Callahan BJ, McMurdie PJ,
  Rosen MJ, Han AW, Johnson AJA, Holmes SP. DADA2: high-resolution sample inference from Illumina
  amplicon data. *Nat Methods.* 2016;13:581-583. https://doi.org/10.1038/nmeth.3869
- **Unassigner** (amplicon workflow step 2, species rule-out) — Tanes C, Tu V, Daniel S,
  Bittinger K. Unassigning bacterial species for microbiome studies. *mSystems.* 2024;9:e00515-24.
  https://doi.org/10.1128/msystems.00515-24
- **VSEARCH** (the identity of every 16S copy to the family, and the amplicon workflow's chimera screen and
  searches) — Rognes T, Flouri T, Nichols B, Quince C, Mahé F. VSEARCH: a versatile open source tool
  for metagenomics. *PeerJ.* 2016;4:e2584. https://doi.org/10.7717/peerj.2584
- **barrnap** (rRNA prediction where NCBI's annotation gives no complete copy) — Seemann T. barrnap: rapid ribosomal
  RNA prediction. https://github.com/tseemann/barrnap
- **Infernal** (covariance-model search, barrnap's backend) — Nawrocki EP, Eddy SR. Infernal
  1.1: 100-fold faster RNA homology searches. *Bioinformatics.* 2013;29:2933-2935.
  https://doi.org/10.1093/bioinformatics/btt509
- **Ribovore** (`ribotyper`, the test of each 16S copy in `src/operons.py`) — Schäffer AA, et al. Ribovore:
  ribosomal RNA sequence analysis for GenBank submissions and database curation. *BMC
  Bioinformatics.* 2021;22:400. https://doi.org/10.1186/s12859-021-04316-z
- **FastANI** (ANI between the type genomes) — Jain C, Rodriguez-R LM, Phillippy AM, Konstantinidis KT,
  Aluru S. High throughput ANI analysis of 90K prokaryotic genomes reveals clear species boundaries.
  *Nat Commun.* 2018;9:5114. https://doi.org/10.1038/s41467-018-07641-9
- **NCBI PGAP** (the annotation most 16S copies are taken from) — Tatusova T, et al. NCBI
  prokaryotic genome annotation pipeline. *Nucleic Acids Res.* 2016;44:6614-6624.
  https://doi.org/10.1093/nar/gkw569
- **NCBI Datasets** (assembly and CheckM values, live build only) — National Center for
  Biotechnology Information. https://www.ncbi.nlm.nih.gov/datasets/
- **Biopython** (sequence handling) — Cock PJA, et al. Biopython: freely available Python tools
  for computational molecular biology and bioinformatics. *Bioinformatics.* 2009;25:1422-1423.
  https://doi.org/10.1093/bioinformatics/btp163
- **lpsn** (Python client for LPSN, live build only) and **pandas** ask for no formal citation here.

## 3. Reference data and taxonomic standards

- **LPSN** (the names) — Freese HM, Meier-Kolthoff JP, Sardà Carbasse J, Afolayan AO,
  Göker M. TYGS and LPSN in 2025: a Global Core Biodata Resource for genome-based classification and
  nomenclature of prokaryotes within DSMZ Digital Diversity. *Nucleic Acids Res.* 2026;54:D884-D891.
  https://doi.org/10.1093/nar/gkaf1110. The earlier reference is Parte AC, Sardà Carbasse J, Meier-Kolthoff JP,
  Reimer LC, Göker M. List of Prokaryotic names with Standing in Nomenclature (LPSN) moves to the DSMZ.
  *Int J Syst Evol Microbiol.* 2020;70:5607-5612. https://doi.org/10.1099/ijsem.0.004332
- **The current genera of the family** — Zheng J, Wittouck S, Salvetti E, Franz CMAP, Harris HMB, Mattarelli P,
  O'Toole PW, Pot B, Vandamme P, Walter J, Watanabe K, Wuyts S, Felis GE, Gänzle MG, Lebeer S. A taxonomic note on the
  genus *Lactobacillus*: Description of 23 novel genera, emended description of the genus *Lactobacillus* Beijerinck
  1901, and union of *Lactobacillaceae* and *Leuconostocaceae*. *Int J Syst Evol Microbiol.*
  2020;70(4):2782-2858. https://doi.org/10.1099/ijsem.0.004107
- **SILVA SSU Ref NR99** (amplicon workflow step 1) — Quast C, Pruesse E,
  Yilmaz P, Gerken J, Schweer T, Yarza P, Peplies J, Glöckner FO. The SILVA ribosomal RNA gene
  database project: improved data processing and web-based tools. *Nucleic Acids Res.*
  2013;41:D590-D596. https://doi.org/10.1093/nar/gks1219
- **CheckM** (the completeness and contamination values NCBI reports) — Parks DH, Imelfort M, Skennerton CT,
  Hugenholtz P, Tyson GW. CheckM: assessing the quality of microbial genomes recovered from isolates, single cells,
  and metagenomes. *Genome Res.* 2015;25(7):1043-1055. https://doi.org/10.1101/gr.186072.114.
  The build does not run CheckM. It discards an assembly below 90% completeness or above 5% contamination and keeps one
  on either limit. The limits are this build's own. The column name `passes_mimag` is historical: MIMAG (Bowers RM,
  et al. *Nat Biotechnol.* 2017;35:725-731, https://doi.org/10.1038/nbt.3893) sets stricter limits, for another kind of
  genome.
- **Minimal standards for genome-based taxonomy** — Chun J, Oren A, Ventosa A,
  Christensen H, Arahal DR, da Costa MS, Rooney AP, Yi H, Xu XW, De Meyer S, Trujillo ME.
  Proposed minimal standards for the use of genome data for the taxonomy of prokaryotes. *Int J
  Syst Evol Microbiol.* 2018;68(1):461-466. https://doi.org/10.1099/ijsem.0.002516

## 4. Published methods and values the code applies

**Identity boundaries of the 16S rRNA gene**

- Family 86.5%, genus 94.5%, and 98.7% for the clustering of candidates (`src/version.py`, steps 3 and 4 of the
  workflow) — Yarza P, et al. Uniting the classification of cultured and uncultured bacteria and archaea using 16S
  rRNA gene sequences. *Nat Rev Microbiol.* 2014;12:635-645. https://doi.org/10.1038/nrmicro3330
- Species 98.65%, which corresponds to 95% ANI (step 4 of the workflow) — Kim M, Oh HS, Park SC, Chun J. Towards a
  taxonomic coherence between average nucleotide identity and 16S rRNA gene sequence similarity for species demarcation
  of prokaryotes. *Int J Syst Evol Microbiol.* 2014;64:346-351. https://doi.org/10.1099/ijs.0.059774-0
- 95% ANI for the same species (the set of further genomes, `workflow/build_conspecifics.py`) — Goris J, Konstantinidis
  KT, Klappenbach JA, Coenye T, Vandamme P, Tiedje JM. DNA-DNA hybridization values and their relationship to
  whole-genome sequence similarities. *Int J Syst Evol Microbiol.* 2007;57:81-91. https://doi.org/10.1099/ijs.0.64483-0,
  with Kim et al. 2014 and Jain et al. 2018.

**Primers of the nine amplicon regions** (`src/primers.tsv`). Each is matched to its source on the sequence, because
`341F` and `515F` each name two sequences.

- 8F, 518R, the 341F without degenerate bases, 515F, R926, U789F, U1068R, 967F and 1046R — Sun DL, Jiang X, Wu QL, Zhou
  NY. Intragenomic heterogeneity of 16S rRNA genes causes overestimation of prokaryotic diversity.
  *Appl Environ Microbiol.* 2013;79(19):5962-5969. https://doi.org/10.1128/AEM.01282-13
- The degenerate 341F and 805R (V3-V4) — Herlemann DPR, Labrenz M, Jürgens K, Bertilsson S,
  Waniek JJ, Andersson AF. Transitions in bacterial communities along the 2000 km salinity
  gradient of the Baltic Sea. *ISME J.* 2011;5:1571-1579. https://doi.org/10.1038/ismej.2011.41, recommended by
  Klindworth A, Pruesse E, Schweer T, Peplies J, Quast C, Horn M, Glöckner FO. Evaluation
  of general 16S ribosomal RNA gene PCR primers for classical and next-generation
  sequencing-based diversity studies. *Nucleic Acids Res.* 2013;41(1):e1. https://doi.org/10.1093/nar/gks808
- The V4 pair — Kozich JJ, Westcott SL, Baxter NT, Highlander SK, Schloss PD. Development of a dual-index
  sequencing strategy and curation pipeline for analyzing amplicon sequence data on the MiSeq
  Illumina sequencing platform. *Appl Environ Microbiol.* 2013;79(17):5112-5120.
  https://doi.org/10.1128/AEM.01043-13, as printed in Edgar RC. Updating the 97% identity threshold for 16S
  ribosomal RNA OTUs. *Bioinformatics.* 2018;34(14):2371-2375. https://doi.org/10.1093/bioinformatics/bty113
- The reverse primer of V1-V2 — Tanes et al. 2024 (section 2), p.10.

**Algorithms**

- The classifier that `dada2::assignTaxonomy` runs — Wang Q, Garrity GM, Tiedje JM, Cole JR. Naive Bayesian classifier
  for rapid assignment of rRNA sequences into the new bacterial taxonomy. *Appl Environ Microbiol.*
  2007;73(16):5261-5267. https://doi.org/10.1128/AEM.00062-07
- The chimera test that `vsearch --uchime_denovo` runs — Edgar RC, Haas BJ, Clemente JC, Quince C, Knight R. UCHIME
  improves sensitivity and speed of chimera detection. *Bioinformatics.* 2011;27(16):2194-2200.
  https://doi.org/10.1093/bioinformatics/btr381
- Keeping and reporting a sequence that fits no reference (step 4) — Rideout JR, et al. Subsampled open-reference
  clustering creates consistent, comprehensive OTU definitions and scales to billions of sequences. *PeerJ.*
  2014;2:e545. https://doi.org/10.7717/peerj.545
