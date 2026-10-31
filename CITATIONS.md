# Citing LactoTypeDB

If you use the LactoTypeDB database or its build pipeline, please cite the article and the
software archive (section 1). If your work depends on results produced by the underlying tools,
standards and published methods, please also credit those (sections 2 to 4).

A machine-readable citation is in [`CITATION.cff`](CITATION.cff), which GitHub renders as the
"Cite this repository" button. For licence and redistribution status, see
[`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md).

**Scope: tools and methods this repository uses, and nothing else.** A citation belongs here only if
the database build, the amplicon workflow or the supplementary analyses under
`workflow/case_food/bin/` invoke the tool or apply the method, traceable to a line of code. Software
is in section 2, reference data and taxonomic standards in section 3, and published methods and
values the code applies in section 4. Background literature on *Lactobacillaceae* taxonomy and
comparisons against other databases are out of scope and live with the article. Two further sets are
deliberately out of scope here and cited where they are used: the published studies the worked
examples re-analyse, in `workflow/case_food/README.md` and `workflow/case_parente/README.md`, and
the alternative methods and references the method comparison scores against, in the scripts under
`workflow/` that run it.

---

## 1. LactoTypeDB (this work)

**Article**

> Oliphant SA, Gardner JM, Jiranek V, Sumby KM. LactoTypeDB: a type-strain 16S rRNA reference
> database for the family *Lactobacillaceae*. *Preprint* (2026).

**Software and database archive**

> Oliphant SA, Gardner JM, Jiranek V, Sumby KM. LactoTypeDB: a type-strain 16S rRNA reference
> database for the family *Lactobacillaceae*, version v1.1.0. Zenodo.
> DOI: the version DOI of v1.1.0, given in [`CITATION.cff`](CITATION.cff).

**Note.** That DOI is the version DOI of v1.1.0 and resolves to this archive alone. Release v1.1.0
supersedes v1.0.0 (DOI [10.5281/zenodo.20673517](https://doi.org/10.5281/zenodo.20673517)), which is
deprecated. Zenodo also mints an all-versions DOI,
[10.5281/zenodo.20673516](https://doi.org/10.5281/zenodo.20673516), which resolves to whichever
version is latest. Cite the version DOI where the exact archive matters, which is every case in
which a result is reproduced. The article reference is filled in at acceptance. See
[`ZENODO_MANIFEST.md`](ZENODO_MANIFEST.md).

---

## 2. Third-party software

Versions are pinned in [`environment.yml`](environment.yml) and defined once in
`src/version.py`. The build version-checks each tool at the point of use and refuses to run
under any other version.

- **DADA2** (amplicon workflow step 1, family and genus call) — Callahan BJ, McMurdie PJ,
  Rosen MJ, Han AW, Johnson AJA, Holmes SP. DADA2: high-resolution sample inference from Illumina
  amplicon data. *Nat Methods.* 2016;13:581-583. https://doi.org/10.1038/nmeth.3869
- **Unassigner** (amplicon workflow step 2, species rule-out) — Tanes C, Tu V, Daniel S,
  Bittinger K. Unassigning bacterial species for microbiome studies. *mSystems.* 2024;9:e00515-24.
  https://doi.org/10.1128/msystems.00515-24
  Run from a patched checkout, whose bytes `workflow/env/tool_bytes.tsv` pins. The patch guards
  against a vsearch regression fixed upstream before the version this build pins, and returns the
  same table as the pristine build there, which `validation/guard_unassigner_patch_inert.py`
  measures. Cite the version; `THIRD_PARTY_LICENSES.md` gives the patch's licence position.
- **stackebrandtcurves** (the genome-to-genome campaign the conspecific set is selected
  from, in `build_conspecifics.py`) — Bittinger K. stackebrandtcurves.
  https://github.com/kylebittinger/stackebrandtcurves
  It publishes no release, so a citation quotes the commit: `7f34e19`, run patched.
- **parasail** (the semiglobal realignment the patched `unassigner/align.py` performs on every hit
  whose vsearch rows fail validation) — Daily J. Parasail: SIMD C library for global, semi-global,
  and local pairwise sequence alignments. *BMC Bioinformatics.* 2016;17:81.
  https://doi.org/10.1186/s12859-016-0930-z
- **VSEARCH** (family-coherence identities, and the amplicon workflow's step 3 chimera screen and
  searches) — Rognes T, Flouri T, Nichols B, Quince C, Mahé F. VSEARCH: a versatile open source tool
  for metagenomics. *PeerJ.* 2016;4:e2584. https://doi.org/10.7717/peerj.2584
- **barrnap** (rRNA prediction, 16S extraction fallback) — Seemann T. barrnap: rapid ribosomal
  RNA prediction. https://github.com/tseemann/barrnap
- **Infernal** (covariance-model search, barrnap's backend) — Nawrocki EP, Eddy SR. Infernal
  1.1: 100-fold faster RNA homology searches. *Bioinformatics.* 2013;29:2933-2935.
  https://doi.org/10.1093/bioinformatics/btt509
- **Ribovore** (`ribotyper`; 16S structural QC, whose per-copy PASS/FAIL is one of the
  copy-eligibility conditions in `src/operons.py`) — Schäffer AA, et al. Ribovore:
  ribosomal RNA sequence analysis for GenBank submissions and database curation. *BMC
  Bioinformatics.* 2021;22:400. https://doi.org/10.1186/s12859-021-04316-z
- **FastANI** (ANI coherence of the type genomes of each type strain, and the ANI of the
  unsearched-seed sensitivity analysis) — Jain C, Rodriguez-R LM, Phillippy AM, Konstantinidis KT,
  Aluru S. High throughput ANI analysis of 90K prokaryotic genomes reveals clear species boundaries.
  *Nat Commun.* 2018;9:5114. https://doi.org/10.1038/s41467-018-07641-9
- **NCBI PGAP** (primary 16S extraction from RefSeq annotation) — Tatusova T, et al. NCBI
  prokaryotic genome annotation pipeline. *Nucleic Acids Res.* 2016;44:6614-6624.
  https://doi.org/10.1093/nar/gkw569
- **NCBI Datasets** (assembly and CheckM acquisition, live pull only) — National Center for
  Biotechnology Information. https://www.ncbi.nlm.nih.gov/datasets/
- **Biopython** (sequence handling) — Cock PJA, et al. Biopython: freely available Python tools
  for computational molecular biology and bioinformatics. *Bioinformatics.* 2009;25:1422-1423.
  https://doi.org/10.1093/bioinformatics/btp163
- **lpsn** (LPSN API client, live pull only) — Python client for the LPSN API (PyPI: `lpsn`).
  Distinct from the LPSN nomenclatural database content, cited in section 3.
- **pandas** (tabular processing) — no formal citation is asserted here. See the project's own
  citation guidance.

---

## 3. Reference data, services and taxonomic standards

- **SILVA SSU Ref NR99** (amplicon workflow step 1 training set, and the records
  `workflow/case_food/bin/chimera_crosscheck_silva.py` searches) — Quast C, Pruesse E,
  Yilmaz P, Gerken J, Schweer T, Yarza P, Peplies J, Glöckner FO. The SILVA ribosomal RNA gene
  database project: improved data processing and web-based tools. *Nucleic Acids Res.*
  2013;41:D590-D596. https://doi.org/10.1093/nar/gks1219
- **LPSN** (nomenclatural authority) — Parte AC, Sardà Carbasse J, Meier-Kolthoff JP, Reimer LC,
  Göker M. List of Prokaryotic names with Standing in Nomenclature (LPSN) moves to the DSMZ.
  *Int J Syst Evol Microbiol.* 2020;70:5607-5612. https://doi.org/10.1099/ijsem.0.004332
- **CheckM** (the completeness and contamination values NCBI reports, on which an assembly is
  discarded) — Parks DH, Imelfort M, Skennerton CT, Hugenholtz P, Tyson GW. CheckM: assessing the
  quality of microbial genomes recovered from isolates, single cells, and metagenomes. *Genome
  Res.* 2015;25(7):1043-1055. https://doi.org/10.1101/gr.186072.114
  The values are read from NCBI Datasets (CheckM v1). This build does not run CheckM.
  An assembly is discarded where completeness is below 90% or contamination above 5%, so an
  assembly on either threshold is kept. The thresholds are not cited to a standard. They are stated
  here as what the build does.
- **MIMAG** — **not an authority over this build, and not cited by the article.** The
  identifiers `MIMAG_MIN_COMPLETENESS`, `MIMAG_MAX_CONTAMINATION`, `passes_mimag` and the
  deposited column of that name are historical. They are code identifiers, kept unrenamed because
  renaming a deposited column would move every checksum in `RUN.json`. MIMAG
  itself sets **strict** `>90%` / `<5%` thresholds, is scoped to metagenome-assembled and
  single-amplified genomes rather than isolate assemblies, and additionally requires the rRNA
  genes and a minimum tRNA complement, none of which this build checks. One candidate,
  `GCF_965136155.1` (*Levilactobacillus brevis*), sits at exactly 5.00% contamination and is
  admitted here but would fail MIMAG. Reference retained only to identify what the identifiers
  allude to: Bowers RM, et al. Minimum information about a single amplified genome (MISAG) and a
  metagenome-assembled genome (MIMAG) of bacteria and archaea. *Nat Biotechnol.*
  2017;35:725-731. https://doi.org/10.1038/nbt.3893
- **Minimal standards for genome-based prokaryote taxonomy** — Chun J, Oren A, Ventosa A,
  Christensen H, Arahal DR, da Costa MS, Rooney AP, Yi H, Xu X, De Meyer S, Trujillo ME.
  Proposed minimal standards for the use of genome data for the taxonomy of prokaryotes. *Int J
  Syst Evol Microbiol.* 2018;68(1):461-466. https://doi.org/10.1099/ijsem.0.002516
- **Family boundary, 86.5% 16S rRNA gene identity** — Yarza P, et al. Uniting the classification of
  cultured and uncultured bacteria and archaea using 16S rRNA gene sequences. *Nat Rev
  Microbiol.* 2014;12:635-645. https://doi.org/10.1038/nrmicro3330
  Defined once as `FAMILY_BOUNDARY` in `src/version.py`, quoting Table 1, and applied by
  `src/emit.py`, `src/qc_16s_coherence.py` and `workflow/classify_features_by_rank.py`.
- **Species boundary, 98.65% 16S rRNA gene identity, the 16S identity corresponding to 95% ANI** —
  Kim M, Oh HS, Park SC, Chun J. Towards a taxonomic coherence between average nucleotide identity
  and 16S rRNA gene sequence similarity for species demarcation of prokaryotes. *Int J Syst Evol
  Microbiol.* 2014;64:346-351. https://doi.org/10.1099/ijs.0.059774-0

---

## 4. Published methods and values the code applies

Section 2 credits the programs this build runs. This section credits the published methods and
values it applies without running anyone's program: a primer sequence transcribed into a table, a
threshold imported into a constant, a taxonomy resolved against, a convention followed.

### Amplicon-region primers

`src/primers.tsv` is the one definition of the nine regions, read by `src/fallback.py` and by
`workflow/extract_region.py`. Each primer is matched to its source **on the sequence, not on the
name**: `341F` denotes two sequences and `515F` denotes two, and the names alone do not separate
them.

- **Sun et al. 2013**, Table 1 — 8F, 518R, the non-degenerate 341F, 515F, R926, U789F, U1068R,
  967F and 1046R, being both primers of five of the nine regions. Sun DL, Jiang X, Wu QL, Zhou NY.
  Intragenomic heterogeneity of 16S rRNA genes causes overestimation of prokaryotic diversity.
  *Appl Environ Microbiol.* 2013;79(19):5962-5969. https://doi.org/10.1128/AEM.01282-13
- **Herlemann et al. 2011** — the degenerate 341F (`CCTACGGGNGGCWGCAG`) and 805R, being the V3-V4
  pair and the forward primer of V3-V5. Herlemann DPR, Labrenz M, Jürgens K, Bertilsson S,
  Waniek JJ, Andersson AF. Transitions in bacterial communities along the 2000 km salinity
  gradient of the Baltic Sea. *ISME J.* 2011;5:1571-1579. https://doi.org/10.1038/ismej.2011.41
- **Klindworth et al. 2013** — the source of the primer nomenclature used in `primers.tsv`
  (S-D-Bact-0341-b-S-17 / S-D-Bact-0785-a-A-21). They evaluated the V3-V4 pair and recommended it
  for community surveys, and credit both of its sequences to Herlemann et al.; they designed no
  primers. Klindworth A, Pruesse E, Schweer T, Peplies J, Quast C, Horn M, Glöckner FO. Evaluation
  of general 16S ribosomal RNA gene PCR primers for classical and next-generation
  sequencing-based diversity studies. *Nucleic Acids Res.* 2013;41(1):e1.
  https://doi.org/10.1093/nar/gks808
- **Kozich et al. 2013**, as tabulated by **Edgar 2018** — the V4 pair, printed there as V4F and
  V4R. Kozich JJ, Westcott SL, Baxter NT, Highlander SK, Schloss PD. Development of a dual-index
  sequencing strategy and curation pipeline for analyzing amplicon sequence data on the MiSeq
  Illumina sequencing platform. *Appl Environ Microbiol.* 2013;79(17):5112-5120.
  https://doi.org/10.1128/AEM.01043-13 — Edgar RC. Updating the 97% identity threshold for 16S
  ribosomal RNA OTUs. *Bioinformatics.* 2018;34(14):2371-2375.
  https://doi.org/10.1093/bioinformatics/bty113
- **Tanes et al. 2024**, p.10 — the V1-V2 reverse primer, printed there as R228 for the same
  `trimragged` extraction this build's rule is matched to. Cited in full in section 2.

### Species groups 16S cannot separate

`workflow/clusters.tsv`, read by `workflow/novelty.py`. Each row names the source that reports the
group and the region at which it holds.

- **Huang et al. 2021** — the *Lactiplantibacillus plantarum* group. Huang CH, Chen CC, Lin YC,
  Chen CH, Lee AY, Liou JS, Gu CT, Huang L. The *mutL* gene as a genome-wide taxonomic marker for
  high resolution discrimination of *Lactiplantibacillus plantarum* and its closely related taxa.
  *Microorganisms.* 2021;9(8):1570. https://doi.org/10.3390/microorganisms9081570
- **Strube 2021** — *Lactobacillus gasseri* / *paragasseri*. Strube ML. RibDif: can individual
  species be differentiated by 16S sequencing? *Bioinform Adv.* 2021;1(1):vbab020.
  https://doi.org/10.1093/bioadv/vbab020
- **Olivier et al. 2023** — *Lacticaseibacillus casei* / *paracasei*, and *zeae* joining them at
  V3-V4 and at ITS alone. Olivier SA, Bull MK, Strube ML, Murphy R, Ross T, Bowman JP, Chapman B.
  Long-read MinION sequencing of 16S and 16S-ITS-23S rRNA genes provides species-level resolution
  of *Lactobacillaceae* in mixed communities. *Front Microbiol.* 2023;14:1290756.
  https://doi.org/10.3389/fmicb.2023.1290756
- **Holm et al. 2024** — *Lactobacillus crispatus* / *acidophilus* at V4. Holm JB, Gajer P,
  Ravel J. SpeciateIT and vSpeciateDB: novel, fast, and accurate per sequence 16S rRNA gene
  taxonomic classification of vaginal microbiota. *BMC Bioinformatics.* 2024;25:313.
  https://doi.org/10.1186/s12859-024-05930-3

### Taxonomy, boundaries and conventions

- **Zheng et al. 2020** (the taxonomy the species roster resolves against, in
  `workflow/build_canonical_species.py`) — the reclassification of *Lactobacillus* into 25 genera,
  23 of them novel, and the union of *Lactobacillaceae* and *Leuconostocaceae*. Zheng J, Wittouck
  S, Salvetti E, Franz CMAP, Harris HMB, Mattarelli P, O'Toole PW, Pot B, Vandamme P, Walter J,
  Watanabe K, Wuyts S, Felis GE, Gänzle MG, Lebeer S. *Int J Syst Evol Microbiol.*
  2020;70(4):2782-2858. https://doi.org/10.1099/ijsem.0.004107
- **Yarza et al. 2014** and **Kim et al. 2014** (the identity boundaries of amplicon workflow step
  4, `FAMILY_BOUNDARY` of `src/version.py`, read through `workflow/paths.py`, and `GENUS_BOUNDARY =
  94.5` and `SPECIES_BOUNDARY = 98.65` in `workflow/classify_features_by_rank.py`, and the step 3
  clustering threshold `CLUSTER_ID=0.987` in `workflow/pipeline/stage3_novelty.sh`) — the 86.5%
  family and 94.5% genus boundaries and the 98.7% species clustering threshold of Yarza et al., and
  the 98.65% species boundary of Kim et al. Both are cited in full in section 3.
- **Goris et al. 2007** (with Kim 2014 and Jain 2018, the origin of `ANI_SAME_SPECIES = 95.0` in
  `workflow/build_conspecifics.py`) — 70% DDH corresponds to 95% ANI. Goris J, Konstantinidis KT,
  Klappenbach JA, Coenye T, Vandamme P, Tiedje JM. DNA-DNA hybridization values and their
  relationship to whole-genome sequence similarities. *Int J Syst Evol Microbiol.* 2007;57:81-91.
  https://doi.org/10.1099/ijs.0.64483-0
- **Wang et al. 2007** (the classifier `dada2::assignTaxonomy` runs at amplicon workflow step 1) —
  Wang Q, Garrity GM, Tiedje JM, Cole JR. Naive Bayesian classifier for rapid assignment of rRNA
  sequences into the new bacterial taxonomy. *Appl Environ Microbiol.* 2007;73(16):5261-5267.
  https://doi.org/10.1128/AEM.00062-07
- **Rideout et al. 2014** (the open-reference convention `workflow/classify_features_by_rank.py`
  follows, in retaining and reporting a read that fails the reference rather than discarding it) —
  Rideout JR, et al. Subsampled open-reference clustering creates consistent, comprehensive OTU
  definitions and scales to billions of sequences. *PeerJ.* 2014;2:e545.
  https://doi.org/10.7717/peerj.545

### Chimera detection

- **Edgar et al. 2011** (the de novo chimera algorithm `vsearch --uchime_denovo` implements, run per
  sample by `workflow/pipeline/chimera_screen.py`; its reference mode, `vsearch --uchime_ref`, run
  against SILVA by `workflow/case_food/bin/chimera_crosscheck_silva.py`; and the simulated
  two-parent chimeras, each segment unique to one parent and with point substitutions added, that
  the planted controls of `chimera_calibration.py` and `chimera_crosscheck_silva.py` follow) — Edgar
  RC, Haas BJ, Clemente JC, Quince C, Knight R. UCHIME improves sensitivity and speed of chimera
  detection. *Bioinformatics.* 2011;27(16):2194-2200. https://doi.org/10.1093/bioinformatics/btr381
- **Haas et al. 2011** (simulated chimeras of two reference sequences joined at a single random
  breakpoint, the construction of the planted chimeras of `chimera_calibration.py` and
  `chimera_crosscheck_silva.py`) — Haas BJ, Gevers D, Earl AM, Feldgarden M, Ward DV, Giannoukos G,
  Ciulla D, Tabbaa D, Highlander SK, Sodergren E, Methé B, DeSantis TZ, The Human Microbiome
  Consortium, Petrosino JF, Knight R, Birren BW. Chimeric 16S rRNA sequence formation and detection
  in Sanger and 454-pyrosequenced PCR amplicons. *Genome Res.* 2011;21:494-504.
  https://doi.org/10.1101/gr.112730.110
- **Edgar 2016** (the UCHIME2 algorithm of `--uchime2_denovo` and `--uchime3_denovo`, scored but
  not used by `workflow/case_food/bin/chimera_calibration.py`) — Edgar RC. UCHIME2: improved chimera
  prediction for amplicon sequencing. *bioRxiv.* 2016. https://doi.org/10.1101/074252
- **Callahan et al. 2025** (dada2 v1.38.0, whose consensus test `isBimeraDenovoTable`, the test
  `removeBimeraDenovo(method = "consensus")` applies, is scored on the planted controls by
  `workflow/case_food/bin/chimera_calibration_dada2.R` and run across the study's samples by
  `chimera_tests_dada2.R`) — Callahan BJ, McMurdie PJ, Holmes SP. dada2, version 1.38.0.
  Bioconductor. 2025. https://doi.org/10.18129/B9.bioc.dada2 `candidates_by_chimera_test.py` sets
  the consensus test's 90% vote beside the majority vote of `chimera_screen.py`. Callahan et al.
  2016, cited in section 2, describes the per-sequence test `isBimeraDenovo` and not the consensus
  test.

### Measured against, not applied

Neither supplies a value this build uses. Each is the published comparison a measurement in this
repository is reported against, and is listed so the comparison can be checked.

- **Hackmann 2025** (`workflow/derive_family_bounds.py`) — pan-bacterial rank identity bands,
  including 80.1-94.1% for family and 90.1-99.0% for genus, as the 5th and 95th percentiles over
  19,556 type strains. Hackmann TJ. Setting new boundaries of 16S rRNA gene identity for
  prokaryotic taxonomy. *Int J Syst Evol Microbiol.* 2025;75(4):006747.
  https://doi.org/10.1099/ijsem.0.006747
- **Edgar 2018** (`workflow/novelty.py`) — the probability that a given rank is the lowest shared
  by a pair of V4 sequences, and its dependence on how the reference is sampled. Edgar RC.
  Accuracy of taxonomy prediction for 16S rRNA and fungal ITS sequences. *PeerJ.* 2018;6:e4652.
  https://doi.org/10.7717/peerj.4652
