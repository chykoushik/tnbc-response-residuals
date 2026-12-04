# TNBC Response Residuals

A composition-aware longitudinal transcriptomic analysis of early treatment responses in triple-negative breast cancer using NeoTRIP and complementary public datasets.

## Study concept

Observed early molecular response is decomposed into an expected component predicted from pretreatment state and a patient-specific residual component. Residuals are generated using patient-level cross-fitting without pathological complete response (pCR) information.

The analysis examines whether residual molecular responses provide biological or clinical information beyond conventional baseline-adjusted expression changes, cellular composition and proliferation.

## Primary dataset

GSE319641 (NeoTRIP) comprises 401 RNA-seq samples from 251 patients, including 150 verified baseline-D1C2 pairs. Among the paired patients, 63 achieved pCR and 87 had residual disease.

## Analysis

- Sample reconstruction and quality control
- InstaPrism cellular composition estimation
- Rank-based pathway scoring using singscore
- Six prespecified Hallmark pathways
- Exploratory analysis of all 50 Hallmark pathways
- Cross-fitted ridge expected-response models
- Composition-adjusted clinical association models
- Conventional baseline-adjusted expression comparisons
- Model-based compartment expression estimation
- Composition and expression profile decomposition
- Sensitivity and negative-control analyses
- Patient-level bootstrap and conditional null analyses
- Statistical power and simulation studies
- Treatment interaction analysis
- Nested cross-validated prediction
- Meiotic, homologous recombination and cohesin gene expression analysis
- Descriptive external and single-cell comparisons

## Candidate gene programs

Three exploratory transcriptional programs were examined.

**Meiotic and cohesin**

HORMAD1, HORMAD2, STAG3, REC8, SMC1B, SYCP2, SYCP3, MSH4 and MSH5.

**Homologous recombination and DNA damage response**

BRCA1, BRCA2, PALB2, RAD51, RAD51B, RAD51C, RAD51D, BRIP1, ATM and CHEK2.

**Somatic cohesin**

STAG2, RAD21 and SMC1A.

Of the 22 candidate genes, 21 met the expression eligibility criteria. HORMAD2 was excluded from the NeoTRIP composite score.

These programs represent transcriptional measurements rather than validated indicators of meiotic activity, homologous recombination deficiency or cohesin function.

## Main findings

No pathway passed the prespecified multiplicity-corrected confirmatory threshold. Interferon gamma and apoptosis showed hypothesis-generating residual associations that were sensitive to covariate adjustment.

Hypoxia showed a positive association with pCR opposite to the prespecified direction, but did not remain significant after multiple testing correction.

Composition adjustment materially affected several associations. Exploratory analysis of all 50 Hallmark pathways identified no significant associations after false discovery rate correction.

All three candidate gene programs showed significant decreases in relative expression scores during early treatment. These changes were associated with proliferation-related transcriptional changes. No candidate gene or composite program demonstrated a significant association with pCR after multiple testing correction.

Simulation analyses showed that residualisation can improve recovery of latent molecular responses under certain conditions, but did not establish a consistent advantage over conventional baseline-adjusted clinical association models.

Residual features and candidate gene programs did not provide consistent incremental pCR prediction.

## External and single-cell analyses

GSE263995 and BioKey were used for descriptive assessment of compartment-specific expression and longitudinal transcriptional changes.

GSE122630 (Edinburgh NEO) was used for descriptive longitudinal expression comparisons. Formal residual model transportability was not performed because the prespecified eligibility and input compatibility requirements were not satisfied.

The longitudinal changes observed in the three candidate gene programs in NeoTRIP were not reproduced in Edinburgh NEO.

Single-cell analyses were limited by sparse gene expression, compartment coverage and small numbers of paired patients. These analyses do not establish malignant-cell-specific meiotic activity or independent clinical validation.

## Repository structure

- `R/`: reusable analysis functions
- `scripts/`: scientific analysis and data preparation scripts
- `config/`: analysis configuration
- `metadata/`: dataset provenance, scientific specifications and checksums
- `results/`: numerical and statistical outputs
- `tables/`: scientific tables
- `figures/`: scientific figures
- `logs/`: execution records and software versions

## Reproducibility

The R environment is captured in `renv.lock`.

Raw expression datasets, large intermediate objects and fitted models are not stored in Git. Dataset provenance and checksums are recorded in `metadata/data_inventory.tsv`.

Scientific specifications, analysis scripts and numerical results are provided in the repository.

Expected-response models use patient-level cross-fitting. Prediction analyses use nested cross-validation with training-specific preprocessing and model fitting.

Simulation analyses using standardized expression estimate scaling parameters separately within the corresponding training splits.

Reproduction requires the specified MSigDB release, external expression datasets and locally generated single-cell and InstaPrism objects. Complete computational reproduction from a clean repository clone has not been independently verified.

## Data availability

The primary analysis uses publicly available NeoTRIP expression and clinical data.

- [GSE319641](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE319641): NeoTRIP longitudinal bulk RNA-seq
- [GSE263995](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE263995): longitudinal single-cell RNA-seq
- [GSE122630](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122630): Edinburgh NEO longitudinal expression data
- BioKey: complementary longitudinal single-cell expression data, subject to the applicable data access and redistribution terms

Additional datasets were assessed for external validation and spatial expression analysis. Datasets without compatible longitudinal measurements, clinical outcomes or sufficient gene coverage were not used for formal validation.

## License

A license has not yet been selected. Third-party datasets and reference resources remain subject to their respective licenses and data access terms.
