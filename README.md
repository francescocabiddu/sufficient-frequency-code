# How much is enough? Processing efficiency reduces the repetitions needed for word learning

**Authors:** Gary Jones, Francesco Cabiddu and Caroline Rowland

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24987684.svg)](https://doi.org/10.5281/zenodo.24987684)

This repository contains the datasets, statistical analysis scripts and supplementary materials associated with the paper.

## 1. Repository contents

- **Excel files (`.xlsx`):** Input datasets used in the analyses.
- **R scripts (`.r`):** Data preparation, statistical analyses and figure generation.
- **`R/`:** Shared helper functions.
- **`renv.lock` and `renv/`:** R package dependency management for reproducibility.
- **`r_project.Rproj`:** RStudio project file.
- **`supplementary_materials_part1.docx`:** Supplementary Materials (Sections S1–S6; forthcoming).
- **`supplementary_materials_part2.Rmd`:** R Markdown source for the statistical Supplementary Materials.
- **`supplementary_materials_part2.docx`:** Rendered statistical Supplementary Materials (Sections S7–S12).
- **`references.bib`, `apa.csl` and `supplementary_reference.docx`:** Bibliography and formatting files used to generate the statistical Supplementary Materials.

## 2. Getting started

1. Clone this repository or download it as a ZIP file and extract it.
2. Open `r_project.Rproj` in RStudio.
3. Restore the required R packages by running `renv::restore()` in the R console.
4. Download and extract the accompanying analysis objects from Zenodo, as described below.

## 3. Saved analysis objects (Zenodo)

Due to their size, fitted statistical models, intermediate datasets and saved analysis outputs are archived separately on Zenodo.

**Zenodo archive (Version 1.0.0):** https://doi.org/10.5281/zenodo.24987362

Download `objects.zip` (3.6 GB) from Zenodo and extract it into the root directory of this project, so that the `objects/` folder is located alongside `r_project.Rproj` and `renv.lock`.

The saved objects allow users to reuse fitted Bayesian models and previously generated results, avoiding computationally expensive model refitting.

The archive is available under the Creative Commons Attribution 4.0 International (CC BY 4.0) licence.

## 4. Statistical analyses

The following scripts reproduce the statistical analyses and associated outputs:

| Script | Analysis |
|---|---|
| `fig2_analysis.r` | Relationship between child-directed speech (CDS) word frequency and child word production |
| `fig4_analysis.r` | Developmental changes in sufficient frequency thresholds |
| `fig5_analysis.r` | Developmental changes in sufficient frequency across CDS measures |
| `fig5_prepare_frequency_controlled_data.r` | Preparation of frequency-controlled data |
| `fig5_analysis_frequency_controlled.r` | Replication of Figure 5 using frequency-controlled data |
| `fig7_analysis.r` | Developmental changes in utterance and word length in CLASSIC |
| `semantic_analysis.r` | Contributions of CLASSIC and semantic properties to children's repetitions |

Run the scripts from the RStudio project directory. If regenerating the frequency-controlled dataset, run its preparation script before the corresponding analysis script.

Refitting the Bayesian models requires a working CmdStan installation and a compatible C++ toolchain.

## 5. Generating the statistical Supplementary Materials

Once the R package environment has been restored and the `objects/` folder is in place:

1. Open `supplementary_materials_part2.Rmd` in RStudio.
2. Select **Knit → Knit to Word**.

This generates `supplementary_materials_part2.docx` using the saved analysis results, without requiring the statistical models to be refitted.

## 6. How to cite

If you use the datasets, analysis scripts, supplementary materials or saved analysis objects, please cite the accompanying paper and the relevant research archives.

### Analysis code, datasets and supplementary materials

Cabiddu, F., Jones, G., & Rowland, C. (2026a). *francescocabiddu/sufficient-frequency-code: Initial release – Analysis and reproducibility materials* (Version v1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.24987684

### Saved analysis objects

Cabiddu, F., Jones, G., & Rowland, C. (2026b). *How much is enough? Processing efficiency reduces the repetitions needed for word learning – Saved analysis objects* (Version 1.0.0) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.24987362

Both Zenodo archives are available under the [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/) licence.
