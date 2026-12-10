# digital.luminex

A system for using luminex data files with a digital elisa approach. 


* Requires an R package called lxb, which handles the raw Luminex bead data format *.lxb
* It looks like lxb is no longer maintained, but a copy can be found in the cran archive
[LXB Archive](https://cran.r-project.org/src/contrib/Archive/lxb/)

# digital.luminex

R scripts for turning Luminex bead-level measurements into a simple digital assay readout.

The main workflow reads raw `.lxb` files, keeps valid bead events, identifies a positive/negative signal threshold for each bead using a Gaussian-mixture model, and summarizes each well as the fraction of positive beads. The resulting bead fractions can then be compared across standards, controls, and cases or used as features in a downstream classifier.

This repository contains analysis code and example data from a Luminex experiment. It is a research workflow rather than an installable R package, and some later modeling steps depend on project-specific files that are not included here.

## What is in the repository?

| File or directory | Purpose |
| --- | --- |
| [`digital.luminex.R`](digital.luminex.R) | Core import, cleaning, thresholding, aggregation, and per-well summary workflow |
| [`PCA.luminex.R`](PCA.luminex.R) | Downstream feature preparation and random-forest case/control modeling; despite its name, the current script does not perform PCA |
| [`bead.ids.csv`](bead.ids.csv) | Maps the bead IDs used in the analysis to analyte names |
| `data_files/` | Working input directory expected by the scripts; contains `.lxb` files and generated/retained `.csv` files |
| `backupdata/` | Backup copy of bead-level `.lxb` and `.csv` files |
| `*.pdf` | Per-bead diagnostic plots produced by the thresholding workflow |

## Analysis workflow

1. **Import** — `lxb::readLxb()` reads every `.lxb` file in `data_files/`.
2. **Clean** — column names are made R-friendly, the well name is extracted from the filename, and rows with `Bead.Valid != 1` are removed.
3. **Aggregate** — the converted CSV files are combined into one table.
4. **Select the assay panel** — the analysis keeps bead IDs `12–15`, `18–22`, and `25–30`, corresponding to the analytes listed in [`bead.ids.csv`](bead.ids.csv).
5. **Threshold** — for each bead ID, a two-component Gaussian mixture is fitted to `RP1L.Peak`. The lower-signal component mean plus a configurable number of standard deviations is used as the positive-signal cutoff.
6. **Summarize** — each bead/well combination is reduced to total events, positive events, negative events, and positive fraction.
7. **Compare** — wells are assigned as standards, controls, or cases from their row number, then visualized by analyte.

The default run also writes one PDF per bead ID containing diagnostic plots for the fitted threshold.

## Understanding the `.lxb` files and parsed headers

An `.lxb` file is a Luminex binary acquisition file, typically representing one acquired well. It is not intended to be read as a text table. In this project, [`lxb::readLxb()`](https://rdrr.io/cran/lxb/man/readLxb.html) decodes it into one row per measured event (bead) and one column per recorded parameter. The package can also return the file's text segment for debugging or metadata inspection.

The pasted structure output in this repository is therefore best read as **174,317 bead events × 62 parsed variables**, not as 62 independent samples. The headers are grouped by optical channel:

| Header family | Meaning in the Luminex measurement | How this project uses it |
| --- | --- | --- |
| `Bead.ID` | Numeric bead region/class identifier. The bead's position in the CL1/CL2 classification space is used to identify which bead set was measured. | Joined to an analyte name through [`bead.ids.csv`](bead.ids.csv). |
| `CL1.*` | Classification-channel-1 measurements. CL1 detects one of the internal dyes embedded in the bead. | Mainly retained for bead identity and QC plots. |
| `CL2.*` | Classification-channel-2 measurements. CL2 detects the second internal bead dye. | Mainly retained for bead identity and QC plots. |
| `RP1L.*` / `RP1S.*` | Reporter-channel measurements and related quality fields returned by the `lxb` parser. RP1 is the fluorescence channel associated with the assay reporter; the exact `L`/`S` variant naming is parser/instrument-specific. | `RP1L.Peak` is the signal used for Gaussian-mixture thresholding. |
| `Bead.Valid` | Overall bead-validity flag. | Rows with `Bead.Valid != 1` are removed by `lxb.parse()`. |
| `*.Valid` | Validity flag for the corresponding channel measurement. | Useful for stricter QC; the current script only applies `Bead.Valid`. |
| `*.Peak` | Peak signal for a channel. | The core workflow thresholds `RP1L.Peak`. |
| `*.Area` | Integrated signal/area for a channel. | Retained but not used by the current thresholding step. |
| `*.Ch.Value` | Channel value as reported by the instrument/parser. | Retained for inspection; not used by the current workflow. |
| `*.Pass.Mini.Ratio`, `*.Pass.Max.Ratio`, `*.Pass.Nearby`, `*.Pass.Edge` | Per-channel checks indicating whether the event passed the parser/instrument's classification-quality criteria. | Retained as QC fields; not independently filtered in this script. |
| `CL1.X`, `CL1.Y`, `CL2.X`, `CL2.Y`, `RP1L.X`, … | Additional detector/position values associated with the channel. | Retained for traceability; they are not the primary assay readouts here. |
| `CL2.Offset.*`, `RP1.Offset.*` | Offset values associated with the corresponding channel. | Retained but not used by the current workflow. |

In the Luminex optical model, the two classification channels locate a bead on the bead map, while the reporter channel measures the assay signal carried by that bead. The Luminex documentation describes CL1 and CL2 as classification channels for dyes embedded in the microsphere and RP1 as the reporter channel; the analyzer's CL1/CL2 dot plot is used to view bead classification, while the reporter intensity is measured for the classified bead ([Luminex 200 User Manual](https://www.ohsu.edu/sites/default/files/2023-03/Luminex%20manual-compressed.pdf), [Luminex software glossary](https://luminex.manymanuals.com/equipment/is-version-2-3/user-manual-41047/104)).

### Why the script uses `RP1L.Peak`

The core analysis is intentionally event-level. It takes the `RP1L.Peak` distribution separately for each `Bead.ID`, fits a two-component Gaussian mixture, and calls an event positive when its reporter peak is above the selected threshold. It then calculates the positive fraction within each bead/well combination. This is different from the usual exported Luminex summary table, which reports a population-level statistic such as median fluorescence intensity (MFI) for each analyte and well.

The `lxb` reader exposes the raw/parsed event matrix; it does not, by itself, establish that every similarly named field has the same units across Luminex instrument models or software versions. Treat `RP1L` versus `RP1S`, the `X`/`Y` fields, and the `Peak`/`Area`/`Value` distinctions as parser output conventions unless they are confirmed against the instrument's acquisition documentation. For strict QC, inspect the channel validity and pass flags before changing the filtering rules.

## Requirements

Install R and the packages used by the scripts:

```r
install.packages(c(
  "data.table", "dplyr", "ggplot2", "mclust", "mixtools",
  "ranger", "tidyr", "psych"
))
```

The [`lxb`](https://cran.r-project.org/package=lxb) package is required to read Luminex `.lxb` files. Depending on your R version, it may need to be installed from its source or from the package location used by your laboratory.

## Running the core workflow

Run from the repository root so the relative paths resolve correctly:

```r
source("digital.luminex.R")
```

The script expects raw files under `data_files/`. It creates CSV files beside the corresponding `.lxb` inputs and produces threshold PDFs in the working directory.

The main thresholding function can also be reused interactively:

```r
thresholded <- lxb.digital.thresholds(
  df,
  pdf.out = TRUE,
  sd.threshold = 3
)
```

`sd.threshold` controls how far above the lower mixture component mean the cutoff is placed. The executable workflow currently passes `sd.threshold = 1`, while the function default is `3`. Choose this value deliberately and inspect the diagnostic PDFs before interpreting results.

For a manually selected cutoff, the file also provides `lxb.digital.thresholds.locator()`, which displays the mixture plot and lets the analyst click a threshold for each bead.

## Bead panel

The current mapping in `bead.ids.csv` is:

| Bead ID | Analyte |
| ---: | --- |
| 12 | CRP |
| 13 | PCT |
| 14 | TREM1 |
| 15 | Ang2 |
| 18 | Ang1 |
| 19 | FLT |
| 20 | TNFR1 |
| 21 | IL-6 |
| 22 | IL-8 |
| 25 | TRAIL |
| 26 | IL-10 |
| 27 | Azu |
| 28 | MxA |
| 29 | IP-10 |
| 30 | Chit |

## Downstream modeling

`PCA.luminex.R` builds a wide table of mean `RP1L.Peak` values by well and analyte, labels wells with row numbers greater than 7 as `CASE` and the remaining retained wells as `CONTROL`, and trains `ranger` classification models. It also contains historical analysis for external genotype files, PLINK output, age/sex covariates, and Keneba samples.

That section is not a self-contained pipeline: it assumes that the functions and objects from `digital.luminex.R` have already been loaded and that external files and command-line tools such as PLINK are available. Review and adapt those paths, phenotype definitions, and model formulas before reuse.

## Important assumptions

- Input filenames end with a well identifier such as `H3`, `E4`, or `F8`, separated from the rest of the filename by an underscore.
- Well rows encode experimental roles: rows 1–2 are treated as standards, rows 3–7 as controls, and rows 8–12 as cases.
- `RP1L.Peak` is the signal channel used for thresholding.
- The selected bead IDs and their analyte names match the assay layout in `bead.ids.csv`.
- The Gaussian-mixture fit is appropriate for each bead's signal distribution. This should be checked using the generated PDFs rather than accepted blindly.

These are analysis assumptions, not universal Luminex conventions. Change them in the scripts when applying the workflow to a different plate layout or assay panel.

## Reproducibility notes

The repository currently has no automated tests, package lockfile, or formal project configuration for dependency versions. For a reproducible analysis, record the R version, package versions, threshold choice, plate layout, and the exact input data used for each run.
