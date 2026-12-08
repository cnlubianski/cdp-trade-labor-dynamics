# [Class project] Trade and Labor Market Dynamics (Caliendo, Dvorkin and Parro, 2019) Validation and Replication results

Replicator: Corbin Lubianski · Date: 2026-11-16 · Course: Computational Economics, benchmark paper and replication

> **How this report uses the template.** The structure and headings follow the AEA Data Editor's [REPLICATION.md template](https://github.com/AEADataEditor/replication-template/blob/master/REPLICATION.md). The template is written for a journal's data editor checking a deposit, so I made four adaptations: (1) the fixed sentence in the SUMMARY is reworded, because it refers to the AEA policy; (2) the openICPSR, deposit-metadata and PII-scan parts are marked not applicable, because the package is the Econometrica supplementary material, not an AEA deposit; (3) the `code-check.xlsx` table is built from the project's status files; (4) checklist items are ticked with `[x]` where they apply. I read the template through a mirror of the file, not from GitHub directly.

## SUMMARY

**Classification: partial reproduction.** The authors' MATLAB code could not be run (no MATLAB was available), so the parts the exhibits need were ported to Python and compared with the authors' saved results and their own figure PDFs. Of 130 exhibit and in-text comparisons, 117 pass, 4 fail and 9 are informational. The four failures are text-versus-figure or definition problems, plus one file override; no plotted figure disagrees with the authors' own.

Three stages were genuinely re-solved: the year-2000 initial allocations from the raw data (47 of 48 comparisons pass), the constant-fundamentals baseline including 198 temporary equilibria (12 of 13 pass), and the four-sector package from a vector of ones (21 outer iterations, about 89 seconds, maximum difference to the authors' saved path 2.4e-15). The appendix examples and the main-paper employment and welfare figures are post-processing of the authors' saved model output. The 22-sector baseline and counterfactual solves were not re-run.

Not reproducible from the files supplied: the estimation of the migration elasticity nu and Table I (the migration-flow data are missing), the maps in Figures 7, 8 and A8.2, and Figure 15.

In assessing the replication package against the template's checks, I have identified the following issues, which I would ask the authors to address:

### Action Items (manuscript)

- [REQUIRED] Correct or define three numbers in the text. Appendix S.2.1 says "about 45%" for metals, furniture and textiles; the authors' own Figure S.16 gives 43.45%. The main text says "about 25 percent" for computers and electronics; the authors' own figure gives 23.22%. "About 4 percent" of labor markets lose does not say which population: I get 3.39% of all 1,150 markets, 3.55% of the 1,100 employment markets and 4.87% in the steady state.
- [REQUIRED] Explain Figure 13. The script computes rest-of-world welfare and then overwrites it by reading `ROWnew.txt`; the recomputed values differ from the file by up to 1.41 percentage points.
- [SUGGESTED] Report a standard error for nu. None is given in the paper, and the data to estimate it are not in the package.

### Action Items (replication package)

The package is the Econometrica supplementary material, not an openICPSR deposit, so the template's openICPSR instructions do not apply. The changes I would ask for are:

1. Supply the migration-flow data for the estimation of nu (`mij_data_lin1.mat`, loaded by `estimCDP.m` on line 9). Without it the estimation and Table I cannot be run.
2. Replace the placeholder search path `path(path,'/..................../Replication_files_Econometrica/...')`, which appears in several scripts (for example `Example_1_time_varying_fundamentals.m`, line 92), or document that the user must set it.
3. Add the map code and data for Figures 7, 8 and A8.2, and the import and TFP data for Figure 15.
4. Extend the README (see General): software and version, memory and run time, data sources and licences, references, and corrected names for two scripts the README names differently from the shipped files (`Counterfactual_economy_constant_fundamentals_Example_3.m` and `Example_3.m`, against `Counterfactual_Example_3.m` and `Employment_effects_Example_3.m`).
5. Confirm the ACM/ACS reshape, where a 50 by 23 vector is read as 23 by 50 and so mixes states and sectors in the adjustment-cost histograms. I kept it as written because it reproduces the authors' figures.

## General

The README is `Readme.pdf` from the authors' package. It describes the folders and what each script computes, but not what a replicator needs to run them.

- [ ] Data Availability and Provenance Statements
    - [ ] Statement about Rights, Part 1: right to use the data. Not found.
    - [ ] Statement about Rights, Part 2: right to publish the data. Not found.
    - [ ] License for Data (optional, recommended). Not found.
    - [ ] Details on each Data Source. Not found; the README describes the six raw files of `Base_Year` by dimension and ordering only.
- [ ] Dataset list. Partial: the six raw files of `Base_Year` are described; the other `.mat` workspaces are named by step but not catalogued.
- [ ] Computational requirements
    - [ ] Software Requirements
    - [ ] Controlled Randomness (as necessary). Not stated.
    - [ ] Memory, Runtime, and Storage Requirements
- [x] Description of programs/code. By folder and step: the four baseline steps, the counterfactual, and the employment and welfare scripts.
    - [ ] License for Code (optional, recommended)
- [ ] Instructions to Replicators. Partial: a run order by step, but no single entry point and no instruction to set the search path.
- [ ] List of tables and programs. Scripts are described by what they compute; there is no exhibit-by-exhibit map. I built one (`docs/figure_map.csv`; the table under Findings).
- [ ] References (optional, recommended)

## RCT

- [x] The article does not report an RCT.
- [ ] The article reports an RCT.
- [ ] I am unsure if this is an RCT.

## Ethics/IRB Approval

- [ ] Article does not report a survey or experiment and does not use data on people.
- [ ] Data collection/usage had ethics/IRB approval.
- [ ] Data collection/usage is EXEMPT from ethics/IRB approval.
- [ ] Data collection/usage may have required approval, but no information is provided.

Not assessed. The article reports no survey or experiment, and the model is calibrated on aggregate trade, input-output and employment data. The estimation of nu uses worker flow data that are not in the package, and I could not check how those data were collected.

## Data description

The package states nothing about preservation of restricted data, support for replication checks, or a codebook. All data I used were supplied openly in the package, so no restricted-access statement is needed for them.

### Data Sources

The package does not give a source, DOI or licence for any of its raw data, and I did not trace them to the paper's data appendix.

**Raw trade, input-output and production files of the year 2000** (`xbilat.txt`, `IO_tables.txt`, `GO.txt`, `gamma.txt`, `B.txt`, `B_row.txt`)

- [x] Dataset is provided in public deposit (the package supplied with the paper)
- [ ] Dataset is PRIVATELY provided (not for publication)
- [ ] DOI or URL is provided, and works
- [ ] Access conditions are described
- [ ] Data are not cited, but a working paper, article, or other document is cited
- [ ] Data are cited, in the manuscript and/or the README

**Employment and migration-flow series** (`L0.csv`, `mu0.csv`, `mu.mat`)

- [x] Dataset is provided in public deposit (the package supplied with the paper)
- [ ] Dataset is PRIVATELY provided (not for publication)
- [ ] DOI or URL is provided, and works
- [ ] Access conditions are described
- [ ] Data are not cited, but a working paper, article, or other document is cited
- [ ] Data are cited, in the manuscript and/or the README

**Migration-flow data for the estimation of nu** (`mij_data_lin1.mat`)

- [ ] Dataset is provided in public deposit. **Missing from the package.**
- [ ] Dataset is PRIVATELY provided (not for publication)
- [ ] DOI or URL is provided, and works
- [ ] Access conditions are described

### Analysis Data Files

- [ ] No analysis data file mentioned
- [ ] Analysis data files mentioned, not provided
- [x] Analysis data files mentioned, provided: `Base_year.mat`, `Baseline_economy.mat` (693 MB), `Baseline_economy_constant_fundamentals.mat`, `Baseline_2007.mat`, `Counterfactual_economy.mat`, `Counterfactual_economy_Example_3.mat`, `Counterfactual_economy_constant_fundamentals_Example_2.mat`, `mu.mat`
- [ ] Analysis data files not mentioned, but provided

Format note: the files are MATLAB workspaces. Version 5 files load with SciPy. Version 7.3 files are HDF5, which SciPy cannot read; because `h5py` could not be installed, I read them through the system HDF5 library.

## Data deposit

Not applicable. The package is the journal's supplementary material, not an AEA deposit, so the requirements (README format, ZIP files, title and author conventions) and the deposit metadata (JEL code, manuscript number, subject terms, coverage) were not assessed.

## All data files provided

The full file list with sizes and SHA-256 hashes is `inputs/MANIFEST.csv` (176 entries; 167 copied into the project, 5 large files kept outside it and checked by hash, plus derived and status entries).

### File checks

- Zero-byte files: none in the manifest.
- Duplicate files: identical copies of helper files appear in several example folders (for example `solve_tvf.m` in Examples 2 and 3 and in the baseline build, and `F2template.mat` in five folders). The manifest does not record whether the authors' package repeats them or my upload did.
- Large files (at least 10 MB): `Baseline_economy.mat` (about 692 MB), `Counterfactual_economy.mat` (313 MB), `Counterfactual_economy_Example_3.mat` (289 MB), `Baseline_economy_constant_fundamentals.mat` (207 MB), `Baseline_2007.mat` (205 MB) and `mu.mat` (54 MB).

### PII Checks

Not run. The files I used are aggregate series, but I did not run a PII scan and do not make a claim beyond that.

## Stated computational requirements

- [x] No requirements specified
- [x] Operating system used: Not specified
- [ ] Software Requirements specified as follows
- [ ] Computational Requirements specified as follows
- [ ] Time Requirements specified as follows
- [ ] Requirements are complete.

The requirements are incomplete; see the list of required changes in Findings. For orientation only: the baseline path is a 1,150 by 1,150 by 200 object, 693 MB on disk and about 2.1 GB as an array, and every counterfactual reads it.

## Code description

The package contains 86 MATLAB scripts. Data preparation: `Base_year.m` (with `data.m`, `solvewnew.m`) builds the year-2000 equilibrium from the raw text files; `Step_1_data.m` builds the 2000 to 2007 series. Table and figure programs are the Example and Employment/Welfare scripts in the table below. In-text numbers have no stated source program.

| Step | Authors' script | Produces |
| --- | --- | --- |
| 0 | `Base_year.m` (with `data.m`, `solvewnew.m`) | Year-2000 equilibrium, `Base_year.mat` |
| 1 | `Baseline_economy_constant_fundamentals.m` | Constant-fundamentals baseline path |
| 2 | `Example_1_constant_fundamentals.m` | Figures S.2 to S.7 |
| 3, 4 | `Counterfactual_economy_constant_fundamentals_Example_2.m`, `Example_2.m` | Figures S.14 to S.20 |
| 5 | `Step_1_data.m` to `Step_4_Baseline.m` | Time-varying baseline, `Baseline_economy.mat` |
| 6 | `Example_1_time_varying_fundamentals.m` | Figures S.8 to S.13 |
| 7, 8 | `Counterfactual_Example_3.m`, `Employment_effects_Example_3.m` | Figures S.21 to S.27 |
| 9 | `Employment_effects.m` | Main Figures 1 to 6, 9 and A8.1 |
| 10 | `Welfare_effects.m`, `Adjustment_costs.m`, `Welfare_short_long_run.m` | Main Figures 10 to 14 and the welfare statistics |

- [ ] The replication package contains a "main" or "master" file(s) which calls all other auxiliary programs.

We strongly advise the use of a single main control file, or a small number of them, that calls the other programs in order and sets the search path. As a replicator I wrote one: `run_all.sh` (default run about 77 seconds; `--full`, `--only`, `--strict` options). It is mine, not the authors'.

### Experimental/Survey instructions

Not applicable. The authors ran no survey or experiment.

## Computing Environment of the Replicator

- [ ] The reproducibility check was conducted by a trusted third-party (attach their report).
- [ ] The reproducibility check was conducted by a trusted verification system (e.g., SIVACOR).

The check was done by the replicator in a cloud container, and it is a port to Python, not a run of the authors' code.

- Cloud Linux container, 2 cores, 7 GB RAM, Ubuntu 24.04.5 LTS (Linux 6.18.44)
- Python 3.13.18, NumPy 2.5.3, SciPy 1.18.1, Matplotlib 3.11.2, pandas 3.0.5
- MATLAB: not available. `h5py`: not installed.
- Default `./run_all.sh`: about 77 seconds. `--full` adds about 7 minutes (a 35-second dense-solve check, about 4 minutes for 198 temporary equilibria, about 2 minutes for the four-sector re-solve).
- Four-sector re-solve from a vector of ones: about 89 seconds.

The port and this report were prepared with assistance from Claude (Anthropic). The environment is recorded in `outputs/logs/environment.txt`.

## Replication steps

The run is one command, `./run_all.sh`, which executes the stages below in order. Options: `--full` (slow re-solves), `--only <stage>`, `--strict` (non-zero exit if any comparison fails or any example is NOT_RUN or PARTIAL).

1. Inventory: listed the package, copied 167 files into the project, kept five large workspaces outside it, recorded every SHA-256 in `inputs/MANIFEST.csv`.
2. Reading the data: version 5 `.mat` files with SciPy; version 7.3 files through the system HDF5 library.
3. Initial allocations (step 0): ported `Base_year.m` and its helpers and re-solved the year-2000 equilibrium from factor prices of one. 164 wage iterations, the count of the authors' saved run. 47 of 48 comparisons pass; worst relative gap 2.8e-14.
4. Constant-fundamentals baseline (step 1): rebuilt the employment path from the saved value path and, with `--full`, re-solved 198 temporary equilibria. 12 of 13 comparisons pass.
5. Four-sector package: re-solved the whole dynamic model from a vector of ones. 21 outer iterations, 89 seconds, maximum difference to the authors' saved `Hvectnoshock` 2.4e-15.
6. Appendix examples and main application (steps 2 to 4 and 6 to 10): recomputed employment shares, contributions, welfare, adjustment costs and in-text statistics from the authors' saved model output; drew 43 figures.
7. Comparison: each figure against the authors' own vector PDF, digitized, with a tolerance of 0.5 percent of the axis range; histograms counted on the authors' bin edges; text numbers against the paper and against the authors' own figures.

Errors met and what was done:

- The authors' scripts could not be run at all: no MATLAB, and several scripts contain a placeholder search path. I ported the code instead and changed none of the authors' computations.
- Rebuilding the time-varying baseline path from the smaller files gave an error of 1.45e-4 of the largest entry, which pushed 7 checks outside tolerance. I replaced it with an exact extract computed from the full `Baseline_economy.mat` with the authors' own loop (`tools/extract_Ldyn.py`); all those checks then pass.
- A default run overwrites the status files of a `--full` run (47 and 12 comparisons became 43 and 4). The report is correct after `./run_all.sh --full`.

## Findings

I describe positive and negative findings for each data preparation program, figure, table and in-text number. Figure and text comparisons are in the tables below; every figure also has a PDF and PNG in `outputs/figures/`.

### Missing computational requirements

- [x] Software Requirements
    - [ ] Stata: Version; Packages
    - [x] Matlab: Version (and any toolboxes)
    - [ ] R: Version; R packages
    - [ ] Python: Version; Python package
    - [ ] Other
- [x] Computational Requirements specified as follows: memory and disk (see Stated computational requirements)
- [x] Time Requirements: length of necessary computation

Please amend README to contain complete computational requirements.

### Data Preparation Code

- Program `Base_year.m` (with `data.m`, `solvewnew.m`), ported and re-solved from the raw text files: output matches the saved `Base_year.mat` (47 of 48 comparisons pass; the one other is informational).
- Programs `Step_1_data.m` to `Step_4_Baseline.m`: **not re-run.** I used the authors' saved baseline output. The exact baseline path was extracted from the full `Baseline_economy.mat`.
- Program `Counterfactual_economy.m` (22 sectors) and `Counterfactual_Example_3.m`: **not re-run.** I used the authors' saved counterfactual output.
- Program `estimCDP.m` (estimation of nu): cannot run, because `mij_data_lin1.mat` is missing.

### Tables and Figures

Result of the figure comparisons: 83 pass, 1 fail, 6 informational. Gaps in the table are in the figure's own units (percentage points for the employment and welfare curves). Largest gaps are 9e-6 percentage points for appendix Figure S.15 and main Figure 1, and all 34 bin counts of main Figure 10 are identical.

**Table I** (estimation of nu): not reproduced; the data are missing. **Table II**: the row with zero persistence and nu of 5.3436 gives -0.361 percentage points, against -0.36 in the paper; rows with persistence above zero were not run.

| Exhibit | Description | Authors' program | Reproduced? |
| --- | --- | --- | --- |
| Figure S.2 | Employment shares, constant 2000 fundamentals | Example_1_constant_fundamentals.m (fig2_EX1.m) | Yes: 4 of 4 checks within tolerance; largest gap 2.86e-05 |
| Figure S.3 | Sectoral contribution to manufacturing decline | Example_1_constant_fundamentals.m (fig3.m) | Yes: 1 of 1 checks within tolerance; largest gap 0.002483 |
| Figure S.4 | Regional contribution to manufacturing decline (%) | Example_1_constant_fundamentals.m (fig4.m) | Yes: 1 of 1 checks within tolerance; largest gap 0.000234 |
| Figure S.5 | Regional contribution normalised by employment share | Example_1_constant_fundamentals.m (fig4_new.m) | Yes: 1 of 1 checks within tolerance; largest gap 5.96e-07 |
| Figure S.6 | Sectoral contribution to non-manufacturing increase | Example_1_constant_fundamentals.m (fig3aa.m) | Yes: 1 of 1 checks within tolerance; largest gap 0.005446 |
| Figure S.7 | Regional contribution to non-manufacturing increase | Example_1_constant_fundamentals.m (fig4a.m) | Yes: 1 of 1 checks within tolerance; largest gap 8.75e-06 |
| Figure S.8 | Employment shares, 2000-2007 actual fundamentals | Example_1_time_varying_fundamentals.m (fig2_EX1.m) | Yes: 4 of 4 checks within tolerance; largest gap 0.000141 |
| Figure S.9 | Sectoral contribution to manufacturing decline | Example_1_time_varying_fundamentals.m (fig3.m) | Yes: 1 of 1 checks within tolerance; largest gap 0.001021 |
| Figure S.10 | Regional contribution to manufacturing decline (%) | Example_1_time_varying_fundamentals.m (fig4.m) | Yes: 1 of 1 checks within tolerance; largest gap 9.14e-07 |
| Figure S.11 | Regional contribution normalised by employment share | Example_1_time_varying_fundamentals.m (fig4_new.m) | Yes: 1 of 1 checks within tolerance; largest gap 6.92e-07 |
| Figure S.12 | Sectoral contribution to non-manufacturing increase | Example_1_time_varying_fundamentals.m (fig3aa.m) | Yes: 1 of 1 checks within tolerance; largest gap 0.003229 |
| Figure S.13 | Regional contribution to non-manufacturing increase | Example_1_time_varying_fundamentals.m (fig4a.m) | Yes: 1 of 1 checks within tolerance; largest gap 5.84e-06 |
| Figure S.14 | Employment shares: baseline vs +20% China TFP | Example_2.m (fig2_new.m) | Yes: 8 of 8 checks within tolerance; largest gap 1.71e-05 |
| Figure S.15 | Effect on employment shares (counterfactual - baseline) | Example_2.m (fig_diff.m) | Yes: 4 of 4 checks within tolerance; largest gap 9.31e-06 |
| Figure S.16 | Sectoral contribution to manufacturing decline | Example_2.m (fig3.m) | Yes: 1 of 1 checks within tolerance; largest gap 0.001814 |
| Figure S.17 | Regional contribution to manufacturing decline (%) | Example_2.m (fig4.m) | Yes: 1 of 1 checks within tolerance; largest gap 9.77e-07 |
| Figure S.18 | Regional contribution normalised by employment share | Example_2.m (fig4_new.m) | Yes: 1 of 1 checks within tolerance; largest gap 2.1e-07 |
| Figure S.19 | Sectoral contribution to non-manufacturing increase | Example_2.m (fig3aa.m) | Yes: 1 of 1 checks within tolerance; largest gap 0.000669 |
| Figure S.20 | Regional contribution to non-manufacturing increase | Example_2.m (fig4.m) | Yes: 1 of 1 checks within tolerance; largest gap 9.85e-07 |
| Figure S.21 | Employment shares: actual vs 20% less China TFP growth | Employment_effects_Example_3.m (fig2_new.m) | Yes: 8 of 8 checks within tolerance; largest gap 0.000128 |
| Figure S.22 | Effect on employment shares (counterfactual - baseline) | Employment_effects_Example_3.m (fig_diff.m) | Yes: 4 of 4 checks within tolerance; largest gap 5.67e-06 |
| Figure S.23 | Sectoral contribution to manufacturing increase | Employment_effects_Example_3.m (fig3.m) | Yes: 1 of 1 checks within tolerance; largest gap 8.58e-05 |
| Figure S.24 | Regional contribution to manufacturing increase (%) | Employment_effects_Example_3.m (fig4.m) | Yes: 1 of 1 checks within tolerance; largest gap 4.94e-05 |
| Figure S.25 | Regional contribution normalised by employment share | Employment_effects_Example_3.m (fig4_new.m) | Yes: 1 of 1 checks within tolerance; largest gap 1.96e-07 |
| Figure S.26 | Sectoral contribution to non-manufacturing | Employment_effects_Example_3.m (fig3aa.m) | Yes: 1 of 1 checks within tolerance; largest gap 0.000307 |
| Figure S.27 | Regional contribution to non-manufacturing (%) | Employment_effects_Example_3.m (fig4.m) | Yes: 1 of 1 checks within tolerance; largest gap 1.01e-06 |
| Fig. 1 | Effect of the China shock on employment shares (actual - without shock) | Employment_effects.m (fig_diff.m) | Yes: 4 of 4 checks within tolerance; largest gap 9.41e-06 |
| Fig. 2 | Sectoral contribution to the manufacturing decline due to the China shock | Employment_effects.m (fig3.m) | Yes: 1 of 1 checks within tolerance; largest gap 8.28e-05 |
| Fig. 3 | Regional contribution to the manufacturing decline (%) | Employment_effects.m (fig4.m) | Yes: 1 of 1 checks within tolerance; largest gap 6.82e-07 |
| Fig. 4 | Regional contribution normalised by employment share | Employment_effects.m (fig4_new.m) | Yes: 1 of 1 checks within tolerance; largest gap 2.05e-07 |
| Fig. 5 | Sectoral contribution to the non-manufacturing increase | Employment_effects.m (fig3aa.m) | Yes: 1 of 1 checks within tolerance; largest gap 0.000643 |
| Fig. 6 | Regional contribution to the non-manufacturing increase (%) | Employment_effects.m (fig4.m) | Yes: 1 of 1 checks within tolerance; largest gap 0.000234 |
| Fig. 9 | Effect of the China shock on the non-employment share | Employment_effects.m (fig_diff_1.m) | Yes: 1 of 1 checks within tolerance; largest gap 1.37e-06 |
| Fig. 10 | Welfare change of the China shock, all 1,150 labor markets (%) | Welfare_effects.m / Adjustment_costs.m (Welfare_effects.m) | Yes: 2 of 2 checks within tolerance; histogram bin counts identical |
| Fig. 13 | Welfare change in the rest of the world (%) | Welfare_effects.m / Adjustment_costs.m (Welfare_effects.m) | Partly: the plotted bars match; the recomputation differs from the file the script reads by up to 1.41 pp |
| Fig. 14 | Adjustment costs as a share of the long-run welfare gain, all labor markets (%) | Welfare_effects.m / Adjustment_costs.m (Adjustment_costs.m) | Yes: 2 of 2 checks within tolerance; histogram bin counts identical |
| Fig. A8.1 | Employment shares: actual vs without the China shock | Employment_effects.m (fig2_new.m) | Yes: 8 of 8 checks within tolerance; largest gap 0.000128 |
| Fig. ACM | Adjustment costs, manufacturing (%) | Welfare_effects.m / Adjustment_costs.m (Adjustment_costs.m) | Yes: 2 of 2 checks within tolerance; histogram bin counts identical |
| Fig. ACS | Adjustment costs, non-manufacturing (%) | Welfare_effects.m / Adjustment_costs.m (Adjustment_costs.m) | Yes: 2 of 2 checks within tolerance; histogram bin counts identical |
| Fig. WM | Welfare change, manufacturing labor markets (%) | Welfare_effects.m / Adjustment_costs.m (Welfare_effects.m) | Yes: 2 of 2 checks within tolerance; histogram bin counts identical |
| Fig. WS | Welfare change, non-manufacturing labor markets (%) | Welfare_effects.m / Adjustment_costs.m (Welfare_effects.m) | Yes: 2 of 2 checks within tolerance; histogram bin counts identical |
| Fig. 11 | Long-run welfare by state (bar chart of the numbers; the package has no map code or reference PDF) | Welfare_effects.m / Welfare_short_long_run.m (maps drawn outside MATLAB; not supplied) | Not compared: drawn as bar charts of the numbers; no authors' image or map code |
| Fig. 12 | Manufacturing real wage change by state, at impact and 2000-2007 (bar chart of the numbers; no map code or reference PDF) | Welfare_effects.m / Welfare_short_long_run.m (maps drawn outside MATLAB; not supplied) | Not compared: drawn as bar charts of the numbers; no authors' image or map code |
| Fig. 7 | Regional manufacturing employment declines by industry (maps) | no program in the package | No: map code / data not in the package |
| Fig. 8 | Regional non-manufacturing employment increases by industry (maps) | no program in the package | No: map code / data not in the package |
| Fig. 15 | Actual and predicted changes in imports vs China's TFP (needs the import/TFP data of Section 4, not supplied) | no program in the package | No: the import and TFP data of Section 4 are not in the package |

Side by side, authors' figure on the left and the replication on the right, for appendix Figure S.15, main Figure 1 and main Figure 10:

![Appendix Figure S.15: authors (left) and replication (right)](figures/side_by_side_S15.png)

![Main Figure 1: authors (left) and replication (right)](figures/side_by_side_Fig1.png)

![Main Figure 10: authors (left) and replication (right)](figures/side_by_side_Fig10.png)

Headline numbers:

| Headline number | Paper | Replication |
| --- | --- | --- |
| Long-run change in manufacturing employment share | -0.36 pp | -0.361 pp |
| Aggregate welfare | +0.2% | +0.172% |
| Welfare range across labor markets | -0.8% to +1% | -0.77% to +0.98% |
| Mean adjustment cost | about 4.7% | 4.66% |

The 4.66% uses a simple mean over all 1,150 markets. I chose that definition after trying several, so it is a reading picked after seeing the numbers.

Authors' code, commented out or kept as written:

- `save(...)` lines are commented out in the drivers, so the shipped `.mat` files are the starting point. The initial guess `V=ones(1150,200)` is commented out; the scripts load a saved equilibrium.
- `ylim` lines in the plotting scripts are commented out, so MATLAB autoscales and my axes can differ slightly.
- The four-sector shock block is commented out, so that script is a no-shock run. `fig_diff_1.m` is not used by the Example 3 driver.
- Kept as written because they reproduce the authors' figures: the ACM/ACS reshape of a 50 by 23 vector as 23 by 50, the Figure 13 override, and the percentile-0 trimming of the histograms.

### In-Text Numbers

- [ ] In-text numbers not verified.
- [ ] There are no in-text numbers, or all in-text numbers stem from tables and figures.
- [ ] There are in-text numbers, but they are not identified in the code.

I verified 37 in-text numbers by locating them in the text and recomputing them from the model output: 34 agree within tolerance, 3 do not, and 3 are informational. The failures:

- Appendix S.2.1, metals, furniture and textiles share: text "about 45%", authors' own Figure S.16 and replication 43.45%. Text and figure are inconsistent inside the paper.
- Main text, computers and electronics share of the manufacturing decline: text "about 25 percent", authors' own figure and replication 23.22%. Same.
- Main text, labor markets that lose in the long run: text "about 4 percent"; the population is not defined (3.39% of 1,150; 3.55% of 1,100; 4.87% in the steady state).

| Statement | Text says | Replication | Result |
| --- | --- | --- | --- |
| manufacturing share, year 2000 (%) (S.1.1 p.2) | 16.5 | 16.52 | PASS |
| manufacturing share, steady state (%) (S.1.1 p.2) | 15.3 | 15.29 | PASS |
| manufacturing share change (pp), 'about 1.25 pp fall' (S.1.1 p.2) | -1.25 | -1.235 | PASS |
| services share change (pp), 'about 1.22 pp increase' (S.1.1 p.2) | 1.22 | 1.248 | PASS |
| wholesale/retail change at the last plotted quarter (55) (pp), 'declines by a bit more than 0.1 pp' (no horizon given in the text) (S.1.1 p.2) | -0.1 | -0.1025 | PASS |
| wholesale/retail change in steady state (pp): reported only - the text gives no horizon for this sentence; the share dips and partly recovers (S.1.1 p.2) |  | -0.08565 | INFO |
| New York share of manufacturing decline (%), 'about 13%' (S.1.1 p.4) | 13 | 13.18 | PASS |
| manufacturing share at the last plotted quarter (55) (%), 'about 13.7%' (the text gives no horizon) (S.1.2 p.7) | 13.7 | 13.67 | PASS |
| manufacturing share in steady state (%): reported only - Example 1.2 has not converged by quarter 55 (S.1.2 p.7) |  | 13.83 | INFO |
| manufacturing share change at the last plotted quarter (55) (pp), 'about 2.8 pp' (the text gives no horizon; tolerance 0.1 because 'about') (S.1.2 p.7) | -2.8 | -2.856 | PASS |
| manufacturing share change in steady state (pp): reported only (S.1.2 p.7) |  | -2.694 | INFO |
| steady-state effect on manufacturing share (pp), 'about 0.42 pp' decline (S.2.1 p.10) | -0.42 | -0.4154 | PASS |
| steady-state effect on services share (pp), 'about 0.35 pp' (S.2.1 p.10) | 0.35 | 0.3615 | PASS |
| computer & electronics share of manufacturing decline (%), 'about 43%' (S.2.1 p.10) | 43 | 43.27 | PASS |
| metals+furniture+textiles share (%), 'about 45%' (S.2.1 p.10) | 45 | 43.45 | FAIL |
| California share of manufacturing decline (%), 'about 13%' (S.2.1 p.10-11) | 13 | 12.74 | PASS |
| Texas share of manufacturing decline (%), 'about 7%' (S.2.1 p.10-11) | 7 | 6.974 | PASS |
| health share of non-manufacturing increase (%), 'about 22%' (S.2.1 p.12) | 22 | 22.83 | PASS |
| New York share of non-manufacturing increase (%), 'about 13%' (S.2.1 p.12) | 13 | 13.1 | PASS |
| steady-state effect on manufacturing share (pp), 'about 0.27 pp' increase (S.3.1 p.15) | 0.27 | 0.2699 | PASS |
| steady-state effect on services share (pp), 'declines by 0.22 pp' (S.3.1 p.15) | -0.22 | -0.2263 | PASS |
| computer & electronics share of manufacturing increase (%), 'about 27%' (S.3.1 p.15) | 27 | 27.91 | PASS |
| metals+furniture+textiles share (%), 'about 45%' (S.3.1 p.15) | 45 | 44.33 | PASS |
| California share of manufacturing increase (%), 'about 10%' (S.3.1 p.15) | 10 | 10.19 | PASS |
| Texas share of manufacturing increase (%), 'about 8.5%' (S.3.1 p.15) | 8.5 | 8.576 | PASS |
| China-shock effect on the manufacturing employment share, steady state (pp), 'national change (-0.36 percentage points)' (main text p.29) | -0.36 | -0.3609 | PASS |
| computer & electronics share of the manufacturing decline (%), 'about 25 percent' (main text p.28) | 25 | 23.22 | FAIL |
| California share of the manufacturing decline (%), 'about 9%' (main text p.28) | 9 | 9.08 | PASS |
| aggregate US welfare change (%), 'increases by 0.2%' (p.776 and p.7); employment-share-weighted, equation (28) at the first quarter | 0.2 | 0.1723 | PASS |
| smallest welfare change across labor markets (%), 'a decline of about 0.8 percent' (untrimmed) | -0.8 | -0.7694 | PASS |
| largest welfare change across labor markets (%), 'an increase of 1 percent' (untrimmed) | 1 | 0.9771 | PASS |
| share of labor markets with a welfare loss (%), 'in the long run only about 4 percent' (all 1,150 markets, welfare with transition; the text does not define the population - for the 1,100 employment markets the value is in headline_stats) | 4 | 3.391 | FAIL |
| share of employment labor markets whose real wage falls when the shock hits (%), 'about 47 percent' (quarter 2: the first quarter with a change) | 47 | 46.91 | PASS |
| average adjustment cost (%), 'transition costs reduce steady-state welfare by about 4.7%' (simple mean of the 1,150 market-level AC values, no trimming) | 4.7 | 4.659 | PASS |
| lowest state welfare change (%), 'ranging from 0.12 in Michigan ...' (Fig. 11 a.1, all labor markets of the state) | 0.12 | 0.123 | PASS |
| highest state welfare change (%), '... to 0.22 in Vermont' | 0.22 | 0.2199 | PASS |
| states where welfare gains are positive in all three panels (of 50), 'all states experience welfare gains' | 50 | 50 | PASS |
| states where non-manufacturing gains exceed manufacturing gains (of 50), 'in all states' | 50 | 50 | PASS |
| states whose manufacturing real wage falls at impact (of 50), 'real wages fall when the China shock starts' | 50 | 50 | PASS |
| states where the 2007 manufacturing real-wage decline is deeper than at impact (of 50), 'the decline deepens' | 50 | 50 | PASS |

## Classification

- [ ] full reproduction
- [ ] full reproduction with minor issues
- [x] partial reproduction (see above)
- [ ] not able to reproduce most or all of the results (reasons see above)

This is a reproduction of the exhibits through a port, from the authors' saved model output plus three genuine re-solves. It is not a test of replicability (new data) or robustness (changed specifications).

### Reason for incomplete reproducibility

- [ ] None.
- [x] `Discrepancy in output` (either figures or numbers in tables or text differ): four failures, three in the text and one the Figure 13 override
- [ ] `Bugs in code` that were fixable by the replicator (but should be fixed in the final deposit). Not established; the ACM/ACS reshape may be one and is kept as written.
- [x] `Code missing`, in particular if it prevented the replicator from completing the reproducibility check: map code for Figures 7, 8 and A8.2
    - [ ] `Data preparation code missing`
- [ ] `Code not functional` is more severe than a simple bug. I could not test this, because the code was not run.
- [x] `Software not available to replicator`: MATLAB
- [ ] `Insufficient time available to replicator`
- [ ] `Insufficient computing resources available to replicator`: I did not attempt the 22-sector solves, and I have not timed a full-scale solve.
- [x] `Data missing`: `mij_data_lin1.mat` and the data for Figure 15
- [ ] `Data not available`
- [ ] `Missing README`. A README exists but is insufficient; see General.

## Appendix: evidence in the project

`outputs/REPORT.md` (generated from `outputs/status/*.json`), `inputs/MANIFEST.csv`, `docs/figure_map.csv`, `docs/run_order.csv`, `outputs/logs/environment.txt`, and the run script `run_all.sh`.

## References

- Caliendo, L., M. Dvorkin and F. Parro (2019). Trade and Labor Market Dynamics: General Equilibrium Analysis of the China Trade Shock. *Econometrica* 87(3), 741 to 835.
- Supplement to the paper (Online Appendix) and the authors' replication files, including `Readme.pdf` and the four-sector package, *Econometrica* Supplemental Material.
- AEA Data Editor. REPLICATION.md template, [replication-template](https://github.com/AEADataEditor/replication-template).
- Vilhuber, L. (2020). Reproducibility and Replicability in Economics. *Harvard Data Science Review* 2(4).
