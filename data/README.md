# Data

I can't post the data these scripts run on, so this folder is empty on purpose. Two sources are needed, and the
second one only for one small piece of the project.

## 1. The authors' replication package

Caliendo, Dvorkin and Parro (2019), *Econometrica* 87(3), 741–835, [doi:10.3982/ECTA13758](https://doi.org/10.3982/ECTA13758).
The zip with the MATLAB code and data sits under "Supplemental Material" on the Econometric Society's page for the article
(the folder is called `13758_Data_and_Programs`). Unzip it anywhere. Roughly 1 GB once unzipped, and it contains five
or six `.mat` files between 200 and 700 MB.

You also want the paper and its online supplement as PDFs (`CDP.pdf`, `ECTA13758SUPP.pdf`); the figure-digitising stage
of the replication reads them.

What reads what:

| Folder | Needs | How to point it there |
|---|---|---|
| `replication/` | most of the package, plus the two PDFs | `python3 replication/tools/populate_inputs.py <package folder> [<folder with the PDFs>]`, then `export CDP_SUPPLEMENT=<package folder>` for the files over 100 MB |
| `exact-solution/` | `time_varying_fundamentals/` (it reads `Baseline_economy/` and `Counterfactual_economy/`) | `export CDP_TVF_DIR=<package folder>/time_varying_fundamentals` |
| `nu-estimation/estim_cdp.py` | `time_varying_fundamentals/Dispersion_of_taste_shocks/` (`mij_data_lin1.mat`, `W.txt`, ...) | pass the folder as the first argument |
| `nu-estimation/four-sector-sensitivity/` | the authors' four-sector example (`CDP_codes_four_sectors`), also on the article page | `export CDP_DIR=<folder>` or run the replication's `fourSector` stage once |

## 2. IPUMS USA, American Community Survey extracts

Only for `nu-estimation/state-flows/`, the state-to-state migration estimate that didn't work out.
Free account at [usa.ipums.org](https://usa.ipums.org). I made three extracts (ACS samples 2005–2011, 2012–2019 and
2021–2024; the estimation itself only uses 2005–2019) with these variables, in `.csv.gz`:

`YEAR SAMPLE SERIAL CBSERIAL HHWT CLUSTER STATEFIP STRATA GQ PERNUM PERWT SEX AGE RACE RACED HISPAN HISPAND EDUC EDUCD EMPSTAT EMPSTATD CLASSWKR CLASSWKRD WKSWORK2 UHRSWORK INCWAGE MIGRATE1 MIGRATE1D MIGPLAC1 QMIGPLC1`

(the script only reads 17 of those; the rest are the default companions.) Put the files in `data/ipums/`.
Together they were about 600 MB compressed. IPUMS asks that you not redistribute extracts, which is why none are here.

## Where things end up

```
data/
  README.md        this file
  ipums/           (you create) the three usa_*.csv.gz files
  ipums_work/      (created by nu-estimation/state-flows/ingest.py, ~1.4 GB) flow counts and wage samples
```
Everything in `data/` except this file is git-ignored.
