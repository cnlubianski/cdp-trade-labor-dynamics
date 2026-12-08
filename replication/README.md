# Replication of Caliendo, Dvorkin and Parro (2019)

A Python port of the pieces of the authors' MATLAB package that the online appendix (S.1 to S.3) and the main-paper
employment and welfare results need, and a script that compares what comes out against the authors' own figures.

```
python3 tools/populate_inputs.py /path/to/13758_Data_and_Programs /path/to/folder/with/the/pdfs
./run_all.sh                  # about a minute
./run_all.sh --full           # also re-solves the constant-fundamentals baseline and the four-sector baseline (several more minutes)
./run_all.sh --only ex2       # a single stage; the stage names are at the top of run_all.sh
```

The first line copies the files this needs into `inputs/` after checking each one's sha256 against
[`inputs/MANIFEST.csv`](inputs/MANIFEST.csv). The authors' files are not in this repo. Anything over 100 MB is left where it
is, and `run_all.sh` finds it if you `export CDP_SUPPLEMENT=/path/to/13758_Data_and_Programs`. A file that can't be found never
stops a run: the figures that need it are reported as `NOT_RUN` with the file's name.

Python only (numpy, scipy, matplotlib, pandas, plus pdfplumber for the digitising stage). I built this where `h5py` couldn't be installed, so the MATLAB v7.3 files
are read through the system `libhdf5` with a small ctypes wrapper (`src/cdp/hdf5_lite.py`); if `h5py` is there it is used instead.

## How it checks itself

Every figure and every number I could find quoted in the paper's text gets compared against the authors' version: curves
and bar heights are read out of the authors' vector PDFs (`src/cdp/digitize.py`) and compared within a fraction of the
axis range, histograms are compared on bin counts. Results are written to `outputs/status/*.json`, summarised in
`outputs/REPORT.md` and mapped figure by figure in `docs/figure_map.csv`.

I also re-derived a few intermediate objects from raw data rather than just reading them from the authors' `.mat` files:
the year-2000 initial allocations (`src/cdp/base_year.py`) and the 198 temporary equilibria of the
constant-fundamentals baseline (`src/cdp/baseline_const.py`). Both match the saved versions.

## Where it stands

Details are in [`STATUS.md`](STATUS.md) and the AEA-template report in [`REPLICATION.md`](REPLICATION.md). In short:

- reproduced: online-appendix Examples 1.1, 1.2, 2 and 3; main-paper Figures 1–6, 9 and A8.1 (employment) and Figures 10 and 14
  with their manufacturing / non-manufacturing panels; the numbers behind Figures 11 and 12 (drawn as bar charts, since the maps
  aren't in the package). Figure 13 is plotted from the authors' own `ROWnew.txt`, because I couldn't derive it from the model output;
- failing: a few comparisons, of which at least two are the paper's text disagreeing with its own figures;
- not reproduced: Table I, Figures 7, 8, A8.2 and 15, the ρ > 0 rows of Table II.

`STATUS.md` is the status report I wrote while building this, before I added the ν estimation, so where it says that
`estimCDP.m` was not run, that is out of date. The port in [`../nu-estimation/`](../nu-estimation) reproduces the authors' estimate.

## Layout

```
run_all.sh      entry point
config/         where the big inputs live (paths.env), axis limits for the plots
src/cdp/        the port: one module per piece of the model, plus the comparison and reporting code
tests/          unit tests (`python3 -m pytest tests`; a few skip when a large input is missing)
tools/          populate_inputs.py, and one-off scripts that extract small files from the 693 MB baseline
inputs/         MANIFEST.csv only, until you run populate_inputs.py
reference/      numbers digitised from the authors' figures
outputs/        what the last full run produced: figures, tables, logs, REPORT.md
```
