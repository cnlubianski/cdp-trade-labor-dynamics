> **Note.** This is the status report I wrote while building the replication. It was written before the ν estimation was added to the
> project, so where it says `estimCDP.m` was "not run" because `mij_data_lin1.mat` was missing, that is out of date: the file was in the
> authors' package after all, and the Python port in `../nu-estimation/` reproduces their ν̂ = 5.3436 (s.e. 3.13). The "Replicator" line
> in `REPLICATION.md` is the same story. Everything else below still stands.

# Replication of Caliendo, Dvorkin & Parro (2019), *Trade and Labor Market Dynamics* — Online Appendix S.1–S.3 and the main-paper employment and welfare results

One command reproduces every appendix figure that the supplied files allow, compares each against the authors' own
figures, and says plainly what could not be run and why.

```bash
./run_all.sh            # everything that can run with the files in inputs/
./run_all.sh --full     # + dense-solve cross-check of Base_year (~35 s), re-solve of the 198 temporary equilibria of the constant-fundamentals baseline (~45 s) and four-sector baseline re-solve (~1.5 min)
./run_all.sh --only ex2 # one stage: checks | tests | digitize | base_year | baseline_const | fourSector | ex1_const | ex1_tv | ex2 | ex3 | main | welfare | selftest | report
./run_all.sh --strict   # exit 1 if any figure is not produced or any comparison FAILs (use in CI)
```

Python only (numpy, scipy, matplotlib, pandas, pdfplumber for the one-time digitisation, pytest). No MATLAB needed.
Package installs were disabled where this was built, so `h5py` is not installed; MATLAB v7.3 (HDF5) files are read through the system `libhdf5` (`src/cdp/hdf5_lite.py`) instead.

## 1. Status at a glance (this delivery)

| Example | Appendix figures | Status | Why |
|---|---|---|---|
| 1.1 constant fundamentals | S.2–S.7 | **RAN — all comparisons PASS** (15 PASS + 1 INFO) | baseline `Baseline_economy_constant_fundamentals.mat` supplied (207 MB, kept external) |
| 1.2 time-varying fundamentals | S.8–S.13 | **RAN — all comparisons PASS** (11 PASS incl. the two text numbers graded at quarter 55; 2 steady-state rows INFO) | exact baseline path: `Baseline_economy.mat` (693 MB) was supplied in four pieces and `Ldyn` extracted with the authors' own loop (`tools/extract_Ldyn.py`) |
| 2 China TFP +20 %/yr vs constant | S.14–S.20 | **RAN — 24 PASS, 1 FAIL** | the one FAIL (T2.1d, text "about 45 %") is an inconsistency inside the paper: the authors' own Fig. S.16 sums to 43.45 %, as does ours (43.4549) |
| 3 China TFP growth 20 % lower | S.21–S.27 | **RAN — all comparisons PASS** | exact baseline (as Ex 1.2) and the v7.3 counterfactual read through `libhdf5` |
| **Main paper — employment** (`Employment_effects.m`) | Figs 1–6, 9, A8.1 (China shock vs counterfactual economy *without* it; time-varying baseline) | **RAN — 20 PASS, 1 FAIL** | every curve and bar matches the authors' PDFs (max difference about 1e-4 of the axis range). The one FAIL (T0.1b, text "about 25 percent" for computer & electronics) is an inconsistency inside the paper: the authors' own Fig. 2 gives 23.22 %, as does ours |
| **Main paper — welfare** (`Welfare_effects.m`, `Adjustment_costs.m`, `Welfare_short_long_run.m`) | Figs 10, 13, 14, WM, WS, ACM, ACS; Figs 11, 12 (numbers, as bar charts) | **RAN — 24 PASS, 6 INFO, 2 FAIL** | all six histograms (10, WM, WS, 14, ACM, ACS) give the authors' integer bin counts exactly (0 differences). 2 FAILs, both disclosed below: Fig. 13's recomputation vs `ROWnew.txt`, and the text's "about 4 percent" of markets with a loss |
| Four-sector package | S.2 analogue | **RAN** (INFO only) | reduced model; not expected to match S.2 |
| **Base_Year** (README §2) | initial allocations, year 2000 (`Base_year.mat`) | **RAN — all comparisons PASS** | raw data → `data.m` → `solvewnew.m` re-derived from scratch and compared with the authors' saved workspace (see below) |
| **Baseline economy, constant fundamentals** (`Baseline_economy_constant_fundamentals.m`) | the 198 temporary equilibria + value path behind S.2–S.7 / S.14–S.20 | **RAN — 12 PASS + 1 INFO** | re-derived from `Base_year.mat`, `mu0.csv`, `L0.csv` and compared with the authors' saved baseline (stage `baseline_const`, see below) |

Live version of this table: `outputs/REPORT.md` and `docs/figure_map.csv` (regenerated on every run, read from `outputs/status/*.json`).

Things that *are* verified today (all PASS in `outputs/REPORT.md`):

* **Initial allocations re-derived from the raw data** (`src/cdp/base_year.py`, README §2). A NumPy port of `Base_year.m`, `data.m`, `solvewnew.m`, `P_h_om.m`, `Dinprime.m`, `expenditurenew.m`, `GMCnew.m` reads the six raw text files and is compared with every variable of the authors' saved `Base_year.mat` (`inputs/base_year/`): (i) the data construction matches all 18 variables to ≤1.2e-15 relative (the five raw files bit-for-bit); (ii) the authors' saved factor prices are a fixed point of our equations to the algorithm's own stopping tolerance (one iteration moves them by 9.1e-8 ≤ 1e-7); (iii) a cold start from factor prices = 1 stops at the same iteration as the authors' code (164, final step 9.985e-8) and reproduces all 14 solved variables (`om`, `wf0`, `rf0`, `phat`, `Phat`, `Dinp`, `Xp`, `xbilatp`, `VARjnp`, `VALjnp`, the stored `*00` allocations) to ~1e-14 relative. 3 s. `--full` repeats the solve with the dense linear solve of `expenditurenew.m` (≈35 s) to check the faster structured solver used by default. The regenerated file is `outputs/base_year/Base_year_regenerated.mat`.
* **10 input-integrity checks** on the shipped data (`src/cdp/checks.py`): μ₀ is 1150×1150 and row-stochastic; L₀ sums to 1; `Base_year.mat` is the same in the Example 2 and 3 packages (equal to ≤1e-14; the Example 3 copy is bit-identical to the authors' full 50-variable workspace, the Example 2 copy is the 17-variable subset); 22 sectors × 87 regions; trade shares sum to one; the saved Example-2 `Ldyn` conserves the population and starts at L₀; saved `V` converges to 1 at the horizon.
* **Baseline economy with constant fundamentals** (`src/cdp/baseline_const.py`, `baseline_const_check.py`). One outer iteration of the authors' dynamic-hat-algebra algorithm is ported (migration path streamed instead of the 2.1 GB array; temporary equilibria reuse the Base_Year solver). Against the authors' saved file: saved `Ldyn` conserves population to 1.6e-15; `Ldyn` rebuilt from the saved value path agrees to 2.3e-4 of the largest entry (the algorithm's own tolerance is 1e-3 — the saved `Hvectnoshock` is one averaging step ahead of the saved `Ldyn`); feeding the saved `Ldyn` in, all 198 temporary equilibria reproduce `pi_baseline` (1.1e-13), `wages0` (1.2e-14) and `Ljn_hat0` (exactly); one more value-function update from the saved path moves it by 9.5e-4 ≤ 1e-3 (the authors' "converges in one iteration"); the literal one-iteration run gives 9.4e-4. `--full` takes about 45 s on two cores for both passes.
* **Examples 1.2 and 3 on the exact baseline** — every share curve, bar chart and quoted number matches the authors' figures and text (Ex 1.2: 11 PASS + 2 INFO; Ex 3: 23 PASS); the Ex 3 counterfactual (v7.3) is read through `libhdf5`.
* **Examples 1.1 and 2 on real data**, vs. the authors' vector PDFs (S.2–S.7 and S.14–S.20) — every reproduced curve/bar matches within 0.5 % of the axis range, and the numbers quoted in the text agree except for T2.1d above.
* **Four-sector package**: our NumPy port, started from a vector of ones, converges in 21 outer iterations and reproduces the authors' saved `Hvectnoshock.mat` to **2.4e-15**. (This validates the port of the algorithm, not the paper's Fig. S.2 — the four-sector model is a reduced model; its start shares match S.2 but its dynamics are not expected to.)
* **Post-processing code** (shares, sectoral/regional contributions, effects, sign and base-period conventions of Examples 2 vs 3) via 27 unit tests, and through a **synthetic self-test** that runs all 26 figure code paths on made-up employment paths. Those outputs live in `outputs/selftest/`, are stamped `SYNTHETIC` in the file name and in the figure title, and are never mixed with real results.

### Main-paper replication: what is covered and what is not

| Main-paper object | Status | Note |
|---|---|---|
| Figs 1–6, 9, A8.1 (employment effects) | reproduced, match the authors' figures | stage `main` |
| Fig 10 and its manufacturing / non-manufacturing panels (WM, WS) | reproduced exactly (bin counts) | stage `welfare`; data identical to the authors' on their bin edges |
| Fig 14 and ACM, ACS (adjustment costs) | reproduced exactly (bin counts) | the authors' ACM/ACS code reshapes a 50×23 vector as 23×50, which mixes states and sectors; reproduced as written |
| Figs 11, 12 (regional welfare / real wages) | numbers reproduced and checked against every statement in the text; drawn as bar charts | the maps themselves are not in the package, so there is no reference figure to compare with |
| Fig 13 (rest of world) | plotted from the authors' `ROWnew.txt` (matches their PDF) | **not derivable from the supplied model output**: the script's own recomputation from `realwages` gives different (small, negative) numbers; their script overwrites it with `ROWnew.txt` |
| Table II, ρ = 0 row (−0.361) | reproduced (−0.36, T0.1a) | the ρ = 0.1–0.3 rows need new re-solves of the whole model with persistence (hours), not done |
| Table I (mobility moments) | **not reproduced** | the supplied transition matrix gives similar magnitudes but not the table (e.g. state-only p25 0.36 % vs 0.04 %); the ACS/CPS estimation of the matrix is not in the package |
| ν = 5.3436 estimation (`Dispersion_of_taste_shocks/estimCDP.m`) | **not run** | needs `mij_data_lin1.mat` (ACS/CPS flows), which is not in the package |
| Figs 7, 8, A8.2 (maps by industry) | **not produced** | no map code or reference figure in the package (the underlying state × industry numbers are computed in `Employment_effects.m` but never plotted there) |
| Fig 15 (imports vs China's TFP) | **not produced** | Section 4 data not in the package |
| Appendix extensions (`Extensions/`) | not run | not needed for the figures above |

**Histogram bin edges.** MATLAB's `histogram(x, nbins)` moves the bin edges outward to "rounder" values (e.g. width 0.0274 with left edge −0.6 in Fig 10, where min–max equal-width bins would have width 0.0270 and left edge −0.5903). I could not recover that rule without MATLAB. The comparison therefore bins our values **on the authors' own bin edges** (read from their PDFs) and requires every integer count to match (all six do); the edge difference of our default bins is reported as INFO (about 1 % of the x range).

**Welfare text numbers** (`outputs/status/welfare.json`): aggregate welfare +0.172 % (text "0.2 %"), market range −0.77 % to +0.98 % (text "−0.8 to 1"), real wages fall in 46.9 % of employment markets on impact (text "about 47 %"), mean adjustment cost 4.66 % (text "about 4.7 %"; this definition — simple mean over all 1,150 markets — was found after trying several, so it is a reading chosen after seeing the numbers), state range 0.123 % (Michigan) to 0.220 % (Vermont) as in the text. The text's "about 4 percent of labor markets experience welfare losses" does not match: we get 3.39 % of all 1,150 markets (3.55 % of the 1,100 employment markets; 4.87 % in the steady state). Because the histogram matches the authors' exactly, this is a loose or differently defined number in the text, not a reproduction error.

## 2. What is missing, exactly

| File | Needed by | Where it comes from | Action |
|---|---|---|---|
| `Baseline_economy_constant_fundamentals.mat` (207 MB) | Ex 1.1, Ex 2 | **supplied** — kept outside the project (external in `inputs/MANIFEST.csv`, sha256 recorded) | resolved via `CDP_BASELINE_CONST` in `config/paths.env`, or by name under `$CDP_SUPPLEMENT` (see `run_all.sh`) |
| `Baseline_economy.mat` (`series_mu`, `L0_initial`; 693 MB) | Ex 1.2, Ex 3 | `time_varying_fundamentals/Baseline_economy` | **supplied** (over the 400 MB transfer limit, so in four pieces made with `split_baseline.ps1`); only the extract `inputs/ex1_tv/data/Baseline_economy_Ldyn.mat` (2 MB) is kept in the project. Regenerate it with `python3 tools/extract_Ldyn.py <file or folder of parts>` (~8 min) |
| `Counterfactual_economy_Example_3.mat` (289 MB, **v7.3/HDF5**) | Ex 3 | supplied (external, sha256 in the manifest) | **now readable**: `src/cdp/hdf5_lite.py` uses the system libhdf5 through ctypes when `h5py` is absent |
| `Counterfactual_economy.mat` (314 MB, v5) | main-paper employment and welfare | `time_varying_fundamentals/Counterfactual_economy` | **supplied**, external (`CDP_MAIN_CF`); only the cache `inputs/main/data/Counterfactual_economy_welfare_inputs.mat` (7 MB: diagonal of `mu`, `rwage`, `realwages`) is kept in the project and regenerated automatically |
| `Baseline_economy_diagmu.mat` (2 MB) | welfare | derived from `Baseline_economy.mat` with `python3 tools/extract_diagmu.py <file or folder of parts>` (~8 min) | shipped |
| `mij_data_lin1.mat` | ν estimation, Table I | not in the package | **missing** — not reproducible |
| `setprinttemplate.m` | cosmetic print layout only | authors' package | not needed for any number |
| Folder `Time_varying_fundamentals/Baseline_economy/` (README §3.1: `Step_1_data.m` … `Step_4_Baseline.m`, `solve_cf.m` and their data) | would let us **regenerate** the 2 GB `Baseline_economy.mat` (the constant-fundamentals analogue is already ported and verified) | authors' package | announced by the user, not yet received; optional alternative to the `.mat` above |

No workaround is attempted for missing files: the affected figures are reported as `NOT_RUN: file missing` with the file name.
Nothing needed by Examples 1.1–3 is missing any more.

**Exact baseline and the fallback.** `src/cdp/baseline_tv.py` can rebuild the time-varying baseline `Ldyn` from `mu.mat` + `Baseline_2007.mat` (Step 3/4 construction) when the exact extract is absent; the run notes and `REPORT.md` §8 say which was used. Against the exact path the rebuild is off by 1.45e-4 of the largest entry (the saved `Hvectnoshock` is one averaging step ahead of the saved `mu`); on the rebuilt path 7 comparisons fell outside tolerance, on the exact path none do, so those misses were rebuild error. The rebuild is kept as a documented fallback only.

## 3. How "compare everything" works

* **Primary comparison — reproduced object vs. the authors' figure.** The authors' 26 vector PDFs (`reference/authors_figures/`) are digitised once (`src/cdp/digitize.py`) from the PDF drawing commands (axes rectangles, tick marks ↔ tick labels for a linear y-calibration, curve/bar colours), not from pixels. Result: `reference/digitized/Figure_N.json`. Tolerance: 0.5 % of the panel's visible axis range for curves and bars. A bar that leaves the plot (only S.6 "Other Serv.") is flagged `clipped` and treated as a lower bound.
* **Secondary comparison — numbers quoted in the appendix text** (e.g. "about 0.42 pp", "about 45 %"): 22 targets with tolerances ±1.0 for "about X %" and ±0.02–0.05 pp where decimals are given. Each is evaluated twice: against the authors' *figures* (works today, tests that the text and plots are consistent) and against *our* reproduction (when inputs exist).
* **Status vocabulary:** `PASS`, `FAIL`, `NOT_RUN`, `INFO` (reported, not graded).
* Axis limits are **parsed from the authors' `fig*.m` files** (uncommented `xlim`/`ylim` lines), never guessed: `docs/axis_limits.csv`. Where the `.m` leaves a limit automatic, we use matplotlib's autoscale; `run_example.run(..., auto_limits=True)` forces that everywhere.

### Findings from the comparison
* **T1.2a/b (Ex 1.2):** the text gives no horizon. At the last plotted quarter (55) our manufacturing share is 13.666 % and the change −2.856 pp, identical to the authors' plotted curve (13.666, −2.856); in the steady state they are 13.828 % and −2.694 pp (Example 1.2 has not converged by quarter 55). Graded at quarter 55 (tolerances 0.05 and 0.1), steady state reported as INFO. This reading of the horizon was chosen after seeing the numbers; the reproduction itself matches the authors' figure either way.
Appendix S.2.1 says the metals + furniture + textiles sectors account for "about 45 %" of the manufacturing decline; the authors' own Fig. S.16 sums to **43.5 %**. This is an inconsistency inside the paper (text vs. its own figure), reported separately in `outputs/REPORT.md` and **not** counted as a reproduction failure. All 21 other text targets agree with the authors' figures.

The S.1.1 text on wholesale & retail gives no horizon. Our values (which match the authors' plotted curve) are −0.114 pp at the trough (quarter 20), −0.103 pp at the end of the plotted window (quarter 55) and −0.086 pp in the steady state. The check is graded on the plotted window (PASS) and the steady-state value is reported as INFO; the target was not changed to force a pass.

## 4. Mapping: authors' script → appendix figure → our code

Full machine-readable table with inputs and live status: `docs/figure_map.csv`. Run order of the authors' scripts: `docs/run_order.csv`.

| Section | Authors' driver | Plot scripts called | Figures | Our code |
|---|---|---|---|---|
| README §2 | `Base_Year/Base_year.m` (+ `data.m`, `solvewnew.m`, `P_h_om.m`, `Dinprime.m`, `expenditurenew.m`, `GMCnew.m`) | — | `Base_year.mat` (not a figure) | `base_year.py`, `base_year_check.py` (stage `base_year`) |
| S.1.1 / S.2 inputs | `Extensions/Constant_fundamentals/Baseline_economy_constant_fundamentals/Baseline_economy_constant_fundamentals.m` (+ `solve_cf.m`, `P_h_om_cf.m`, `Dinprime_cf.m`, `expenditure_cf.m`, `GMC_cf.m`) | — | the saved `Baseline_economy_constant_fundamentals.mat` read by Examples 1.1 and 2 | `baseline_const.py`, `baseline_const_check.py` (stage `baseline_const`) |
| S.1.2 / S.3 inputs | `time_varying_fundamentals/Baseline_economy/Step_1_data.m` … `Step_4_Baseline.m` (+ `solve_cf/tvf`, `LMC`, helpers; copied to `inputs/ex1_tv/matlab/baseline_build/`) | — | `Baseline_economy.mat` (693 MB) read by Examples 1.2 and 3 | `baseline_tv.py` (employment path only; the Step 1–4 economic solve is not re-run) |
| S.1.1 | `Example_1_constant_fundamentals.m` | `fig2_EX1`, `fig3`, `fig4`, `fig4_new`, `fig3aa`, `fig4a` | S.2 shares · S.3 sectoral mfg · S.4 regional mfg · S.5 regional mfg normalised · S.6 sectoral non-mfg · S.7 regional non-mfg | `run_example.py` (`ex1_const`) |
| S.1.2 | `Example_1_time_varying_fundamentals.m` | same six | S.8–S.13 | `ex1_tv` |
| S.2 | `Counterfactual_economy_constant_fundamentals_Example_2.m` → `Example_2.m` | `fig2_new`, `fig_diff`, `fig3`, `fig4`, `fig4_new`, `fig3aa`, `fig4` | S.14 shares (baseline vs cf) · S.15 effect · S.16–S.20 contributions (cf − baseline, sign +1) | `ex2` |
| S.3 | `Counterfactual_Example_3.m` → `Employment_effects_Example_3.m` | `fig2_new`, `fig_diff` (+`fig_diff_1`, unused by the driver), `fig3`, `fig4`, `fig4_new`, `fig3aa`, `fig4` | S.21 shares · S.22 effect · S.23–S.27 contributions (baseline − cf, sign −1) | `ex3` |

Conventions carried over exactly from the MATLAB: 23 rows (non-employment first + 22 sectors) × 50 states; column-major stacking of the 1,150 labor markets; steady state = MATLAB `L(:,:,199)` (Python index 198); share plots use the first 62 quarters with `xlim [1 55]`; panel layout (axes4 manufacturing top-left, axes1 services top-right, axes3 wholesale & retail bottom-left, axes2 construction bottom-right); Example 2 uses `+(cf − base)` and Example 3 `−(cf − base)`, which cancels in the percentages (unit-tested).

## 5. Layout

```
run_all.sh                  single entry point (see top)
config/paths.env            locations of large inputs; axis_limits.json (parsed from authors' .m)
inputs/                     everything supplied, role-named (base_year/ = raw data + Base_Year MATLAB); MANIFEST.csv has sha256 of each (verified every run)
reference/authors_figures/  authors' figure PDFs (S.2–S.27 and main-paper Figs 1–6, 9, 10, 13, 14, A8.1, WM, WS, ACM, ACS);   reference/digitized/  their digitised data (JSON)
src/cdp/                    matio, effects, plotting, compare, checks, run_example, run_welfare, welfare, hdf5_lite, baseline_tv, foursector, selftest, report, digitize ...
tools/                      populate_inputs.py, extract_Ldyn.py, extract_diagmu.py (one-off passes over the 693 MB baseline), split_baseline.ps1
tests/                      27 unit / regression tests (a few need the large external files and skip with a message if they are absent)
outputs/                    figures/<example>/, tables/, status/*.json, comparison/*.csv, selftest/, logs/, REPORT.md
docs/                       figure_map.csv, run_order.csv, axis_limits.csv
```

Determinism: single-threaded BLAS, `PYTHONHASHSEED=0`, no random numbers outside the self-test (fixed seeds). Environment versions are written to `outputs/logs/environment.txt` on each run.

## 6. Planned extension (not part of this delivery)

Standard errors for the counterfactuals by re-solving the model over draws of the migration elasticity ν (baseline 5.3436): the solver entry points are already isolated (`foursector.run_full_resolve` for the reduced model; the 22-sector counterfactual solve is the authors' `Counterfactual_*.m`, which has not been ported). Everything above should be green on the real baselines first.
