# Reproduction report

Generated 2026-11-15 21:29.  Everything below is read from `outputs/status/*.json`; nothing is hand-written.

## 1. Input availability

| example | input | status | note |
|---|---|---|---|
| base_year | xbilat.txt | **present** |  |
| base_year | IO_tables.txt | **present** |  |
| base_year | GO.txt | **present** |  |
| base_year | gamma.txt | **present** |  |
| base_year | B.txt | **present** |  |
| base_year | B_row.txt | **present** |  |
| base_year | Base_year.mat | **present** |  |
| ex1_const | baseline path: Baseline_economy_constant_fundamentals.mat | **present** |  |
| ex1_tv | baseline path: Baseline_economy.mat | **missing** |  |
| ex1_tv |   or, rebuilt from: mu.mat | **present** |  |
| ex1_tv |   and: Baseline_2007.mat (Hvectnoshock) | **present** |  |
| ex1_tv |   or, exact small extract: Baseline_economy_Ldyn.mat | **present** |  |
| ex2 | baseline path: Baseline_economy_constant_fundamentals.mat | **present** |  |
| ex2 | Counterfactual_economy_constant_fundamentals_Example_2.mat | **present** |  |
| ex3 | baseline path: Baseline_economy.mat | **missing** |  |
| ex3 |   or, rebuilt from: mu.mat | **present** |  |
| ex3 |   and: Baseline_2007.mat (Hvectnoshock) | **present** |  |
| ex3 |   or, exact small extract: Baseline_economy_Ldyn.mat | **present** |  |
| ex3 | Counterfactual_economy_Example_3.mat | **present** | MATLAB v7.3 (HDF5), read through the system libhdf5 (h5py not installed) |
| main | baseline path: Baseline_economy.mat | **missing** |  |
| main |   or, rebuilt from: mu.mat | **present** |  |
| main |   and: Baseline_2007.mat (Hvectnoshock) | **present** |  |
| main |   or, exact small extract: Baseline_economy_Ldyn.mat | **present** |  |
| main | Counterfactual_economy.mat (without the China shock) | **present** |  |
| welfare | baseline path: Baseline_economy_diagmu.mat (diagonal of the baseline migration matrices; or the 693 MB Baseline_economy.mat) | **present** |  |
| welfare |   and: Counterfactual_economy_welfare_inputs.mat (cache of mu-diagonal, rwage, realwages; or the 314 MB Counterfactual_economy.mat) | **present** |  |
| welfare |   and: L0_zero_nonem.csv (initial employment) | **present** |  |
| welfare |   and: ROWnew.txt (authors' rest-of-world welfare) | **present** |  |

## 2. Appendix figures

| figure | what | status | missing |
|---|---|---|---|
| Figure S.2 | Employment shares, constant 2000 fundamentals | RAN |  |
| Figure S.3 | Sectoral contribution to manufacturing decline | RAN |  |
| Figure S.4 | Regional contribution to manufacturing decline (%) | RAN |  |
| Figure S.5 | Regional contribution normalised by employment share | RAN |  |
| Figure S.6 | Sectoral contribution to non-manufacturing increase | RAN |  |
| Figure S.7 | Regional contribution to non-manufacturing increase | RAN |  |
| Figure S.8 | Employment shares, 2000-2007 actual fundamentals | RAN |  |
| Figure S.9 | Sectoral contribution to manufacturing decline | RAN |  |
| Figure S.10 | Regional contribution to manufacturing decline (%) | RAN |  |
| Figure S.11 | Regional contribution normalised by employment share | RAN |  |
| Figure S.12 | Sectoral contribution to non-manufacturing increase | RAN |  |
| Figure S.13 | Regional contribution to non-manufacturing increase | RAN |  |
| Figure S.14 | Employment shares: baseline vs +20% China TFP | RAN |  |
| Figure S.15 | Effect on employment shares (counterfactual - baseline) | RAN |  |
| Figure S.16 | Sectoral contribution to manufacturing decline | RAN |  |
| Figure S.17 | Regional contribution to manufacturing decline (%) | RAN |  |
| Figure S.18 | Regional contribution normalised by employment share | RAN |  |
| Figure S.19 | Sectoral contribution to non-manufacturing increase | RAN |  |
| Figure S.20 | Regional contribution to non-manufacturing increase | RAN |  |
| Figure S.21 | Employment shares: actual vs 20% less China TFP growth | RAN |  |
| Figure S.22 | Effect on employment shares (counterfactual - baseline) | RAN |  |
| Figure S.23 | Sectoral contribution to manufacturing increase | RAN |  |
| Figure S.24 | Regional contribution to manufacturing increase (%) | RAN |  |
| Figure S.25 | Regional contribution normalised by employment share | RAN |  |
| Figure S.26 | Sectoral contribution to non-manufacturing | RAN |  |
| Figure S.27 | Regional contribution to non-manufacturing (%) | RAN |  |
| Fig. 1 | Effect of the China shock on employment shares (actual - without shock) | RAN |  |
| Fig. 2 | Sectoral contribution to the manufacturing decline due to the China shock | RAN |  |
| Fig. 3 | Regional contribution to the manufacturing decline (%) | RAN |  |
| Fig. 4 | Regional contribution normalised by employment share | RAN |  |
| Fig. 5 | Sectoral contribution to the non-manufacturing increase | RAN |  |
| Fig. 6 | Regional contribution to the non-manufacturing increase (%) | RAN |  |
| Fig. 9 | Effect of the China shock on the non-employment share | RAN |  |
| Fig. 10 | Welfare change of the China shock, all 1,150 labor markets (%) | RAN |  |
| Fig. 13 | Welfare change in the rest of the world (%) | RAN |  |
| Fig. 14 | Adjustment costs as a share of the long-run welfare gain, all labor markets (%) | RAN |  |
| Fig. A8.1 | Employment shares: actual vs without the China shock | RAN |  |
| Fig. ACM | Adjustment costs, manufacturing (%) | RAN |  |
| Fig. ACS | Adjustment costs, non-manufacturing (%) | RAN |  |
| Fig. WM | Welfare change, manufacturing labor markets (%) | RAN |  |
| Fig. WS | Welfare change, non-manufacturing labor markets (%) | RAN |  |
| Fig. 11 | Long-run welfare by state (bar chart of the numbers; the package has no map code or reference PDF) | RAN |  |
| Fig. 12 | Manufacturing real wage change by state, at impact and 2000-2007 (bar chart of the numbers; no map code or reference PDF) | RAN |  |
| Fig. 7 | Regional manufacturing employment declines by industry (maps) | NOT_RUN: not reproducible from the supplied files | map code / data not in the package |
| Fig. 8 | Regional non-manufacturing employment increases by industry (maps) | NOT_RUN: not reproducible from the supplied files | map code / data not in the package |
| Fig. 15 | Actual and predicted changes in imports vs China's TFP (needs the import/TFP data of Section 4, not supplied) | NOT_RUN: not reproducible from the supplied files | map code / data not in the package |

## 3. Comparison tallies

| group | PASS | FAIL | NOT_RUN | INFO |
|---|---|---|---|---|
| input checks | 10 | 0 | 0 | 0 |
| authors' figure / paper text vs reproduction | 117 | 4 | 0 | 9 |
| paper text vs authors' own figures | 23 | 2 | 0 | 3 |
| initial allocations (Base_Year: raw data -> Base_year.mat) | 47 | 0 | 0 | 1 |
| baseline economy, constant fundamentals (re-derived) | 12 | 0 | 0 | 1 |
| four-sector package | 1 | 0 | 0 | 4 |

## 4. Failures

Reproduction vs. authors' figures / saved files, and input-integrity checks:

- **ex2 / T2.1d[replication]** (authors' figure / paper text vs reproduction): metals+furniture+textiles share (%), 'about 45%' (S.2.1 p.10) — 43.45490707375642 vs 45.0 (tol 1.0). 
- **main / T0.1b[replication]** (authors' figure / paper text vs reproduction): computer & electronics share of the manufacturing decline (%), 'about 25 percent' (main text p.28) — 23.22061292332462 vs 25.0 (tol 1.0). 
- **welfare / Fig. 13/ROWnew.txt vs recomputed** (authors' figure / paper text vs reproduction): max |ROW recomputed from realwages (Welfare_effects.m lines 'statROW') - ROWnew.txt| in pp; the authors' script overrides the recomputed vector with ROWnew.txt before plotting — 1.411456764055757 vs 0.0 (tol 0.005). informational if it fails: shows which of the two the published figure used
- **welfare / T5.1d[replication]** (authors' figure / paper text vs reproduction): share of labor markets with a welfare loss (%), 'in the long run only about 4 percent' (all 1,150 markets, welfare with transition; the text does not define the population - for the 1,100 employment markets the value is in headline_stats) — 3.3913043478260874 vs 4.0 (tol 0.5). 

### Inconsistencies inside the paper itself (authors' text vs authors' own figures)

- **ex2 / T2.1d[authors-fig]**: metals+furniture+textiles share (%), 'about 45%' (S.2.1 p.10) — figure gives 43.45, text says 45.0 (tol 1.0). Not a reproduction failure.
- **main / T0.1b[authors-fig]**: computer & electronics share of the manufacturing decline (%), 'about 25 percent' (main text p.28) — figure gives 23.22, text says 25.0 (tol 1.0). Not a reproduction failure.

## 5. Four-sector package

- Full baseline re-solve (200 periods, 21 outer iterations from a vector of ones): max |difference| to the authors' saved `Hvectnoshock` = 2.4e-15 (88s).  Port reproduces the authors' four-sector code.

## 6. Initial allocations (README section 2: Base_Year/)

- Raw text files -> `data.m` -> year-2000 equilibrium (`solvewnew.m`), ported to NumPy and compared with the authors' saved `Base_year.mat`: **47 of 48 comparisons PASS**.
- Data construction: worst relative difference 1.2e-15 over 13 variables (rounding).
- Equilibrium re-solved from factor prices = 1: 164 wage iterations; worst relative difference to the saved solution 2.8e-14 over 14 variables.
- Dense-solve cross-check (`--full`): worst relative difference between the dense-solve and the structured-solver re-solves 2.8e-14.

## 7. Constant-fundamentals baseline economy (Baseline_economy_constant_fundamentals.m)

- **12 of 13 comparisons PASS** (0 not run).
- Ldyn rebuilt from the saved value path: max difference 2.3e-04 of the largest entry (expected: within the algorithm's 1e-3 tolerance).
- 198 temporary equilibria re-solved with the saved Ldyn: pi_baseline 1.1e-13, wages0 1.2e-14 relative difference to the saved arrays; one further outer iteration moves the value path by Ymax = 9.5e-04 (literal run: 9.4e-04; the algorithm stops at 1e-3).

## 8. How the time-varying baseline (Examples 1.2 and 3) was obtained

- **ex1_tv** (RAN): baseline employment path read from Baseline_economy_Ldyn.mat: Ldyn computed with the authors' own loop from the full Baseline_economy.mat (tools/extract_Ldyn.py); exact, not rebuilt
- **ex3** (RAN): baseline employment path read from Baseline_economy_Ldyn.mat: Ldyn computed with the authors' own loop from the full Baseline_economy.mat (tools/extract_Ldyn.py); exact, not rebuilt
- **main** (RAN): baseline employment path read from Baseline_economy_Ldyn.mat: Ldyn computed with the authors' own loop from the full Baseline_economy.mat (tools/extract_Ldyn.py); exact, not rebuilt
