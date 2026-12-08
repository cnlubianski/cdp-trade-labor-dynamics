# Running the exact solver (setup, order of commands, what the code does)

This package re-solves the China-shock counterfactual of Caliendo, Dvorkin and Parro (2019, *Econometrica* 87(3)), "time-varying fundamentals" version, to a tight numerical tolerance. It does it for any value of the taste-dispersion parameter ν. The authors' MATLAB code stops at max|Y − V| < 1e-3 and a wage tolerance of 1e-7. At ν̂ = 5.3436 that leaves errors in the value path (up to 0.085) and in real wages (up to 1.6e-3), but the headline numbers turn out to be robust (see `VALIDATION.md`). Here both general-equilibrium problems (the 2007-forward baseline and the counterfactual) are solved by Newton–Krylov on the path of US real wages, with the value path solved *exactly* for given real wages and the temporary equilibria solved to 1e-12.

## Setup on Windows (once)

1. **Python.** In PowerShell: `python --version`. If it is missing or older than 3.10, install 64-bit Python 3.12 or 3.13 from python.org (tick "Add python.exe to PATH"). Then `python -m pip install numpy scipy matplotlib`. The code was validated with numpy 2.5.3 / scipy 1.18.1 on Python 3.13; `selftest.py` will tell you if your versions misbehave.
2. **Unzip** the package to a plain folder such as `C:\cdp\cdp_exact`, and write results to `C:\cdp\results` (not into a OneDrive-synced folder).
3. **The authors' data.** The code reads from the authors' `time_varying_fundamentals` folder (it contains `Baseline_economy\` and `Counterfactual_economy\`), part of the Econometrica replication package that you download yourself (see `../data/README.md`). Set `CDP_TVF_DIR` to that folder, e.g. `C:\path\to\13758_Data_and_Programs\time_varying_fundamentals`.
   Files read: `Baseline_economy\{mu.mat, Baseline_2000_2007_economy_actual.mat, Baseline_2007.mat, L0_zero_nonem.csv}` and `Counterfactual_economy\{Base_year.mat, Counterfactual_economy.mat}`. (`Baseline_economy.mat`, 693 MB, is not needed.) If a file is missing the code stops at once and names it.
4. **Keep the laptop awake** (the full grid takes many hours): plug in power; Settings → System → Power: screen and sleep "Never" when plugged in; Control Panel → Power Options → "Choose what closing the lid does" → "Do nothing" (plugged in); power mode "Best performance". Windows Update restarts can kill a run: set Active hours accordingly. If a run is interrupted, run the same command again: it resumes.

## Order of running (PowerShell, in `C:\cdp\cdp_exact`)

```powershell
$env:CDP_TVF_DIR = "C:\path\to\13758_Data_and_Programs\time_varying_fundamentals"
python selftest.py                                 # ~1-2 min: checks the installation against the authors' saved objects
python run_grid.py C:\cdp\results --jobs 4         # nu_hat first, alone; then chains of logit points (each warm-started from its neighbour) and the nested points share one pool of 4 jobs; SE table and figure when done
python se_propagate.py C:\cdp\results              # (run_grid already does this) delta-method and truncated-normal standard errors
python plot_grid.py C:\cdp\results                 # overview figure
python accuracy_checks.py value-path               # authors' V vs exact value path at their real wages  (also: wage-tol, chain, compare C:\cdp\results)
```
The environment variable lasts for that PowerShell window only; keep the window open (closing it stops the jobs). Watch progress with `Get-Content C:\cdp\results\log_nu_5.3436.txt -Tail 3` (or any `log_*.txt`); `run_grid.py` also prints a status line for every running job every 10 minutes.
Ctrl+C stops all jobs cleanly; run the same command again to resume. Using more cores: each job uses 2 BLAS threads, so a single point is a serial chain and does not speed up with more threads. Measured on a Core Ultra 7 265U laptop: one job alone ran at 15 s per evaluation, four jobs at once at about 39 s each, so four jobs give only about 1.6 times the throughput of one; more than 4 is not worth trying there.
Options: `--nus "1.5 2 3"` and `--lams "0.6"` for a smaller grid (`--lams ""` skips the nested runs); `--jobs 6` if the machine stays cool. Each job needs about 2 GB of RAM.

A single point: `python run_exact.py 5.3436 C:\cdp\results` (add `--resume` to continue after an interruption, `--warm-from C:\cdp\results\nu_5.3436.npz` to start from another solution). A nested-logit point (states are the nests; ν_s = 5.3436, λ = ν_s/ν_g): `python run_exact.py 5.3436 C:\cdp\results --lam 0.6` → `nus_5.3436_lam_0.600.json`.
(On macOS/Linux use `export CDP_TVF_DIR=...` and `python3`.)

## What the code does (one page)

For one ν, `run_exact.py`:

1. **Baseline (Step 3 + Step 4).** Unknown: the path of US real wages x = log(real-wage change), 22 sectors × 50 states × 198 quarters. For given x the value path Y is computed *exactly* by shooting on two 1150-vectors (`exactbase.py`; analytic Jacobian, residual ≈ 1e-13); the migration path and employment follow from it; the 198 temporary equilibria are solved to 1e-12 (`tight.py`, `tighteq.py`); that gives new real wages. `ge.py` finds the fixed point by Newton–Krylov (LGMRES, finite-difference Jacobian–vector products) until max|log G(x) − x| < `--f-tol` (default 1e-8).
2. **Series assembly (Step 4)** from the exact baseline: the series for 2000–2007 are the authors' data, the later ones are the exact baseline's.
3. **Counterfactual.** Same unknown, but the value path is a direct backward sweep with the stored baseline mobility matrices (`ge.MuPath`, check-pointed, no 2 GB array), and the temporary equilibria use the baseline trade-share ratios as the authors' `solve_tvf.m` does.
4. **Outputs** with the authors' equation 28 for welfare and the employment effects (`cdp/welfare.py`, `cdp/effects.py`).

Why it was needed: the value path capitalises real-wage changes about 100-fold (1/(1 − βp) with β = 0.99 and persistence p), so the authors' residual of 1e-3 corresponds to an error of up to 0.085 in the period-2 value; iterating "exact value path → employment → real wages" is not a contraction (it diverges), so a Newton-type solver on the real-wage path is used. The wage problem has an exact near-null mode (a uniform price-level shift; Walras' law), so the wage residual is measured with that mode projected out.

## Run times (measured on a 2-core cloud container; a 12-core laptop with efficiency cores and thermal limits may be slower or faster per job, so measure the first point)

| step | evaluations | time |
|---|---|---|
| baseline GE at ν̂ (logit), residual 8e-11 | 96 | 18 min |
| counterfactual GE at ν̂ (logit), residual 2e-10 | 90 | 27 min |
| nested logit (λ = 0.6) | about 2× slower per evaluation (≈ 21 s baseline, ≈ 42 s counterfactual on two cores); expect 1.5–2 h per point | see `seconds` in each JSON |

Points far from ν̂ may need more Newton steps. `run_grid.py` retries a failed point by walking to it in steps. Rough total for 13 points with 4 jobs at a time: ν̂ alone (≈ 1 h), the 8 logit points (≈ 2–3 h), the 4 nested points (≈ 3–4 h): plan on 6–10 hours and look at the first point's time before committing.

## Files

| file | content |
|---|---|
| `run_exact.py` | one ν: baseline GE → counterfactual GE → outputs (`results/nu_<ν>.json`, `.npz`) |
| `run_grid.py` | launcher (Windows/macOS/Linux): ν̂ first, then the grids in parallel, SE table and figure |
| `ge.py` | Newton–Krylov drivers `GEBaseline`, `GECounterfactual`; `MuPath`; counterfactual exact value path |
| `exactbase.py` | exact baseline value path for given real wages (shooting; analytic Jacobian; chord iteration) |
| `tight.py`, `tighteq.py` | chains of temporary equilibria to 1e-12 (Broyden/chord with persistent inverse Jacobian; price-level mode projected out) |
| `tvcf.py` | port of the authors' Step 3/4 and counterfactual (validated to machine precision against their saved objects); also the authors' damped solver for comparison |
| `cdp/` | the temporary-equilibrium equations (`base_year.py`), the baseline recursion (`baseline_const.py`), welfare and employment statistics |
| `se_propagate.py` | standard errors for ν-uncertainty |
| `accuracy_checks.py`, `selftest.py` | checks against the authors' saved solution |
| `legacy/` | the authors' damped algorithm as `run_authors_algorithm.py`, and the nested-logit version, which still uses the authors' (inexact) algorithm |
| `results/authors_start.json` | headline statistics computed from the authors' own saved solution, for comparison |

## Conventions and caveats

* Python index t = MATLAB t − 1 throughout; `i = k + 23·m` (sector fast, state slow) labor-market ordering as in the authors' code.
* The standard errors propagate the estimation error of ν only (ν̂ = 5.3436, s.e. 3.13); they do not account for other estimated or calibrated objects. The truncated-normal version is truncated to the grid's range, and the table states how much of the untruncated normal mass this removes.
* Convergence is declared on max|log G(x) − x| (US real wages, all 198 quarters). The code reports it, together with the number of Newton–Krylov evaluations and the shooting residual, in each JSON.
