# Validation, numerical findings, and what went wrong along the way

Python index t = MATLAB t − 1. ν = 5.3436 unless stated. "Authors' saved solution" = the objects in `Counterfactual_economy.mat` / `Baseline_2007.mat`.

## A. The port reproduces the authors' saved objects

| Test | What is fed in | What is compared | Result |
|---|---|---|---|
| A | authors' saved counterfactual `Ldyn` into the 198 temporary equilibria | saved `realwages` (22×87×200) | max abs diff 1.2e-14 |
| B | authors' saved `V` into the mobility/employment pass | saved `Ldyn`; value-update Ymax | `Ldyn` diff 5.9e-6; Ymax = 9.9e-4 (t = 2), ≤ 2e-5 elsewhere |
| C | saved `Ljn_hat0` into the 2007-forward baseline equilibria | saved `pi_baseline`, `wages0` | 5.3e-14, 2.5e-14 |
| C′ | saved `Hvectnoshock`, one outer iteration of Step 3 | Ymax | 9.5e-4 (< 1e-3: converges in one iteration, as the authors state) |
| E | both stages from the authors' saved starting values | aggregate welfare | 0.17227% vs 0.17231% from their saved paths (paper: about 0.2%) |
| N | nested-logit recursion vs the model solved in levels (small economy), `tests/check_nested_vs_levels.py` | shares, value changes | 1e-15 for λ = 1, 0.7, 0.4; λ = 1 collapses to CDP exactly |

Caveat: `Baseline_economy.mat` (693 MB) was not available, so the baseline path is rebuilt from `mu.mat` + `Baseline_2007.mat`; agreement is at the authors' own tolerance (pi 8.5e-4, Y 4.8e-4), not bitwise.

## B. What is wrong with stopping at the authors' tolerances (all at ν̂)

1. **The outer rule max|Y − V| < 1e-3 does not certify the value path.** At the authors' own real wages the exact value path (backward recursion in levels, residual 7e-15; `accuracy_checks.py value-path`) differs from their saved V by up to 0.085 in period 2 (3.5e-3 in t = 3, 6.6e-3 in t = 12). The value capitalises real-wage changes about 100-fold, so a residual of 1e-3 per iteration is compatible with an error of order 0.1.
2. **The wage solver's stopping rule (sum of squared steps < 1e-7) is loose.** Measured with the exact price-level mode projected out, the authors' damped solver leaves a residual of 1.15e-3 at tol = 1e-7 (38 iterations), 6.6e-5 at 1e-10 (111) and 2.4e-6 at 1e-13 (188); the tight solver reaches 1e-12 in 11–15 iterations (`accuracy_checks.py wage-tol`). Over all 198 periods the authors' saved real wages are off by up to 1.6e-3 (99.9th percentile 3.2e-4; median 2e-6), against a median absolute quarterly real-wage change of 5.7e-6; in 18% of the 22 × 50 × 198 cells the error exceeds the change itself (`accuracy_checks.py chain`).
3. **The baseline is off too.** The exact Step-3 value path differs from the saved `Hvectnoshock` by 0.030 in t = 2, 0.013 in t = 60, 0.008 in t = 100.
4. **Their iteration is slow, not just loose.** From V = 1 the baseline needs 62 outer iterations; the counterfactual residual rises to 5e-3 within 20 iterations and is still 4.9e-3 after 31. At ν = 2.2 the damped iteration plateaued near 4e-3 after 35 counterfactual iterations and Anderson(8) was still at 2–3e-3 after 50; neither reached 1e-3.

## C. The exact solvers (what `run_exact.py` uses) and their validation

| Component | Check | Result |
|---|---|---|
| Tight temporary equilibria (`tighteq.py`, `tight.py`) | vs the authors' damped solver run to 1e-13, periods 1–6 (`selftest.py`) | max real-wage difference 2.8e-6 (the damped solver's own error); tight residual ≤ 1e-12 |
| Exact baseline value path, given real wages (`exactbase.py`) | the authors' Step-3 update applied at the exact path | residual 5.6e-14 |
| Exact counterfactual value path, given real wages (`ge.value_path_cf`) | the authors' forward map at the exact path | residual 7e-15 |
| Analytic Jacobian of the baseline shooting system | vs finite differences | relative difference ≈ 1e-6 (FD step 1e-7) |
| Check-pointed baseline mobility path (`ge.MuPath`) | vs the stored 2.1 GB path | max diff 3e-15 |
| Nested logit, exact counterfactual path (`ge.value_path_cf` with `NestedModel`) | nested forward map at the exact path (λ = 0.6) | residual 2e-15 |
| Nested logit, exact baseline path | nested Step-3 update at the exact path (λ = 0.6); λ = 1 against the logit solution | 2e-13; 1e-14 |

## C2. The converged solution at ν̂ (run from a clean directory with `run_exact.py 5.3436`, 48 min on two cores; `results/reference_nu_5.3436.json`)

Baseline: max|log G(x) − x| = 8.3e-11 after 96 Newton–Krylov evaluations; counterfactual: 2.1e-10 after 90; value-path shooting residual 1.7e-13; wage solves to 1e-12.

| statistic | authors' saved solution | exact GE | difference |
|---|---|---|---|
| aggregate welfare, % | 0.17227 | 0.17504 | +0.0028 |
| steady-state welfare, % | 0.18335 | 0.18689 | +0.0035 |
| manufacturing workers, % | 0.12697 | 0.12774 | +0.0008 |
| non-manufacturing workers, % | 0.18717 | 0.19014 | +0.0030 |
| share of labour markets losing, % | 3.304 | 3.652 | +0.348 (38 → 42 of 1150 markets) |
| min / max market welfare, % | −0.764 / 0.978 | −0.770 / 1.011 | −0.006 / +0.033 |
| manufacturing share, steady state, pp change | −2.692 | −2.678 | +0.0145 |
| services share, steady state, pp change | +3.002 | +2.991 | −0.0109 |

So **at ν̂ the authors' headline numbers are numerically sound** (aggregate welfare moves by 1.6%, the manufacturing share by half a percent of its change). The deviations that matter are in the intermediate objects (value path up to 0.085, real wages up to 1.6e-3) and in the tails of the distribution (the share of markets losing). A "one-step correction" that replaces only the value path and holds the authors' real wages fixed (aggregate welfare 0.1679%, manufacturing workers 0.0962%, share losing 12.3%) is *not* the right comparison: it is not a fixed point, and it overstates the effect of the stopping error. The fully converged solution is the reference.

## D. What did not work (kept because it constrains what the paper can claim)

* **Picard / damped iteration on the exact value path** (exact V → employment → real wages → exact V) diverges at damping 1 and 0.3 (|V_new − V|: 8e-2, 3e-1, 37, …) and barely moves at 0.1. The map is not a contraction because the value capitalises real wages ≈ 100-fold; a Newton-type method on the real-wage path was needed.
* **Anderson acceleration of the inner–outer loop** did not reduce the full residual; **Anderson on the wage problem** gave no acceleration because the Jacobian spectrum spans −25 … −0.83 and has an exact near-zero mode.
* **A "common-level mode" explanation for the slow period-2 residual** was tested and rejected (the demeaned residual was 9.5e-4 of 9.9e-4).
* **Residual floor 5.4e-9** in the wage problem at one foreign entry looked like a numerical limit; it is a Walras-law inconsistency along the left null vector of the Jacobian. Fixed by projecting that mode out of the stopping rule (rcond 1e-4 and 1e-7 give identical results).
* **First chord/Broyden version diverged**: the secant update had the wrong sign for H ≈ −J⁻¹.
* **`nan_to_num` on the baseline-share ratio** turned `inf` into huge numbers; the authors' code sets NaN → 0 only.
* **First Newton–Krylov baseline run cost 70 s per evaluation** because the exact value path was solved by Newton–Krylov shooting at the noise floor; replaced by the analytic Jacobian + chord (0.5–1 s per solve).
* **Newton on the shooting system from a poor start fails** (starting residual 15, a test with inconsistent real wages); `BaselineValue.solve` falls back to Newton–Krylov shooting in that case.
* **An earlier validation note said that tightening the damped solver's tolerance to 1e-10 or 1e-13 "gives the same answer"**; that was a comparison of the damped solver with itself. Against the tight solver the damped solver at 1e-13 still carries 2.4e-6 of residual.
* **A first counterfactual solve was lost** (26 min) because a test script read the initial-employment file from the wrong copy of the authors' folder only at the very end. The driver now checks all inputs before computing and checkpoints after every Newton step (`--resume`).

**D.x  Jumping far from nu_hat fails in the inner value solver (found in the Windows grid run).** Started directly from the nu_hat solution, nu = 3.2 converged, but nu = 2.5, 2.0 and 1.5 stopped in the first Newton step with `baseline value shooting did not converge` (residual 1.7e-09 for nu = 2.5 and 8.9e+01 for nu = 1.5; the nu = 2.0 log was not read). The likely cause is that the trial real-wage path, exp(x/nu), moves further the smaller nu is; I have not tested that. Walking to the target in steps from a nearby solved point works (nu = 4.4194, 4.1796, 3.8895 converged), so `run_grid.py` chains the low-nu points from their next larger neighbour (steps of about 20-25 percent) and keeps the 3-step retry as a fallback. The inner solver's acceptance threshold (1e-10) is below the noise floor at small nu (the nu = 2.5 failure stopped at 1.7e-09).

## E. Not done / limits

* The standard errors propagate the estimation uncertainty of ν only.
* The nested-logit λ grid holds ν_s (the within-state dispersion) at ν̂ and varies λ = ν_s/ν_g ∈ (0, 1]. That is a modelling choice; ν_g = ν_s/λ is the between-state dispersion. There is no estimate of λ here.
