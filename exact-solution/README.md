# Exact solution over a grid of ν

The authors solve their model with a damped fixed-point iteration and stop when the value path moves by less than
1e-3. That is fine for the employment paths, but the value path adds up real-wage changes over a long horizon (about
a hundredfold with β = 0.99), so a 1e-3 residual can leave visible errors in the welfare numbers, and welfare is the
thing I wanted to compare across values of ν. So this folder re-solves their counterfactual to a much tighter
tolerance:

- the unknown is the path of US real wages, 22 sectors × 50 states × 198 quarters = 217,800 numbers;
- for a given path, the value path is computed exactly (by shooting on two 1,150-vectors) rather than iterated;
- the whole thing is solved by Newton–Krylov on the real-wage path, once for the baseline and once for the
  counterfactual, with continuation in ν (each ν is warm-started from a neighbour).

I check it against the authors' saved objects in [`VALIDATION.md`](VALIDATION.md): fed their saved paths, my code
reproduces their saved real wages to about 1e-14. It also records the things that went wrong along the way.

`run_exact.py` also takes `--lam` for a nested logit in which states are the nests (λ = ν_s/ν_g, with ν_s fixed at
5.3436). The algebra is in `nested.py` and `tvnested.py`, and `tests/check_nested_vs_levels.py` checks it against the
model solved by brute force in levels on a small economy (agreement to about 1e-15).

## Where things are

| | |
|---|---|
| `run_exact.py` | one (ν, λ) point, end to end |
| `run_grid.py` | the whole grid, several points in parallel, then the standard-error table and a figure |
| `se_propagate.py` | turns the grid into standard errors for the welfare numbers: delta method, and a truncated normal on [1.5, 12] with PCHIP interpolation in 1/ν |
| `tvcf.py`, `ge.py`, `exactbase.py`, `nested.py`, `tvnested.py` | the model and the solvers: baseline and counterfactual, logit and nested |
| `tight.py`, `tighteq.py` | the within-period equilibrium (the authors' wage problem) solved to about 1e-12 instead of their 1e-7 |
| `cdp/` | welfare (the paper's equation 28), employment effects, and helpers for reading the authors' `.mat` files |
| `accuracy_checks.py` | checks on the authors' published solution itself: their saved value path against the exact one, and so on |
| `plot_grid.py` | the overview figure |
| `legacy/` | the authors' own algorithm ported to Python (damped iteration, 1e-3 stopping rule) and an earlier nested-logit runner, kept for the comparison |
| `selftest.py` | about a minute, checks the installation against the authors' saved objects |
| `tests/` | two `check_*.py` scripts: run each with `python3`, they print the errors they find |
| `results/` | everything the grid produced, see below |

Setup and the order of commands are in [`RUNNING.md`](RUNNING.md). It was written for my Windows laptop, but the
code is plain Python and I ran the checks in this repo on Linux too. You need the authors' package; set
`CDP_TVF_DIR` to its `time_varying_fundamentals` folder.

## Results

`results/nu_<ν>.json` has the summary statistics for each point and `nu_<ν>.npz` the per-market arrays. I only kept
the `.npz` for the four points the slides use in detail (ν = 1.5, 5.3436, 12, and λ = 0.2); the rest are rerun with
`run_exact.py`. `se_table.md` is the standard-error table, `grid_overview.png` the overview figure, `log_*.txt` the
solver logs, and `reference_nu_5.3436.json` vs `authors_start.json` is my solution at ν̂ next to the one computed from
the authors' own saved paths.

Run time on my laptop (Core Ultra 7, 4 jobs at once) ranged from about 50 minutes for ν̂ to about 4 hours for the
nested points at low λ, and each job needs around 2 GB of RAM.
