# The China shock, worker mobility, and how much ν matters

This is my project for Computational Economics. It started as a replication of Caliendo, Dvorkin and Parro (2019),
["Trade and Labor Market Dynamics: General Equilibrium Analysis of the China Trade Shock"](https://doi.org/10.3982/ECTA13758)
(*Econometrica* 87(3)), and turned into a question about one parameter.

The model has 1,150 labor markets (50 states × 22 sectors, plus non-employment). Workers move between them over 200
quarters and get idiosyncratic taste shocks when they do. ν is the dispersion of those shocks, so it sets how much
workers respond to wage differences. The authors estimate ν = 5.34 with a standard error of 3.13, and every welfare
number in the paper is computed at that single value. I wanted to know how much the welfare results depend on it, and
whether it matters that moving across states is probably harder than moving across sectors.

Everything here is Python. The authors wrote MATLAB and I didn't have it, so the first job was a port.

## What's in the repo

| Folder | What it is |
|---|---|
| [`replication/`](replication) | My Python port of the authors' code and a one-command check of it against their published figures. |
| [`exact-solution/`](exact-solution) | A solver that gets the paper's counterfactual to a tight tolerance for any ν, plus a nested-logit version where states are nests. The ν grid and its results live here. |
| [`nu-estimation/`](nu-estimation) | A port of the authors' ν estimation, an attempt to estimate the state-level analogue from IPUMS data (it didn't work), and a small sensitivity exercise on their four-sector example. |
| [`presentation/`](presentation) | The final slides (58 pages with the appendix), the speaker notes, and the earlier progress talk. |
| [`report/`](report) | The replication report I handed in earlier in the course. |
| [`data/`](data) | Empty on purpose. The README says where to get the authors' files and the IPUMS extracts. |

Each folder has its own README.

## What I found

**The replication works, with some holes.** The online-appendix figures and the main-paper employment and welfare
figures reproduce, apart from a handful of comparisons that fail. I could not reproduce their Table I, the maps
(Figures 7, 8, A8.2) or Figure 15, because the package doesn't have what they need. A couple of the failures are the
paper disagreeing with itself (the text says "about 45%" for a share that the authors' own figure sums to 43.45%).
The full tally is in [`replication/STATUS.md`](replication/STATUS.md).

**At ν = 5.34 my numbers are very close to theirs.** Aggregate welfare rises 0.175% in my solution against 0.172% in
the authors' saved one, and 42 labor markets lose against their 38. Of the markets that differ, all sit within 0.06
percentage points of zero. My guess is that this comes from their looser stopping rule (the value path is only
converged to 1e-3, and it magnifies errors about a hundredfold), but I haven't proven that. The 42 losing markets
together hold 0.23% of employment.

**Welfare depends on ν more than I expected, mostly in who loses.** Solving over a grid of ν from 1.5 to 12:

| ν | aggregate welfare gain | share of markets that lose, whole transition | share that lose, long run only |
|---|---|---|---|
| 1.5 | 0.094% | 1.65% | 0.35% |
| 5.34 (authors) | 0.175% | 3.65% | 4.96% |
| 12 | 0.213% | 9.04% | 15.57% |

When workers move freely (high ν), the average gain is larger but more markets end up worse off. The two ways of
counting losers cross at around ν = 3.9. "Whole transition" is the paper's equation (28) summed over the full path;
"long run" holds the last quarter's values fixed forever, and the gap between them is the cost of getting there.

**Making states harder to leave barely moves the average and changes who loses.** I let workers choose a state first
and a sector second (nested logit), with λ = ν_s/ν_g, where ν_s stays at 5.34. Going from λ = 1 (the paper) down to 0.2
leaves aggregate welfare at 0.175% but pushes the long-run share of losing markets from 4.96% to 11.04%.

**The state-level estimate of the geographic elasticity failed.** I tried to estimate a state-to-state analogue of the
authors' ν equation from ACS migration flows. The wage coefficient, which should equal β/ν (about 0.185), came out at
−0.15 with a standard error of 0.55. That is the wrong sign and the interval covers every ν on my grid, so the data
neither confirm nor reject anything. I don't know whether the problem is the data or my estimator. Simulating flows at
a known ν and running them through the same code would tell, and I didn't get to it. It is reported as a finding
rather than hidden, in [`nu-estimation/`](nu-estimation).

## Running it

You need Python 3.10 or newer (`pip install -r requirements.txt`) and the authors' replication package, which I can't
post; [`data/README.md`](data/README.md) explains where to get it. For the slides you also need a LaTeX install with
beamer and pgfplots.

```
# replication: fill inputs/ from the authors' package, then run everything
python3 replication/tools/populate_inputs.py /path/to/13758_Data_and_Programs
cd replication && ./run_all.sh               # about a minute

# exact solver: one ν took me between about 50 minutes and 4 hours on a laptop
export CDP_TVF_DIR=/path/to/13758_Data_and_Programs/time_varying_fundamentals
cd exact-solution && python3 selftest.py     # a minute, checks the setup
python3 run_exact.py 5.3436 my_results

# slides
cd presentation/final-talk && sh build.sh
```

`exact-solution/results/` already holds my results for the 12 values of ν and the 4 nested runs, so the slides and
the tables above don't need the solver to be rerun.

## Not in the repo

The authors' code and data, the IPUMS extracts, and the large `.mat` files are git-ignored. [`data/README.md`](data/README.md)
says how to get each of them.
