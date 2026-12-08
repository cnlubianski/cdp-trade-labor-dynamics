# Estimating ν

Three pieces, in order of how well they worked.

## `estim_cdp.py`: the authors' estimate, ported

The authors estimate ν by GMM on an equation relating annual flows between sectors to wage differences
(`Dispersion_of_taste_shocks/estimCDP.m` in their package), following Artuç, Chaudhuri and McLaren; the data are the ACM
sectoral flows, grouped into six sector groups. I ported it line by line, with `fminsearch` replaced by Nelder–Mead and the
non-integer matrix power done through an eigendecomposition.

```
python3 estim_cdp.py /path/to/13758_Data_and_Programs/time_varying_fundamentals/Dispersion_of_taste_shocks mij_data_lin1.mat 0
# nu = 5.3436 (se 3.1286), second param = 23.2947 (se 15.9105); n = 689, 3 GMM iterations
```

That is their ν̂ = 5.3436 and their standard error of 3.13, which is where the grid in `../exact-solution/` is centred.
The last argument is ρ (0 is their baseline).

## `four-sector-sensitivity/`: how much does ν matter in the small model?

Before building the full solver I used the authors' four-sector example (a stripped-down version of the same model that
solves in about a minute) to see whether ν matters at all for the long-run reallocation across sectors. It does. The
manufacturing share starts at 16.52% and ends at 16.34% for ν = 2.2, 16.28% for 3.5, 16.23% for 5.34 and 16.18% for 8.5, so
the long-run fall roughly doubles between the lowest and highest value. `four_sector_grid.py` runs it (it reuses the
replication's `fs_port.py`, so run the replication's `fourSector` stage first to unzip the authors' package, or set
`CDP_DIR`), and the `.json` and `.log` files are the output.

## `state-flows/`: a state-level estimate from IPUMS (did not work)

The authors' ν is a *sectoral* mobility elasticity, estimated on flows between sector groups. A nested model needs a *geographic* one, so I
tried to estimate the analogue of their equation on state-to-state flows from the American Community Survey (IPUMS
USA, 2005–2019, ages 25–65):

1. `ingest.py` streams the three extracts, builds one-year state-to-state flow counts from the migration questions and a wage sample
   of stayers. About 600 MB compressed in, 1.4 GB of intermediate files out (git-ignored).
2. `panel.py` turns them into a 51 × 51 transition matrix per year and a state wage effect per year (a weighted regression of log
   hourly wages on state dummies and age, education, sex, race and Hispanic-origin controls).
3. `estim_geo.py` runs the authors' GMM on that panel, with the one-year matrix converted to a quarterly one by taking its
   fourth root, or left annual. It converges but the Jacobian is singular, so there are no standard errors.
4. `fe_iv.py` is what the slide reports: the same equation with pair fixed effects swept out, β fixed, and two-year lags as instruments, standard
   errors clustered by state pair.

The coefficient on the log wage ratio should equal β/ν, which is about 0.185 at ν̂ = 5.34. I get −0.15 (s.e. 0.55) for
the quarterly version and −0.19 (s.e. 0.52) for the annual one, on 17,102 pair-years and 1,550 state pairs. The persistence
coefficient comes out near its theoretical value of β (1.03 and 1.01), so the setup isn't obviously broken, but the wage
coefficient has the wrong sign and a confidence interval wide enough to contain every ν on the grid. The data neither
confirm nor reject ν̂, and I couldn't use them to pin down λ.

What I can't say is whether the problem is the data or the estimator. The test I'd run next is to simulate flows from the
model at a known ν, push them through exactly this code, and see whether it recovers the truth. I didn't get to it.

`state-flows/results/` has the printed output of `estim_geo.py` and `fe_iv.py` and the diagnostics from the ingest step.
To rerun, put the IPUMS files in `../data/ipums/` (the variable list is in [`../data/README.md`](../data/README.md)), then, from this folder:

```
python3 state-flows/ingest.py
python3 state-flows/panel.py
python3 state-flows/estim_geo.py
python3 state-flows/fe_iv.py
```
