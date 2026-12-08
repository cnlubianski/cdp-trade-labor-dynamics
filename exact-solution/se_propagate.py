#!/usr/bin/env python3
"""Propagate the estimation uncertainty of nu into the counterfactual statistics.
usage: python3 se_propagate.py RESULTS_DIR [--nu-hat 5.3436] [--se 3.13] [--lo 1.5] [--hi 12] [--out RESULTS_DIR/se_table]
Reads RESULTS_DIR/nu_*.json (one per grid point, written by run_exact.py).  Each statistic psi is interpolated in 1/nu with a monotone (PCHIP) interpolant.
  delta method:       se(psi) = |dpsi/dnu| * se(nu) at nu_hat  (derivative of the interpolant)
  truncated normal:   nu ~ N(nu_hat, se^2) restricted to [lo, hi] (the range of the grid): mean, sd and 2.5 / 97.5 percent quantiles of psi(nu)
Only the sampling error of nu is propagated (other parameters are held at the authors' values)."""
import sys, os, json, glob, argparse, numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.stats import norm
ap = argparse.ArgumentParser(); ap.add_argument('dir'); ap.add_argument('--nu-hat', type=float, default=5.3436); ap.add_argument('--se', type=float, default=3.13)
ap.add_argument('--lo', type=float, default=None); ap.add_argument('--hi', type=float, default=None); ap.add_argument('--out', default=None)
ap.add_argument('--stats', default='agg_welfare_pct,agg_welfare_ss_pct,manuf_welfare_weighted_pct,nonmanuf_welfare_weighted_pct,share_loss_pct,share_loss_ss_pct,manuf_ss,manuf_trough_pp,eff_manuf_ss_pp,eff_serv_ss_pp')
a = ap.parse_args()
rows = sorted((json.load(open(f)) for f in glob.glob(os.path.join(a.dir, 'nu_*.json'))), key=lambda r: r['nu']); nus = np.array([r['nu'] for r in rows])
lo = a.lo if a.lo is not None else nus.min(); hi = a.hi if a.hi is not None else nus.max()
assert nus.min() <= lo and hi <= nus.max(), 'truncation range must lie inside the grid'
grid = np.linspace(lo, hi, 20001); w = norm.pdf(grid, a.nu_hat, a.se); w /= w.sum(); mass_out = 1 - (norm.cdf(hi, a.nu_hat, a.se) - norm.cdf(lo, a.nu_hat, a.se))
out = [f'nu grid: {", ".join(f"{x:g}" for x in nus)};  nu_hat = {a.nu_hat}, s.e. = {a.se};  truncation [{lo:g}, {hi:g}] removes {100*mass_out:.1f}% of the untruncated normal mass', '',
       '| statistic | at nu_hat | delta-method s.e. | truncated-normal mean | sd | 2.5% | 97.5% |', '|---|---|---|---|---|---|---|']; table = {}
for k in a.stats.split(','):
    if k not in rows[0]: continue
    y = np.array([r[k] for r in rows]); f = PchipInterpolator(1.0/nus[::-1], y[::-1]); psi = lambda nu: f(1.0/nu)
    h = 1e-4; d = (psi(a.nu_hat*(1+h)) - psi(a.nu_hat*(1-h)))/(2*a.nu_hat*h); v = psi(grid); m = (w*v).sum(); sd = np.sqrt((w*(v-m)**2).sum())
    o = np.argsort(v); cw = np.cumsum(w[o]); q = lambda p: float(v[o][np.searchsorted(cw, p)])
    table[k] = dict(at_nu_hat=float(psi(a.nu_hat)), delta_se=float(abs(d)*a.se), trunc_mean=float(m), trunc_sd=float(sd), q025=q(0.025), q975=q(0.975), dpsi_dnu=float(d))
    out.append(f'| {k} | {psi(a.nu_hat):.4f} | {abs(d)*a.se:.4f} | {m:.4f} | {sd:.4f} | {q(0.025):.4f} | {q(0.975):.4f} |')
base = a.out or os.path.join(a.dir, 'se_table'); open(base + '.md', 'w').write('\n'.join(out) + '\n'); json.dump(table, open(base + '.json', 'w'), indent=1); print('\n'.join(out))
