"""Welfare effects of the China shock and adjustment costs (main paper Section 5.3-5.4: Figures 10, 13, 14 and the sector histograms).

Port of Welfare_effects.m, Welfare_short_long_run.m and Adjustment_costs.m.  Inputs (all from the authors' package):
  * diag(series_mu(:,:,t)), t = 1..199  of the BASELINE (extracted once from Baseline_economy.mat: tools/extract_diagmu.py)
  * mu (1150x1150x200), rwage (50x23x200), realwages (22x87x200) of the COUNTERFACTUAL economy without the China shock (Counterfactual_economy.mat)
  * L0_zero_nonem.csv (initial employment weights), ROWnew.txt (rest-of-world welfare, as plotted by the authors)

Equation (28): W_nj = sum_s beta^s log( Chat_nj^s / muhat_njnj^s ^ nu ), computed as in the MATLAB:
   levrwage_t = prod_{s<=t} rwage_s ;  hatlevrwage = 1 / levrwage ;  hatdiag_mu = diag_mu_baseline / diag_mu_cf
   logdelta_t = (1-beta) * sum_{s>=t} betavect_s * log( hatlevrwage_s / hatdiag_mu_s ^ nu ) / beta^(t-1),   betavect_T includes the 1/(1-beta) tail.
Indexing: MATLAB time t is python index t-1; arrays are (N=50 states, J+1=23 labor-market sectors, T=200).
"""
import os
import numpy as np
import scipy.io as sio
from . import paths

N, JP1, T = 50, 23, 200
NU, BETA = 5.3436, 0.99

def data_dir(): return paths.p("inputs", "main", "data")

def diag_cf_from_mu(mu_path):
    """diag(mu_cf(:,:,t)) for t = 1..199 as (1150, 199); mu is 1150x1150x200 (1.8 GB uncompressed)."""
    mu = sio.loadmat(mu_path, variable_names=["mu"])["mu"]
    d = np.stack([np.diag(mu[:, :, t]) for t in range(T - 1)], axis=1); del mu
    return d

def _to_NJ(d):          # (1150, 199) diag vectors -> (50, 23, 199): reshape(diag, J+1, N)'  per quarter
    return d.reshape(JP1, N, d.shape[1], order="F").transpose(1, 0, 2)

def logdelta_paths(diag_base, diag_cf, rwage, nu=NU, beta=BETA):
    """returns (logdelta2, logdeltaSS, hatlevrwage, hatdiag_mu): logdelta2 = welfare change in every labor market (MATLAB logdelta(:,:,2)), (50, 23)."""
    db = _to_NJ(diag_base); dc = _to_NJ(diag_cf)
    db = np.concatenate([db, db[:, :, -1:]], axis=2); dc = np.concatenate([dc, dc[:, :, -1:]], axis=2)       # diag(:,:,T) = diag(:,:,T-1)
    lev = np.cumprod(rwage[:, :, :T - 1], axis=2); lev = np.concatenate([lev, lev[:, :, -1:]], axis=2)
    hatlev = 1.0 / lev
    hatdiag = 1.0 / (dc / db)
    bv = beta ** np.arange(T, dtype=float); bv[-1] = bv[-1] / (1 - beta)                                    # betavect(:,:,T) /= (1-beta)
    term = bv[None, None, :] * np.log(hatlev / hatdiag ** nu)
    tail = np.cumsum(term[:, :, ::-1], axis=2)[:, :, ::-1]                                                  # sum_{s>=t}
    logdelta2 = (1 - beta) * tail[:, :, 1] / beta                                                           # MATLAB t = 2
    wssl = hatlev[:, :, 198:199]; mss = hatdiag[:, :, 198:199]                                              # MATLAB slice 199 held fixed
    termSS = bv[None, None, :] * np.log(wssl / mss ** nu)
    logdeltaSS2 = (1 - beta) * termSS[:, :, 1:].sum(axis=2) / beta
    return logdelta2, logdeltaSS2, hatlev, hatdiag

def aggregate_welfare_pct(logdelta2, L0):
    """L0: 1150-vector (L0_zero_nonem.csv); L = reshape(L(:,1),23,50)'  ->  (50, 23)"""
    L = np.asarray(L0, float).reshape(JP1, N, order="F").T
    return float(100 * (L * logdelta2).sum())

def trim_extremes(x):
    """MATLAB loop with per = 0:  x(x > prctile(x,0)) then x(x < prctile(x,100)), i.e. drops every entry equal to the minimum and to the maximum."""
    x = np.asarray(x, float).ravel(); x = x[x > x.min()]; return x[x < x.max()]

def matlab_hist(x):
    """histogram(x, round(sqrt(numel(x)))): equal-width bins on [min, max]; returns (counts, edges)."""
    nb = int(np.floor(np.sqrt(x.size) + 0.5))
    return np.histogram(x, bins=nb, range=(x.min(), x.max()))

def adjustment_costs(logdelta2, logdeltaSS2):
    """ACnew = 100*(WelSS - wel)/WelSS, both reshaped to 1150 (column-major over (50,23), as reshape(logdelta(:,:,2),1150,1))."""
    wel = logdelta2.reshape(-1, order="F"); ss = logdeltaSS2.reshape(-1, order="F")
    return 100 * (ss - wel) / ss

def histograms(logdelta2, AC):
    """The six samples histogrammed by the authors' scripts (after their percentile-0 trimming); name -> 1-D array."""
    out = {}
    out["fig10_all"] = trim_extremes(100 * logdelta2.reshape(-1, order="F"))
    out["figWM_manuf"] = trim_extremes(100 * logdelta2[:, 1:13].reshape(-1, order="F"))             # columns 2:13
    out["figWS_nonmanuf"] = trim_extremes(100 * logdelta2[:, 13:23].reshape(-1, order="F"))         # columns 14:23
    ac = AC[(AC >= -100) & (AC <= 100)]
    out["fig14_AC_all"] = trim_extremes(ac)
    # NB: the authors reshape the 1150-vector (index n + 50*j) with reshape(AC,23,50), which mixes states and sectors; reproduced as written.
    aux = AC.reshape(JP1, N, order="F")
    man = aux[1:13, :].reshape(-1, order="F"); man = man[(man >= -100) & (man <= 100)]
    ser = aux[13:23, :].reshape(-1, order="F"); ser = ser[(ser >= -100) & (ser <= 100)]
    out["figACM_manuf"] = trim_extremes(man); out["figACS_nonmanuf"] = trim_extremes(ser)
    return out

def default_hist(x):
    """numpy equal-width bins on [min, max] with round(sqrt(n)) bins - what the authors' histogram(x, round(sqrt(n))) is documented to do.
    MATLAB's own edges are shifted outward to 'rounder' values (see README), so these edges differ slightly from the authors' figure."""
    return matlab_hist(x)

def row_welfare(realwages, beta=BETA):
    """Rest-of-world welfare as computed in Welfare_effects.m (before it is overwritten by ROWnew.txt): 36 countries (country 7 dropped)."""
    rw = np.transpose(realwages, (1, 0, 2))                                  # (87, 22, 200)
    bv = beta ** np.arange(T, dtype=float)
    stat = bv[None, None, :] * np.log(rw)
    f = stat[50:87, 1, 1:199].sum(axis=1)                                   # statROW(51:87, 2, 2:199) summed over time
    row = 100 * f
    return np.concatenate([row[:6], row[7:37]])

def state_welfare(logdelta2, L0):
    """Fig. 11 data: welfare change (%) by state, employment-share (initial year) weighted: a.1 all 23 labor markets of the state, a.2 manufacturing (cols 2:13), a.3 non-manufacturing (cols 14:23).
    The package contains no plotting code for the maps; the aggregation is the one stated in the figure note."""
    L = np.asarray(L0, float).reshape(JP1, N, order="F").T
    f = lambda c: 100 * (L[:, c] * logdelta2[:, c]).sum(1) / L[:, c].sum(1)
    return {"all": f(slice(0, 23)), "manuf": f(slice(1, 13)), "nonmanuf": f(slice(13, 23))}

def state_real_wages(hatlev, L0):
    """Fig. 12 data = Welfare_short_long_run.m: change (%) in manufacturing real wages by state, aggregated with initial employment shares,
    at impact (MATLAB hatlevrwage(:,:,2)) and in 2007 (hatlevrwage(:,:,28))."""
    L = np.asarray(L0, float).reshape(JP1, N, order="F").T
    f = lambda t: 100 * (L[:, 1:13] * (hatlev[:, 1:13, t] - 1)).sum(1) / L[:, 1:13].sum(1)
    return {"impact": f(1), "y2007": f(27)}
