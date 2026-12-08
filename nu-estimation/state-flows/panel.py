"""Build the state panel from the ingest output: annual flow-share matrices and composition-adjusted state wage effects."""
import os, numpy as np, pandas as pd, json
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data')
W = os.environ.get('IPUMS_WORK', os.path.join(DATA, 'ipums_work')).rstrip('/') + '/'       # folder written by ingest.py
STATES = [1,2,4,5,6,8,9,10,11,12,13,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,44,45,46,47,48,49,50,51,53,54,55,56]
IDX = {s: i for i, s in enumerate(STATES)}

def flows(drop_alloc=False):
    f = pd.read_csv(W + 'flows_raw.csv')
    if drop_alloc: f = f[f.alloc == 0]
    f = f.groupby(['YEAR', 'orig', 'STATEFIP'], as_index=False)[['w', 'n']].sum()
    years = sorted(f.YEAR.unique()); out = {}
    for y in years:
        d = f[f.YEAR == y]; Mw = np.zeros((51, 51)); Mn = np.zeros((51, 51))
        Mw[d.orig.map(IDX), d.STATEFIP.map(IDX)] = d.w; Mn[d.orig.map(IDX), d.STATEFIP.map(IDX)] = d.n
        out[int(y)] = (Mw / Mw.sum(1, keepdims=True), Mn)           # row i = origin (residence a year ago), col j = destination (now)
    return out

def wage_effects(years=None):
    """Per-year WLS of log hourly wage on state dummies + age, education, sex, race, Hispanic dummies (stayers, employed wage workers)."""
    res = {}
    for y in (years or [2005+k for k in range(20) if 2005+k != 2020]):
        d = pd.read_pickle(W + f'wage_{y}.pkl')
        lo, hi = d.lw.quantile([.01, .99]); d = d[(d.lw >= lo) & (d.lw <= hi)]
        cols = [pd.get_dummies(d.STATEFIP).reindex(columns=STATES, fill_value=0)]
        for v, ref in [('AGE', 25), ('EDUC', 6), ('RACE', 1)]:
            dm = pd.get_dummies(d[v], prefix=v).drop(columns=f'{v}_{ref}', errors='ignore'); cols.append(dm)
        cols.append(pd.DataFrame({'sex': (d.SEX == 2).astype(int), 'hisp': (d.HISPAN > 0).astype(int)}, index=d.index))
        X = pd.concat(cols, axis=1).astype('float64').values; w = d.PERWT.values.astype(float); yv = d.lw.values
        XtW = X.T * w; beta = np.linalg.solve(XtW @ X + 1e-9*np.eye(X.shape[1]), XtW @ yv)
        res[y] = beta[:51]
    return res

if __name__ == '__main__':
    fl = flows(); we = wage_effects()
    np.savez(W + 'panel.npz', years=np.array(sorted(fl)), M=np.array([fl[y][0] for y in sorted(fl)]), N=np.array([fl[y][1] for y in sorted(fl)]),
             wage_fe=np.array([we[y] for y in sorted(fl)]))
    y = 2012; M, N = fl[y]
    off = ~np.eye(51, dtype=bool)
    print('2012: mean stay prob', np.diag(M).mean().round(4), ' share of off-diag cells with zero sample flow', (N[off] == 0).mean().round(3),
          ' mean mover share', (1-np.diag(M)).mean().round(4))
    print('state wage FE sd (2012):', we[2012].std().round(3), 'min/max', we[2012].min().round(2), we[2012].max().round(2))
    for y in (2005, 2019, 2024): print(y, 'zero-cell share', (fl[y][1][off] == 0).mean().round(3))
