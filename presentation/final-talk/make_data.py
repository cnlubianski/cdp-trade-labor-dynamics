#!/usr/bin/env python3
"""Build every CSV used by the pgfplots charts in the deck, from the real result files.
Inputs : cdp_exact/results/*.json, *.npz (ν grid, nested runs), accuracy_*.json (authors' tolerances), the Python package cdp_exact.
Outputs: data/*.csv  (read by \\addplot table in the .tex files)"""
import sys, os, json, glob, numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.stats import norm
HERE = os.path.dirname(os.path.abspath(__file__))
PK = os.path.normpath(os.path.join(HERE, '..', '..', 'exact-solution')) + '/'; R = PK + 'results/'
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data/'); os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, PK)
from cdp import effects as E, welfare as Wf
NUH, SE = 5.3436, 3.13; BETA = 0.99
def w(name, header, rows):
    with open(OUT + name, 'w') as f:
        f.write(','.join(header) + '\n')
        for r in rows: f.write(','.join(('%.8g' % x) if isinstance(x, (float, np.floating)) else str(x) for x in r) + '\n')

# ---- 1. all 16 solutions
rows = []
for f in sorted(glob.glob(R + 'nu_*.json') + glob.glob(R + 'nus_*.json')):
    b = os.path.basename(f)
    if b.startswith('se_') or b.startswith('reference'): continue
    d = json.load(open(f)); rows.append(d)
rows.sort(key=lambda d: (d['lam'] != 1.0, -d['lam'] if d['lam'] != 1.0 else 0, d['nu']))
keys = ['nu', 'lam', 'nu_g', 'agg_welfare_pct', 'agg_welfare_ss_pct', 'manuf_welfare_weighted_pct', 'nonmanuf_welfare_weighted_pct', 'share_loss_pct', 'share_loss_ss_pct', 'min_welfare_pct', 'max_welfare_pct',
        'manuf_ss', 'eff_manuf_ss_pp', 'eff_serv_ss_pp', 'baseline_evals', 'cf_evals', 'baseline_wage_rebuilds', 'cf_wage_rebuilds', 'baseline_residual', 'cf_residual', 'seconds']
w('grid_all.csv', keys, [[d.get(k, 0) for k in keys] for d in rows])
logit = [d for d in rows if d['lam'] == 1.0]; nest = [d for d in rows if d['lam'] != 1.0]
w('grid_logit.csv', keys, [[d.get(k, 0) for k in keys] for d in logit])
w('grid_nested.csv', keys, [[d.get(k, 0) for k in keys] for d in sorted(rows, key=lambda d: -d['lam']) if d['nu'] == NUH])   # lam = 1, .8, .6, .4, .2
print('grid points:', len(rows), ' logit:', len(logit), ' nested:', len(nest))

# ---- 2. PCHIP curves in 1/nu (as se_propagate.py) and interval comparison
nus = np.array([d['nu'] for d in logit]); fine = np.linspace(1.5, 12, 400)
def curve(k):
    y = np.array([d[k] for d in logit]); f = PchipInterpolator(1.0/nus[::-1], y[::-1]); return (lambda n: f(1.0/np.asarray(n))), y
cols = ['agg_welfare_pct', 'share_loss_pct', 'share_loss_ss_pct', 'manuf_ss', 'eff_manuf_ss_pp', 'min_welfare_pct', 'max_welfare_pct', 'manuf_welfare_weighted_pct', 'nonmanuf_welfare_weighted_pct']
fs = {k: curve(k)[0] for k in cols}
w('pchip_curves.csv', ['nu'] + cols, [[n] + [float(fs[k](n)) for k in cols] for n in fine])
grid = np.linspace(1.5, 12, 20001); wt = norm.pdf(grid, NUH, SE); wt /= wt.sum()
def interval(k):
    f = fs[k]; h = 1e-4; d = (f(NUH*(1+h)) - f(NUH*(1-h)))/(2*NUH*h); v = f(grid); m = (wt*v).sum(); o = np.argsort(v); cw = np.cumsum(wt[o])
    return dict(psi=float(f(NUH)), delta_se=float(abs(d)*SE), mean=float(m), q025=float(v[o][np.searchsorted(cw, .025)]), q975=float(v[o][np.searchsorted(cw, .975)]))
iv = {k: interval(k) for k in ['agg_welfare_pct', 'share_loss_pct', 'share_loss_ss_pct', 'manuf_ss', 'eff_manuf_ss_pp']}
json.dump(iv, open(OUT + 'intervals.json', 'w'), indent=1); print(json.dumps(iv, indent=1)[:900])
# one-standard-error window values
for k in ('agg_welfare_pct', 'share_loss_pct'): print(k, 'at nu_hat -/+ 1 s.e. (2.2134, 8.4736):', float(fs[k](NUH-SE)), float(fs[k](NUH+SE)))

# ---- 3. density of nu_hat estimator
x = np.linspace(-4.5, 15, 391); w('nu_density.csv', ['nu', 'pdf'], [[a, norm.pdf(a, NUH, SE)] for a in x])
print('P(nu<=0) =', norm.cdf(0, NUH, SE), ' mass outside [1.5,12] =', 1-(norm.cdf(12, NUH, SE)-norm.cdf(1.5, NUH, SE)), ' 95% CI:', NUH-1.96*SE, NUH+1.96*SE)

# ---- 4. what nu means: elasticity of relative flow to value (CDP eq. 16 exponent) = beta/nu
w('nu_meaning.csv', ['nu', 'elasticity'], [[n, BETA/n] for n in np.linspace(1.5, 12, 100)])

# ---- 5. convergence history at nu_hat
z = np.load(R + 'nu_5.3436.npz')
def iterates(h, fac=5):
    idx = [0]; best = h[0]
    for i in range(1, len(h)):
        if h[i] < best/fac: idx.append(i); best = h[i]
    return idx
for nm in ('b', 'c'):
    h = z['hist_' + nm]; ix = set(iterates(h)); w(f'conv_{nm}.csv', ['k', 'resid', 'iterate'], [[i+1, float(h[i]), int(i in ix)] for i in range(len(h))])
    print(nm, sorted(ix))

# ---- 6. value-path error of the authors' saved solution (accuracy_value-path.json)
va = json.load(open(PK + 'results/accuracy_value-path.json'))
w('valerr.csv', ['t', 'err'], [[int(t), v] for t, v in va['by_t'].items()])

# ---- 7. employment paths (manufacturing share) at three nu
paths = {}
for tag, f in (('1.5', 'nu_1.5000.npz'), ('5.3436', 'nu_5.3436.npz'), ('12', 'nu_12.0000.npz'), ('lam0.2', 'nus_5.3436_lam_0.200.npz')):
    zz = np.load(R + f); sb = E.shares(zz['Lbase'])['manuf']; sc = E.shares(zz['Ldyn'])['manuf']; paths[tag] = (100*sb, 100*sc)
T = len(paths['5.3436'][0])
w('manuf_paths.csv', ['t', 'year', 'base_nuh', 'cf_nuh', 'eff_1.5', 'eff_nuh', 'eff_12', 'eff_lam0.2'], [[t, 2000+t/4, paths['5.3436'][0][t], paths['5.3436'][1][t]] + [paths[k][0][t]-paths[k][1][t] for k in ('1.5', '5.3436', '12', 'lam0.2')] for t in range(T)])
for k in ('1.5', '5.3436', '12', 'lam0.2'):
    eff = paths[k][0]-paths[k][1]; ss = eff[-1]; half = int(np.argmax(np.abs(eff) >= 0.5*abs(ss))); q90 = int(np.argmax(np.abs(eff) >= 0.9*abs(ss)))
    print(f'nu={k}: effect at t=55 {eff[54]:.3f}, steady state {ss:.3f}, quarters to half {half}, to 90% {q90}')

# ---- 8. market-level welfare (50 x 23) at several runs: histograms and strip chart
def ld(f): zz = np.load(R + f); return 100*np.asarray(zz['logdelta2']), 100*np.asarray(zz['logdeltaSS2'])
bins = np.linspace(-1.6, 1.15, 56)
for tag, f in (('1.5', 'nu_1.5000.npz'), ('5.3436', 'nu_5.3436.npz'), ('12', 'nu_12.0000.npz'), ('lam0.2', 'nus_5.3436_lam_0.200.npz')):
    a, ss = ld(f); a = a.ravel(); c, e = np.histogram(a, bins=bins)
    cum = np.cumsum(c)/a.size*100
    w(f'hist_{tag}.csv', ['left', 'right', 'mid', 'count', 'share', 'cum'], [[e[0], e[0], e[0], 0, 0, 0]] + [[e[i], e[i+1], .5*(e[i]+e[i+1]), int(c[i]), c[i]/a.size*100, cum[i]] for i in range(len(c))])
    print(tag, 'welfare min/max', a.min(), a.max(), 'n<0', int((a < 0).sum()), 'of', a.size, ' outside bins:', int(((a < bins[0]) | (a > bins[-1])).sum()))
a, ss = ld('nu_5.3436.npz'); rng = np.random.default_rng(1); gain, loss = [], []
for j in range(23):
    for n in range(50):
        y = j + rng.uniform(-.3, .3); (loss if a[n, j] < 0 else gain).append([a[n, j], y])
w('strip_gain.csv', ['x', 'y'], gain); w('strip_loss.csv', ['x', 'y'], loss)
bysec = a.mean(axis=0); w('bysector_mean.csv', ['row', 'mean'], [[j, bysec[j]] for j in range(23)])
print('losers by row:', {j: int((a[:, j] < 0).sum()) for j in range(23) if (a[:, j] < 0).sum()})

# ---- 9. toy: damped iteration vs Newton on a 2-unknown problem with J eigenvalues -25 and -0.83
lam = np.array([-25.0, -0.83]); c = 0.05
F = lambda x: lam*x + c*x**2; dF = lambda x: lam + 2*c*x
xd = np.array([1.0, 1.0]); xn = xd.copy(); rows = []
for k in range(0, 61):
    rows.append([k, max(np.abs(F(xd)).max(), 1e-16), max(np.abs(F(xn)).max(), 1e-16)])
    xd = xd + 0.05*F(xd); xn = xn - F(xn)/dF(xn)
w('toy_damped.csv', ['k', 'damped'], [[r[0], r[1]] for r in rows]); w('toy_newton.csv', ['k', 'newton'], [[r[0], r[2]] for r in rows if r[0] <= 3])
print('toy: damped residual after 10/30/60 steps', rows[10][1], rows[30][1], rows[60][1], ' newton after 3/5/6:', rows[3][2], rows[5][2], rows[6][2])

# ---- 10. IPUMS: wage coefficient (restricted IV, pair FE) vs beta/nu  (values printed by geo/dbg2.py on the saved panel)
w('ipums_forest.csv', ['spec', 'beta', 'coef', 'se'], [['quarterly', 0.99, -0.1505, 0.5474], ['annual', 0.99**4, -0.1905, 0.5200]])
print('implied beta/nu: nu=1.5, nu_hat, 12:', [round(0.99/n, 3) for n in (1.5, NUH, 12)])

# ---- 9. state tile-grid maps: number of losing labour markets (of 23 per state) at four runs, written as TeX snippets
STATES = ['Alabama','Alaska','Arizona','Arkansas','California','Colorado','Connecticut','Delaware','Florida','Georgia','Hawaii','Idaho','Illinois','Indiana','Iowa','Kansas','Kentucky','Louisiana','Maine','Maryland','Massachusetts','Michigan','Minnesota','Mississippi','Missouri','Montana','Nebraska','Nevada','New Hampshire','New Jersey','New Mexico','New York','North Carolina','North Dakota','Ohio','Oklahoma','Oregon','Pennsylvania','Rhode Island','South Carolina','South Dakota','Tennessee','Texas','Utah','Vermont','Virginia','Washington','West Virginia','Wisconsin','Wyoming']
ABBR = ['AL','AK','AZ','AR','CA','CO','CT','DE','FL','GA','HI','ID','IL','IN','IA','KS','KY','LA','ME','MD','MA','MI','MN','MS','MO','MT','NE','NV','NH','NJ','NM','NY','NC','ND','OH','OK','OR','PA','RI','SC','SD','TN','TX','UT','VT','VA','WA','WV','WI','WY']
# schematic tile-grid layout (col, row from the top), one square per state; not geographic
GRID = {'AK':(1,1),'ME':(11,1),'VT':(10,2),'NH':(11,2),'WA':(1,3),'ID':(2,3),'MT':(3,3),'ND':(4,3),'MN':(5,3),'IL':(6,3),'WI':(7,3),'MI':(8,3),'NY':(9,3),'RI':(10,3),'MA':(11,3),
        'OR':(1,4),'NV':(2,4),'WY':(3,4),'SD':(4,4),'IA':(5,4),'IN':(6,4),'OH':(7,4),'PA':(8,4),'NJ':(9,4),'CT':(10,4),'CA':(1,5),'UT':(2,5),'CO':(3,5),'NE':(4,5),'MO':(5,5),'KY':(6,5),'WV':(7,5),'VA':(8,5),'MD':(9,5),'DE':(10,5),
        'AZ':(2,6),'NM':(3,6),'KS':(4,6),'AR':(5,6),'TN':(6,6),'NC':(7,6),'SC':(8,6),'OK':(4,7),'LA':(5,7),'MS':(6,7),'AL':(7,7),'GA':(8,7),'HI':(1,8),'TX':(4,8),'FL':(9,8)}
assert len(GRID) == 50 and set(GRID) == set(ABBR)
cnt = {}
for tag, f in (('1.5', 'nu_1.5000.npz'), ('5.3436', 'nu_5.3436.npz'), ('12', 'nu_12.0000.npz'), ('lam0.2', 'nus_5.3436_lam_0.200.npz')):
    a, ss = ld(f); c = (a < 0).sum(axis=1); cnt[tag] = c
    with open(OUT + f'tiles_{tag}.tex', 'w') as fh:
        for n in range(50):
            col, row = GRID[ABBR[n]]; fh.write('\\tile{%d}{%d}{%d}{%s}\n' % (col, row, 0 if c[n] == 0 else min(100, 18 + 14*int(c[n])), ABBR[n]))
    top = np.argsort(-c)[:6]
    print(tag, 'states with >=1 loss:', int((c > 0).sum()), 'max', int(c.max()), 'top', [(ABBR[i], int(c[i])) for i in top])
w('statemap.csv', ['abbr', 'state', 'col', 'row', 'n_1.5', 'n_nuhat', 'n_12', 'n_lam0.2'],
  [[ABBR[n], STATES[n], GRID[ABBR[n]][0], GRID[ABBR[n]][1], int(cnt['1.5'][n]), int(cnt['5.3436'][n]), int(cnt['12'][n]), int(cnt['lam0.2'][n])] for n in range(50)])

# ---- 10. employment held by the losing markets (weights = initial employment, as in aggregate welfare)
rows = []
for tag, f in (('1.5', 'nu_1.5000.npz'), ('5.3436', 'nu_5.3436.npz'), ('12', 'nu_12.0000.npz'), ('lam0.2', 'nus_5.3436_lam_0.200.npz')):
    zz = np.load(R + f); a = 100*np.asarray(zz['logdelta2']); L0 = np.asarray(zz['Lbase'])[:, :, 0].T   # (50, 23)
    lo = a < 0
    rows.append([tag, int(lo.sum()), 100*L0[lo].sum()/L0.sum(), 100*L0[:, 1:13][lo[:, 1:13]].sum()/L0[:, 1:13].sum()])
    print('losers hold', tag, rows[-1])
w('loser_weights.csv', ['run', 'n_losing', 'share_of_all_employment_pct', 'share_of_manufacturing_employment_pct'], rows)

# ---- 11. TeX tables for the appendix (generated, so no number is typed by hand)
def f(x, d): return ('%.*f' % (d, x)).replace('-', '$-$')
def hrs(d): return '%.1f' % (d['seconds']/3600.0)
with open(OUT + 'gridtable_logit.tex', 'w') as fh:
    for d in logit:
        dag = '$^\\dagger$' if d['nu'] in (2.5, 7.0) else ''
        row = [('%g' % d['nu']) if d['nu'] != NUH else '\\textbf{5.3436}', f(d['agg_welfare_pct'], 3), f(d['manuf_welfare_weighted_pct'], 3), f(d['share_loss_pct'], 2), f(d['share_loss_ss_pct'], 2),
               f(d['min_welfare_pct'], 2), f(d['manuf_ss'], 2), f(-d['eff_manuf_ss_pp'], 3), '%d / %d%s' % (d['baseline_evals'], d['cf_evals'], dag), hrs(d)]
        fh.write(' & '.join(row) + ' \\\\\n')
    fh.write('\\bottomrule\n')
with open(OUT + 'gridtable_nested.tex', 'w') as fh:
    for d in sorted([x for x in logit if x['nu'] == NUH] + [x for x in nest if x['nu'] == NUH], key=lambda d: -d['lam']):
        dag = '$^\\dagger$' if abs(d['lam']-0.6) < 1e-9 else ''
        row = ['%g' % d['lam'], f(d['nu_g'], 2), f(d['agg_welfare_pct'], 4), f(d['manuf_welfare_weighted_pct'], 3), f(d['share_loss_pct'], 2), f(d['share_loss_ss_pct'], 2), f(d['min_welfare_pct'], 2),
               f(-d['eff_manuf_ss_pp'], 3), '%d / %d%s' % (d['baseline_evals'], d['cf_evals'], dag), '%d / %d' % (d['baseline_wage_rebuilds'], d['cf_wage_rebuilds']), hrs(d)]
        fh.write(' & '.join(row) + ' \\\\\n')
    fh.write('\\bottomrule\n')
# leave-one-out error of the PCHIP-in-1/nu interpolation, interior grid points
nn = np.array([d['nu'] for d in logit])
with open(OUT + 'loo.tex', 'w') as fh:
    for k, lab in (('agg_welfare_pct', 'Aggregate welfare'), ('manuf_welfare_weighted_pct', 'Manufacturing welfare'), ('share_loss_pct', 'Markets losing, transition'), ('share_loss_ss_pct', 'Markets losing, long run'),
                   ('min_welfare_pct', 'Worst-hit market'), ('manuf_ss', 'Manufacturing share, long run'), ('eff_manuf_ss_pp', 'Effect on manufacturing share')):
        y = np.array([d[k] for d in logit]); e = []
        for i in range(1, len(nn)-1):
            m = np.ones(len(nn), bool); m[i] = False
            e.append((abs(float(PchipInterpolator(1.0/nn[m][::-1], y[m][::-1])(1.0/nn[i])) - y[i])/abs(y[i])*100, nn[i]))
        fh.write('%s & %.2f\\%% & %g\\\\\n' % (lab, max(e)[0], max(e)[1]))
    fh.write('\\bottomrule\n')
print('appendix tables written')
