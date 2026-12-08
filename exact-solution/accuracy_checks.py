#!/usr/bin/env python3
"""Accuracy checks of the authors' published solution (all from files in the authors' folder; no GE solve needed).
usage: python3 -I accuracy_checks.py {value-path | wage-tol | chain | compare RESULTS_DIR} [--out accuracy_results]
  value-path : at the authors' own real wages, the exact value path (backward recursion) vs the authors' saved V (counterfactual) and Hvectnoshock (baseline needs run_exact)
  wage-tol   : period t = 1 temporary equilibrium: the authors' damped solver at tolerances 1e-7, 1e-10, 1e-13 vs the tight solver (residual with the price-level mode projected out)
  chain      : the full 198-period chain of temporary equilibria at the authors' saved employment path, tight (1e-12) vs the authors' saved real wages
  compare    : headline statistics of the authors' saved counterfactual vs the exact GE solution at nu_hat (RESULTS_DIR/nu_5.3436.json)"""
import sys, os, json, time, argparse, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tvcf as T, tight as TG, tighteq as TE, ge
from cdp import welfare as W, effects as E
NU = 5.3436; J, R, N, TIME = T.J, T.R, T.N, T.TIME
ap = argparse.ArgumentParser(); ap.add_argument('what'); ap.add_argument('dir', nargs='?'); ap.add_argument('--out', default='accuracy_results'); a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
def lg(s): print(s, flush=True)
def authors():
    S = T.load_static(); b = T.lm('Baseline_economy/Baseline_2007.mat', ['Hvectnoshock', 'Ljn_hat0', 'pi_baseline', 'wages0'])
    bs = T.BaselineSeries(S, b['Hvectnoshock'], b['pi_baseline'], b['wages0'], b['Ljn_hat0'])
    cf = T.lm('Counterfactual_economy/Counterfactual_economy.mat', ['Ldyn', 'realwages', 'V']); return S, bs, cf
out = {}
if a.what == 'value-path':
    S, bs, cf = authors(); mp = ge.MuPath(bs, ge.LogitModel()); rw = T.rw_from_realw(cf['realwages'], NU); Vx = ge.value_path_cf(mp, rw)
    d = np.abs(Vx - cf['V'])[:, 1:TIME-1]
    out = dict(max_abs_error=float(d.max()), argmax_t=int(d.max(axis=0).argmax()+2), by_t={int(t): float(d[:, t-2].max()) for t in (2, 3, 4, 8, 12, 28, 29, 60, 100, 150, 198)})
    _, Y, _ = T.forward_pass(Vx, bs, S['L0_initial'], rw=rw); out['residual_of_authors_map_at_exact_path'] = float(np.abs(Y[:, 1:TIME-1] - Vx[:, 1:TIME-1]).max())
    lg("authors' counterfactual value path vs exact value path at the authors' real wages:"); lg(json.dumps(out, indent=1))
elif a.what == 'wage-tol':
    S, bs, cf = authors(); b = S['base_year']; Ltemp = cf['Ldyn'][1:J+1]; Snp = np.zeros((N, 1)); t = 0
    Lh = np.ones((J, N)); Lh[:, :R] = Ltemp[:, :, 1]/Ltemp[:, :, 0]; w0 = bs.wages[:, :, 1]; Lh00 = np.ones((J, N)); Lh00[:, :R] = bs.Lhat[:, :, 1]; om0 = w0*(Lh00**b['B'])
    with np.errstate(divide='ignore', invalid='ignore'): piK = (bs.pi[:, :, 1]/bs.pi[:, :, 0])*b['Din00']
    piK[np.isnan(piK)] = 0.0; VAL0, VAR0 = b['VALjn00'], b['VARjn00']; warm = {}
    ev = TE.make_ev(Lh, VAR0, VAL0, piK, Snp, 1.0/T.china_As(t), om0, b, warm); ch = TE.Chord(1e-4); ch.set_jacobian(TE.fd_jacobian(ev, TE._red(np.log(om0))))
    proj = lambda f: float(np.max(np.abs(np.expm1(TE._red(f) - ch.l*(ch.l @ TE._red(f))))))
    z, om_t, Dinp, it, res = TE.solve_period(ch, ev, TE._red(np.log(om0)), tol=1e-12); rwt = None
    f_t, om_tight, _ = ev(z); fin_t = TE.finish(om_tight, Dinp, warm['pf'], warm['X'], Lh, VAR0, VAL0, b); rw_tight = (fin_t['wf0']/w0)/fin_t['Phat']
    out['tight'] = dict(iterations=it, residual=res)
    for tol in (1e-7, 1e-10, 1e-13):
        t0 = time.time(); s = T.solve_tvf(om0, Lh, VAR0, VAL0, b['Din00'], Snp, 1.0/T.china_As(t), b, bs.pi[:, :, 1], bs.pi[:, :, 0], tol=tol); rwa = (s['wf0']/w0)/s['Phat']
        f_a, _, _ = ev(TE._red(np.log(s['om']))); out[f'authors_damped_tol_{tol:g}'] = dict(iterations=s['iters'], projected_residual=proj(f_a), max_real_wage_diff_vs_tight=float(np.abs(rwa - rw_tight)[:, :R].max()), seconds=time.time()-t0)
        lg(f'authors tol {tol:g}: ' + json.dumps(out[f'authors_damped_tol_{tol:g}']))
    out['median_abs_real_wage_change_t1'] = float(np.median(np.abs(rw_tight[:, :R] - 1)))
elif a.what == 'chain':
    S, bs, cf = authors(); st = TG.EqState(); t0 = time.time(); rw, its = TG.chain_cf(cf['Ldyn'], S, bs, st, tol=1e-12, log=lg)
    d = np.abs(rw[:, :R, 1:TIME-1] - cf['realwages'][:, :R, 1:TIME-1]); sig = np.abs(cf['realwages'][:, :R, 1:TIME-1] - 1)
    out = dict(seconds=time.time()-t0, mean_iterations=float(np.mean(its)), max_abs_diff=float(d.max()), p999=float(np.percentile(d, 99.9)), median=float(np.median(d)), median_abs_signal=float(np.median(sig)),
               share_of_cells_with_error_gt_signal_pct=float(100*(d > sig).mean()))
    lg(json.dumps(out, indent=1))
elif a.what == 'compare':
    ex = json.load(open(os.path.join(a.dir, 'nu_5.3436.json'))); S, bs, cf = authors()
    au = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results', 'authors_start.json'))) if os.path.exists(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results', 'authors_start.json')) else None
    out = dict(exact=ex, authors=au)
    if au:
        lg(f"{'statistic':34s}{'authors saved solution':>24s}{'exact GE':>14s}{'difference':>14s}")
        for k in au:
            if k in ex and isinstance(au[k], (int, float)): lg(f'{k:34s}{au[k]:24.5f}{ex[k]:14.5f}{ex[k]-au[k]:14.5f}')
json.dump(out, open(os.path.join(a.out, a.what + '.json'), 'w'), indent=1)
