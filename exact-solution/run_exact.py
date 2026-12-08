#!/usr/bin/env python3
"""One value of nu (and optionally of the nested-logit parameter lam), solved to a tight numerical tolerance:  exact 2007-forward baseline (Step 3)  ->  Step-4 series  ->  exact China-shock counterfactual  ->  outputs.
usage:  python3 -I run_exact.py NU OUTDIR [--lam LAM] [--warm-from OUTDIR/other.npz] [--f-tol 1e-9] [--wage-tol 1e-12] [--tag NAME]
Both general-equilibrium problems are solved by Newton-Krylov on the path of US real wages (see ge.py).  Environment: CDP_TVF_DIR = authors' time_varying_fundamentals folder."""
import sys, os, time, json, argparse, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ.setdefault('OMP_NUM_THREADS', '2')
import tvcf as T, ge
from cdp import welfare as W, effects as E
J, R, N, TIME = T.J, T.R, T.N, T.TIME

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('nu', type=float, help='taste dispersion nu (nested logit: the within-state dispersion nu_s)'); ap.add_argument('outdir')
    ap.add_argument('--lam', type=float, default=1.0, help='nested logit (states are nests): lam = nu_s/nu_g in (0,1]; lam = 1 is CDP (default)')
    ap.add_argument('--warm-from', default=None); ap.add_argument('--f-tol', type=float, default=1e-8); ap.add_argument('--wage-tol', type=float, default=1e-12)
    ap.add_argument('--rdiff', type=float, default=1e-4); ap.add_argument('--tag', default=None); ap.add_argument('--maxiter', type=int, default=60)
    ap.add_argument('--resume', action='store_true', help='continue from checkpoints in OUTDIR (written after every Newton step)')
    a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True); nu = a.nu; lam = a.lam; model = ge.LogitModel() if lam == 1.0 else ge.NestedModel(lam); tag = a.tag or (f'nu_{nu:.4f}' if lam == 1.0 else f'nus_{nu:.4f}_lam_{lam:.3f}')
    def lg(s): print(time.strftime('%H:%M:%S '), s, flush=True)
    T.check_inputs(); t0 = time.time(); lg(f'nu = {nu}, lambda = {lam}: loading inputs')
    S3 = T.load_step3()
    if a.warm_from:
        w = np.load(a.warm_from); Y0, xb0, xc0 = w['Yb'], w['xb'], w['xc']; lg(f'warm start from {a.warm_from} (nu = {float(w["nu"])})')
    else:
        Y0 = T.lm('Baseline_economy/Baseline_2007.mat', ['Hvectnoshock'])['Hvectnoshock']; xb0 = None
        xc0 = np.log(T.lm('Counterfactual_economy/Counterfactual_economy.mat', ['realwages'])['realwages'][:, :R, 1:TIME-1]).ravel()
    # ---------------- baseline
    gb = ge.GEBaseline(S3, nu, model=model, tol_w=a.wage_tol, log=lg); lg('baseline: Newton-Krylov on US real wages'); ckb = os.path.join(a.outdir, tag + '_ckpt_baseline.npz'); ckc = os.path.join(a.outdir, tag + '_ckpt_cf.npz')
    if a.resume and os.path.exists(ckb): z = np.load(ckb); xb0, Y0 = z['x'], z['Y']; lg(f'resuming baseline from {ckb} (max residual then {float(z["max_residual"]):.1e})')
    xb, rb, resb = gb.solve_from(Y0, f_tol=a.f_tol, x0=xb0, rdiff=a.rdiff, maxiter=a.maxiter, ckpt=ckb)
    lg(f'baseline converged: max|log G(x) - x| = {resb:.2e}, {gb.nev} evaluations, value-path shooting residual {gb.shoot_res:.1e}  ({time.time()-t0:.0f}s)')
    Yb = gb.Y.copy(); nb = gb.nev; hist_b = list(gb.hist); wage_fail_b = gb.st.fail
    S = T.load_static(); bs = model.series(S, Yb, rb); del rb, gb, S3
    # ---------------- counterfactual
    gc = ge.GECounterfactual(S, bs, nu, model=model, tol_w=a.wage_tol, log=lg); lg('counterfactual: Newton-Krylov on US real wages')
    x0c = xc0
    if a.resume and os.path.exists(ckc): x0c = np.load(ckc)['x']; lg(f'resuming counterfactual from {ckc}')
    xc, rc, resc = gc.solve_from(_pad(x0c), f_tol=a.f_tol, rdiff=a.rdiff, maxiter=a.maxiter, ckpt=ckc)
    lg(f'counterfactual converged: max|log G(x) - x| = {resc:.2e}, {gc.nev} evaluations  ({time.time()-t0:.0f}s)')
    cf = dict(Lbase=rc['Lbase'], Ldyn=rc['Ldyn'], rwage=T.rwage_array(rc['realwages']))
    L0w = np.loadtxt(T.L0_CSV, delimiter=',').reshape(-1)[:1150]
    if lam == 1.0: cf.update(diag_b=rc['diag_b'], diag_cf=rc['diag_cf']); st, arr = T.outputs(cf, nu, L0w, E, W)
    else: st, arr = outputs_nested(rc, cf, nu, lam, L0w)
    st.update(nu=nu, lam=lam, nu_g=nu/lam, baseline_residual=resb, cf_residual=resc, baseline_evals=nb, cf_evals=gc.nev, f_tol=a.f_tol, wage_tol=a.wage_tol, rdiff=a.rdiff,
              baseline_wage_rebuilds=wage_fail_b, cf_wage_rebuilds=gc.st.fail, seconds=time.time()-t0)
    np.savez_compressed(os.path.join(a.outdir, tag + '.npz'), nu=nu, lam=lam, Yb=Yb, xb=xb, xc=xc, V=rc['V'], Ldyn=rc['Ldyn'], Lbase=rc['Lbase'], rwage=cf['rwage'].astype(np.float32),
                        hist_b=hist_b, hist_c=gc.hist, **arr)
    json.dump(st, open(os.path.join(a.outdir, tag + '.json'), 'w'), indent=1); lg('done: ' + json.dumps({k: st[k] for k in ('agg_welfare_pct', 'manuf_welfare_weighted_pct', 'share_loss_pct')}))

def outputs_nested(rc, cf, nu_s, lam, L0w):
    import tvnested as TN
    cf = dict(cf, **{k: rc[k] for k in ('dn_c', 'dw_c', 'dn_b', 'dw_b')}); ld2, ldSS2 = TN.logdelta_nested(cf, nu_s, lam); Lm = L0w.reshape(23, 50, order='F').T
    st = dict(agg_welfare_pct=float(100*(Lm*ld2).sum()), agg_welfare_ss_pct=float(100*(Lm*ldSS2).sum()),
              manuf_welfare_weighted_pct=float(100*(Lm[:, 1:13]*ld2[:, 1:13]).sum()/Lm[:, 1:13].sum()), nonmanuf_welfare_weighted_pct=float(100*(Lm[:, 13:23]*ld2[:, 13:23]).sum()/Lm[:, 13:23].sum()),
              share_loss_pct=float(100*(ld2 < 0).mean()), share_loss_ss_pct=float(100*(ldSS2 < 0).mean()), min_welfare_pct=float(100*ld2.min()), max_welfare_pct=float(100*ld2.max()))
    st.update(E.headline_stats(cf['Lbase'], cf['Ldyn'])); return st, dict(logdelta2=ld2, logdeltaSS2=ldSS2)

def _pad(x):
    """x (log real wages, flattened (J,R,198)) -> a realwages-like array (J,N,TIME) accepted by GECounterfactual.solve_from"""
    rw = np.ones((J, N, TIME)); rw[:, :R, 1:TIME-1] = np.exp(x).reshape(J, R, TIME-2); return rw

if __name__ == '__main__': main()
