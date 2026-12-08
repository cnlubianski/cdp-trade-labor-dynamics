"""[LEGACY] The AUTHORS' algorithm (damped Jacobi iteration, stopping rule 1e-3, wage tolerance 1e-7) ported to Python; kept for comparison with run_exact.py.
Full pipeline for one value of nu:  Step 3 (2007-forward baseline)  ->  Step 4 (series)  ->  China-shock counterfactual  ->  outputs.
usage: python3 -I legacy/run_authors_algorithm.py NU OUTDIR [--warm-from NPZ] [--tol3 1e-3] [--tolcf 1e-3] [--damping 0.5] [--wage-tol 1e-7] [--tag NAME]"""
import sys, os, time, json, argparse, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import tvcf as T
from cdp import welfare as W, effects as E

ap = argparse.ArgumentParser(); ap.add_argument('nu', type=float); ap.add_argument('outdir')
ap.add_argument('--warm-from', default=None); ap.add_argument('--tol3', type=float, default=1e-3); ap.add_argument('--tolcf', type=float, default=1e-3)
ap.add_argument('--damping', type=float, default=0.5); ap.add_argument('--wage-tol', type=float, default=1e-7); ap.add_argument('--tag', default=None); ap.add_argument('--anderson', type=int, default=0)
a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True)
tag = a.tag or f'nu_{a.nu:.4f}'; lg = lambda s: print(s, flush=True)
t0 = time.time(); Yb0 = V0 = None
if a.warm_from:
    z = np.load(a.warm_from); Yb0, V0 = z['Yb'], z['V']
S3 = T.load_step3()
base = T.solve_step3(S3, a.nu, Y0=Yb0, tol=a.tol3, damping=a.damping, log=lg, anderson=a.anderson)
t_base = time.time()-t0
S = T.load_static()
bs = T.BaselineSeries(S, base['Y_used'], base['pi_baseline'], base['wages0'], base['Ljn_hat0'])
step3_hist = base['Ymax_hist']; Yb = base['Y']; del base, S3
cf = T.solve_cf(S, bs, a.nu, V0=V0, tol=a.tolcf, damping=a.damping, wage_tol=a.wage_tol, log=lg, anderson=a.anderson)
L0w = np.loadtxt(T.L0_CSV, delimiter=',').reshape(-1)[:1150]
st, arr = T.outputs(cf, a.nu, L0w, E, W)
st.update(step3_iterations=len(step3_hist), step3_Ymax_final=step3_hist[-1], cf_iterations=len(cf['Ymax_hist']), cf_Ymax_final=cf['Ymax_hist'][-1],
          tol3=a.tol3, tolcf=a.tolcf, damping=a.damping, anderson=a.anderson, wage_tol=a.wage_tol, seconds_step3=t_base, seconds_total=time.time()-t0)
np.savez_compressed(os.path.join(a.outdir, tag + '.npz'), Yb=Yb, V=cf['V'], Ldyn=cf['Ldyn'], Lbase=cf['Lbase'], rwage=cf['rwage'].astype(np.float32),
                    step3_hist=step3_hist, cf_hist=cf['Ymax_hist'], **arr)
json.dump(st, open(os.path.join(a.outdir, tag + '.json'), 'w'), indent=1)
print(json.dumps(st))
