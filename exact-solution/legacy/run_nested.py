"""Nested-logit (states as nests) pipeline for one (nu_s, lam):  Step 3 baseline -> Step 4 series -> China-shock counterfactual -> outputs.
usage: python3 -I run_nested.py NU_S LAM OUTDIR [--warm-from NPZ] [--anderson M] [--tol3 1e-3] [--tolcf 1e-3] [--tag NAME]"""
import sys, os, time, json, argparse, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import tvcf as T, tvnested as TN
from cdp import effects as E

ap = argparse.ArgumentParser(); ap.add_argument('nu_s', type=float); ap.add_argument('lam', type=float); ap.add_argument('outdir')
ap.add_argument('--warm-from', default=None); ap.add_argument('--tol3', type=float, default=1e-3); ap.add_argument('--tolcf', type=float, default=1e-3)
ap.add_argument('--damping', type=float, default=0.5); ap.add_argument('--wage-tol', type=float, default=1e-7); ap.add_argument('--tag', default=None); ap.add_argument('--anderson', type=int, default=0)
a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True)
tag = a.tag or f'nus_{a.nu_s:.4f}_lam_{a.lam:.3f}'; lg = lambda s: print(s, flush=True)
t0 = time.time(); Yb0 = V0 = None
if a.warm_from: z = np.load(a.warm_from); Yb0, V0 = z['Yb'], z['V']
S3 = T.load_step3()
base = TN.solve_step3_nested(S3, a.nu_s, a.lam, Y0=Yb0, tol=a.tol3, damping=a.damping, log=lg, anderson=a.anderson); t_base = time.time()-t0
S = T.load_static()
bs = TN.BaselineSeriesN(S, base['Y_used'], base['pi_baseline'], base['wages0'], base['Ljn_hat0'], a.lam)
step3_hist = base['Ymax_hist']; Yb = base['Y']; del base, S3
cf = TN.solve_cf_nested(S, bs, a.nu_s, a.lam, V0=V0, tol=a.tolcf, damping=a.damping, wage_tol=a.wage_tol, log=lg, anderson=a.anderson)
L0w = np.loadtxt(T.L0_CSV, delimiter=',').reshape(-1)[:1150]
ld2, ldSS2 = TN.logdelta_nested(cf, a.nu_s, a.lam); Lm = L0w.reshape(23, 50, order='F').T
st = dict(nu_s=a.nu_s, lam=a.lam, nu_g=a.nu_s/a.lam, agg_welfare_pct=float(100*(Lm*ld2).sum()), agg_welfare_ss_pct=float(100*(Lm*ldSS2).sum()),
          manuf_welfare_weighted_pct=float(100*(Lm[:, 1:13]*ld2[:, 1:13]).sum()/Lm[:, 1:13].sum()), nonmanuf_welfare_weighted_pct=float(100*(Lm[:, 13:23]*ld2[:, 13:23]).sum()/Lm[:, 13:23].sum()),
          share_loss_pct=float(100*(ld2 < 0).mean()), share_loss_ss_pct=float(100*(ldSS2 < 0).mean()), min_welfare_pct=float(100*ld2.min()), max_welfare_pct=float(100*ld2.max()))
st.update(E.headline_stats(cf['Lbase'], cf['Ldyn']))
st.update(step3_iterations=len(step3_hist), step3_Ymax_final=step3_hist[-1], cf_iterations=len(cf['Ymax_hist']), cf_Ymax_final=cf['Ymax_hist'][-1], tol3=a.tol3, tolcf=a.tolcf,
          damping=a.damping, anderson=a.anderson, wage_tol=a.wage_tol, seconds_step3=t_base, seconds_total=time.time()-t0)
np.savez_compressed(os.path.join(a.outdir, tag + '.npz'), Yb=Yb, V=cf['V'], Ldyn=cf['Ldyn'], Lbase=cf['Lbase'], rwage=cf['rwage'].astype(np.float32), logdelta2=ld2, logdeltaSS2=ldSS2,
                    step3_hist=step3_hist, cf_hist=cf['Ymax_hist'])
json.dump(st, open(os.path.join(a.outdir, tag + '.json'), 'w'), indent=1); print(json.dumps(st))
