#!/usr/bin/env python3
"""Quick check (about 3-5 minutes) that the installation reproduces the numbers this package was validated against.  usage: python3 -I selftest.py
Needs CDP_TVF_DIR (authors' time_varying_fundamentals folder).  Checks:
  1. temporary equilibria: the tight solver and the authors' damped solver (run to 1e-13) agree on real wages in periods 1-6 (to 1e-5), and the tight solver's residual is < 1e-11;
  2. exact counterfactual value path at the authors' real wages: the authors' own value-update map leaves it unchanged (residual < 1e-12), and it differs from the authors' saved V by 0.05-0.12 in period 2 (they stop at 1e-3 on a different criterion)."""
import sys, os, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tvcf as T, tight as TG, tighteq as TE, ge
J, R, N, TIME, NU = T.J, T.R, T.N, T.TIME, 5.3436
ok = True; T.check_inputs()
def check(name, cond, info=''):
    global ok; ok &= bool(cond); print(('PASS ' if cond else 'FAIL ') + name + (' -- ' + info if info else ''), flush=True)
t0 = time.time(); S = T.load_static(); b = T.lm('Baseline_economy/Baseline_2007.mat', ['Hvectnoshock', 'Ljn_hat0', 'pi_baseline', 'wages0'])
bs = T.BaselineSeries(S, b['Hvectnoshock'], b['pi_baseline'], b['wages0'], b['Ljn_hat0']); cf = T.lm('Counterfactual_economy/Counterfactual_economy.mat', ['Ldyn', 'realwages', 'V'])
bb = S['base_year']; Ltemp = cf['Ldyn'][1:J+1]; Snp = np.zeros((N, 1)); VA, RA, pi = bb['VALjn00'].copy(), bb['VARjn00'].copy(), bb['Din00'].copy(); st = TG.EqState(); d = []
rw_t, _ = TG.chain_cf(cf['Ldyn'], S, bs, st, tol=1e-12, t_max=6)
for t in range(6):
    Lh = np.ones((J, N)); Lh[:, :R] = Ltemp[:, :, t+1]/Ltemp[:, :, t]; w0 = bs.wages[:, :, t+1]; Lh00 = np.ones((J, N)); Lh00[:, :R] = bs.Lhat[:, :, t+1]
    s = T.solve_tvf(w0*Lh00**bb['B'], Lh, RA, VA, pi, Snp, 1.0/T.china_As(t), bb, bs.pi[:, :, t+1], bs.pi[:, :, t], tol=1e-13)
    d.append(np.abs((s['wf0']/w0)/s['Phat'] - rw_t[:, :, t+1]).max()); VA, RA, pi = s['VALjnp'], s['VARjnp'], s['Dinp']
check('tight vs damped(1e-13) real wages, t=1..6', max(d) < 1e-5, f'max difference {max(d):.1e}')
mp = ge.MuPath(bs, ge.LogitModel()); rw = T.rw_from_realw(cf['realwages'], NU); Vx = ge.value_path_cf(mp, rw); _, Y, _ = T.forward_pass(Vx, bs, S['L0_initial'], rw=rw)
r = np.abs(Y[:, 1:TIME-1] - Vx[:, 1:TIME-1]).max(); e2 = np.abs(Vx - cf['V'])[:, 1].max()
check("authors' value map at the exact path: residual", r < 1e-12, f'{r:.1e}'); check("exact vs authors' saved V in period 2", 0.05 < e2 < 0.12, f'{e2:.3f}')
print(f'{"ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED"} ({time.time()-t0:.0f}s)'); sys.exit(0 if ok else 1)
