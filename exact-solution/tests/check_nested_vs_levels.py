"""Brute-force check of the nested hat-algebra recursion against the model solved in LEVELS (backward induction) on a small economy."""
import sys, numpy as np
import os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nested as N
rng = np.random.default_rng(7); S, K = 3, 4; n = S*K; Tn = 40; beta = 0.9; nu_s = 1.3
def lse(x, axis): m = x.max(axis=axis, keepdims=True); return (m + np.log(np.exp(x - m).sum(axis=axis, keepdims=True))).squeeze(axis)
def solve_levels(u, tau, lam):
    nu_g = nu_s/lam; v = np.zeros((Tn+2, n)); mu = np.zeros((Tn+1, n, n)); Pn = np.zeros((Tn+1, n, S))
    for t in range(Tn, 0, -1):
        z = (beta*v[t+1][None, :] - tau[t])                                    # (i, k)
        Z = nu_s*lse((z/nu_s).reshape(n, S, K), 2)                              # (i, m)
        v[t] = u[t] + nu_g*lse(Z/nu_g, 1)
        Pm = np.exp(Z/nu_g - lse(Z/nu_g, 1)[:, None]); Ws = np.exp((z/nu_s).reshape(n, S, K) - (Z/nu_s)[:, :, None])
        mu[t] = (Pm[:, :, None]*Ws).reshape(n, n)
    return v, mu
for lam in (1.0, 0.7, 0.4):
    tau = rng.uniform(0.5, 3.0, (Tn+1, n, n)); tau[:] = tau[0] + 0.1*rng.standard_normal((Tn+1, n, n))      # time-varying costs, shared by both economies
    ub = np.cumsum(0.02*rng.standard_normal((Tn+1, n)), axis=0)                                            # baseline log real wages (levels)
    uc = ub + np.cumsum(0.03*rng.standard_normal((Tn+1, n)), axis=0)                                        # counterfactual
    vb, mub = solve_levels(ub, tau, lam); vc, muc = solve_levels(uc, tau, lam)
    Dl = vc - vb                                                                                           # level value difference
    errs = []; errsV = []
    for t in range(3, Tn-1):
        Vb_next = np.exp(beta*(Dl[t+1] - Dl[t])/nu_s)                                                       # V_{t+1}^beta  (relative value change)
        Rn, Rw = N.baseline_ratios(mub[t], mub[t-1], S, K)
        mu_hat, Nn = N.step(muc[t-1], Vb_next, lam, S, K, Rn, Rw)
        errs.append(np.abs(mu_hat - muc[t]).max())
        rw = np.exp((uc[t]-ub[t]) - (uc[t-1]-ub[t-1]))                                                      # real-wage growth relative to baseline (CDP's rwage)
        V_t = rw**(1/nu_s) * Nn**(1/lam)
        errsV.append(np.abs(V_t - np.exp((Dl[t]-Dl[t-1])/nu_s)).max())
    print(f'lambda = {lam}: max |mu_hat - mu_levels| = {max(errs):.2e}   max |V_hat - exp(dDelta/nu_s)| = {max(errsV):.2e}')
# lambda = 1 collapses to the authors' recursion
lam = 1.0; mu_prev = muc[10]; mb_t, mb_m = mub[11], mub[10]; Vb = np.exp(beta*(Dl[12]-Dl[11])/nu_s)
Rn, Rw = N.baseline_ratios(mb_t, mb_m, S, K); mu_hat, Nn = N.step(mu_prev, Vb, 1.0, S, K, Rn, Rw)
num = (mb_t/mb_m)*mu_prev*Vb[None, :]; den = num.sum(axis=1); print('lambda=1 vs CDP recursion: mu diff', np.abs(mu_hat - num/den[:, None]).max(), ' N diff', np.abs(Nn - den).max())
