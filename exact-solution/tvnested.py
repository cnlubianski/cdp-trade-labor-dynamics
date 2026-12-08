"""Nested-logit (states as nests) version of the Step-3 baseline and of the China-shock counterfactual.  lam = nu_s/nu_g in (0, 1];  lam = 1 is CDP.
Reuses the validated building blocks of tvcf (temporary equilibria, data assembly) and nested.py (the mobility recursion, checked against a levels solution)."""
import numpy as np, time
import tvcf as T, nested as NS
J, R, TIME, BETA, RJ1 = T.J, T.R, T.TIME, T.BETA, T.RJ1
Sn, Kn = R, J+1                                            # 50 nests (states) x 23 markets

def mu_forward_nested(Y, mu0, lam):
    mu = mu0
    for t in range(0, TIME-1):
        mu, _ = NS.step(mu, Y[:, t+1]**BETA, lam, Sn, Kn); yield mu

class BaselineSeriesN(T.BaselineSeries):
    def __init__(self, S, Yb, pi_b2007, wages2007, Lhat2007, lam):
        super().__init__(S, Yb, pi_b2007, wages2007, Lhat2007); self.lam = lam
    def mu_iter(self, t_max=TIME):
        for t in range(min(28, t_max)): yield self.mu_adj[:, :, t]
        if t_max > 28:
            for k, m in enumerate(mu_forward_nested(self.Yb, self.mu_adj[:, :, 27], self.lam)):
                if 28 + k >= t_max: break
                yield m

def ldyn_and_den_nested(Yt, mu0, L0, lam):
    """Step-3 mobility path (streamed).  den[t] = N_t^(1/lam): the factor multiplying rw_t^(1/nu_s) in the value update (python t = 1..TIME-2)."""
    Ldyn = np.zeros((J+1, R, TIME)); Ldyn[:, :, 0] = L0.reshape(J+1, R, order='F'); den = np.zeros((TIME, RJ1))
    mu, _ = NS.step(mu0, Yt[:, 1]**BETA, lam, Sn, Kn); L = mu.T @ L0; Ldyn[:, :, 1] = L.reshape(J+1, R, order='F')
    for t in range(1, TIME-1):
        mu, Nn = NS.step(mu, Yt[:, t+1]**BETA, lam, Sn, Kn); den[t] = Nn**(1.0/lam)
        L = mu.T @ L; Ldyn[:, :, t+1] = L.reshape(J+1, R, order='F')
    return Ldyn, den

def solve_step3_nested(S3, nu_s, lam, Y0=None, tol=1e-3, max_iter=400, warm=True, log=print, damping=0.5, anderson=0):
    Y = np.ones((RJ1, TIME)) if Y0 is None else Y0.copy(); om_prev = None; hist = []; acc = T.Anderson(anderson, damping)
    for it in range(1, max_iter+1):
        t0 = time.perf_counter()
        Ldyn, den = ldyn_and_den_nested(Y, S3['mu0'], S3['L0'], lam); Ltemp = Ldyn[1:J+1, :, :]
        def fn(t):
            Lh = np.ones((J, T.N)); Lh[:, :R] = Ltemp[:, :, t+1]/Ltemp[:, :, t]; return Lh
        r = T.temp_eq_base(S3, fn, om_init=om_prev if warm else None); om_prev = r['om']
        Yn, ymax = T.step3_update(r['realwages'], den, Y, nu_s); hist.append(ymax)
        if log: log(f'  [nu_s={nu_s:.4f}, lam={lam:.3f}] baseline iteration {it}: Ymax = {ymax:.3e}  ({time.perf_counter()-t0:.0f}s, {np.mean(r["its"]):.1f} wage iters/t)')
        if ymax <= tol:
            return dict(Y=damping*Yn + (1-damping)*Y, Y_used=Y, Ymax_hist=hist, Ldyn=Ldyn, **{k: r[k] for k in ('pi_baseline', 'wages0', 'Ljn_hat0', 'realwages')})
        Yn[:, TIME-1] = 1.0; Yn[:, 0] = Y[:, 0]; Y = acc.step(Y, Yn); Y[:, TIME-1] = 1.0
    raise RuntimeError('step 3 (nested) did not converge')

def forward_pass_nested(V, bs, L0, lam, nu_s, rw=None, extras=False):
    """Counterfactual mobility path and (given rw = rwage^(1/nu_s)) the value update.  Same indexing as tvcf.forward_pass (MATLAB t = python t+1)."""
    it = bs.mu_iter(); mub1, mub2 = next(it), next(it)
    mu_aux, s_i = NS.step(mub2, V[:, 1]**BETA, lam, Sn, Kn)                      # mu1_tilde, normalised, and its row-sum factor
    Ldyn = np.zeros((J+1, R, TIME)); Ldyn[:, :, 0] = L0.reshape(J+1, R, order='F')
    L = mub1.T @ L0; Ldyn[:, :, 1] = L.reshape(J+1, R, order='F')
    mu, N2 = NS.step(mu_aux, V[:, 2]**BETA, lam, Sn, Kn)                         # mu(:,:,2)
    Y = None
    if rw is not None:
        Y = np.ones((RJ1, TIME)); Y[:, 1] = (s_i*N2)**(1.0/lam)*rw[:, 1]
    if extras:
        def dg(m): a, b, _ = NS.own_diag(m, Sn, Kn); return a, b
        dn_c = np.zeros((RJ1, TIME-1)); dw_c = np.zeros((RJ1, TIME-1)); dn_b = np.zeros((RJ1, TIME-1)); dw_b = np.zeros((RJ1, TIME-1))
        Lb = np.zeros((J+1, R, TIME)); Lb[:, :, 0] = Ldyn[:, :, 0]; lb = mub1.T @ L0; Lb[:, :, 1] = lb.reshape(J+1, R, order='F')
        lb = mub2.T @ lb; Lb[:, :, 2] = lb.reshape(J+1, R, order='F')
        dn_b[:, 0], dw_b[:, 0] = dg(mub1); dn_b[:, 1], dw_b[:, 1] = dg(mub2); dn_c[:, 0], dw_c[:, 0] = dg(mu_aux); dn_c[:, 1], dw_c[:, 1] = dg(mu)
    mub_prev = mub2
    L = mu.T @ L; Ldyn[:, :, 2] = L.reshape(J+1, R, order='F')
    for t in range(2, TIME-1):
        mub_t1 = next(it); Rn, Rw = NS.baseline_ratios(mub_t1, mub_prev, Sn, Kn)
        mu, Nn = NS.step(mu, V[:, t+1]**BETA, lam, Sn, Kn, Rn, Rw)
        if rw is not None: Y[:, t] = Nn**(1.0/lam)*rw[:, t]
        mub_prev = mub_t1
        if extras:
            dn_c[:, t], dw_c[:, t] = dg(mu); dn_b[:, t], dw_b[:, t] = dg(mub_t1)
            if t+1 < TIME-1: lb = mub_t1.T @ lb; Lb[:, :, t+1] = lb.reshape(J+1, R, order='F')
        if t+1 < TIME-1: L = mu.T @ L; Ldyn[:, :, t+1] = L.reshape(J+1, R, order='F')
    Ldyn[:, :, TIME-1] = 0
    if rw is not None: Y[:, TIME-1] = 1.0
    ex = dict(dn_c=dn_c, dw_c=dw_c, dn_b=dn_b, dw_b=dw_b, Lbase=Lb) if extras else None
    return Ldyn, Y, ex

def solve_cf_nested(S, bs, nu_s, lam, V0=None, tol=1e-3, damping=0.5, max_iter=400, wage_tol=1e-7, warm=True, log=print, anderson=0):
    L0 = S['L0_initial']; V = np.ones((RJ1, TIME)) if V0 is None else V0.copy(); om_prev = None; hist = []; acc = T.Anderson(anderson, damping)
    for it in range(1, max_iter+1):
        t0 = time.perf_counter()
        Ld, _, _ = forward_pass_nested(V, bs, L0, lam, nu_s)
        realw, its, oms = T.temp_eq_cf(Ld, S, bs, om_init=om_prev if warm else None, tol=wage_tol); om_prev = oms
        _, Y, ex = forward_pass_nested(V, bs, L0, lam, nu_s, rw=T.rw_from_realw(realw, nu_s), extras=True)
        Vc = V.copy(); Vc[:, -1] = 1.0
        ymax = float(np.abs(Y[:, 1:] - Vc[:, 1:]).max()); hist.append(ymax)
        if log: log(f'  [nu_s={nu_s:.4f}, lam={lam:.3f}] counterfactual iteration {it}: Ymax = {ymax:.3e}  ({time.perf_counter()-t0:.0f}s, {np.mean(its):.1f} wage iters/t)')
        if ymax <= tol:
            return dict(V_used=V, V=damping*Y + (1-damping)*Vc, Ymax_hist=hist, Ldyn=Ld, realwages=realw, rwage=T.rwage_array(realw), **ex)
        Y[:, TIME-1] = 1.0; Y[:, 0] = Vc[:, 0]; V = acc.step(Vc, Y); V[:, TIME-1] = 1.0
    raise RuntimeError('counterfactual (nested) did not converge')

def logdelta_nested(cf, nu_s, lam, beta=BETA):
    """Equation (28) with nested stay probabilities: log C_hat - nu_g log(Pn_hat) - nu_s log(Pw_hat), hats = baseline / counterfactual.  Returns (logdelta2, logdeltaSS2), each (50, 23)."""
    nu_g = nu_s/lam; Tn = TIME; to = lambda d: d.reshape(23, 50, d.shape[1], order='F').transpose(1, 0, 2)
    ext = lambda a: np.concatenate([a, a[:, :, -1:]], axis=2)
    hn = ext(to(cf['dn_b']))/ext(to(cf['dn_c'])); hw = ext(to(cf['dw_b']))/ext(to(cf['dw_c']))
    lev = np.cumprod(cf['rwage'][:, :, :Tn-1], axis=2); lev = np.concatenate([lev, lev[:, :, -1:]], axis=2); hatlev = 1.0/lev
    pen = nu_g*np.log(hn) + nu_s*np.log(hw)
    bv = beta**np.arange(Tn, dtype=float); bv[-1] = bv[-1]/(1-beta)
    term = bv[None, None, :]*(np.log(hatlev) - pen); tail = np.cumsum(term[:, :, ::-1], axis=2)[:, :, ::-1]
    ld2 = (1-beta)*tail[:, :, 1]/beta
    termSS = bv[None, None, :]*(np.log(hatlev[:, :, 198:199]) - pen[:, :, 198:199])
    return ld2, (1-beta)*termSS[:, :, 1:].sum(axis=2)/beta
