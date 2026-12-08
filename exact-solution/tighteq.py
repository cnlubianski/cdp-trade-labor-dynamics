"""Tight-tolerance temporary equilibrium (the authors' wage problem, solved to ~1e-12 instead of a sum-of-squared-steps of 1e-7).
Same equations as base_year.solvewnew / solve_tvf:   om = GMC(X(om)),  with price index  P_h_om  and expenditure  X.
What changes is only the numerics:  warm-started price-index iteration with a tight tolerance, tight expenditure solve, and an Anderson-accelerated
version of the authors' 5%-damped wage update.   Stopping rule: max over ALL (sector, country) of |omef0 - om| / om  <  tol."""
import sys, os, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cdp import base_year as by
J, R, N = 22, 50, 87

def phat_c(om_rel, lam, T, G, gamma, Din_k, pf0, tol, maxit=100000):
    """Price-index fixed point (P_h_om), warm-started and run to a relative tolerance; vectorised over countries and sectors."""
    lom = np.log(om_rel); pf = pf0; it = 0; err = 1.0
    G3T = np.ascontiguousarray(G.reshape(N, J, J).transpose(0, 2, 1)); Din3 = Din_k.reshape(J, N, N); lamg = lam**(gamma/T[:, None]); Tc = T[:, None]
    while it < maxit and err > tol:
        lp = np.log(pf); lc = gamma*lom + np.matmul(G3T, lp.T[:, :, None])[:, :, 0].T
        c = np.exp(lc); v = lamg*c**(-1.0/Tc); ph = np.matmul(Din3, v[:, :, None])[:, :, 0]**(-Tc)
        err = np.max(np.abs(ph/pf - 1.0)); pf = ph; it += 1
    return pf, c, it

class AA:
    def __init__(self, m, mix): self.m, self.mix, self.X, self.F = m, mix, [], []
    def step(self, x, f):
        self.X.append(x.ravel().copy()); self.F.append(f.ravel().copy())
        if len(self.X) > self.m+1: self.X.pop(0); self.F.pop(0)
        if len(self.X) == 1: return x + self.mix*f
        dF = np.stack([self.F[i+1]-self.F[i] for i in range(len(self.F)-1)], 1); dX = np.stack([self.X[i+1]-self.X[i] for i in range(len(self.X)-1)], 1)
        g, *_ = np.linalg.lstsq(dF, f.ravel(), rcond=1e-12)
        return (x.ravel() + self.mix*f.ravel() - (dX + self.mix*dF) @ g).reshape(x.shape)

def solve_temp(om_start, Ljn_hat, VAR0, VAL0, Din_eff, Snp, lam, scale, b, tol=1e-12, m=8, mix=0.05, pf_init=None, x_init=None, max_it=3000, inner_tol=1e-14, max_step=0.25):
    """b: dict with T, B, G, gamma, alphas, io.  Din_eff: effective initial trade shares (pi for the baseline, (pi1/pi0)*pi for the counterfactual).
    scale: om0 (counterfactual: price index uses om/om0) or ones (baseline).  lam: productivity change (A_hat) or ones.
    Unknown x = log om; residual f = log(omef0/om); Anderson(m) on the authors' 5%-damped map, with a cap on the step in log points."""
    T, B, G, gamma, alphas, io = b['T'], b['B'], b['G'], b['gamma'], b['alphas'], b['io']
    ones_k = np.ones((J*N, N)); x = np.log(om_start); pf = np.ones((J, N)) if pf_init is None else pf_init; X = x_init; aa = AA(m, mix); res = np.inf; hist = []
    for it in range(1, max_it+1):
        om = np.exp(x)
        pf, c, _ = phat_c(om/scale, lam, T, G, gamma, Din_eff, pf, inner_tol)
        Dinp = by.Dinprime(Din_eff, ones_k, lam, c, pf, T, gamma)
        X = by.expenditure_fast(alphas, B, G, Dinp, om, Ljn_hat, Snp, VAR0, VAL0, io, x0=X, tol=inner_tol)
        omef = by.GMCnew(X, Dinp, B, gamma, Ljn_hat, VAR0, VAL0)
        f = np.log(omef/om); res = float(np.max(np.abs(np.expm1(f)))); hist.append(res)
        if res < tol: break
        xn = aa.step(x, f); d = xn - x; mx = np.abs(d).max()
        if not np.isfinite(mx): aa = AA(m, mix); xn = x + mix*f; d = xn - x; mx = np.abs(d).max()
        if mx > max_step: xn = x + d*(max_step/mx)
        x = xn
    wf0 = np.zeros((J, N)); wf0[:, :R] = om[:, :R]*Ljn_hat[:, :R]**(-B[:, :R]); wf0[:, R:] = om[:, R:]
    VARjnp = VAR0*om*Ljn_hat**(1-B); VALjnp = wf0*Ljn_hat*VAL0; Phat = np.prod(pf**alphas, axis=0)[None, :]
    return dict(om=om, wf0=wf0, VARjnp=VARjnp, VALjnp=VALjnp, Phat=Phat, Dinp=Dinp, Xp=X, phat=pf, iters=it, res=res, converged=res < tol)


# ------------------------------------------------------------------ Broyden/chord solver with a persistent inverse Jacobian
nU = J*R; nZ = nU + (N-R)
def _red(x): return np.concatenate([x[:, :R].reshape(-1), x[0, R:]])
def _full(z):
    x = np.empty((J, N)); x[:, :R] = z[:nU].reshape(J, R); x[:, R:] = z[nU:][None, :]; return x

class Chord:
    """x = log om reduced to the 1100 US labour markets + 37 country wages (foreign sectors share one wage).  Newton/Broyden steps with a persistent inverse Jacobian
    (pseudo-inverse: the price-level direction is neutral).  The inverse Jacobian is carried across periods and outer iterations and refreshed by Broyden updates."""
    def __init__(self, rcond=1e-4): self.Hinv = None; self.rcond = rcond; self.l = None
    def set_jacobian(self, Jm):
        U, s, Vt = np.linalg.svd(Jm); keep = s > self.rcond*s[0]
        self.Hinv = -(Vt[keep].T/s[keep]) @ U[:, keep].T                          # Delta z = Hinv f   (J dz = -f)
        self.l = U[:, -1].copy()                                                   # left null vector (Walras law); its component of f cannot be removed except by a uniform price-level shift

def make_ev(Ljn_hat, VAR0, VAL0, Din_eff, Snp, lam, scale, b, warm, inner_tol=1e-14):
    """Closure z -> (f, om, Dinp) for one period.  `warm` is a dict holding the last price index 'pf' and expenditure 'X' (warm starts)."""
    T, B, G, gamma, alphas, io = b['T'], b['B'], b['G'], b['gamma'], b['alphas'], b['io']; ones_k = np.ones((J*N, N))
    def ev(z):
        om = np.exp(_full(z)); pf, c, _ = phat_c(om/scale, lam, T, G, gamma, Din_eff, warm.get('pf', np.ones((J, N))), inner_tol); warm['pf'] = pf
        Dinp = by.Dinprime(Din_eff, ones_k, lam, c, pf, T, gamma)
        X = by.expenditure_fast(alphas, B, G, Dinp, om, Ljn_hat, Snp, VAR0, VAL0, io, x0=warm.get('X'), tol=inner_tol); warm['X'] = X
        omef = by.GMCnew(X, Dinp, B, gamma, Ljn_hat, VAR0, VAL0)
        return np.log(omef/om), om, Dinp
    return ev

def fd_jacobian(ev, z0, eps=1e-6):
    f0 = _red(ev(z0)[0]); Jm = np.zeros((nZ, nZ))
    for k in range(nZ):
        dz = np.zeros(nZ); dz[k] = eps; Jm[:, k] = (_red(ev(z0 + dz)[0]) - f0)/eps
    return Jm

def solve_period(ch, ev, z_start, tol=1e-12, max_it=60, max_step=0.3):
    """Broyden/chord solve of f(z) = 0 (price-level mode projected out) with the persistent inverse Jacobian in `ch`.  Returns (z, om, Dinp, iters, res)."""
    z = z_start.copy(); f, om, Dinp = ev(z); fr = _red(f); proj = lambda v: v - ch.l*(ch.l @ v)
    res = float(np.max(np.abs(np.expm1(proj(fr))))); it = 1
    while res >= tol and it < max_it:
        dz = ch.Hinv @ fr; mx = np.abs(dz).max()
        if mx > max_step: dz *= max_step/mx
        zn = z + dz; f, om, Dinp = ev(zn); frn = _red(f); it += 1; res = float(np.max(np.abs(np.expm1(proj(frn)))))
        if not np.isfinite(res): return z, om, Dinp, it, np.inf
        df = frn - fr; Hdf = ch.Hinv @ df; den = dz @ Hdf
        if abs(den) > 1e-14: ch.Hinv -= np.outer(dz + Hdf, dz @ ch.Hinv)/den
        z, fr = zn, frn
    return z, om, Dinp, it, res

def finish(om, Dinp, pf, X, Ljn_hat, VAR0, VAL0, b):
    B, alphas = b['B'], b['alphas']
    wf0 = np.zeros((J, N)); wf0[:, :R] = om[:, :R]*Ljn_hat[:, :R]**(-B[:, :R]); wf0[:, R:] = om[:, R:]
    return dict(om=om, wf0=wf0, VARjnp=VAR0*om*Ljn_hat**(1-B), VALjnp=wf0*Ljn_hat*VAL0, Phat=np.prod(pf**alphas, axis=0)[None, :], Dinp=Dinp, Xp=X, phat=pf)
