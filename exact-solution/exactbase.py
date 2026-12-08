"""Exact value path of the 2007-forward baseline (Step 3) for GIVEN real wages, by shooting on two 1150-vectors.
Logit (CDP):   Y_t = rw_t * sum_j mu_{t-1}[i,j] Y_{t+1}[j]^beta,   mu_t = rownorm(mu_{t-1} * Y_{t+1}^beta)   (t = 2..199, Y_200 = 1).
With E_t = prod_{u=2..t} Y_u and F(E)[i] = sum_j mu0[i,j] E[j]^beta  the recursion telescopes:   E_t = cp_t * F(E_{t+1}) / q,   cp_t = prod_{u<=t} rw_u,  q = F(E_2),  E_200 = E_199.
Nested logit (states = nests, lam = nu_s/nu_g):   Y_t = rw_t * N_t^(1/lam)  telescopes the same way with
   F(E)[i] = sum_m Pn0[i,m] * ( sum_s W0[i,(m,s)] E[(m,s)]^beta )^lam,    E_t = cp_t * (F(E_{t+1}) / q)^(1/lam),   q = F(E_2).
Shooting unknowns a = log E_199, c = log q / lam.  Residuals   r1 = a + c - log cp_199 - log F(e^a)/lam,   r2 = c - log F(E_2)/lam.
The tangent of the backward sweep is  d log E_t = beta * Mt_t d log E_{t+1} - dc  with Mt_t the NEXT-period joint choice probabilities implied by (mu0, E_{t+1}) -> analytic Jacobian."""
import os
import numpy as np
from scipy.optimize import newton_krylov
BETA = 0.99; RJ1 = 1150; TIME = 200; SN, KN = 50, 23

class LogitAgg:
    """aggregator of the logit economy with mobility matrix mu"""
    lam = 1.0
    def __init__(self, mu): self.mu = mu
    def logF(self, E): return np.log(self.mu @ E**BETA)
    def joint(self, E):
        W = self.mu*(E**BETA)[None, :]; return W/W.sum(axis=1, keepdims=True)

class NestedAgg:
    """aggregator of the nested-logit economy with joint mobility matrix mu (nests = destination states, within-nest = destination sectors)"""
    def __init__(self, mu, lam):
        self.lam = lam; Pn = mu.reshape(RJ1, SN, KN).sum(axis=2); self.Pn = Pn
        with np.errstate(divide='ignore', invalid='ignore'): W = mu/np.repeat(Pn, KN, axis=1)
        W[~np.isfinite(W)] = 0.0; self.W = W
    def _C(self, E): return (self.W*(E**BETA)[None, :]).reshape(RJ1, SN, KN).sum(axis=2)
    def logF(self, E): return np.log((self.Pn*self._C(E)**self.lam).sum(axis=1))
    def joint(self, E):
        M = self.W*(E**BETA)[None, :]; C = M.reshape(RJ1, SN, KN).sum(axis=2); num = self.Pn*C**self.lam; pi = num/num.sum(axis=1, keepdims=True)
        with np.errstate(divide='ignore', invalid='ignore'): om = M/np.repeat(C, KN, axis=1)
        om[~np.isfinite(om)] = 0.0; return np.repeat(pi, KN, axis=1)*om

def _backward(agg, cp, a, c):
    """E (1150, TIME), python columns: E[:,198] = E[:,199] = exp(a); E[:,t] = cp[:,t] * exp(log F(E[:,t+1])/lam - c) for t = 197..1;  E[:,0] = 1"""
    E = np.ones((RJ1, TIME)); u = np.exp(a); E[:, TIME-2] = u; E[:, TIME-1] = u; il = 1.0/agg.lam
    for t in range(TIME-3, 0, -1): E[:, t] = cp[:, t]*np.exp(il*agg.logF(E[:, t+1]) - c)
    return E

def _resid(agg, cp, v):
    a, c = v[:RJ1], v[RJ1:]; E = _backward(agg, cp, a, c); il = 1.0/agg.lam
    r1 = a + c - np.log(cp[:, TIME-2]) - il*agg.logF(np.exp(a)); r2 = c - il*agg.logF(E[:, 1])
    return np.concatenate([r1, r2]), E

def baseline_value_exact(agg, rw, Y_init=None, f_tol=1e-13, log=None):
    """Globally convergent (Newton-Krylov) shooting solve; use once, then BaselineValue.  rw: (1150, TIME) = rwage^(1/nu_s), column 0 = 1."""
    cp = np.cumprod(rw, axis=1)
    if Y_init is None: Y_init = np.ones((RJ1, TIME))
    E0 = np.cumprod(Y_init[:, 1:TIME-1], axis=1); E0 = np.concatenate([np.ones((RJ1, 1)), E0, E0[:, -1:]], axis=1)
    v0 = np.concatenate([np.log(E0[:, TIME-2]), (1.0/agg.lam)*agg.logF(E0[:, 1])])
    v = newton_krylov(lambda v_: _resid(agg, cp, v_)[0], v0, f_tol=f_tol, method='lgmres', rdiff=1e-7, verbose=bool(log))
    r, E = _resid(agg, cp, v); Y = np.ones((RJ1, TIME)); Y[:, 1] = E[:, 1]; Y[:, 2:TIME-1] = E[:, 2:TIME-1]/E[:, 1:TIME-2]
    return Y, float(np.abs(r).max()), v

class BaselineValue:
    """Exact baseline value path for given real wages with a persistent inverse Jacobian of the shooting system (analytic tangent; chord iteration; rebuilt only when the chord rate degrades)."""
    def __init__(self, agg, log=None):
        self.agg, self.log = agg, log; self.v = None; self.Jinv = None; self.builds = 0
    def _jacobian(self, cp, v, E):
        agg = self.agg; a = v[:RJ1]; I = np.eye(RJ1); Z = np.zeros((RJ1, RJ1)); lam = agg.lam
        K = np.concatenate([Z, I], axis=1)                                         # d log E_198 / d(c, a) = [0, I]
        for t in range(TIME-3, 0, -1):                                              # t = 197 .. 1
            K = BETA*(agg.joint(E[:, t+1]) @ K); K[:, :RJ1] -= I
        M1 = agg.joint(E[:, 1]); Ma = agg.joint(np.exp(a))
        Jm = np.zeros((2*RJ1, 2*RJ1))                                               # unknown order (a, c)
        Jm[:RJ1, :RJ1] = I - BETA*Ma; Jm[:RJ1, RJ1:] = I
        Jm[RJ1:, :RJ1] = -BETA*(M1 @ K[:, RJ1:]); Jm[RJ1:, RJ1:] = I - BETA*(M1 @ K[:, :RJ1])
        return Jm
    def _build(self, cp, v, E): self.Jinv = np.linalg.inv(self._jacobian(cp, v, E)); self.builds += 1
    def _chord(self, cp, v, tol, max_it, max_builds=6):
        r, E = _resid(self.agg, cp, v); res = float(np.abs(r).max()); hist = [res]; fresh = False; builds = 0
        for it in range(max_it):
            if res < tol: break
            if self.Jinv is None: self._build(cp, v, E); fresh = True; builds += 1
            dv = -self.Jinv @ r; mx = np.abs(dv).max()
            if mx > 0.5: dv *= 0.5/mx
            ok = False
            for ls in range(6):                                                    # backtracking on the max-norm of the residual
                vn = v + dv*0.5**ls; rn, En = _resid(self.agg, cp, vn); resn = float(np.abs(rn).max())
                if np.isfinite(resn) and resn < res: ok = True; break
            if not ok:
                if res < max(tol, 1e-10): break                                       # at the noise floor
                if fresh or builds >= max_builds: raise RuntimeError(f'baseline value shooting failed (res {res:.2e})')
                self._build(cp, v, E); fresh = True; builds += 1; continue
            step = vn - v; dr = rn - r; Jd = self.Jinv @ dr; den = step @ Jd                 # Broyden update of the inverse Jacobian (cheap; replaces most rebuilds)
            if abs(den) > 1e-14: self.Jinv += np.outer(step - Jd, step @ self.Jinv)/den
            v, r, E, res = vn, rn, En, resn; hist.append(res); fresh = False
            if self.log and os.environ.get('CDP_DEBUG'): self.log(f'        shooting it {it}: res {res:.2e} (step factor {0.5**ls:g}, builds {builds})')
        else:
            if res >= max(tol, 1e-10): raise RuntimeError(f'baseline value shooting did not converge (res {res:.2e})')
        return v, E, res, hist
    def solve(self, rw, Y_init=None, tol=1e-13, max_it=60):
        cp = np.cumprod(rw, axis=1)
        if self.v is None:                                                         # first call: Newton from Y_init (analytic Jacobian), Newton-Krylov shooting as a fallback
            if Y_init is None: Y_init = np.ones((RJ1, TIME))
            E0 = np.cumprod(Y_init[:, 1:TIME-1], axis=1); E0 = np.concatenate([np.ones((RJ1, 1)), E0, E0[:, -1:]], axis=1)
            v0 = np.concatenate([np.log(E0[:, TIME-2]), (1.0/self.agg.lam)*self.agg.logF(E0[:, 1])])
            try: v, E, res, hist = self._chord(cp, v0, tol, 40)
            except RuntimeError:
                if self.log: self.log('      baseline value path: Newton from the starting path failed; using Newton-Krylov shooting')
                self.Jinv = None; Y, res, v = baseline_value_exact(self.agg, rw, Y_init=Y_init, f_tol=tol); v, E, res, hist = self._chord(cp, v, tol, max_it)
        else: v, E, res, hist = self._chord(cp, self.v.copy(), tol, max_it)
        self.v = v; self.hist = hist
        Y = np.ones((RJ1, TIME)); Y[:, 1] = E[:, 1]; Y[:, 2:TIME-1] = E[:, 2:TIME-1]/E[:, 1:TIME-2]
        return Y, res
