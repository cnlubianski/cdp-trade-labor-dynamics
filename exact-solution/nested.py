"""Nested-logit mobility (destination states are the nests) in CDP's dynamic hat algebra.
   nu_s = dispersion of the sector shock within a destination state, nu_g = nu_s / lam = dispersion of the state-level shock; 0 < lam <= 1 (lam = 1: CDP's logit).
   Labour-market index i = k + K*m (K = 23 markets per state, state m = 0..S-1), exactly the authors' ordering.

   P_t(m|i) ~ P_{t-1}(m|i) R^n_t(m|i) C_{im,t}^lam          nest shares        (R^n: baseline nest-share ratio, 1 in the baseline economy itself)
   P_t(s|m,i) = P_{t-1}(s|m,i) R^w_t(s|m,i) V_{t+1}[ms]^beta / C_{im,t},  C_{im,t} = sum_s P_{t-1}(s|m,i) R^w_t V_{t+1}^beta   within-nest shares
   V_t[i] = rw_t[i]^(1/nu_s) * N_t[i]^(1/lam),  N_t[i] = sum_m P_{t-1}(m|i) R^n_t(m|i) C_{im,t}^lam   (the normaliser of the nest shares)
   Welfare (eq. 28) uses  nu_g log(P^n_ii) + nu_s log(P^w_ii)  where CDP use  nu log(mu_ii).
"""
import numpy as np

def block_sum(M, S, K): return M.reshape(M.shape[0], S, K).sum(axis=2)
def expand(P, K): return np.repeat(P, K, axis=1)

def _safe(a, b):
    with np.errstate(divide='ignore', invalid='ignore'): r = a/b
    r[~np.isfinite(r)] = 0.0; return r

def nest_shares(mu, S, K):
    Pn = block_sum(mu, S, K); return Pn, _safe(mu, expand(Pn, K))

def step(mu_prev, Vbeta, lam, S, K, Rn=None, Rw=None):
    """One period of the nested recursion.  mu_prev: joint (n,n) shares of the economy being solved at t-1; Vbeta = V_{t+1}^beta (n,);
    Rn (n,S), Rw (n,n): baseline ratios P^b_t/P^b_{t-1} (nest) and W^b_t/W^b_{t-1} (within); None = 1 (the baseline economy itself).  Returns (mu_t, N_t)."""
    Pn, W = nest_shares(mu_prev, S, K)
    numW = W*Vbeta[None, :] if Rw is None else W*Rw*Vbeta[None, :]
    C = block_sum(numW, S, K); Wn = _safe(numW, expand(C, K))
    numN = Pn*C**lam if Rn is None else Pn*Rn*C**lam
    N = numN.sum(axis=1); Pnew = _safe(numN, N[:, None])
    return expand(Pnew, K)*Wn, N

def baseline_ratios(mub_t, mub_tm1, S, K):
    Pt, Wt = nest_shares(mub_t, S, K); Pm, Wm = nest_shares(mub_tm1, S, K)
    return _safe(Pt, Pm), _safe(Wt, Wm)

def own_diag(mu, S, K):
    """(nest-level stay probability, within-nest stay probability, joint) for every labour market i = (state m(i), sector k(i))"""
    n = mu.shape[0]; idx = np.arange(n); m = idx//K
    Pn, W = nest_shares(mu, S, K)
    return Pn[idx, m], W[idx, idx], mu[idx, idx]
