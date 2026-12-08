"""General-equilibrium fixed points with (i) the value path solved EXACTLY for given real wages and (ii) tight temporary equilibria (tight.py),
closed by a Jacobian-free Newton-Krylov iteration on the path of US real wages.  Logit (CDP) and nested logit (states = nests, lam = nu_s/nu_g).

Unknown  x = log(real-wage change), shape (J=22, R=50, 198) for periods t = 2..199;   F(x) = log G(x) - x,
G:  x -> rw = exp(x/nu_s) -> exact value path -> employment path -> temporary equilibria -> real wages.
Baseline (Step 3):   value path by shooting on (E_199, q) (exactbase.py);   employment path from the mu recursion.
Counterfactual:      value path by a backward sweep with the baseline mobility matrices (MuPath, check-pointed);  employment from the forward pass."""
import sys, os, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scipy.optimize import newton_krylov
import tvcf as T, tight as TG, exactbase as EB
from cdp import baseline_const as bc
J, R, N, TIME, BETA, RJ1 = T.J, T.R, T.N, T.TIME, T.BETA, T.RJ1

class LogitModel:
    lam = 1.0; name = 'logit'
    def agg(self, mu): return EB.LogitAgg(mu)
    def next_mu(self, mu, Ycol):
        num = mu*(Ycol**BETA)[None, :]; return num/num.sum(axis=1, keepdims=True)
    def ldyn(self, Y, mu0, L0): return bc.ldyn_and_den(Y, mu0, L0)[0]
    def series(self, S, Yb, r): return T.BaselineSeries(S, Yb, r['pi_baseline'], r['wages0'], r['Ljn_hat0'])
    def forward(self, V, bs, L0, nu, extras=False):
        Ld, _, ex = T.forward_pass(V, bs, L0, extras=extras); return Ld, ex

class NestedModel:
    name = 'nested'
    def __init__(self, lam):
        import nested as NS, tvnested as TN; self.lam, self.NS, self.TN = lam, NS, TN
    def agg(self, mu): return EB.NestedAgg(mu, self.lam)
    def next_mu(self, mu, Ycol): return self.NS.step(mu, Ycol**BETA, self.lam, self.TN.Sn, self.TN.Kn)[0]
    def ldyn(self, Y, mu0, L0): return self.TN.ldyn_and_den_nested(Y, mu0, L0, self.lam)[0]
    def series(self, S, Yb, r): return self.TN.BaselineSeriesN(S, Yb, r['pi_baseline'], r['wages0'], r['Ljn_hat0'], self.lam)
    def forward(self, V, bs, L0, nu, extras=False):
        Ld, _, ex = self.TN.forward_pass_nested(V, bs, L0, self.lam, nu, rw=None, extras=extras); return Ld, (ex or {})

class MuPath:
    """Baseline mobility matrices mu^b_t (python k = 0..198) with a backward iterator that regenerates them from check-points (no 2.1 GB array)."""
    def __init__(self, bs, model, seg=25):
        self.bs, self.model, self.seg = bs, model, seg; self.Y = bs.Yb; self.ck = {}; mu = bs.mu_adj[:, :, 27]; self.ck[27] = mu.copy()
        for k in range(28, TIME-1):
            mu = model.next_mu(mu, self.Y[:, k-28+1])
            if (k-27) % seg == 0 and k < TIME-2: self.ck[k] = mu.copy()
        self.last = mu
    def iter_backward(self):
        starts = sorted(self.ck); bounds = starts + [TIME-2]; yield TIME-2, self.last
        for a, b in reversed(list(zip(bounds[:-1], bounds[1:]))):
            mu = self.ck[a]; seg = []
            for k in range(a+1, b+1):
                mu = self.model.next_mu(mu, self.Y[:, k-28+1]); seg.append(mu)
            for k in range(b-1 if b == TIME-2 else b, a, -1): yield k, seg[k-a-1]
        for k in range(27, 0, -1): yield k, self.bs.mu_adj[:, :, k]

def value_path_cf(mp, rw, term_tol=1e-15, term_max=20000):
    """Exact counterfactual value path for given real wages: E_t = cp_t * F^b_t(E_{t+1})^(1/lam)  (lam = 1: cp_t * mu^b_t E_{t+1}^beta), E_1 = 1, E_200 = E_199, V_2 = E_2, V_t = E_t/E_{t-1}."""
    model = mp.model; il = 1.0/model.lam; cp = np.cumprod(rw, axis=1); E = np.ones((RJ1, TIME)); it = mp.iter_backward(); k, M = next(it); agg = model.agg(M); e = np.ones(RJ1)
    for _ in range(term_max):
        en = cp[:, k]*np.exp(il*agg.logF(e))
        if np.abs(en - e).max() < term_tol: e = en; break
        e = en
    E[:, k] = e; E[:, k+1] = e
    for k, M in it:
        if k < 1: break
        E[:, k] = cp[:, k]*np.exp(il*model.agg(M).logF(E[:, k+1]))
    V = np.ones((RJ1, TIME)); V[:, 1] = E[:, 1]; V[:, 2:TIME-1] = E[:, 2:TIME-1]/E[:, 1:TIME-2]; V[:, TIME-1] = 1.0
    return V

def rw_vec(x, nu):
    ra = np.ones((J+1, R, TIME)); ra[1:, :, 1:TIME-1] = np.exp(x/nu).reshape(J, R, TIME-2, order='C'); return ra.reshape(RJ1, TIME, order='F')

class _GE:
    def solve(self, x0, f_tol=1e-9, rdiff=1e-4, maxiter=60, log=print, ckpt=None):
        """Newton-Krylov (LGMRES).  ckpt: path of an .npz that receives the current iterate after every Newton step (for restarts)."""
        self.nev = 0; self.hist = []; t0 = time.time()
        def F(x):
            g = self.G(x); self.nev += 1; r = g - x; m = float(np.abs(r).max()); self.hist.append(m)
            if log: log(f'    [{self.name}] eval {self.nev}: max|F| = {m:.3e}  ({time.time()-t0:.0f}s)')
            return r
        def cb(x, f):
            if ckpt: np.savez(ckpt, x=x, Y=getattr(self, 'Y', np.zeros(1)), max_residual=float(np.abs(f).max()))
        return newton_krylov(F, x0, method='lgmres', f_tol=f_tol, rdiff=rdiff, maxiter=maxiter, verbose=False, inner_maxiter=60, callback=cb)

class GEBaseline(_GE):
    name = 'baseline'
    def __init__(self, S3, nu, model=None, tol_w=1e-12, log=print):
        self.S3, self.nu, self.tol_w, self.log = S3, nu, tol_w, log; self.model = model or LogitModel(); self.st = TG.EqState(); self.Y = None
        self.bv = EB.BaselineValue(self.model.agg(S3['mu0']), log=None)
    def _chain(self, Y):
        Lt = self.model.ldyn(Y, self.S3['mu0'], self.S3['L0'])[1:J+1]
        def fn(t):
            Lh = np.ones((J, N)); Lh[:, :R] = Lt[:, :, t+1]/Lt[:, :, t]; return Lh
        return TG.chain_base(self.S3, fn, self.st, tol=self.tol_w)
    def evaluate(self, x):
        rw = rw_vec(x, self.nu); self.Y, self.shoot_res = self.bv.solve(rw, Y_init=self.Y, tol=1e-12); return self._chain(self.Y)
    def G(self, x):
        r = self.evaluate(x); self.last = r; return np.log(r['realwages'][:, :R, 1:TIME-1]).ravel()
    def x_from_Y(self, Y): return np.log(self._chain(Y)['realwages'][:, :R, 1:TIME-1]).ravel()
    def solve_from(self, Y0, f_tol=1e-9, x0=None, **kw):
        self.Y = Y0.copy(); x0 = self.x_from_Y(Y0) if x0 is None else x0; x = self.solve(x0, f_tol=f_tol, log=self.log, **kw)
        r = self.evaluate(x); res = float(np.abs(np.log(r['realwages'][:, :R, 1:TIME-1]).ravel() - x).max()); return x, r, res

class GECounterfactual(_GE):
    name = 'counterfactual'
    def __init__(self, S, bs, nu, model=None, tol_w=1e-12, log=print):
        self.S, self.bs, self.nu, self.tol_w, self.log = S, bs, nu, tol_w, log; self.model = model or LogitModel(); self.st = TG.EqState(); self.mp = MuPath(bs, self.model); self.L0 = S['L0_initial']
    def evaluate(self, x, extras=False):
        rw = rw_vec(x, self.nu); V = value_path_cf(self.mp, rw); Ld, ex = self.model.forward(V, self.bs, self.L0, self.nu, extras)
        realw, its = TG.chain_cf(Ld, self.S, self.bs, self.st, tol=self.tol_w)
        return dict(V=V, Ldyn=Ld, realwages=realw, its=its, rw=rw, **ex)
    def G(self, x): return np.log(self.evaluate(x)['realwages'][:, :R, 1:TIME-1]).ravel()
    def solve_from(self, realw0, f_tol=1e-9, **kw):
        x0 = np.log(realw0[:, :R, 1:TIME-1]).ravel(); x = self.solve(x0, f_tol=f_tol, log=self.log, **kw)
        r = self.evaluate(x, extras=True); res = float(np.abs(np.log(r['realwages'][:, :R, 1:TIME-1]).ravel() - x).max()); return x, r, res
