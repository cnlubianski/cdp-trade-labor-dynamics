"""Time-varying-fundamentals baseline + China-shock counterfactual of Caliendo, Dvorkin and Parro (2019), NumPy port.
Reuses the temporary-equilibrium pieces already validated in cdp_replication/src/cdp/base_year.py and baseline_const.py.
Authors' MATLAB: Baseline_economy/Step_3_Baseline_2007_forward.m, Step_4_Baseline.m, Counterfactual_economy/Counterfactual_economy.m (+ *_tvf.m helpers).
Index convention: python t = MATLAB t - 1."""
import sys, os, time, numpy as np, scipy.io as sio
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cdp import base_year as by

_d = os.environ.get('CDP_TVF_DIR')
if not _d or not os.path.isdir(_d): raise SystemExit('Set the environment variable CDP_TVF_DIR to the authors\' "time_varying_fundamentals" folder (it contains Baseline_economy/ and Counterfactual_economy/).' + (f'\nNot a folder: {_d}' if _d else ''))
ROOT = _d.rstrip('/\\') + '/'
L0_CSV = os.environ.get('CDP_L0_CSV') or next((p for p in (ROOT + 'Baseline_economy/L0_zero_nonem.csv', ROOT + 'L0_zero_nonem.csv') if os.path.exists(p)), ROOT + 'Baseline_economy/L0_zero_nonem.csv')
REQUIRED = ['Baseline_economy/mu.mat', 'Baseline_economy/Baseline_2000_2007_economy_actual.mat', 'Baseline_economy/Baseline_2007.mat',
            'Counterfactual_economy/Base_year.mat', 'Counterfactual_economy/Counterfactual_economy.mat']
def check_inputs():
    """Stop at once (not an hour into a run) if an input file is missing, and say which one."""
    missing = [ROOT + f for f in REQUIRED if not os.path.exists(ROOT + f)] + ([L0_CSV] if not os.path.exists(L0_CSV) else [])
    if missing: raise SystemExit('Missing input file(s):\n  ' + '\n  '.join(missing) + '\nThey belong to the authors\' replication package (time_varying_fundamentals). Set CDP_TVF_DIR to that folder; set CDP_L0_CSV if L0_zero_nonem.csv lives elsewhere.')
J, R, C, N, TIME, BETA = 22, 50, 37, 87, 200, 0.99
RJ1 = R*(J+1)
CHINA = np.array([25.6097, 7.6093, 5.2773, 9.2464, 7.6897, 45.7781, 5.9298, 5.6533, 64.5661, 38.9064, 196.6509, 3.5324])**(1/28)

def lm(f, names): return sio.loadmat(ROOT + f, variable_names=names)

def load_static():
    b = lm('Counterfactual_economy/Base_year.mat', ['VARjn00','VALjn00','Din00','xbilat00','Sn00','alphas','io','T','B','G','gamma'])
    b = {k: v for k, v in b.items() if not k.startswith('__')}
    b['T'] = np.asarray(b['T'], float).ravel()
    a = lm('Baseline_economy/Baseline_2000_2007_economy_actual.mat', ['New_Din_baseline','New_series_wageshat','series_Ljn0hat','L0_initial',
                                                                         'VARjn00','VALjn00','Din00','xbilat00','Sn00'])
    m = lm('Baseline_economy/mu.mat', ['series_mu_adj','L0_initial'])
    return dict(base_year=b, actual=a, mu_adj=m['series_mu_adj'], L0_initial=m['L0_initial'].ravel().astype(float))

# ---------------------------------------------------------------- temporary equilibrium with baseline-relative shares (solve_tvf.m)
def solve_tvf(om0, Ljn_hat, VARjn0, VALjn0, pi, Snp, A_hat, b, pi1, pi0, tol=1e-7, vfactor=-0.05, x0=None, max_it=10**9, om_start=None):
    T, B, G, gamma, alphas, io = b['T'], b['B'], b['G'], b['gamma'], b['alphas'], b['io']
    with np.errstate(divide='ignore', invalid='ignore'):
        piK = (pi1/pi0)*pi
    piK[np.isnan(piK)] = 0.0
    ones_k = np.ones((J*N, N)); om = om0.copy() if om_start is None else om_start.copy(); ommax, it, Xprev = 1.0, 1, x0
    while it <= max_it and ommax > tol:
        phat, c = by.P_h_om(om/om0, ones_k, A_hat, T, G, gamma, piK, tol)
        Dinp = by.Dinprime(piK, ones_k, A_hat, c, phat, T, gamma)
        Xp = by.expenditure_fast(alphas, B, G, Dinp, om, Ljn_hat, Snp, VARjn0, VALjn0, io, x0=Xprev); Xprev = Xp
        omef0 = by.GMCnew(Xp, Dinp, B, gamma, Ljn_hat, VARjn0, VALjn0)
        om1 = om*(1 + vfactor*(om - omef0)/om)
        d = np.concatenate([(om1.reshape(J*N, order='F') - om.reshape(J*N, order='F'))[:J*R], om1[0, R:N] - om[0, R:N]])
        ommax = np.sum(np.abs(d)**2); om = om1; it += 1
    wf0 = np.zeros((J, N)); wf0[:, :R] = om[:, :R]*Ljn_hat[:, :R]**(-B[:, :R]); wf0[:, R:] = om[:, R:]
    VARjnp = VARjn0*om*Ljn_hat**(1-B); VALjnp = wf0*Ljn_hat*VALjn0
    Phat = np.prod(phat**alphas, axis=0)[None, :]
    return dict(wf0=wf0, VARjnp=VARjnp, VALjnp=VALjnp, Phat=Phat, Dinp=Dinp, Xp=Xp, iters=it-1, om=om)

# ---------------------------------------------------------------- baseline series (Step 4)
def mu_forward(Y, mu0, nu_unused=None):
    """Generator of the 2007-forward baseline mobility matrices, Step 3 recursion: mu_fwd[0] = rownorm(mu0 * Y[:,1]^beta); mu_fwd[t] = rownorm(mu_fwd[t-1]*Y[:,t+1]^beta)."""
    mu = mu0
    for t in range(0, TIME-1):
        num = mu*(Y[:, t+1]**BETA)[None, :]; mu = num/num.sum(axis=1, keepdims=True); yield mu

class BaselineSeries:
    """series_mu (t=1..28 data, t>=29 forward model), series_pi / wages / Ljnhat assembled as in Step_4_Baseline.m"""
    def __init__(self, S, Yb, pi_b2007, wages2007, Lhat2007):
        a = S['actual']
        self.pi = np.concatenate([a['New_Din_baseline'], pi_b2007[:, :, 1:172]], axis=2)                         # 1914,87,200
        self.wages = np.concatenate([a['New_series_wageshat'], wages2007[:, :, 1:172]], axis=2)                   # 22,87,200
        self.Lhat = np.concatenate([a['series_Ljn0hat'][1:, :, :], Lhat2007[:, :R, 1:172]], axis=2)                 # 22,50,200
        assert self.pi.shape[2] == TIME and self.wages.shape[2] == TIME and self.Lhat.shape[2] == TIME
        self.mu_adj, self.Yb = S['mu_adj'], Yb
    def mu_iter(self, t_max=TIME):
        """yields series_mu(:,:,t) for t = 1..t_max (python index 0..t_max-1); needs fwd slices up to t_max-28"""
        for t in range(min(28, t_max)): yield self.mu_adj[:, :, t]
        if t_max > 28:
            for k, m in enumerate(mu_forward(self.Yb, self.mu_adj[:, :, 27])):
                if 28 + k >= t_max: break
                yield m

# ---------------------------------------------------------------- counterfactual
def china_As(t):
    A = np.ones((J, N))
    if t < 28: A[:12, 56] = CHINA
    return A

def rownorm(num):
    num = num.copy(); num[np.isnan(num)] = 0
    return num/num.sum(axis=1, keepdims=True)

def forward_pass(V, bs, L0, rw=None, extras=False):
    """One streamed forward pass of Counterfactual_economy.m steps 2-3.  The row sums rs_t[i] = sum_j (mub_t/mub_{t-1}) mu_{t-1} V_{t+1}^beta that normalise the
    mobility matrices are exactly what the value update needs:  Y_t = rw_t * rs_t.   Returns Ldyn (23,50,TIME), Y (if rw is given, else None), extras (dict incl. rs).
    MATLAB t = python t+1."""
    it = bs.mu_iter(); mub1, mub2 = next(it), next(it)
    mu1 = mub2*(V[:, 1]**BETA)[None, :]                                          # mu(:,:,1) = mu1_tilde (not row-normalised)
    Ldyn = np.zeros((J+1, R, TIME)); Ldyn[:, :, 0] = L0.reshape(J+1, R, order='F')
    L = mub1.T @ L0; Ldyn[:, :, 1] = L.reshape(J+1, R, order='F')
    rs = np.zeros((TIME, RJ1)); num = mu1*(V[:, 2]**BETA)[None, :]; num[np.isnan(num)] = 0
    rs[1] = num.sum(axis=1); mu = num/rs[1][:, None]                             # mu(:,:,2);  rs[1] = sum_j mu1_tilde V3^beta  (special t=2 step)
    if extras:
        dcf = np.zeros((RJ1, TIME-1)); db = np.zeros((RJ1, TIME-1)); Lb = np.zeros((J+1, R, TIME))
        Lb[:, :, 0] = Ldyn[:, :, 0]; lb = mub1.T @ L0; Lb[:, :, 1] = lb.reshape(J+1, R, order='F')
        lb = mub2.T @ lb; Lb[:, :, 2] = lb.reshape(J+1, R, order='F')
        db[:, 0] = np.diag(mub1); db[:, 1] = np.diag(mub2); dcf[:, 0] = np.diag(mu1); dcf[:, 1] = np.diag(mu)
    mub_prev = mub2; L = mu.T @ L; Ldyn[:, :, 2] = L.reshape(J+1, R, order='F')
    buf = np.empty_like(mu)
    for t in range(2, TIME-1):                                                   # MATLAB t = 2..198; at entry 'mu' = mu(:,:,t)
        mub_t1 = next(it)                                                        # series_mu(:,:,t+1)
        with np.errstate(divide='ignore', invalid='ignore'):
            np.divide(mub_t1, mub_prev, out=buf); buf *= mu; buf *= (V[:, t+1]**BETA)[None, :]
        buf[np.isnan(buf)] = 0.0
        rs[t] = buf.sum(axis=1); mu = buf/rs[t][:, None]                         # mu(:,:,t+1);  rs[t] belongs to Y(MATLAB t+1)
        mub_prev = mub_t1
        if extras:
            dcf[:, t] = np.diag(mu); db[:, t] = np.diag(mub_t1)
            if t+1 < TIME-1: lb = mub_t1.T @ lb; Lb[:, :, t+1] = lb.reshape(J+1, R, order='F')
        if t+1 < TIME-1:
            L = mu.T @ L; Ldyn[:, :, t+1] = L.reshape(J+1, R, order='F')
    Ldyn[:, :, TIME-1] = 0
    Y = None
    if rw is not None:
        Y = (rs.T*rw); Y[:, TIME-1] = 1.0; Y[:, 0] = 1.0
    ex = dict(diag_cf=dcf, diag_b=db, Lbase=Lb) if extras else {}
    ex['rs'] = rs
    return Ldyn, Y, ex

def rwage_array(realw):
    """rwage (50,23,TIME): changes in real wages by (state, labour market), non-employment = 1"""
    ra = np.ones((J+1, R, TIME)); ra[1:, :, :] = realw[:, :R, :]
    return ra.transpose(1, 0, 2)

def rw_from_realw(realw, nu):
    """rwage(50,23,t)^(1/nu) flattened in labour-market order (sector fast): (1150, TIME)"""
    ra = np.ones((J+1, R, TIME)); ra[1:, :, :] = realw[:, :R, :]
    return (ra**(1.0/nu)).reshape(RJ1, TIME, order='F')

def temp_eq_cf(Ldyn, S, bs, log=None, t_max=None, om_init=None, tol=1e-7):
    b = S['base_year']; VAL0, VAR0, pi = b['VALjn00'].copy(), b['VARjn00'].copy(), b['Din00'].copy()
    Ltemp = Ldyn[1:J+1, :, :]; B = b['B']; Snp = np.zeros((N, 1)); realw = np.ones((J, N, TIME)); Xp_prev = None; its = []
    oms = {}; t0 = time.perf_counter()
    for t in range(0, (TIME-2) if t_max is None else t_max):
        Lh = np.ones((J, N)); Lh[:, :R] = Ltemp[:, :, t+1]/Ltemp[:, :, t]
        w0 = bs.wages[:, :, t+1]; Lh00 = np.ones((J, N)); Lh00[:, :R] = bs.Lhat[:, :, t+1]
        om0 = w0*(Lh00**B)
        s = solve_tvf(om0, Lh, VAR0, VAL0, pi, Snp, 1.0/china_As(t), b, bs.pi[:, :, t+1], bs.pi[:, :, t], tol=tol, om_start=None if om_init is None else om_init[t]); oms[t] = s['om']
        VAL0, VAR0, pi = s['VALjnp'], s['VARjnp'], s['Dinp']
        realw[:, :, t+1] = (s['wf0']/w0)/s['Phat']; its.append(s['iters'])
        if log and (t+1) % 25 == 0: log(f'    t={t+1}/{TIME-2} ({time.perf_counter()-t0:.0f}s, {np.mean(its):.0f} wage iters/t)')
    return realw, its, oms



# ====================================================================== fixed-point driver (authors' damped iteration, optionally Anderson-accelerated)
class Anderson:
    """Anderson acceleration (type II, depth m, mixing 'damping') for V = G(V).  damping=0.5, m=0 is exactly the authors' V <- 0.5 (G(V) + V)."""
    def __init__(self, m=0, damping=0.5): self.m, self.d, self.X, self.F = m, damping, [], []
    def step(self, V, GV):
        f = (GV - V).ravel(); self.X.append(V.ravel().copy()); self.F.append(f.copy())
        if len(self.X) > self.m + 1: self.X.pop(0); self.F.pop(0)
        if self.m == 0 or len(self.X) == 1: return V + self.d*(GV - V)
        dF = np.stack([self.F[i+1] - self.F[i] for i in range(len(self.F)-1)], axis=1)
        dX = np.stack([self.X[i+1] - self.X[i] for i in range(len(self.X)-1)], axis=1)
        gam, *_ = np.linalg.lstsq(dF, f, rcond=1e-10)
        Vn = (V.ravel() + self.d*f) - (dX + self.d*dF) @ gam
        return Vn.reshape(V.shape)

# ====================================================================== Step 3: 2007-forward baseline for arbitrary nu
from cdp import baseline_const as bc

def load_step3():
    names = ['VARjn00','VALjn00','Din00','xbilat00','Sn00','alphas','io','T','B','G','gamma']
    a = lm('Baseline_economy/Baseline_2000_2007_economy_actual.mat', names + ['L0_initial'])
    byd = {k: a[k] for k in names}; byd['T'] = np.asarray(byd['T'], float).ravel()
    m = lm('Baseline_economy/mu.mat', ['series_mu_adj'])['series_mu_adj']
    L = a['L0_initial'].ravel().astype(float)
    for t in range(28): L = m[:, :, t].T @ L                                   # bigL(:,29)
    return dict(by=byd, mu0=m[:, :, 27].copy(), L0=L, mu_adj=m)

def temp_eq_base(S3, Ltemp_fn, om_init=None, log=None, t_max=None):
    """Step 3 temporary equilibria (solve_cf: same equations as solvewnew with A_hat = 1).  Ltemp_fn(t) -> (J,N) Ljn_hat for MATLAB t+1."""
    b = S3['by']; VAL0, VAR0, pi = b['VALjn00'].copy(), b['VARjn00'].copy(), b['Din00'].copy()
    pi_b = np.zeros((J*N, N, TIME)); w0 = np.zeros((J, N, TIME)); Lh0 = np.zeros((J, N, TIME)); rwages = np.ones((J, N, TIME))
    pi_b[:, :, 0] = pi; kappa = np.ones((J*N, N)); lam = np.ones((J, N)); Snp = np.zeros((N, 1)); its = []; oms = {}
    t0 = time.perf_counter()
    for t in range(0, (TIME-2) if t_max is None else t_max):
        Lh = Ltemp_fn(t); Lh0[:, :, t+1] = Lh
        om0 = np.ones((J, N)) if om_init is None else om_init[t]
        s = by.solvewnew(om0, Lh, VAR0, VAL0, pi, Snp, kappa, lam, b['alphas'], b['io'], b['T'], b['B'], b['G'], b['gamma'], expenditure='fast')
        VAL0, VAR0, pi = s['VALjnp'], s['VARjnp'], s['Dinp']
        pi_b[:, :, t+1] = pi; w0[:, :, t+1] = s['wf0']; rwages[:, :, t+1] = s['wf0']/s['Phat']; oms[t] = s['om']; its.append(s['wage_iterations'])
        if log and (t+1) % 50 == 0: log(f'    t={t+1}/{TIME-2} ({time.perf_counter()-t0:.0f}s, {np.mean(its):.1f} wage iters/t)')
    return dict(pi_baseline=pi_b, wages0=w0, Ljn_hat0=Lh0, realwages=rwages, om=oms, its=its)

def step3_update(realw, den, Y, nu):
    """Ynew(:,t) = rw_t^(1/nu) * sum_j mu_{t-1}[i,j] Y_{t+1}[j]^beta for t = 2..199 (MATLAB), Ynew(:,200)=1.  Returns Ynew and max|Ynew-Y| over MATLAB t = 2..200."""
    ra = np.ones((J+1, N, TIME)); ra[1:, :, :] = realw
    rw = (ra[:, :R, :]**(1.0/nu)).reshape(RJ1, TIME, order='F')
    Yn = np.zeros((RJ1, TIME)); Yn[:, 1:TIME-1] = (den*rw.T)[1:TIME-1].T; Yn[:, TIME-1] = 1.0
    Yc = Y.copy(); Yc[:, TIME-1] = 1.0
    return Yn, float(np.abs(Yn[:, 1:] - Yc[:, 1:]).max())

def solve_step3(S3, nu, Y0=None, tol=1e-3, max_iter=400, warm=True, log=print, damping=0.5, anderson=0):
    """Authors' fixed-point iteration for the 2007-forward baseline at taste-dispersion nu.  Convergence is monitored for MATLAB t >= 2 (column 1 of Y is never used).
    Returns converged dict: Y (value path after the last averaging), Y_used (the path from which the returned mu / pi / wages were computed), series for Step 4."""
    Y = np.ones((RJ1, TIME)) if Y0 is None else Y0.copy(); om_prev = None; hist = []; acc = Anderson(anderson, damping)
    for it in range(1, max_iter+1):
        t0 = time.perf_counter()
        Ldyn, den = bc.ldyn_and_den(Y, S3['mu0'], S3['L0']); Ltemp = Ldyn[1:J+1, :, :]
        def fn(t):
            Lh = np.ones((J, N)); Lh[:, :R] = Ltemp[:, :, t+1]/Ltemp[:, :, t]; return Lh
        r = temp_eq_base(S3, fn, om_init=om_prev if warm else None)
        om_prev = r['om']
        Yn, ymax = step3_update(r['realwages'], den, Y, nu)
        hist.append(ymax)
        if log: log(f'  [nu={nu:.4f}] outer iteration {it}: Ymax = {ymax:.3e}  ({time.perf_counter()-t0:.0f}s, {np.mean(r["its"]):.1f} wage iters/t)')
        if ymax <= tol:
            return dict(Y=damping*Yn + (1-damping)*Y, Y_used=Y, Ymax_hist=hist, nu=nu, Ldyn=Ldyn, **{k: r[k] for k in ('pi_baseline', 'wages0', 'Ljn_hat0', 'realwages')})
        Yn[:, TIME-1] = 1.0; Yn[:, 0] = Y[:, 0]; Y = acc.step(Y, Yn); Y[:, TIME-1] = 1.0
    raise RuntimeError('step 3 did not converge')


# ====================================================================== counterfactual fixed point and outputs
def solve_cf(S, bs, nu, V0=None, tol=1e-3, damping=0.5, max_iter=400, wage_tol=1e-7, warm=True, log=print, anderson=0):
    """Authors' Appendix-4 algorithm for the counterfactual economy at taste dispersion nu (steps 2-7).  Convergence is Ymax = max_{t>=2}|Y_t - V_t|.
    Returns the quantities computed AT the V that met the tolerance (consistent with each other), plus V after the last averaging step."""
    L0 = S['L0_initial']; V = np.ones((RJ1, TIME)) if V0 is None else V0.copy(); om_prev = None; hist = []; acc = Anderson(anderson, damping)
    for it in range(1, max_iter+1):
        t0 = time.perf_counter()
        Ld, _, ex = forward_pass(V, bs, L0, extras=True)
        realw, its, oms = temp_eq_cf(Ld, S, bs, om_init=om_prev if warm else None, tol=wage_tol); om_prev = oms
        Y = ex['rs'].T*rw_from_realw(realw, nu); Y[:, TIME-1] = 1.0
        Vc = V.copy(); Vc[:, -1] = 1.0
        ymax = float(np.abs(Y[:, 1:] - Vc[:, 1:]).max()); hist.append(ymax)
        if log: log(f'  [nu={nu:.4f}] counterfactual iteration {it}: Ymax = {ymax:.3e}  ({time.perf_counter()-t0:.0f}s, {np.mean(its):.1f} wage iters/t)')
        if ymax <= tol:
            return dict(V_used=V, V=damping*Y + (1-damping)*Vc, Ymax_hist=hist, Ldyn=Ld, realwages=realw, rwage=rwage_array(realw), **ex)
        Y[:, TIME-1] = 1.0; Y[:, 0] = Vc[:, 0]; V = acc.step(Vc, Y); V[:, TIME-1] = 1.0
    raise RuntimeError('counterfactual did not converge')

def outputs(cfres, nu, L0_weights, effects_mod, welfare_mod):
    """Headline statistics and compact arrays from one converged counterfactual."""
    W, E = welfare_mod, effects_mod
    ld2, ldSS2, hatlev, hatdiag = W.logdelta_paths(cfres['diag_b'], cfres['diag_cf'], cfres['rwage'], nu=nu)
    ac = W.adjustment_costs(ld2, ldSS2); Lm = L0_weights.reshape(23, 50, order='F').T
    st = dict(nu=nu, agg_welfare_pct=W.aggregate_welfare_pct(ld2, L0_weights), agg_welfare_ss_pct=W.aggregate_welfare_pct(ldSS2, L0_weights),
              manuf_welfare_weighted_pct=float(100*(Lm[:, 1:13]*ld2[:, 1:13]).sum()/Lm[:, 1:13].sum()),
              nonmanuf_welfare_weighted_pct=float(100*(Lm[:, 13:23]*ld2[:, 13:23]).sum()/Lm[:, 13:23].sum()),
              share_loss_pct=float(100*(ld2 < 0).mean()), share_loss_ss_pct=float(100*(ldSS2 < 0).mean()),
              min_welfare_pct=float(100*ld2.min()), max_welfare_pct=float(100*ld2.max()))
    st.update(E.headline_stats(cfres['Lbase'], cfres['Ldyn']))
    return st, dict(logdelta2=ld2, logdeltaSS2=ldSS2)


def solve_cf_io(S, bs, nu, V0=None, tol=1e-8, inner_tol=1e-11, m=20, max_outer=40, max_inner=400, wage_tol=1e-7, log=print, damping=0.5):
    """Inner-outer solver for the same fixed point as the authors' algorithm.
    outer: given V, build the employment path and re-solve the temporary equilibria (real wages rw);
    inner: with rw held fixed, solve the (cheap, noise-free) value/mobility block V = rs(V)*rw to inner_tol with Anderson(m).
    Stops when the FULL residual max_t>=2 |rs(V)*rw(V) - V| < tol."""
    L0 = S['L0_initial']; V = np.ones((RJ1, TIME)) if V0 is None else V0.copy(); om_prev = None; hist = []; n_inner = []
    for k in range(1, max_outer+1):
        t0 = time.perf_counter()
        Ld, _, ex = forward_pass(V, bs, L0, extras=True)
        realw, its, oms = temp_eq_cf(Ld, S, bs, om_init=om_prev, tol=wage_tol); om_prev = oms
        rw = rw_from_realw(realw, nu); Vc = V.copy(); Vc[:, -1] = 1.0
        Yfull = ex['rs'].T*rw; ymax = float(np.abs(Yfull[:, 1:TIME-1] - Vc[:, 1:TIME-1]).max()); hist.append(ymax)
        if log: log(f'  [nu={nu:.4f}] outer {k}: full residual = {ymax:.3e}  (temp. eq. {time.perf_counter()-t0:.0f}s)')
        if ymax <= tol:
            return dict(V=Vc, Ymax_hist=hist, inner_iters=n_inner, Ldyn=Ld, realwages=realw, rwage=rwage_array(realw), **{q: ex[q] for q in ('diag_cf', 'diag_b', 'Lbase')})
        acc = Anderson(m, damping); V = Vc
        for j in range(1, max_inner+1):
            _, Y, _ = forward_pass(V, bs, L0, rw=rw); Y[:, 0] = V[:, 0]
            r = float(np.abs(Y[:, 1:TIME-1] - V[:, 1:TIME-1]).max())
            if r <= inner_tol: break
            V = acc.step(V, Y); V[:, TIME-1] = 1.0
        n_inner.append(j)
        if log: log(f'      inner solve: {j} passes, residual {r:.2e}')
    raise RuntimeError('inner-outer iteration did not converge')


def solve_step3_io(S3, nu, Y0=None, tol=1e-8, inner_tol=1e-11, m=20, max_outer=40, max_inner=400, wage_tol=1e-7, log=print, damping=0.5):
    """Inner-outer solver for the 2007-forward baseline (same fixed point as the authors' Step 3)."""
    Y = np.ones((RJ1, TIME)) if Y0 is None else Y0.copy(); om_prev = None; hist = []; n_inner = []
    for k in range(1, max_outer+1):
        t0 = time.perf_counter()
        Ldyn, den = bc.ldyn_and_den(Y, S3['mu0'], S3['L0']); Ltemp = Ldyn[1:J+1, :, :]
        def fn(t):
            Lh = np.ones((J, N)); Lh[:, :R] = Ltemp[:, :, t+1]/Ltemp[:, :, t]; return Lh
        r = temp_eq_base(S3, fn, om_init=om_prev); om_prev = r['om']
        ra = np.ones((J+1, N, TIME)); ra[1:, :, :] = r['realwages']; rw = (ra[:, :R, :]**(1.0/nu)).reshape(RJ1, TIME, order='F')
        Yn = np.zeros((RJ1, TIME)); Yn[:, 1:TIME-1] = (den*rw.T)[1:TIME-1].T; Yn[:, TIME-1] = 1.0; Yn[:, 0] = Y[:, 0]
        Yc = Y.copy(); Yc[:, TIME-1] = 1.0; ymax = float(np.abs(Yn[:, 1:TIME-1] - Yc[:, 1:TIME-1]).max()); hist.append(ymax)
        if log: log(f'  [nu={nu:.4f}] baseline outer {k}: full residual = {ymax:.3e}  ({time.perf_counter()-t0:.0f}s)')
        if ymax <= tol:
            return dict(Y=Yc, Y_used=Yc, Ymax_hist=hist, inner_iters=n_inner, nu=nu, Ldyn=Ldyn, **{q: r[q] for q in ('pi_baseline', 'wages0', 'Ljn_hat0', 'realwages')})
        acc = Anderson(m, damping); Y = Yc
        for j in range(1, max_inner+1):
            _, d2 = bc.ldyn_and_den(Y, S3['mu0'], S3['L0'])
            Yi = np.zeros((RJ1, TIME)); Yi[:, 1:TIME-1] = (d2*rw.T)[1:TIME-1].T; Yi[:, TIME-1] = 1.0; Yi[:, 0] = Y[:, 0]
            rr = float(np.abs(Yi[:, 1:TIME-1] - Y[:, 1:TIME-1]).max())
            if rr <= inner_tol: break
            Y = acc.step(Y, Yi); Y[:, TIME-1] = 1.0
        n_inner.append(j)
        if log: log(f'      inner solve: {j} passes, residual {rr:.2e}')
    raise RuntimeError('baseline inner-outer iteration did not converge')


# ====================================================================== exact backward recursion for the value path (levels form)
def baseline_mu_memmap(bs, path):
    """Store the baseline mobility matrices mu^b_t, t = 1..199 (MATLAB), as a float64 memmap (199,1150,1150) = 2.1 GB, so that the value recursion can run backward."""
    mm = np.lib.format.open_memmap(path, mode='w+', dtype=np.float64, shape=(TIME-1, RJ1, RJ1))
    for k, m in enumerate(bs.mu_iter(TIME-1)): mm[k] = m
    mm.flush(); return np.load(path, mmap_mode='r')

def value_path_backward(mub, rw, term_tol=1e-15, term_max=20000):
    """Exact solution of  V_t = rw_t * sum_j (mub_t/mub_{t-1}) mu^cf_{t-1} V_{t+1}^beta  (t = 2..199, V_200 = 1) for GIVEN real wages rw (= rwage^(1/nu), (1150,TIME)).
    With E_t = exp(Delta_t/nu), Delta = v^cf - v^base:  E_t = prod_{s<=t} rw_s * ( mub_t @ E_{t+1}^beta ),  E_1 = 1,  E_200 = E_199  =>  V_2 = E_2, V_t = E_t/E_{t-1}."""
    cp = np.cumprod(rw, axis=1)                                                  # prod_{s<=t} rw_s (python col t-1 = MATLAB t; rw col 0 = 1)
    E = np.ones((RJ1, TIME)); t = TIME-2                                         # python col 198 = MATLAB t = 199
    e = np.ones(RJ1); M = np.asarray(mub[t])                                     # mub[k] = mu^b_{MATLAB k+1}
    for it in range(term_max):                                                   # terminal stationary condition E_199 = c_199 * (mub_199 E_199^beta)
        en = cp[:, t]*(M @ e**BETA)
        if np.abs(en - e).max() < term_tol: e = en; break
        e = en
    E[:, t] = e; E[:, t+1] = e
    for t in range(TIME-3, 0, -1):                                               # python col t = MATLAB t+1 : t = 197 .. 1  (MATLAB 198 .. 2)
        E[:, t] = cp[:, t]*(np.asarray(mub[t]) @ E[:, t+1]**BETA)
    V = np.ones((RJ1, TIME)); V[:, 1] = E[:, 1]; V[:, 2:TIME-1] = E[:, 2:TIME-1]/E[:, 1:TIME-2]; V[:, TIME-1] = 1.0
    return V


def solve_cf_exact(S, bs, mub, nu, V0=None, tol=1e-10, max_iter=60, m=0, damping=1.0, wage_tol=1e-7, log=print):
    """Counterfactual fixed point with the value path solved EXACTLY (backward recursion) for the real wages implied by the current employment path.
    Picard / Anderson iteration on V:  V -> L(V) -> temporary equilibria -> rw -> V_new = value_path_backward(mub, rw).  Residual = max_{t>=2}|V_new - V|."""
    L0 = S['L0_initial']; V = np.ones((RJ1, TIME)) if V0 is None else V0.copy(); om_prev = None; hist = []; acc = Anderson(m, damping)
    for it in range(1, max_iter+1):
        t0 = time.perf_counter()
        Ld, _, ex = forward_pass(V, bs, L0, extras=True)
        realw, its, oms = temp_eq_cf(Ld, S, bs, om_init=om_prev, tol=wage_tol); om_prev = oms
        rw = rw_from_realw(realw, nu); Vn = value_path_backward(mub, rw)
        res = float(np.abs(Vn[:, 1:TIME-1] - V[:, 1:TIME-1]).max()); hist.append(res)
        if log: log(f'  [nu={nu:.4f}] exact-V iteration {it}: |V_new - V| = {res:.3e}  ({time.perf_counter()-t0:.0f}s)')
        if res <= tol:
            return dict(V=Vn, Ymax_hist=hist, Ldyn=Ld, realwages=realw, rwage=rwage_array(realw), **{q: ex[q] for q in ('diag_cf', 'diag_b', 'Lbase')})
        V = acc.step(V, Vn); V[:, TIME-1] = 1.0; V[:, 0] = 1.0
    raise RuntimeError('exact-V iteration did not converge')
