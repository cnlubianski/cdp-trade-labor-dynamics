"""Chains of tight-tolerance temporary equilibria for the counterfactual and for the 2007-forward baseline (drop-in for tvcf.temp_eq_cf / tvcf.temp_eq_base)."""
import sys, os, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tvcf as T, tighteq as TE
J, R, N, TIME = T.J, T.R, T.N, T.TIME

class EqState:
    """Persistent state across outer iterations: inverse Jacobian (Broyden-updated), per-period warm starts (log wages z, price index, expenditure)."""
    def __init__(self): self.ch = TE.Chord(); self.z = {}; self.warm = {}; self.jac_builds = 0; self.fail = 0

def _solve(st, t, ev, z_default, tol, log):
    if st.ch.Hinv is None:
        t0 = time.perf_counter(); st.ch.set_jacobian(TE.fd_jacobian(ev, z_default)); st.jac_builds += 1
        if log: log(f'    built FD Jacobian ({time.perf_counter()-t0:.0f}s)')
    z0 = st.z.get(t, z_default)
    z, om, Dinp, it, res = TE.solve_period(st.ch, ev, z0, tol=tol)
    if res >= tol:                                                                   # stale Jacobian: rebuild at the start point and retry once
        st.fail += 1; st.ch.set_jacobian(TE.fd_jacobian(ev, z_default)); st.jac_builds += 1
        z, om, Dinp, it, res = TE.solve_period(st.ch, ev, z_default, tol=tol, max_it=100)
        if res >= tol: raise RuntimeError(f'temporary equilibrium at t={t+1} did not converge (res {res:.2e})')
    st.z[t] = z; return z, om, Dinp, it, res

def chain_cf(Ldyn, S, bs, st, tol=1e-12, log=None, t_max=None):
    b = S['base_year']; J, R, N = T.J, T.R, T.N; B = b['B']; VAL0, VAR0, pi = b['VALjn00'].copy(), b['VARjn00'].copy(), b['Din00'].copy()
    Ltemp = Ldyn[1:J+1, :, :]; Snp = np.zeros((N, 1)); realw = np.ones((J, N, TIME)); its = []; t0 = time.perf_counter()
    for t in range(0, (TIME-2) if t_max is None else t_max):
        Lh = np.ones((J, N)); Lh[:, :R] = Ltemp[:, :, t+1]/Ltemp[:, :, t]
        w0 = bs.wages[:, :, t+1]; Lh00 = np.ones((J, N)); Lh00[:, :R] = bs.Lhat[:, :, t+1]; om0 = w0*(Lh00**B)
        with np.errstate(divide='ignore', invalid='ignore'): piK = (bs.pi[:, :, t+1]/bs.pi[:, :, t])*pi
        piK[np.isnan(piK)] = 0.0
        warm = st.warm.setdefault(t, {}); ev = TE.make_ev(Lh, VAR0, VAL0, piK, Snp, 1.0/T.china_As(t), om0, b, warm)
        z, om, Dinp, it, res = _solve(st, t, ev, TE._red(np.log(om0)), tol, log)
        f = TE.finish(om, Dinp, warm['pf'], warm['X'], Lh, VAR0, VAL0, b)
        VAL0, VAR0, pi = f['VALjnp'], f['VARjnp'], f['Dinp']; realw[:, :, t+1] = (f['wf0']/w0)/f['Phat']; its.append(it)
        if log and (t+1) % 50 == 0: log(f'    t={t+1}/{TIME-2} ({time.perf_counter()-t0:.0f}s, {np.mean(its):.1f} its/t)')
    return realw, its

def chain_base(S3, Ltemp_fn, st, tol=1e-12, log=None, t_max=None):
    b = S3['by']; J, R, N = T.J, T.R, T.N; VAL0, VAR0, pi = b['VALjn00'].copy(), b['VARjn00'].copy(), b['Din00'].copy(); Snp = np.zeros((N, 1))
    pi_b = np.zeros((J*N, N, TIME)); w0 = np.zeros((J, N, TIME)); Lh0 = np.zeros((J, N, TIME)); realw = np.ones((J, N, TIME)); its = []; pi_b[:, :, 0] = pi; t0 = time.perf_counter()
    ones = np.ones((J, N))
    for t in range(0, (TIME-2) if t_max is None else t_max):
        Lh = Ltemp_fn(t); Lh0[:, :, t+1] = Lh
        warm = st.warm.setdefault(t, {}); ev = TE.make_ev(Lh, VAR0, VAL0, pi, Snp, ones, ones, b, warm)
        z, om, Dinp, it, res = _solve(st, t, ev, TE._red(np.zeros((J, N))), tol, log)
        f = TE.finish(om, Dinp, warm['pf'], warm['X'], Lh, VAR0, VAL0, b)
        VAL0, VAR0, pi = f['VALjnp'], f['VARjnp'], f['Dinp']; pi_b[:, :, t+1] = pi; w0[:, :, t+1] = f['wf0']; realw[:, :, t+1] = f['wf0']/f['Phat']; its.append(it)
        if log and (t+1) % 50 == 0: log(f'    t={t+1}/{TIME-2} ({time.perf_counter()-t0:.0f}s, {np.mean(its):.1f} its/t)')
    return dict(pi_baseline=pi_b, wages0=w0, Ljn_hat0=Lh0, realwages=realw, its=its)
