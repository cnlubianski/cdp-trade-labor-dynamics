"""State-level analogue of CDP's estimCDP.m (equation for the migration elasticity), on ACS state flows and state wages.
y_ij,t = log(m_ij,t/m_ii,t) = beta*log(m_ij,t+1/m_jj,t+1) + (beta/nu)*log(w_j,t+1/w_i,t+1) - ((1-beta)/nu)*(b0 + b1*x_ij) + e
Instruments: values at t-lag of the first two regressors, a constant, and x_ij.  GMM weighting iterated as in estimCDP.m."""
import os, sys, numpy as np
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data')
from scipy.optimize import minimize

def mpow(A, p):
    w, V = np.linalg.eig(A); return V @ np.diag(w.astype(complex)**p) @ np.linalg.inv(V)

def build(M, wfe, years, lag=2, power=0.25, rho=0.0, xdist=None, skip_idx=()):
    """M: (T,51,51) one-year transition shares; wfe: (T,51) log wage effects. power=0.25 -> quarterly (TI=12 months), 1.0 -> annual."""
    T = len(years); Q = np.array([mpow(M[t], power).real if power != 1.0 else M[t] for t in range(T)])
    rows1, rows2, tags = [], [], []
    for t in range(lag, T-1):
        if years[t+1]-years[t] != 1 or years[t]-years[t-lag] != lag: continue
        for i in range(51):
            for j in range(51):
                if i == j or i in skip_idx or j in skip_idx: continue
                q = lambda s, a, b: Q[s, a, b]
                if not (q(t,i,j) > 0 and q(t+1,i,j) > 0 and q(t-lag,i,j) > 0 and q(t+1-lag,i,j) > 0): continue
                if min(q(t,i,i)-rho, q(t+1,j,j)-rho, q(t-lag,i,i)-rho, q(t+1-lag,j,j)-rho) <= 0: continue
                xd = 0.0 if xdist is None else xdist[i, j]
                rows1.append([np.log(q(t,i,j)/(q(t,i,i)-rho)), np.log(q(t+1,i,j)/(q(t+1,j,j)-rho)), wfe[t+1, j]-wfe[t+1, i], -1.0, -xd])
                rows2.append([np.nan, np.log(q(t+1-lag,i,j)/(q(t+1-lag,j,j)-rho)), wfe[t+1-lag, j]-wfe[t+1-lag, i], -1.0, -xd])
                tags.append((years[t], i, j))
    d1, d2 = np.array(rows1), np.array(rows2)
    return d1[:, 0], d1[:, 1:], d2[:, 1:], tags      # y, X=[x1,x2,-1,-xd], Z=[lag x1, lag x2, -1, -xd]

def coefs(p, beta, use_dist):
    nu, b0 = p[0], p[1]; c = [beta, beta/nu, ((1-beta)/nu)*b0]
    if use_dist: c.append(((1-beta)/nu)*p[2])
    return np.array(c)

def sel(X, Z, use_dist):
    k = 4 if use_dist else 3
    return X[:, :k], Z[:, :k]

def mom(p, beta, y, X, Z, ud):
    X, Z = sel(X, Z, ud); e = y - X @ coefs(p, beta, ud); return Z.T @ e/len(e), e, Z

def crit(p, beta, W, y, X, Z, ud):
    m, _, _ = mom(p, beta, y, X, Z, ud); return float(m @ W @ m)

def estimate(y, X, Z, beta, use_dist=False, x0=None):
    ud = use_dist; Xs, Zs = sel(X, Z, ud); k = Zs.shape[1]; n = len(y)
    x0 = x0 or ([2., 10.] + ([1.] if ud else [])); W = np.eye(k); Wp = np.zeros((k, k)); it = 0
    while ((W-Wp)**2).sum() > 1e-5 and it < 100:
        r = minimize(crit, x0, args=(beta, W, y, X, Z, ud), method='Nelder-Mead', options=dict(maxfev=10**6, maxiter=10**6, xatol=1e-10, fatol=1e-14))
        p = r.x; m, e, Zs = mom(p, beta, y, X, Z, ud)
        SS = (n/(n-len(p)))*((e@e)/n)*(Zs.T@Zs/n); Wp = W; W = np.linalg.inv(SS); it += 1
    h = 1e-5*np.maximum(np.abs(p), 1.0); G = np.zeros((k, len(p)))
    for a in range(len(p)):
        d = np.zeros(len(p)); d[a] = h[a]
        G[:, a] = (mom(p+d, beta, y, X, Z, ud)[0] - mom(p-d, beta, y, X, Z, ud)[0])/(2*h[a])
    V = np.linalg.inv(G.T@W@G)/n; m, _, _ = mom(p, beta, y, X, Z, ud)
    J = n*float(m @ W @ m)
    return dict(p=p, se=np.sqrt(np.diag(V)), n=n, J=J, iters=it, nmom=k, npar=len(p), fun=r.fun)

if __name__ == '__main__':
    P = np.load(os.environ.get('IPUMS_WORK', os.path.join(DATA, 'ipums_work')).rstrip('/') + '/panel.npz'); yrs = list(P['years'])
    keep = [k for k, y in enumerate(yrs) if 2005 <= y <= 2019]
    M, wfe, years = P['M'][keep], P['wage_fe'][keep], [yrs[k] for k in keep]
    for name, power, beta in [('quarterly (CDP convention: A^(3/12), beta=.99)', 0.25, 0.99), ('annual (no matrix power, beta=.99^4)', 1.0, 0.99**4)]:
        y, X, Z, tags = build(M, wfe, years, power=power)
        try: r = estimate(y, X, Z, beta)
        except np.linalg.LinAlgError: print(f'{name}: GMM converged but the moment Jacobian is singular, so there are no standard errors (the wage coefficient is not identified here); see fe_iv.py'); continue
        print(f'{name}: n={r["n"]}  nu={r["p"][0]:.3f} (se {r["se"][0]:.3f})  b0={r["p"][1]:.3f} (se {r["se"][1]:.3f})  J={r["J"]:.2f} (df {r["nmom"]-r["npar"]})  iters={r["iters"]}')
