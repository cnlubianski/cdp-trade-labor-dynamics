"""Python port of estimCDP.m (CDP 2019, Dispersion_of_taste_shocks), GMM for the migration
elasticity nu. Line-by-line port; MATLAB's fminsearch -> scipy Nelder-Mead; A^(k*3/TI) via eig.
Usage: python3 -I estim_cdp.py <data_dir> [mat_file] [rho]"""
import sys, numpy as np, scipy.io as sio
from scipy.optimize import minimize

def load(data_dir, mat='mij_data_lin1.mat'):
    d = sio.loadmat(f'{data_dir}/{mat}')
    return dict(mij=d['mij'].astype(float), mij_n=d['mij_n'].astype(float), waget=d['waget'].astype(float))

def mpow(A, p):                      # MATLAB mpower for non-integer p: V*D.^p/V
    w, V = np.linalg.eig(A)
    return (V @ np.diag(w.astype(complex)**p) @ np.linalg.inv(V))

def build(D, k=1, lag=2, TI=5, rho=0.0):
    mij, mij_n, waget = D['mij'], D['mij_n'], D['waget']
    isize = 6; T = 26
    mij_ = np.zeros((isize, isize, T)); waget_ = np.zeros((isize, T))
    for tau in range(T // k):
        tmp = np.zeros((isize, isize))
        for i in range(isize):
            for j in range(isize):
                cs = 0.0; s = 0.0
                for ii in range(k):
                    coef = mij_n[i, :, k*tau+ii].sum(); cs += coef; s += coef*mij[i, j, k*tau+ii]
                tmp[i, j] = s/cs
        waget_[:, tau] = waget[:, k*tau:k*tau+k].sum(axis=1)/41483
        mij_[:, :, tau] = mpow(tmp, k*3/TI).real
    rows1, rows2 = [], []
    for t in range(lag, T//k - 1):           # 0-based t = MATLAB t-1
        for i in range(isize):
            for j in range(isize):
                ok = (i != j and mij_[i,j,t] > 0 and mij_[i,j,t+1] > 0 and mij_[i,j,t-lag] > 0 and mij_[i,j,t+1-lag] > 0)
                if not ok: continue
                r1 = [-np.log(mij_[i,j,t]/(mij_[i,i,t]-rho)), np.log(mij_[i,j,t+1]/(mij_[j,j,t+1]-rho)),
                      np.log(waget_[j,t+1]/waget_[i,t+1]), -1.0]
                r2 = [-np.log(mij_[i,j,t-lag]/(mij_[i,i,t-lag]-rho)), np.log(mij_[i,j,t+1-lag]/(mij_[j,j,t+1-lag]-rho)),
                      np.log(waget_[j,t+1-lag]/waget_[i,t+1-lag]), -1.0]
                rows1.append(r1); rows2.append(r2)
    d1, d2 = np.array(rows1), np.array(rows2)
    return -d1[:, 0], d1[:, 1:4], d2[:, 1:4]       # y, X, Z

def coef(b, beta):
    return np.array([beta, beta/b[0], ((1-beta)/b[0])*b[1]])

def mom(b, beta, y, X, Z):
    e = y - X @ coef(b, beta)                  # ort_fun_m1
    return Z.T @ e/len(e), e

def crit(b, beta, W, y, X, Z):
    e = -y + X @ coef(b, beta)                 # ort_fun_1
    m = Z.T @ e/len(e)
    return float(m @ W @ m)

def grad(b, beta, W, y, X, Z):                 # gradi.m central differences
    b = np.asarray(b, float); h = 1e-8**(1/3)*np.maximum(np.abs(b), 1e-8); h = (b+h)-b
    G = np.zeros((3, len(b)))
    for i in range(len(b)):
        e = np.zeros(len(b)); e[i] = h[i]
        G[:, i] = (mom(b+e, beta, y, X, Z)[0] - mom(b-e, beta, y, X, Z)[0])/(2*h[i])
    return G

def estimate(y, X, Z, W0, k=1, xin0=(2., 10.), verbose=False):
    beta = 0.99**k; n = len(y); W = W0.copy(); W_ = np.zeros((3, 3)); it = 0
    while ((W-W_)**2).sum() > 1e-5:
        res = minimize(crit, xin0, args=(beta, W, y, X, Z), method='Nelder-Mead',
                       options=dict(maxfev=10**6, maxiter=10**6, xatol=1e-10, fatol=1e-14))
        xin = res.x; m, e = mom(xin, beta, y, X, Z)
        SS = (n/(n-len(xin)))*((e@e)/n)*(Z.T@Z/n)
        W_ = W; W = np.linalg.inv(SS); it += 1
        if verbose: print(it, xin, res.fun)
        if it > 200: break
    G = grad(xin, beta, W, y, X, Z); V = np.linalg.inv(G.T@W@G)/n
    return xin, np.sqrt(np.diag(V)), n, it, W

if __name__ == '__main__':
    dd = sys.argv[1]; mat = sys.argv[2] if len(sys.argv) > 2 else 'mij_data_lin1.mat'
    rho = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0
    W0 = np.loadtxt(f'{dd}/W.txt')
    y, X, Z = build(load(dd, mat), rho=rho)
    xin, se, n, it, W = estimate(y, X, Z, W0, verbose=True)
    print(f'{mat} rho={rho}: n={n}, GMM iterations={it}\n nu = {xin[0]:.4f} (se {se[0]:.4f}), second param = {xin[1]:.4f} (se {se[1]:.4f})')
