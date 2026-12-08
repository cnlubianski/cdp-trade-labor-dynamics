"""
Line-by-line NumPy port of CDP_codes_four_sectors (Caliendo, Dvorkin, Parro).
Purpose: measure iteration counts and wall time, and validate against the
shipped Hvectnoshock.mat (output of CDP_baseline_four_sectors.m).

Conventions: MATLAB is 1-based/column-major; here everything is 0-based and
reshape(..., order='F') is used wherever MATLAB reshapes.
"""
import sys, time, json
import numpy as np
import scipy.io as sio

import os
D = os.environ.get("CDP_DIR", "CDP_codes_four_sectors").rstrip("/") + "/"   # folder with the two .mat files

# ---------------------------------------------------------------- data
def load_base():
    m = sio.loadmat(D + "Base_year_four_sectors.mat")
    g = lambda k: np.asarray(m[k], dtype=float)
    base = dict(
        VARjn00=g("VARjn00"), VALjn00=g("VALjn00"), Din00=g("Din00"),
        Sn00=g("Sn00"), alphas=g("alphas"), io=g("io").ravel(),
        T=g("T").ravel(), B=g("B"), G=g("G"), gamma=g("gamma"),
        mu0=g("mu0"), L0=g("L0"),
        J=int(m["J"].item()), N=int(m["N"].item()), R=int(m["R"].item()),
    )
    return base

# ---------------------------------------------------------------- static block
class Counter:
    wage_iters = 0      # outer (factor-price) iterations in solvewnew
    price_iters = 0     # inner iterations in P_h_om
    solves = 0

def P_h_om(om, kappa_hat, lam_hat, T, G3, gamma, Din_k, J, N, tol):
    pf0 = np.ones((J, N))
    lom = np.log(om)
    glam = lam_hat ** (gamma / T[:, None])           # (J,N), constant over loop
    it = 1
    pfmax = 1.0
    gl = gamma * lom
    while pfmax > tol:
        lp = np.log(pf0)
        # lc[:,i] = gamma[:,i]*lom[:,i] + G_i' @ lp[:,i]
        lc = gl + np.einsum("irk,ri->ki", G3, lp)
        c = np.exp(lc)
        phat = np.empty((J, N))
        for j in range(J):
            v = glam[j] * c[j] ** (-1.0 / T[j])
            phat[j] = (Din_k[j] @ v) ** (-T[j])
        pfmax = np.max(np.abs(phat - pf0))
        pf0 = phat
        it += 1
        Counter.price_iters += 1
    return pf0, c

def Dinprime(Din_k3, lam_hat, c, phat, T, J, N, gamma):
    cp = c ** (-1.0 / T[:, None])
    phatp = phat ** (-1.0 / T[:, None])
    A = cp * lam_hat ** (gamma / T[:, None])          # (J,N) [j,i]
    Dinp3 = Din_k3 * A[:, None, :] / phatp[:, :, None]
    return Dinp3.reshape(J * N, N)

def expenditure(J, N, alphas, B, G3, Dinp3, om, Ljn_hat, Snp, VARjn0, VALjn0, io):
    VARjnp = VARjn0 * om * Ljn_hat ** (1 - B)
    VARp = VARjnp.sum(axis=0)
    Chip = VARp.sum()
    Bnp = Snp - io * Chip + VARp
    # GP[j*J+k, n*J+s] = G[j*J+k, s] * Dinp[n+s*N, j]
    D_jns = Dinp3.transpose(2, 1, 0)                  # [j,n,s]
    GP = np.einsum("jks,jns->jkns", G3, D_jns).reshape(J * N, J * N)
    OM = np.eye(J * N) - GP
    aux = (om * Ljn_hat ** (1 - B) * (VARjn0 + VALjn0)).sum(axis=0) - Bnp
    aux2 = np.repeat(aux, J)                          # kron(aux, ones(J,1))
    rhs = alphas.reshape(J * N, order="F") * aux2
    X = np.linalg.solve(OM, rhs)
    return X.reshape(J, N, order="F")

def GMC(Xp, Dinp3, J, N, B, gamma, Ljn_hat, VARjn0, VALjn0, R):
    Ex = np.einsum("jmn,jm->jn", Dinp3, Xp)
    aux4 = gamma * Ex
    omef0 = np.ones((J, N))
    omef0[:, :R] = aux4[:, :R] / ((Ljn_hat[:, :R] ** (1 - B[:, :R])) *
                                  (VARjn0[:, :R] + VALjn0[:, :R]))
    VAR = VARjn0.sum(axis=0)
    VAL = VALjn0.sum(axis=0)
    aux5 = aux4.sum(axis=0)
    omef0[:, R:] = (aux5[R:] / (VAR[R:] + VAL[R:]))[None, :]
    return omef0

def solvewnew(om, Ljn_hat, VARjn0, VALjn0, Din, Snp, kappa_hat, lam_hat,
              alphas, io, T, B, G, gamma, J, N, tol, R, vfactor):
    G3 = G.reshape(N, J, J)
    LT = np.repeat(T, N)
    Din_k = Din * kappa_hat ** (-1.0 / LT[:, None])
    Din_k3 = Din_k.reshape(J, N, N)
    ommax = 1.0
    while ommax > tol:
        phat, c = P_h_om(om, kappa_hat, lam_hat, T, G3, gamma, Din_k3, J, N, tol)
        Dinp = Dinprime(Din_k3, lam_hat, c, phat, T, J, N, gamma)
        Dinp3 = Dinp.reshape(J, N, N)
        Xp = expenditure(J, N, alphas, B, G3, Dinp3, om, Ljn_hat, Snp, VARjn0, VALjn0, io)
        omef0 = GMC(Xp, Dinp3, J, N, B, gamma, Ljn_hat, VARjn0, VALjn0, R)
        ZW = om - omef0
        om1 = om * (1 + vfactor * ZW / om)
        d = om1 - om
        omusa = d[:, :R].reshape(J * R, order="F")
        omrow = d[0, R:]
        ommax = np.sum(np.abs(np.concatenate([omusa, omrow])) ** 2)
        om = om1
        Counter.wage_iters += 1
    Counter.solves += 1
    wf0 = np.empty((J, N))
    wf0[:, :R] = om[:, :R] * Ljn_hat[:, :R] ** (-B[:, :R])
    wf0[:, R:] = om[:, R:]
    VARjnp = VARjn0 * om * Ljn_hat ** (1 - B)
    PQ = Xp.T.reshape(J * N, order="F")
    xbilatp = PQ[:, None] * Dinp
    VALjnp = wf0 * Ljn_hat * VALjn0
    Phat = np.prod(phat ** alphas, axis=0)
    return om, wf0, VARjnp, VALjnp, Phat, phat, Dinp, Xp, Snp, xbilatp

# ---------------------------------------------------------------- dynamic block
def normalize_rows(num):
    return num / num.sum(axis=1, keepdims=True)

def temporary_equilibria(base, Ldyn, Time, J, R, N, tol, vfactor, log=None):
    """Loop over t = 1..Time-2 (MATLAB), returns realwages[J,N,Time]."""
    VALjn0 = base["VALjn00"].copy(); VARjn0 = base["VARjn00"].copy()
    Sn = base["Sn00"].copy().ravel(); Din = base["Din00"].copy()
    realwages = np.ones((J, N, Time))
    lam_hat = np.ones((J, N)); kappa_hat = np.ones((J * N, N))
    for t in range(1, Time - 1):                     # MATLAB t = 1..Time-2
        Snp = 0 * Sn
        om = np.ones((J, N))
        Ljn_hat = np.ones((J, N))
        Ljn_hat[:, :R] = Ldyn[:, :, t] / Ldyn[:, :, t - 1]    # (t+1)/t in MATLAB
        (om00, wf00, VAR00, VAL00, Phat00, phat00, Din00, X00, Sn00, xb00) = solvewnew(
            om, Ljn_hat, VARjn0, VALjn0, Din, Snp, kappa_hat, lam_hat,
            base["alphas"], base["io"], base["T"], base["B"], base["G"],
            base["gamma"], J, N, tol, R, vfactor)
        VALjn0, VARjn0, Sn, Din = VAL00, VAR00, Sn00, Din00
        realwages[:, :, t] = wf00 / Phat00[None, :]           # slot t+1 in MATLAB
    return realwages

def baseline(Time=200, betha=0.99, toldyn=1e-3, tol=1e-7, vfactor=-0.05,
             nu=5.3436, max_outer=100, logf=None, save=None):
    base = load_base()
    J, N, R = 4, 87, 50                  # MATLAB: J=4,N=50 in dynamic part; 87 after load
    JR = J * R
    mu0, L0 = base["mu0"], base["L0"]
    Hvect = np.ones((JR, Time))
    Ymax, it = 1.0, 1
    hist = []
    while Ymax > toldyn and it <= max_outer:
        t0 = time.perf_counter()
        c0 = (Counter.wage_iters, Counter.price_iters, Counter.solves)
        # ---- migration flows mu (MATLAB mu(:,:,t) -> mu[t-1])
        mu = np.zeros((Time, JR, JR))
        mu[0] = normalize_rows(mu0 * Hvect[:, 1][None, :] ** betha)
        for t in range(1, Time - 1):                 # t = 1..Time-2
            mu[t] = normalize_rows(mu[t - 1] * Hvect[:, t + 1][None, :] ** betha)
        # ---- employment path
        Ldyn = np.zeros((J, R, Time))
        Ldyn[:, :, 0] = L0
        L1 = mu[0].T @ L0.reshape(JR, order="F")
        Ldyn[:, :, 1] = L1.reshape(J, R, order="F")
        for t in range(2, Time):                     # MATLAB t=2..Time-1
            v = mu[t - 1].T @ Ldyn[:, :, t - 1].reshape(JR, order="F")
            Ldyn[:, :, t] = v.reshape(J, R, order="F")
        Ldyn[:, :, Time - 1] = 0
        t1 = time.perf_counter()
        # ---- temporary equilibrium at each t
        realwages = temporary_equilibria(base, Ldyn, Time, J, R, N, tol, vfactor)
        t2 = time.perf_counter()
        # ---- new path of Ys
        rw = realwages[:, :R, :] ** (1.0 / nu)       # (J,R,Time) == permuted rw
        rw_aux = rw.reshape(JR, Time, order="F")     # [i,t]
        Y = np.zeros((JR, Time))
        for t in range(1, Time - 1):                 # MATLAB t=2..Time-1
            # num[i,j,t] = mu[i,j,t-1] * rw[i,t] * H[j,t+1]^betha
            num = mu[t - 1] * rw_aux[:, t][:, None] * Hvect[:, t + 1][None, :] ** betha
            Y[:, t] = num.sum(axis=1)
        Y[:, Time - 1] = 1
        Ynew = Y.copy(); Ynew[:, Time - 1] = 1
        Hvect[:, Time - 1] = 1
        checkY = np.max(np.abs(Ynew - Hvect), axis=0); checkY[0] = 0
        Ymax = checkY.max()
        Hvect = 0.5 * Ynew + 0.5 * Hvect
        t3 = time.perf_counter()
        rec = dict(outer=it, Ymax=float(Ymax), sec_total=t3 - t0, sec_temp_eq=t2 - t1,
                   wage_iters=Counter.wage_iters - c0[0], price_iters=Counter.price_iters - c0[1],
                   solves=Counter.solves - c0[2])
        hist.append(rec)
        line = json.dumps(rec)
        print(line, flush=True)
        if logf:
            with open(logf, "a") as f: f.write(line + "\n")
        it += 1
    if save:
        np.save(save, Ynew)
    return Ynew, hist

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "baseline"
    if mode == "baseline":
        Ynew, hist = baseline(logf="baseline_log.jsonl",
                              save="Ynew_port.npy")
