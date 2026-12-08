"""Initial (year-2000) allocations: faithful NumPy port of the authors' Base_Year/ folder.

    Base_year.m  -> run()                 (calls data.m and solvewnew.m exactly as the MATLAB script does)
    data.m       -> build_data()
    solvewnew.m  -> solvewnew()           (outer loop on factor prices om, step vfactor, stopping rule on the SUM of squared steps)
    P_h_om.m     -> P_h_om()              (fixed point on prices; returns the LAST phat and the c computed from the previous one)
    Dinprime.m   -> Dinprime()
    expenditurenew.m -> expenditurenew()  (solves (I - GP) X = alpha * aux; MATLAB uses inv(OM)*, we use solve())
    GMCnew.m     -> GMCnew()

Index conventions are MATLAB's:  stacked rows of Din / xbilat / G are (sector j, region n) = n + N*(j-1)  (region fastest),
reshape(.,J,N) is column-major.  Inputs are the raw text files of the authors' package (README section 2).
Nothing here reads the saved Base_year.mat; comparison with it lives in compare_base_year.py.
"""
import os, time
import numpy as np
from . import paths

J, JNT, JT, R, C = 22, 9, 13, 50, 37
N = R + C
VFACTOR, TOL, MAXIT = -0.05, 1e-7, 10**20
THETA_INV = np.array([1/2.55, 1/5.56, 1/9.27, 1/51.08, 1/4.75, 1/1.66, 1/2.76, 1/6.78, 1/1.52, 1/11.70, 1/1.01, 1/5.00, 1/4.55]
                     + [1/4.55] * 9)          # called T in the MATLAB; used as  x**(-1/T)

def raw_dir(): return paths.p("inputs", "base_year", "data")

def load_raw(d=None):
    d = d or raw_dir()
    need = ["B.txt", "B_row.txt", "gamma.txt", "IO_tables.txt", "xbilat.txt", "GO.txt"]
    from .matio import MissingInput
    for f in need:
        if not os.path.exists(os.path.join(d, f)):
            raise MissingInput(os.path.join(d, f), "raw data file read by Base_year.m (importdata)")
    ld = lambda f: np.loadtxt(os.path.join(d, f), dtype=float, ndmin=2)
    r = dict(B_usa=ld("B.txt"), B_row=ld("B_row.txt"), gamma=ld("gamma.txt"), IO_data=ld("IO_tables.txt"), xbilat=ld("xbilat.txt"), GO=ld("GO.txt"))
    assert r["B_usa"].shape == (R, 1) and r["B_row"].shape == (C, 1) and r["gamma"].shape == (N, J), "unexpected raw shapes"
    assert r["IO_data"].shape == (J * (C + 1), J) and r["xbilat"].shape == (J * N, N) and r["GO"].shape == (N, J)
    return r

def _blocks(x):                     # (J*N, k) -> (J, N, k)   row (j,n) = n + N*j
    return x.reshape(J, N, -1)

def build_data(raw):
    """data.m"""
    B_aux = np.vstack([raw["B_usa"], raw["B_row"]])[:, 0]
    B = np.tile(B_aux[None, :], (J, 1))                                   # (22,87)
    gamma = raw["gamma"].T.copy()                                         # (22,87)
    IO = np.vstack([np.tile(raw["IO_data"][:J, :], (R, 1)), raw["IO_data"][J:J * (C + 1), :]])   # (1914,22)
    G = np.zeros((J * N, J))
    for n in range(N):
        G[n * J:(n + 1) * J, :] = (1 - gamma[:, n])[None, :] * IO[n * J:(n + 1) * J, :]
    xbilat = raw["xbilat"].copy()
    E = xbilat.reshape(J, N, N).sum(axis=1)                               # E(j,n) = sum over rows of block j, column n
    GO = raw["GO"].T                                                      # (22,87)
    DS = (GO[JT:J, :R] - E[JT:J, :R]).T                                   # (50,9) domestic non-tradable sales
    xnt = xbilat[JT * N:J * N, :].copy()
    for j in range(JNT):
        xnt[j * N:j * N + R, :R] = np.diag(DS[:, j])                      # rows 1..R of block j, columns 1..R
    xbilat = np.vstack([xbilat[:JT * N, :], xnt])
    E = xbilat.reshape(J, N, N).sum(axis=1)
    rows = xbilat.sum(axis=1, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        Din = xbilat / rows                                               # NaN where a row sums to 0 (as in MATLAB)
    M = xbilat.reshape(J, N, N).sum(axis=2)                               # M(j,i) = row sum
    Bn = E.sum(axis=0) - M.sum(axis=0)                                    # (87,)
    X0 = rows[:, 0].reshape(J, N)
    PQ0 = X0.reshape(J * N)                                               # reshape(X0',1,JN)' : index n + N*j
    DP0 = Din * PQ0[:, None]
    Exjn0 = DP0.reshape(J, N, N).sum(axis=1)                              # (22,87)
    VALjn0 = gamma * (1 - B) * Exjn0
    VARjn0 = (B / (1 - B)) * VALjn0
    VAL, VAR = VALjn0.sum(axis=0), VARjn0.sum(axis=0); VA = VAR + VAL
    aux2 = np.zeros((J, N))
    for n in range(N):
        aux2[:, n] = X0[:, n] - G[n * J:(n + 1) * J, :] @ E[:, n]
    alphas = np.tile(aux2.sum(axis=1)[:, None], (1, N)) / (VA - Bn).sum()
    return dict(B=B, gamma=gamma, G=G, Din=Din, VALjn0=VALjn0, VARjn0=VARjn0, alphas=alphas, VAR=VAR[:, None], Bn=Bn[:, None])

def P_h_om(om, kappa_hat, lambda_hat, T, G, gamma, Din, tol):
    lom = np.log(om); pf0 = np.ones((J, N))
    LT = np.repeat(T, N)[:, None]
    Din_k = Din * kappa_hat ** (-1.0 / LT)
    pfmax, it = 1.0, 1
    while it <= MAXIT and pfmax > tol:
        lp = np.log(pf0)
        lc = np.empty((J, N))
        for i in range(N):
            lc[:, i] = gamma[:, i] * lom[:, i] + G[i * J:(i + 1) * J, :].T @ lp[:, i]
        c = np.exp(lc)
        phat = np.empty((J, N))
        for j in range(J):
            v = (lambda_hat[j, :] ** (gamma[j, :] / T[j])) * (c[j, :] ** (-1.0 / T[j]))
            phat[j, :] = (Din_k[j * N:(j + 1) * N, :] @ v) ** (-T[j])
        pfmax = np.max(np.abs(phat - pf0)); pf0 = phat; it += 1
    return pf0, c

def Dinprime(Din, kappa_hat, lambda_hat, c, phat, T, gamma):
    LT = np.repeat(T, N)[:, None]
    cp = c ** (-1.0 / T[:, None]); phatp = phat ** (-1.0 / T[:, None])
    Din_k = Din * kappa_hat ** (-1.0 / LT)
    mult = cp * lambda_hat ** (gamma / T[:, None])                        # (22,87)
    Dinp = np.empty_like(Din)
    for n in range(N):
        idx = n + N * np.arange(J)
        Dinp[idx, :] = (Din_k[idx, :] * mult) / phatp[:, n][:, None]
    return Dinp

def expenditurenew(alphas, B, G, Dinp, om, Ljn_hat, Snp, VARjn0, VALjn0, io):
    VARjnp = VARjn0 * om * Ljn_hat ** (1 - B)
    VARp = VARjnp.sum(axis=0); Chip = VARp.sum()
    Bnp = Snp[:, 0] - io[:, 0] * Chip + VARp
    D3 = Dinp.reshape(J, N, N)                                            # [s, n, j] = Dinp[(s,n), j]
    NBP = np.transpose(D3, (2, 1, 0)).reshape(N, N * J)                   # NBP[j, n*J+s] = Dinp[(s,n), j]
    GP = np.repeat(NBP, J, axis=0) * np.tile(G, (1, N))                   # kron(NBP, ones(J,1)) .* kron(ones(1,N), G)
    OM = np.eye(J * N) - GP
    aux = (om * Ljn_hat ** (1 - B) * (VARjn0 + VALjn0)).sum(axis=0) - Bnp
    rhs = alphas.reshape(J * N, order="F") * np.repeat(aux, J)
    X = np.linalg.solve(OM, rhs)
    return X.reshape(J, N, order="F")

def expenditure_fast(alphas, B, G, Dinp, om, Ljn_hat, Snp, VARjn0, VALjn0, io, x0=None, tol=1e-14, maxit=2000):
    """Same X as expenditurenew(), without forming OM = I - GP.
    X = rhs + GP X is iterated to a relative residual of `tol` (GP is a contraction: intermediate-input shares < 1).
        (GP X)[j,k] = sum_s G_j[k,s] * y[s,j],   y[s,j] = sum_n Dinp[(s,n),j] * X[s,n]
    Warm-started from the previous wage iteration's X (x0), which is why it is fast.  Unit-tested against the dense solve."""
    VARjnp = VARjn0 * om * Ljn_hat ** (1 - B)
    VARp = VARjnp.sum(axis=0); Chip = VARp.sum()
    Bnp = Snp[:, 0] - io[:, 0] * Chip + VARp
    D3 = Dinp.reshape(J, N, N)                                            # [s,n,j]
    G3 = G.reshape(N, J, J)                                               # [j,k,s]
    aux = (om * Ljn_hat ** (1 - B) * (VARjn0 + VALjn0)).sum(axis=0) - Bnp
    rhs = alphas * aux[None, :]                                           # (J,N) in [s,n] layout == reshape(alphas)(:).*kron(aux,ones(J,1))
    X = rhs.copy() if x0 is None else x0.copy()
    scale = np.abs(rhs).max()
    for it in range(maxit):
        y = np.einsum("snj,sn->sj", D3, X, optimize=True)                 # (J,N): [s,j]
        GPX = np.einsum("jks,sj->kj", G3, y, optimize=True)               # (J,N): [k,j]
        Xn = rhs + GPX
        if np.abs(Xn - X).max() <= tol * scale: X = Xn; break
        X = Xn
    return X

def GMCnew(Xp, Dinp, B, gamma, Ljn_hat, VARjn0, VALjn0):
    PQ = Xp.reshape(J * N)                                                # == reshape(Xp',1,JN)' in MATLAB: index n + N*j (sector-major)
    Exjnp = (Dinp * PQ[:, None]).reshape(J, N, N).sum(axis=1)
    aux4 = gamma * Exjnp
    omef0 = np.ones((J, N))
    omef0[:, :R] = aux4[:, :R] / ((Ljn_hat[:, :R] ** (1 - B[:, :R])) * (VARjn0[:, :R] + VALjn0[:, :R]))
    VAR, VAL = VARjn0.sum(axis=0), VALjn0.sum(axis=0); aux5 = aux4.sum(axis=0)
    omef0[:, R:] = (aux5[R:] / (VAR[R:] + VAL[R:]))[None, :]
    return omef0

def solvewnew(om, Ljn_hat, VARjn0, VALjn0, Din, Snp, kappa_hat, lambda_hat, alphas, io, T, B, G, gamma, tol=TOL, vfactor=VFACTOR, log=None,
              expenditure="direct", max_wage_iter=MAXIT):
    """expenditure: 'direct' = dense solve exactly as expenditurenew.m;  'fast' = warm-started structured solver (same X to ~1e-13)."""
    ommax, itw = 1.0, 1; t0 = time.perf_counter(); Xprev = None
    while itw <= max_wage_iter and ommax > tol:
        phat, c = P_h_om(om, kappa_hat, lambda_hat, T, G, gamma, Din, tol)
        Dinp = Dinprime(Din, kappa_hat, lambda_hat, c, phat, T, gamma)
        if expenditure == "fast":
            Xp = expenditure_fast(alphas, B, G, Dinp, om, Ljn_hat, Snp, VARjn0, VALjn0, io, x0=Xprev); Xprev = Xp
        else:
            Xp = expenditurenew(alphas, B, G, Dinp, om, Ljn_hat, Snp, VARjn0, VALjn0, io)
        omef0 = GMCnew(Xp, Dinp, B, gamma, Ljn_hat, VARjn0, VALjn0)
        ZW = om - omef0
        om1 = om * (1 + vfactor * ZW / om)
        om11 = om1.reshape(J * N, order="F"); om00 = om.reshape(J * N, order="F")
        omusa = om11[:J * R] - om00[:J * R]
        omrow = om1[0, R:N] - om[0, R:N]
        ommax = np.sum(np.abs(np.concatenate([omusa, omrow]) ** 2))
        om = om1; itw += 1
        if log and (itw % 25 == 0 or ommax <= tol): log(f"    wage iteration {itw-1}: sum sq step = {ommax:.3e}  ({time.perf_counter()-t0:.0f}s)")
    wf0 = np.zeros((J, N)); rf0 = np.zeros((J, N))
    wf0[:, :R] = om[:, :R] * Ljn_hat[:, :R] ** (-B[:, :R]); wf0[:, R:] = om[:, R:]
    rf0[:, :R] = wf0[:, :R] * Ljn_hat[:, :R]; rf0[:, R:] = om[:, R:]
    VARjnp = VARjn0 * om * Ljn_hat ** (1 - B)
    VALjnp = wf0 * Ljn_hat * VALjn0
    PQ = Xp.reshape(J * N)                                                # sector-major, as in GMCnew
    xbilatp = PQ[:, None] * Dinp
    Phat = np.prod(phat ** alphas, axis=0)[None, :]
    return dict(om=om, wf0=wf0, VARjnp=VARjnp, VALjnp=VALjnp, Phat=Phat, rf0=rf0, phat=phat, Dinp=Dinp, Xp=Xp, Snp=Snp, xbilatp=xbilatp, wage_iterations=itw - 1)

def run(log=print, expenditure="direct", max_wage_iter=MAXIT):
    """Base_year.m"""
    raw = load_raw(); d = build_data(raw)
    T = THETA_INV.copy()
    VAR, Bn = d["VAR"], d["Bn"]
    Chi = float(VAR.sum()); io = (VAR - Bn) / Chi; Sn = Bn - VAR + io * Chi
    kappa_hat = np.ones((J * N, N)); lambda_hat = np.ones((J, N)); Snp = 0 * Sn
    om = np.ones((J, N)); Ljn_hat = np.ones((J, N))
    t0 = time.perf_counter()
    s = solvewnew(om, Ljn_hat, d["VARjn0"], d["VALjn0"], d["Din"], Snp, kappa_hat, lambda_hat, d["alphas"], io, T, d["B"], d["G"], d["gamma"], log=log,
                  expenditure=expenditure, max_wage_iter=max_wage_iter)
    secs = time.perf_counter() - t0
    out = dict(raw); out.update(d)
    out.update(T=T[:, None], Chi=Chi, io=io, Sn=Sn, kappa_hat=kappa_hat, lambda_hat=lambda_hat, Ljn_hat=Ljn_hat, L_hat=np.ones((N, 1)),
               pf0=np.ones((J, N)), ommax=1.0, itw=1.0, J=J, JNT=JNT, JT=JT, R=R, C=C, N=N, maxit=float(MAXIT), tol=TOL, vfactor=VFACTOR)
    out.update({k: v for k, v in s.items() if k != "wage_iterations"})
    out.update(VALjn00=s["VALjnp"], VARjn00=s["VARjnp"], Sn00=s["Snp"], Din00=s["Dinp"], xbilat00=s["xbilatp"])
    out["Din"] = d["Din"]; out["Dinp"] = s["Dinp"]
    return out, dict(wage_iterations=s["wage_iterations"], seconds=secs)

if __name__ == "__main__":
    import sys
    o, info = run(); print(info)
