"""Port of CDP_counterfactual_four_sectors.m (shock block is commented out in the shipped script,
so lambdas = ones: a 'no-shock counterfactual')."""
import time, json, numpy as np, scipy.io as sio
from . import fs_port as P

def counterfactual(Time=200, betha=0.99, toldyn=1e-3, tol=1e-7, vfactor=-0.05, nu=5.3436, max_outer=50):
    base = P.load_base()
    J, N, R = 4, 87, 50; JR = J*R
    mu0, L0 = base["mu0"], base["L0"]
    Hn = sio.loadmat(P.D+"Hvectnoshock.mat")["Ynew"].astype(float)   # baseline Ys
    Hvect = Hn.copy()
    # baseline mu1 (mu00)
    mu00 = P.normalize_rows(mu0 * Hn[:, 1][None, :]**betha)
    Ymax, it, hist = 1.0, 1, []
    while Ymax > toldyn and it <= max_outer:
        t0 = time.perf_counter(); c0 = (P.Counter.wage_iters, P.Counter.price_iters, P.Counter.solves)
        mu = np.zeros((Time, JR, JR))
        mu[0] = mu00 * Hvect[:, 1][None, :]**betha / Hn[:, 1][None, :]**betha          # mu0_tilde
        for t in range(1, Time-1):
            mu[t] = P.normalize_rows(mu[t-1] * Hvect[:, t+1][None, :]**betha)
        Ldyn = np.zeros((J, R, Time)); Ldyn[:, :, 0] = L0
        Ldyn[:, :, 1] = (mu00.T @ L0.reshape(JR, order="F")).reshape(J, R, order="F")  # uses baseline mu00
        for t in range(2, Time):
            Ldyn[:, :, t] = (mu[t-1].T @ Ldyn[:, :, t-1].reshape(JR, order="F")).reshape(J, R, order="F")
        Ldyn[:, :, Time-1] = 0
        t1 = time.perf_counter()
        realwages = P.temporary_equilibria(base, Ldyn, Time, J, R, N, tol, vfactor)
        t2 = time.perf_counter()
        rw_aux = (realwages[:, :R, :]**(1.0/nu)).reshape(JR, Time, order="F")
        # period-2 Y (value-function check block)
        Y0h = Hvect[:, 1]
        mu0t = mu00 * Y0h[None, :]**betha / Hn[:, 1][None, :]**betha
        num1 = mu0 * Y0h[None, :]**betha
        with np.errstate(divide="ignore", invalid="ignore"):
            den1 = (mu0 * mu00 / mu0t) * Y0h[None, :]**betha
        den1 = np.nan_to_num(den1, nan=0.0)
        mu0t = num1 / den1.sum(axis=1, keepdims=True)
        Y = np.zeros((JR, Time))
        Y[:, 1] = (mu0t * Hvect[:, 2][None, :]**betha).sum(axis=1) * rw_aux[:, 1]
        for t in range(2, Time-1):
            Y[:, t] = (mu[t-1] * rw_aux[:, t][:, None] * Hvect[:, t+1][None, :]**betha).sum(axis=1)
        Y[:, Time-1] = 1
        Ynew = Y.copy(); Hvect[:, Time-1] = 1
        Ymax = np.max(np.abs(Y - Hvect))
        Hvect = 0.5*Ynew + 0.5*Hvect
        t3 = time.perf_counter()
        rec = dict(outer=it, Ymax=float(Ymax), sec_total=t3-t0, sec_temp_eq=t2-t1,
                   wage_iters=P.Counter.wage_iters-c0[0], price_iters=P.Counter.price_iters-c0[1], solves=P.Counter.solves-c0[2])
        hist.append(rec); print(json.dumps(rec), flush=True); it += 1
    return Ynew, Hn, hist

if __name__ == "__main__":
    Ynew, Hn, hist = counterfactual()
    print("max |Ynew_cf - Ynew_baseline| =", np.abs(Ynew-Hn).max())
