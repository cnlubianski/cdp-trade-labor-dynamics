"""Baseline economy with constant fundamentals (authors' Extensions/Constant_fundamentals/Baseline_economy_constant_fundamentals).

Port of Baseline_economy_constant_fundamentals.m.  The temporary equilibrium (solve_cf.m, P_h_om_cf.m, Dinprime_cf.m,
expenditure_cf.m, GMC_cf.m) has the same equations as the Base_Year solver (base_year.py) - with changes in labor allocations
Ljn_hat != 1 - and is reused from there.

One outer iteration of the authors' algorithm (Appendix 4, Part I):
   Yt  --(mu_t = rownorm(mu_{t-1} * Y_{t+1}^beta))-->  mu path --(L_{t+1} = mu_t' L_t)--> Ldyn
       --(temporary equilibrium at each t, sequentially, om = 1 as starting guess)--> pi_baseline, wages0, real wages
       --(Ynew_t = rw_t^(1/nu) * sum_j mu_{t-1}[i,j] Y_{t+1}[j]^beta)--> Ynew ;  Ymax = max |Ynew - Yt| ;  Yt <- (Ynew + Yt)/2
The migration path is streamed (the MATLAB keeps a 1150x1150x200 array = 2.1 GB): sum_j mu_{t-1}[i,j] Y_{t+1}[j]^beta is exactly the
row-normalisation denominator that produces mu_t, so only those denominators are kept.

What is NOT recoverable from the authors' saved file: the saved Hvectnoshock is Yt AFTER the last averaging step, whereas the saved
Ldyn / pi_baseline / wages0 were computed from Yt BEFORE it.  Hence
   * Ldyn recomputed from the saved Hvectnoshock agrees with the saved Ldyn only to the algorithm's tolerance (stage A);
   * the temporary equilibria are tested sharply by feeding the SAVED Ldyn in (stage B): same inputs, deterministic algorithm.
"""
import os, time
import numpy as np
import scipy.io as sio
from . import paths, base_year as by, compare
from .matio import MissingInput

J, R, C, N, TIME, BETA, NU = 22, 50, 37, 87, 200, 0.99, 5.3436
NJ1 = R * (J + 1)

def data_dir(): return paths.p("inputs", "baseline_const", "data")

def load_static():
    d = data_dir()
    for f in ("mu0.csv", "L0.csv", "Base_year.mat"):
        if not os.path.exists(os.path.join(d, f)): raise MissingInput(os.path.join(d, f), "input of Baseline_economy_constant_fundamentals.m")
    by_ = sio.loadmat(os.path.join(d, "Base_year.mat"))
    return dict(mu0=np.loadtxt(os.path.join(d, "mu0.csv"), delimiter=","), L0=np.loadtxt(os.path.join(d, "L0.csv"), delimiter=","), by=by_)

def ldyn_and_den(Yt, mu0, L0):
    """mu path streamed.  Returns Ldyn (J+1, R, TIME) and den (TIME, NJ1) with den[t] = sum_j mu_{t-1}[i,j] * Yt[j,t+1]^beta (t = 1..TIME-2)."""
    Ldyn = np.zeros((J + 1, R, TIME)); Ldyn[:, :, 0] = L0.reshape(J + 1, R, order="F")
    den = np.zeros((TIME, NJ1))
    num = mu0 * (Yt[:, 1] ** BETA)[None, :]
    d0 = num.sum(axis=1); mu = num / d0[:, None]                       # mu_1 (called mu0 in the paper)  == python mu[0]
    L = L0.copy()
    L = mu.T @ L; Ldyn[:, :, 1] = L.reshape(J + 1, R, order="F")        # Ldyn(:,:,2) = mu(:,:,1)' L0
    for t in range(1, TIME - 1):                                        # python mu[t] = rownorm(mu[t-1] * Yt[:,t+1]^beta)
        num = mu * (Yt[:, t + 1] ** BETA)[None, :]
        den[t] = num.sum(axis=1); mu = num / den[t][:, None]
        L = mu.T @ L; Ldyn[:, :, t + 1] = L.reshape(J + 1, R, order="F")   # Ldyn[t+1] = mu[t]' Ldyn[t]
    Ldyn[:, :, TIME - 1] = 0
    return Ldyn, den

def temporary_equilibria(Ldyn, S, log=None, t_max=None, expenditure="fast"):
    b = S["by"]; T = np.asarray(b["T"], float).ravel(); B = b["B"]; G = b["G"]; gamma = b["gamma"]; alphas = b["alphas"]; io = b["io"]
    VAL0, VAR0, pi = b["VALjn00"].copy(), b["VARjn00"].copy(), b["Din00"].copy()
    pi_b = np.zeros((J * N, N, TIME)); w0 = np.zeros((J, N, TIME)); Lh0 = np.zeros((J, N, TIME)); rwages = np.ones((J, N, TIME))
    pi_b[:, :, 0] = pi
    Ltemp = Ldyn[1:J + 1, :, :]; kappa = np.ones((J * N, N)); lam = np.ones((J, N)); Snp = np.zeros((N, 1)); iters = []
    t0 = time.perf_counter()
    for t in range(0, (TIME - 2) if t_max is None else t_max):          # MATLAB t = 1..time-2
        Lh = np.ones((J, N)); Lh[:, :R] = Ltemp[:, :, t + 1] / Ltemp[:, :, t]; Lh0[:, :, t + 1] = Lh
        s = by.solvewnew(np.ones((J, N)), Lh, VAR0, VAL0, pi, Snp, kappa, lam, alphas, io, T, B, G, gamma, expenditure=expenditure)
        VAL0, VAR0, pi = s["VALjnp"], s["VARjnp"], s["Dinp"]
        pi_b[:, :, t + 1] = pi; w0[:, :, t + 1] = s["wf0"]; rwages[:, :, t + 1] = s["wf0"] / s["Phat"]   # (J,N)/(1,N)
        iters.append(s["wage_iterations"])
        if log and (t + 1) % 25 == 0: log(f"    t = {t+1}/{TIME-2}  ({time.perf_counter()-t0:.0f}s, {np.mean(iters):.0f} wage iterations per t)")
    return dict(pi_baseline=pi_b, wages0=w0, Ljn_hat0=Lh0, realwages=rwages, wage_iterations=iters, seconds=time.perf_counter() - t0)

def value_update(realwages, den, Yt):
    """Steps 'Updating the time changes in the value functions' - returns Ynew and Ymax exactly as in the MATLAB (column 1 included)."""
    rwaux = np.ones((J + 1, N, TIME)); rwaux[1:, :, :] = realwages
    rw = (rwaux[:, :R, :] ** (1.0 / NU)).reshape(NJ1, TIME, order="F")
    Ynew = np.zeros((NJ1, TIME))
    Ynew[:, 1:TIME - 1] = (den * rw.T)[1:TIME - 1].T
    Ynew[:, TIME - 1] = 1.0
    Y = Yt.copy(); Y[:, TIME - 1] = 1.0
    Ymax = float(np.max(np.abs(Ynew - Y)))
    return Ynew, Ymax
