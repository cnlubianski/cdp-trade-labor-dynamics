"""Time-varying-fundamentals baseline employment path (Example 1.2 / baseline of Example 3), rebuilt from the authors' construction files.

The authors' Baseline_economy.mat (693 MB) is produced by Step_4_Baseline.m, which stacks
   t = 1..28   series_mu(:,:,t) = series_mu_adj(:,:,t)                  (mu.mat: observed 2000-2007 mobility)
   t = 29..    series_mu(:,:,t) = mu(:,:,t-28)                          (Baseline_economy_2007_forward.mat, produced by Step_3)
and Example_1_time_varying_fundamentals.m only uses  Ldyn(:,:,t+1) = series_mu(:,:,t)' * Ldyn(:,:,t)  from L0_initial.
Step_3 builds its mu path from the value path Hvectnoshock (Baseline_2007.mat) with exactly the recursion of the constant-fundamentals
baseline (baseline_const.ldyn_and_den), starting from mu0 = series_mu_adj(:,:,28) and L0 = the employment after 28 quarters.
So Ldyn is available from mu.mat + Baseline_2007.mat without the two largest files.

Accuracy: the saved Hvectnoshock is Yt AFTER the last averaging step while the saved mu used Yt BEFORE it, so the rebuilt Ldyn agrees
with the one from Baseline_economy.mat to the algorithm's own tolerance (1e-3 on Y; 2.3e-4 of the largest entry for the constant-fundamentals
baseline, where both are available) - not bit for bit.  When Baseline_economy.mat itself is present it is used instead (run_example).
"""
import os
import numpy as np
import scipy.io as sio
from . import paths, baseline_const as bc
from .matio import MissingInput, require

def files():
    d = paths.p("inputs", "ex1_tv", "data")
    return dict(mu=paths.env_path("CDP_TV_MU", "inputs/ex1_tv/data/mu.mat"),
                b2007=paths.env_path("CDP_TV_BASELINE2007", "inputs/ex1_tv/data/Baseline_2007.mat"))

def available():
    f = files(); return all(os.path.exists(v) for v in f.values())

def rebuild_Ldyn(T=200):
    f = files()
    require(f["mu"], "mu.mat: observed 2000-2007 mobility flows (series_mu_adj, L0_initial); input of Step_2/3/4")
    require(f["b2007"], "Baseline_2007.mat: value path Hvectnoshock of the 2007-forward baseline (Step_3 output)")
    m = sio.loadmat(f["mu"], variable_names=["series_mu_adj", "L0_initial"])
    adj, L = m["series_mu_adj"], m["L0_initial"].ravel().astype(float)
    H = sio.loadmat(f["b2007"], variable_names=["Hvectnoshock"])["Hvectnoshock"]
    Ltv = np.zeros((23, 50, T)); Ltv[:, :, 0] = L.reshape(23, 50, order="F")
    for k in range(adj.shape[2]):                                            # 2000-2007, 28 quarters (Step_2: Ldyn from series_mu)
        L = adj[:, :, k].T @ L; Ltv[:, :, k + 1] = L.reshape(23, 50, order="F")
    L3, _ = bc.ldyn_and_den(H, adj[:, :, 27], L)                              # Step_3: 2007 forward, mu0 = series_mu_adj(:,:,28)
    n = T - 1 - 28                                                          # slices 29..T-1 (1-based) come from Step 3, slice T is zero
    Ltv[:, :, 28:T - 1] = L3[:, :, :n]
    Ltv[:, :, T - 1] = 0
    return Ltv, dict(junction=float(np.abs(L3[:, :, 0] - Ltv[:, :, 28]).max()), total=float(np.ptp(Ltv[:, :, :T - 1].sum(axis=(0, 1)))))
