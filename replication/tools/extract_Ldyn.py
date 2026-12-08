#!/usr/bin/env python3
"""Exact employment path of the time-varying baseline from the authors' Baseline_economy.mat (693 MB, MATLAB v7.3).

Usage: python3 tools/extract_Ldyn.py <Baseline_economy.mat | folder with Baseline_economy.part1..N>  [output.mat]
Applies the loop of Example_1_time_varying_fundamentals.m (Ldyn(:,:,t+1) = series_mu(:,:,t)' * Ldyn(:,:,t), column-major stacking), reading
series_mu one quarter at a time (the cube is 1150x1150x220), and writes Ldyn + L0_initial to inputs/ex1_tv/data/Baseline_economy_Ldyn.mat
(about 2 MB).  Takes about 8 minutes.  The pieces are produced on Windows by split_baseline.ps1; they are simply concatenated here.
"""
import glob, os, shutil, sys, tempfile
import numpy as np, scipy.io as sio
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from cdp import hdf5_lite as h

src = sys.argv[1]; out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "inputs", "ex1_tv", "data", "Baseline_economy_Ldyn.mat")
tmp = None
if os.path.isdir(src):
    parts = sorted(glob.glob(os.path.join(src, "Baseline_economy.part*")), key=lambda p: int(p.rsplit("part", 1)[1]))
    tmp = tempfile.mkdtemp(); joined = os.path.join(tmp, "Baseline_economy.mat")
    with open(joined, "wb") as w:
        for p in parts:
            with open(p, "rb") as r: shutil.copyfileobj(r, w, 1 << 24)
    src = joined
with h.File(src) as F:
    L = F.read("L0_initial").ravel(); L0 = L.copy().reshape(1150, 1)
    Ld = np.zeros((23, 50, 200)); Ld[:, :, 0] = L.reshape(23, 50, order="F")
    for t in range(199):
        mu = F.read("series_mu", last=slice(t, t + 1))[:, :, 0]
        L = mu.T @ L; Ld[:, :, t + 1] = L.reshape(23, 50, order="F")
Ld[:, :, 199] = 0
tot = Ld[:, :, :199].sum(axis=(0, 1)); print(f"population over 199 quarters: min {tot.min():.15f} max {tot.max():.15f}")
sio.savemat(out, {"Ldyn": Ld, "L0_initial": L0}, format="5"); print("wrote", out)
if tmp: shutil.rmtree(tmp)
