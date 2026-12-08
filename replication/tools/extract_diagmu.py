#!/usr/bin/env python3
"""Diagonal of the baseline migration matrices, diag(series_mu(:,:,t)) for t = 1..199 (1150 numbers per quarter), from the authors'
Baseline_economy.mat (693 MB, MATLAB v7.3).  This is all that Welfare_effects.m and Adjustment_costs.m use from the baseline
(`diag_mu = reshape(diag(munoshock(:,:,t)), J+1, N)'`).  Usage: python3 tools/extract_diagmu.py <Baseline_economy.mat | folder of parts> [out.mat]; ~8 minutes."""
import glob, os, shutil, sys, tempfile
import numpy as np, scipy.io as sio
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from cdp import hdf5_lite as h
src = sys.argv[1]; out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "inputs", "main", "data", "Baseline_economy_diagmu.mat")
tmp = None
if os.path.isdir(src):
    parts = sorted(glob.glob(os.path.join(src, "Baseline_economy.part*")), key=lambda p: int(p.rsplit("part", 1)[1]))
    tmp = tempfile.mkdtemp(); joined = os.path.join(tmp, "Baseline_economy.mat")
    with open(joined, "wb") as w:
        for p in parts:
            with open(p, "rb") as r: shutil.copyfileobj(r, w, 1 << 24)
    src = joined
D = np.zeros((1150, 199))
with h.File(src) as F:
    for t in range(199):
        D[:, t] = np.diag(F.read("series_mu", last=slice(t, t + 1))[:, :, 0])
sio.savemat(out, {"diag_mu_baseline": D}, format="5"); print("wrote", out, D.shape, D.min(), D.max())
if tmp: shutil.rmtree(tmp)
