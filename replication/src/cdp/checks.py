"""Input-integrity and internal-consistency checks that need no baseline file (so they run today)."""
import os
import numpy as np
import scipy.io as sio
from . import paths, matio

def _r(id_, what, ok, detail): return dict(id=id_, kind="check", what=what, ours=None, reference=None, abs_diff=None, tol=None,
                                          status="PASS" if ok else "FAIL", note=detail)

def run():
    rows = []
    d2 = paths.p("inputs", "ex2", "data")
    mu0 = np.loadtxt(os.path.join(d2, "mu0.csv"), delimiter=","); L0 = np.loadtxt(os.path.join(d2, "L0.csv"), delimiter=",")
    rs = mu0.sum(axis=1)
    rows.append(_r("C1", "mu0.csv is 1150x1150 and row-stochastic", mu0.shape == (1150, 1150) and np.abs(rs - 1).max() < 1e-8, f"shape {mu0.shape}, max|rowsum-1|={np.abs(rs-1).max():.2e}"))
    rows.append(_r("C2", "L0.csv has 1150 entries summing to 1", L0.shape == (1150,) and abs(L0.sum() - 1) < 1e-8, f"sum={L0.sum():.10f}"))
    # Base year: same in Example 2 and Example 3 packages (round-off only)
    a = sio.loadmat(paths.p("inputs", "ex2", "data", "Base_year.mat")); b = sio.loadmat(paths.p("inputs", "ex3", "data", "Base_year.mat"))
    keys = [k for k in a if not k.startswith("__") and k in b]
    worst = max(float(np.max(np.abs(a[k].astype(float) - b[k].astype(float)))) / max(1.0, float(np.max(np.abs(a[k].astype(float))))) for k in keys)
    rows.append(_r("C3", f"Base_year.mat identical across Example 2 and 3 ({len(keys)} shared variables)", worst < 1e-12, f"max relative difference {worst:.2e}"))
    by = a
    shp_ok = by["gamma"].shape == (22, 87) and by["G"].shape == (1914, 22) and by["Din00"].shape == (1914, 87)
    rows.append(_r("C4", "Base_year dimensions: 22 sectors x 87 regions (50 states + 37 others)", shp_ok and int(by["N"].item()) == 87 and int(by["R"].item()) == 50 and int(by["J"].item()) == 22, "J,N,R = %d,%d,%d" % (by["J"].item(), by["N"].item(), by["R"].item())))
    rows.append(_r("C5", "Din00 are trade shares: for each (sector, importer) row, shares over the 87 exporters sum to 1", np.abs(by["Din00"].reshape(22, 87, 87).sum(axis=2) - 1).max() < 1e-6, f"max|sum-1|={np.abs(by['Din00'].reshape(22,87,87).sum(axis=2)-1).max():.2e}"))
    # Example-2 saved counterfactual path
    cf = paths.EX2_CF()
    try:
        m = matio.load_mat(cf, ["Ldyn", "V"]); Lc = np.asarray(m["Ldyn"], float); V = np.asarray(m["V"], float)
        rows.append(_r("C6", "Example-2 saved Ldyn is (23,50,200) with last period zeroed (authors' sentinel)", Lc.shape == (23, 50, 200) and np.all(Lc[:, :, 199] == 0), f"shape {Lc.shape}"))
        L0m = L0.reshape(23, 50, order="F")
        rows.append(_r("C7", "Example-2 Ldyn(:,:,1) equals L0.csv reshaped column-major", np.abs(Lc[:, :, 0] - L0m).max() < 1e-9, f"max diff {np.abs(Lc[:,:,0]-L0m).max():.2e}"))
        tot = Lc[:, :, :199].sum(axis=(0, 1))
        rows.append(_r("C8", "Example-2 total (employment+non-employment) is conserved over 199 periods (mu row-stochastic)", np.abs(tot - 1).max() < 1e-6, f"max|total-1|={np.abs(tot-1).max():.2e}"))
        rows.append(_r("C9", "Example-2 saved V (1150x200): terminal value equals 1 (u_T=1) and all finite/positive", V.shape == (1150, 200) and np.allclose(V[:, 199], 1) and np.all(np.isfinite(V)) and V.min() > 0, f"V range [{V.min():.4f},{V.max():.4f}]"))
        # V is a convergence object: value-in-differences must approach 1 at the end of the horizon
        rows.append(_r("C10", "Example-2 V converges to 1 toward the horizon (max|V-1| over last 10 periods < 1e-3)", np.abs(V[:, 189:199] - 1).max() < 1e-3, f"max|V-1|={np.abs(V[:,189:199]-1).max():.2e}"))
    except matio.MissingInput as e:
        rows.append(dict(_r("C6", "Example-2 saved counterfactual", False, str(e)), status="NOT_RUN"))
    return rows
