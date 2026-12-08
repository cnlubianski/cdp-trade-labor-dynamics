"""Four-sector reduced package (CDP_codes_four_sectors.zip): reproducibility stage.

  * extracts the authors' zip (hash recorded in inputs/MANIFEST.csv) into outputs/work/,
  * rebuilds the constant-fundamentals employment path L_t from the authors' saved value path
    Hvectnoshock.mat (mu_t = row-normalised mu_{t-1} * H_{t+1}^beta ;  L_{t+1} = mu_t' L_t),
  * [--full] re-solves the whole baseline fixed point with our NumPy port and compares with the saved path,
  * writes four-sector analogues of Fig. S.2 / S.4 / S.7 and a comparison with the authors' 22-sector Figure S.2.
This package is a REDUCED model (4 sectors, no non-employment); matching S.2 is NOT expected (see README).
"""
import json, os, sys, time, zipfile
import numpy as np
import scipy.io as sio
from . import paths, plotting, labels, compare

BETA = 0.99
SECT4 = ["Manufacturing", "W & Retail", "Construction", "Services"]   # order of L0 rows (checked against S.2 start shares)

def extract(work):
    z = paths.FOURSECTOR_ZIP()
    if not os.path.exists(z):
        from .matio import MissingInput
        raise MissingInput(z, "four-sector package zip missing")
    os.makedirs(work, exist_ok=True)
    with zipfile.ZipFile(z) as zf: zf.extractall(work)
    for root, _, files in os.walk(work):
        if "Base_year_four_sectors.mat" in files: return root
    raise RuntimeError("Base_year_four_sectors.mat not found in zip")

def path_from_H(D, T=200):
    os.environ["CDP_DIR"] = D
    from . import fs_port as P
    P.D = D.rstrip("/") + "/"
    b = P.load_base(); J, R = 4, 50; JR = J * R
    H = sio.loadmat(os.path.join(D, "Hvectnoshock.mat"))["Ynew"].astype(float)
    mu = np.zeros((T, JR, JR)); mu[0] = P.normalize_rows(b["mu0"] * H[:, 1][None, :] ** BETA)
    for t in range(1, T - 1): mu[t] = P.normalize_rows(mu[t - 1] * H[:, t + 1][None, :] ** BETA)
    L = np.zeros((J, R, T)); L[:, :, 0] = b["L0"]
    for t in range(1, T - 1):
        L[:, :, t] = (mu[t - 1].T @ L[:, :, t - 1].reshape(JR, order="F")).reshape(J, R, order="F")
    return L, b, H

def run(out_root, log=print):
    work = os.path.join(out_root, "work", "four_sector"); status = dict(example="four_sector", figures=[], notes=[])
    D = extract(work); log(f"extracted four-sector package to {D}")
    L, b, H = path_from_H(D)
    T = 199
    emp = L[:, :, :T]; sh = emp / emp.sum(axis=(0, 1))
    agg = {SECT4[j]: 100 * sh[j].sum(axis=0) for j in range(4)}
    figdir = os.path.join(out_root, "figures", "four_sector"); tabdir = os.path.join(out_root, "tables"); os.makedirs(tabdir, exist_ok=True)
    # table of the aggregate paths
    np.savetxt(os.path.join(tabdir, "four_sector_shares.csv"), np.column_stack([np.arange(1, T + 1)] + [agg[k] for k in SECT4]),
               delimiter=",", header="quarter," + ",".join(SECT4), comments="")
    series = {"baseline": {"Manufacturing": agg["Manufacturing"][:62], "Services": agg["Services"][:62],
                           "W & Retail": agg["W & Retail"][:62], "Construction": agg["Construction"][:62]}}
    files = plotting.plot_lines4(os.path.join(figdir, "Figure_S2_four_sector_analog"), "single", series, "ex1_const", limits=None,
                                 ref=compare.load_ref(2), title="FOUR-SECTOR REDUCED PACKAGE (green) vs authors' 22-sector Fig. S.2 (dotted): not expected to match")
    status["figures"].append(dict(fig="S.2-analog", status="RAN", files=files))
    # comparison with the authors' Figure S.2 (INFO only: different model size)
    rows = compare.compare_lines(2, series)
    for r in rows: r["status"] = "INFO"; r["note"] = "reduced 4-sector model vs 22-sector paper; reported, not pass/fail"
    ss = {k: agg[k][198] - agg[k][0] for k in SECT4}
    status["four_sector_change_pp"] = ss
    status["start_shares_pct"] = {k: float(agg[k][0]) for k in SECT4}
    status["comparison"] = rows
    os.makedirs(os.path.join(out_root, "status"), exist_ok=True)
    json.dump(status, open(os.path.join(out_root, "status", "four_sector.json"), "w"), indent=1, default=str)
    return status

def run_full_resolve(out_root, log=print):
    """Re-solve the complete baseline fixed point (200 periods x 4 sectors x 50 states + 37 countries) with the NumPy port and
    compare with the authors' saved value path.  Slow (minutes); results go to outputs/status/four_sector_full_resolve.json."""
    work = os.path.join(out_root, "work", "four_sector"); D = extract(work)
    L, b, H = path_from_H(D)
    from . import fs_port as P
    os.makedirs(os.path.join(out_root, "logs"), exist_ok=True)
    logf = os.path.join(out_root, "logs", "four_sector_baseline_iterations.jsonl")
    if os.path.exists(logf): os.remove(logf)
    t0 = time.perf_counter(); Ynew, hist = P.baseline(logf=logf); dt = time.perf_counter() - t0
    diff = float(np.max(np.abs(Ynew - H)))
    row = compare._row("4S/resolve", "solver", "max |our re-solved value path - authors' Hvectnoshock|", diff, 0.0, 1e-3,
                       note=f"{len(hist)} outer iterations, {dt:.0f}s; tolerance = the algorithm's own 1e-3 stopping rule")
    res = dict(example="four_sector_full_resolve", max_abs_diff_vs_authors_Hvect=diff, outer_iterations=len(hist), seconds=dt,
               finished=time.strftime("%Y-%m-%d %H:%M:%S"), comparison=[row])
    os.makedirs(os.path.join(out_root, "status"), exist_ok=True)
    json.dump(res, open(os.path.join(out_root, "status", "four_sector_full_resolve.json"), "w"), indent=1)
    return res

if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(paths.ROOT, "outputs")
    if "--full" in sys.argv: print(json.dumps(run_full_resolve(out), indent=1, default=str))
    else: print(json.dumps({k: v for k, v in run(out).items() if k != "comparison"}, indent=1, default=str))
