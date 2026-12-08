"""Stage `base_year`: README section 2 - recompute the year-2000 initial allocations from the raw data and compare with the
authors' saved Base_year.mat.

  always runs (seconds):
    BY/data       every variable produced by data.m / Base_year.m before the solve vs. the saved workspace
    BY/residual   the authors' SAVED equilibrium factor prices are a fixed point of OUR port of the equations, to the algorithm's own
                  stopping tolerance (one solvewnew iteration started at the saved om must move it by no more than tol)
    BY/copies     Base_year.mat copies used by Examples 2 and 3 are the same economy (rounding-level differences only)
  BY/solve      faithful re-solve of the whole fixed point from om = 1 (3 s) and comparison of every solved variable
    (om, wf0, rf0, phat, Phat, Dinp, Xp, xbilatp, VARjnp, VALjnp and the stored initial allocations *00)
  --full: the same re-solve with the dense linear solve of expenditurenew.m (about 35 s), compared with the structured solver (BY/solve/dense_vs_fast)
"""
import os, sys, json, time
import numpy as np
import scipy.io as sio
from . import paths, base_year as by, compare

TOL_DATA = 1e-12          # relative to the variable's largest entry: pure arithmetic, same operations in the same order
TOL_SOLVE = 1e-8          # solved variables: same deterministic iteration, so only rounding is expected (see README)
SOLVED = ["om", "wf0", "rf0", "phat", "Phat", "Dinp", "Xp", "xbilatp", "VARjnp", "VALjnp", "VARjn00", "VALjn00", "Din00", "xbilat00"]
RAW = ["B_usa", "B_row", "IO_data", "GO", "xbilat"]
DATA = ["B", "gamma", "G", "Din", "VALjn0", "VARjn0", "alphas", "VAR", "Bn", "Chi", "io", "Sn", "T"]
SCALARS = dict(J=by.J, JNT=by.JNT, JT=by.JT, R=by.R, C=by.C, N=by.N, vfactor=by.VFACTOR, tol=by.TOL)
ZERO_BY_CONSTRUCTION = {"Sn", "Sn00", "Snp"}       # Sn = Bn - VAR + io*Chi is identically 0 when io = (VAR-Bn)/Chi: both sides are rounding noise

def ref_path(): return paths.p("inputs", "base_year", "data", "Base_year.mat")

def _scale(k, b, ref):
    return float(np.abs(ref["VAR"]).max()) if k in ZERO_BY_CONSTRUCTION else float(np.abs(b[np.isfinite(b)]).max() or 1.0)

def _cmp(id_, k, a, ref, tol, what, kind="data"):
    a = np.asarray(a, float); b = np.asarray(ref[k], float)
    if a.shape != b.shape and a.size == b.size == 1: a = a.reshape(b.shape)
    if a.shape != b.shape:
        return compare._row(id_, kind, f"{what}: {k}", None, None, tol, status="FAIL", note=f"shape {a.shape} vs {b.shape}")
    nan_mis = int((np.isnan(a) != np.isnan(b)).sum()); m = np.isfinite(a) & np.isfinite(b)
    d = float(np.abs(a[m] - b[m]).max()) if m.any() else 0.0; rel = d / _scale(k, b, ref)
    ok = rel <= tol and nan_mis == 0
    return compare._row(id_, kind, f"{what}: {k} {tuple(b.shape)}  (max |diff| relative to largest entry)", rel, 0.0, tol,
                        status="PASS" if ok else "FAIL", note=(f"max |diff| = {d:.2e}" + (f"; {nan_mis} NaN-pattern mismatches" if nan_mis else "")))

def stage_data(ref):
    raw = by.load_raw(); d = by.build_data(raw)
    VAR, Bn = d["VAR"], d["Bn"]; Chi = float(VAR.sum()); io = (VAR - Bn) / Chi; Sn = Bn - VAR + io * Chi
    ours = dict(raw); ours.update(d); ours.update(Chi=Chi, io=io, Sn=Sn, T=by.THETA_INV[:, None])
    rows = [_cmp(f"BY/raw/{k}", k, ours[k], ref, 0.0, "raw file as read by importdata", kind="raw") for k in RAW]
    rows += [_cmp(f"BY/data/{k}", k, ours[k], ref, TOL_DATA, "data.m / Base_year.m", kind="data") for k in DATA]
    rows += [compare._row(f"BY/const/{k}", "setting", f"Base_year.m constant {k}", float(v), float(np.asarray(ref[k]).ravel()[0]), 0.0,
                          status="PASS" if float(v) == float(np.asarray(ref[k]).ravel()[0]) else "FAIL") for k, v in SCALARS.items()]
    return ours, rows

def stage_residual(ref):
    """one solvewnew iteration started at the authors' saved om"""
    raw = by.load_raw(); d = by.build_data(raw); T = by.THETA_INV
    VAR, Bn = d["VAR"], d["Bn"]; Chi = float(VAR.sum()); io = (VAR - Bn) / Chi
    om = np.asarray(ref["om"], float); L = np.ones((by.J, by.N)); kappa = np.ones((by.J * by.N, by.N)); lam = np.ones((by.J, by.N))
    Snp = np.zeros((by.N, 1))
    s = by.solvewnew(om, L, d["VARjn0"], d["VALjn0"], d["Din"], Snp, kappa, lam, d["alphas"], io, T, d["B"], d["G"], d["gamma"],
                     expenditure="direct", max_wage_iter=1)
    step = s["om"] - om
    ommax = float(np.sum(np.concatenate([step[:, :by.R].reshape(-1, order="F"), step[0, by.R:]]) ** 2))
    zw = np.abs(step / by.VFACTOR / om).max()
    rows = [compare._row("BY/residual", "solver", "sum of squared factor-price steps of ONE iteration started at the authors' saved om "
                         "(the algorithm stops when this is <= tol)", ommax, 0.0, by.TOL, status="PASS" if ommax <= by.TOL else "FAIL",
                         note=f"max relative excess demand |om - omef0|/om = {zw:.1e}; saved allocations are a fixed point of our equations to the authors' own tolerance")]
    return rows, ommax

def stage_copies(ref):
    rows = []
    for ex in ("ex2", "ex3"):
        p = paths.p("inputs", ex, "data", "Base_year.mat")
        if not os.path.exists(p): continue
        m = sio.loadmat(p); worst, wk = 0.0, ""
        for k in m:
            if k.startswith("__") or k not in ref: continue
            a, b = np.asarray(m[k], float), np.asarray(ref[k], float)
            if a.shape != b.shape: worst, wk = 1.0, k + " (shape)"; break
            r = float(np.abs(a - b).max() / max(np.abs(b).max(), 1e-300)) if k not in ZERO_BY_CONSTRUCTION else 0.0
            if r > worst: worst, wk = r, k
        rows.append(compare._row(f"BY/copy/{ex}", "check", f"inputs/{ex}/data/Base_year.mat ({len(m)-3} variables) vs full workspace: worst variable {wk}",
                                 worst, 0.0, 1e-12, status="PASS" if worst <= 1e-12 else "FAIL",
                                 note="equal up to floating-point rounding" if worst > 0 else "bit-identical"))
    return rows

def stage_solve(ref, expenditure="fast", log=print):
    t0 = time.perf_counter()
    out, info = by.run(log=log, expenditure=expenditure)
    rows = [_cmp(f"BY/solve/{k}", k, out[k], ref, TOL_SOLVE, "re-solved from om = 1", kind="solver") for k in SOLVED]
    rows.append(compare._row("BY/solve/iterations", "solver", "wage iterations until the authors' stopping rule is met", float(info["wage_iterations"]), None, None,
                             status="INFO", note=f"{info['seconds']:.0f}s with expenditure='{expenditure}'; the saved workspace does not record the count"))
    return out, rows, info

def save_regenerated(out, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    keep = {k: np.asarray(v, float) for k, v in out.items() if isinstance(v, (np.ndarray, float, int))}
    sio.savemat(path, keep)

def stage_dense(ref, fast_out, log=print):
    """re-solve with the dense solve (the literal counterpart of inv(OM)* in expenditurenew.m) and compare with the structured solver"""
    out, info = by.run(log=log, expenditure="direct")
    worst = max(float(np.abs(np.asarray(out[k], float) - np.asarray(fast_out[k], float)).max() / np.abs(np.asarray(fast_out[k], float)).max()) for k in SOLVED)
    rows = [compare._row("BY/solve/dense_vs_fast", "solver", "dense-solve re-solve vs structured-solver re-solve: worst relative difference over all solved variables",
                         worst, 0.0, TOL_SOLVE, status="PASS" if worst <= TOL_SOLVE else "FAIL",
                         note=f"{info['wage_iterations']} wage iterations, {info['seconds']:.0f}s with the dense solve")]
    rows += [_cmp(f"BY/solve_dense/{k}", k, out[k], ref, TOL_SOLVE, "re-solved from om = 1 with the dense solve", kind="solver") for k in ("om", "Dinp", "Xp")]
    return rows

def main(out_root, full=False, log=print):
    """full=True additionally re-solves with the dense linear solve (about 35 s)"""
    ref_p = ref_path()
    if not os.path.exists(ref_p):
        from .matio import MissingInput
        raise MissingInput(ref_p, "authors' saved Base_year.mat")
    ref = sio.loadmat(ref_p)
    st = dict(example="base_year", status="RAN", notes=[], comparison=[], missing=[])
    from .matio import MissingInput
    try:
        ours, rows = stage_data(ref); st["comparison"] += rows
    except MissingInput as e:                                # missing raw file -> NOT_RUN with the file name, never a crash
        st.update(status="NOT_RUN", missing=[str(e)]); _dump(st, out_root); return st
    r, ommax = stage_residual(ref); st["comparison"] += r; st["comparison"] += stage_copies(ref)
    out, rows, info = stage_solve(ref, log=log)
    st["comparison"] += rows; st["wage_iterations"] = info["wage_iterations"]
    save_regenerated(out, os.path.join(out_root, "base_year", "Base_year_regenerated.mat"))
    if full: st["comparison"] += stage_dense(ref, out, log=log)
    else: st["notes"].append("dense-solve cross-check not run (use run_all.sh --full)")
    _dump(st, out_root)
    return st

def _dump(st, out_root):
    os.makedirs(os.path.join(out_root, "status"), exist_ok=True)
    json.dump(st, open(os.path.join(out_root, "status", "base_year.json"), "w"), indent=1, default=str)

if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(paths.ROOT, "outputs")
    s = main(out, full="--full" in sys.argv, log=lambda m: None)
    for r in s["comparison"]: print(f"{r['status']:5s} {r['id']:22s} {r['what'][:90]}  {r.get('ours')}")
