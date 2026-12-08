"""Stage `baseline_const`: re-derive the constant-fundamentals baseline economy (inputs of Ex 1.1 and Ex 2) and compare with the authors' saved
Baseline_economy_constant_fundamentals.mat (Hvectnoshock, Ldyn, Ljn_hat0, pi_baseline, wages0).

 always (seconds)
   BC/saved/*   internal consistency of the saved file (population conserved, Ljn_hat0 = ratio of saved Ldyn, last slots zero)
   BC/A/Ldyn    Ldyn rebuilt from the saved value path Hvectnoshock.  The saved Hvectnoshock is Yt AFTER the last averaging step while the
                saved Ldyn was computed from Yt BEFORE it, so agreement is expected only to the algorithm's own tolerance (1e-3).
 --full (about 4 minutes on two cores; one worker per pass)
   B  (sharp)   the 198 temporary equilibria with the SAVED Ldyn as input -> pi_baseline, wages0, Ljn_hat0 vs saved; same inputs and a
                deterministic algorithm, so agreement to rounding is expected.  Then the value update gives Ymax for one more outer iteration.
   C  (literal) one complete outer iteration of the authors' algorithm started at the saved Hvectnoshock (the authors state that the
                algorithm "converges in one iteration" from it): Ymax <= 1e-3 and everything within the algorithm's tolerance.
"""
import os, sys, json, time
import numpy as np
import scipy.io as sio
from . import paths, baseline_const as bc, compare
from .matio import MissingInput

TOL_ALG = 1e-3            # the authors' stopping tolerance on Y (toldyn)
TOL_SHARP = 1e-10         # rounding-level agreement (observed ~1e-14)
_G = {}

def _row(id_, what, val, tol, note="", kind="solver"):
    return compare._row(id_, kind, what, None if val is None else float(val), 0.0, tol, status=None if val is None else ("PASS" if val <= tol else "FAIL"), note=note)

def _rel(a, b): return float(np.abs(a - b).max() / np.abs(b).max())

def _pass_B(_):
    te = bc.temporary_equilibria(_G["Ldyn_saved"], _G["S"])
    return te

def _pass_C(_):
    Ld, den = bc.ldyn_and_den(_G["H"], _G["S"]["mu0"], _G["S"]["L0"])
    te = bc.temporary_equilibria(Ld, _G["S"]); te["den"] = den; te["Ldyn"] = Ld
    return te

def run_passes(parallel=True):
    import multiprocessing as mp
    jobs = (_pass_B, _pass_C)
    if parallel:
        try:
            ctx = mp.get_context("fork")
            with ctx.Pool(2) as pool: return pool.map(lambda_call, [0, 1])
        except (ValueError, OSError):
            pass
    return [f(None) for f in jobs]

def lambda_call(i): return (_pass_B, _pass_C)[i](None)

def main(out_root, full=False, log=print):
    f = paths.BASELINE_CONST()
    st = dict(example="baseline_const", status="RAN", notes=[], comparison=[], missing=[])
    try:
        S = bc.load_static()
        from .matio import require
        require(f, "authors' saved baseline (Hvectnoshock, Ldyn, pi_baseline, wages0, Ljn_hat0)")
    except MissingInput as e:
        st.update(status="NOT_RUN", missing=[str(e)]); _dump(st, out_root); return st
    sv = sio.loadmat(f, variable_names=["Hvectnoshock", "Ldyn", "Ljn_hat0"])
    H, Ls, Lh = sv["Hvectnoshock"], sv["Ldyn"], sv["Ljn_hat0"]
    rows = st["comparison"]
    tot = Ls[:, :, :199].sum(axis=(0, 1))
    rows.append(_row("BC/saved/conservation", "saved Ldyn: total (employment + non-employment) is conserved: max_t |total_t - total_1| over 199 periods", np.abs(tot - tot[0]).max(), 1e-12,
                     note=f"total_1 = 1 {tot[0]-1:+.1e}: inherited from L0.csv, which has 9 significant digits", kind="check"))
    ratio = np.ones_like(Lh[:, :, 1:199]); ratio[:, :bc.R, :] = Ls[1:, :, 1:199] / Ls[1:, :, :198]
    rows.append(_row("BC/saved/Ljn_hat0", "saved Ljn_hat0 equals the ratio of consecutive saved Ldyn (US) and 1 (other countries), periods 2..199", np.abs(ratio - Lh[:, :, 1:199]).max(), 1e-12, kind="check"))
    rows.append(_row("BC/saved/Hvect_ends", "saved Hvectnoshock: terminal column = 1 and first column = 0 (as the algorithm leaves them)",
                     max(np.abs(H[:, -1] - 1).max(), np.abs(H[:, 0]).max()), 0.0, kind="check"))
    Ld, den = bc.ldyn_and_den(H, S["mu0"], S["L0"])
    d = np.abs(Ld[:, :, :199] - Ls[:, :, :199]).max() / Ls[:, :, :199].max()
    rows.append(_row("BC/A/Ldyn", "Ldyn rebuilt from the saved Hvectnoshock vs saved Ldyn (max |diff| / largest entry); expected to be within the algorithm's tolerance, not bit-equal",
                     d, TOL_ALG, note="saved Hvectnoshock is Yt after the final averaging step; saved Ldyn used Yt before it"))
    if not full:
        st["notes"].append("temporary-equilibrium re-solve not run (use run_all.sh --full; ~4 minutes)")
        _dump(st, out_root); return st
    pb = sio.loadmat(f, variable_names=["pi_baseline", "wages0"]); PBs, Ws = pb["pi_baseline"], pb["wages0"]
    _G.update(S=S, Ldyn_saved=Ls, H=H)
    t0 = time.perf_counter(); log("  re-solving 198 temporary equilibria twice (passes B and C) ...")
    B, C = run_passes()
    secs = time.perf_counter() - t0
    for tag, te, lab in (("B", B, "saved Ldyn as input"), ("C", C, "Ldyn rebuilt from the saved Hvectnoshock")):
        sharp = tag == "B"; tol = TOL_SHARP if sharp else TOL_ALG
        rows.append(_row(f"BC/{tag}/pi_baseline", f"pi_baseline (1914x87x200) vs saved, {lab}  (max |diff| / largest entry)", _rel(te["pi_baseline"], PBs), tol))
        rows.append(_row(f"BC/{tag}/wages0", f"wages0 (22x87x200) vs saved, {lab}", _rel(te["wages0"], Ws), tol))
        rows.append(_row(f"BC/{tag}/Ljn_hat0", f"Ljn_hat0 (22x87x200) vs saved, {lab}", _rel(te["Ljn_hat0"], Lh), 0.0 if sharp else TOL_ALG))
    _, Ymax_B = bc.value_update(B["realwages"], den, H)
    _, Ymax_C = bc.value_update(C["realwages"], C["den"], H)
    rows.append(_row("BC/B/Ymax", "Ymax = max |Ynew - Yt| after one outer iteration from the saved Hvectnoshock (temporary equilibria from the saved Ldyn); the algorithm stops when this is <= 1e-3",
                     Ymax_B, TOL_ALG))
    rows.append(_row("BC/C/Ymax", "same, literal one-iteration run (everything recomputed from the saved Hvectnoshock)", Ymax_C, TOL_ALG,
                     note="authors' README comment: 'the algorithm converges in one iteration if this solution is used as initial conditions'"))
    it = np.array(B["wage_iterations"])
    rows.append(compare._row("BC/info/iterations", "info", "wage iterations per temporary equilibrium (pass B): mean / max", float(it.mean()), None, None, status="INFO",
                             note=f"max {it.max()}; {secs:.0f}s for both passes on 2 workers"))
    st["seconds"] = secs; st["Ymax"] = dict(B=Ymax_B, C=Ymax_C)
    _dump(st, out_root); return st

def _dump(st, out_root):
    os.makedirs(os.path.join(out_root, "status"), exist_ok=True)
    json.dump(st, open(os.path.join(out_root, "status", "baseline_const.json"), "w"), indent=1, default=str)

if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(paths.ROOT, "outputs")
    s = main(out, full="--full" in sys.argv)
    for r in s["comparison"]: print(f"{r['status']:5s} {r['id']:20s} {r.get('ours')}  {r['what'][:80]}")
