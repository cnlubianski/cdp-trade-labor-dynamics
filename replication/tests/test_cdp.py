import json, os, sys
import numpy as np
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from cdp import effects, matio, compare, figspec, axis_limits, paths, selftest, checks

L = selftest.synth(1); Lk = selftest.synth(1) * np.exp(0.03 * np.random.default_rng(3).normal(size=(23, 50))[:, :, None])

def test_shares_are_shares():
    s = effects.shares(L)
    assert np.allclose(s["share_emp"].sum(axis=(0, 1)), 1)
    assert np.allclose(s["manuf"] + s["whole"] + s["const"] + s["serv"], 1)

def test_contributions_sum_to_100():
    for c in (effects.contributions_single(L), effects.contributions_pair(L, Lk, +1)):
        for k in ("sectoralmanuf", "regionalmanuf", "sectoralnonmanuf", "regionalnonmanuf"):
            assert abs(c[k].sum() - 100) < 1e-9, k

def test_sign_and_base_period_cancel_in_pair_contributions():
    """MATLAB Example 2 uses +(cf-base), Example 3 -(cf-base); base period t=2 vs t=1.  Both must not matter for the percentages."""
    a, b = effects.contributions_pair(L, Lk, +1), effects.contributions_pair(L, Lk, -1)
    c = effects.contributions_pair(L, Lk, +1, base_t=0)
    for k in a:
        assert np.allclose(a[k], b[k]) and np.allclose(a[k], c[k]), k

def test_effect_is_cf_minus_base_and_zero_for_identical_paths():
    assert all(abs(v) < 1e-12 for v in effects.steady_state_effect_pp(L, L).values())
    e = effects.steady_state_effect_pp(L, Lk)
    assert np.isclose(e["manuf"] + e["serv"] + e["whole"] + e["const"], 0, atol=1e-10)

def test_build_Ldyn_conserves_total():
    rng = np.random.default_rng(0); mu = rng.random((1150, 1150, 3)); mu /= mu.sum(axis=1, keepdims=True)
    L0 = rng.random(1150); L0 /= L0.sum()
    Ld = matio.build_Ldyn(np.concatenate([mu] * 70, axis=2)[:, :, :199], L0, T=200)
    assert np.allclose(Ld[:, :, :199].sum(axis=(0, 1)), 1) and np.all(Ld[:, :, 199] == 0)

def test_digitized_contribution_figures_sum_to_100():
    clipped_figs = {6}
    for n, sp in figspec.FIGS.items():
        if sp["kind"] != "bars" or n in (5, 11, 18, 25, 104, 113): continue          # normalised figures do not sum to 100
        d = compare.load_ref(n)
        tot = sum(d["values"])
        if any(d["clipped"]): assert tot <= 100.3, n      # clipped bar is a lower bound -> total can only fall short
        else: assert abs(tot - 100) < 0.3, (n, tot)

def test_paper_text_matches_authors_own_figures():
    """Numbers quoted in the appendix text vs. the authors' own plotted figures (INFO-level consistency of the target table)."""
    fails = []
    for ex in ("ex1_const", "ex1_tv", "ex2", "ex3"):
        for r in compare.eval_targets(ex, compare.stats_from_reference(ex), "authors-fig", window_end=True):
            if r["status"] == "FAIL": fails.append(r["id"])
    assert fails == ["T2.1d[authors-fig]"], fails      # known: text says ~45%, authors' Fig. S.16 sums to 43.5%

def test_axis_limits_are_parsed_not_guessed():
    lim = axis_limits.build()
    assert lim["ex1_const"]["fig2_EX1"]["ylim"]["axes4"] == [15.0, 16.5]
    assert lim["ex2"]["fig_diff"]["ylim"] == {"axes4": [-0.6, 0.0]}
    assert lim["ex3"]["fig3"]["ylim"]["axes1"] == [-5.0, 30.0]

def test_missing_baseline_is_reported_not_hidden(tmp_path, monkeypatch):
    from cdp import run_example
    monkeypatch.setenv("CDP_BASELINE_CONST", str(tmp_path / "nope.mat"))
    s = run_example.run("ex1_const", str(tmp_path))
    assert s["status"] == "NOT_RUN" and "nope.mat" in s["missing"][0]

def test_ex2_counterfactual_curves_match_authors_figure14():
    from cdp import run_example
    import tempfile
    s = run_example.run("ex2", tempfile.mkdtemp())
    rows = [r for r in s["comparison"] if r["kind"] == "curve"]
    # without the baseline only the 4 counterfactual panels of S.14 can be compared; with it S.14 (baseline + cf) and S.15 too
    assert len(rows) in (4, 12) and all(r["status"] == "PASS" for r in rows), rows

def test_input_integrity_checks_pass():
    assert all(r["status"] == "PASS" for r in checks.run())

def test_four_sector_start_shares_match_paper_S2():
    from cdp import foursector
    import tempfile
    s = foursector.run(tempfile.mkdtemp())
    st = s["start_shares_pct"]
    assert abs(st["Manufacturing"] - 16.5) < 0.05 and abs(st["Construction"] - 7.6) < 0.05 and abs(st["Services"] - 60.9) < 0.05


# ---------------------------------------------------------------- Base_Year (README section 2)
@pytest.fixture(scope="module")
def by_ref():
    import scipy.io as sio
    return sio.loadmat(os.path.join(paths.ROOT, "inputs", "base_year", "data", "Base_year.mat"))

def test_base_year_data_construction_matches_saved_workspace(by_ref):
    from cdp import base_year as by
    d = by.build_data(by.load_raw())
    for k in ("B", "gamma", "G", "Din", "VALjn0", "VARjn0", "alphas", "VAR", "Bn"):
        b = by_ref[k]; assert np.abs(d[k] - b).max() <= 1e-12 * np.abs(b).max(), k

def test_structured_expenditure_solver_equals_dense_solve():
    """off-equilibrium point, so the solver is exercised away from the trivial fixed point"""
    from cdp import base_year as by
    d = by.build_data(by.load_raw()); T = by.THETA_INV; VAR, Bn = d["VAR"], d["Bn"]; io = (VAR - Bn) / VAR.sum()
    kappa = np.ones((by.J * by.N, by.N)); lam = np.ones((by.J, by.N)); L = np.ones((by.J, by.N))
    om = np.exp(np.random.default_rng(0).normal(0, 0.05, (by.J, by.N)))
    ph, c = by.P_h_om(om, kappa, lam, T, d["G"], d["gamma"], d["Din"], 1e-7); Dp = by.Dinprime(d["Din"], kappa, lam, c, ph, T, d["gamma"])
    a = (d["alphas"], d["B"], d["G"], Dp, om, L, np.zeros((by.N, 1)), d["VARjn0"], d["VALjn0"], io)
    Xd, Xf = by.expenditurenew(*a), by.expenditure_fast(*a)
    assert np.abs(Xd - Xf).max() <= 1e-12 * np.abs(Xd).max()

def test_flatten_order_regression_sector_major():
    """reshape(Xp',1,JN)' in MATLAB is sector-major (index n + N*j).  A region-major flatten silently breaks market clearing."""
    from cdp import base_year as by
    Xp = np.arange(by.J * by.N, dtype=float).reshape(by.J, by.N)
    assert Xp.reshape(-1)[5 + by.N * 3] == Xp[3, 5]

def test_base_year_equilibrium_is_saved_fixed_point_and_resolve_matches(by_ref):
    from cdp import base_year_check as bc
    rows, ommax = bc.stage_residual(by_ref)
    assert rows[0]["status"] == "PASS" and ommax <= 1e-7
    out, rows, info = bc.stage_solve(by_ref, log=lambda m: None)
    bad = [r["id"] for r in rows if r["status"] == "FAIL"]
    assert not bad and info["wage_iterations"] == 164

def test_base_year_missing_raw_file_is_reported_not_hidden(tmp_path, monkeypatch):
    from cdp import base_year_check as bc, base_year as by
    monkeypatch.setattr(by, "raw_dir", lambda: str(tmp_path))
    st = bc.main(str(tmp_path))
    assert st["status"] == "NOT_RUN" and len(st["missing"]) == 1 and ".txt" in st["missing"][0]


# ---------------------------------------------------------------- constant-fundamentals baseline (Baseline_economy_constant_fundamentals.m)
def _literal_matlab_outer_iteration(Yt, mu0, L0, realwages, T):
    """Dense, line-by-line transcription of the MATLAB (1-based indices shifted by hand) for a short horizon T; used only to test the streamed code."""
    from cdp import baseline_const as bc
    NJ1, beta, nu, J, R = bc.NJ1, bc.BETA, bc.NU, bc.J, bc.R
    Yaux1 = np.broadcast_to(Yt[None, :, :], (NJ1, NJ1, T))                 # (i, j, t): Yt[j,t]   == repmat(reshape(Yt,1,NJ1,time), NJ1, 1, 1)
    mu = np.zeros((NJ1, NJ1, T))
    num = mu0 * Yaux1[:, :, 1] ** beta; mu[:, :, 0] = num / (num.sum(1)[:, None])
    for t in range(1, T - 1):                                              # MATLAB: t = 1:time-2, mu(:,:,t+1) uses Yaux1(:,:,t+2)
        num = mu[:, :, t - 1] * Yaux1[:, :, t + 1] ** beta; mu[:, :, t] = num / num.sum(1)[:, None]
    Ldyn = np.zeros((J + 1, R, T)); Ldyn[:, :, 0] = L0.reshape(J + 1, R, order="F")
    Ldyn[:, :, 1] = (mu[:, :, 0] * L0[:, None]).sum(0).reshape(J + 1, R, order="F")
    for t in range(2, T):
        aux = Ldyn[:, :, t - 1].reshape(NJ1, order="F"); Ldyn[:, :, t] = (mu[:, :, t - 1] * aux[:, None]).sum(0).reshape(J + 1, R, order="F")
    Ldyn[:, :, T - 1] = 0
    rwaux = np.ones((J + 1, bc.N, T)); rwaux[1:] = realwages
    rwus = np.transpose(rwaux[:, :R, :], (1, 0, 2)) ** (1 / nu)               # permute(.,[2 1 3])
    rw = np.transpose(rwus, (1, 0, 2)).reshape(NJ1, 1, T, order="F")           # permute back, reshape(.,RJ1,1,time)
    rwagenu = np.zeros((NJ1, NJ1, T)); rwagenu[:, :, 1:T] = mu[:, :, 0:T - 1] * rw[:, :, 1:T]
    Ynew = np.zeros((NJ1, T))
    for t in range(T - 1):
        Ynew[:, t] = (rwagenu[:, :, t] * Yaux1[:, :, t + 1] ** beta).sum(1)
    Ynew[:, T - 1] = 1
    return Ldyn, Ynew

def test_streamed_baseline_loop_equals_literal_matlab_transcription(monkeypatch):
    from cdp import baseline_const as bc
    T = 7; monkeypatch.setattr(bc, "TIME", T)
    rng = np.random.default_rng(1)
    mu0 = rng.random((bc.NJ1, bc.NJ1)); mu0[rng.random(mu0.shape) < 0.9] = 0; mu0 += np.eye(bc.NJ1); mu0 /= mu0.sum(1, keepdims=True)
    L0 = rng.random(bc.NJ1); L0 /= L0.sum()
    Yt = 1 + 0.1 * rng.random((bc.NJ1, T)); Yt[:, -1] = 1; Yt[:, 0] = 0
    rwg = 1 + 0.05 * rng.standard_normal((bc.J, bc.N, T))
    Ld, den = bc.ldyn_and_den(Yt, mu0, L0); Yn, Ymax = bc.value_update(rwg, den, Yt)
    Ld_ref, Yn_ref = _literal_matlab_outer_iteration(Yt, mu0, L0, rwg, T)
    assert np.abs(Ld - Ld_ref).max() < 1e-14
    assert np.abs(Yn - Yn_ref).max() < 1e-12        # includes column 1 = 0 and terminal column = 1
    Y = Yt.copy(); Y[:, -1] = 1
    assert abs(Ymax - np.abs(Yn_ref - Y).max()) < 1e-12

_BASE = os.environ.get("CDP_BASELINE_CONST")
def _baseline_file():
    p = paths.BASELINE_CONST()
    if not os.path.exists(p): pytest.skip(f"baseline file missing: {p} (set CDP_BASELINE_CONST)")
    return p

def test_baseline_Ldyn_from_saved_Hvect_within_algorithm_tolerance():
    import scipy.io as sio
    from cdp import baseline_const as bc
    sv = sio.loadmat(_baseline_file(), variable_names=["Hvectnoshock", "Ldyn"]); S = bc.load_static()
    Ld, _ = bc.ldyn_and_den(sv["Hvectnoshock"], S["mu0"], S["L0"])
    assert np.abs(Ld[:, :, :199] - sv["Ldyn"][:, :, :199]).max() / sv["Ldyn"].max() < 1e-3

def test_baseline_first_temporary_equilibria_match_saved_to_rounding():
    import scipy.io as sio
    from cdp import baseline_const as bc
    f = _baseline_file(); S = bc.load_static()
    Ls = sio.loadmat(f, variable_names=["Ldyn"])["Ldyn"]; pb = sio.loadmat(f, variable_names=["pi_baseline", "wages0"])
    te = bc.temporary_equilibria(Ls, S, t_max=3)
    assert np.abs(te["pi_baseline"][:, :, :4] - pb["pi_baseline"][:, :, :4]).max() < 1e-10
    assert np.abs(te["wages0"][:, :, :4] - pb["wages0"][:, :, :4]).max() < 1e-10

# ---- v7.3 reader and time-varying baseline rebuild --------------------------------------------------------------------------------------
def test_hdf5_lite_reads_example3_counterfactual():
    p = paths.EX3_CF()
    if not os.path.exists(p): pytest.skip(f"missing {p}")
    from cdp import hdf5_lite
    try: hdf5_lite._load()
    except ImportError: pytest.skip("no libhdf5")
    L = matio.get_Ldyn(p, "Ldyn")                       # goes through load_mat -> hdf5_lite when h5py is absent
    assert L.shape == (23, 50, 200)
    assert np.abs(L[:, :, :199].sum(axis=(0, 1)) - 1).max() < 1e-12 and np.all(L[:, :, 199] == 0)
    with hdf5_lite.File(p) as f:
        part = f.read("Ldyn", last=slice(10, 12))        # hyperslab along the last MATLAB dimension
    assert np.array_equal(part, L[:, :, 10:12])

def test_baseline_tv_rebuild_equals_literal_step4_stacking():
    from cdp import baseline_tv, baseline_const as bc
    import scipy.io as sio
    f = baseline_tv.files()
    if not all(os.path.exists(v) for v in f.values()): pytest.skip("mu.mat / Baseline_2007.mat missing")
    T = 40
    Lr, info = baseline_tv.rebuild_Ldyn(T=T)
    m = sio.loadmat(f["mu"]); adj = m["series_mu_adj"]; L0 = m["L0_initial"]
    H = sio.loadmat(f["b2007"], variable_names=["Hvectnoshock"])["Hvectnoshock"]
    # literal Step_3 recursion for the first 11 mu's (dense, as in the MATLAB), then Step_4 stacking and the Example-1.2 loop
    L = L0.ravel().copy()
    for k in range(28): L = adj[:, :, k].T @ L
    mu0 = adj[:, :, 27]; num = mu0 * (H[:, 1] ** bc.BETA)[None, :]; mu = [num / num.sum(1)[:, None]]
    for t in range(1, 11):
        num = mu[-1] * (H[:, t + 1] ** bc.BETA)[None, :]; mu.append(num / num.sum(1)[:, None])
    series_mu = np.concatenate([adj, np.stack(mu, axis=2)], axis=2)          # 28 + 11 slices = T-1
    Lref = matio.build_Ldyn(series_mu, L0, T=T)
    assert np.abs(Lr - Lref).max() < 1e-14
    assert info["total"] < 1e-12 and info["junction"] == 0

def test_exact_tv_baseline_extract_and_rebuild_agree():
    p = paths.BASELINE_TV_LDYN()
    if not os.path.exists(p): pytest.skip(f"missing {p}")
    from cdp import baseline_tv
    L = matio.get_Ldyn(p, "Ldyn")
    assert np.abs(L[:, :, :199].sum(axis=(0, 1)) - 1).max() < 1e-12 and np.all(L[:, :, 199] == 0)
    if not baseline_tv.available(): pytest.skip("rebuild inputs missing")
    Lr, _ = baseline_tv.rebuild_Ldyn()
    assert np.abs(Lr[:, :, :199] - L[:, :, :199]).max() / L.max() < 3e-4          # observed 1.45e-4: the algorithm's own tolerance

# ------------------------------------------------------------------ main-paper welfare (src/cdp/welfare.py)
def test_welfare_zero_when_shock_has_no_effect():
    from cdp import welfare
    rng = np.random.default_rng(0)
    d = rng.uniform(0.01, 0.5, (1150, 199)); rw = np.ones((50, 23, 200))
    ld, ldss, hl, hd = welfare.logdelta_paths(d, d, rw)
    assert np.abs(ld).max() < 1e-12 and np.abs(ldss).max() < 1e-12 and np.allclose(hl, 1) and np.allclose(hd, 1)

def test_welfare_constant_gain_equals_log_ratio():
    """a permanent 1% fall in cf real wages (rwage = 1/1.01 once) and no migration change gives hatlev = 1.01 for all t: W = log(1.01) exactly"""
    from cdp import welfare
    d = np.full((1150, 199), 0.1); rw = np.ones((50, 23, 200)); rw[:, :, 1:] = 1.0; rw[:, :, 1] = 1 / 1.01
    ld, ldss, hl, hd = welfare.logdelta_paths(d, d, rw)
    assert abs(ld[3, 5] - np.log(1.01)) < 1e-3          # quarter 1 (index 0) has rwage = 1: one period at zero out of an infinite horizon

def test_welfare_trim_and_bins_follow_matlab_definitions():
    from cdp import welfare
    x = np.array([-5, -1, 0, 0, 1, 2, 7.0]); t = welfare.trim_extremes(x)
    assert t.tolist() == [-1, 0, 0, 1, 2]                 # every entry equal to the minimum / maximum is dropped (find(x>prctile(x,0)), find(<prctile(x,100)))
    c, e = welfare.default_hist(np.arange(100.0)); assert len(c) == 10 and c.sum() == 100 and e[0] == 0 and e[-1] == 99

def test_welfare_histograms_reproduce_authors_counts_exactly():
    """needs the derived welfare inputs; the authors' bin counts are read from their PDFs (reference/digitized)"""
    import scipy.io as sio
    from cdp import welfare
    pb, pc, pl = paths.DIAGMU_BASE(), paths.DIAGMU_CF(), paths.L0_CSV()
    if not all(os.path.exists(p) for p in (pb, pc, pl)): pytest.skip("welfare inputs missing")
    db = sio.loadmat(pb)["diag_mu_baseline"]; m = sio.loadmat(pc)
    ld, ldss, hl, hd = welfare.logdelta_paths(db, m["diag_mu_cf"], m["rwage"])
    hs = welfare.histograms(ld, welfare.adjustment_costs(ld, ldss))
    for key, n in (("fig10_all", 110), ("figWM_manuf", 192), ("figWS_nonmanuf", 193), ("fig14_AC_all", 114), ("figACM_manuf", 190), ("figACS_nonmanuf", 191)):
        rows, c, e = compare.compare_hist(n, hs[key])
        assert [r["status"] for r in rows if r["id"].endswith("/counts")] == ["PASS"], key
