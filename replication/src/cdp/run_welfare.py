"""Main-paper welfare section: Figure 10 (+ WM, WS), Figure 13, Figure 14 (+ ACM, ACS) and the welfare numbers quoted in the text.
Usage: python -m cdp.run_welfare [--out outputs].  Writes outputs/status/welfare.json, outputs/figures/welfare/*, outputs/tables/welfare_*.csv"""
import json, os, sys
import numpy as np
import scipy.io as sio
from . import paths, welfare, compare, plotting, figspec, labels, hdf5_lite
from .run_example import _csv, _finish

HIST = [("fig10_all", 110, "Percentage change (%)", "Welfare change, all labor markets (histogram; equation 28)"),
        ("figWM_manuf", 192, "Percentage change (%)", "Welfare change, manufacturing labor markets"),
        ("figWS_nonmanuf", 193, "Percentage change (%)", "Welfare change, non-manufacturing labor markets"),
        ("fig14_AC_all", 114, "Percentage change (%)", "Adjustment costs, all labor markets"),
        ("figACM_manuf", 190, "Percentage change (%)", "Adjustment costs, manufacturing (as coded by the authors, see README)"),
        ("figACS_nonmanuf", 191, "Percentage change (%)", "Adjustment costs, non-manufacturing (as coded by the authors, see README)")]

# numbers quoted in the paper (main text, Section 5.2 / 5.2.1 / introduction / Section 6)
# Populations fixed before looking at the numbers: welfare / adjustment-cost statistics over all 1,150 labor markets (as Figs 10 and 14 do);
# real-wage statistics over the 1,100 employment markets (non-employment has no wage).  Rule for "about N": +-0.5 of the last digit quoted.
TEXT = [("T5.1a", "aggregate US welfare change (%), 'increases by 0.2%' (p.776 and p.7); employment-share-weighted, equation (28) at the first quarter", "agg_welfare_pct", 0.2, 0.05),
        ("T5.1b", "smallest welfare change across labor markets (%), 'a decline of about 0.8 percent' (untrimmed)", "min_welfare_pct", -0.8, 0.05),
        ("T5.1c", "largest welfare change across labor markets (%), 'an increase of 1 percent' (untrimmed)", "max_welfare_pct", 1.0, 0.05),
        ("T5.1d", "share of labor markets with a welfare loss (%), 'in the long run only about 4 percent' (all 1,150 markets, welfare with transition; the text does not define the population - for the 1,100 employment markets the value is in headline_stats)", "share_loss_pct", 4.0, 0.5),
        ("T5.1e", "share of employment labor markets whose real wage falls when the shock hits (%), 'about 47 percent' (quarter 2: the first quarter with a change)", "realwage_fall_share_emp_q2_pct", 47.0, 0.5),
        ("T5.2a", "average adjustment cost (%), 'transition costs reduce steady-state welfare by about 4.7%' (simple mean of the 1,150 market-level AC values, no trimming)", "ac_mean_all_pct", 4.7, 0.05)]

def _load_diag_base(st):
    p = paths.DIAGMU_BASE()
    if os.path.exists(p): return sio.loadmat(p)["diag_mu_baseline"], None
    b = paths.BASELINE_TV()
    if os.path.exists(b):
        D = np.zeros((1150, 199))
        with hdf5_lite.File(b) as F:
            for t in range(199): D[:, t] = np.diag(F.read("series_mu", last=slice(t, t + 1))[:, :, 0])
        return D, "baseline diag(mu) read straight from Baseline_economy.mat (slow path)"
    st["missing"].append(f"{p} (made by tools/extract_diagmu.py from Baseline_economy.mat, ~8 min) - or the 693 MB Baseline_economy.mat itself ({b})")
    return None, None

def _load_cf(st):
    p = paths.DIAGMU_CF()
    if os.path.exists(p):
        m = sio.loadmat(p); return m["diag_mu_cf"], m["rwage"], m["realwages"]
    cf = paths.MAIN_CF()
    if not os.path.exists(cf):
        st["missing"].append(f"{cf} (Counterfactual_economy.mat, 314 MB: mu, rwage, realwages)"); return None, None, None
    d = welfare.diag_cf_from_mu(cf); m = sio.loadmat(cf, variable_names=["rwage", "realwages"])
    os.makedirs(os.path.dirname(p), exist_ok=True)
    sio.savemat(p, {"diag_mu_cf": d, "rwage": m["rwage"], "realwages": m["realwages"]}, format="5")     # cache: 40 MB instead of 2 GB
    return d, m["rwage"], m["realwages"]

def run(out_root, log=print):
    st = dict(example="welfare", status="NOT_RUN", missing=[], figures=[], comparison=[], notes=[], synthetic=False)
    figdir = os.path.join(out_root, "figures", "welfare"); tabdir = os.path.join(out_root, "tables")
    db, note = _load_diag_base(st)
    if note: st["notes"].append(note)
    dc, rwage, realwages = _load_cf(st)
    L0f = paths.L0_CSV()
    if not os.path.exists(L0f): st["missing"].append(L0f)
    if db is None or dc is None or not os.path.exists(L0f): return _finish(st, out_root, "welfare")
    L0 = np.loadtxt(L0f, delimiter=",").reshape(-1)[:1150]
    ld2, ldSS2, hatlev, hatdiag = welfare.logdelta_paths(db, dc, rwage)
    ac = welfare.adjustment_costs(ld2, ldSS2)
    hists = welfare.histograms(ld2, ac)
    w100 = 100 * ld2
    Lm = L0.reshape(23, 50, order="F").T
    stats = dict(agg_welfare_pct=welfare.aggregate_welfare_pct(ld2, L0), min_welfare_pct=float(w100.min()), max_welfare_pct=float(w100.max()),
                 share_loss_pct=float(100 * (ld2 < 0).mean()), n_loss=int((ld2 < 0).sum()),
                 ac_mean_all_pct=float(np.mean(ac)), ac_mean_within100_pct=float(np.mean(ac[(ac >= -100) & (ac <= 100)])), ac_median_pct=float(np.median(ac)),
                 ac_weighted_pct=float(100 * (float((Lm * ldSS2).sum()) - float((Lm * ld2).sum())) / float((Lm * ldSS2).sum())),
                 ac_weighted_by_market_pct=float(np.sum(ac * Lm.reshape(-1, order="F")) / Lm.sum()),
                 share_negative_ac_pct=float(100 * (ac < 0).mean()),
                 realwage_fall_share_emp_q2_pct=float(100 * (hatlev[:, 1:, 1] < 1).mean()), share_loss_emp_pct=float(100 * (ld2[:, 1:] < 0).mean()), share_loss_ss_pct=float(100 * (ldSS2 < 0).mean()),
                 ac_mean_emp_pct=float(np.mean(ac.reshape(50, 23, order="F")[:, 1:])) if False else float(np.mean((100 * (ldSS2 - ld2) / ldSS2)[:, 1:])), realwage_fall_share_q1_pct=float(100 * (hatlev[:, :, 0] < 1).mean()), realwage_fall_share_q2_pct=float(100 * (hatlev[:, :, 1] < 1).mean()),
                 realwage_fall_share_q28_pct=float(100 * (hatlev[:, :, 27] < 1).mean()))
    stats["manuf_welfare_weighted_pct"] = float(100 * (Lm[:, 1:13] * ld2[:, 1:13]).sum() / Lm[:, 1:13].sum())
    stats["nonmanuf_welfare_weighted_pct"] = float(100 * (Lm[:, 13:23] * ld2[:, 13:23]).sum() / Lm[:, 13:23].sum())
    # ---- histograms (Fig 10, WM, WS, 14, ACM, ACS) ----
    samples = hists
    for key, n, xl, title in HIST:
        x = samples[key]; spec = figspec.FIGS[n]
        refp = os.path.join(paths.ROOT, "reference", "digitized", f"Figure_{n}.json")
        if os.path.exists(refp):
            rows, counts, edges = compare.compare_hist(n, x); st["comparison"] += rows; ref = compare.load_ref(n)
        else:
            counts, edges = welfare.default_hist(x); ref = None; st["notes"].append(f"Figure {n}: no digitized reference; plotted on numpy's min-max bins")
        files = plotting.plot_hist(os.path.join(figdir, f"Figure_{n}"), counts, edges, xl, ref=None, title=f"{spec['label']}: {title}")
        _csv(os.path.join(tabdir, f"welfare_Figure_{n}_bins.csv"), ["bin", "left_edge(authors' edges)", "right_edge", "count"], [np.arange(1, len(counts) + 1), edges[:-1], edges[1:], counts])
        st["figures"].append(dict(fig=n, status="RAN", files=files))
    # ---- Figure 13: rest of the world ----
    row_calc = welfare.row_welfare(realwages); row_txt = np.loadtxt(paths.ROW_TXT()).reshape(-1)
    files = plotting.plot_bars(os.path.join(figdir, "Figure_113"), row_txt, labels.ROW36, "Percentage change (%)", ylim=(0, 1),
                               ref=compare.load_ref(113), title="Fig. 13: welfare change in the rest of the world (plotted series = ROWnew.txt, as in the authors' script)")
    st["figures"].append(dict(fig=113, status="RAN", files=files))
    st["comparison"] += compare.compare_bars(113, row_txt)
    dif = np.abs(row_calc - row_txt)
    st["comparison"].append(compare._row("Fig. 13/ROWnew.txt vs recomputed", "bars", "max |ROW recomputed from realwages (Welfare_effects.m lines 'statROW') - ROWnew.txt| in pp; the authors' script overrides the recomputed vector with ROWnew.txt before plotting",
                                         float(dif.max()), 0.0, 0.005, note="informational if it fails: shows which of the two the published figure used"))
    stats["row_recomputed_vs_txt_maxdiff"] = float(dif.max())
    _csv(os.path.join(tabdir, "welfare_Figure_113_values.csv"), ["country", "ROWnew_txt", "recomputed"], [labels.ROW36, row_txt, row_calc])
    # ---- Figures 11 and 12 (state level; the package has no map code, so these are bar-chart renderings of the numbers, checked against the text) ----
    sw = welfare.state_welfare(ld2, L0); rwst = welfare.state_real_wages(hatlev, L0); S = labels.STATES50
    _csv(os.path.join(tabdir, "welfare_Figure_11_by_state.csv"), ["state", "welfare_all_pct", "welfare_manuf_pct", "welfare_nonmanuf_pct"], [S, sw["all"], sw["manuf"], sw["nonmanuf"]])
    _csv(os.path.join(tabdir, "welfare_Figure_12_by_state.csv"), ["state", "mfg_real_wage_impact_pct", "mfg_real_wage_2007_pct"], [S, rwst["impact"], rwst["y2007"]])
    st["figures"].append(dict(fig=111, status="RAN", files=_state_panels(os.path.join(figdir, "Figure_111"), S, [(sw["all"], "a.1 all labor markets"), (sw["manuf"], "a.2 manufacturing"), (sw["nonmanuf"], "a.3 non-manufacturing")], "Fig. 11: long-run welfare change by state (%) - bar chart of the numbers (no map code in the package)")))
    st["figures"].append(dict(fig=112, status="RAN", files=_state_panels(os.path.join(figdir, "Figure_112"), S, [(rwst["impact"], "a.1 at impact"), (rwst["y2007"], "a.2 2000-2007")], "Fig. 12: manufacturing real wage change by state (%) - bar chart of the numbers")))
    ia, ja = int(sw["all"].argmin()), int(sw["all"].argmax())
    stats.update(state_welfare_min=float(sw["all"][ia]), state_welfare_max=float(sw["all"][ja]), state_welfare_argmin=S[ia], state_welfare_argmax=S[ja],
                 n_states_nonmanuf_gt_manuf=int((sw["nonmanuf"] > sw["manuf"]).sum()), n_states_all_positive=int(((sw["all"] > 0) & (sw["manuf"] > 0) & (sw["nonmanuf"] > 0)).sum()),
                 n_states_mfg_wage_falls_impact=int((rwst["impact"] < 0).sum()), n_states_mfg_wage_deeper_2007=int((rwst["y2007"] < rwst["impact"]).sum()))
    # ---- tables of per-market results ----
    _csv(os.path.join(tabdir, "welfare_by_labor_market.csv"), ["state_idx", "sector_idx(1=nonemp)", "L0", "welfare_pct", "adjustment_cost_pct"],
         [np.repeat(np.arange(1, 51), 23), np.tile(np.arange(1, 24), 50), Lm.reshape(-1), w100.reshape(-1), (100 * (ldSS2 - ld2) / ldSS2).reshape(-1)])
    st["comparison"] += _text_rows(stats)
    c = compare._row
    st["comparison"] += [
        c("T5.3a[replication]", "text", "lowest state welfare change (%), 'ranging from 0.12 in Michigan ...' (Fig. 11 a.1, all labor markets of the state)", stats["state_welfare_min"], 0.12, 0.005, note=f"argmin = {stats['state_welfare_argmin']} (text: Michigan)"),
        c("T5.3b[replication]", "text", "highest state welfare change (%), '... to 0.22 in Vermont'", stats["state_welfare_max"], 0.22, 0.005, note=f"argmax = {stats['state_welfare_argmax']} (text: Vermont)"),
        c("T5.3c[replication]", "text", "states where welfare gains are positive in all three panels (of 50), 'all states experience welfare gains'", float(stats["n_states_all_positive"]), 50.0, 0.0),
        c("T5.3d[replication]", "text", "states where non-manufacturing gains exceed manufacturing gains (of 50), 'in all states'", float(stats["n_states_nonmanuf_gt_manuf"]), 50.0, 0.0),
        c("T5.4a[replication]", "text", "states whose manufacturing real wage falls at impact (of 50), 'real wages fall when the China shock starts'", float(stats["n_states_mfg_wage_falls_impact"]), 50.0, 0.0),
        c("T5.4b[replication]", "text", "states where the 2007 manufacturing real-wage decline is deeper than at impact (of 50), 'the decline deepens'", float(stats["n_states_mfg_wage_deeper_2007"]), 50.0, 0.0)]
    for r in st["comparison"][-6:-4]:
        if stats["state_welfare_argmin"] != "Michigan" and r["id"].startswith("T5.3a"): r["status"] = "FAIL"
        if stats["state_welfare_argmax"] != "Vermont" and r["id"].startswith("T5.3b"): r["status"] = "FAIL"
    st["headline_stats"] = {k: (v if isinstance(v, str) else float(v)) for k, v in stats.items()}
    st["status"] = "RAN"
    return _finish(st, out_root, "welfare")

def _state_panels(stem, states, panels, title):
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(len(panels), 1, figsize=(10.5, 3.3 * len(panels)), sharex=True)
    for ax, (v, lab) in zip(np.atleast_1d(axs), panels):
        ax.bar(np.arange(1, 51), v, color=plotting.GREEN, width=0.7); ax.axhline(0, color="k", lw=0.6); ax.set_ylabel(lab + " (%)", fontsize=8); ax.grid(True, ls=":", lw=0.6)
    ax.set_xticks(np.arange(1, 51)); ax.set_xticklabels(states, rotation=90, fontsize=7); ax.set_xlim(0.5, 50.5)
    np.atleast_1d(axs)[0].set_title(title, fontsize=9); fig.tight_layout()
    return plotting._save(fig, stem)

def _text_rows(stats):
    rows = []
    for id_, desc, key, target, tol in TEXT:
        rows.append(compare._row(f"{id_}[replication]", "text", desc, float(stats[key]), target, tol))
    return rows

if __name__ == "__main__":
    out = sys.argv[sys.argv.index("--out") + 1] if "--out" in sys.argv else os.path.join(paths.ROOT, "outputs")
    s = run(out); print("welfare:", s["status"], s["missing"]); [print(r["id"], r["status"], r["ours"], r["reference"]) for r in s["comparison"]]
