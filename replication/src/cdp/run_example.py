"""Run one example end to end: load -> shares/contributions -> figures -> comparison -> status JSON.
Usage: python -m cdp.run_example {ex1_const|ex1_tv|ex2|ex3} [--out outputs] [--auto-limits] [--synthetic]
A missing/unreadable input never aborts the whole run: the example is reported NOT_RUN (or PARTIAL) with the file and remedy."""
import csv, json, os, sys, time
import numpy as np
from . import paths, matio, effects, plotting, compare, figspec, axis_limits, labels

CFG = {
 "ex1_const": dict(figs=dict(shares=2, sect_m=3, reg_m=4, reg_mn=5, sect_n=6, reg_n=7), mode="single", base="const"),
 "ex1_tv":    dict(figs=dict(shares=8, sect_m=9, reg_m=10, reg_mn=11, sect_n=12, reg_n=13), mode="single", base="tv"),
 "ex2": dict(figs=dict(shares=14, effect=15, sect_m=16, reg_m=17, reg_mn=18, sect_n=19, reg_n=20), mode="pair", sign=+1, base="const", cf=paths.EX2_CF),
 "main": dict(figs=dict(shares=181, effect=101, sect_m=102, reg_m=103, reg_mn=104, sect_n=105, reg_n=106), nonemp=109, mode="pair", sign=-1, effsign=-1, base="tv", cf=paths.MAIN_CF),
 "ex3": dict(figs=dict(shares=21, effect=22, sect_m=23, reg_m=24, reg_mn=25, sect_n=26, reg_n=27), mode="pair", sign=-1, base="tv", cf=paths.EX3_CF),
}
BAR = {"sect_m": ("sectoralmanuf", "Percentage change (%)", True), "reg_m": ("regionalmanuf", "Percentage (%)", False),
       "reg_mn": ("regionalmanuf_norm", "Percentage change (%)", False), "sect_n": ("sectoralnonmanuf", "Percentage (%)", True),
       "reg_n": ("regionalnonmanuf", "Percentage (%)", False)}
CATS = {"sect_m": labels.MANUF12, "reg_m": labels.STATES50, "reg_mn": labels.STATES50, "sect_n": labels.NONMANUF10, "reg_n": labels.STATES50}

PANEL = {"Manufacturing": "manuf", "Services": "serv", "W & Retail": "whole", "Construction": "const"}
def named(L):
    """series_pct with the plotting/panel names used by the authors' figure functions"""
    d = effects.series_pct(L); return {p: d[g] for p, g in PANEL.items()}

def _csv(path, header, cols):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.writer(f); w.writerow(header); w.writerows(zip(*cols))

def _load_baseline(kind):
    """returns (Ldyn, note).  note is None unless the path had to be rebuilt instead of read."""
    if kind == "const":
        return matio.get_Ldyn(paths.BASELINE_CONST(), "Ldyn", "constant-fundamentals baseline employment path (Example 1.1 / baseline of Example 2)"), None
    p = paths.BASELINE_TV()
    pl = paths.BASELINE_TV_LDYN()
    if not os.path.exists(p) and os.path.exists(pl):       # small exact extract made in MATLAB from Baseline_economy.mat (see README)
        return matio.get_Ldyn(pl, "Ldyn", "Ldyn extracted from Baseline_economy.mat"), "baseline employment path read from Baseline_economy_Ldyn.mat: Ldyn computed with the authors' own loop from the full Baseline_economy.mat (tools/extract_Ldyn.py); exact, not rebuilt"
    if not os.path.exists(p):
        from . import baseline_tv
        if baseline_tv.available():
            L, info = baseline_tv.rebuild_Ldyn()
            return L, ("baseline employment path REBUILT from mu.mat + Baseline_2007.mat (Step_3/Step_4 construction, see baseline_tv.py) because "
                       f"Baseline_economy.mat is not available; agrees with the saved-file path only to the algorithm's tolerance (~2e-4 of the largest entry in the "
                       f"constant-fundamentals analogue). population conserved to {info['total']:.1e}")
    m = matio.load_mat(p, ["series_mu", "L0_initial"], "time-varying baseline (Example 1.2 / baseline of Example 3)")
    return matio.build_Ldyn(np.asarray(m["series_mu"], float), np.asarray(m["L0_initial"], float)), None

def run(example, out_root, auto_limits=False, synthetic=None, log=print):
    cfg = CFG[example]; fid = cfg["figs"]; lim_all = axis_limits.load()
    figdir = os.path.join(out_root, "figures", example); tabdir = os.path.join(out_root, "tables")
    st = dict(example=example, status="NOT_RUN", missing=[], figures=[], comparison=[], notes=[], synthetic=bool(synthetic))
    import glob                                   # a stale PARTIAL figure from an earlier run must never sit next to the complete one
    for f in glob.glob(os.path.join(figdir, "Figure_*_PARTIAL.*")): os.remove(f)
    # ---- load inputs (explicit failures) -------------------------------------------------------
    L = Lk = None
    try:
        if synthetic: L = synthetic["L"]
        else:
            L, note = _load_baseline(cfg["base"])
            if note: st["notes"].append(note)
    except (matio.MissingInput, matio.UnreadableInput) as e:
        st["missing"].append(str(e))
    if cfg["mode"] == "pair":
        try:
            Lk = synthetic["Lk"] if synthetic else matio.get_Ldyn(cfg["cf"](), "Ldyn", "counterfactual employment path")
        except (matio.MissingInput, matio.UnreadableInput) as e:
            st["missing"].append(str(e))
    if L is None and Lk is None:
        st["notes"].append("nothing to compute"); return _finish(st, out_root, example)
    partial = (L is None) or (cfg["mode"] == "pair" and Lk is None)
    st["status"] = "PARTIAL" if partial else "RAN"
    plot_fn = lambda n: figspec.FIGS[n]["plot_fn"]
    limits = lambda n: None if auto_limits else lim_all[example if example != "ex1_const" else "ex1_const"].get(plot_fn(n))
    tag = "_SYNTHETIC" if synthetic else ""
    title = "SYNTHETIC DATA - pipeline self-test, not a result" if synthetic else None
    # ---- time series ------------------------------------------------------------------------------
    if cfg["mode"] == "single" and L is not None:
        ser = {"baseline": named(L)}
        _csv(os.path.join(tabdir, f"{example}{tag}_shares.csv"), ["quarter"] + list(ser["baseline"]), [np.arange(1, effects.Q_PLOT + 1)] + list(ser["baseline"].values()))
        n = fid["shares"]; ref = None if synthetic else compare.load_ref(n)
        files = plotting.plot_lines4(os.path.join(figdir, f"Figure_{n}{tag}"), "single", ser, example, limits=limits(n), ref=ref, title=title)
        st["figures"].append(dict(fig=n, status="RAN", files=files))
        if not synthetic: st["comparison"] += compare.compare_lines(n, ser)
        con = effects.contributions_single(L); stats = effects.headline_stats(L); stats.update(compare.contrib_stats(con))
    elif cfg["mode"] == "pair":
        ser = {}
        if L is not None: ser["baseline"] = named(L)
        if Lk is not None: ser["counterfactual"] = named(Lk)
        for k, v in ser.items():
            _csv(os.path.join(tabdir, f"{example}{tag}_shares_{k}.csv"), ["quarter"] + list(v), [np.arange(1, effects.Q_PLOT + 1)] + list(v.values()))
        n = fid["shares"]; ref = None if synthetic else compare.load_ref(n)
        files = plotting.plot_lines4(os.path.join(figdir, f"Figure_{n}{'_PARTIAL' if partial else ''}{tag}"), "pair", ser, example, limits=limits(n), ref=ref,
                                     title=title or ("PARTIAL: only the counterfactual economy could be computed" if partial and L is None else None))
        st["figures"].append(dict(fig=n, status="PARTIAL" if partial else "RAN", files=files))
        if not synthetic: st["comparison"] += compare.compare_lines(n, ser)
        if not partial:
            eff = {"effect": {p: cfg.get("effsign", 1) * (ser["counterfactual"][p] - ser["baseline"][p]) for p in ser["baseline"]}}    # appendix: cf - base; main paper (Employment_effects.m): base - cf
            n = fid["effect"]; ref = None if synthetic else compare.load_ref(n)
            files = plotting.plot_lines4(os.path.join(figdir, f"Figure_{n}{tag}"), "effect", eff, example, limits=limits(n), ref=ref, title=title)
            st["figures"].append(dict(fig=n, status="RAN", files=files))
            if not synthetic: st["comparison"] += compare.compare_lines(n, eff)
            con = effects.contributions_pair(L, Lk, cfg["sign"]); stats = effects.headline_stats(L, Lk); stats.update(compare.contrib_stats(con))
        else:
            con, stats = None, {}
            if Lk is not None: st["notes"].append("baseline missing: only the counterfactual share curves were computed and compared; effect figures and contributions are NOT_RUN")
    # ---- contribution bar charts --------------------------------------------------------------------
    if con is not None:
        for key, (vname, ylab, narrow) in BAR.items():
            n = fid[key]; ref = None if synthetic else compare.load_ref(n)
            files = plotting.plot_bars(os.path.join(figdir, f"Figure_{n}{tag}"), con[vname], CATS[key], ylab, ylim=limits(n) and limits(n).get("ylim", {}).get("axes1"), ref=ref, title=title, narrow=narrow)
            st["figures"].append(dict(fig=n, status="RAN", files=files))
            if not synthetic: st["comparison"] += compare.compare_bars(n, con[vname])
            _csv(os.path.join(tabdir, f"{example}{tag}_Figure_{n}_values.csv"), ["category", "value"], [CATS[key], con[vname]])
    if cfg.get("nonemp") and not partial:
        n = cfg["nonemp"]; ref = None if synthetic else compare.load_ref(n)
        ne = lambda LL: 100 * LL[0, :, :199].sum(axis=0) / LL[:, :, :199].sum(axis=(0, 1))
        eff_ne = (ne(L) - ne(Lk))[:effects.Q_PLOT]               # fig_diff_1: 100*nonemp - 100*nonemp_kappa, quarters 1..62
        files = plotting.plot_line1(os.path.join(figdir, f"Figure_{n}{tag}"), eff_ne, "Effect on non-employment share (pp)", ref=ref, title=title)
        st["figures"].append(dict(fig=n, status="RAN", files=files))
        _csv(os.path.join(tabdir, f"{example}{tag}_Figure_{n}_values.csv"), ["quarter", "effect_pp"], [np.arange(1, len(eff_ne) + 1), eff_ne])
        if not synthetic: st["comparison"] += compare.compare_line1(n, eff_ne)
        stats = dict(stats or {}); stats["china_manuf_ss_pp"] = -stats["eff_manuf_ss_pp"]; stats["nonemp_ss_pp"] = float(ne(L)[198] - ne(Lk)[198])
    if stats and not synthetic:
        st["comparison"] += compare.eval_targets(example, stats, "replication")
        st["headline_stats"] = {k: float(v) for k, v in stats.items()}
    for n in fid.values():
        if not any(f["fig"] == n for f in st["figures"]): st["figures"].append(dict(fig=n, status="NOT_RUN", files=[]))
    return _finish(st, out_root, example, tag)

def _finish(st, out_root, example, tag=""):
    for r in st["comparison"]:
        for k in ("ours", "reference", "abs_diff", "tol"):
            if isinstance(r.get(k), (np.floating,)): r[k] = float(r[k])
    os.makedirs(os.path.join(out_root, "status"), exist_ok=True)
    json.dump(st, open(os.path.join(out_root, "status", f"{example}{tag}.json"), "w"), indent=1, default=str)
    return st

if __name__ == "__main__":
    ex = sys.argv[1]; out = sys.argv[sys.argv.index("--out") + 1] if "--out" in sys.argv else os.path.join(paths.ROOT, "outputs")
    s = run(ex, out, auto_limits="--auto-limits" in sys.argv)
    print(f"{ex}: {s['status']}" + "".join(f"\n  missing: {m}" for m in s["missing"]))
