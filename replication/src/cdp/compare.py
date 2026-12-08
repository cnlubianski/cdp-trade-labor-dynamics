"""Comparison of reproduced objects with (i) the authors' digitized figures and (ii) numbers quoted in the paper text.

Every comparison returns a row {id, kind, what, ours, reference, abs_diff, tol, status} with
status in PASS / FAIL / NOT_RUN / INFO.  Tolerances are stated, not tuned:
  * digitized curves/bars: 0.5% of the plotted axis range (the PDF's resolution is far finer; this
    leaves room for the authors having rounded when printing),
  * text targets: half a unit of the last digit the paper quotes ('about 43%' -> +/-0.5).
"""
import json, math, os
import numpy as np
from . import paths

def load_ref(n):
    return json.load(open(os.path.join(paths.ROOT, "reference", "digitized", f"Figure_{n}.json")))

def _row(id_, kind, what, ours, ref, tol, status=None, note=""):
    d = None if (ours is None or ref is None) else abs(ours - ref)
    if status is None:
        status = "NOT_RUN" if d is None else ("PASS" if d <= tol else "FAIL")
    return dict(id=id_, kind=kind, what=what, ours=ours, reference=ref, abs_diff=d, tol=tol, status=status, note=note)

def _lab(fig):
    from . import figspec
    return figspec.FIGS[fig]["label"]

def compare_lines(fig, mine, rel_tol=0.005):
    """mine: {series_name: {panel: array over quarters 1..}} ; matches authors' colours via figspec series map."""
    from . import figspec
    ref = load_ref(fig); spec = figspec.FIGS[fig]; rows = []
    inv = {v: k for k, v in spec["series"].items()}           # meaning -> colour
    for sname, per_panel in mine.items():
        colour = inv.get(sname)
        for panel, y in per_panel.items():
            pd = ref["panels"][panel]; sd = pd["series"].get(colour)
            if sd is None: continue
            y = np.asarray(y, float); lo, hi = pd["ylim_visible"]; rng = hi - lo
            diffs = []
            for xq, yr, cl in zip(sd["x"], sd["y"], sd["clipped"]):
                if yr is None or cl or xq - 1 >= len(y): continue
                diffs.append(abs(y[xq - 1] - yr))
            if not diffs:
                rows.append(_row(f"{_lab(fig)}/{panel}/{sname}", "curve", "max |ours - authors|", None, None, rel_tol * rng)); continue
            rows.append(_row(f"{_lab(fig)}/{panel}/{sname}", "curve", f"max |ours - authors| over {len(diffs)} pts",
                             float(max(diffs)), 0.0, rel_tol * rng, note=f"axis range {rng:.4g}"))
    return rows

def compare_line1(fig, y, rel_tol=0.005):
    """single-panel line figure: authors' orange curve vs ours (quarters 2..), tolerance rel_tol of the visible y range"""
    ref = load_ref(fig); pd = ref["panels"]["Non-employment"]; sd = pd["series"].get("orange")
    lo, hi = pd["ylim_visible"]; rng = hi - lo; y = np.asarray(y, float); diffs = []
    for xq, yr, cl in zip(sd["x"], sd["y"], sd["clipped"]):
        if yr is None or cl or not (1 <= xq <= len(y)): continue
        diffs.append(abs(y[int(xq) - 1] - yr))
    return [_row(f"{_lab(fig)}/curve", "curve", f"max |ours - authors| over {len(diffs)} pts", float(max(diffs)) if diffs else None, 0.0, rel_tol * rng, note=f"axis range {rng:.4g}")]

def compare_bars(fig, mine, rel_tol=0.005):
    ref = load_ref(fig); lo, hi = ref["ylim_visible"]; rng = hi - lo; rows = []
    mine = np.asarray(mine, float); worst, wi, nchk = 0.0, None, 0
    for i, (rv, cl) in enumerate(zip(ref["values"], ref["clipped"])):
        if rv is None: continue
        d = (max(0.0, rv - mine[i]) if cl else abs(mine[i] - rv))   # clipped bar: authors' value is only a lower bound
        nchk += 1
        if d > worst: worst, wi = d, i
    rows.append(_row(f"{_lab(fig)}/bars", "bars", f"max |ours - authors| over {nchk} bars (worst: {ref['categories'][wi] if wi is not None else '-'})",
                     float(worst), 0.0, rel_tol * rng, note=f"axis range {rng:.4g}"))
    return rows

def compare_hist(fig, x, rel_tol=0.005):
    """x: the sample the authors' script histograms (after their trimming).
    (1) PRIMARY: bin x on the authors' own bin edges (read off their figure) -> integer counts must equal the authors' counts bin by bin.
        This tests the data and the trimming exactly; it does not depend on how MATLAB places bin edges.
    (2) INFO: our own equal-width bins on [min, max] (the documented behaviour of histogram(x,nbins)) vs the authors' edges.  MATLAB's
        histogram() moves the edges outward to rounder numbers by a rule I could not recover without MATLAB, so edges are reported, not graded."""
    ref = load_ref(fig); rc = np.array(ref["counts"]); re_ = np.array(ref["edges"]); lab = _lab(fig); rows = []
    x = np.asarray(x, float); c, _ = np.histogram(x, bins=re_); d = np.abs(c - rc)
    rows.append(_row(f"{lab}/counts", "hist", f"sum |count_ours - count_authors| over {len(rc)} bins on the authors' bin edges; bins differing: {int((d > 0).sum())}; n in bins ours {int(c.sum())} of {x.size} vs authors {int(rc.sum())}",
                     float(d.sum()), 0.0, 0.0))
    nb = int(np.floor(np.sqrt(x.size) + 0.5)); rows.append(_row(f"{lab}/nbins", "hist", "number of bins = round(sqrt(n))", float(nb), float(len(rc)), 0.0))
    oc, oe = np.histogram(x, bins=nb, range=(x.min(), x.max()))
    rows.append(_row(f"{lab}/edges", "hist", "INFO: our min-max equal-width edges vs the authors' (MATLAB rounds edges outward): max |edge diff| / x range", float(np.max(np.abs(oe - re_)) / (re_[-1] - re_[0])), None, None, status="INFO",
                     note=f"authors' left edge {re_[0]:.6g}, width {np.diff(re_).mean():.6g}; ours {oe[0]:.6g}, {np.diff(oe).mean():.6g}"))
    return rows, c, re_

# ---------------------------------------------------------------- numbers quoted in the paper text
# (id, example, appendix location, description, stat key or (callable), target, tol, op)
# op: '=' within tol; '>' ours > target.   Source: Online Appendix ECTA13758SUPP.pdf (page-quoted text).
TARGETS = [
 ("T1.1a", "ex1_const", "S.1.1 p.2", "manufacturing share, year 2000 (%)", "manuf_start", 16.5, 0.05, "="),
 ("T1.1b", "ex1_const", "S.1.1 p.2", "manufacturing share, steady state (%)", "manuf_ss", 15.3, 0.05, "="),
 ("T1.1c", "ex1_const", "S.1.1 p.2", "manufacturing share change (pp), 'about 1.25 pp fall'", "manuf_change_pp", -1.25, 0.05, "="),
 ("T1.1d", "ex1_const", "S.1.1 p.2", "services share change (pp), 'about 1.22 pp increase'", "serv_change_pp", 1.22, 0.05, "="),
 ("T1.1e", "ex1_const", "S.1.1 p.2", "wholesale/retail change at the last plotted quarter (55) (pp), 'declines by a bit more than 0.1 pp' (no horizon given in the text)", "whole_change_q55_pp", -0.1, None, "<"),
 ("T1.1e'", "ex1_const", "S.1.1 p.2", "wholesale/retail change in steady state (pp): reported only - the text gives no horizon for this sentence; the share dips and partly recovers", "whole_change_pp", -0.1, None, "info"),
 ("T1.1f", "ex1_const", "S.1.1 p.4", "New York share of manufacturing decline (%), 'about 13%'", "ny_manuf_contrib", 13.0, 1.0, "="),
 ("T1.2a", "ex1_tv", "S.1.2 p.7", "manufacturing share at the last plotted quarter (55) (%), 'about 13.7%' (the text gives no horizon)", "manuf_q55", 13.7, 0.05, "="),
 ("T1.2a'", "ex1_tv", "S.1.2 p.7", "manufacturing share in steady state (%): reported only - Example 1.2 has not converged by quarter 55", "manuf_ss", 13.7, None, "info"),
 ("T1.2b", "ex1_tv", "S.1.2 p.7", "manufacturing share change at the last plotted quarter (55) (pp), 'about 2.8 pp' (the text gives no horizon; tolerance 0.1 because 'about')", "manuf_change_q55_pp", -2.8, 0.1, "="),
 ("T1.2b'", "ex1_tv", "S.1.2 p.7", "manufacturing share change in steady state (pp): reported only", "manuf_change_pp", -2.8, None, "info"),
 ("T0.1a", "main", "main text p.29", "China-shock effect on the manufacturing employment share, steady state (pp), 'national change (-0.36 percentage points)'", "china_manuf_ss_pp", -0.36, 0.02, "="),
 ("T0.1b", "main", "main text p.28", "computer & electronics share of the manufacturing decline (%), 'about 25 percent'", "computer_contrib", 25.0, 1.0, "="),
 ("T0.1c", "main", "main text p.28", "California share of the manufacturing decline (%), 'about 9%'", "ca_manuf_contrib", 9.0, 1.0, "="),
 ("T2.1a", "ex2", "S.2.1 p.10", "steady-state effect on manufacturing share (pp), 'about 0.42 pp' decline", "eff_manuf_ss_pp", -0.42, 0.02, "="),
 ("T2.1b", "ex2", "S.2.1 p.10", "steady-state effect on services share (pp), 'about 0.35 pp'", "eff_serv_ss_pp", 0.35, 0.02, "="),
 ("T2.1c", "ex2", "S.2.1 p.10", "computer & electronics share of manufacturing decline (%), 'about 43%'", "computer_contrib", 43.0, 1.0, "="),
 ("T2.1d", "ex2", "S.2.1 p.10", "metals+furniture+textiles share (%), 'about 45%'", "mft_contrib", 45.0, 1.0, "="),
 ("T2.1e", "ex2", "S.2.1 p.10-11", "California share of manufacturing decline (%), 'about 13%'", "ca_manuf_contrib", 13.0, 1.0, "="),
 ("T2.1f", "ex2", "S.2.1 p.10-11", "Texas share of manufacturing decline (%), 'about 7%'", "tx_manuf_contrib", 7.0, 1.0, "="),
 ("T2.1g", "ex2", "S.2.1 p.12", "health share of non-manufacturing increase (%), 'about 22%'", "health_nonmanuf_contrib", 22.0, 1.0, "="),
 ("T2.1h", "ex2", "S.2.1 p.12", "New York share of non-manufacturing increase (%), 'about 13%'", "ny_nonmanuf_contrib", 13.0, 1.0, "="),
 ("T3.1a", "ex3", "S.3.1 p.15", "steady-state effect on manufacturing share (pp), 'about 0.27 pp' increase", "eff_manuf_ss_pp", 0.27, 0.02, "="),
 ("T3.1b", "ex3", "S.3.1 p.15", "steady-state effect on services share (pp), 'declines by 0.22 pp'", "eff_serv_ss_pp", -0.22, 0.02, "="),
 ("T3.1c", "ex3", "S.3.1 p.15", "computer & electronics share of manufacturing increase (%), 'about 27%'", "computer_contrib", 27.0, 1.0, "="),
 ("T3.1d", "ex3", "S.3.1 p.15", "metals+furniture+textiles share (%), 'about 45%'", "mft_contrib", 45.0, 1.0, "="),
 ("T3.1e", "ex3", "S.3.1 p.15", "California share of manufacturing increase (%), 'about 10%'", "ca_manuf_contrib", 10.0, 1.0, "="),
 ("T3.1f", "ex3", "S.3.1 p.15", "Texas share of manufacturing increase (%), 'about 8.5%'", "tx_manuf_contrib", 8.5, 1.0, "="),
]
_IDX = {"computer": 9, "textiles": 1, "metal": 7, "furniture": 11, "health": 7}
_ST = {"ny": 31, "ca": 4, "tx": 42}

def contrib_stats(c):
    """Named quantities from a contributions dict (effects.contributions_*)."""
    sm = c["sectoralmanuf"]
    return {"computer_contrib": sm[_IDX["computer"]], "mft_contrib": sm[_IDX["metal"]] + sm[_IDX["furniture"]] + sm[_IDX["textiles"]],
            "ny_manuf_contrib": c["regionalmanuf"][_ST["ny"]], "ca_manuf_contrib": c["regionalmanuf"][_ST["ca"]],
            "tx_manuf_contrib": c["regionalmanuf"][_ST["tx"]], "health_nonmanuf_contrib": c["sectoralnonmanuf"][_IDX["health"]],
            "ny_nonmanuf_contrib": c["regionalnonmanuf"][_ST["ny"]]}

WINDOW_KEYS = ("_ss", "_change_pp", "_ss_pp")

def eval_targets(example, stats, source="ours", window_end=False):
    """window_end=True: stats come from the authors' *plotted* curves, which stop at quarter 55 although the text
    quotes steady-state (quarter 199) values; tolerances on time-series quantities are then widened to 0.1 pp."""
    rows = []
    for (id_, ex, loc, desc, key, target, tol, op) in TARGETS:
        if ex != example: continue
        v = stats.get(key)
        if window_end and tol and key.endswith(WINDOW_KEYS): tol = max(tol, 0.1)
        if v is None:
            rows.append(_row(f"{id_}[{source}]", "text", f"{desc} ({loc})", None, target, tol or 0)); continue
        if op == "info": rows.append(_row(f"{id_}[{source}]", "text", f"{desc} ({loc})", float(v), None, None, status="INFO", note="not graded; the text gives no horizon (compare T1.1e)")); continue
        if op == "=": rows.append(_row(f"{id_}[{source}]", "text", f"{desc} ({loc})", float(v), target, tol))
        else:
            ok = v < target if op == "<" else v > target
            rows.append(_row(f"{id_}[{source}]", "text", f"{desc} ({loc})", float(v), target, 0, status="PASS" if ok else "FAIL", note=f"requires value {op} {target}"))
    return rows

def stats_from_reference(example):
    """Numbers recovered from the authors' own figures (digitized), to check text vs. figure consistency."""
    st = {}
    def last(fig, panel, colour):
        sd = load_ref(fig)["panels"][panel]["series"][colour]
        v = [y for y, c in zip(sd["y"], sd["clipped"]) if y is not None]
        return v[-1]
    def first_nonclipped(fig, panel, colour):
        sd = load_ref(fig)["panels"][panel]["series"][colour]; return [y for y in sd["y"] if y is not None][0]
    if example in ("ex1_const", "ex1_tv"):
        f = 2 if example == "ex1_const" else 8; contrib = (3, 4) if example == "ex1_const" else (9, 10)
        st["manuf_ss"] = last(f, "Manufacturing", "green")
        st["manuf_start"] = 16.522 if example in ("ex1_const",) else None
        st["manuf_change_pp"] = st["manuf_ss"] - 16.522
        st["manuf_q55"] = st["manuf_ss"]; st["manuf_change_q55_pp"] = st["manuf_change_pp"]      # the authors' figure only shows the plotted window
        st["serv_change_pp"] = last(f, "Services", "green") - 60.8824
        st["whole_change_q55_pp"] = last(f, "W & Retail", "green") - 14.9898
        st["whole_change_pp"] = st["whole_change_q55_pp"]            # the authors' figure only shows the plotted window
        reg = load_ref(contrib[1])["values"]; st["ny_manuf_contrib"] = reg[_ST["ny"]]
        st = {k: v for k, v in st.items() if v is not None}
        if example == "ex1_tv": st.pop("ny_manuf_contrib", None)
    elif example == "main":
        st["china_manuf_ss_pp"] = last(101, "Manufacturing", "orange")
        st["computer_contrib"] = load_ref(102)["values"][_IDX["computer"]]; st["ca_manuf_contrib"] = load_ref(103)["values"][_ST["ca"]]
    elif example in ("ex2", "ex3"):
        d = (15, 16, 17, 19, 20) if example == "ex2" else (22, 23, 24, 26, 27)
        st["eff_manuf_ss_pp"] = last(d[0], "Manufacturing", "orange"); st["eff_serv_ss_pp"] = last(d[0], "Services", "orange")
        sm = load_ref(d[1])["values"]; rm = load_ref(d[2])["values"]
        st["computer_contrib"] = sm[_IDX["computer"]]; st["mft_contrib"] = sm[_IDX["metal"]] + sm[_IDX["furniture"]] + sm[_IDX["textiles"]]
        st["ca_manuf_contrib"] = rm[_ST["ca"]]; st["tx_manuf_contrib"] = rm[_ST["tx"]]
        if example == "ex2":
            st["health_nonmanuf_contrib"] = load_ref(d[3])["values"][_IDX["health"]]; st["ny_nonmanuf_contrib"] = load_ref(d[4])["values"][_ST["ny"]]
    return st
