"""Employment-share and contribution calculations, ported line by line from the authors'
Example_1_*.m / Example_2.m / Employment_effects_Example_3.m.

Index convention: MATLAB t=1..199 -> Python 0..198.  MATLAB `L(:,:,199)` (steady state) -> index 198.
L has shape (23, 50, T): row 0 = non-employment, rows 1..22 = sectors (1-12 manufacturing,
13 trade, 14 construction, 15-22 other services), columns = 50 U.S. states.
"""
import numpy as np

T_USE = 199       # MATLAB `Time=199`
T_SS = 198        # MATLAB L(:,:,199)
Q_PLOT = 62                        # MATLAB `ll = 62` quarters plotted
Q_PLOT_END = 55                    # x-axis limit [1 55] of the authors' share figures
MANUF, WHOLE, CONST, SERV, NONMANUF = slice(0, 12), 12, 13, slice(14, 22), slice(12, 22)

def shares(L):
    """share_emp(:,:,t)=emp/sum(emp) over the 22 employment sectors (non-employment excluded)."""
    emp = L[1:23, :, :T_USE]
    share = emp / emp.sum(axis=(0, 1))
    return dict(
        share_emp=share,
        manuf=share[MANUF].sum(axis=(0, 1)), whole=share[WHOLE].sum(axis=0), const=share[CONST].sum(axis=0),
        serv=share[SERV].sum(axis=(0, 1)), nonmanuf=share[NONMANUF].sum(axis=(0, 1)),
        unemp=L[0, :, :T_USE].sum(axis=0) / L[:, :, :T_USE].sum(axis=(0, 1)))

def _ss_share(L):
    e = L[1:23, :, T_SS]; return e / e.sum()          # (22,50)

def _decomp(share_a, share_b, rows):
    """Sector (rows) and state contributions to change a->b of an aggregate; returns (chg_j, chg_n)."""
    return (share_b[rows].sum(axis=1) - share_a[rows].sum(axis=1),
            share_b[rows].sum(axis=0) - share_a[rows].sum(axis=0))

def _pct(chg): return 100 * chg / chg.sum()

def contributions_single(L):
    """Examples 1.1 / 1.2: change from t=1 to the steady state of one economy."""
    s0 = shares(L)["share_emp"][:, :, 0]; ss = _ss_share(L)
    out = {}
    cj, cn = _decomp(s0, ss, MANUF);    out["sectoralmanuf"], out["regionalmanuf"] = _pct(cj), _pct(cn)
    cj, cn = _decomp(s0, ss, NONMANUF); out["sectoralnonmanuf"], out["regionalnonmanuf"] = _pct(cj), _pct(cn)
    out.update(_norm(L, out["regionalmanuf"]))
    return out

def contributions_pair(L, Lk, sign, base_t=1):
    """Examples 2 / 3: contribution of each sector/state to the baseline-vs-counterfactual difference.
    MATLAB: china_effect = chg_cf - chg_base  (Example 2, sign=+1);  -(chg_cf - chg_base) (Example 3, sign=-1);
    both measured from the baseline share at t=2 (base_t=1), which cancels out of the difference.
    The overall sign cancels in the percentage (ratio) -- verified in tests."""
    s0 = shares(L)["share_emp"][:, :, base_t]; ss, ssk = _ss_share(L), _ss_share(Lk)
    out = {}
    for rows, nm in ((MANUF, "manuf"), (NONMANUF, "nonmanuf")):
        cj, cn = _decomp(s0, ss, rows); ckj, ckn = _decomp(s0, ssk, rows)
        out["sectoral" + nm] = _pct(sign * (ckj - cj)); out["regional" + nm] = _pct(sign * (ckn - cn))
    out.update(_norm(L, out["regionalmanuf"]))
    return out

def _norm(L, regionalmanuf):
    regemp = L[1:23, :, 0].sum(axis=0); sh = regemp / regemp.sum()
    return {"regionalmanuf_norm": regionalmanuf / (100 * sh)}

def steady_state_effect_pp(L, Lk):
    """100*(cf - base) steady-state share by group, in percentage points  (= the last point of Fig. S.15 / S.22)."""
    a, b = shares(L), shares(Lk)
    return {g: 100 * (b[g][T_SS] - a[g][T_SS]) for g in ("manuf", "serv", "whole", "const")}

def series_pct(L, q=Q_PLOT):
    s = shares(L); return {g: 100 * s[g][:q] for g in ("manuf", "serv", "whole", "const")}

def headline_stats(L, Lk=None):
    """Quantities quoted in the appendix text (used by compare.py)."""
    s = shares(L); st = {}
    for g in ("manuf", "serv", "whole", "const"):
        st[f"{g}_start"] = 100 * s[g][0]; st[f"{g}_ss"] = 100 * s[g][T_SS]
        st[f"{g}_change_pp"] = 100 * (s[g][T_SS] - s[g][0])
        st[f"{g}_change_q55_pp"] = 100 * (s[g][Q_PLOT_END - 1] - s[g][0])
        st[f"{g}_q55"] = 100 * s[g][Q_PLOT_END - 1]       # last quarter drawn in the authors' share figures
        st[f"{g}_trough_pp"] = 100 * (np.min(s[g][:Q_PLOT]) - s[g][0])           # most negative change within the plotted 62 quarters
    if Lk is not None:
        for g, v in steady_state_effect_pp(L, Lk).items(): st[f"eff_{g}_ss_pp"] = v
    return st
