"""Single source of truth: which appendix figure comes from which script, of which kind.

kind:  'lines4'  2x2 time-series panels     'bars'  one bar chart
cats:  category labels for bar charts       xlim:   x-limits hard-coded in the plotting .m file
series: for line figures, colour (as drawn by the authors) -> meaning
"""
from . import labels as L

GREEN, BLUE, ORANGE = "green", "blue", "orange"

def _f(n, ex, kind, plot_fn, desc, **kw):
    d = dict(fig=n, example=ex, kind=kind, plot_fn=plot_fn, desc=desc, label=f"S.{n}")
    d.update(kw); return d

FIGS = {}
def reg(*a, **k):
    f = _f(*a, **k); FIGS[f["fig"]] = f

# ---- Example 1.1 : constant fundamentals (Online Appendix S.1.1)
reg(2, "ex1_const", "lines4", "fig2_EX1", "Employment shares, constant 2000 fundamentals", xlim=(1, 55), series={GREEN: "baseline"})
reg(3, "ex1_const", "bars", "fig3", "Sectoral contribution to manufacturing decline", cats=L.MANUF12)
reg(4, "ex1_const", "bars", "fig4", "Regional contribution to manufacturing decline (%)", cats=L.STATES50)
reg(5, "ex1_const", "bars", "fig4_new", "Regional contribution normalised by employment share", cats=L.STATES50)
reg(6, "ex1_const", "bars", "fig3aa", "Sectoral contribution to non-manufacturing increase", cats=L.NONMANUF10)
reg(7, "ex1_const", "bars", "fig4a", "Regional contribution to non-manufacturing increase", cats=L.STATES50)
# ---- Example 1.2 : time-varying fundamentals (S.1.2)
reg(8, "ex1_tv", "lines4", "fig2_EX1", "Employment shares, 2000-2007 actual fundamentals", xlim=(1, 55), series={GREEN: "baseline"})
reg(9, "ex1_tv", "bars", "fig3", "Sectoral contribution to manufacturing decline", cats=L.MANUF12)
reg(10, "ex1_tv", "bars", "fig4", "Regional contribution to manufacturing decline (%)", cats=L.STATES50)
reg(11, "ex1_tv", "bars", "fig4_new", "Regional contribution normalised by employment share", cats=L.STATES50)
reg(12, "ex1_tv", "bars", "fig3aa", "Sectoral contribution to non-manufacturing increase", cats=L.NONMANUF10)
reg(13, "ex1_tv", "bars", "fig4a", "Regional contribution to non-manufacturing increase", cats=L.STATES50)
# ---- Example 2 : unexpected +20%/yr Chinese TFP vs constant fundamentals (S.2)
reg(14, "ex2", "lines4", "fig2_new", "Employment shares: baseline vs +20% China TFP", xlim=(1, 55), series={GREEN: "baseline", BLUE: "counterfactual"})
reg(15, "ex2", "lines4", "fig_diff", "Effect on employment shares (counterfactual - baseline)", xlim=(2, 55), series={ORANGE: "effect"})
reg(16, "ex2", "bars", "fig3", "Sectoral contribution to manufacturing decline", cats=L.MANUF12)
reg(17, "ex2", "bars", "fig4", "Regional contribution to manufacturing decline (%)", cats=L.STATES50)
reg(18, "ex2", "bars", "fig4_new", "Regional contribution normalised by employment share", cats=L.STATES50)
reg(19, "ex2", "bars", "fig3aa", "Sectoral contribution to non-manufacturing increase", cats=L.NONMANUF10)
reg(20, "ex2", "bars", "fig4", "Regional contribution to non-manufacturing increase", cats=L.STATES50)
# ---- Example 3 : 20% less Chinese TFP growth vs actual (S.3)
reg(21, "ex3", "lines4", "fig2_new", "Employment shares: actual vs 20% less China TFP growth", xlim=(1, 55), series={GREEN: "baseline", BLUE: "counterfactual"})
reg(22, "ex3", "lines4", "fig_diff", "Effect on employment shares (counterfactual - baseline)", xlim=(2, 55), series={ORANGE: "effect"})
reg(23, "ex3", "bars", "fig3", "Sectoral contribution to manufacturing increase", cats=L.MANUF12)
reg(24, "ex3", "bars", "fig4", "Regional contribution to manufacturing increase (%)", cats=L.STATES50)
reg(25, "ex3", "bars", "fig4_new", "Regional contribution normalised by employment share", cats=L.STATES50)
reg(26, "ex3", "bars", "fig3aa", "Sectoral contribution to non-manufacturing", cats=L.NONMANUF10)
reg(27, "ex3", "bars", "fig4", "Regional contribution to non-manufacturing (%)", cats=L.STATES50)

# ---- main paper (Employment_effects.m, Figures 1-6, 9, A8.1): 'time-varying baseline (actual) vs counterfactual economy WITHOUT the China shock'.
# Figure numbers are offset by 100 (A8.1 -> 181) so they cannot clash with the appendix figures S.2-S.27.
def regm(n, label, *a, **k): reg(n, *a, label=label, **k)
regm(181, "Fig. A8.1", "main", "lines4", "fig2_new", "Employment shares: actual vs without the China shock", xlim=(1, 55), series={GREEN: "baseline", BLUE: "counterfactual"})
regm(101, "Fig. 1", "main", "lines4", "fig_diff", "Effect of the China shock on employment shares (actual - without shock)", xlim=(2, 55), series={ORANGE: "effect"})
regm(102, "Fig. 2", "main", "bars", "fig3", "Sectoral contribution to the manufacturing decline due to the China shock", cats=L.MANUF12)
regm(103, "Fig. 3", "main", "bars", "fig4", "Regional contribution to the manufacturing decline (%)", cats=L.STATES50)
regm(104, "Fig. 4", "main", "bars", "fig4_new", "Regional contribution normalised by employment share", cats=L.STATES50)
regm(105, "Fig. 5", "main", "bars", "fig3aa", "Sectoral contribution to the non-manufacturing increase", cats=L.NONMANUF10)
regm(106, "Fig. 6", "main", "bars", "fig4", "Regional contribution to the non-manufacturing increase (%)", cats=L.STATES50)
regm(109, "Fig. 9", "main", "line1", "fig_diff_1", "Effect of the China shock on the non-employment share", xlim=(2, 55), series={ORANGE: "effect"})

# ---- main paper welfare (Welfare_effects.m, Adjustment_costs.m): histograms of the welfare change / adjustment cost over labor markets (kind 'hist': integer counts, edges set by min/max)
regm(110, "Fig. 10", "welfare", "hist", "Welfare_effects", "Welfare change of the China shock, all 1,150 labor markets (%)")
regm(192, "Fig. WM", "welfare", "hist", "Welfare_effects", "Welfare change, manufacturing labor markets (%)")
regm(193, "Fig. WS", "welfare", "hist", "Welfare_effects", "Welfare change, non-manufacturing labor markets (%)")
regm(114, "Fig. 14", "welfare", "hist", "Adjustment_costs", "Adjustment costs as a share of the long-run welfare gain, all labor markets (%)")
regm(190, "Fig. ACM", "welfare", "hist", "Adjustment_costs", "Adjustment costs, manufacturing (%)")
regm(191, "Fig. ACS", "welfare", "hist", "Adjustment_costs", "Adjustment costs, non-manufacturing (%)")
regm(113, "Fig. 13", "welfare", "bars", "Welfare_effects", "Welfare change in the rest of the world (%)", cats=L.ROW36)

def by_example(ex):
    return [FIGS[k] for k in sorted(FIGS) if FIGS[k]["example"] == ex]
