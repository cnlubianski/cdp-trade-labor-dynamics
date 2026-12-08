"""matplotlib re-creations of the authors' MATLAB figure functions (fig2_EX1, fig2_new, fig_diff, fig3, fig3aa, fig4, fig4_new, fig4a).
Same panel layout, colours, line styles and (optionally) the same hard-coded axis limits.
The authors' digitized curve/bars can be overlaid for visual comparison."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from . import labels as L

GREEN, BLUE, ORANGE = "#007f00", "#0000ff", "#d95319"
XT = {1: [1, 13, 25, 37, 49], 2: [2, 13, 25, 37, 49]}
XTL = ["2000", "2003:Q4", "2006:Q4", "2009:Q4", "2012:Q4"]
AXIS_OF_PANEL = {"Manufacturing": "axes4", "Services": "axes1", "W & Retail": "axes3", "Construction": "axes2"}
POS = {"Manufacturing": (0, 0), "Services": (0, 1), "W & Retail": (1, 0), "Construction": (1, 1)}
LEG = {"ex2": ("Constant Fundamentals", "with unexpected 20% growth in China TFP (00-07)"),
       "ex3": ("Actual", "With 20%less China TFP Growth (00-07)"),
       "main": ("Actual", "w/o China Shock")}

def _save(fig, stem):
    os.makedirs(os.path.dirname(stem), exist_ok=True)
    fig.savefig(stem + ".pdf"); fig.savefig(stem + ".png", dpi=130); plt.close(fig)
    return [stem + ".pdf", stem + ".png"]

OVERLAY = os.environ.get("CDP_NO_OVERLAY", "0") != "1"      # CDP_NO_OVERLAY=1: draw our curves only (used for side-by-side slides)

def plot_lines4(stem, kind, series, example, limits=None, ref=None, title=None):
    """kind: 'single' (Fig 2/8), 'pair' (Fig 14/21), 'effect' (Fig 15/22).
    series: {series_name: {panel: 1-D array of % values for quarters 1..N}}"""
    if not OVERLAY: ref = None
    fig, axs = plt.subplots(2, 2, figsize=(10, 6.2))
    x0 = 2 if kind == "effect" else 1
    for panel, (r, c) in POS.items():
        ax = axs[r, c]
        for sname, d in series.items():
            y = np.asarray(d[panel], float); x = np.arange(1, len(y) + 1)
            if kind == "effect":
                ax.plot(x, y, color=ORANGE, lw=2.2, ls="-.", label=panel)
            elif kind == "single":
                ax.plot(x, y, color=GREEN, lw=2.2, label=panel)
            else:
                lg_base, lg_cf = LEG[example]
                if sname == "baseline": ax.plot(x, y, color=GREEN, lw=2.2, label=f"{panel} - {lg_base}")
                else: ax.plot(x, y, color=BLUE, lw=2.2, ls="--", label=f"{panel} - {lg_cf}")
        if ref is not None and panel in ref["panels"]:
            from . import figspec
            cmap = figspec.FIGS[ref["figure"]]["series"]          # authors' colour -> meaning
            first = True
            for cname, sd in ref["panels"][panel]["series"].items():
                if cmap.get(cname) not in series: continue          # overlay only what we also plot
                xs = np.array(sd["x"]); ys = np.array([np.nan if v is None else v for v in sd["y"]])
                ax.plot(xs, ys, color="k", lw=0.9, ls=":", label="authors' figure (digitized)" if first else None); first = False
        ax.set_xlim(x0, 55); ax.set_xticks(XT[x0]); ax.set_xticklabels(XTL, fontsize=8)
        ax.set_xlabel("Time (quarters)", fontsize=9)
        ax.set_ylabel("Employment effects (%)" if kind == "effect" else "Employment share (%)", fontsize=9)
        if limits and AXIS_OF_PANEL[panel] in limits.get("ylim", {}):
            ax.set_ylim(*limits["ylim"][AXIS_OF_PANEL[panel]])
        ax.grid(True, lw=0.4); ax.legend(fontsize=6.5, loc="best", framealpha=0.9)
    if title: fig.suptitle(title, fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.96 if title else 1))
    return _save(fig, stem)

def plot_bars(stem, values, cats, ylabel, ylim=None, ref=None, title=None, narrow=False):
    if not OVERLAY: ref = None
    n = len(cats); fig, ax = plt.subplots(figsize=(8.5 if n < 20 else 10.5, 5.2))
    x = np.arange(1, n + 1)
    ax.bar(x, values, width=0.4 if narrow else 0.8, color=GREEN, edgecolor="k", lw=0.6, label="this replication")
    if ref is not None:
        rv = np.array([np.nan if v is None else v for v in ref["values"]], float)
        ax.plot(x, rv, "kD", ms=3.5, label="authors' figure (digitized)")
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xlim(0.5, n + 0.5); ax.set_xticks(x); ax.set_xticklabels(cats, rotation=90, fontsize=7 if n > 20 else 9)
    ax.set_ylabel(ylabel)
    if ylim: ax.set_ylim(*ylim)
    ax.grid(True, ls=":", lw=0.7); ax.legend(fontsize=8)
    if title: ax.set_title(title, fontsize=9)
    fig.tight_layout()
    return _save(fig, stem)

def plot_line1(stem, series, ylabel, ylim=None, ref=None, title=None, panel="Non-employment"):
    """single-panel effect figure (fig_diff_1.m): orange dash-dot line over quarters 2..N"""
    fig, ax = plt.subplots(figsize=(6, 4))
    y = np.asarray(series, float); x = np.arange(1, len(y) + 1)
    ax.plot(x, y, color=ORANGE, lw=2.2, ls="-.", label="this replication")
    if ref is not None and panel in ref["panels"]:
        sd = ref["panels"][panel]["series"].get("orange")
        if sd: ax.plot(np.array(sd["x"]), np.array([np.nan if v is None else v for v in sd["y"]]), color="k", lw=0.9, ls=":", label="authors' figure (digitized)")
    ax.set_xlim(2, 55); ax.set_xticks(XT[2]); ax.set_xticklabels(XTL, fontsize=8); ax.set_xlabel("Time (quarters)"); ax.set_ylabel(ylabel)
    if ylim: ax.set_ylim(*ylim)
    ax.grid(True, lw=0.4); ax.legend(fontsize=7)
    if title: ax.set_title(title, fontsize=9)
    fig.tight_layout(); return _save(fig, stem)

def plot_hist(stem, counts, edges, xlabel="Percentage change (%)", ref=None, title=None, xlim=None):
    """MATLAB histogram() look-alike (green bars, 'Density' label as in the authors' script although the y axis is a count); authors' bar tops overlaid as black steps"""
    if not OVERLAY: ref = None
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    edges = np.asarray(edges, float)
    ax.bar(edges[:-1], counts, width=np.diff(edges), align="edge", color=GREEN, edgecolor="w", lw=0.4, label="this replication (counts on the authors' bin edges)")
    if ref is not None:
        re_ = np.array(ref["edges"]); ax.stairs(ref["counts"], re_, color="k", lw=0.9, ls=":", label="authors' figure (digitized)")
    ax.set_xlabel(xlabel); ax.set_ylabel("Density"); ax.grid(True, lw=0.4)
    if xlim: ax.set_xlim(*xlim)
    ax.legend(fontsize=8)
    if title: ax.set_title(title, fontsize=9)
    fig.tight_layout(); return _save(fig, stem)
