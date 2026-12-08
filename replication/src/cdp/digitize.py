"""Digitize the authors' reference figure PDFs (vector graphics from MATLAB/FOP).

Method (no image processing, so no resolution loss beyond the PDF's own float precision):
  * axes boxes  = large white-filled rectangles,
  * y calibration = left-edge tick marks matched to the printed tick labels (linear fit),
  * x calibration = axes box edges mapped to the xlim hard-coded in the plotting .m file,
  * lines  = stroked curves, grouped by stroke colour; points on the axes boundary are clipped
             by the authors' ylim and are returned as NaN,
  * bars   = green filled rectangles; value = the edge opposite the zero baseline.
Output: reference/digitized/Figure_<n>.json
"""
import json, math, os, re, sys
import numpy as np
import pdfplumber
from . import figspec, labels

COLORS = {"green": (0.0, 0.498, 0.0), "blue": (0.0, 0.0, 1.0), "orange": (0.851, 0.325, 0.098)}

def _col(c):
    if c is None: return None
    if isinstance(c, (int, float)): c = (c,)
    return tuple(round(float(x), 2) for x in c)

def _name(c):
    c = _col(c)
    if c is None: return None
    for k, v in COLORS.items():
        if len(c) == 3 and all(abs(a - b) < 0.02 for a, b in zip(c, v)):
            return k
    return None

def _num(s):
    s = s.replace("−", "-").strip()
    try: return float(s)
    except ValueError: return None

def _axes_rects(page):
    out = []
    for r in page.rects:
        w, h = r["x1"] - r["x0"], r["bottom"] - r["top"]
        if _col(r["non_stroking_color"]) == (1.0,) and 150 < w < 560 and 60 < h < 260 and r["x0"] > 0:
            key = tuple(round(v, 1) for v in (r["x0"], r["top"], r["x1"], r["bottom"]))
            if key not in [tuple(round(v, 1) for v in (o["x0"], o["top"], o["x1"], o["bottom"])) for o in out]:
                out.append(r)
    return out

def _ycal(page, ax):
    """Return (a, b) with value = a + b * y_pdf (y measured from top), from left-edge ticks + labels."""
    ticks = sorted({round(l["top"], 2) for l in page.lines
                    if abs(l["top"] - l["bottom"]) < 0.1 and abs(l["x0"] - ax["x0"]) < 1.5 and (l["x1"] - l["x0"]) < 8
                    and ax["top"] - 0.6 <= l["top"] <= ax["bottom"] + 0.6})
    chars = [c for c in page.chars if c["upright"] and ax["x0"] - 45 < c["x1"] <= ax["x0"] + 0.5
             and ax["top"] - 8 < c["top"] < ax["bottom"] + 4]
    rows = {}
    for c in chars:
        rows.setdefault(round((c["top"] + c["bottom"]) / 2, 0), []).append(c)
    pairs = []
    for yc, cs in rows.items():
        cs.sort(key=lambda c: c["x0"])
        val = _num("".join(c["text"] for c in cs))
        if val is None: continue
        ymid = np.mean([(c["top"] + c["bottom"]) / 2 for c in cs])
        t = min(ticks, key=lambda t: abs(t - ymid)) if ticks else None
        if t is not None and abs(t - ymid) < 6:
            pairs.append((t, val))
    pairs = sorted(set(pairs))
    if len(pairs) < 2:
        raise RuntimeError(f"cannot calibrate y axis (ticks={ticks}, labels={pairs})")
    y = np.array([p[0] for p in pairs]); v = np.array([p[1] for p in pairs])
    b, a = np.polyfit(y, v, 1)
    resid = float(np.max(np.abs(a + b * y - v)))
    return a, b, pairs, resid

def digitize_lines(page, spec):
    axes = sorted(_axes_rects(page), key=lambda r: (round(r["top"] / 50), r["x0"]))
    # order: top-left, top-right, bottom-left, bottom-right
    names = {0: "Non-employment"} if spec["kind"] == "line1" else {0: "Manufacturing", 1: "Services", 2: "W & Retail", 3: "Construction"}
    xl0, xl1 = spec["xlim"]
    res = {"panels": {}}
    for i, ax in enumerate(axes):
        a, b, pairs, resid = _ycal(page, ax)
        panel = {"y_calibration_pairs": pairs, "y_calibration_max_resid": resid, "series": {}}
        curves = [c for c in page.curves if len(c["pts"]) > 10 and ax["x0"] - 1 <= c["x0"] and c["x1"] <= ax["x1"] + 1
                  and ax["top"] - 1 <= c["top"] and c["bottom"] <= ax["bottom"] + 1]
        for cv in curves:
            nm = _name(cv["stroking_color"])
            if nm is None: continue
            pts = cv["pts"]
            xs = np.array([p[0] for p in pts]); ys = np.array([p[1] for p in pts])
            xd = xl0 + (xs - ax["x0"]) / (ax["x1"] - ax["x0"]) * (xl1 - xl0)
            vals = a + b * ys
            clipped = (ys <= ax["top"] + 0.35) | (ys >= ax["bottom"] - 0.35)
            q = np.round(xd)
            keep = np.abs(xd - q) < 0.2
            d = {}
            for qq, vv, cc in zip(q[keep], vals[keep], clipped[keep]):
                d[int(qq)] = (float(vv), bool(cc))
            ks = sorted(d)
            panel["series"].setdefault(nm, {})
            panel["series"][nm] = {"x": ks, "y": [None if d[k][1] else d[k][0] for k in ks],
                                   "clipped": [d[k][1] for k in ks]}
        panel["axes_box"] = [round(ax[k], 2) for k in ("x0", "top", "x1", "bottom")]
        panel["ylim_visible"] = [float(a + b * ax["bottom"]), float(a + b * ax["top"])]
        res["panels"][names[i]] = panel
    return res

def digitize_bars(page, spec):
    axes = _axes_rects(page)
    if len(axes) != 1:
        raise RuntimeError(f"expected 1 axes box, found {len(axes)}")
    ax = axes[0]; n = len(spec["cats"])
    a, b, pairs, resid = _ycal(page, ax)
    # bars are filled rectangles; bars clipped by ylim are emitted as filled polygons (curves) instead
    cand = [dict(x0=r["x0"], x1=r["x1"], top=r["top"], bottom=r["bottom"]) for r in page.rects
            if _name(r["non_stroking_color"]) == "green"]
    cand += [dict(x0=c["x0"], x1=c["x1"], top=c["top"], bottom=c["bottom"]) for c in page.curves
             if _name(c["non_stroking_color"]) == "green" and c.get("fill") and (c["x1"] - c["x0"]) < 40]
    cand = [r for r in cand if r["x0"] >= ax["x0"] - 1 and r["x1"] <= ax["x1"] + 1]
    merged = {}
    for r in cand:
        k = int(round(((r["x0"] + r["x1"]) / 2 - ax["x0"]) / (ax["x1"] - ax["x0"]) * n + 0.5)) - 1
        m = merged.setdefault(k, dict(x0=r["x0"], x1=r["x1"], top=r["top"], bottom=r["bottom"]))
        m["top"] = min(m["top"], r["top"]); m["bottom"] = max(m["bottom"], r["bottom"])
    bars = list(merged.values())
    y0 = (0 - a) / b    # pdf-y of value 0
    vals = [None] * n; clipped = [False] * n
    for r in bars:
        cx = (r["x0"] + r["x1"]) / 2
        k = int(round((cx - ax["x0"]) / (ax["x1"] - ax["x0"]) * n + 0.5)) - 1
        if not (0 <= k < n): continue
        if abs(r["bottom"] - y0) <= abs(r["top"] - y0):     # bar rises above zero
            edge = r["top"]; clip = edge <= ax["top"] + 0.6
            if edge < ax["top"]: edge = ax["top"]
        else:
            edge = r["bottom"]; clip = edge >= ax["bottom"] - 0.6
            if edge > ax["bottom"]: edge = ax["bottom"]
        v = float(a + b * edge)
        vals[k] = v if abs(r["top"] - r["bottom"]) > 1e-6 else 0.0
        clipped[k] = bool(clip)
    return {"categories": spec["cats"], "values": vals, "clipped": clipped, "y_calibration_pairs": pairs,
            "y_calibration_max_resid": resid, "ylim_visible": [float(a + b * ax["bottom"]), float(a + b * ax["top"])]}

def _xcal(page, ax):
    """value = a + b * x_pdf from the bottom-edge tick marks and their printed labels (labels are clustered char runs below the axes)."""
    ticks = sorted({round(l["x0"], 2) for l in page.lines if abs(l["x0"] - l["x1"]) < 0.1 and abs(l["bottom"] - ax["bottom"]) < 1.0
                    and (l["bottom"] - l["top"]) < 8 and ax["x0"] - 0.6 <= l["x0"] <= ax["x1"] + 0.6})
    chars = sorted([c for c in page.chars if c["upright"] and ax["bottom"] < c["top"] < ax["bottom"] + 14], key=lambda c: c["x0"])
    runs = []
    for c in chars:
        if runs and c["x0"] - runs[-1][-1]["x1"] < 2.5: runs[-1].append(c)
        else: runs.append([c])
    pairs = []
    for r in runs:
        v = _num("".join(c["text"] for c in r))
        if v is None: continue
        xm = (r[0]["x0"] + r[-1]["x1"]) / 2; t = min(ticks, key=lambda t: abs(t - xm)) if ticks else None
        if t is not None and abs(t - xm) < 8: pairs.append((t, v))
    pairs = sorted(set(pairs))
    if len(pairs) < 2: raise RuntimeError(f"cannot calibrate x axis (ticks={ticks}, labels={pairs})")
    b, a = np.polyfit([p[0] for p in pairs], [p[1] for p in pairs], 1)
    return a, b, pairs, float(max(abs(a + b * p[0] - p[1]) for p in pairs))

def digitize_hist(page, spec):
    """MATLAB histogram(): adjacent filled green rectangles, no gaps.  Returns bin edges (axis units) and integer counts (y axis = counts)."""
    axes = _axes_rects(page)
    if len(axes) != 1: raise RuntimeError(f"expected 1 axes box, found {len(axes)}")
    ax = axes[0]; a, b, pairs, resid = _ycal(page, ax); xa, xb, xpairs, xresid = _xcal(page, ax)
    bars = sorted([r for r in page.rects if _name(r["non_stroking_color"]) == "green"], key=lambda r: r["x0"])
    y0 = (0 - a) / b
    heights = [float(abs(r["bottom"] - r["top"]) * abs(b)) for r in bars]
    edges = [float(xa + xb * bars[0]["x0"])] + [float(xa + xb * r["x1"]) for r in bars]
    return {"counts_raw": heights, "counts": [int(round(h)) for h in heights], "edges": edges, "n_bins": len(bars),
            "count_rounding_max_resid": float(max(abs(h - round(h)) for h in heights)) if heights else None,
            "y_calibration_pairs": pairs, "y_calibration_max_resid": resid, "x_calibration_pairs": xpairs, "x_calibration_max_resid": xresid,
            "ylim_visible": [float(a + b * ax["bottom"]), float(a + b * ax["top"])]}

def digitize_figure(pdf_path, spec):
    with pdfplumber.open(pdf_path) as pdf:
        page = pdf.pages[0]
        if spec["kind"] in ("lines4", "line1"): body = digitize_lines(page, spec)
        elif spec["kind"] == "hist": body = digitize_hist(page, spec)
        else: body = digitize_bars(page, spec)
    body.update({"figure": spec["fig"], "label": spec["label"], "example": spec["example"], "kind": spec["kind"],
                 "source_pdf": os.path.basename(pdf_path)})
    return body

def main(root):
    out = os.path.join(root, "reference", "digitized"); os.makedirs(out, exist_ok=True)
    ok = 0
    for n, spec in sorted(figspec.FIGS.items()):
        p = os.path.join(root, "reference", "authors_figures", f"Figure_{n}.pdf")
        try:
            d = digitize_figure(p, spec)
            json.dump(d, open(os.path.join(out, f"Figure_{n}.json"), "w"), indent=1)
            ok += 1
        except Exception as e:
            print(f"FAILED Figure_{n}: {e}")
    print(f"digitized {ok}/{len(figspec.FIGS)} reference figures -> {out}")
    return 0 if ok == len(figspec.FIGS) else 1

if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "."))
