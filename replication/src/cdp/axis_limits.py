"""Extract the axis limits hard-coded in the authors' plotting functions (fig2_EX1.m, fig3.m, ...),
so that our figures use exactly the same axes -- parsed, not transcribed by hand.
Only *uncommented* xlim/ylim calls count; commented ones mean MATLAB chose the limits automatically."""
import glob, json, os, re, sys
from . import paths

RX = re.compile(r"^\s*(xlim|ylim)\(\s*axes(\d)\s*,\s*\[\s*([-\d.eE+]+)\s+([-\d.eE+]+)\s*\]\s*\)\s*;")

def parse_file(fp):
    out = {"xlim": {}, "ylim": {}}
    for line in open(fp, errors="replace"):
        if line.lstrip().startswith("%"): continue
        m = RX.match(line)
        if m:
            out[m.group(1)]["axes" + m.group(2)] = [float(m.group(3)), float(m.group(4))]
    return out

def build(root=None):
    root = root or paths.ROOT
    res = {}
    for ex in ("ex1_const", "ex1_tv", "ex2", "ex3", "main"):
        for fp in sorted(glob.glob(os.path.join(root, "inputs", ex, "matlab", "fig*.m"))):
            fn = os.path.splitext(os.path.basename(fp))[0]
            res.setdefault(ex, {})[fn] = parse_file(fp)
    return res

def load(root=None):
    fp = os.path.join(root or paths.ROOT, "config", "axis_limits.json")
    return json.load(open(fp))

def write(root=None):
    r = build(root)
    fp = os.path.join(root or paths.ROOT, "config", "axis_limits.json")
    json.dump(r, open(fp, "w"), indent=1, sort_keys=True)
    print("wrote", fp, {k: len(v) for k, v in r.items()})
    return r

if __name__ == "__main__":
    write()
