"""Pipeline self-test on SYNTHETIC employment paths (never mixed with real results).
Exercises every figure/table/comparison code path of all four examples, so that when the authors' baseline files are
dropped into inputs/ the only thing that can change is the data."""
import os, sys, json
import numpy as np
from . import paths, run_example

def synth(seed, scale=0.35, shift=0.0):
    L0 = np.loadtxt(paths.p("inputs", "ex2", "data", "L0.csv"), delimiter=",").reshape(23, 50, order="F")
    rng = np.random.default_rng(seed); a = rng.normal(0, scale, size=(23, 50)) + shift
    T = 200; L = np.zeros((23, 50, T)); k = np.arange(T)
    for t in range(T - 1):
        L[:, :, t] = L0 * np.exp(a * (1 - np.exp(-t / 40.0)))
        L[:, :, t] /= L[:, :, t].sum()
    return L

def run(out_root):
    out = os.path.join(out_root, "selftest"); res = {}
    Lb = synth(1)
    for ex in ("ex1_const", "ex1_tv"):
        res[ex] = run_example.run(ex, out, synthetic={"L": Lb})["status"]
    for ex in ("ex2", "ex3"):
        Lk = Lb * np.exp(np.random.default_rng(7).normal(0, 0.04, size=(23, 50))[:, :, None]); Lk[:, :, :199] = Lk[:, :, :199] / Lk[:, :, :199].sum(axis=(0, 1), keepdims=True)
        Lk[:, :, 199] = 0
        res[ex] = run_example.run(ex, out, synthetic={"L": Lb, "Lk": Lk})["status"]
    nfig = sum(1 for ex in res for _ in range(1))
    bad = [ex for ex, s in res.items() if s != "RAN"]
    json.dump(res, open(os.path.join(out, "selftest_status.json"), "w"), indent=1)
    return res, bad

if __name__ == "__main__":
    r, bad = run(sys.argv[1] if len(sys.argv) > 1 else os.path.join(paths.ROOT, "outputs"))
    print(r); sys.exit(1 if bad else 0)
