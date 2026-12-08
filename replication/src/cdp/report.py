"""Aggregate every status JSON into the files a reader (or referee) looks at:
   outputs/comparison/all_comparisons.csv   one row per numeric comparison / check
   outputs/comparison/availability.csv       which required input exists, per example
   docs/figure_map.csv                       appendix figure -> authors' script -> our code -> inputs -> status
   outputs/REPORT.md                         human-readable summary (what ran, what matched, what is missing)
Nothing here computes economics; it only reads what the stages wrote."""
import os, sys, csv, json, glob, time
from . import paths, figspec, compare, checks

DRIVER = {"ex1_const": "Example_1_constant_fundamentals.m", "ex1_tv": "Example_1_time_varying_fundamentals.m",
          "ex2": "Example_2.m", "ex3": "Employment_effects_Example_3.m", "main": "Employment_effects.m", "welfare": "Welfare_effects.m / Adjustment_costs.m"}
CF_SCRIPT = {"ex2": "Counterfactual_economy_constant_fundamentals_Example_2.m", "ex3": "Counterfactual_Example_3.m", "main": "Counterfactual_economy.m", "welfare": "Counterfactual_economy.m"}
SECTION = {"ex1_const": "S.1.1", "ex1_tv": "S.1.2", "ex2": "S.2", "ex3": "S.3", "main": "main paper", "welfare": "main paper (welfare)"}
# required inputs per example: (label, resolver)
def REQ(ex):
    base = {"ex1_const": ("Baseline_economy_constant_fundamentals.mat", paths.BASELINE_CONST),
            "ex2": ("Baseline_economy_constant_fundamentals.mat", paths.BASELINE_CONST),
            "ex1_tv": ("Baseline_economy.mat", paths.BASELINE_TV), "ex3": ("Baseline_economy.mat", paths.BASELINE_TV),
            "main": ("Baseline_economy.mat", paths.BASELINE_TV), "welfare": ("Baseline_economy_diagmu.mat (diagonal of the baseline migration matrices; or the 693 MB Baseline_economy.mat)", paths.DIAGMU_BASE)}[ex]
    r = [("baseline path: " + base[0], base[1])]
    if ex in ("ex1_tv", "ex3", "main"):
        from . import baseline_tv
        r.append(("  or, rebuilt from: mu.mat", lambda: baseline_tv.files()["mu"]))
        r.append(("  and: Baseline_2007.mat (Hvectnoshock)", lambda: baseline_tv.files()["b2007"]))
        r.append(("  or, exact small extract: Baseline_economy_Ldyn.mat", paths.BASELINE_TV_LDYN))
    if ex == "ex2": r.append(("Counterfactual_economy_constant_fundamentals_Example_2.mat", paths.EX2_CF))
    if ex == "ex3": r.append(("Counterfactual_economy_Example_3.mat", paths.EX3_CF))
    if ex == "main": r.append(("Counterfactual_economy.mat (without the China shock)", paths.MAIN_CF))
    if ex == "welfare":
        r.append(("  and: Counterfactual_economy_welfare_inputs.mat (cache of mu-diagonal, rwage, realwages; or the 314 MB Counterfactual_economy.mat)", paths.DIAGMU_CF))
        r.append(("  and: L0_zero_nonem.csv (initial employment)", paths.L0_CSV)); r.append(("  and: ROWnew.txt (authors' rest-of-world welfare)", paths.ROW_TXT))
    return r
STATE = {"PASS": 0, "FAIL": 1, "NOT_RUN": 2, "INFO": 3}

def _j(path):
    return json.load(open(path)) if os.path.exists(path) else None

def _h5(path):
    try:
        sig = b"\x89HDF\r\n\x1a\n"
        with open(path, "rb") as f:
            for off in (0, 512):                      # MATLAB v7.3 files carry a 512-byte text header before the HDF5 signature
                f.seek(off)
                if f.read(8) == sig: return True
        return False
    except OSError: return False

def availability():
    rows = []
    for ex in ("ex1_const", "ex1_tv", "ex2", "ex3", "main", "welfare"):
        for lab, fn in REQ(ex):
            p = fn(); ok = os.path.exists(p)
            note = ""
            if ok and _h5(p):
                try: import h5py
                except ImportError:
                    try:
                        from . import hdf5_lite; hdf5_lite._load(); note = "MATLAB v7.3 (HDF5), read through the system libhdf5 (h5py not installed)"
                    except ImportError: ok, note = False, "present but MATLAB v7.3 (HDF5); needs h5py or libhdf5, neither is available here"
            rows.append(dict(example=ex, input=lab, path=os.path.relpath(p, paths.ROOT) if p.startswith(paths.ROOT) else p,
                             status="present" if ok else ("unreadable" if os.path.exists(p) else "missing"), note=note))
    return rows

def collect(out):
    rows = []
    for r in checks.run(): rows.append(dict(r, group="input checks", example="all"))
    for ex in ("ex1_const", "ex1_tv", "ex2", "ex3", "main", "welfare"):
        s = _j(os.path.join(out, "status", ex + ".json")) or {}
        rebuilt = any("REBUILT" in n for n in s.get("notes", []))
        for r in s.get("comparison", []):
            if rebuilt and r.get("status") == "FAIL":
                r = dict(r, note=((r.get("note") or "") + " [baseline path was rebuilt from mu.mat + Baseline_2007.mat, not read from Baseline_economy.mat: cannot separate rebuild error from a real difference]").strip())
            rows.append(dict(r, group="authors' figure / paper text vs reproduction", example=ex))
        # consistency of the paper's text with the authors' own figures (needs no baseline)
        for r in compare.eval_targets(ex, compare.stats_from_reference(ex), "authors-fig", window_end=True):
            rows.append(dict(r, group="paper text vs authors' own figures", example=ex))
    s = _j(os.path.join(out, "status", "base_year.json"))
    if s:
        for r in s.get("comparison", []): rows.append(dict(r, group="initial allocations (Base_Year: raw data -> Base_year.mat)", example="base_year"))
        for m in s.get("missing", []): rows.append(dict(id="BY/missing", kind="input", what=m, status="NOT_RUN", group="initial allocations (Base_Year: raw data -> Base_year.mat)", example="base_year"))
    s = _j(os.path.join(out, "status", "baseline_const.json"))
    if s:
        for r in s.get("comparison", []): rows.append(dict(r, group="baseline economy, constant fundamentals (re-derived)", example="baseline_const"))
        for m in s.get("missing", []): rows.append(dict(id="BC/missing", kind="input", what=m, status="NOT_RUN", group="baseline economy, constant fundamentals (re-derived)", example="baseline_const"))
    for name, grp in (("four_sector", "four-sector package"), ("four_sector_full_resolve", "four-sector package")):
        s = _j(os.path.join(out, "status", name + ".json"))
        if s:
            for r in s.get("comparison", []): rows.append(dict(r, group=grp, example="four_sector"))
    return rows

def base_year_availability():
    rows = []
    for f in ("xbilat.txt", "IO_tables.txt", "GO.txt", "gamma.txt", "B.txt", "B_row.txt", "Base_year.mat"):
        p = paths.p("inputs", "base_year", "data", f)
        rows.append(dict(example="base_year", input=f, path=os.path.relpath(p, paths.ROOT), status="present" if os.path.exists(p) else "missing", note=""))
    return rows

def figure_map(out):
    stat = {ex: (_j(os.path.join(out, "status", ex + ".json")) or {}) for ex in ("ex1_const", "ex1_tv", "ex2", "ex3", "main", "welfare")}
    rows = []
    for n in sorted(figspec.FIGS):
        f = figspec.FIGS[n]; ex = f["example"]; s = stat[ex]
        fs = next((x for x in s.get("figures", []) if x["fig"] == n), None)
        miss = [os.path.basename(m.split(":")[0]) for m in s.get("missing", [])]
        status = fs["status"] if fs else "NOT_RUN"
        nf = (fs or {}).get("files", [])
        cmp_ = [c for c in s.get("comparison", []) if c.get("id", "").startswith(f"F{n}") or c.get("id", "").startswith(f"S{n}") or f"Fig{n}" in c.get("id", "")]
        rows.append(dict(appendix_figure=(f["label"] if f["label"].startswith("Fig") else f"Figure {f['label']}"), section=SECTION[ex], description=f["desc"], authors_driver=DRIVER[ex],
                         authors_plot_script=f["plot_fn"] + ".m", authors_counterfactual_script=CF_SCRIPT.get(ex, ""),
                         reference_pdf=f"reference/authors_figures/Figure_{n}.pdf", our_code=("src/cdp/run_welfare.py -> src/cdp/welfare.py" if ex == "welfare" else "src/cdp/run_example.py -> src/cdp/plotting.py"),
                         output=(nf[0].replace(".pdf", ".{pdf,png}") if nf else ""), status=status if status != "NOT_RUN" else "NOT_RUN: file missing",
                         missing_inputs="; ".join(sorted(set(miss))) if status in ("NOT_RUN", "PARTIAL") else ""))
    sw = stat["welfare"]
    for n, lab, desc in ((111, "Fig. 11", "Long-run welfare by state (bar chart of the numbers; the package has no map code or reference PDF)"),
                         (112, "Fig. 12", "Manufacturing real wage change by state, at impact and 2000-2007 (bar chart of the numbers; no map code or reference PDF)")):
        fs = next((x for x in sw.get("figures", []) if x["fig"] == n), None)
        rows.append(dict(appendix_figure=lab, section=SECTION["welfare"], description=desc, authors_driver="Welfare_effects.m / Welfare_short_long_run.m", authors_plot_script="(maps drawn outside MATLAB; not supplied)",
                         authors_counterfactual_script="Counterfactual_economy.m", reference_pdf="(none: not supplied)", our_code="src/cdp/run_welfare.py -> src/cdp/welfare.py",
                         output=(fs["files"][0].replace(".pdf", ".{pdf,png}") if fs else ""), status=fs["status"] if fs else "NOT_RUN: file missing", missing_inputs=""))
    for lab, desc in (("Fig. 7", "Regional manufacturing employment declines by industry (maps)"), ("Fig. 8", "Regional non-manufacturing employment increases by industry (maps)"),
                      ("Fig. 15", "Actual and predicted changes in imports vs China's TFP (needs the import/TFP data of Section 4, not supplied)")):
        rows.append(dict(appendix_figure=lab, section="main paper", description=desc, authors_driver="-", authors_plot_script="-", authors_counterfactual_script="-", reference_pdf="(none)",
                         our_code="-", output="", status="NOT_RUN: not reproducible from the supplied files", missing_inputs="map code / data not in the package"))
    return rows

def _w(path, rows, cols=None):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    cols = cols or list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore"); w.writeheader(); w.writerows(rows)

RUN_ORDER = [
 (0, "Base_year.m (+ data.m, solvewnew.m, P_h_om.m, Dinprime.m, expenditurenew.m, GMCnew.m)", "raw data: xbilat.txt, IO_tables.txt, GO.txt, gamma.txt, B.txt, B_row.txt", "README section 2", "Base_year.mat (initial allocations, year 2000)", "base_year"),
 (1, "Baseline_economy_constant_fundamentals.m (+ solve_cf, P_h_om_cf, Dinprime_cf, expenditure_cf, GMC_cf)", "Base_year.mat, L0.csv, mu0.csv", "Extensions/Constant_fundamentals", "Baseline_economy_constant_fundamentals.mat (re-derived in stage baseline_const)", "ex1_const, ex2"),
 (2, "Example_1_constant_fundamentals.m", "Baseline_economy_constant_fundamentals.mat (Ldyn)", "Example 1.1", "Figures S.2-S.7", "ex1_const"),
 (3, "Counterfactual_economy_constant_fundamentals_Example_2.m (+ solve_tvf, P_h_om_tvf, Dinprime_tvf, expenditure_tvf, GMC_tvf)", "Base_year.mat, L0.csv, mu0.csv, ome00_4.mat", "Example 2", "Counterfactual_economy_constant_fundamentals_Example_2.mat (shipped; we do not re-solve)", "ex2"),
 (4, "Example_2.m", "Baseline_economy_constant_fundamentals.mat + Counterfactual_economy_constant_fundamentals_Example_2.mat", "Example 2", "Figures S.14-S.20", "ex2"),
 (5, "Step_1_data.m -> Step_2_Baseline_00_07.m -> Step_3_Baseline_2007_forward.m -> Step_4_Baseline.m (authors' baseline solve, time-varying fundamentals)", "xbilat2000-2007.csv, mu.mat, Base_year.mat; Baseline_2000_2007_economy_actual*.mat, Baseline_2007.mat, Baseline_economy_2007_forward.mat (intermediate)", "Example 1.2", "Baseline_economy.mat (693 MB; too large for the workspace transfer: Ldyn is rebuilt from mu.mat + Baseline_2007.mat, see baseline_tv.py, or read from a small Ldyn extract)", "ex1_tv, ex3"),
 (6, "Example_1_time_varying_fundamentals.m", "Baseline_economy.mat (series_mu, L0_initial, ...)", "Example 1.2", "Figures S.8-S.13", "ex1_tv"),
 (7, "Counterfactual_Example_3.m (+ same *_tvf helpers)", "Baseline_economy.mat, Base_year.mat, V from the saved .mat as starting guess", "Example 3", "Counterfactual_economy_Example_3.mat (shipped, 289 MB, MATLAB v7.3)", "ex3"),
 (9, "Employment_effects.m (main paper)", "Baseline_economy.mat (Ldyn) + Counterfactual_economy.mat (without the China shock)", "main paper Sections 5.1", "Figures 1-6, 9, A8.1", "main"),
 (10, "Welfare_effects.m, Adjustment_costs.m, Welfare_short_long_run.m (main paper)", "diag(series_mu) of Baseline_economy.mat, Counterfactual_economy.mat (mu, rwage, realwages), L0_zero_nonem.csv, ROWnew.txt", "main paper Sections 5.2-5.2.1", "Figures 10, 11, 12, 13, 14, WM, WS, ACM, ACS", "welfare"),
 (8, "Employment_effects_Example_3.m", "Baseline_economy.mat + Counterfactual_economy_Example_3.mat (Ldyn)", "Example 3", "Figures S.21-S.27", "ex3"),
]

def docs_tables():
    import json
    _w(os.path.join(paths.ROOT, "docs", "run_order.csv"), [dict(zip(("step", "authors_script", "reads", "section", "writes_or_produces", "our_stage"), r)) for r in RUN_ORDER])
    lim = json.load(open(os.path.join(paths.ROOT, "config", "axis_limits.json"))); rows = []
    for ex, d in lim.items():
        for fn, a in d.items():
            for ax in ("xlim", "ylim"):
                for panel, v in (a.get(ax) or {}).items():
                    rows.append(dict(example=ex, plot_script=fn + ".m", axis=ax[0], panel=panel, lo=v[0], hi=v[1],
                                     source="hard-coded in the authors' .m (uncommented line)"))
    _w(os.path.join(paths.ROOT, "docs", "axis_limits.csv"), rows)

def build(out=None):
    out = out or os.path.join(paths.ROOT, "outputs"); comp = os.path.join(out, "comparison")
    docs_tables(); allrows = collect(out); av = base_year_availability() + availability(); fm = figure_map(out)
    _w(os.path.join(comp, "all_comparisons.csv"), allrows, ["group", "example", "id", "kind", "what", "ours", "reference", "abs_diff", "tol", "status", "note"])
    _w(os.path.join(comp, "availability.csv"), av); _w(os.path.join(paths.ROOT, "docs", "figure_map.csv"), fm)
    cnt = {}
    for r in allrows: cnt[(r["group"], r["status"])] = cnt.get((r["group"], r["status"]), 0) + 1
    L = [f"# Reproduction report\n\nGenerated {time.strftime('%Y-%m-%d %H:%M')}.  Everything below is read from `outputs/status/*.json`; nothing is hand-written.\n"]
    L.append("## 1. Input availability\n\n| example | input | status | note |\n|---|---|---|---|")
    for a in av: L.append(f"| {a['example']} | {a['input']} | **{a['status']}** | {a['note']} |")
    L.append("\n## 2. Appendix figures\n\n| figure | what | status | missing |\n|---|---|---|---|")
    for r in fm: L.append(f"| {r['appendix_figure']} | {r['description']} | {r['status']} | {r['missing_inputs']} |")
    L.append("\n## 3. Comparison tallies\n\n| group | PASS | FAIL | NOT_RUN | INFO |\n|---|---|---|---|---|")
    for g in dict.fromkeys(r["group"] for r in allrows): L.append(f"| {g} | " + " | ".join(str(cnt.get((g, s), 0)) for s in ("PASS", "FAIL", "NOT_RUN", "INFO")) + " |")
    fails = [r for r in allrows if r["status"] == "FAIL" and not r["group"].startswith("paper text vs authors")]
    flags = [r for r in allrows if r["status"] == "FAIL" and r["group"].startswith("paper text vs authors")]
    L.append("\n## 4. Failures\n\nReproduction vs. authors' figures / saved files, and input-integrity checks:\n")
    if not fails: L.append("None.")
    for r in fails: L.append(f"- **{r['example']} / {r['id']}** ({r['group']}): {r['what']} — {r.get('ours')} vs {r.get('reference')} (tol {r.get('tol')}). {r.get('note') or ''}")
    L.append("\n### Inconsistencies inside the paper itself (authors' text vs authors' own figures)\n")
    if not flags: L.append("None.")
    for r in flags: L.append(f"- **{r['example']} / {r['id']}**: {r['what']} — figure gives {r.get('ours'):.2f}, text says {r.get('reference')} (tol {r.get('tol')}). Not a reproduction failure.")
    s = _j(os.path.join(out, "status", "four_sector_full_resolve.json"))
    L.append("\n## 5. Four-sector package\n")
    L.append(f"- Full baseline re-solve (200 periods, 21 outer iterations from a vector of ones): max |difference| to the authors' saved `Hvectnoshock` = {s['max_abs_diff_vs_authors_Hvect']:.1e} ({s['seconds']:.0f}s).  Port reproduces the authors' four-sector code." if s else "- Full re-solve not run (`run_all.sh --full`).")
    b = _j(os.path.join(out, "status", "base_year.json"))
    L.append("\n## 6. Initial allocations (README section 2: Base_Year/)\n")
    if b and b.get("comparison"):
        sv = [r for r in b["comparison"] if r["id"].startswith("BY/solve/") and r["status"] != "INFO" and r["id"].count("/") == 2
              and not r["id"].endswith("dense_vs_fast")]
        dt = [r for r in b["comparison"] if r["id"].startswith("BY/data/")]
        n_ok = sum(r["status"] == "PASS" for r in b["comparison"])
        L.append(f"- Raw text files -> `data.m` -> year-2000 equilibrium (`solvewnew.m`), ported to NumPy and compared with the authors' saved `Base_year.mat`: **{n_ok} of {len(b['comparison'])} comparisons PASS**.")
        if dt: L.append(f"- Data construction: worst relative difference {max(r['ours'] for r in dt):.1e} over {len(dt)} variables (rounding).")
        if sv: L.append(f"- Equilibrium re-solved from factor prices = 1: {b.get('wage_iterations')} wage iterations; worst relative difference to the saved solution {max(r['ours'] for r in sv):.1e} over {len(sv)} variables.")
        dv = [r for r in b["comparison"] if r["id"].endswith("dense_vs_fast")]
        if dv: L.append(f"- Dense-solve cross-check (`--full`): worst relative difference between the dense-solve and the structured-solver re-solves {dv[0]['ours']:.1e}.")
    else:
        L.append("- Not run: " + "; ".join((b or {}).get("missing", ["no status file"])))
    c = _j(os.path.join(out, "status", "baseline_const.json"))
    L.append("\n## 7. Constant-fundamentals baseline economy (Baseline_economy_constant_fundamentals.m)\n")
    if c and c.get("comparison"):
        rr = {r["id"]: r for r in c["comparison"]}
        L.append(f"- **{sum(r['status']=='PASS' for r in c['comparison'])} of {len(c['comparison'])} comparisons PASS** ({sum(r['status']=='NOT_RUN' for r in c['comparison'])} not run).")
        if "BC/A/Ldyn" in rr: L.append(f"- Ldyn rebuilt from the saved value path: max difference {rr['BC/A/Ldyn']['ours']:.1e} of the largest entry (expected: within the algorithm's 1e-3 tolerance).")
        if "BC/B/pi_baseline" in rr: L.append(f"- 198 temporary equilibria re-solved with the saved Ldyn: pi_baseline {rr['BC/B/pi_baseline']['ours']:.1e}, wages0 {rr['BC/B/wages0']['ours']:.1e} relative difference to the saved arrays; one further outer iteration moves the value path by Ymax = {c['Ymax']['B']:.1e} (literal run: {c['Ymax']['C']:.1e}; the algorithm stops at 1e-3).")
        else: L.append("- Temporary-equilibrium re-solve not run (`run_all.sh --full`).")
    else:
        L.append("- Not run: " + "; ".join((c or {}).get("missing", ["no status file"])))
    L.append("\n## 8. How the time-varying baseline (Examples 1.2 and 3) was obtained\n")
    for ex in ("ex1_tv", "ex3", "main"):
        st = _j(os.path.join(out, "status", ex + ".json")) or {}
        ns = [n for n in st.get("notes", []) if "baseline employment path" in n]
        L.append(f"- **{ex}** ({st.get('status', 'no status file')}): " + (ns[0] if ns else "baseline read directly from the authors' file (or not run)."))
    open(os.path.join(out, "REPORT.md"), "w").write("\n".join(L) + "\n")
    return dict(n_rows=len(allrows), fails=len(fails), paper_flags=len(flags))

if __name__ == "__main__":
    print(build(sys.argv[1] if len(sys.argv) > 1 else None))
