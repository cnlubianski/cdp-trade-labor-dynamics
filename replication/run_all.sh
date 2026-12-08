#!/usr/bin/env bash
# One-command reproduction of the Caliendo-Dvorkin-Parro (2019) online-appendix figures from the authors' files.
#
#   ./run_all.sh                 everything that can run with the files in inputs/ (≈ 1 minute)
#   ./run_all.sh --full          additionally: dense-solve cross-check of the Base_year re-solve (~35 s), re-solve of the 198 temporary equilibria of the constant-fundamentals baseline (~4 min, 2 cores) and the four-sector baseline re-solve (~2 min)
#   ./run_all.sh --only ex2      run one stage group: checks | tests | digitize | base_year | baseline_const | fourSector | ex1_const | ex1_tv | ex2 | ex3 | main | welfare | selftest | report
#   ./run_all.sh --strict        exit non-zero if any example is NOT_RUN/PARTIAL or any comparison FAILs (for CI)
#
# Missing input files never abort the run: the affected figures are reported "NOT_RUN: file missing" with the file name.
# Every stage writes outputs/status/<stage>.json; outputs/REPORT.md and docs/figure_map.csv summarise them.
set -uo pipefail
cd "$(dirname "$0")"
ROOT=$PWD; OUT=$ROOT/outputs; LOG=$OUT/logs
FULL=0; STRICT=0; ONLY=""
while [ $# -gt 0 ]; do case "$1" in
  --full) FULL=1;; --strict) STRICT=1;; --only) shift; ONLY="${1:-}";;
  -h|--help) sed -n '2,10p' "$0"; exit 0;; *) echo "unknown option $1" >&2; exit 2;; esac; shift; done

# ---- configuration (paths to large / optional inputs) -------------------------------------------------
set -a; . config/paths.env; set +a
# Large inputs are not shipped with the repo (inputs/MANIFEST.csv records their sha256).
# If a configured path does not exist, look for the file by name under $CDP_SUPPLEMENT, the folder holding the
# authors' unzipped replication package (13758_Data_and_Programs).
resolve_external() {  # resolve_external VAR filename [folder fragment the path must contain, for names that exist in several packages, e.g. mu.mat]
  local var=$1 name=$2 frag="${3:-}" cur="${!1}"
  if [ ! -e "$ROOT/$cur" ] && [ ! -e "$cur" ] && [ -n "${CDP_SUPPLEMENT:-}" ]; then
    local f; f=$(find "$CDP_SUPPLEMENT" -type f -path "*${frag}*/$name" 2>/dev/null | sort | head -n 1)
    [ -n "$f" ] && export "$var=$f"
  fi
}
resolve_external CDP_EX3_CF Counterfactual_economy_Example_3.mat example_3
resolve_external CDP_BASELINE_CONST Baseline_economy_constant_fundamentals.mat constant_fundamentals
resolve_external CDP_MAIN_CF Counterfactual_economy.mat time_varying_fundamentals/Counterfactual_economy
resolve_external CDP_BASELINE_TV Baseline_economy.mat time_varying_fundamentals/Baseline_economy
resolve_external CDP_BASELINE_TV_LDYN Baseline_economy_Ldyn.mat
resolve_external CDP_TV_MU mu.mat time_varying_fundamentals/Baseline_economy
resolve_external CDP_TV_BASELINE2007 Baseline_2007.mat time_varying_fundamentals/Baseline_economy
resolve_external CDP_DIAGMU_BASE Baseline_economy_diagmu.mat
export PYTHONPATH="$ROOT/src" MPLBACKEND=Agg PYTHONHASHSEED=0 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY="python3 -I"      # -I: ignore user site / cwd so only src/ (PYTHONPATH is re-added inside -I via sys.path below)
py() { python3 -I -c "import sys; sys.path.insert(0,'$ROOT/src'); $1"; }
mkdir -p "$LOG" "$OUT/status" "$OUT/comparison"
want() { [ -z "$ONLY" ] || [ "$ONLY" = "$1" ]; }
rc_total=0
stage() { # stage <name> <python statement>
  local name=$1; shift; want "$name" || return 0
  printf '\n=== %s ===\n' "$name"
  if py "$1" >"$LOG/$name.log" 2>&1; then echo "ok   ($LOG/$name.log)"; else echo "FAILED: see $LOG/$name.log"; tail -n 8 "$LOG/$name.log"; rc_total=1; fi
}

# ---- 0. environment capture -----------------------------------------------------------------------------
if want env || [ -z "$ONLY" ]; then
  { echo "date: $(date -u +%FT%TZ)"; python3 --version
    python3 -I -c "import numpy,scipy,matplotlib,pandas;print('numpy',numpy.__version__,'scipy',scipy.__version__,'matplotlib',matplotlib.__version__,'pandas',pandas.__version__)"
    python3 -I -c "import h5py;print('h5py',h5py.__version__)" 2>/dev/null || echo "h5py: NOT INSTALLED (MATLAB v7.3 files cannot be read)"
    echo "CDP_BASELINE_CONST=$CDP_BASELINE_CONST"; echo "CDP_BASELINE_TV=$CDP_BASELINE_TV"; echo "CDP_EX2_CF=$CDP_EX2_CF"; echo "CDP_EX3_CF=$CDP_EX3_CF"
  } > "$LOG/environment.txt" 2>&1
  echo "environment -> $LOG/environment.txt"
fi

# ---- 1. input manifest verification ---------------------------------------------------------------------
if want manifest || [ -z "$ONLY" ]; then
  printf '\n=== manifest (sha256 of every shipped input) ===\n'
  python3 -I - <<PY 2>&1 | tee "$LOG/manifest.log"
import csv, hashlib, os, sys
root = "$ROOT"; bad = 0; n = 0
for r in csv.DictReader(open(os.path.join(root, "inputs", "MANIFEST.csv"))):
    if r["status"] == "external":
        var = {"Baseline_economy_constant_fundamentals.mat": "CDP_BASELINE_CONST", "Counterfactual_economy_Example_3.mat": "CDP_EX3_CF", "Baseline_economy.mat": "CDP_BASELINE_TV", "Baseline_2007.mat": "CDP_TV_BASELINE2007", "Counterfactual_economy.mat": "CDP_MAIN_CF"}.get(os.path.basename(r["path"]))
        loc = os.environ.get(var, "") if var else ""; loc = loc if os.path.isabs(loc) else os.path.join(root, loc)
        if loc and os.path.isfile(loc):
            ok = hashlib.sha256(open(loc, "rb").read()).hexdigest() == r["sha256"]; n += 1; bad += (not ok)
            print("  external, " + ("sha256 verified: " if ok else "HASH MISMATCH: ") + loc)
        else: print("  external, not found (set the CDP_* path in config/paths.env):", r["path"])
        continue
    if r["status"] != "copied": print("  not shipped:", r["path"], "-", r["status"]); continue
    p = os.path.join(root, r["path"]); n += 1
    if not os.path.exists(p): print("  MISSING", r["path"]); bad += 1; continue
    if hashlib.sha256(open(p, "rb").read()).hexdigest() != r["sha256"]: print("  HASH MISMATCH", r["path"]); bad += 1
print(f"  {n} files verified, {bad} problem(s)")
PY
fi

# ---- 2. digitise the authors' vector figures (only if not already done) ---------------------------------
if want digitize || [ -z "$ONLY" ]; then
  if [ ! -e reference/digitized/Figure_27.json ] || [ -n "$ONLY" ]; then
    stage digitize "import sys; sys.exit(__import__('cdp.digitize',fromlist=['x']).main('$ROOT'))"
  else echo; echo "=== digitize === (reference/digitized/ present; use --only digitize to redo)"; fi
fi
stage axis_limits "from cdp import axis_limits; axis_limits.write()"

# ---- 3. integrity checks + unit tests ----------------------------------------------------------------------
if want tests || [ -z "$ONLY" ]; then
  printf '\n=== unit tests ===\n'
  if python3 -I -m pytest -q -p no:cacheprovider tests >"$LOG/pytest.log" 2>&1; then tail -n 1 "$LOG/pytest.log"; else tail -n 15 "$LOG/pytest.log"; rc_total=1; fi
fi

# ---- 3b. initial allocations (README section 2): raw data -> data.m -> year-2000 equilibrium, vs the authors' saved Base_year.mat
if [ "$FULL" = 1 ]; then BYFULL=True; else BYFULL=False; fi
stage base_year "from cdp import base_year_check; s=base_year_check.main('$OUT', full=$BYFULL, log=print); print(s['status'], [m for m in s.get('missing',[])]); print(sum(r['status']=='PASS' for r in s['comparison']), 'of', len(s['comparison']), 'comparisons PASS')"
want base_year && [ -f "$LOG/base_year.log" ] && tail -n 2 "$LOG/base_year.log" | sed 's/^/  /'

# ---- 3c. constant-fundamentals baseline economy: Ldyn from the saved value path (seconds); --full re-solves the 198 temporary equilibria (~4 min)
stage baseline_const "from cdp import baseline_const_check as b; s=b.main('$OUT', full=$BYFULL, log=print); print(s['status'], [m for m in s.get('missing',[])]); print(sum(r['status']=='PASS' for r in s['comparison']), 'of', len(s['comparison']), 'comparisons PASS')"
want baseline_const && [ -f "$LOG/baseline_const.log" ] && tail -n 2 "$LOG/baseline_const.log" | cut -c1-200 | sed 's/^/  /'

# ---- 4. the four-sector package (runs offline from the zip) ------------------------------------------------
stage fourSector "from cdp import foursector; foursector.run('$OUT')"
if [ "$FULL" = 1 ]; then stage fourSectorFull "from cdp import foursector; foursector.run_full_resolve('$OUT')"; fi

# ---- 5. the four examples ------------------------------------------------------------------------------------
for ex in ex1_const ex1_tv ex2 ex3 main; do
  stage $ex "from cdp import run_example; s=run_example.run('$ex','$OUT'); print(s['status']); [print('  ',m) for m in s['missing']]"
  [ -f "$LOG/$ex.log" ] && want $ex && sed 's/^/  /' "$LOG/$ex.log" | grep -E "^\s+(RAN|PARTIAL|NOT_RUN|/)" | cut -c1-200 | head -4
done

# ---- 5b. main-paper welfare section: Figures 10-14, WM, WS, ACM, ACS + the welfare numbers quoted in the text
stage welfare "from cdp import run_welfare; s=run_welfare.run('$OUT'); print(s['status']); [print('  ',m) for m in s['missing']]"
[ -f "$LOG/welfare.log" ] && want welfare && sed 's/^/  /' "$LOG/welfare.log" | head -4

# ---- 6. synthetic self-test (labelled SYNTHETIC, kept apart in outputs/selftest/) -------------------------
stage selftest "from cdp import selftest; r,b=selftest.run('$OUT'); print(r); sys.exit(1 if b else 0)"

# ---- 7. comparison report ---------------------------------------------------------------------------------------
stage report "from cdp import report; print(report.build('$OUT'))"
if want report || [ -z "$ONLY" ]; then
  printf '\n=== summary ===\n'; sed -n '/## 3. Comparison tallies/,/## 5/p' "$OUT/REPORT.md" | sed '$d'
  printf 'Figures: %s ran, %s partial, %s not run (file missing)   -> docs/figure_map.csv\n' \
    "$(grep -c ',RAN,\|,RAN$' docs/figure_map.csv)" "$(grep -c ',PARTIAL' docs/figure_map.csv)" "$(grep -c 'NOT_RUN: file missing' docs/figure_map.csv)"
  echo "Full report: outputs/REPORT.md"
fi

if [ "$STRICT" = 1 ]; then
  grep -q "NOT_RUN: file missing\|,PARTIAL" docs/figure_map.csv && { echo "STRICT: some figures were not produced"; rc_total=1; }
  python3 -I -c "
import csv,sys
bad=[r for r in csv.DictReader(open('$OUT/comparison/all_comparisons.csv')) if r['status']=='FAIL' and not r['group'].startswith('paper text')]
sys.exit(1 if bad else 0)" || { echo "STRICT: comparison failures"; rc_total=1; }
fi
exit $rc_total
