#!/usr/bin/env python3
"""Grid of nu (CDP logit) and of lam (nested logit, nu_s = nu_hat), solved with run_exact.py.  Works on Windows, macOS and Linux.
usage:  python run_grid.py OUTDIR [--jobs N] [--nus "1.5 2 2.5 3.2 4.2 7 9 12"] [--lams "0.8 0.6 0.4 0.2"] [--threads 2]
Plan.  nu_hat = 5.3436 is solved first, alone (it seeds everything).  Every other point is warm-started from a solved neighbour, never from far away:
  * nu below nu_hat with nu/nu_hat >= 0.58 start directly from nu_hat; smaller nu are chained: each starts from the previous (next larger) one (a jump from nu_hat to 2.5 or less failed in the inner value solver);
  * nu above nu_hat are chained upward from nu_hat;
  * each nested point (lam < 1) starts from the nu_hat logit solution.
A point that still fails is retried by walking to it in 3 steps from its starting point (the intermediate points are kept: they are extra grid points).
All chains and nested points share one pool of N jobs.  The SE table and figure are written as soon as the logit grid is complete, and again at the end.
Finished points are skipped and interrupted ones resume from their checkpoints, so after a Ctrl+C (which stops all jobs cleanly) or a reboot, run the same command again.
Each job needs about 2 GB of RAM."""
import os, sys, time, argparse, subprocess, threading
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); NUHAT = 5.3436; DIRECT = 0.58
ap = argparse.ArgumentParser(); ap.add_argument('out'); ap.add_argument('--jobs', type=int, default=4)
ap.add_argument('--nus', default='1.5 2 2.5 3.2 4.2 7 9 12'); ap.add_argument('--lams', default='0.8 0.6 0.4 0.2'); ap.add_argument('--threads', type=int, default=2, help='BLAS threads per job')
a = ap.parse_args(); OUT = os.path.abspath(a.out); os.makedirs(OUT, exist_ok=True)
if not os.environ.get('CDP_TVF_DIR'): sys.exit("Set CDP_TVF_DIR to the authors' time_varying_fundamentals folder first.")
ENV = dict(os.environ, OMP_NUM_THREADS=str(a.threads), OPENBLAS_NUM_THREADS=str(a.threads), MKL_NUM_THREADS=str(a.threads), PYTHONUTF8='1')
lock = threading.Lock(); running = {}; procs = []; stop = threading.Event()
def say(s):
    with lock: print(time.strftime('%H:%M:%S '), s, flush=True)
def tag(nu, lam): return f'nu_{nu:.4f}' if lam == 1.0 else f'nus_{nu:.4f}_lam_{lam:.3f}'
def done(nu, lam): return os.path.exists(os.path.join(OUT, tag(nu, lam) + '.json'))
def solve(nu, lam, wnu, wlam):
    """run_exact.py for one point, warm-started from point (wnu, wlam) (resumes from its own checkpoint if one exists); True on success"""
    t = tag(nu, lam)
    if done(nu, lam): return True
    if stop.is_set(): return False
    cmd = [sys.executable, '-I', os.path.join(HERE, 'run_exact.py'), repr(nu), OUT, '--resume'] + (['--lam', repr(lam)] if lam != 1.0 else []) + (['--warm-from', os.path.join(OUT, tag(wnu, wlam) + '.npz')] if (wnu, wlam) != (nu, lam) else [])
    running[t] = time.time(); say(f'start  {t}   (from {tag(wnu, wlam)})')
    with open(os.path.join(OUT, f'log_{t}.txt'), 'ab') as f:
        p = subprocess.Popen(cmd, stdout=f, stderr=subprocess.STDOUT, env=ENV); procs.append(p); rc = p.wait()
    procs.remove(p); running.pop(t, None)
    if stop.is_set(): return False
    say(f'{"done  " if rc == 0 else "FAILED"} {t}' + ('' if rc == 0 else f'  (exit {rc}; see log_{t}.txt)')); return rc == 0
def point(nu, lam, wnu, wlam):
    if solve(nu, lam, wnu, wlam): return True
    if stop.wait(2): return False   # a Ctrl+C is in progress: do not start retries
    say(f'retry  {tag(nu, lam)} in 3 steps from {tag(wnu, wlam)}'); pn, pl = wnu, wlam
    for k in (1, 2, 3):
        mn, ml = (round(wnu*(nu/wnu)**(k/4), 4), 1.0) if lam == 1.0 else (nu, round(wlam + (lam-wlam)*k/4, 3))
        if not solve(mn, ml, pn, pl): return False
        pn, pl = mn, ml
    return solve(nu, lam, pn, pl)
def ladder(nus_):
    """chain of logit points: each warm-started from the previous one that converged (the first from nu_hat)"""
    wn = NUHAT; res = []
    for nu in nus_:
        ok_ = point(nu, 1.0, wn, 1.0); res.append(ok_)
        if ok_: wn = nu
    return all(res)
def heartbeat():
    while True:
        time.sleep(600)
        for t, t0 in list(running.items()):
            try:
                with open(os.path.join(OUT, f'log_{t}.txt'), 'rb') as f: last = f.read().decode('utf8', 'ignore').strip().splitlines()[-1].strip()
            except Exception: last = '?'
            say(f'  ... {t} running {(time.time()-t0)/60:.0f} min: {last}')
threading.Thread(target=heartbeat, daemon=True).start()
nus = sorted(float(x) for x in a.nus.split()); lams = [float(x) for x in a.lams.split()]
low = sorted([n for n in nus if n < NUHAT], reverse=True); high = [n for n in nus if n > NUHAT]
chains = []; cur = None
for n in low:
    if cur is None or n/NUHAT >= DIRECT: cur = [n]; chains.append(cur)
    else: cur.append(n)
if high: chains.append(high)
tasks = [('ladder', c, sum(1 for n in c if not done(n, 1.0))) for c in chains] + [('nested', lam, 2) for lam in lams if not done(NUHAT, lam)]
tasks.sort(key=lambda t: -t[2])
say(f'output {OUT}; {a.jobs} jobs at a time'); say('plan: ' + '; '.join(('chain ' + ' -> '.join(f'{n:g}' for n in t[1])) if t[0] == 'ladder' else f'nested lam={t[1]:g}' for t in tasks))
if not done(NUHAT, 1.0):
    if not solve(NUHAT, 1.0, NUHAT, 1.0): sys.exit('FAILED at nu_hat: see log_nu_5.3436.txt')   # warm file absent: run_exact must start from the authors' solution
def tables():
    for script in ('se_propagate.py', 'plot_grid.py'): subprocess.call([sys.executable, '-I', os.path.join(HERE, script), OUT], env=ENV)
left = {'n': len(chains)}; ok = {}
def job(t):
    try:
        r = ladder(t[1]) if t[0] == 'ladder' else point(NUHAT, t[1], NUHAT, 1.0)
    except Exception as e: say(f'ERROR in task {t[:2]}: {e!r}'); r = False
    ok[(t[0], str(t[1]))] = r
    if t[0] == 'ladder':
        with lock: left['n'] -= 1; last = left['n'] == 0
        if last and not stop.is_set(): tables()
    return r
try:
    ex = ThreadPoolExecutor(max_workers=a.jobs); list(ex.map(job, tasks)); ex.shutdown()
except KeyboardInterrupt:
    stop.set(); say('Ctrl+C: stopping all jobs (checkpoints are kept; run the same command again to resume) ...')
    for p in list(procs):
        try: p.terminate()
        except Exception: pass
    ex.shutdown(wait=True, cancel_futures=True); sys.exit(130)
tables()
say(f'finished: {sum(ok.values())} of {len(ok)} tasks fully converged (plus nu_hat)')
