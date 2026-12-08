"""nu-grid on the reduced four-sector package: re-solves the constant-fundamentals baseline for each nu.
Reuses the line-by-line port in replication/src/cdp/fs_port.py (no changes to it); adds warm start and returns Ldyn."""
import sys, os, json, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'replication', 'src'))
# the authors' four-sector package, unzipped (the replication's `fourSector` stage unzips it to outputs/work/four_sector/ )
os.environ.setdefault('CDP_DIR', os.path.join(HERE, '..', '..', 'replication', 'outputs', 'work', 'four_sector', 'CDP_codes_four_sectors'))
import numpy as np
from cdp import fs_port as P
P.D = os.environ['CDP_DIR'] + '/'

def solve(nu, H0=None, Time=200, beta=0.99, toldyn=1e-3, tol=1e-7, vfactor=-0.05, max_outer=100):
    base = P.load_base(); J, N, R = 4, 87, 50; JR = J*R; mu0, L0 = base['mu0'], base['L0']
    Hvect = np.ones((JR, Time)) if H0 is None else H0.copy()
    Ymax, it, t_start = 1.0, 1, time.perf_counter()
    while Ymax > toldyn and it <= max_outer:
        mu = np.zeros((Time, JR, JR)); mu[0] = P.normalize_rows(mu0*Hvect[:, 1][None, :]**beta)
        for t in range(1, Time-1): mu[t] = P.normalize_rows(mu[t-1]*Hvect[:, t+1][None, :]**beta)
        Ldyn = np.zeros((J, R, Time)); Ldyn[:, :, 0] = L0
        Ldyn[:, :, 1] = (mu[0].T @ L0.reshape(JR, order='F')).reshape(J, R, order='F')
        for t in range(2, Time):
            Ldyn[:, :, t] = (mu[t-1].T @ Ldyn[:, :, t-1].reshape(JR, order='F')).reshape(J, R, order='F')
        Ldyn[:, :, Time-1] = 0
        rwg = P.temporary_equilibria(base, Ldyn, Time, J, R, N, tol, vfactor)
        rw = (rwg[:, :R, :]**(1.0/nu)).reshape(JR, Time, order='F')
        Y = np.zeros((JR, Time))
        for t in range(1, Time-1):
            Y[:, t] = (mu[t-1]*rw[:, t][:, None]*Hvect[:, t+1][None, :]**beta).sum(axis=1)
        Y[:, Time-1] = 1; Hvect[:, Time-1] = 1
        Ymax = np.max(np.abs(Y-Hvect)[:, 1:]); Hvect = 0.5*Y + 0.5*Hvect; it += 1
    return dict(nu=nu, outer=it-1, Ymax=float(Ymax), sec=time.perf_counter()-t_start), Ldyn, Hvect

if __name__ == '__main__':
    nus = [float(x) for x in sys.argv[2:]]; tag = sys.argv[1]
    out = {}
    for nu in nus:
        info, L, H = solve(nu)
        sh = L[:, :, :199].sum(axis=1); sh = 100*sh/sh.sum(axis=0)
        info['mfg_share_start'] = float(sh[0, 0]); info['mfg_share_q198'] = float(sh[0, 198-1]) if False else float(sh[0, 198])
        info['sector_change_pp'] = [float(x) for x in sh[:, 198]-sh[:, 0]]
        info['mfg_path_q0_20_40_80_198'] = [float(sh[0, q]) for q in (0, 20, 40, 80, 198)]
        print(json.dumps(info), flush=True); out[str(nu)] = info
        np.save(os.path.join(HERE, f'H_{tag}_{nu}.npy'), H)
    json.dump(out, open(os.path.join(HERE, f'four_sector_{tag}.json'), 'w'), indent=1)
