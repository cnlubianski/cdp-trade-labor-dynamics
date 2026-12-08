#!/usr/bin/env python3
"""Plot headline statistics against nu from RESULTS_DIR/nu_*.json  (PNG per statistic, plus one overview).  usage: python3 -I plot_grid.py RESULTS_DIR"""
import sys, os, json, glob, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
d = sys.argv[1]; rows = sorted((json.load(open(f)) for f in glob.glob(os.path.join(d, 'nu_*.json'))), key=lambda r: r['nu']); nus = np.array([r['nu'] for r in rows])
stats = [('agg_welfare_pct', 'Aggregate welfare change (%)'), ('manuf_welfare_weighted_pct', 'Manufacturing workers, welfare change (%)'), ('share_loss_pct', 'Share of labour markets losing (%)'), ('manuf_ss', 'Manufacturing employment share, steady state (%)')]
fig, ax = plt.subplots(2, 2, figsize=(9, 6.5), constrained_layout=True)
for a_, (k, lab) in zip(ax.ravel(), stats):
    if k not in rows[0]: a_.axis('off'); continue
    a_.plot(nus, [r[k] for r in rows], 'o-', color='#1f4e79'); a_.axvline(5.3436, color='0.6', ls='--', lw=1); a_.set_xlabel(r'$\nu$'); a_.set_ylabel(lab, fontsize=8); a_.grid(alpha=.3)
fig.savefig(os.path.join(d, 'grid_overview.png'), dpi=150); print('wrote', os.path.join(d, 'grid_overview.png'))
