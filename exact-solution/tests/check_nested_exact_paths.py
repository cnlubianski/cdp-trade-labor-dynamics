"""Needs CDP_TVF_DIR (the authors' time_varying_fundamentals folder).  Run:  python3 tests/check_nested_exact_paths.py   (a few minutes)"""
import sys, time, numpy as np
import os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import tvcf as T, ge, exactbase as EB, tvnested as TN, nested as NS
from cdp import baseline_const as bc
NU=5.3436; LAM=0.6; lg=lambda s: print(s,flush=True)
S=T.load_static(); b=T.lm('Baseline_economy/Baseline_2007.mat',['Hvectnoshock','Ljn_hat0','pi_baseline','wages0'])
cf=T.lm('Counterfactual_economy/Counterfactual_economy.mat',['realwages']); rw=T.rw_from_realw(cf['realwages'],NU)
# ---- (a) logit regression
bsL=T.BaselineSeries(S,b['Hvectnoshock'],b['pi_baseline'],b['wages0'],b['Ljn_hat0']); mL=ge.LogitModel(); mp=ge.MuPath(bsL,mL)
V=ge.value_path_cf(mp,rw); lg(f'(a) logit value_path_cf vs saved exact V: max diff {np.abs(V-np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "V_exact_fixedrw.npy"))).max():.1e}')
# ---- (b) nested counterfactual exact path
mN=ge.NestedModel(LAM); bsN=TN.BaselineSeriesN(S,b['Hvectnoshock'],b['pi_baseline'],b['wages0'],b['Ljn_hat0'],LAM)
t0=time.time(); mpN=ge.MuPath(bsN,mN); VN=ge.value_path_cf(mpN,rw); lg(f'(b) nested exact cf value path built ({time.time()-t0:.0f}s)')
_,Y,_=TN.forward_pass_nested(VN,bsN,S['L0_initial'],LAM,NU,rw=rw,extras=False); lg(f'    residual of the nested forward map at the exact path: max|Y-V| = {np.abs(Y[:,1:199]-VN[:,1:199]).max():.2e}  (V range {VN[:,1:199].min():.3f}..{VN[:,1:199].max():.3f})')
