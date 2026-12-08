"""Pair fixed-effects IV for the state-level migration elasticity, with beta fixed.

Same Euler-type equation as estim_geo.py, but with the pair fixed effects swept out (demeaning within an
origin-destination pair) and beta held at its calibrated value, so the single coefficient on the log wage ratio is
a2 = beta/nu and nu = beta/a2.  Instrument: the same regressors lagged.  Standard errors cluster on the pair.
Run from this folder after ingest.py and panel.py:   IPUMS_WORK=<folder> python3 fe_iv.py
"""
import os, numpy as np, sys, pandas as pd
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from estim_geo import build
P = np.load(os.environ.get('IPUMS_WORK', os.path.join(DATA, 'ipums_work')).rstrip('/') + '/panel.npz'); yrs = list(P['years'])
keep = [k for k, y in enumerate(yrs) if 2005 <= y <= 2019]
M, wfe, years = P['M'][keep], P['wage_fe'][keep], [yrs[k] for k in keep]
for power,beta,nm in [(0.25,0.99,'quarterly-converted'),(1.0,0.99**4,'annual')]:
    y,X,Z,tags=build(M,wfe,years,power=power)
    df=pd.DataFrame({'pair':[(i,j) for _,i,j in tags],'y':y,'x1':X[:,0],'x2':X[:,1],'z1':Z[:,0],'z2':Z[:,1]})
    cnt=df.groupby('pair').y.transform('size'); df=df[cnt>=6]
    dm=lambda c: df[c]-df.groupby('pair')[c].transform('mean')
    y_,x1,x2,z1,z2=[dm(c).values for c in ['y','x1','x2','z1','z2']]
    # (a) unrestricted FE-IV
    Xm=np.column_stack([x1,x2]); Zm=np.column_stack([z1,z2]); a=np.linalg.solve(Zm.T@Xm,Zm.T@y_)
    # (b) beta fixed
    yy=y_-beta*x1; a2=(z2@yy)/(z2@x2)
    # OLS FE
    ols=np.linalg.lstsq(Xm,y_,rcond=None)[0]
    # cluster-robust se for (b) by pair
    e=yy-a2*x2; g=pd.Series(z2*e).groupby(df.pair.values).sum(); se=np.sqrt((g**2).sum())/abs(z2@x2)
    print(f'{nm}: n={len(df)} pairs={df.pair.nunique()}  FE-IV unrestricted a1={a[0]:.3f} a2={a[1]:.3f} | FE-OLS {ols.round(3)} | beta-fixed IV a2={a2:.4f} (cl.se {se:.4f}) => nu={beta/a2:.1f} ; first stage corr(z2,x2)={np.corrcoef(z2,x2)[0,1]:.3f}')
