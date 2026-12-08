"""Stream the three IPUMS USA ACS extracts and write (i) state-to-state flow counts by year, (ii) a slim wage sample per year,
(iii) a diagnostics log. Nothing is decompressed to disk."""
import os, sys, glob, json, numpy as np, pandas as pd
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data')
# Usage: python3 ingest.py <folder with the IPUMS usa_*.csv.gz extracts> <output folder>   (or set IPUMS_DIR / IPUMS_WORK)
SRC = (sys.argv[1] if len(sys.argv) > 1 else os.environ.get('IPUMS_DIR', os.path.join(DATA, 'ipums'))).rstrip('/') + '/'
OUT = (sys.argv[2] if len(sys.argv) > 2 else os.environ.get('IPUMS_WORK', os.path.join(DATA, 'ipums_work'))).rstrip('/') + '/'
os.makedirs(OUT, exist_ok=True)
COLS = ['YEAR','STATEFIP','GQ','PERWT','SEX','AGE','RACE','HISPAN','EDUC','EMPSTAT','CLASSWKR','WKSWORK2','UHRSWORK','INCWAGE','MIGRATE1','MIGPLAC1','QMIGPLC1']
STATES = [1,2,4,5,6,8,9,10,11,12,13,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,44,45,46,47,48,49,50,51,53,54,55,56]
assert len(STATES) == 51
diag = dict(rows={}, age_min=999, age_max=0, gq={}, mig1={}, mig3_bad_origin=0, mig3_same_state=0, mig3_988=0, mig3_other_nonstate=0, qalloc={}, mig3_n=0)
flows = []; wage_parts = {}
for f in sorted(glob.glob(SRC + 'usa_*.csv.gz')):
    print('reading', f, flush=True)
    for ch in pd.read_csv(f, usecols=COLS, chunksize=2_000_000, dtype='int64'):
        diag['age_min'] = min(diag['age_min'], int(ch.AGE.min())); diag['age_max'] = max(diag['age_max'], int(ch.AGE.max()))
        for y, n in ch.YEAR.value_counts().items(): diag['rows'][int(y)] = diag['rows'].get(int(y), 0) + int(n)
        for g, n in ch.GQ.value_counts().items(): diag['gq'][int(g)] = diag['gq'].get(int(g), 0) + int(n)
        ch = ch[(ch.AGE >= 25) & (ch.AGE <= 65) & ch.GQ.isin([1, 2, 5])]
        for g, n in ch.MIGRATE1.value_counts().items(): diag['mig1'][int(g)] = diag['mig1'].get(int(g), 0) + int(n)
        # ---- flows: universe MIGRATE1 in (1 same house, 2 within state, 3 between states)
        m = ch[ch.MIGRATE1.isin([1, 2, 3])].copy()
        m['orig'] = m.STATEFIP
        b = m.MIGRATE1 == 3
        diag['mig3_n'] += int(b.sum())
        diag['mig3_988'] += int((b & (m.MIGPLAC1 == 988)).sum())
        diag['mig3_other_nonstate'] += int((b & ~m.MIGPLAC1.isin(STATES) & (m.MIGPLAC1 != 988)).sum())
        diag['mig3_same_state'] += int((b & (m.MIGPLAC1 == m.STATEFIP)).sum())
        ok = ~b | (m.MIGPLAC1.isin(STATES) & (m.MIGPLAC1 != m.STATEFIP))
        for q, n in m.loc[b, 'QMIGPLC1'].value_counts().items(): diag['qalloc'][int(q)] = diag['qalloc'].get(int(q), 0) + int(n)
        m.loc[b, 'orig'] = m.loc[b, 'MIGPLAC1']
        m = m[ok]
        m['alloc'] = ((m.MIGRATE1 == 3) & (m.QMIGPLC1 != 0)).astype(int)
        g = m.groupby(['YEAR', 'orig', 'STATEFIP', 'alloc']).agg(w=('PERWT', 'sum'), n=('PERWT', 'size')).reset_index()
        flows.append(g)
        # ---- wage sample: stayers in state (MIGRATE1 in 1,2), employed wage/salary, 40+ weeks, hours>=20
        s = ch[ch.MIGRATE1.isin([1, 2]) & (ch.EMPSTAT == 1) & (ch.CLASSWKR == 2) & (ch.INCWAGE > 0) & (ch.INCWAGE < 999998)
               & (ch.WKSWORK2 >= 4) & (ch.UHRSWORK >= 20)]
        wk = s.WKSWORK2.map({4: 43.5, 5: 48.5, 6: 51.0})
        s = s.assign(lw=np.log(s.INCWAGE / (wk * s.UHRSWORK)))[['YEAR', 'STATEFIP', 'PERWT', 'SEX', 'AGE', 'RACE', 'HISPAN', 'EDUC', 'lw']]
        for y, d in s.groupby('YEAR'): wage_parts.setdefault(int(y), []).append(d)
fl = pd.concat(flows).groupby(['YEAR', 'orig', 'STATEFIP', 'alloc'], as_index=False).sum()
fl.to_csv(OUT + 'flows_raw.csv', index=False)
for y, parts in wage_parts.items():
    d = pd.concat(parts); d.to_pickle(OUT + f'wage_{y}.pkl')
    diag.setdefault('wage_n', {})[y] = len(d)
json.dump(diag, open(OUT + 'diag.json', 'w'), indent=1)
print(json.dumps(diag)[:3000])
