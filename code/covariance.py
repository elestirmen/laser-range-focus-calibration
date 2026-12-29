"""Rebuild the conditional covariance with and without numerical damping.
Run python covariance.py REPO NOVEMBER_PATH > covariance.csv
"""
import os,sys,json
from pathlib import Path
for k in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']: os.environ[k]='3'
import numpy as np
import pandas as pd
repo,nov=map(Path,sys.argv[1:])
sys.path.insert(0,str(repo))
sys.dont_write_bytecode=True
from ba import BA
def estimate(w,mode):
    M=pd.read_csv(w/'meta.csv')
    with np.load(w/'obs.npz') as ob:
        cam,pt,u,v=[ob[k] for k in ['cam','pt','u','v']]
    lrf=None
    if mode=='NL_b-0.1pct':
        ids=json.loads((w/'lrf_kareler.json').read_text())['lrf_kareler']
        ok=(np.hypot(u-(2640+15.215511565928-.5)/2,v-(1978-35.080416378034-.5)/2)<60)&np.isin(cam,ids)
        c=cam[ok]
        lrf=dict(cam=c,pt=pt[ok],r=M.LRFTargetDistance.to_numpy()[c],sig=.15*np.sqrt(np.bincount(c)[c]))
    with np.load(w/('sonuc_'+mode+'.npz')) as z:
        b=BA(z['R'],z['C'],z['X'],z['intr'],cam,pt,u,v,M[['cx','cy','cz']].values,
             np.tile([.05,.05,.10],(len(M),1)),sig_px=.7,lrf=lrf)
        b.lrf_ab[:]=z['ab']; b.wobs=z['wobs']
    original=2*json.loads((w/('sonuc_'+mode+'.json')).read_text())['sd']['f']
    damped=2*np.sqrt(b.covariance_R(1.e-9)[0][0,0])
    assert np.isclose(original,damped,rtol=1e-5), (original,damped)
    try: raw=2*np.sqrt(b.covariance_R(0.)[0][0,0])
    except np.linalg.LinAlgError: raw=np.nan
    return damped,raw
print('mission,block,N_damped,N_undamped,NLb_damped,NLb_undamped',flush=True)
for x in pd.read_csv(repo/'sonuclar/kasim_sinamasi/sinama_tablo.csv').itertuples():
    w=nov/x.gorev/'bloklar'/x.blok
    print(x.gorev,x.blok,*estimate(w,'N'),*estimate(w,'NL_b-0.1pct'),sep=',',flush=True)

