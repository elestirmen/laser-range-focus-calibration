"""Refresh the November target screen from the intermediate survey records.
python code/target_extract.py code/engine NOVEMBER_ROOT OUTPUT.csv
"""
import numpy as np,pandas as pd,sys,os,json,gc,importlib.util
from pathlib import Path
from pyproj import Transformer
eng,root,out=map(lambda x:Path(x).resolve(),sys.argv[1:])
items=pd.read_csv(Path(__file__).resolve().parents[1]/'data/november.csv')
tr=Transformer.from_crs(4326,32636,always_xy=True)
rows=[]
for mission,group in items.groupby('mission'):
    parent=root/mission
    os.environ['LRF_IS']=str(parent)
    os.environ['LRF_REF_DSM']=str(parent/'ref_dsm_NO_1m.tif')
    sp=importlib.util.spec_from_file_location('degerlendir',eng/'damsa_d1_d3_d4/degerlendir.py')
    D=importlib.util.module_from_spec(sp);sp.loader.exec_module(D)
    for row in group.itertuples():
        w=parent/'bloklar'/row.block
        M=pd.read_csv(w/'meta.csv')
        R=M.LRFTargetDistance.values
        x,y=tr.transform(M.GpsLongitude.values,M.GpsLatitude.values)
        a,b=tr.transform(M.LRFTargetLon.values,M.LRFTargetLat.values)
        sep=np.hypot(a-x,b-y)
        E=M.E.values+(a-x);N=M.N.values+(b-y)
        ref=D.sample(E,N);rr=D.sample(E,N,D.ROUGH)
        d=np.sqrt((M.E-E)**2+(M.N-N)**2+(M.h-ref)**2).values
        use=(M.LRFStatus.values=='Normal')&np.isfinite(ref)&(rr<.30)&(sep<10)
        beta=-100*np.median((d-R)[use])/np.median(R[use])
        assert round(beta,3)==row.beta_pct and use.sum()==row.n_target
        used=json.loads((w/'lrf_kareler.json').read_text())['lrf_kareler']
        kept=np.isin(np.arange(len(M)),used)
        print(row.id, use.sum(),beta,kept.sum(),np.median(M.at_h-M.h))
        rows.append(pd.DataFrame({'file_key':row.file_key,'row_index':np.arange(len(M)),
           'normal':M.LRFStatus.values=='Normal','separation_m':sep,'roughness_m':rr,
           'range_m':R,'target_distance_m':d,'used_P5':use,'used_adjustment':kept,
           'vz_down_mps':M.FlightZSpeed,'AT_minus_PPP_m':M.at_h-M.h}))
    D._r.close();del D;gc.collect()
pd.concat(rows,ignore_index=True).to_csv(out,index=False)

