"""Post hoc control adjustments of the eight November blocks.

Run python controls.py ENGINE NOVEMBER_ROOT [MISSIONS] > controls_run.csv, with MISSIONS
a comma-separated subset of g5,g7,kt,g6. Archived solutions are read and never changed.

Solutions
  NLb            repeats the archived solution as a check of the set-up
  mean_N         f fixed at the mean of the 16 development N focal lengths, no ranges
  mean_NLb       f fixed at the mean of the 16 development NLb focal lengths, no ranges
  factory        f fixed at the DewarpData focal length, no ranges
  line_ranges    f fixed at the NLb fit, with current calibrated ranges
  relief         NLb, but each point depth is compared with the corrected range plus the
                 deviation of that point from its neighbourhood mean in solution N
  scale_profile  NLb with b = -0.00067 from the moving profiles
  N_tight        N with PPP standard deviations of 0.01 m on all axes
"""
import os,sys,csv,json,importlib.util,gc
from pathlib import Path
for var in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:
    os.environ[var]='4'
import numpy as np
import pandas as pd
from pyproj import Transformer
sys.dont_write_bytecode=True
repo=Path(sys.argv[1])
root=Path(sys.argv[2])
missions=sys.argv[3].split(',') if len(sys.argv)>3 else ['g5','g7','kt','g6']
sys.path.insert(0,str(repo))
from ba import BA
FACTORY=3708.388788970031
CX=(2640+15.215511565928-0.5)/2
CY=(1978-35.080416378034-0.5)/2
LENS=[-0.108028666868,-0.002843353971,-0.013022509189,-0.000081876674,-0.000283695116]
dev=pd.read_csv(repo/'sonuclar/birlesik/birlesik_bloklar_16.csv')
assert len(dev)==16
line=np.polyfit(dev.lens_pos_medyan,dev.NLb_f,1)

def range_terms(meta,cam,pt,u,v,R,C,X,b,relief=None):
    """Same selection and weights as the engine (half-resolution pixels)."""
    tr=Transformer.from_crs('EPSG:4326','EPSG:32636',always_xy=True)
    e1,n1=tr.transform(meta.GpsLongitude.values,meta.GpsLatitude.values)
    e2,n2=tr.transform(meta.LRFTargetLon.values,meta.LRFTargetLat.values)
    valid=(meta.LRFStatus=='Normal').values&(np.hypot(e2-e1,n2-n1)<10)&np.isfinite(meta.LRFTargetDistance.values)
    near=(np.hypot(u-CX,v-CY)<60)&valid[cam]
    c,p=cam[near],pt[near]
    q=pd.DataFrame(dict(c=c,p=p,d=np.einsum('nj,nj->n',R[c,2,:],X[p]-C[c])))
    s=q.groupby('c').d.agg(['count','std'])
    q=q[q.c.isin(s[(s['count']>=3)&(s['std']<0.75)].index)]
    c,p=q.c.values,q.p.values
    r=meta.LRFTargetDistance.values[c]*(1+b)
    if relief is not None:
        d=pd.Series(np.einsum('nj,nj->n',relief['R'][c,2,:],relief['X'][p]-relief['C'][c]))
        r=r+(d-d.groupby(c).transform('mean')).values
    return dict(cam=c,pt=p,r=r,sig=0.15*np.sqrt(q.groupby('c').c.transform('size').values))

def run_block(mission,block,ref,writer):
    w=root/mission/'bloklar'/block
    meta=pd.read_csv(w/'meta.csv')
    with np.load(w/'obs.npz') as obs:
        cam,pt,u,v=[obs[name] for name in ['cam','pt','u','v']]
    R=np.load(w/'R0_iyilestirilmis.npy')
    C=meta[['cx','cy','cz']].values
    X=np.load(w/'X0.npy')
    N=dict(np.load(w/'sonuc_N.npz'))
    L=dict(np.load(w/'sonuc_NL_b-0.1pct.npz'))
    keep=[(z['nobs']>=3)&(z['rough']<0.3)&np.isfinite(z['dz']) for z in (N,L)]
    lp=meta.LensPosition.median()
    ranges=lambda b=-0.001,relief=None:range_terms(meta,cam,pt,u,v,R,C,X,b,relief)
    used=json.loads((w/'lrf_kareler.json').read_text())['lrf_kareler']
    assert sorted(set(ranges()['cam'].tolist()))==sorted(used)
    at_line=np.polyval(line,lp)
    runs=[('NLb',None,ranges(),None),('mean_N',dev.N_f.mean(),None,None),
          ('mean_NLb',dev.NLb_f.mean(),None,None),('factory',FACTORY,None,None),
          ('line_ranges',at_line,ranges(),None),('relief',None,ranges(relief=N),None),
          ('scale_profile',None,ranges(-0.00067),None),('N_tight',None,None,0.01)]
    for name,f,lrf,tight in runs:
        sg=np.tile([0.05,0.05,0.10] if tight is None else [tight]*3,(len(meta),1))
        ba=BA(R,C,X,[(f or FACTORY)/2,CX,CY]+LENS,cam,pt,u,v,C.copy(),sg,sig_px=0.7,lrf=lrf,
              free_intr=[f is None]+[True]*7)
        ba.run(iters=40,outlier_px=4.,verbose=False)
        assert f is None or ba.intr[0]==f/2
        _,_,dz,rough=ref.dz_points(ba.X)
        nobs=np.bincount(pt[ba.wobs>0],minlength=len(X))
        ok=(nobs>=3)&(rough<0.3)&np.isfinite(dz)
        common=ok&keep[0]&keep[1]
        m=np.median(dz[ok])
        writer.writerow([mission,block,len(meta),lp,name,round(2*ba.intr[0],4),int(ok.sum()),round(m,7),
                         round(1.4826*np.median(abs(dz[ok]-m)),5),int(common.sum()),
                         *np.round([np.median(d[common]) for d in (dz,N['dz'],L['dz'])],7),
                         round((ba.C-C)[:,2].std(),5)])
        sys.stdout.flush()
        del ba
        gc.collect()

def main():
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow(['mission','block','images','LP','solution','f_px','n','dz_m','nmad_m','n_common',
                     'common_dz_m','common_N_m','common_NLb_m','sd_camera_up_m'])
    for mission in missions:
        folder=root/mission
        os.environ['LRF_IS']=str(folder)
        os.environ['LRF_REF_DSM']=str(folder/'ref_dsm_NO_1m.tif')
        spec=importlib.util.spec_from_file_location('degerlendir',repo/'damsa_d1_d3_d4/degerlendir.py')
        ref=importlib.util.module_from_spec(spec)
        spec.loader.exec_module(ref)
        for b in json.loads((folder/'bloklar.json').read_text(encoding='utf8'))['bloklar']:
            run_block(mission,b['ad'],ref,writer)
        ref._r.close()
if __name__=='__main__':
    main()
