"""Run python fixed_focus.py ENGINE NOVEMBER_ROOT [NLb|N] to select the development fit."""
import os,sys,csv,json,importlib.util,gc
from pathlib import Path
for var in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:
    os.environ[var]='3'
import numpy as np
import pandas as pd
sys.dont_write_bytecode=True
repo=Path(sys.argv[1])
kasim=Path(sys.argv[2])
sys.path.insert(0,str(repo))
from ba import BA
# Sınama sonuçlarını kullanmadan yalnızca geliştirme kümesindeki 16 satırdan doğruyu kur.
dev=pd.read_csv(repo/'sonuclar/birlesik/birlesik_bloklar_16.csv')
assert len(dev)==16
source=sys.argv[3] if len(sys.argv)>3 else 'NLb'
expected={'N':[0.6041322314049586,3701.172727272727],
          'NLb':[0.7001377410467995,3697.084090909091]}
if source not in expected:
    raise SystemExit('Development fit must be N or NLb')
line=np.polyfit(dev.lens_pos_medyan,dev[source+'_f'],1)
assert np.allclose(line,expected[source],rtol=0,atol=1e-8)
def run_block(mission,block,ref):
    w=kasim/mission/'bloklar'/block
    meta=pd.read_csv(w/'meta.csv')
    with np.load(w/'obs.npz') as obs:
        cam,pt,u,v=[obs[name] for name in ['cam','pt','u','v']]
    R=np.load(w/'R0_iyilestirilmis.npy')
    C=meta[['cx','cy','cz']].values
    X=np.load(w/'X0.npy')
    lp=meta.LensPosition.median()
    f=np.polyval(line,lp)
    intr=[f/2,(2640+15.215511565928-0.5)/2,(1978-35.080416378034-0.5)/2,
          -0.108028666868,-0.002843353971,-0.013022509189,-0.000081876674,-0.000283695116]
    sg=np.tile([0.05,0.05,0.10],(len(meta),1))
    ba=BA(R,C,X,intr,cam,pt,u,v,C.copy(),sg,sig_px=0.7,lrf=None,free_intr=[False]+[True]*7)
    ba.run(iters=40,outlier_px=4.,verbose=False)
    assert ba.intr[0]==f/2 and ba.lrf is None
    _,_,dz,rough=ref.dz_points(ba.X)
    nobs=np.bincount(pt[ba.wobs>0],minlength=len(X))
    ok=(nobs>=3)&(rough<0.3)&np.isfinite(dz)
    common=ok.copy()
    data=[dz]
    med=[np.median(dz[ok])]
    for s in ['N','NL_b-0.1pct']:
        with np.load(w/('sonuc_'+s+'.npz')) as z:
            d=z['dz']
            use=(z['nobs']>=3)&(z['rough']<0.3)&np.isfinite(d)
            common &= use
            data.append(d)
            med.append(np.median(d[use]))
    assert common.any()
    return [mission,block,len(meta),lp,round(f,6),int(ok.sum()),*np.round(med,7),int(common.sum()),
            *np.round([np.median(d[common]) for d in data],7)]
def main():
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow(['gorev','blok','kare','LP','sabit_f_px','n_sabit','sabit_dz_m','N_dz_m','NLb_dz_m',
                     'ortak_n','ortak_sabit_m','ortak_N_m','ortak_NLb_m'])
    for mission in ['g5','g7','kt','g6']:
        folder=kasim/mission
        os.environ['LRF_IS']=str(folder)
        os.environ['LRF_REF_DSM']=str(folder/'ref_dsm_NO_1m.tif')
        spec=importlib.util.spec_from_file_location('degerlendir',repo/'damsa_d1_d3_d4/degerlendir.py')
        ref=importlib.util.module_from_spec(spec)
        spec.loader.exec_module(ref)
        for b in json.loads((folder/'bloklar.json').read_text(encoding='utf8'))['bloklar']:
            for name in ['enu_origin','Renu']:
                assert np.array_equal(np.load(folder/(name+'.npy')),np.load(folder/'bloklar'/b['ad']/(name+'.npy')))
            row=run_block(mission,b['ad'],ref)
            writer.writerow(row)
            sys.stdout.flush()
            gc.collect()
        ref._r.close()
        del ref
        gc.collect()
if __name__=='__main__':
    main()

