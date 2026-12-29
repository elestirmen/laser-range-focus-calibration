"""Post hoc check of nadir-only initialization in two November blocks.
Usage: python gimbal.py PATH_TO_REPOSITORY NOVEMBER_ROOT FRESH_OUTPUT_DIR
Input matches use only nadir image descriptors and horizontal PPP positions.
No AT rotations, adjusted tie points or yaw adjustment from Terra are read.
The reference DSM is used for scoring only.
"""
import os,sys,subprocess,json
from pathlib import Path
for k in ['MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS']: os.environ[k]='3'
os.environ['PYTHONUTF8']='1'
os.environ['PYTHONDONTWRITEBYTECODE']='1'
import numpy as np
import pandas as pd
from scipy.spatial.transform import Rotation
repo,nov,root=[Path(v).resolve() for v in sys.argv[1:]]
def solve(mission,block):
    source=nov/mission
    work=root/mission/block
    (work/'feat').mkdir(parents=True,exist_ok=False)
    cols=['dosya','cx','cy','cz','GimbalYawDegree','GimbalPitchDegree','GimbalRollDegree',
          'GpsLongitude','GpsLatitude','LRFTargetLon','LRFTargetLat','LRFTargetDistance','LRFStatus']
    meta=pd.read_csv(source/'meta.csv',usecols=cols)
    wanted=pd.read_csv(source/'bloklar'/block/'meta.csv',usecols=['dosya'])
    frame=meta[meta.dosya.isin(wanted.dosya)].copy()
    assert list(frame.dosya)==list(wanted.dosya)
    remap=np.full(len(meta),-1,dtype=np.int32)
    remap[frame.index]=np.arange(len(frame))
    frame.to_csv(work/'meta.csv',index=False)
    for f in ['Renu','enu_origin']: np.save(work/f,np.load(source/(f+'.npy')))
    # Gimbal heading, pitch and roll are NED Euler angles. No heading correction.
    R=Rotation.from_euler('ZYX',frame[['GimbalYawDegree','GimbalPitchDegree','GimbalRollDegree']].values,degrees=True).as_matrix()
    axes=np.array([[0,0,1],[1,0,0],[0,1,0]])
    ned=np.array([[0,1,0],[1,0,0],[0,0,-1]])
    np.save(work/'R0.npy',(ned@R@axes).transpose(0,2,1))
    for file in frame.dosya:
        f=Path(file).stem+'.npz'
        with np.load(source/'feat'/f) as data: np.savez(work/'feat'/f,xy=data['xy'])
    for fn in sorted(source.glob('match_*.npz')):
        with np.load(fn) as z:
            i,j=remap[z['i']],remap[z['j']]
            use=(i>=0)&(j>=0)
            np.savez(work/fn.name,i=i[use],j=j[use],fi=z['fi'][use],fj=z['fj'][use])
    env=dict(os.environ,LRF_IS=str(work),LRF_REF_DSM=str(source/'ref_dsm_NO_1m.tif'))
    for s,args in [('tracks',['izler_dm.py']),('N',['calistir_dm.py','N']),
                   ('NLb',['calistir_dm.py','NL','b=-0.001','etiket=NL_b-0.1pct'])]:
        print(mission,block,s,flush=True)
        with open(work/(s+'.log'),'w',encoding='utf8') as log:
            cmd=[sys.executable,'-B','-u',str(repo/'damsa_d1_d3_d4'/args[0])]+args[1:]
            subprocess.run(cmd,env=env,cwd=work,check=True,stdout=log,stderr=subprocess.STDOUT)
    out=dict(mission=mission,block=block,images=len(frame),tracks=len(np.load(work/'X0.npy')),
             laser_images=len(json.loads((work/'lrf_kareler.json').read_text())['lrf_kareler']))
    masks=[]; values=[]
    for s,file in [('N','N'),('NLb','NL_b-0.1pct')]:
        with np.load(work/('sonuc_'+file+'.npz')) as z:
            m=(z['rough']<0.3)&(z['nobs']>=3)&np.isfinite(z['dz'])
            masks.append(m); values.append(z['dz'])
            out[s]=dict(n=int(m.sum()),f=float(2*z['intr'][0]),med=float(np.median(z['dz'][m])))
    ok=masks[0]&masks[1]
    out.update(n_common=int(ok.sum()),common_N=float(np.median(values[0][ok])),common_NLb=float(np.median(values[1][ok])))
    (work/'check.json').write_text(json.dumps(out,indent=2))
    print(out,flush=True)
for m,b in [('g7','b_006'),('g5','b_009_011')]: solve(m,b)

