"""Camera heights of N, NLb and Terra minus PPP for the eight November blocks.

Run python camera_heights.py NOVEMBER_ROOT > camera_heights_run.csv. Only archived
solutions are read. PPP positions are the camera priors of the adjustments.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(sys.argv[1])
blocks=pd.read_csv(Path(__file__).resolve().parents[1]/'data/november.csv')
rows=[]
for r in blocks.itertuples():
    w=root/r.mission/'bloklar'/r.block
    m=pd.read_csv(w/'meta.csv')
    up={name:np.load(w/file)['C'][:,2]-m.cz.values for name,file in
        [('N','sonuc_N.npz'),('NLb','sonuc_NL_b-0.1pct.npz')]}
    rows.append(pd.DataFrame(dict(file_key=r.file_key,image=np.arange(len(m)),E=(m.E-660000).round(2),
        N_coord=(m.N-4260000).round(2),N_minus_PPP_m=up['N'].round(4),NLb_minus_PPP_m=up['NLb'].round(4),
        Terra_minus_PPP_m=(m.at_h-m.h).round(4))))
pd.concat(rows,ignore_index=True).to_csv(sys.stdout,index=False,lineterminator='\n')
