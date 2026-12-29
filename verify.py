"""Recompute the principal numerical comparisons from Supplement S1.
Run python verify.py from any directory. No field files or network needed.
"""
from pathlib import Path
import sys,json,hashlib
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
D=root/'data'
ENG=root/'code/engine' if (root/'code/engine').exists() else root.parent
sys.dont_write_bytecode=True
sys.path.insert(0,str(ENG/'urgup_irtifa'))
from hfit import huber_fit
def read(k):return pd.read_csv(D/(k+'.csv'))
def rms(a):return np.sqrt(np.mean(np.square(np.array(a)),axis=0))
def js(p):return json.loads(p.read_text(encoding='utf-8-sig'))
a=read('blocks')
t=a[a['sample']=='test']
d=a[a['sample']=='development']
assert len(t)==8 and len(d)==16
cols=['N_dz','NL_dz','NLb_dz']
for name,g in [('development',d),('test',t),('all',a),('outside Damsa',a[~a.mission.str.startswith('D')]),('test except D5',t[t.mission!='D5'])]:
    values=g[cols].values
    print(name,'N, NL, NLb RMS in m',rms(values).round(6),'median absolute offsets',np.median(abs(values),axis=0))
    print('Improved',sum(abs(values[:,2])<abs(values[:,0])),'equal',sum(abs(values[:,2])==abs(values[:,0])))
print('Reduction (%)',100*(1-rms(a.NLb_dz)/rms(a.N_dz)))
print('GSD RMS',rms(a[cols].values/(a.gsd_cm.values[:,None]/100)))
for frame,n in [(a,3),(t,2)]:print('Largest squared residuals, fraction',np.sort(frame.N_dz**2)[-n:].sum()/(frame.N_dz**2).sum())
p,c=np.polyfit(d.lp,d.NLb_f,1,cov=True)
err=t.NLb_f-np.polyval(p,t.lp)
print('Development f regression, SE of slope, test RMS and max',p,np.sqrt(c[0,0]),rms(err),abs(err).max())
print('All slopes, r',np.polyfit(a.lp,a.NLb_f,1),a.lp.corr(a.NLb_f),a.lp.corr(a.N_f))
assert np.allclose(rms(a[cols]),[.803617,.280672,.09136],atol=1e-6)
assert (abs(t.NLb_dz)<=.25).all() and (abs(t.NLb_dz)*100/t.gsd_cm<=3.5).all() and rms(t.NLb_dz)<min(.13,rms(t.N_dz))
assert (t.NL_dz<0).all() and (t.NLb_dz-t.NL_dz).between(.20,.40).all()
assert rms(err)<2 and abs(err).max()<4 and min(t.N_sdf/t.NLb_sdf)>2
k=read('november')
print('P5 beta % median, range, number in range',k.beta_pct.median(),k.beta_pct.min(),k.beta_pct.max(),k.beta_pct.between(.03,.16).sum())
assert np.isclose(k.beta_pct.median(),.085) and k.beta_pct.between(.03,.16).sum()==7
print('P6 ineligible, see protocol and group files.')
q=read('screening')
print('Rejected development images',len(q),q[q.other_metadata_flag=='True'].stereo_class.value_counts().to_dict())
off=np.load(D/'offsets.npz')['offset']
print('Test offsets, status other, rejected, valid quantiles',len(off),np.isnan(off).sum(),(off>=10).sum(),np.percentile(off[off<10],[5,50,95]))
L=read('ladder')
S=L.assign(z=L.h_m-L.r_m).groupby('level_m').mean()
for B in [S.iloc[2:],S]:
    slope,V=np.polyfit(B.r_m,B.z,1,cov=True)
    print('Ladder',len(B),-100*slope[0],100*np.sqrt(V[0,0]))
f=read('profiles')
b,se,_,nmad=huber_fit(np.c_[pd.get_dummies(f.profile).values,f.reference_m,f.vz_down_mps],f.difference_m.values)
print('Profiles estimates, SE, NMAD',b,se,nmad)
v=read('below_camera')
fit,C=np.polyfit(v.r_m,v.excess_m,1,cov=True)
print('Below camera fit',fit,np.sqrt(C.diagonal()))
for file in sorted(D.glob('sim*.json')):
    print(file.stem,pd.DataFrame(js(file)).groupby('varyant').agg({'dz_medyan':['size','mean','std','min','max'],'dz_rmse':'mean'}))
engine=ENG/'kasim_sinamasi'
protocol=(engine/'PROTOKOL.md').read_text(encoding='utf-8')
for name in ['gorevler','hazirla','hazirlik','ref_1m','bloklar','kos','degerlendir_sinama']:
    assert hashlib.sha256((engine/(name+'.py')).read_bytes().replace(b'\r\n',b'\n')).hexdigest()[:16] in protocol
rng=np.random.default_rng(20261218)
def grid_sd(E,N,dz,width):
    # Draw the observed number of occupied cells with replacement.
    # Sum multiplicities in sorted height order for the exact sample median.
    _,group=np.unique(np.floor(np.c_[E,N]/width),axis=0,return_inverse=True)
    ix=np.argsort(dz)
    y=dz[ix]
    g=group.ravel()[ix]
    nc=int(g.max()+1)
    vals=[]
    for _ in range(20):
        w=rng.multinomial(nc,np.full(nc,1/nc),size=50)
        c=np.cumsum(w[:,g],axis=1,dtype=np.int32)
        n=c[:,-1:]
        l=np.argmax(c>(n-1)//2,axis=1)
        h=np.argmax(c>n//2,axis=1)
        vals.extend((y[l]+y[h])/2)
    return float(np.std(vals,ddof=1))*1000
out=[]
for row in k.itertuples():
    z=np.load(D/'points'/(row.file_key+'.npz'))
    y=np.stack([z[mode] for mode in ['N','NL','NLb']],axis=1)
    original=t[t.id==row.id].iloc[0]
    assert np.allclose(np.nanmedian(y,axis=0).round(3),original[cols].values.astype(float))
    ok=np.isfinite(y).all(axis=1)
    m=ok&~z['direct']
    sel=np.isfinite(z['NLb'])
    dz=z['NLb'][sel]
    boot=[grid_sd(z['E'][sel],z['N_coord'][sel],dz,width) for width in [100,250,500]]
    out.append([row.id,int(ok.sum()),*np.median(y[ok],axis=0),int(m.sum()),*np.median(y[m],axis=0),*boot])
R=pd.DataFrame(out,columns=['id','n_common','N','NL','NLb','n_indirect','N_indirect','NL_indirect','NLb_indirect','s100_mm','s250_mm','s500_mm'])
print(R.round(5).to_string(index=False))
print('Matched n and RMS',R.n_common.sum(),rms(R[['N','NL','NLb']]))
print('Matched excluding direct terms',R.n_indirect.sum(),rms(R[['N_indirect','NL_indirect','NLb_indirect']]))
assert R.n_common.sum()==108154 and R.n_indirect.sum()==99235
if '--save' in sys.argv:R.to_csv(D/'point_checks.csv',index=False)
# Compare the two calibrations in manuscript order. Eligibility can differ by fit.
B=read('fixed_focus').set_index('id',verify_integrity=True).loc[t.id]
F=read('fixed_focus_N').set_index('id',verify_integrity=True).loc[t.id]
keys=['mission','block','images','LP','N_dz_m','NLb_dz_m']
assert F[keys].equals(B[keys])
assert np.array_equal(F.LP.to_numpy(),t.lp.to_numpy())
assert np.array_equal(F[['N_dz_m','NLb_dz_m']].values.round(3),t[['N_dz','NLb_dz']].values)
for source,frame,expected,n in [('N',F,.163,108148),('NLb',B,.120,108162)]:
    line,cov=np.polyfit(d.lp,d[source+'_f'],1,cov=True)
    assert np.allclose(frame.predicted_f_px,np.polyval(line,frame.LP),rtol=0,atol=5.1e-7)
    # Formal standard error of the fitted line at the November focus positions.
    se=np.sqrt(cov[1,1]+2*frame.LP*cov[0,1]+frame.LP**2*cov[0,0])
    scatter=rms(d[source+'_f']-np.polyval(line,d.lp))
    print('Slope SE, r, residual RMS, SE of line in px',np.sqrt(cov[0,0]),d.lp.corr(d[source+'_f']),scatter,se.min(),se.max())
    assert np.array_equal(np.round([np.sqrt(cov[0,0]),d.lp.corr(d[source+'_f'])],3 if source=='N' else 2),[.564,.275] if source=='N' else [.08,.92])
    assert np.array_equal(np.round([se.min(),se.max()],1),[2.7,6.4] if source=='N' else [.4,.9])
    assert frame.n_common.sum()==n
    print('Development fit from',source,line,'common tracks',n)
    for fields in [['N_dz_m','fixed_dz_m','NLb_dz_m'],['common_N_m','common_fixed_m','common_NLb_m']]:
        v=frame[fields].values
        print('N, fixed f, NLb',rms(v),abs(v).max(axis=0),sum(abs(v[:,2])<abs(v[:,1])))
        assert np.array_equal(rms(v).round(3),[.915,expected,.093])
V=np.column_stack([F.N_dz_m,F.fixed_dz_m,B.fixed_dz_m,B.NLb_dz_m])
med=np.median(abs(V),axis=0)
print('Table 6 and 7 comparison in m (N, N fit, NLb fit, NLb), RMS',rms(V),'median absolute offset',med)
assert np.array_equal(med.round(3),[.123,.159,.093,.059])
assert np.array_equal(abs(V).max(axis=0).round(3),[2.093,.247,.263,.206])
# Height change per pixel of fixed focal length, from the two fixed-f solutions.
sens=(F.fixed_dz_m-B.fixed_dz_m)/(F.predicted_f_px-B.predicted_f_px)
print('Height sensitivity in m per px',sens.min(),sens.max())
assert sens.between(-.077,-.069).all() and round(sens.mean(),2)==-.07 and round(rms(d.N_f-np.polyval(np.polyfit(d.lp,d.N_f,1),d.lp)))==10
assert np.array_equal((abs(V[:,1:])>abs(V[:,:-1])).sum(axis=0),[5,2,2])
assert set(B.index[abs(B.fixed_dz_m)<abs(B.NLb_dz_m)])=={'D5 009+011','D5 013+014'}
# Post hoc controls of Table 7 and the camera height departures of Section 5.5.
Q=read('controls')
assert len(Q)==64 and Q.groupby('solution').size().eq(8).all()
P=Q.pivot(index='id',columns='solution',values='dz_m').loc[t.id]
assert np.allclose(P.NLb,B.NLb_dz_m,rtol=0,atol=1e-6)
for name,want in {'factory':[.615,.645,.818],'mean_N':[.225,.186,.405],'mean_NLb':[.259,.254,.392],'line_ranges':[.116,.093,.256],
                  'relief':[.095,.057,.218],'scale_profile':[.137,.122,.180],'N_tight':[.522,.105,1.181]}.items():
    x=P[name].to_numpy()
    got=[rms(x),np.median(abs(x)),abs(x).max()]
    print('Control',name,'RMS, median and maximum absolute offset (m)',np.round(got,4))
    assert np.array_equal(np.round(got,3),want)
assert np.isclose(Q[Q.solution=='mean_N'].f_px,d.N_f.mean(),atol=1e-3).all() and np.isclose(Q[Q.solution=='mean_NLb'].f_px,d.NLb_f.mean(),atol=1e-3).all()
assert np.allclose(Q[Q.solution=='line_ranges'].set_index('id').f_px.loc[t.id],B.predicted_f_px,rtol=0,atol=1e-4)
assert round(abs(P.relief-B.NLb_dz_m).max(),3)==.012 and (P.scale_profile<0).sum()==7
H=read('camera_heights')
assert len(H)==4070
S={}
for i,key in zip(t.id,t.file_key):
    h=H[H.file_key==key]
    xy=(h[['E','N_coord']]-h[['E','N_coord']].mean()).to_numpy()/1000
    G=np.c_[np.ones(len(h)),xy,xy[:,0]**2,xy[:,1]**2,xy[:,0]*xy[:,1]]
    for z in ['N','NLb','Terra']:
        y=h[z+'_minus_PPP_m'].to_numpy()
        S[i,z]=y.std(),1-np.var(y-G@np.linalg.lstsq(G,y,rcond=None)[0])/np.var(y)
    S[i,'r']=np.corrcoef(h.NLb_minus_PPP_m,h.Terra_minus_PPP_m)[0,1]
    print('Camera heights minus PPP',i,'SD and quadratic share for N, NLb, Terra',np.round([S[i,z] for z in ['N','NLb','Terra']],3).tolist(),'r',round(S[i,'r'],2))
bent=['D5 009+011','D5 013+014']
assert [round(S[i,'NLb'][0],2) for i in bent]==[.17,.15] and [round(S[i,'NLb'][1],2) for i in bent]==[.87,.74]
assert [round(S[i,'Terra'][0],2) for i in bent]==[.11,.10] and [round(S[i,'r'],2) for i in bent]==[.84,.59]
other=[S[i,'NLb'] for i in t.id if i not in bent]
assert max(x[0] for x in other)<.07 and round(max(x[1] for x in other),2)==.32
assert round(S['D5 001+004','Terra'][0],2)==.11 and round(S['D5 001+004','NLb'][0],2)==.03
gap=(t.set_index('id').N_f-t.set_index('id').NLb_f).loc[bent].round(1).tolist()
assert gap==[25.6,18.6]
A=read('covariance')
print('Maximum change in focal SD in px',np.max(abs(A[['N_damped','NLb_damped']].values-A[['N_undamped','NLb_undamped']].values)))
for m in ['g5','g7']:
    g=js(D/'gimbal'/(m+'.json'))
    print('Gimbal reconstruction',m,g['block'],g['N']['med'],g['NLb']['med'])
# Cross-check the historical row order, the partitions and the target screen.
legacy=ENG/'sonuclar'
old=pd.concat([pd.read_csv(legacy/'birlesik/birlesik_bloklar_16.csv'),pd.read_csv(legacy/'kasim_sinamasi/sinama_tablo.csv')],ignore_index=True)
idx=[1,0,*range(2,16),21,22,23,16,17,18,19,20]
assert np.allclose(old.iloc[idx][cols].values,a[cols].values)
assert d.images.sum()==7833 and t.images.sum()==4070
groups=[js(j) for j in sorted((D/'groups').glob('*.json'))]
assert all(len(g['karma'])==0 for g in groups)
totals=[sum(b['n'] for g in groups for b in g[z]) for z in ('bloklar','disarida_kalan_gruplar','atilan_kumeler')]
assert totals==[4070,266,4] and k.two_view.sum()==6526
print('Images retained / small groups / transients',totals)
V=read('november_targets')
assert len(V)==4070 and V.normal.sum()==4069 and ((V.separation_m>=10)&V.normal).sum()==50
for j in k.itertuples():
    u=V[V.file_key==j.file_key]
    x=u[u.normal & (u.separation_m<10)&(u.roughness_m<.30)&np.isfinite(u.target_distance_m)]
    assert len(x)==j.n_target and np.array_equal(u.index[u.used_P5],x.index)
    beta=-100*np.median(x.target_distance_m-x.range_m)/np.median(x.range_m)
    assert round(beta,3)==j.beta_pct
    assert abs(np.median(u.AT_minus_PPP_m)-j.median_AT_minus_PPP_m)<1e-9
    assert u.used_adjustment.sum()==t[t.file_key==j.file_key].n_LRF_logged.iloc[0]
    assert abs(u.vz_down_mps[u.used_adjustment].mean()-j.mean_vertical_speed_used)<1e-9
assert np.allclose(R.iloc[:,1:].values,read('point_checks').iloc[:,1:].values,rtol=1e-6,atol=1e-7)
assert np.isclose(np.median(read('damsa_target').beta_pct),.085)
print('Development Damsa vertical diagnostic (%)',100*np.median(read('below_camera').excess_m.iloc[6:]/read('below_camera').r_m.iloc[6:]))
print('November shift limits (m)',(t.NLb_dz-t.NL_dz).min(),(t.NLb_dz-t.NL_dz).max())
print('Maximum NLb (GSD)',np.max(np.abs(100*t.NLb_dz/t.gsd_cm)))
print('Fixed-f comparison, common count / proportional RMS gain (%)',B.n_common.sum(),100*(1-rms(B.NLb_dz_m)/rms(B.fixed_dz_m)))
assert B.n_common.sum()==108162
for test in ['tercom','mixed_g3','mixed_g4','damsa2']:
    q=js(D/(test+'.json'))
    if test=='tercom':
        for name,s in q.items():
            if isinstance(s,dict) and 'ab' in s:print('TERCOM',name,s['ab'],s['dz']['medyan'])
    if test.startswith('mixed'):
        for name,s in q.items():
            if isinstance(s,dict) and 'grup_medyan' in s:print(test,name,s['grup_medyan'])
    if test=='damsa2':
        for name,s in q.items():
            b=s.get('NL_b-0.1pct',{}) if isinstance(s,dict) else {}
            if len(b.get('ucus_medyan',{}))==4:print('D2 pooled',b['dz']['medyan'],b['ucus_medyan'])
for test in sorted(D.glob('urgup_*.json')):
    q=js(test)
    print('Ürgüp',test.stem,2*q['intr'][0],2*q['sd']['f'],q['dz_puruzsuz']['medyan'])
print('Verified')


