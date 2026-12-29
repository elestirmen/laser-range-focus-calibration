"""Regenerate the five submission figures from the numerical supplement.
python figures.py OUTPUT_DIR [OPTIONAL_PNG_DIR]
"""
import sys, numpy as np,pandas as pd
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from matplotlib.colors import LinearSegmentedColormap
root=Path(__file__).resolve().parent
D=root/'data'
ENG=root/'code/engine' if (root/'code/engine').exists() else root.parent
O=Path(sys.argv[1]); O.mkdir(parents=True,exist_ok=True)
P=Path(sys.argv[2]) if len(sys.argv)>2 else None
if P:P.mkdir(parents=True,exist_ok=True)
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#617383',
    'axes.linewidth':.7,'axes.labelcolor':'#203245','text.color':'#152f44','xtick.color':'#324c60','ytick.color':'#324c60',
    'xtick.labelsize':8,'ytick.labelsize':8,'axes.titlesize':10,'axes.titleweight':'bold','legend.frameon':False,'legend.fontsize':8,
    'pdf.fonttype':42,'ps.fonttype':42,'axes.axisbelow':True,'grid.color':'#dce3e8','grid.linewidth':.6})
blue='#04577f';amber='#c15d18';dark='#152f44';grey='#74828f';teal='#008374'
def save(f,n):
    f.savefig(O/f'Figure_{n}.pdf',bbox_inches='tight',pad_inches=.07,dpi=650)
    if P:f.savefig(P/f'fig{n}.png',bbox_inches='tight',pad_inches=.07,dpi=420)
    plt.close(f)
def marker(m,c,fill=True):
    return Line2D([],[],marker=m,color=c,mfc=c if fill else 'white',ms=5,lw=0)
def load(name):return pd.read_csv(D/(name+'.csv'))
def size(a):
    a.set_aspect('equal',adjustable='box')
    a.grid()
    a.ticklabel_format(useOffset=False,style='plain')
F=np.load(D/'locations.npz')
fig,ax=plt.subplots(figsize=(5.1,6.65))
cols=[blue,'#6595b0',teal,'#7e5328','#ad4859','#d88a09','#724b99']
labels=['Ürgüp','Karlık Dağ','Mustafapaşa','TERCOM','Damsa D1-D4','Damsa D5-D7','Karlık-Tağar']
for n,c in enumerate(cols,1):
    a=F['g'+str(n)]
    ax.scatter(*a.T,s=1.3,color=c,edgecolors='none')
for j in [1,3]:ax.plot(*F['p'+str(j)].T,lw=.9,color='#1e2024')
ax.plot(*F['ladder'],'^',ms=7,color='black',mfc='white',mew=1.3)
size(ax);ax.set(xlabel='Easting (km)',ylabel='Northing (km)')
handles=[marker('o',c) for c in cols]
for y,title,h,l in [(1.0,'Development',handles[:5],labels[:5]),(.59,'November test',handles[5:],labels[5:]),(.36,'Calibration',[marker('^','k',False),Line2D([],[],color='k',lw=1)],['Ladder site A','Altitude profiles'])]:
    leg=ax.legend(h,l,title=title,loc='upper left',bbox_to_anchor=(1.02,y),borderaxespad=0,handlelength=1.4,labelspacing=.8)
    leg._legend_box.align='left';leg.get_title().set_weight('bold');leg.get_title().set_size(8.5)
    ax.add_artist(leg)
ax.text(1.04,.07,'WGS 84\nUTM zone 36N',transform=ax.transAxes,size=8,color=grey)
ax.text(1.58,.07,' ',transform=ax.transAxes,fontsize=1)
save(fig,1)
K=load('ladder');L=K.assign(g=K.h_m-K.r_m-1619)
S=L.groupby('level_m').agg(r=('r_m','mean'),g=('g','mean'),sd=('g','std'))
p=np.polyfit(S.r.iloc[2:],S.g.iloc[2:],1)
fig,(a,b)=plt.subplots(1,2,figsize=(7.5,3.45),layout='constrained')
a.grid();a.scatter(L.r_m,L.g,s=10,color='#99a7b3',alpha=.65,edgecolors='none')
a.errorbar(S.r,S.g,yerr=S.sd,fmt='o',color=blue,ms=5,lw=1.3,capsize=3)
xx=np.array([90,319]);a.plot(xx,np.polyval(p,xx),'--',color=blue,lw=1.3)
a.set(xlabel='LRF distance (m)',ylabel='PPP height − distance − 1619 m (m)',ylim=(.17,.87))
a.set_title('(a) Hover levels',loc='left')
a.text(.04,.91,'Four-level fit   β = 0.098%',transform=a.transAxes,fontsize=8,color=blue)
a.text(89,.31,'Short levels\nexcluded from fit',fontsize=7.8,color=grey)
U=load('profiles')
sys.dont_write_bytecode=True
sys.path.insert(0,str(ENG/'urgup_irtifa'))
from hfit import huber_fit
design=np.c_[pd.get_dummies(U.profile).values,U.reference_m,U.vz_down_mps]
q,*_=huber_fit(design,U.difference_m.values)
y=U.difference_m.values-design[:,[0,1,3]]@q[[0,1,3]]
for i,c,markerstyle in [(1,blue,'o'),(3,amber,'^')]:
    ok=U.profile==i
    b.scatter(U.reference_m[ok],y[ok],s=10,color=c,alpha=.68,marker=markerstyle,edgecolors='none',label=f'Flight 00{i}')
xx=np.array([100,580]);b.plot(xx,q[2]*xx,'-',color=dark,lw=1.4,label='Profile fit');b.plot(xx,p[0]*xx,'--',color=grey,lw=1.2,label='Ladder fit')
b.set(xlabel='Reference range (m)',ylabel='Adjusted range difference (m)',ylim=(-1.65,1.04))
b.grid();b.legend(loc='lower left',ncol=2,fontsize=7.2,columnspacing=.9,handlelength=1.6)
b.set_title('(b) Moving profiles',loc='left');b.text(.04,.91,'Two-flight fit   β = 0.067%',transform=b.transAxes,fontsize=8,color=blue)
save(fig,2)
A=load('blocks')
fig,(a,b)=plt.subplots(1,2,figsize=(7.25,6.65),gridspec_kw={'width_ratios':[1.85,1],'wspace':.08},sharey=True)
ys=24-np.arange(24)-(np.arange(24)>=16)*.9
for ax in [a,b]:
    ax.grid(axis='x');ax.axvline(0,lw=.9,color=grey,zorder=1)
    ax.axhline(8.05,color=grey,lw=.7,ls='--');ax.set_ylim(-.6,24.9);ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0)
a.set_yticks(ys,labels=A.id)
for i,r in A.iterrows():
    a.plot([r.N_dz,r.NLb_dz],[ys[i]]*2,'-',color='#aebdc5',lw=.95)
for k,c,m,lab in [('N_dz',grey,'o','No LRF'),('NL_dz',amber,'D','Raw LRF'),('NLb_dz',blue,'o','Calibrated LRF')]:
    a.scatter(A[k],ys,c=c,marker=m,s=23 if c==blue else 18,ec='white',lw=.5,label=lab,zorder=4)
b.axvspan(-.1,.1,color='#e9f3f6')
b.scatter(A.NLb_dz,ys,c=blue,s=22,zorder=3)
a.set_xlim(-2.46,1.1);b.set_xlim(-.25,.25);b.set_xticks([-.2,-.1,0,.1,.2])
a.set_title('(a) Three adjustments',loc='left');b.set_title('(b) Calibrated LRF',loc='left')
a.set_xlabel('Block median (m)');b.set_xlabel('Block median (m)')
a.text(-2.39,7.44,'November test',color=grey,fontsize=7.8)
a.legend(ncol=3,bbox_to_anchor=(.78,-.088),loc='upper center',columnspacing=1.5,handletextpad=.3)
save(fig,3)
fig,axs=plt.subplots(2,2,figsize=(6.7,5.8),layout='constrained',gridspec_kw={'height_ratios':[.95,1.05]})
cmap=LinearSegmentedColormap.from_list('dh',['#124568','#469cc0','#f3f3ec','#df9063','#972b28'])
for i,(label,k,lim) in enumerate([('D5 009+011','t7',2.5),('D5 001+004','t6',.60)]):
    z=np.load(D/'points'/(k+'.npz'))
    valid=np.isfinite(z['N'])&np.isfinite(z['NL'])&np.isfinite(z['NLb'])
    for j,(s,name) in enumerate([('N','No LRF'),('NLb','Calibrated LRF')]):
        ax=axs[i,j]
        sc=ax.scatter(z['E'][valid]/1000+660,z['N_coord'][valid]/1000+4260,c=z[s][valid],cmap=cmap,vmin=-lim,vmax=lim,s=1.5,edgecolors='none')
        size(ax); ax.set_facecolor('#f9fafb')
        ax.set_title('('+('abcd'[i*2+j])+')  '+name+'   '+('%+.3f m'%np.median(z[s][valid])).replace('-','−'),loc='left',fontsize=8.6)
        ax.set_xlabel('Easting (km)',size=8)
        ax.xaxis.set_major_locator(MaxNLocator(5,integer=True))
        ax.yaxis.set_major_locator(MaxNLocator(5,integer=True))
        if not j:ax.set_ylabel(label+'\nNorthing (km)',fontsize=8.5)
    cb=fig.colorbar(sc,ax=axs[i,:],shrink=.77,pad=.02,extend='both',ticks=np.linspace(-lim,lim,5))
    cb.set_label('Height difference (m)',size=8)
save(fig,4)
fig,(a,b)=plt.subplots(1,2,figsize=(7.5,3.7),layout='constrained',gridspec_kw={'width_ratios':[1.3,1]})
d=A[A['sample']=='development'];t=A[A['sample']=='test']
fit=np.polyfit(d.lp,d.NLb_f,1)
a.scatter(A.lp,A.N_f,marker='x',s=24,lw=1.2,c=grey,label='No LRF')
a.scatter(d.lp,d.NLb_f,c=blue,s=26,zorder=4,label='Development, NLb')
a.scatter(t.lp,t.NLb_f,ec=amber,fc='white',marker='D',s=25,lw=1.5,zorder=5,label='Test, NLb')
for x,l in [([16,32],'-'),([32,35],'--')]:a.plot(x,np.polyval(fit,x),l,lw=1.3,color=blue)
a.set(xlim=(14,36),ylim=(3691,3746),xlabel='Median LensPosition (steps)',ylabel='Focal length (px)');a.grid()
a.ticklabel_format(useOffset=False,style='plain');a.legend(loc='lower center',bbox_to_anchor=(.5,-.295),fontsize=7.2,handletextpad=.12,ncol=3,columnspacing=.6);a.set_xticks([16,20,24,28,32,35])
a.set_title('(a) Focal length by block',loc='left')
err=t.NLb_f-np.polyval(fit,t.lp)
b.axvline(0,lw=.85,c=grey)
yy=np.arange(7,-1,-1);b.hlines(yy,0,err,color='#ccac8d',lw=1.5);b.scatter(err,yy,s=22,c=amber)
b.set_yticks(yy,t.id);b.tick_params(axis='y',length=0,labelsize=7.5)
b.set(xlim=(-2,3.05),ylim=(-.75,7.7),xlabel='Estimated − predicted f (px)')
b.grid(axis='x');b.set_title('(b) November residuals',loc='left')
save(fig,5)

