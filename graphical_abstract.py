"""Graphical abstract. Run python graphical_abstract.py OUTPUT_DIRECTORY."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon,Rectangle
from matplotlib.lines import Line2D
out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
D=Path(__file__).resolve().parent/'data'
b=pd.read_csv(D/'blocks.csv');b=b[b['sample']=='test']
c=pd.read_csv(D/'fixed_focus.csv')
assert len(c)==8 and set(c.id)==set(b.id)
rms=lambda x:np.sqrt(np.mean(x**2))
v=[rms(b.N_dz),rms(b.NL_dz),rms(c.fixed_dz_m),rms(b.NLb_dz)]
slate='#142f45';grey='#607587';blue='#00577b';orange='#b54f16';teal='#007969'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':slate,'pdf.fonttype':42})
f=plt.figure(figsize=(8.2,3.95))
f.text(.035,.91,'How much do current laser ranges add?',fontsize=19,weight='bold')
f.text(.036,.838,'Nadir bundle adjustment without ground control. One camera, eight later blocks.',fontsize=11.6)
ax=f.add_axes([.024,.17,.28,.595])
ax.set(xlim=(0,1),ylim=(0,1));ax.axis('off')
ax.add_patch(Polygon([[.5,.804],[.045,.162],[.955,.162]],facecolor='#e9f3f6',edgecolor='#87aaba',lw=1.2))
ax.add_patch(Rectangle((.37,.815),.26,.085,fc=slate))
ax.add_patch(Rectangle((.464,.795),.072,.036,fc=slate))
ax.plot([.5,.5],[.79,.16],c=orange,lw=2.3)
ax.plot([.02,.98],[.162,.162],c=slate,lw=1.4)
ax.scatter([.387,.432,.538,.579],[.162]*4,s=42,fc=blue,ec='white',zorder=4)
ax.scatter([.5],[.162],s=68,marker='D',fc=orange,ec='white',zorder=4)
ax.text(.5,.94,'PPP camera position',ha='center',fontsize=12,weight='bold')
ax.text(.46,.37,'Laser\nrange',ha='right',va='center',color=orange,fontsize=12,weight='bold')
ax.text(.5,.037,'Nearby tie points',ha='center',fontsize=12,color=blue,weight='bold')
f.add_artist(Line2D([.329,.329],[.18,.755],transform=f.transFigure,c='#c4d6de',lw=1.3))
f.text(.361,.738,'RMS of block-median height differences (m)',fontsize=12.8,weight='bold')
bars=f.add_axes([.652,.179,.31,.53])
bars.set_xlim(0,1.22);bars.set_ylim(-.5,3.5);bars.axis('off')
labels=['Free f, no ranges','Free f, raw ranges','Fixed f from prior flights\n(calibrated with ranges)','Free f, calibrated ranges']
for j,(x,lab,color) in enumerate(zip(v,labels,[grey,orange,blue,teal])):
    y=3-j
    f.text(.36,.179+.53*((y+.5)/4),lab,fontsize=11.25,va='center',color=slate if j<3 else teal,weight='normal' if j<3 else 'bold')
    bars.barh([y],[x],height=.48,color=color)
    bars.text(x+.025,y,f'{x:.3f}',ha='left',va='center',fontsize=12.7,weight='bold',color=color)
bars.plot([0,0],[-.42,3.42],lw=1.3,color=slate)
f.add_artist(Line2D([.035,.964],[.146,.146],transform=f.transFigure,c='#c4d6de',lw=1.2))
f.text(.035,.088,'Differences are relative to shared photogrammetric reference surfaces.',fontsize=10.4)
f.text(.035,.03,'Prior calibration used ranges from 16 earlier blocks. f denotes focal length. Geometry is schematic.',fontsize=9.6,color=grey)
f.savefig(out/'Graphical_abstract.pdf')

