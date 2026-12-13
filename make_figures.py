from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
base=Path(__file__).resolve().parent
r=base/'CORRECTED_RESULTS'
out=base/'figures'
out.mkdir(exist_ok=True)
ink,blue,red,green='#193246','#2065a6','#b64518','#007665'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':ink,'axes.labelcolor':ink,'text.color':ink,'pdf.fonttype':42,'svg.fonttype':'none','lines.linewidth':1.7})
def start(h=2.95):
 fig,ax=plt.subplots(figsize=(6.4,h))
 fig.subplots_adjust(left=.14,right=.96,top=.84,bottom=.21)
 ax.grid(axis='y',color='#dde5e9',lw=.65)
 ax.set_axisbelow(True)
 fig.text(.96,.93,'SYNTHETIC',ha='right',fontsize=8,color=green,weight='bold')
 return fig,ax
def save(fig,id):
 for ext in ['png','pdf']:
  fig.savefig(out/(id+'.'+ext),dpi=450,bbox_inches='tight',pad_inches=.07)
 plt.close(fig)
fig,ax=plt.subplots(figsize=(6.4,2.35))
ax.set(xlim=(0,1),ylim=(0,1));ax.axis('off')
def label(x,y,t,c):
 ax.text(x,y,t,ha='center',va='center',color=c,fontsize=10,bbox=dict(fc='white',ec=c,boxstyle='round,pad=.5'))
def arrow(x,y,u,v):
 ax.annotate('',(u,v),(x,y),arrowprops={'arrowstyle':'->','color':ink,'lw':1.25})
label(.5,.86,'Free drug  x',ink)
label(.2,.53,'Monomers  S\nbinding sum  q',blue)
label(.8,.53,'Micelles  M\nbinding sum  Qⁿ',green)
arrow(.4,.81,.23,.7);arrow(.6,.81,.77,.7)
ax.annotate('',(.63,.53),(.37,.53),arrowprops=dict(arrowstyle='<->',color=ink))
ax.text(.5,.59,'assembly',ha='center')
label(.19,.1,'Bound drug  H',blue);label(.81,.1,'Bound drug  U + 2V',green)
arrow(.19,.36,.19,.22);arrow(.81,.36,.81,.22)
ax.text(.5,.1,'Optical signal',ha='center',va='center',weight='bold')
arrow(.34,.1,.387,.1);arrow(.635,.1,.61,.1)
save(fig,'01_framework')
u=pd.read_csv(r/'unified_checks.csv',float_precision='round_trip')
for onset in [False,True]:
 fig,ax=start()
 for (w,g),c,ls in zip(u.groupby('omega'),[red,blue,green],['--','-.','-']):
  g=g.sort_values('free_M')
  x=g.free_M*1000
  y=g.onset_M*1000 if onset else (g.bound_surface_M+g.bound_interior_M)/(10*g.micelle_M)
  ax.plot(x,y,ls,color=c,label=f'ω = {w:g}',marker='.',ms=2.6)
 ax.set(xlabel='Free drug  x  (mM)',ylabel='Onset  C*  (mM)' if onset else 'Drugs per pair',xlim=(0,3))
 ax.legend(frameon=False,ncol=3,loc='upper left',bbox_to_anchor=(-.04,1.27),fontsize=9)
 save(fig,'03_onset' if onset else '02_occupancy')
g=pd.read_csv(r/'virtual_linked/spectra.csv')
g=g[g.heldout]
fig,(ax,bx)=plt.subplots(2,1,sharex=True,figsize=(6.4,3.55),height_ratios=[2.4,1],gridspec_kw={'hspace':.12})
for a in [ax,bx]:a.grid(axis='y',color='#dde5e9',lw=.6)
for t,c,m in zip([0,8,20],[blue,red,green],['o','s','^']):
 h=g[np.isclose(g.surfactant_mM,t)]
 assert len(h)==21
 w=h.wavelength_nm
 ax.plot(w,h.predicted_A,color=c,label=f'{t} mM')
 ax.plot(w,h.synthetic_A,m,color=c,ms=3,mfc='white')
 bx.plot(w,1000*(h.synthetic_A-h.predicted_A),m+'-',color=c,ms=3,lw=.8)
ax.legend(frameon=False,ncol=3,loc='upper left',bbox_to_anchor=(-.04,1.32),fontsize=9)
ax.text(1,1.17,'SYNTHETIC',transform=ax.transAxes,ha='right',color=green,fontsize=8,weight='bold')
ax.set_ylabel('Absorbance (AU)')
bx.axhline(0,color=ink,lw=.7);bx.set(xlabel='Wavelength (nm)',ylabel='Residual\n(mAU)')
save(fig,'04_spectra')
d=pd.read_csv(r/'measurement_design/results.csv').pivot(index='rep',columns='design',values='log_parameter_RMSE')[['UV','UV+onset','UV+free','all']]
fig,ax=start(3.18)
for v in d.values:ax.plot(range(4),v,'o-',lw=.75,ms=3,color='#798e9c',alpha=.65)
for i,y in enumerate(d.median()):
 ax.plot(i,y,'D',color=red,ms=6);ax.text(i+.06,y*1.15,f'{y:.3f}',color=red,weight='bold',fontsize=9)
ax.set_yscale('log');ax.set(xticks=range(4),xticklabels=['UV','UV + onset','UV + free drug','All three'],ylabel='Log-parameter RMSE',xlim=(-.26,3.55),ylim=(.009,3.5))
ax.set_yticks([.01,.03,.1,.3,1,3],labels=['0.01','0.03','0.1','0.3','1','3'])
fig.text(.14,.93,'12 paired repeats     /     Diamonds show medians',fontsize=9)
save(fig,'05_recovery')
print(d.median(),(d.lt(d.UV,axis=0)).sum())

