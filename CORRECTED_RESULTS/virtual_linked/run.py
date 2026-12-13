import numpy as np,pandas as pd
from scipy.optimize import least_squares
from pathlib import Path
P=Path(__file__).parent;rng=np.random.default_rng(42)
# mM units, hypothetical effective pure surfactant, p=20, n=10
p=20;n=10;f=.1;C0=8;K0=f*C0/(p*((1-f)*C0)**p)
S,D=np.meshgrid(np.linspace(0,20,16),[.05,.15,.4,1,2,4]);S=S.ravel();D=D.ravel();test=D==1
wl=np.arange(220,321,5);G=lambda c,w:np.exp(-.5*((wl-c)/w)**2)
free=.3*G(243,12)+.06*G(285,20);contrast=np.array([.03*G(245,14),.12*G(250,15),.2*G(260,18)])
# Columns count bound monomers, single pairs and double pairs.
# Optical coefficients are per state. Only inventory uses multiplicities [1,1,2].
def populations(z,model):
 km,a=np.exp(z[:2]);b=0 if model=='single' else a*a/4 if model=='independent' else np.exp(z[2]);lo=np.zeros_like(D);hi=D.copy()
 def state(x):
  Q=1+a*x+b*x*x;qm=1+km*x;k=K0*Q**n/qm**p if model!='fixed' else np.full_like(x,K0)
  l=np.zeros_like(S);h=S.copy()
  for _ in range(28):
   s=(l+h)/2;mask=s+p*k*s**p>S;h=np.where(mask,s,h);l=np.where(mask,l,s)
  s=(l+h)/2;m=(S-s)/p
  return np.array([s*km*x/qm,n*m*a*x/Q,n*m*b*x*x/Q]).T
 for _ in range(28):
  x=(lo+hi)/2;v=state(x);mask=x+v@np.array([1,1,2])>D;hi=np.where(mask,x,hi);lo=np.where(mask,lo,x)
 return state((lo+hi)/2)
# use faster vectorized Newton for surfactant mass balance? nested bisection retained
rows=[];saved=[]
for truth in ['single','independent','quadratic','fixed']:
 z=np.log([.08,.7, .6] if truth in ['quadratic','fixed'] else [.08,.7]);v=populations(z,truth);A=D[:,None]*free+v@contrast
 for noise in [.002,.008]:
  y=A+rng.normal(0,noise,A.shape)+rng.normal(0,noise/2,(len(D),1));fits=[]
  for model in ['single','independent','quadratic','fixed']:
   def evaluate(z,ret=False):
    V=populations(z,model);coef=np.linalg.lstsq(V[~test],(y-D[:,None]*free)[~test],rcond=1e-8)[0];pred=D[:,None]*free+V@coef
    return pred if ret else (pred-y)[~test].ravel()
   fit=least_squares(evaluate,np.log([.1,.5,.4] if model in ['quadratic','fixed'] else [.1,.5]),bounds=(-5,3),diff_step=.001,max_nfev=35);pred=evaluate(fit.x,True);rmse=np.sqrt(np.mean((pred[test]-y[test])**2));train=np.sqrt(np.mean((pred[~test]-y[~test])**2));rows.append([truth,noise,model,train,rmse,fit.success,*np.pad(np.exp(fit.x),(0,3-len(fit.x)),constant_values=np.nan)])
   if truth=='quadratic' and noise==.002 and model=='quadratic':
    for i in range(len(D)):
     for j,w in enumerate(wl):saved.append([S[i],D[i],w,y[i,j],pred[i,j],test[i]])
 pd.DataFrame(rows,columns=['truth','noise','model','train_rmse','test_rmse','success','Km','a','b']).to_csv(P/'fits.csv',index=False)
pd.DataFrame(saved,columns=['surfactant_mM','drug_mM','wavelength_nm','synthetic_A','predicted_A','heldout']).to_csv(P/'spectra.csv',index=False)
print(pd.DataFrame(rows,columns=['truth','noise','model','train_rmse','test_rmse','success','Km','a','b']).to_string(index=False))
