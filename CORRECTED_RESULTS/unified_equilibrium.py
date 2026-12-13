import numpy as np,pandas as pd
from scipy.optimize import brentq
from pathlib import Path
p=20;n=10;f=.1;C0=.008;K0=f*C0/(p*((1-f)*C0)**p)
def solve(ST,D,km,ks,ki,w):
 a=ks+ki;b=w*ks*ki
 def state(x):
  Q=1+a*x+b*x*x;qm=1+km*x;k=K0*Q**n/qm**p
  S=brentq(lambda s:s+p*k*s**p-ST,0,ST,xtol=1e-15) if ST else 0
  M=k*S**p;dm=S*km*x/qm;ds=n*M*(ks*x+b*x*x)/Q;di=n*M*(ki*x+b*x*x)/Q
  return S,M,dm,ds,di
 x=brentq(lambda x:x+sum(state(x)[2:])-D,0,D,xtol=1e-15) if D else 0
 S,M,dm,ds,di=state(x);return x,S,M,dm,ds,di
rows=[]
for w in [.3,1,6]:
 for ST in np.linspace(.001,.025,25):
  for D in [0,.0001,.0005,.001,.003]:
   km,ks,ki=20,200,80;x,S,M,dm,ds,di=solve(ST,D,km,ks,ki,w);a=ks+ki;b=w*ks*ki;Q=1+a*x+b*x*x;A=100*dm+300*ds+600*di;A2=S*100*km*x/(1+km*x)+n*M*((300*ks+600*ki)*x+900*b*x*x)/Q
   onset=C0*((1+km*x)**p/Q**n)**(1/(p-1));s=(1-f)*onset;m=K0*s**p*Q**n/(1+km*x)**p
   rows.append([w,ST,D,x,S,M,dm,ds,di,A,onset,abs(S+p*M-ST),abs(x+dm+ds+di-D),abs(A-A2),abs(p*m/onset-f)])
d=pd.DataFrame(rows,columns=['omega','ST_M','D_M','free_M','monomer_M','micelle_M','bound_monomer_M','bound_surface_M','bound_interior_M','delta_A','onset_M','surfactant_residual','drug_residual','optical_residual','onset_fraction_residual']);d.to_csv(Path(__file__).with_name('unified_checks.csv'),index=False);print(len(d),d.iloc[:,-4:].max());print(d[(d.ST_M==.015)&(d.D_M==.003)].to_string(index=False));
