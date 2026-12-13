import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
import pandas as pd
from pathlib import Path
P=Path(__file__).parent
rows=[]
for km,ka in [(.2,4),(2,2),(4,.2)]:
 for d in [0,.25,.5,1,2]:
  def state(x):
   ke=.01*((1+ka*x)/(1+km*x))**6
   s=brentq(lambda s:s+6*ke*s**6-6,0,6);m=ke*s**6
   return s,m,s*km*x/(1+km*x),6*m*ka*x/(1+ka*x)
  x=brentq(lambda x:x+sum(state(x)[2:])-d,0,d) if d else 0
  s,m,b,c=state(x);rows.append([km,ka,d,x,s,m,b,c,x+b+c-d,s+6*m-6])
l=pd.DataFrame(rows,columns=['Kmon','Kagg','drug','free','monomer','micelle','bound_mon','bound_agg','drug_residual','surf_residual']);l.to_csv(P/'linked.csv',index=False);print(l.to_string(index=False))
rows=[]
for rate in [.1,1,10]:
 def rhs(t,q):
  s,i=q;x=.1-.05*(s+i);a=4*x*(2-s)-s;b=rate*(s*(2-i)-.5*i*(2-s));return [a-b,b]
 sol=solve_ivp(rhs,[0,200],[0,0],t_eval=np.linspace(0,200,2001),rtol=1e-9,atol=1e-11);s,i=sol.y;x=.1-.05*(s+i);rows.extend(zip([rate]*len(x),sol.t,x,.05*s,.05*i));print('kinetic',rate,x[-1],.05*s[-1],.05*i[-1], 't90',sol.t[np.argmax(i>=.9*i[-1])])
pd.DataFrame(rows,columns=['rate','time','free','surface','interior']).to_csv(P/'kinetics.csv',index=False)
rows=[]
for r in [2,3,4,5,6]:
 p=50*(r/3)**3;m=5/p;ns=2*(r/3)**2;ni=2*(r/3)**3
 x=brentq(lambda x:x+m*(ns*4*x/(1+4*x)+ni*1.5*x/(1+1.5*x))-.1,0,.1);rows.append([r,p,m,x,m*ns*4*x/(1+4*x),m*ni*1.5*x/(1+1.5*x)])
g=pd.DataFrame(rows,columns=['radius','p','M','free','surface','interior']);g.to_csv(P/'geometry.csv',index=False);print(g.to_string(index=False))
