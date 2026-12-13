import numpy as np,pandas as pd
from scipy.optimize import least_squares
from pathlib import Path
P=Path(__file__).parent;rng=np.random.default_rng(42)
# effective aggregate concentration in g/L, drug in mM; fixed hypothetical CMC
S,D=np.meshgrid(np.linspace(0,2.5,26),[.005,.01,.02,.04,.08,.16]);S=S.ravel();D=D.ravel();m=np.maximum(S-.5,0);test=D==.04
# capacity per g, calibrated contrast AU/mM, simplified fixed CMC
cap=.12*m

def signal(z,model):
 a=np.exp(z[0]);b=np.exp(z[1]) if model=='quadratic' else a*a/4 if model=='independent' else 0
 lo=np.zeros_like(D);hi=D.copy()
 for _ in range(35):
  x=(lo+hi)/2;q=1+a*x+b*x*x
  B=cap*(a*x+2*b*x*x)/q if model!='partition' else m*a*x
  mask=x+B>D;hi=np.where(mask,x,hi);lo=np.where(mask,lo,x)
 x=(lo+hi)/2;return 9*D+3*(D-x),x
scores=[]
rows=[];data=[]
for truth,z in [('partition',[np.log(2)]),('single',[np.log(40)]),('independent',[np.log(40)]),('quadratic',np.log([40,2400]))]:
 for rep in range(20):
  A,x=signal(z,truth);y=A+rng.normal(0,.002,len(A));fits=[]
  for model in ['partition','single','independent','quadratic']:
   fit=least_squares(lambda v:(signal(v,model)[0]-y)[~test],np.log([20,400] if model=='quadratic' else [20]),bounds=(-12,14));k=1+len(fit.x);N=(~test).sum();rss=np.sum(fit.fun**2);score=N*np.log(rss/N)+2*k+2*k*(k+1)/(N-k-1);rmse=np.sqrt(np.mean((signal(fit.x,model)[0][test]-y[test])**2))
   # k includes estimated Gaussian residual variance.
   scores.append([truth,.002,rep,model,N,k,rss,score,rmse,fit.success])
   fits.append((score,model,rmse,fit.x))
  best=min(fits,key=lambda t:t[0]);rows.append([truth,rep,best[1],best[2]])
  if rep==0:
   pred=signal(best[3],best[1])[0]
   for i in range(len(S)):data.append([truth,S[i],D[i],x[i],A[i],y[i],pred[i],test[i]])
pd.DataFrame(rows,columns=['generator','repeat','selected','test_RMSE_AU']).to_csv(P/'results.csv',index=False)
pd.DataFrame(data,columns=['generator','surfactant_g_L','drug_mM','true_free_mM','true_absorbance','synthetic_absorbance','predicted_absorbance','held_out']).to_csv(P/'synthetic_data.csv',index=False)
r=pd.DataFrame(rows,columns=['generator','repeat','selected','test_RMSE_AU']);print(pd.crosstab(r.generator,r.selected));print(r.groupby('generator').test_RMSE_AU.median());print(pd.DataFrame(data).query('0 == 0') if False else pd.DataFrame(data).iloc[468+78:468+84])

pd.DataFrame(scores,columns=['truth','noise','rep','model','N','k','rss','AICc','test_rmse','success']).to_csv(Path(__file__).with_name('scores.csv'),index=False)