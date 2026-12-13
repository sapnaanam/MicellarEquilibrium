import numpy as np,pandas as pd
from scipy.optimize import least_squares
from pathlib import Path
# x in mM; occupancy independently measured, capacity known. Synthetic only.
rng=np.random.default_rng(42);x=np.geomspace(.02,30,36);test=np.arange(36)%3==0;train=~test
# compare one-site, equivalent independent two-site, unrestricted quadratic
def curve(x,a,b):return (a*x+2*b*x*x)/(1+a*x+b*x*x)
def pred(x,z,m):
 a=np.exp(z[0]);b=0 if m=='single' else a*a/4 if m=='equal_independent' else np.exp(z[1]);return curve(x,a,b)
scores=[]
rows=[]
for truth,a,b in [('single',.28,0),('equal_independent',.28,.28**2/4),('unequal_independent',.28,.2*.08),('positive',.28,6*.2*.08),('negative',.28,.3*.2*.08)]:
 for noise in [.01,.05]:
  for rep in range(50):
   y=curve(x,a,b)+rng.normal(0,noise,len(x));fits=[]
   for m in ['single','equal_independent','quadratic']:
    z=least_squares(lambda z:pred(x[train],z,m)-y[train],np.log([.3,.02] if m=='quadratic' else [.3]),bounds=(-15,8));k=1+len(z.x);rss=np.sum(z.fun**2);N=train.sum();aicc=N*np.log(max(rss,1e-30)/N)+2*k+2*k*(k+1)/(N-k-1);rmse=np.sqrt(np.mean((pred(x[test],z.x,m)-y[test])**2))
    # k includes estimated Gaussian residual variance.
    scores.append([truth,noise,rep,m,N,k,rss,aicc,rmse,z.success])
    fits.append((aicc,m,rmse))
   win=min(fits);rows.append([truth,noise,rep,win[1],win[2]])
d=pd.DataFrame(rows,columns=['truth','noise','rep','selected','test_RMSE']);d.to_csv(Path(__file__).with_name('reduced_selection.csv'),index=False);print(pd.crosstab([d.truth,d.noise],d.selected));print(d.groupby(['truth','noise']).test_RMSE.median())

pd.DataFrame(scores,columns=['truth','noise','rep','model','N','k','rss','AICc','test_rmse','success']).to_csv(Path(__file__).with_name('scores.csv'),index=False)