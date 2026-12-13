from pathlib import Path
import pandas as pd,numpy as np
r=Path(__file__).resolve().parent/'CORRECTED_RESULTS'
def read(f):return pd.read_csv(f,float_precision='round_trip')
for sub,file,n,m in [('.','reduced_selection.csv',500,3),('virtual_equation_test','results.csv',80,4)]:
 s=read(r/sub/'scores.csv')
 assert len(s)==n*m and s.success.all()
 k=s.k
 assert (k==2+(s.model=='quadratic').astype(int)).all()
 np.testing.assert_allclose(s.AICc,s.N*np.log(s.rss/s.N)+2*k*s.N/(s.N-k-1),atol=1e-10,rtol=0)
 best=s.loc[s.groupby(['truth','noise','rep'],sort=False).AICc.idxmin()].reset_index(drop=True)
 saved=read(r/sub/file)
 assert len(best)==n and (best.model==saved.selected).all()
 np.testing.assert_allclose(best.test_rmse,saved.iloc[:,-1])
 if n==500:assert (best.model=='quadratic').sum()==283
 else:assert (best.model==best.truth).sum()==75
 print(file,len(s),'fits checked')
d=read(r/'measurement_design/results.csv')
assert len(d)==48 and d.success.all()
e=np.sqrt((np.log(d[['Km','a','b']].values/[.08,.7,.6])**2).mean(axis=1))
np.testing.assert_allclose(d.log_parameter_RMSE,e)
med=d.groupby('design').log_parameter_RMSE.median()
print(med)
np.testing.assert_allclose(med[['UV','UV+onset','UV+free','all']],[1.460663,.109385,.063931,.037237],atol=5.1e-7,rtol=0)
u=read(r/'unified_checks.csv')
print(u.iloc[:,-4:].max())
assert u.iloc[:,-4:].max().max()<1e-10
x=u.free_M;v=16000*u.omega*x*x
A=100*u.bound_monomer_M+10*u.micelle_M*(108000*x+900*v)/(1+280*x+v)
print('state optical vs site',abs(A-u.delta_A).max())
assert abs(A-u.delta_A).max()<1e-12
g=read(r/'virtual_linked/spectra.csv')
h=g[g.heldout]
print('heldout',len(h),np.sqrt(np.mean((h.synthetic_A-h.predicted_A)**2)))

# Independent reconstruction of saved linked example using scalar roots.
from scipy.optimize import brentq
fit=read(r/'virtual_linked/fits.csv')
row=fit[(fit.truth=='quadratic') & (fit.model=='quadratic') & (fit.noise==.002)].iloc[0]
km,a,b=row.Km,row.a,row.b
V=[];F=[];test=[]
for (t,total),block in g.groupby(['surfactant_mM','drug_mM'],sort=False):
 def state(x):
  q=1+km*x;Q=1+a*x+b*x*x
  def mass(s):return .04*(s/7.2/q)**20*Q**10
  s=brentq(lambda s:s+20*mass(s)-t,0,t,xtol=1e-14) if t else 0
  return np.array([s*km*x/q,10*mass(s)*a*x/Q,10*mass(s)*b*x*x/Q])
 x=brentq(lambda x:x+state(x)@[1,1,2]-total,0,total,xtol=1e-14)
 V.append(state(x));test.append(total==1)
 w=block.wavelength_nm.to_numpy()
 F.append(total*(.3*np.exp(-.5*((w-243)/12)**2)+.06*np.exp(-.5*((w-285)/20)**2)))
V,F,test=map(np.array,(V,F,test))
Y=g.synthetic_A.to_numpy().reshape(F.shape)
coef=np.linalg.lstsq(V[~test],(Y-F)[~test],rcond=1e-8)[0]
pred=F+V@coef
err=abs(pred.ravel()-g.predicted_A).max()
print('Brent reconstructed spectra max AU difference',err,'test RMSE',np.sqrt(np.mean((pred[test]-Y[test])**2)))
assert err<1e-6
np.testing.assert_allclose(coef.T,read(r/'optical_coefficients.csv').iloc[:,:3],atol=1e-6)
print('PASS')
