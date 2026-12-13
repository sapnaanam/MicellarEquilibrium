import numpy as np
from scipy.optimize import brentq

def occupancy(x,ks,ki,omega):
    q=1+(ks+ki)*x+omega*ks*ki*x*x
    return ((ks+ki)*x+2*omega*ks*ki*x*x)/q

def free(ct,m,n,ks,ki,omega,w=1):
    if min(ct,m,n,ks,ki)<0 or omega<=0 or not 0<w<=1: raise ValueError('Invalid physical parameters')
    if ct==0:return 0.
    return brentq(lambda x:w*x+n*m*occupancy(x,ks,ki,omega)-ct,0,ct/w,xtol=1e-15)
if __name__=='__main__':
    rng=np.random.default_rng(42); errors=[]; independent=[]
    for _ in range(1000):
        ct,m,ks,ki,o=np.exp(rng.uniform(-5,3,5));n=2;w=rng.uniform(.5,1)
        x=free(ct,m,n,ks,ki,o,w);errors.append(abs(w*x+n*m*occupancy(x,ks,ki,o)-ct)/ct)
        independent.append(abs(occupancy(x,ks,ki,1)-ks*x/(1+ks*x)-ki*x/(1+ki*x)))
    assert max(errors)<1e-9 and max(independent)<1e-12
    print('1000 randomized checks; maximum relative mass balance error:',max(errors));print('Maximum independent-site identity error:',max(independent))
