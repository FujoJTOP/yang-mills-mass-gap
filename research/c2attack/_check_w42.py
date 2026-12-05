import numpy as np, sys
sys.path.insert(0,'research\\c2attack')
from c2attack30_final import run
from scipy.special import i0, i1
N=1200
def logw4(beta,N=N):
    th=(2*np.arange(N)+1)*np.pi/(2*N)
    ps=np.linspace(0,np.pi,3000)[1:-1]; dp=ps[1]-ps[0]
    x=2*beta*np.cos(ps/2)
    W2=np.sin(ps)*i1(x)/x
    K2=2*np.pi*i0(2*beta*np.cos((th[:,None]-ps[None,:])/2))
    K2m=2*np.pi*i0(2*beta*np.cos((th[:,None]+ps[None,:])/2))
    W4=(K2-K2m)@W2*dp
    return th, np.log(np.abs(W4))-np.log(np.sin(th))
b=10.0
th,lw_p=logw4(b*1.001); _,lw_m=logw4(b/1.001)
F=- (lw_p-lw_m)/(2*b*0.001); F=F-F[0]
th2,F2,dF2=run(b,4,N); F2=F2-F2[0]
sl=slice(50,N-50)
print("max|F_1D - F_iter| =",np.max(np.abs(F[sl]-F2[sl])),"   scale",np.max(np.abs(F2[sl])))
