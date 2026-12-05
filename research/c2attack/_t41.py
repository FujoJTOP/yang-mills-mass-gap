import numpy as np, mpmath as mp
mp.mp.dps=30
def kernel_w2(beta,N=3000):
    th=(np.arange(N)+0.5)*np.pi/N; dth=np.pi/N
    w1=np.exp(beta*np.cos(th)); w1/=w1.max()
    v=np.sin(th)*w1
    D=th[:,None]-th[None,:]; A=np.exp(beta*np.cos(D))
    S=th[:,None]+th[None,:]; mval=np.where(S<=np.pi,-1.0,np.cos(S)); B=np.exp(beta*mval)
    Kern=(A-B)*(v[None,:]*dth)/(2*beta*np.sin(th)[:,None])
    return th,Kern.sum(axis=1)
for beta in [1.0,10.0]:
    th,w2=kernel_w2(beta)
    print("beta",beta)
    ref=th[0]
    def g(t):
        y=2*beta*np.cos(t/2); return float(mp.besseli(1,y)/y)
    print("   th      w2/w2ref     g/gref      ratio")
    for i in [0,300,800,1500,2200,2900]:
        print("%7.4f  %.8e  %.8e  %.6f"%(th[i], w2[i]/w2[0], g(th[i])/g(ref), (w2[i]/w2[0])/(g(th[i])/g(ref))))
