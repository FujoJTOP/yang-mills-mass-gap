import numpy as np, mpmath as mp
mp.mp.dps=30

def kernel_w2(beta,N=1600):
    th=(np.arange(N)+0.5)*np.pi/N; dth=np.pi/N
    w1=np.exp(beta*np.cos(th)); w1/=w1.max()
    v=np.sin(th)*w1
    D=th[:,None]-th[None,:]; A=np.exp(beta*np.cos(D))
    S=th[:,None]+th[None,:]; mval=np.where(S<=np.pi,-1.0,np.cos(S)); B=np.exp(beta*mval)
    Kern=(A-B)*(v[None,:]*dth)/(2*beta*np.sin(th)[:,None])
    w2=Kern.sum(axis=1); return th,w2

for beta in [1.0,2.0,10.0]:
    th,w2=kernel_w2(beta)
    print("beta",beta)
    for i in [100,400,800,1200,1500]:
        t=th[i]; c=np.cos(t/2); y=2*beta*c
        g=mp.besseli(1,y)/y
        print("  th=%.4f  w2=%.8e  w2/w2[0]=%.8f   g/g0=%.8f  ratio=%.8f"%(
            t,w2[i],w2[i]/w2[0],float(g/mp.besseli(1,2*beta)/(2*beta)),
            (w2[i]/w2[0])/float(g/mp.besseli(1,2*beta)/(2*beta))))
