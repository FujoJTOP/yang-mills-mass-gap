import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
print("EST PEAK: 0.2 GB")
print("FIX: use tensordot instead of moveaxis+reshape (the view's C-order was wrong)")
n=8; Lx=Ly=2
links=[(x,y,mu) for x in range(Lx) for y in range(Ly) for mu in (0,1)]
idx={l:i for i,l in enumerate(links)}; N=2**n
Sig=np.zeros(N); base=np.arange(N,dtype=np.int32)
for x in range(Lx):
    for y in range(Ly):
        a=idx[(x,y,0)]; b=idx[((x+1)%Lx,y,1)]; c=idx[(x,(y+1)%Ly,0)]; d=idx[(x,y,1)]
        mask=np.int32((1<<a)|(1<<b)|(1<<c)|(1<<d))
        Sig += (1.0-2.0*(np.bitwise_count(base&mask)&1))
del base
cfgs=((np.arange(N)[:,None]>>np.arange(n)[None,:])&1).astype(float)*2-1
bs=bt=1.0
C=cfgs@cfgs.T
Kd=np.exp(bt*C); Mf=np.exp(bs*Sig)
Td=Mf[:,None]*Kd*Mf[None,:]
wd=np.linalg.eigvalsh(Td); wd=np.sort(wd)[::-1]

B=np.array([[np.exp(bt),np.exp(-bt)],[np.exp(-bt),np.exp(bt)]])
def Kmv(v):
    w=v.reshape((2,)*n)
    for ax in range(n):
        w=np.tensordot(B,w,axes=([1],[ax]))
        w=np.moveaxis(w,0,ax)
    return w.reshape(-1)
def matvec(v):
    return Mf*Kmv(Mf*v)

rng=np.random.default_rng(0)
for trial in range(3):
    v=rng.standard_normal(N)
    print("trial %d : ||Kmv v - Kd v||/||Kd v|| = %.3e ; ||Tm v - Td v||/||Td v|| = %.3e"%(
        trial,np.linalg.norm(Kmv(v)-Kd@v)/np.linalg.norm(Kd@v),
        np.linalg.norm(matvec(v)-Td@v)/np.linalg.norm(Td@v)))
A=LinearOperator((N,N),matvec=matvec,dtype=np.float64)
wa=eigsh(A,k=2,which='LA',return_eigenvectors=False,ncv=6,maxiter=5000)
wa=np.sort(wa)[::-1]
print("dense  top2:", wd[:2], " m = %.12e"%(-np.log(wd[1]/wd[0])))
print("ARPACK top2:", wa,       " m = %.12e"%(-np.log(wa[1]/wa[0])))
