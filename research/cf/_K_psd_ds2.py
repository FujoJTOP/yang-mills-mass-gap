import numpy as np, io, sys
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_K_psd_ds2.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
d_s=2; L=2; ns=L**d_s; NL=d_s*ns
P("dimcheck (CLAUDE.md 7.7): d_s=2, L=2 -> NL=d_s*L^d_s=%d ; plaq=C(2,2)*L^2=%d ; tp=%d"%(NL,comb(d_s,2)*ns,NL))
assert NL==8
def sid(x,y): return x*L+y
def randSU2(rng,n):
    v=rng.normal(size=(n,4)); v/=np.linalg.norm(v,axis=1,keepdims=True); return v
def mul(q1,q2):
    w1,x1,y1,z1=q1[...,0],q1[...,1],q1[...,2],q1[...,3]
    w2,x2,y2,z2=q2[...,0],q2[...,1],q2[...,2],q2[...,3]
    return np.stack([w1*w2-x1*x2-y1*y2-z1*z2,w1*x2+x1*w2+y1*z2-z1*y2,
                     w1*y2-x1*z2+y1*w2+z1*x2,w1*z2+x1*y2-y1*x2+z1*w2],axis=-1)
def inv(q):
    r=q.copy(); r[...,1:]*=-1; return r
# a config: A[k] has shape (NL,4): index a*ns+sid(x,y) is the spatial link in direction a at site (x,y)
def Kentry(rng,beta,A,B,nmc):
    u=rng.normal(size=(nmc,ns,4)); u/=np.linalg.norm(u,axis=2,keepdims=True)
    tot=np.zeros(nmc)
    for x in range(L):
        for y in range(L):
            for a in range(d_s):
                xp=(x+1)%L if a==0 else x
                yp=y if a==0 else (y+1)%L
                Ai=A[a*ns+sid(x,y)]          # (4,)
                Bi=B[a*ns+sid(x,y)]
                uu=u[:,sid(x,y),:]; up=u[:,sid(xp,yp),:]
                Pq=mul(mul(Ai[None,:],up),mul(inv(Bi)[None,:],inv(uu)))
                tot+=0.5*2.0*Pq[...,0]
    f=np.exp(beta*tot)
    return f.mean(), f.std()/np.sqrt(nmc)
rng=np.random.default_rng(77)
n=10; nmc=50000
cfgs=rng.normal(size=(n,NL,4)); cfgs/=np.linalg.norm(cfgs,axis=2,keepdims=True)
P("")
for beta in (0.5,1.0,2.0):
    M=np.zeros((n,n)); E=np.zeros((n,n))
    for i in range(n):
        for j in range(i,n):
            v,e=Kentry(rng,beta,cfgs[i],cfgs[j],nmc)
            M[i,j]=v; M[j,i]=v; E[i,j]=e; E[j,i]=e
    ev=np.linalg.eigvalsh(M)
    P("beta=%.1f : mean|M|=%.4e  lambda_max=%.6e  n*mean(M)=%.6e  ratio=%.4f"%(
        beta,np.mean(np.abs(M)),ev.max(),n*np.mean(M),ev.max()/(n*np.mean(M))))
    P("   symmetric check (a few off-diagonals):")
    for (i,j) in ((0,1),(0,2),(3,6)):
        v1,_=Kentry(rng,beta,cfgs[i],cfgs[j],nmc); v2,_=Kentry(rng,beta,cfgs[j],cfgs[i],nmc)
        P("      (%d,%d): %.6e vs %.6e  rel %.2e"%(i,j,v1,v2,abs(v1-v2)/max(v1,v2)))
    P("   lambda_min=%+.6e  lambda_min/lambda_max=%.3e  mean err=%.3e  #eig<-3err=%d"%(
        ev.min(),ev.min()/ev.max(),np.mean(E),int((ev<-3*np.mean(E)).sum())))
    P("")
P("=== reading ===")
P("  ratio lambda_max/(n*mean) ~ 1 => near rank-1 (weak test); << 1 => real structure (strong test).")
P("  a negative eigenvalue below the noise level would falsify K>=0.")
OUT.close()
