import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_K_psd_decisive.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): d_s=2, L=2 : NL=d_s*L^d_s=8 ; plaq=C(2,2)*L^2=4 ; tp=8")
from math import comb
d_s=2; L=2; ns=L**d_s; NL=d_s*ns
assert NL==8 and comb(d_s,2)*ns==4
def sid(x,y): return x*L+y
def mul(q1,q2):
    w1,x1,y1,z1=q1[...,0],q1[...,1],q1[...,2],q1[...,3]
    w2,x2,y2,z2=q2[...,0],q2[...,1],q2[...,2],q2[...,3]
    return np.stack([w1*w2-x1*x2-y1*y2-z1*z2,w1*x2+x1*w2+y1*z2-z1*y2,
                     w1*y2-x1*z2+y1*w2+z1*x2,w1*z2+x1*y2-y1*x2+z1*w2],axis=-1)
def inv(q):
    r=q.copy(); r[...,1:]*=-1; return r
def su2_axis(phi,axis):
    v=np.zeros(4); v[0]=np.cos(phi/2); v[1:]=np.sin(phi/2)*np.array(axis,float); return v
def Kentry(rng,beta,A,B,nmc,CH=50000):
    # chunked MC to bound memory
    tot=0.0; tot2=0.0; cnt=0
    for s in range(0,nmc,CH):
        m=min(CH,nmc-s)
        u=rng.normal(size=(m,ns,4)); u/=np.linalg.norm(u,axis=2,keepdims=True)
        acc=np.zeros(m)
        for x in range(L):
            for y in range(L):
                for a in range(d_s):
                    xp=(x+1)%L if a==0 else x
                    yp=y if a==0 else (y+1)%L
                    Ai=A[a*ns+sid(x,y)]; Bi=B[a*ns+sid(x,y)]
                    uu=u[:,sid(x,y),:]; up=u[:,sid(xp,yp),:]
                    Pq=mul(mul(Ai[None,:],up),mul(inv(Bi)[None,:],inv(uu)))
                    acc+=0.5*2.0*Pq[...,0]
        f=np.exp(beta*acc)
        tot+=f.sum(); tot2+=(f*f).sum(); cnt+=m
    mean=tot/cnt
    var=max(tot2/cnt-mean*mean,0.0)
    return mean, np.sqrt(var/cnt)
rng=np.random.default_rng(202)
n=10
phis=np.linspace(0,np.pi,n)
fam=np.zeros((n,NL,4)); fam[:,:,0]=1.0
for j in range(n):
    tw=su2_axis(phis[j],[0,0,1])
    for x in range(L):
        for y in range(L): fam[j,0*ns+sid(x,y)]=tw
beta=2.0
P("")
P("beta=%.1f, structured family (flat + twist phi in [0,pi]), n=%d"%(beta,n))
P("%-10s %-14s %-14s %-14s %-14s"%("nmc","mean err","lambda_max","lambda_min","noise bound n*max|d|"))
for nmc in (60000,200000,600000):
    M=np.zeros((n,n)); E=np.zeros((n,n))
    for i in range(n):
        for j in range(i,n):
            v,e=Kentry(rng,beta,fam[i],fam[j],nmc)
            M[i,j]=v; M[j,i]=v; E[i,j]=e; E[j,i]=e
    ev=np.linalg.eigvalsh(M)
    P("%-10d %-14.4e %-14.6e %-14.6e %-14.4e"%(nmc,np.mean(E),ev.max(),ev.min(),n*np.max(E)))
    P("           lambda_max/(n*max|M|)=%.4f   lambda_min/lambda_max=%.4e"%(
        ev.max()/(n*np.max(np.abs(M))),ev.min()/ev.max()))
P("")
P("=== decisive reading ===")
P("  if |lambda_min| stays ~constant while the noise bound shrinks like nmc^{-1/2},")
P("  that is a GENUINE negative eigenvalue and K is NOT positive semidefinite.")
P("  if |lambda_min| shrinks together with the bound, it was noise.")
OUT.close()
