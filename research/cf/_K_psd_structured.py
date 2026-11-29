import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_K_psd_structured.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): d_s=1, L=2 -> NL=d_s*L^d_s=2 ; plaq=C(1,2)*L=0? no: d_s=1 has no plaquette")
P("  CAREFUL: for d_s=1 there is NO spatial plaquette. len(plaq)=C(1,2)*L=0.")
P("  so the d_s=1 toy has no spatial plaquettes; only the TIME plaquettes enter K.")
P("  use d_s=2 instead: NL=2*4=8, plaq=C(2,2)*4=4.")
P("")
from math import comb
d_s=2; L=2; ns=L**d_s; NL=d_s*ns
P("  using d_s=2, L=2 : NL=%d  plaq=%d  tp=%d"%(NL,comb(d_s,2)*ns,NL))
assert NL==8 and comb(d_s,2)*ns==4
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
def su2_from_axis(phi,axis):
    v=np.zeros(4); v[0]=np.cos(phi/2)
    v[1:]=np.sin(phi/2)*np.array(axis,dtype=float)
    return v
def Kentry(rng,beta,A,B,nmc):
    u=rng.normal(size=(nmc,ns,4)); u/=np.linalg.norm(u,axis=2,keepdims=True)
    tot=np.zeros(nmc)
    for x in range(L):
        for y in range(L):
            for a in range(d_s):
                xp=(x+1)%L if a==0 else x
                yp=y if a==0 else (y+1)%L
                Ai=A[a*ns+sid(x,y)]; Bi=B[a*ns+sid(x,y)]
                uu=u[:,sid(x,y),:]; up=u[:,sid(xp,yp),:]
                Pq=mul(mul(Ai[None,:],up),mul(inv(Bi)[None,:],inv(uu)))
                tot+=0.5*2.0*Pq[...,0]
    f=np.exp(beta*tot)
    return f.mean(), f.std()/np.sqrt(nmc)
rng=np.random.default_rng(101)
# structured family: flat configs with a twist phi_j around sigma_3 in direction 0
n=10; nmc=60000
phis=np.linspace(0,np.pi,n)
fam=[]
for j in range(n):
    A=np.zeros((NL,4)); A[:,0]=1.0
    tw=su2_from_axis(phis[j],[0,0,1])
    for x in range(L):
        for y in range(L):
            A[0*ns+sid(x,y)]=tw
    fam.append(A)
fam=np.array(fam)
P("")
P("=== structured family: flat + twist phi in [0,pi] around sigma_3 in direction 0 ===")
P("  the twist changes the spatial plaquette values => K should show real structure")
for beta in (0.5,1.0,2.0):
    M=np.zeros((n,n)); E=np.zeros((n,n))
    for i in range(n):
        for j in range(i,n):
            v,e=Kentry(rng,beta,fam[i],fam[j],nmc)
            M[i,j]=v; M[j,i]=v; E[i,j]=e; E[j,i]=e
    ev=np.linalg.eigvalsh(M)
    P("beta=%.1f : mean|M|=%.6e  spread(max-min)/mean=%.4f"%(beta,np.mean(np.abs(M)),(M.max()-M.min())/np.mean(M)))
    P("   lambda_max=%.6e  n*mean(M)=%.6e  ratio=%.4f"%(ev.max(),n*np.mean(M),ev.max()/(n*np.mean(M))))
    P("   lambda_min=%+.6e  lambda_min/lambda_max=%.3e  mean err=%.3e  #eig<-3err=%d"%(
        ev.min(),ev.min()/ev.max(),np.mean(E),int((ev<-3*np.mean(E)).sum())))
    P("   M[0,0] (flat,flat)=%.6e   M[0,n-1] (flat,twisted pi)=%.6e"%(M[0,0],M[0,n-1]))
    P("")
P("=== reading ===")
P("  if spread >> MC noise and lambda_max/(n mean) << 1, the test finally has power.")
P("  a negative eigenvalue beyond noise would falsify K>=0.")
OUT.close()
