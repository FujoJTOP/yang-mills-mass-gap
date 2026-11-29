import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_K_psd_ds1.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): d_s=1, L=2 -> NL_space=d_s*L^d_s=2 ; plaq=C(1,2)*L=0 (NO spatial plaquette) ; tp=2")
P("  for d_s=1 only the TIME plaquettes enter K: U_P(x) = a_x u_{x+1} b_x^-1 u_x^-1, x=0,1")
P("")
from math import comb
d_s=1; L=2; ns=L**d_s; NL=d_s*ns
assert NL==2 and comb(1,2)==0
P("  NL=%d  plaq=%d  tp=%d"%(NL,comb(d_s,2)*ns,NL))
def mul(q1,q2):
    w1,x1,y1,z1=q1[...,0],q1[...,1],q1[...,2],q1[...,3]
    w2,x2,y2,z2=q2[...,0],q2[...,1],q2[...,2],q2[...,3]
    return np.stack([w1*w2-x1*x2-y1*y2-z1*z2,w1*x2+x1*w2+y1*z2-z1*y2,
                     w1*y2-x1*z2+y1*w2+z1*x2,w1*z2+x1*y2-y1*x2+z1*w2],axis=-1)
def inv(q):
    r=q.copy(); r[...,1:]*=-1; return r
def su2_axis(phi,axis):
    v=np.zeros(4); v[0]=np.cos(phi/2); v[1:]=np.sin(phi/2)*np.array(axis,float); return v
def Kentry(rng,beta,A,B,nmc,CH=60000):
    tot=0.0; tot2=0.0; cnt=0
    for s in range(0,nmc,CH):
        m=min(CH,nmc-s)
        u=rng.normal(size=(m,ns,4)); u/=np.linalg.norm(u,axis=2,keepdims=True)
        acc=np.zeros(m)
        for x in range(L):
            xp=(x+1)%L
            Ai=A[x]; Bi=B[x]
            uu=u[:,x,:]; up=u[:,xp,:]
            Pq=mul(mul(Ai[None,:],up),mul(inv(Bi)[None,:],inv(uu)))
            acc+=0.5*2.0*Pq[...,0]
        f=np.exp(beta*acc); tot+=f.sum(); tot2+=(f*f).sum(); cnt+=m
    mean=tot/cnt; var=max(tot2/cnt-mean*mean,0.0)
    return mean, np.sqrt(var/cnt)
rng=np.random.default_rng(303)
n=10
phis=np.linspace(0,np.pi,n)
# family: a_0(x) = twist(phi), b_0(x) = twist(phi) as well (so A plays the role of both U and V)
fam=np.zeros((n,NL,4)); fam[:,:,0]=1.0
for j in range(n):
    tw=su2_axis(phis[j],[0,0,1])
    for x in range(L): fam[j,x]=tw
P("")
P("structured family: a_x = b_x = twist(phi_j), phi_j in [0,pi]")
for beta in (0.5,1.0,2.0):
    M=np.zeros((n,n)); E=np.zeros((n,n))
    for i in range(n):
        for j in range(i,n):
            v,e=Kentry(rng,beta,fam[i],fam[j],300000)
            M[i,j]=v; M[j,i]=v; E[i,j]=e; E[j,i]=e
    ev=np.linalg.eigvalsh(M)
    P("beta=%.1f : mean|M|=%.6e  max|M|=%.6e  spread/mean=%.4f"%(beta,np.mean(np.abs(M)),np.max(np.abs(M)),(M.max()-M.min())/np.mean(M)))
    P("   lambda_max/(n max|M|)=%.4f   lambda_max/(n mean M)=%.4f"%(ev.max()/(n*np.max(np.abs(M))),ev.max()/(n*np.mean(M))))
    P("   lambda_min=%+.6e  lambda_min/lambda_max=%.4e   mean err=%.3e  noise bound=%.3e"%(
        ev.min(),ev.min()/ev.max(),np.mean(E),n*np.max(E)))
    P("   M[0,0]=%.6e  M[0,n-1]=%.6e  ratio=%.4f"%(M[0,0],M[0,n-1],M[0,n-1]/M[0,0]))
    P("")
P("=== reading ===")
P("  for d_s=1, K = tr(M_1 M_2 ...) with M_x depending on (a_x,b_x).")
P("  if a NEGATIVE eigenvalue survives the noise reduction, then K is not PSD for d_s=1")
P("  and CF124 sec2's Gram argument is wrong.")
OUT.close()
