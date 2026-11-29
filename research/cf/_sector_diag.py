import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_sector_diag.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=2, L=2 -> NL=8, plaq=4, tp=8 => 2+1D (NOT 4D)")
P("EST PEAK: ~0.4 GB")
rng=np.random.default_rng(777)
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
I4=np.array([1.0,0,0,0])
def tgt(s,d):
    i,j=s%2,s//2
    return ((i+1)%2)+2*j if d==0 else i+2*((j+1)%2)
LINKS=[(s,d,tgt(s,d)) for d in range(2) for s in range(4)]
TREE={(0,0),(0,1),(1,1)}
FREE=[(s,d) for (s,d,t) in LINKS if (s,d) not in TREE]
def build(free):
    U={}
    for (s,d) in TREE: U[(s,d)]=I4
    for idx,(s,d) in enumerate(FREE): U[(s,d)]=free[idx]
    return U
def plaqs(U):
    out=[]
    for s in range(4):
        sup=tgt(s,1); sr=tgt(s,0)
        out.append(qm(qm(qm(U[(s,0)],U[(sr,1)]),qc(U[(sup,0)])),qc(U[(s,1)])))
    return out
EPS=[(1.0,1.0),(-1.0,1.0),(1.0,-1.0),(-1.0,-1.0)]
def eps_apply(free,e):
    g=free.copy()
    for idx,(s,d) in enumerate(FREE): g[idx]=EPS[e][d]*free[idx]
    return g
NW=4000
w=rng.standard_normal((NW,4,4)); w/=np.linalg.norm(w,axis=2,keepdims=True)
def Kval(U,V,beta):
    acc=np.zeros(NW)
    for (s,d,t) in LINKS:
        A=qm(qm(w[:,s,:],U[(s,d)][None,:]),qc(w[:,t,:]))
        acc+=retr(qm(A,qc(V[(s,d)])[None,:]))
    e=np.exp(beta*acc)
    return float(e.mean()), float(e.std()/np.sqrt(NW))
base=rng.standard_normal((5,4)); base/=np.linalg.norm(base,axis=1,keepdims=True)
U=build(base)
P("")
P("=== diagnostic: K[U, D_delta V] for the 4 centre images (beta=1, N_w=4000) ===")
P("%-6s %-12s %-18s %-18s"%("trial","delta","K[U,D_delta V]","M_f[D_delta V]"))
ps=plaqs(U); S0=sum(1.0-retr(p)/2.0 for p in ps)
P("   (M_f[U] for reference: %.10e)"%np.exp(-1.0/2.0*S0))
spread=[]
for tr in range(3):
    V0=rng.standard_normal((5,4)); V0/=np.linalg.norm(V0,axis=1,keepdims=True)
    vals=[]
    for e in range(4):
        V=build(eps_apply(V0,e))
        k,s=Kval(U,V,1.0)
        psv=plaqs(V); Sv=sum(1.0-retr(p)/2.0 for p in psv)
        vals.append(k)
        P("%-6d %-12s %-18.10f %-18.10e"%(tr,str(EPS[e]),k,np.exp(-1.0/2.0*Sv)))
    span=max(vals)-min(vals)
    spread.append(span)
    P("        -> span over delta = %.6e   (relative %.3e)"%(span,span/abs(np.mean(vals))))
P("")
P("  => if span >> MC error, K depends on delta and the sector blocks are non-degenerate.")
P("  => if span ~ 0, K is insensitive to the centre image (would be a [T] surprise).")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
