import numpy as np, time
from scipy.sparse.linalg import LinearOperator, eigsh
t0=time.time()
print("EST PEAK: 0.6 GB")
print("="*78)
print("R213b: large-L scan, Lx=2 and Ly<=5 only (n<=20) -- fast")
print("="*78)
print()

def build(Lx,Ly,bs,bt):
    links=[(x,y,mu) for x in range(Lx) for y in range(Ly) for mu in (0,1)]
    idx={l:i for i,l in enumerate(links)}; n=len(links); N=2**n
    Sig=np.zeros(N); base=np.arange(N,dtype=np.int32)
    for x in range(Lx):
        for y in range(Ly):
            a=idx[(x,y,0)]; b=idx[((x+1)%Lx,y,1)]; c=idx[(x,(y+1)%Ly,0)]; d=idx[(x,y,1)]
            mask=np.int32((1<<a)|(1<<b)|(1<<c)|(1<<d))
            Sig += (1.0-2.0*(np.bitwise_count(base&mask)&1))
    del base
    Mf=np.exp(bs*Sig); del Sig
    B=np.array([[np.exp(bt),np.exp(-bt)],[np.exp(-bt),np.exp(bt)]])
    def Kmv(v):
        w=v.reshape((2,)*n)
        for ax in range(n):
            w=np.tensordot(B,w,axes=([1],[ax]))
            w=np.moveaxis(w,0,ax)
        return w.reshape(-1)
    return n,N,(lambda v: Mf*Kmv(Mf*v))

def gap(Lx,Ly,bs,bt):
    n,N,mv=build(Lx,Ly,bs,bt)
    A=LinearOperator((N,N),matvec=mv,dtype=np.float64)
    try:
        w=eigsh(A,k=2,which='LA',return_eigenvectors=False,ncv=6,maxiter=3000,tol=1e-11)
    except Exception:
        return None
    w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0])

print("  === L-scan at beta_s = beta_t = 1 ===")
print("  %-10s %-10s %-18s %-16s %-16s"%("torus","n_links","m","m*Ly","m*Ly^2"))
rows=[]
for (Lx,Ly) in [(2,2),(2,3),(2,4),(2,5),(3,3)]:
    if time.time()-t0>200:
        print("  TIME GUARD"); break
    g=gap(Lx,Ly,1.0,1.0)
    if g is None:
        print("  %-10s %-10d %-18s %-16s %-16s"%("%dx%d"%(Lx,Ly),2*Lx*Ly,"--","--","--")); continue
    rows.append((Lx,Ly,g))
    print("  %-10s %-10d %-18.8e %-16.6e %-16.6e"%("%dx%d"%(Lx,Ly),2*Lx*Ly,g,g*Ly,g*Ly*Ly))
print()
s=[r for r in rows if r[0]==2]
if len(s)>=3:
    x=np.array([np.log(r[1]) for r in s]); y=np.array([np.log(r[2]) for r in s])
    c=np.polyfit(x,y,1)
    print("  [C] Lx=2 series: slope = %.4f  => m ~ Ly^{%.3f}   (points: %s)"%(
        c[0],c[0],",".join("(%d,%.3e)"%(r[1],r[2]) for r in s)))
print()
print("  elapsed %.1fs"%(time.time()-t0))
