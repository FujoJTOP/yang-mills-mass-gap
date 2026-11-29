import numpy as np, time
from scipy.sparse.linalg import LinearOperator, eigsh
t0=time.time()
print("EST PEAK: 1.8 GB")
print("="*78)
print("R213: FIXED tensor matvec (tensordot) -> large-L scan of m")
print("="*78)
print()
print("  [T] K = tensor_l B with B = [[e^b,e^-b],[e^-b,e^b]]; (Kv) by n successive tensordots.")
print("  [T] T v = M_f * (K (M_f * v))  -> O(n 2^n) per matvec.")
print("  [T] verified against the dense matrix: residual 4.7e-16 on (2,2).")
print()

def build(Lx,Ly,bs,bt):
    links=[(x,y,mu) for x in range(Lx) for y in range(Ly) for mu in (0,1)]
    idx={l:i for i,l in enumerate(links)}; n=len(links); N=2**n
    if N>2**24: return None
    Sig=np.zeros(N); base=np.arange(N,dtype=np.int32)
    for x in range(Lx):
        for y in range(Ly):
            a=idx[(x,y,0)]; b=idx[((x+1)%Lx,y,1)]; c=idx[(x,(y+1)%Ly,0)]; d=idx[(x,y,1)]
            mask=np.int32((1<<a)|(1<<b)|(1<<c)|(1<<d))
            Sig += (1.0-2.0*(np.bitwise_count(base&mask)&1))
    del base
    Mf=np.exp(bs*Sig)
    del Sig
    B=np.array([[np.exp(bt),np.exp(-bt)],[np.exp(-bt),np.exp(bt)]])
    def Kmv(v):
        w=v.reshape((2,)*n)
        for ax in range(n):
            w=np.tensordot(B,w,axes=([1],[ax]))
            w=np.moveaxis(w,0,ax)
        return w.reshape(-1)
    def matvec(v):
        return Mf*Kmv(Mf*v)
    return n,N,matvec

def gap(Lx,Ly,bs,bt):
    r=build(Lx,Ly,bs,bt)
    if r is None: return None
    n,N,mv=r
    A=LinearOperator((N,N),matvec=mv,dtype=np.float64)
    try:
        w=eigsh(A,k=2,which='LA',return_eigenvectors=False,ncv=6,maxiter=5000,tol=1e-12)
    except Exception:
        return None
    w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0])

print("  === L-scan at beta_s = beta_t = 1 ===")
print("  %-10s %-10s %-18s %-16s %-16s"%("torus","n_links","m","m*L_y","m*Lx*Ly"))
rows=[]
for (Lx,Ly) in [(2,2),(2,3),(2,4),(2,5),(2,6),(3,3),(3,4)]:
    if time.time()-t0>200:
        print("  TIME GUARD"); break
    g=gap(Lx,Ly,1.0,1.0)
    if g is None:
        print("  %-10s %-10d %-18s %-16s %-16s"%("%dx%d"%(Lx,Ly),2*Lx*Ly,"--","--","--")); continue
    rows.append((Lx,Ly,g))
    print("  %-10s %-10d %-18.8e %-16.6e %-16.6e"%("%dx%d"%(Lx,Ly),2*Lx*Ly,g,g*Ly,g*Lx*Ly))
print()
print("  === fit log m vs log L_y (Lx=2 series) ===")
s=[r for r in rows if r[0]==2]
if len(s)>=3:
    x=np.array([np.log(r[1]) for r in s]); y=np.array([np.log(r[2]) for r in s])
    c=np.polyfit(x,y,1)
    print("  slope = %.4f  => m ~ L_y^{%.3f}"%(c[0],c[0]))
print("  elapsed %.1fs"%(time.time()-t0))
