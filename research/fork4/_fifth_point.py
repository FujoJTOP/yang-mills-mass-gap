import numpy as np, time
from scipy.sparse.linalg import LinearOperator, eigsh
t0=time.time()
print("EST PEAK: 1.8 GB")
print("="*78)
print("R214: the 5th point of the Lx=2 series -- (2,6), n=24")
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
    def matvec(v):
        w=Mf*v
        w=w.reshape((2,)*n)
        for ax in range(n):
            w=np.tensordot(B,w,axes=([1],[ax]))
            w=np.moveaxis(w,0,ax)
        return Mf*w.reshape(-1)
    return n,N,matvec

def gap(Lx,Ly,bs,bt,ncv=4):
    n,N,mv=build(Lx,Ly,bs,bt)
    A=LinearOperator((N,N),matvec=mv,dtype=np.float64)
    v0=np.ones(N)/np.sqrt(N)
    try:
        w=eigsh(A,k=2,which='LA',return_eigenvectors=False,ncv=ncv,maxiter=1000,tol=1e-10,v0=v0)
    except Exception as e:
        return None
    w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0])

print("  (2,6): n = 24, 2^24 = %d states"%2**24)
g=gap(2,6,1.0,1.0)
print("  (2,6) m = %s   elapsed %.1fs"%(("%.8e"%g) if g else "FAILED",time.time()-t0))
print()
series=[(2,1.00213548e-02),(3,6.65914589e-03),(4,1.91949010e-03),(5,3.15781872e-04)]
if g: series.append((6,g))
print("  === the Lx=2 series ===")
print("  %-6s %-18s %-16s %-16s"%("Ly","m","-ln m","local slope"))
prev=None
for Ly,m in series:
    lm=-np.log(m)
    sl=""
    if prev is not None:
        sl="%.4f"%(-(lm-prev[1])/np.log(Ly/prev[0]))
    print("  %-6d %-18.8e %-16.4f %-16s"%(Ly,m,lm,sl))
    prev=(Ly,lm)
print()
print("  [T] test: is -ln m linear in Ly (exponential decay) ?")
if len(series)>=4:
    L=np.array([s[0] for s in series],dtype=float)
    Y=np.array([-np.log(s[1]) for s in series],dtype=float)
    c1=np.polyfit(L,Y,1)
    r1=Y-np.polyval(c1,L)
    print("     linear fit: -ln m = %.4f Ly + %.4f ; residual norm %.3e"%(c1[0],c1[1],np.linalg.norm(r1)))
    c2=np.polyfit(L,Y,2)
    r2=Y-np.polyval(c2,L)
    print("     quadratic : -ln m = %.4f Ly^2 + %.4f Ly + %.4f ; residual %.3e"%(c2[0],c2[1],c2[2],np.linalg.norm(r2)))
