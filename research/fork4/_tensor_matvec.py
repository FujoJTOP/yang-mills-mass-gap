import numpy as np, time
from scipy.sparse.linalg import LinearOperator, eigsh
t0=time.time()
print("EST PEAK: 0.6 GB")
print("="*78)
print("R212: K is a TENSOR PRODUCT -> matvec in O(N 2^N) -> large L via ARPACK")
print("="*78)
print()
print("  [T] K = tensor_l [[e^b, e^-b],[e^-b, e^b]]  =>  (K v) is N successive 2x2 transforms.")
print("  [T] T v = M_f * (K (M_f * v))  =>  O(N 2^N) per matvec.")
print()

def make(Lx,Ly,bs,bt):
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
    B=np.array([[np.exp(bt),np.exp(-bt)],[np.exp(-bt),np.exp(bt)]])
    def matvec(v):
        w=Mf*v
        w=w.reshape((2,)*n)
        for ax in range(n):
            w=np.moveaxis(w,ax,0)
            sh=w.shape
            w=w.reshape(2,-1)
            w=np.matmul(B,w)
            w=w.reshape(sh)
            w=np.moveaxis(w,ax,0)
        w=w.reshape(-1)
        return Mf*w
    return n,N,Mf,matvec

def gap(Lx,Ly,bs,bt,k=2):
    r=make(Lx,Ly,bs,bt)
    if r is None: return None
    n,N,Mf,mv=r
    A=LinearOperator((N,N),matvec=mv,dtype=np.float64)
    try:
        w=eigsh(A,k=k,which='LA',return_eigenvectors=False,ncv=6,maxiter=4000)
    except Exception as e:
        return None
    w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0])

print("  === correctness check against the dense computation ===")
r=make(2,2,1.0,1.0); n,N,Mf,mv=r
A=LinearOperator((N,N),matvec=mv,dtype=np.float64)
w=eigsh(A,k=2,which='LA',return_eigenvectors=False,ncv=6)
w=np.sort(w)[::-1]
print("  (2,2): ARPACK m = %.10e   dense (R211) m = 1.00213548e-02"%( -np.log(w[1]/w[0])))
print()

print("  === L-scan at beta_s = beta_t = 1 ===")
print("  %-10s %-8s %-18s %-18s %-10s %-14s"%("torus","n_links","m","m*L_y","L_y","m*L_x*L_y"))
for (Lx,Ly) in [(2,2),(2,3),(2,4),(2,5),(2,6),(3,3),(3,4)]:
    if time.time()-t0>190:
        print("  TIME GUARD"); break
    g=gap(Lx,Ly,1.0,1.0)
    if g is None:
        print("  %-10s %-8d %-18s %-18s %-10d %-14s"%("%dx%d"%(Lx,Ly),2*Lx*Ly,"--","--",Ly,"--")); continue
    print("  %-10s %-8d %-18.8e %-18.6e %-10d %-14.6e"%("%dx%d"%(Lx,Ly),2*Lx*Ly,g,g*Ly,Ly,g*Lx*Ly))
print()
print("  elapsed %.1fs"%(time.time()-t0))
