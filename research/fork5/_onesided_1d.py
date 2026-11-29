import numpy as np, io, sys
from scipy.integrate import quad
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.3 GB")
print("FIX: Haar range is t in [0,2pi], not [0,pi];  int f dg = (1/pi) int_0^{2pi} sin^2(t/2) <f> dt")
rng=np.random.default_rng(7)
def rand_quat(n):
    q=rng.normal(size=(n,4)); return q/np.linalg.norm(q,axis=1,keepdims=True)
def q2m(q):
    w,x,y,z=q[:,0],q[:,1],q[:,2],q[:,3]
    M=np.empty((q.shape[0],2,2),dtype=complex)
    M[:,0,0]=w+1j*z; M[:,0,1]=y+1j*x; M[:,1,0]=-y+1j*x; M[:,1,1]=w-1j*z
    return M
def closed(W,Vn,beta):
    def f(t):
        s=np.sin(t/2); x=beta*s*Vn
        g=1.0 if abs(x)<1e-12 else np.sinh(x)/x
        return np.sin(t/2)**2*np.exp(beta*W*np.cos(t/2))*g
    val,_=quad(f,0,2*np.pi,limit=600)
    return val/np.pi
N=400000
print("  %-6s %-6s %-20s %-20s %-12s"%("beta","nB","MonteCarlo","1D formula","rel.diff"))
for beta in (1.0,3.0):
    for nB in (1,2,3):
        Bq=rand_quat(nB); U=rand_quat(N); UM=q2m(U)
        tot=np.zeros(N)
        for k in range(nB):
            Bk=q2m(Bq[k][None,:])[0]
            tot+=0.5*np.real(np.trace(UM@Bk,axis1=1,axis2=2))
        mc=np.mean(np.exp(beta*tot))
        W=Bq[:,0].sum(); Vn=np.linalg.norm(Bq[:,1:].sum(axis=0))
        cf=closed(W,Vn,beta)
        print("  %-6.1f %-6d %-20.10e %-20.10e %-12.3e"%(beta,nB,mc,cf,abs(mc-cf)/abs(cf)))
