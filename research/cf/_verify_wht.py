import numpy as np, io, sys, time
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.05 GB   --  WHT-vs-dense correctness check on (2,2,1)")
def build(L):
    Lx,Ly,Lz=L; n2=Lx*Ly*Lz
    def sid(x,y,z): return (x*Ly+y)*Lz+z
    def lid(x,y,z,d): return d*n2+sid(x%Lx,y%Ly,z%Lz)
    NL=3*n2; plaq=[]
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for (a,b) in ((0,1),(0,2),(1,2)):
                    e1=[0,0,0]; e2=[0,0,0]; e1[a]=1; e2[b]=1
                    plaq.append([lid(x,y,z,a),lid(x+e1[0],y+e1[1],z+e1[2],b),
                                 lid(x,y,z,b),lid(x+e2[0],y+e2[1],z+e2[2],a)])
    tp=[]
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for d,dd in enumerate(((1,0,0),(0,1,0),(0,0,1))):
                    tp.append((sid(x,y,z),sid((x+dd[0])%Lx,(y+dd[1])%Ly,(z+dd[2])%Lz),lid(x,y,z,d)))
    return NL,plaq,tp,n2
def wht(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); x=v[:,0,:].copy(); y=v[:,1,:].copy()
        v[:,0,:]=x+y; v[:,1,:]=x-y; h*=2
    return a
L=(2,2,1); beta=1.0
NL,plaq,tp,n2=build(L); N=2**NL
print("  L=%s NL=%d N=%d"%(str(L),NL,N))
# --- WHT construction ---
F=np.zeros(N)
for u0 in range(2**n2):
    u0d=[(u0//(2**s))%2 for s in range(n2)]
    d=np.zeros(NL)
    for (s1,s2,ll) in tp: d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
    arr=np.ones(1)
    for ll in range(NL):
        n=arr.size; a=np.exp(beta*d[ll]); b=np.exp(-beta*d[ll])
        new=np.empty(2*n); new[:n]=arr*a; new[n:]=arr*b; arr=new
    F+=arr
idx=np.arange(N,dtype=np.int64)
Sig=np.zeros(N)
for pl in plaq:
    tot=np.zeros(N,dtype=np.int64)
    for l in pl: tot^=((idx>>l)&1)
    Sig+=1.0-2.0*tot
Mf=np.exp(-beta/2*(len(plaq)-Sig))
Fh=wht(F.copy())
def mv_wht(v):
    z=wht((Mf*v).copy()); z*=Fh; z=wht(z); z/=N
    return Mf*z
# --- dense construction (reference) ---
pw=2**np.arange(NL)
dig=np.array([(idx//pw[l])%2 for l in range(NL)],dtype=np.int64)
K=np.zeros((N,N))
for u0 in range(2**n2):
    u0d=np.array([(u0//(2**s))%2 for s in range(n2)],dtype=np.int64)
    Ss=np.zeros((N,N))
    for (s1,s2,l) in tp:
        P=(u0d[s1]+u0d[s2]+dig[l][:,None]-dig[l][None,:])%2
        Ss+=1.0-2.0*P
    K+=np.exp(-beta*(len(tp)-Ss))
Td=(Mf[:,None]*K)*Mf[None,:]
Td=0.5*(Td+Td.T)
lam_d=np.sort(np.linalg.eigvalsh(Td))[::-1]
A=LinearOperator((N,N),matvec=mv_wht,dtype=np.float64)
lam_w=np.sort(eigsh(A,k=4,which='LA',tol=1e-10,maxiter=200)[0])[::-1]
print("  dense top4 :", ["%.10e"%x for x in lam_d[:4]])
print("  WHT   top4 :", ["%.10e"%x for x in lam_w[:4]])
print("  rel diff   :", ["%.2e"%abs(lam_d[k]-lam_w[k])/lam_d[k] for k in range(4)])
print("  dense m_dom = -ln(lam2/lam1) = %.10f"%(-np.log(lam_d[1]/lam_d[0])))
print("  WHT   m_dom = -ln(lam2/lam1) = %.10f"%(-np.log(lam_w[1]/lam_w[0])))
