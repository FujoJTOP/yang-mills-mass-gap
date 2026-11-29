import numpy as np, io, sys, time
from scipy.integrate import quad
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_psiKpsi.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("EST PEAK: 1.5 GB   <psi,K psi>/||psi||^2 vs D  [tests CF72]")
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
def Kcal(W,V,beta):
    def f(t):
        s=np.sin(t/2); x=beta*s*V
        g=1.0 if abs(x)<1e-12 else np.sinh(x)/x
        return np.sin(t/2)**2*np.exp(beta*W*np.cos(t/2))*g
    v,_=quad(f,0,2*np.pi,limit=800)
    return v/np.pi
L=(2,2,2); NL,plaq,tp,n2=build(L); N=2**NL
P("N=%d  n_plaq=%d  N_s=%d"%(N,len(plaq),n2))
idx=np.arange(N,dtype=np.int64)
for beta in (0.5,1.0,2.0):
    ts=time.time()
    Sig=np.zeros(N,dtype=np.float64)
    for pl in plaq:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((idx>>l)&1)
        Sig+=1.0-2.0*t.astype(np.float64)
    F=np.zeros(N,dtype=np.float64)
    for u0 in range(2**n2):
        u0d=[(u0//(2**s))%2 for s in range(n2)]
        d=np.zeros(NL)
        for (s1,s2,ll) in tp: d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
        arr=np.ones(1)
        for ll in range(NL):
            n=arr.size; a=np.exp(beta*d[ll]); b=np.exp(-beta*d[ll])
            new=np.empty(2*n); new[:n]=arr*a; new[n:]=arr*b; arr=new
        F+=arr
    t=np.zeros(N,dtype=np.int64)
    for l in plaq[0]: t^=((idx>>l)&1)
    qv=1.0-2.0*t.astype(np.float64)
    psi=np.exp(beta*Sig/2.0)*qv
    A=wht(wht(psi.copy())**2)/N
    norm2=float(A[0])
    val=float(np.dot(F,A))*np.exp(-beta*len(tp))
    k30=Kcal(3.0,0.0,beta); D=k30**n2
    P(" ")
    P("=== beta=%.2f === [%.0fs]"%(beta,time.time()-ts))
    P("  ||psi||^2   = %.10e"%norm2)
    P("  <psi,K psi> = %.10e"%val)
    P("  ratio       = %.10e"%(val/norm2))
    P("  Kcal(3,0)=%.6e ; D=Kcal^%d=%.10e"%(k30,n2,D))
    P("  ratio/D     = %.10e   (~1 => diagonal exact => CF72 route dead)"%(val/norm2/D))
    del F,A,psi,Sig
OUT.close()
