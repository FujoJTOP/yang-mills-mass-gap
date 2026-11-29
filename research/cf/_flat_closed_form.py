import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_flat_closed_form.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("EST PEAK: ~0.5 GB")
P("")
P("=== CLOSED FORM for the flat-set kernel (gamma-integral is elementary) ===")
P("    (1/2) int_0^pi sin(g) exp(c cos g) dg = sinh(c)/c   =>  K = exp(2 beta A) sinh(2 beta B)/(2 beta B)")
P("    A = sum_i cos t_i cos t'_i ,  B = sum_i sin t_i sin t'_i")
P("")
def Kflat(A,B,beta):
    c=2*beta*B
    return np.exp(2*beta*A)*np.where(np.abs(c)<1e-12,1.0,np.sinh(c)/np.where(np.abs(c)<1e-12,1.0,c))
n=40
th=(np.arange(n)+0.5)*np.pi/n
eth=np.concatenate([[0],(th[:-1]+th[1:])/2,[np.pi]])
w1=np.array([(2/np.pi)*0.5*((eth[j+1]-eth[j])-(np.sin(2*eth[j+1])-np.sin(2*eth[j]))/2) for j in range(n)])
P("  theta grid n=%d per link ; sum w = %.12f ; symmetric about pi/2: %s"%(n,w1.sum(),bool(np.allclose(th+th[::-1],np.pi))))
c=np.cos(th); s=np.sin(th)
N=n*n
A=np.add.outer(np.outer(c,c).ravel(),np.outer(c,c).ravel()) if False else None
cidx=np.array(np.meshgrid(np.arange(n),np.arange(n),indexing='ij')).reshape(2,-1).T
Cv=c[cidx[:,0]]*c[cidx[:,1]]; Sv=s[cidx[:,0]]*s[cidx[:,1]]
AA=np.add.outer(Cv,Cv)   # A(theta,theta') = C(theta)+C(theta')  (NL=2)
BB=np.add.outer(Sv,Sv)
W=np.outer(w1[cidx[:,0]]*w1[cidx[:,1]], w1[cidx[:,0]]*w1[cidx[:,1]])
P("  A range [%.4f, %.4f] ; B range [%.4f, %.4f]"%(AA.min(),AA.max(),BB.min(),BB.max()))
P("")
P("%-6s %-16s %-16s %-16s %-12s"%("beta","lambda_flat","mu_flat","ratio","m_flat"))
for beta in (1.0,2.0,4.0,8.0,16.0,32.0):
    K=Kflat(AA,BB,beta)
    Ao=K*W
    perm=(n-1-cidx[:,0])*n+(n-1-cidx[:,1])
    Pm=np.zeros((N,N)); Pm[np.arange(N),perm]=1.0
    def top(P):
        Z=P@Ao@P; return float(np.linalg.eigvals(Z).real.max())
    l0=top(0.5*(np.eye(N)+Pm)); l1=top(0.5*(np.eye(N)-Pm))
    r=l1/l0 if l0>0 else 0.0
    P("%-6.1f %-16.8e %-16.8e %-16.8e %-12.6f"%(beta,l0,l1,r,-np.log(r) if r>0 else float('nan')))
    del K,Ao
P("")
P("  reference: full model m(1)=0.603407, m(2)=0.154657 (CF210)")
P("  under D_{-1}: theta -> pi - theta => cos -> -cos, sin -> sin => A -> A, B -> B  =>  K is D-even.")
OUT.close()
