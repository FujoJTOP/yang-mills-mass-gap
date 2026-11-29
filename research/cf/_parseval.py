import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.1 GB")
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
NL,plaq,tp,n2=build((2,1,1)); q=2; N=2**NL
pw=q**np.arange(NL); idx=np.arange(N)
dig=np.array([(idx//pw[l])%q for l in range(NL)],dtype=np.int64)
Sig=np.zeros(N)
for pl in plaq:
    tot=np.zeros(N,dtype=np.int64)
    for l in pl: tot+=dig[l]
    Sig+=np.cos(np.pi*(tot%2))
Mf=np.exp(-0.25*(len(plaq)-Sig))
K=np.zeros((N,N))
for u0 in range(q**n2):
    u0d=np.array([(u0//(q**s))%q for s in range(n2)],dtype=np.int64)
    Ssum=np.zeros((N,N))
    for (s1,s2,l) in tp:
        P=(u0d[s1]+u0d[s2]+dig[l][:,None]-dig[l][None,:])%2
        Ssum+=np.cos(np.pi*P)
    K+=np.exp(-0.5*(len(tp)-Ssum))
T=(Mf[:,None]*K)*Mf[None,:]; T=0.5*(T+T.T)
ev,U=np.linalg.eigh(T)
o=np.argsort(ev)[::-1]; ev=ev[o]; U=U[:,o]
phi=U[:,0]
tot=np.zeros(N,dtype=np.int64)
for l in plaq[0]: tot+=dig[l]
qv=np.cos(np.pi*(tot%2))
c=U.T@(qv*phi)
print("beta=0.5, plaquette 0 (xy-plane), N=%d"%N)
print("  ||q phi_1||^2 = %.10f"%((qv*phi)**2).sum())
print("  sum_k c_k^2  = %.10f"%((c**2).sum()))
print("  c_0^2 = %.10f   (<q> = %.10f)"%(c[0]**2,c[0]))
print("  sum_{k>=1} c_k^2 = %.10f"%((c[1:]**2).sum()))
print()
print("  top 10 |c_k|^2 with their lambda ratio:")
for k in range(1,12):
    print("    k=%-3d lam/lam0=%-14.10f |c_k|^2=%.6e"%(k,ev[k]/ev[0],c[k]**2))
print()
print("  any c_k with |c_k|^2 > 1e-6 besides k=0?  ", [k for k in range(1,N) if c[k]**2>1e-6][:10])
