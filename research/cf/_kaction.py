import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_kaction.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("small (256-term) direct computation of F[delta]; no big arrays")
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
L=(2,2,2); NL,plaq,tp,n2=build(L)
P("NL=%d n2=%d  (configs of u0: 2^%d = %d)"%(NL,n2,n2,2**n2))
# d[ll] for each u0
D=np.zeros((2**n2,NL))
for u0 in range(2**n2):
    u0d=[(u0//(2**s))%2 for s in range(n2)]
    for (s1,s2,ll) in tp:
        D[u0,ll]= 1.0 if u0d[s1]==u0d[s2] else -1.0
def Flog(delta,beta):
    s=1.0-2.0*delta.astype(np.float64)
    e=np.exp(beta*(D*s[None,:]).sum(axis=1))
    return float(e.sum())
P("")
P("=== single-link flip:  ln(F[delta]/F[0]) / beta   (should be -4 if CF85 hypothesis holds) ===")
P("  %-6s %-8s %-14s %-14s %-10s"%("beta","link","F[delta]/F[0]","ln ratio","ln ratio / (-beta)"))
for beta in (1.0,1.25,1.5,1.75,2.0,3.0):
    f0=Flog(np.zeros(NL),beta)
    ratios=[]
    for ll in range(NL):
        d=np.zeros(NL); d[ll]=1.0
        ratios.append(Flog(d,beta)/f0)
    r=np.array(ratios)
    P("  %-6.2f %-8s %-14.8e %-14.8e %-10.4f"%(beta,"any",r.mean(),np.log(r.mean()),-np.log(r.mean())/beta))
    P("         spread over links: %.2e (max/min = %.6f)"%(r.max()-r.min(), r.max()/r.min()))
# also: two-link flip and full-plaquette flip, to see structure
P("")
P("=== other delta types ===")
for beta in (1.0,1.5,2.0):
    f0=Flog(np.zeros(NL),beta)
    out=[]
    d1=np.zeros(NL); d1[0]=1.0
    out.append(("1 link",Flog(d1,beta)/f0))
    d2=np.zeros(NL); d2[0]=1.0; d2[1]=1.0
    out.append(("2 links",Flog(d2,beta)/f0))
    # the 4 links of plaquette 0
    d4=np.zeros(NL)
    for l in plaq[0]: d4[l]=1.0
    out.append(("4 links of plaq0",Flog(d4,beta)/f0))
    P("  beta=%.2f : "%beta + "   ".join("%s: ratio=%.6e  -ln/beta=%.4f"%(n,r,-np.log(r)/beta) for n,r in out))
OUT.close()
