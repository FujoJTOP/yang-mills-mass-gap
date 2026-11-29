import numpy as np, io, sys, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.1 GB")
def qmul(a,b):
    w1,x1,y1,z1=a; w2,x2,y2,z2=b
    return (w1*w2-x1*x2-y1*y2-z1*z2,
            w1*x2+x1*w2+y1*z2-z1*y2,
            w1*y2-x1*z2+y1*w2+z1*x2,
            w1*z2+x1*y2-y1*x2+z1*w2)
def close(gens):
    S=set([(1.0,0.0,0.0,0.0)])
    frontier=[(1.0,0.0,0.0,0.0)]
    while frontier:
        new=[]
        for a in frontier:
            for g in gens:
                for b in (g,):
                    p=qmul(a,b); q=tuple(round(v,10) for v in p)
                    if q not in S: S.add(q); new.append(q)
        frontier=new
        if len(S)>500: break
    return sorted(S)
# 2T
g2T=[(0,1,0,0),(0.5,0.5,0.5,0.5)]
T=close(g2T)
# 2O
g2O=[(0,1,0,0),(0.5,0.5,0.5,0.5),(0.7071067811865476,0.7071067811865476,0,0)]
O=close(g2O)
# 2I
phi=(1+5**0.5)/2
g2I=[(0.5,0.5,0.5,0.5),(0.5*phi,0.5/phi,0.5,0.0)]
I=close(g2I)
print("="*78)
print("R228 (round 1): one-link kernel gap for SU(2) finite subgroups")
print("="*78)
print()
print("  group orders: 2T=%d  2O=%d  2I=%d   (expected 24,48,120)"%(len(T),len(O),len(I)))
print()
def gap(G,bt):
    G=np.array(G)
    n=len(G)
    # c(x,y) = Re(x^{-1} y) = w-component of x^{-1}y ; for unit quaternions x^{-1}=conj(x)
    C=np.zeros((n,n))
    for i in range(n):
        xi=G[i]; ci=(xi[0],-xi[1],-xi[2],-xi[3])
        for j in range(n):
            C[i,j]=qmul(ci,G[j])[0]
    K=np.exp(bt*C)
    ev=np.linalg.eigvalsh(K)
    return -np.log(ev[-2]/ev[-1])
print("  %-8s %-14s %-14s %-16s"%("beta_t","2T","2O","2I"))
for bt in (1.0,2.0,3.0,4.0,6.0,8.0):
    a=gap(T,bt); b=gap(O,bt); c=gap(I,bt)
    print("  %-8.1f %-14.8e %-14.8e %-16.8e"%(bt,a,b,c))
print()
print("  exponential test: ln(m) vs beta_t")
for name,G in (("2T",T),("2O",O),("2I",I)):
    bts=np.array([1.,2.,3.,4.,6.,8.])
    ms=np.array([gap(G,b) for b in bts])
    A=np.vstack([np.ones_like(bts),bts]).T
    coef,_,_,_=np.linalg.lstsq(A,np.log(ms),rcond=None)
    print("    %-4s : slope=%.6f   (m ~ e^{%.4f beta_t})"%(name,coef[1],coef[1]))
print()
print("  SU(2) continuum (R198): m ~ 3/(2 beta_t) -> POWER law, slope undefined")
print("  Z2 (R224): m = -ln tanh(bt/2) -> slope -1")
print("  (I3f) needs slope -3 pi^2/11 = %.6f"%(-3*np.pi**2/11))
