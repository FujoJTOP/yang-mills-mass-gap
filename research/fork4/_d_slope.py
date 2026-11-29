import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.1 GB")
def qmul(a,b):
    w1,x1,y1,z1=a; w2,x2,y2,z2=b
    return (w1*w2-x1*x2-y1*y2-z1*z2,w1*x2+x1*w2+y1*z2-z1*y2,
            w1*y2-x1*z2+y1*w2+z1*x2,w1*z2+x1*y2-y1*x2+z1*w2)
def close(gens):
    S={(1.0,0.0,0.0,0.0)}; fr=[(1.0,0.0,0.0,0.0)]
    while fr:
        new=[]
        for a in fr:
            for g in gens:
                q=tuple(round(v,9) for v in qmul(a,g))
                if q not in S: S.add(q); new.append(q)
        fr=new
        if len(S)>500: break
    return sorted(S)
phi=(1+5**0.5)/2
G={"2T":close([(0,1,0,0),(0.5,0.5,0.5,0.5)]),
   "2O":close([(0,1,0,0),(0.5,0.5,0.5,0.5),(0.7071067811865476,0.7071067811865476,0,0)]),
   "2I":close([(0.5,0.5,0.5,0.5),(0.5*phi,0.5/phi,0.5,0.0)])}
print("="*78)
print("R229 (round 2): d = 1 - max_{g!=1} c(g)  and the asymptotic slope")
print("="*78)
print()
for name in ("2T","2O","2I"):
    gl=G[name]; n=len(gl); A=np.array(gl)
    cs=[]
    for j in range(1,n):
        cs.append(qmul((A[0,0],-A[0,1],-A[0,2],-A[0,3]),gl[j])[0])
    cs=np.array(cs)
    d=1.0-cs.max()
    print("  %-4s |G|=%3d : max c(g!=1) = %.12f  =>  d = %.12f"%(name,n,cs.max(),d))
print()
def gap(G_,bt):
    A=np.array(G_); n=len(A)
    C=np.zeros((n,n))
    for i in range(n):
        ci=(A[i,0],-A[i,1],-A[i,2],-A[i,3])
        for j in range(n): C[i,j]=qmul(ci,A[j])[0]
    K=np.exp(bt*C); ev=np.linalg.eigvalsh(K)
    return -np.log(ev[-2]/ev[-1])
print("  asymptotic slopes (beta_t from 20 to 80, log-linear fit):")
for name in ("2T","2O","2I"):
    gl=G[name]
    bts=np.array([20.,30.,40.,50.,60.,80.])
    ms=np.array([gap(gl,b) for b in bts])
    A=np.vstack([np.ones_like(bts),bts]).T
    coef,_,_,_=np.linalg.lstsq(A,np.log(ms),rcond=None)
    print("    %-4s : slope = %.8f   (m ~ e^{%.6f beta_t})"%(name,coef[1],coef[1]))
print()
print("  compare: -d for each group")
for name in ("2T","2O","2I"):
    A=np.array(G[name]); cs=[]
    for j in range(1,len(A)):
        cs.append(qmul((A[0,0],-A[0,1],-A[0,2],-A[0,3]),A[j])[0])
    print("    %-4s : -d = %.8f"%(-1.0*(1.0-max(cs))))
