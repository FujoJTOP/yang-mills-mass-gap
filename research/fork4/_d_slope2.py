import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.2 GB")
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
def Cmat(gl):
    A=np.array(gl); n=len(A); C=np.zeros((n,n))
    for i in range(n):
        ci=(A[i,0],-A[i,1],-A[i,2],-A[i,3])
        for j in range(n): C[i,j]=qmul(ci,A[j])[0]
    return C
def gap(gl,bt):
    C=Cmat(gl)
    K=np.exp(bt*(C-C.max()))
    ev=np.linalg.eigvalsh(K)
    return -np.log(ev[-2]/ev[-1])
print("="*78)
print("R229b (round 2): asymptotic slope vs d, at very large beta_t")
print("="*78)
print()
print("  %-4s %-4s %-12s %-6s %-16s %-16s"%("grp","|G|","d","beta","m","slope_window"))
for name in ("2T","2O","2I"):
    gl=G[name]; A=np.array(gl)
    cs=[qmul((A[0,0],-A[0,1],-A[0,2],-A[0,3]),A[j])[0] for j in range(1,len(A))]
    d=1.0-max(cs)
    b1,b2=200.0,400.0
    m1=gap(gl,b1); m2=gap(gl,b2)
    slope=np.log(m2/m1)/(b2-b1)
    print("  %-4s %-4d %-12.9f %-6.0f %-16.6e %-16.9f"%(name,len(gl),d,b2,m2,slope))
    print("        -d = %.9f   ;  slope/(-d) = %.6f"%(-d,slope/(-d)))
print()
print("  => if slope/(-d) -> 1, the asymptotic law  m ~ e^{-d beta_t}  is confirmed")
