import numpy as np
from scipy.special import kv
print("EST PEAK: 0.9 GB")
print("FREE-CASE (H-rot), corrected normalization:")
print("  G_a(x) = int_{BZ} d^4p/(2pi)^4 e^{ipx}/(phat^2+m^2)")
print("  with p=q/a:  G_a(a n) = a^{-2} int_{[-pi,pi]^4} d^4q/(2pi)^4 e^{i q.n}/(qhat^2 + (a m)^2)")
print("  so the factor a^{-2} = n^2 (with a=1/n, m=1) was MISSED in the previous run.")
print()
def I(N, v, mu):
    q=(np.arange(N)+0.5)*2*np.pi/N-np.pi
    QX,QY,QZ,QW=np.meshgrid(q,q,q,q,indexing="ij")
    qhat2=4*(np.sin(QX/2)**2+np.sin(QY/2)**2+np.sin(QZ/2)**2+np.sin(QW/2)**2)
    ph=np.cos(QX*v[0]+QY*v[1]+QZ*v[2]+QW*v[3])
    return np.sum(ph/(qhat2+mu**2))*(2*np.pi/N)**4/(2*np.pi)**4
Gc=m*1.0*(kv(1,m:=1.0)/(4*np.pi**2)) if False else 1.0*kv(1,1.0)/(4*np.pi**2)
print("  continuum reference G_cont(r=1,m=1) = K_1(1)/(4 pi^2) = %.10f"%Gc)
print()
print(" n |  N  |  G_n(n,0,0,0)   G_n(n/2,...)   phys.diff=n^2*d   n^2*phys.diff")
print("---+----+--------------------------------------------------------------")
rows=[]
for n in [2,3,4,5,6,8]:
    if n%2: continue
    N=min(8*n,72); mu=1.0/n
    v1=(n,0,0,0); v2=(n//2,)*4
    g1=n*n*I(N,v1,mu); g2=n*n*I(N,v2,mu)
    d=g1-g2
    rows.append((n,N,g1,g2,d,d*n*n))
    print("%-2d | %-2d | %-14.10f %-14.10f %-14.3e %-14.6f"%(n,N,g1,g2,d,d*n*n))
print()
print("  => phys.diff = n^2*(g1-g2) should be O(a^2)=O(1/n^2)  => the last column should -> CONST")
last=[r[5] for r in rows]
print("  last column: ",["%.6f"%x for x in last])
print("  mean of last 3: %.6f"%(np.mean(last[-3:])))
print()
print("  => approach to continuum value (O(a^2)):")
for (n,N,g1,g2,d,dd) in rows:
    print("     n=%-2d  G(n,0,0,0)=%.10f   (G-Gc)*n^2 = %+.6f"%(n,g1,(g1-Gc)*n*n))
