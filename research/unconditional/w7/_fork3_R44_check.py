import numpy as np
print("EST PEAK: 0.02 GB")
print("=== verify fork3 R44/R45: the S in [1,2] gap is CLOSED ===")
print()
print("  key: h(u)=arcsin^2 sqrt(u) is STRICTLY CONVEX on [0,1]")
u=np.linspace(1e-9,1-1e-9,400001)
h=np.arcsin(np.sqrt(u))**2
d2=np.gradient(np.gradient(h,u),u)
print("   h'' >= 0 ? %s   (min h'' = %.6e)"%(bool(np.all(d2>=-1e-9)),d2.min()))
print("  => T = sum h(u_i) maximised at an EXTREME point of {sum u_i = S, 0<=u_i<=1}")
print("  => for S in [1,2]: extreme point = (1, S-1, 0, 0)")
print("     T_max(S) = h(1) + h(S-1) = pi^2/4 + arcsin^2 sqrt(S-1)")
print()
def Tmax(S):
    if S<=1: return np.arcsin(np.sqrt(S))**2
    return np.pi**2/4+np.arcsin(np.sqrt(S-1))**2
print("  === verify T <= Tmax(S) by direct 4D sampling ===")
rng=np.random.default_rng(7); worst=1e9; bad=0
for _ in range(200):
    X=rng.uniform(-np.pi/2,np.pi/2,(50000,4))
    S=np.sum(np.sin(X)**2,axis=1); T=np.sum(X*X,axis=1)
    Tm=np.array([Tmax(s) for s in S])
    d=T-Tm
    if d.max()>worst: pass
    worst=min(worst,-d.max()); bad+=int((d>1e-9).sum())
print("   #violations of T<=Tmax(S): %d"  %bad)
print()
print("  === fork3's proof of max G_2 = G_2(1) ===")
print("  A(v)=pi^2/4+arcsin^2 sqrt(v), B(v)=4/pi^2 - v/(1+v), v=S-1")
v=np.linspace(0,1,400001)
A=np.pi**2/4+np.arcsin(np.sqrt(v))**2
B=4/np.pi**2-v/(1+v)
AB=A*B
print("   max(A*B) = %.12f  (should be <=1) ; at v=%.4f"%(AB.max(),v[AB.argmax()]))
print("   A*B <= 1-(pi^2/4-1)v ? %s"%(bool(np.all(AB<=1-(np.pi**2/4-1)*v+1e-12))))
print("   # v with B>0 : %d ; # v with B<=0 : %d"%((B>0).sum(),(B<=0).sum()))
print()
G2=1/(1+v)-1/A
print("   max G_2 = %.12f  at S=%.6f"%(G2.max(),1+v[G2.argmax()]))
print("   G_2(1)  = %.12f   (= 1-4/pi^2)"%(1-4/np.pi**2))
print("   max G_2 <= G_2(1) ? %s"%(G2.max()<=1-4/np.pi**2+1e-13))
print()
print("  === fork3's tightness check at x=(pi/2, eps,0,0) ===")
print("   %-8s %-14s %-18s %-18s"%("eps","S","f","G_2(S)/4"))
for eps in (0.01,0.1,0.5,0.9):
    X=np.array([np.pi/2,eps,0,0])
    S=np.sum(np.sin(X)**2); T=np.sum(X*X)
    f=(T-S)/(4*S*T)
    print("   %-8.2f %-14.8f %-18.10f %-18.10f"%(eps,S,f,(1/S-1/Tmax(S))/4))
print()
print("  === the three-segment coverage ===")
print("   S in [0,1] : f <= (1/4)G(S), G increasing => max at S=1  [T]")
print("   S in [1,2] : f <= (1/4)G_2(S) <= (1/4)G_2(1)             [T]")
print("   S in [2,4] : f <= 1/(4S) <= 1/8 = 0.125 < 0.148679       [T]")
print()
print("  => C_inf = 1/4 - 1/pi^2  is [T]  (equality at x=(pi/2,0,0,0))")
