import numpy as np, time
t0=time.time(); print("EST PEAK: 0.02 GB")
print("=== closing the S in (1,2) gap ===")
print()
print("  h(u)=arcsin^2 sqrt(u) is CONVEX => T = sum h(u_i) is maximized at an EXTREME point")
print("  of the simplex {u: sum u_i = S, 0<=u_i<=1}:")
print("    S<=1 :  T_max = h(S)                    (one component)")
print("    S in [1,2] : T_max = h(1)+h(S-1) = pi^2/4 + arcsin^2 sqrt(S-1)   (two components)")
print()
print("  => f <= (1/4) G2(S) ,  G2(S) = 1/S - 1/T_max(S)")
print()
S=np.linspace(1.0,2.0,200001)
v=S-1.0
H=np.pi**2/4+np.arcsin(np.sqrt(v))**2
G2=1.0/S-1.0/H
fB=G2/4.0
print("  S        T_max        G2(S)        f_bound      < 1/4-1/pi^2 ?")
for ss in [1.0,1.1,1.25,1.5,1.75,1.9,2.0]:
    i=np.argmin(np.abs(S-ss))
    print("  %-8.4f %-12.8f %-12.8f %-12.8f %s"%(S[i],H[i],G2[i],fB[i],"yes" if fB[i]<0.25-1/np.pi**2 else "NO"))
print()
print("  max of G2 on [1,2] = %.12f  at S=%.8f"%(G2.max(),S[np.argmax(G2)]))
print("  G2(1) = 1 - 4/pi^2 = %.12f"%(1-4/np.pi**2))
print("  is G2 monotone decreasing? decreasing steps = %d of %d"%((np.diff(G2)>0).sum(),len(G2)-1))
print()
print("  => max G2 over [1,2] is at S=1 and equals 1-4/pi^2 :",
      abs(G2.max()-(1-4/np.pi**2))<1e-9)
print()
print("  combined with R43's S>=2 bound (f<=1/8) and R40's S<=1 chain,")
print("  the whole range (0,4] is now covered IF max_{[1,2]} G2 = G2(1).")
print("  elapsed %.1fs"%(time.time()-t0))
