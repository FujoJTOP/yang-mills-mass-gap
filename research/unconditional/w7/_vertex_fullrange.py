import numpy as np
print("EST PEAK: 0.1 GB")
print("=== extend the vertex lemma to r = ||x|| in (pi/2, pi] ===")
print()
print("  need: S(x) = sum sin^2 x_mu >= sin^2 r   for ALL x in [-pi/2,pi/2]^4, r=||x||<=pi")
print()
rng=np.random.default_rng(23)
worst=1e9; arg=None
for _ in range(200):
    X=rng.uniform(-np.pi/2,np.pi/2,(50000,4))
    S=np.sum(np.sin(X)**2,axis=1); T=np.sum(X*X,axis=1); r=np.sqrt(T)
    d=S-np.sin(r)**2
    i=np.argmin(d)
    if d[i]<worst: worst=d[i]; arg=(X[i].copy(),r[i])
print("  random 1e7 points, FULL range r in [0,pi] : min(S - sin^2 r) = %.6e"%worst)
print("  at x =",arg[0]," r = %.6f"%arg[1])
print()
print("  split by r:")
for lo,hi in ((0,np.pi/2),(np.pi/2,np.pi)):
    w=1e9;aa=None
    for _ in range(120):
        X=rng.uniform(-np.pi/2,np.pi/2,(50000,4))
        S=np.sum(np.sin(X)**2,axis=1); r=np.sqrt(np.sum(X*X,axis=1))
        m=(r>lo)&(r<=hi)
        if not m.any(): continue
        d=(S-np.sin(r)**2)[m]
        i=np.argmin(d)
        if d[i]<w: w=d[i]; aa=(X[m][i],r[m][i])
    print("   r in (%6.4f,%6.4f] : min = %+.6e"% (lo,hi,w))
print()
print("  === the critical family: k equal components, each a=r/sqrt(k) ===")
print("  need  S_k = k sin^2(r/sqrt(k)) >= sin^2 r  for r in (0,pi], k=1..4")
bad=[]
for k in (1,2,3,4):
    r=np.linspace(1e-6,np.pi,400001)
    d=k*np.sin(r/np.sqrt(k))**2-np.sin(r)**2
    if d.min()<-1e-12:
        bad.append((k,d.min(),r[d.argmin()]))
        print("   k=%d : VIOLATED, min = %+.3e at r=%.6f"%(k,d.min(),r[d.argmin()]))
    else:
        print("   k=%d : holds, min = %+.3e"%(k,d.min()))
print()
print("  => the vertex family is fine on the full range.")
print("  BUT my derivative proof used cos monotone on (0,pi), which needs us<=pi.")
print("  For r>pi/2 and k>=2, us = 2r can exceed pi.  Need a separate argument.")
print()
print("  === alt: for r in (pi/2,pi], use sin^2 r = sin^2(pi-r) with pi-r in (0,pi/2) ===")
print("  if r>pi/2 then at the vertex S=sin^2 r=sin^2(pi-r), and sin^2(pi-r) <= sin^2(pi/2)=1.")
print("  since S(x) >= sin^2(pi/2)=1 whenever sum sin^2 x_mu >= 1 ... hmm, not always.")
print("  => check: is S >= 1 for all x with r>pi/2?")
w=1e9
for _ in range(120):
    X=rng.uniform(-np.pi/2,np.pi/2,(50000,4))
    S=np.sum(np.sin(X)**2,axis=1); r=np.sqrt(np.sum(X*X,axis=1))
    m=r>np.pi/2
    if m.any(): w=min(w,S[m].min())
print("   min S over {r>pi/2} (random) = %.6f"%w)
