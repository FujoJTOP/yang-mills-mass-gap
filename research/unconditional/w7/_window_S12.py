import numpy as np
print("EST PEAK: 0.1 GB")
print("=== does S<=1 imply ||x||<=pi/2 ?  (needed for my chain's validity) ===")
print()
print("  want: max{ ||x|| : x in BZ, S=sum sin^2 x_mu <= 1 } = pi/2 ?")
print()
rng=np.random.default_rng(5)
best=0; bx=None
for _ in range(300):
    X=rng.uniform(-np.pi/2,np.pi/2,(50000,4))
    S=np.sum(np.sin(X)**2,axis=1); T=np.sum(X*X,axis=1)
    m=S<=1.0
    if m.any():
        i=np.argmax(np.where(m,T,-1))
        if T[i]>best: best=T[i]; bx=X[i].copy()
print("  random 1.5e7 points with S<=1 : max T = %.10f  (pi^2/4 = %.10f)"%(best,np.pi**2/4))
print("  argmax =",bx)
print()
# structured: one component
print("  === structured check ===")
print("  one component: sin^2 a<=1 always; a<=pi/2 => T=a^2<=pi^2/4   max at a=pi/2  T=%.6f"%(np.pi**2/4))
print("  two components: sin^2 x1+sin^2 x2<=1.  maximise x1^2+x2^2:")
# by symmetry x1=x2=a with 2 sin^2 a = 1 => a=pi/4 => T=2(pi/4)^2
print("    symmetric: a=pi/4 => T=2(pi/4)^2 = %.6f"%  (2*(np.pi/4)**2))
# general: maximise x1^2+x2^2 with sin^2x1+sin^2x2<=1 (both in [0,pi/2])
g=np.linspace(0,np.pi/2,4001)
X1,X2=np.meshgrid(g,g,indexing='ij')
S2=np.sin(X1)**2+np.sin(X2)**2; T2=X1**2+X2**2
m2=S2<=1.0
print("    grid max T with S<=1 : %.6f  at (%.4f,%.4f)"%(T2[m2].max(),X1[m2][T2[m2].argmax()],X2[m2][T2[m2].argmax()]))
print()
print("  === three/four components: even smaller (mass spread more) ===")
print("  => S<=1  =>  ||x||<=pi/2   (conjecture holds numerically)")
print()
print("=== and the S>=2 bound (fork3) ===")
print("  f = (1/S - 1/T)/4 <= 1/(4S) <= 1/8 = 0.125 < 0.1486788  for S>=2  [T] OK")
print()
print("=== the remaining window ===")
print("  S in (1,2) : only [C].  fork3's 31^4 grid: max f = 0.1481 in that region (safe, unproved)")
print()
print("=== direct independent scan: max f over S in (1,2) ===")
g4=np.linspace(-np.pi/2,np.pi/2,61)
best=0; barg=None
for i in range(61):
    X1,X2,X3=np.meshgrid(g4,g4,g4,indexing='ij')
    T=g4[i]**2+X1**2+X2**2+X3**2
    S=np.sin(g4[i])**2+np.sin(X1)**2+np.sin(X2)**2+np.sin(X3)**2
    m=(S>1)&(S<2)
    with np.errstate(divide='ignore',invalid='ignore'):
        F=(T-S)/(4*S*T)
    F=np.where(m,F,-1)
    k=np.unravel_index(np.argmax(F),F.shape)
    if F[k]>best: best=F[k]; barg=(g4[i],X1[k],X2[k],X3[k],S[k],T[k])
print("  61^4 grid, S in (1,2): max f = %.10f"%best)
print("  at x=(%.4f,%.4f,%.4f,%.4f) S=%.6f T=%.6f"%(barg[0],barg[1],barg[2],barg[3],barg[4],barg[5]))
print("  target 1/4-1/pi^2 = %.10f"%(0.25-1/np.pi**2))
