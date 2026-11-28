import numpy as np
print("EST PEAK: 0.02 GB")
print("=== verify: on S in [1,2], phi(S) == fork3's T_max(S) exactly ===")
def phi(S):
    best=-1; arg=None
    for j in range(0,5):
        for k in range(0,5-j):
            rem=S-j
            if k==0:
                if abs(rem)<1e-12 and best<j*(np.pi/2)**2: best=j*(np.pi/2)**2; arg=(j,k)
                continue
            if rem < -1e-12 or rem/k > 1+1e-12: continue
            v=j*(np.pi/2)**2 + k*np.arcsin(np.sqrt(max(rem/k,0.0)))**2
            if v>best: best=v; arg=(j,k)
    return best,arg
def Tmax(S):
    if S<=1: return np.arcsin(np.sqrt(S))**2
    return np.pi**2/4+np.arcsin(np.sqrt(S-1))**2
Ss=np.linspace(1.0,2.0,20001)
mx=0; argmis=0
for S in Ss:
    p,_=phi(S); t=Tmax(S)
    mx=max(mx,abs(p-t))
print("  max |phi - T_max| on [1,2] = %.3e"%mx)
print()
print("  === which (j,k) wins on [1,2]? ===")
for S in (1.0,1.001,1.2,1.5,1.8,1.99,2.0):
    p,ar=phi(S)
    print("   S=%-7.3f phi=%-12.8f winner=%s"%(S,p,ar))
print()
print("  === at S=2 : three-way tie? ===")
S=2.0
for j,k in ((0,2),(1,1),(2,0)):
    rem=S-j
    v=j*(np.pi/2)**2 + k*np.arcsin(np.sqrt(max(rem/k,0.0)))**2 if k>0 else j*(np.pi/2)**2
    print("   (j,k)=(%d,%d) : %.12f"%(j,k,v))
print()
print("  === so the three segments suffice ===")
print("   [0,1] : phi = arcsin^2 sqrt(S)  (k=1)          => psi = g(arcsin sqrt S)/4, increasing")
print("   [1,2] : phi = pi^2/4 + arcsin^2 sqrt(S-1)      => psi = G_2(S)/4, max at S=1  [fork3 R45]")
print("   [2,4] : f <= 1/(4S) <= 1/8                     (no phi needed)")
print()
print("  === final numeric check of max f over the whole box ===")
g=np.linspace(-np.pi/2,np.pi/2,61)
best=0
for i in range(61):
    X1,X2,X3=np.meshgrid(g,g,g,indexing='ij')
    T=g[i]**2+X1**2+X2**2+X3**2
    S=np.sin(g[i])**2+np.sin(X1)**2+np.sin(X2)**2+np.sin(X3)**2
    with np.errstate(divide='ignore',invalid='ignore'):
        F=(T-S)/(4*S*T)
    F=np.where(S>1e-12,F,-1)
    m=np.nanmax(F)
    if m>best: best=m
print("  max f on 61^4 = %.15f"%best)
print("  1/4-1/pi^2    = %.15f"%(0.25-1/np.pi**2))
print("  <= ?  %s"%(best<=(0.25-1/np.pi**2)+1e-12))
