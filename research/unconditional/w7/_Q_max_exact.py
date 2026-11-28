import numpy as np
print("EST PEAK: 0.05 GB")
sx=np.array([[0,1],[1,0]],dtype=complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.array([[1,0],[0,-1]])
I2=np.eye(2,dtype=complex)
def U(th):
    n=np.linalg.norm(th)
    if n<1e-14: return I2.copy()
    H=(th[0]*sx+th[1]*sy+th[2]*sz)/n
    return np.cos(n/2)*I2+1j*np.sin(n/2)*H
def V(th):
    g=[U(th[i]) for i in range(4)]; t=0.0
    for mu in range(4):
        for nu in range(mu+1,4):
            t+=0.5*np.trace(g[mu]@g[nu]@g[mu].conj().T@g[nu].conj().T).real
    return t
def Qf(th):
    s=0.0
    for mu in range(4):
        for nu in range(mu+1,4):
            c=np.cross(th[mu],th[nu]); s+=c@c
    return s/8.0
# tetrahedron vertices
T=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]],dtype=float)/np.sqrt(3)
print("=== pairwise dots of the tetrahedron ===")
print(np.round(T@T.T,10))
print()
for scale in (0.3,0.1,0.05):
    th=0.5*T*scale/np.linalg.norm(0.5*T)   # equal norms 1/4, normalized to \\|th\\|=scale
    th=th*scale/np.linalg.norm(th)
    print("  \\|th\\|=%.3f : Q_formula=%.12f   (1/24=%.12f)   6-V=%.12e   Q/(6-V)=%.8f"%(
        np.linalg.norm(th),Qf(th),1/24,6-V(th),Qf(th)/(6-V(th))))
print()
print("=== claim: max Q = 1/24 ===")
print("  proof: Q=(1/8) sum_{mu<nu} x_mu x_nu (1-G_mu nu^2), G Gram matrix (PSD, diag 1, rank<=3)")
print("  step 1: sum_{mu<nu} G_mu nu^2 = (1/2)(sum_i lambda_i^2 - 4), rank<=3 => lambda_4=0, sum lambda=4")
print("            => sum lambda_i^2 >= 3*(4/3)^2 = 16/3  => sum G^2 >= (1/2)(16/3-4)=2/3")
print("  step 2: equality iff lambda=(4/3,4/3,4/3,0)  <=> tetrahedron")
print("  step 3: at tetrahedron, x^T N x with N_off=8/9 gives (8/9)(1-sum x^2) <= (8/9)(3/4)=2/3 at x=1/4")
print("            => Q <= (1/8)(1/2)(2/3) = 1/24")
print()
# numeric check of step 1 over random unit-vector quadruples
rng=np.random.default_rng(3)
worst=1e9
for _ in range(20000):
    A=rng.normal(size=(4,3)); A/=np.linalg.norm(A,axis=1,keepdims=True)
    G=A@A.T
    s=np.sum(G**2)-4.0
    s2=0.5*s
    if s2<worst: worst=s2
print("  random test: min sum_{mu<nu} G_mu nu^2 = %.12f   (theory >= 2/3 = %.12f)"%(worst,2/3))
