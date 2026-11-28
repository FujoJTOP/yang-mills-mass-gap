import numpy as np
print("EST PEAK: 0.05 GB")
sx=np.array([[0,1],[1,0]],dtype=complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.array([[1,0],[0,-1]])
I2=np.eye(2,dtype=complex)
def U(th):
    # SU(2) element exp(i th.sigma/2)
    n=np.linalg.norm(th)
    if n<1e-14: return I2.copy()
    H=(th[0]*sx+th[1]*sy+th[2]*sz)/n
    return np.cos(n/2)*I2 + 1j*np.sin(n/2)*H
def V(th):   # th shape (4,3) ; V = sum_{mu<nu} (1/2) tr(g_mu g_nu g_mu^-1 g_nu^-1)
    g=[U(th[i]) for i in range(4)]
    tot=0.0
    for mu in range(4):
        for nu in range(mu+1,4):
            M=g[mu]@g[nu]@g[mu].conj().T@g[nu].conj().T
            tot+=0.5*np.trace(M).real
    return tot
print("=== V at th=0 : %.12f  (should be 6 = 6 plaquettes x 1/2 x tr(I)/1... ) ==="%V(np.zeros((4,3))))
print()
# Hessian at th=0 : H_{a,b} = d^2 V / d th_a d th_b , a,b in 1..12 (4 links x 3)
eps=1e-4; n=12
H=np.zeros((n,n)); f0=V(np.zeros((4,3)))
def e(i):
    v=np.zeros(n); v[i]=1.0; return v.reshape(4,3)
for a in range(n):
    for b in range(n):
        app=V(f0*0+eps*(e(a)+e(b)) if False else eps*(e(a)+e(b)))
        apm=V(eps*(e(a)-e(b))); amp=V(eps*(-e(a)+e(b))); amm=V(-eps*(e(a)+e(b)))
        H[a,b]=( app - apm - amp + amm )/(4*eps*eps)
H=0.5*(H+H.T)
w,Vv=np.linalg.eigh(H)
print("=== Hessian eigenvalues of V at the maximum (th=0), 12-dim (4 links x 3) ===")
print(np.round(w,10))
print()
print("  #eigenvalues ~ 0 (flat dirs): %d"%int(np.sum(np.abs(w)<1e-6)))
print("  positive eigenvalues: %s"%np.round(w[w>1e-6],10))
print()
print("=== check the flat directions are the 'pure gauge' ones (all four th equal) ===")
for k in range(12):
    norm=Vv[:,k]
    if np.abs(w[k])<1e-6:
        print("  zero-mode %d : link-components (th1,th2,th3,th4) ="%(k), np.round(norm.reshape(4,3),6))
