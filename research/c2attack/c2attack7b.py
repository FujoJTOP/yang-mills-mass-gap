# C2ATTACK-7b: large-L scaling of C(L) and shape of V1(theta)
import numpy as np
import time

t0 = time.time()
print("EST PEAK: < 0.3 GB")
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.1f s" % (time.time()-t0))
        raise SystemExit(3)

def C_of_L(L):
    # C(L) = 3 sum_{k != 0} [2 cos k1 / Q - 4 sin^2 k1 / Q^2], Q = 8 - 2 sum_mu cos k_mu
    n = np.arange(L)
    k = 2*np.pi*n/L
    c1 = np.cos(k); s1 = np.sin(k)          # along axis 0
    csum = c1[:,None,None,None] + c1[None,:,None,None] + c1[None,None,:,None] + c1[None,None,None,:]
    Q = 8.0 - 2.0*csum
    tot = 0.0
    for i in range(L):
        Qi = Q[i]
        mask = Qi > 0          # exclude k=0
        # k=0 corresponds to i=j=l=m=0; Qi=0 only there
        tot += 3.0*np.sum((2.0*c1[i] - 4.0*s1[i]**2/Qi[mask])/Qi[mask])
        guard()
    return tot

print("\n=== C(L)/L^2 for large L ===")
vals = []
for L in [8,10,12,16,20,24,28,32,40,48,56,64]:
    c = C_of_L(L)
    vals.append((L, c, c/L**2))
    print("  L=%3d  C=%16.8f   C/L^2=%14.10f" % (L, c, c/L**2))

print("\n=== fit C/L^2 = a + b/L + c/L^2 (least squares, L>=16) ===")
A = np.array([[1.0, 1.0/L, 1.0/L**2] for L,_,_ in vals if L >= 16])
y = np.array([c/L**2 for L,_,c2 in [(L,c,c2) for L,c,c2 in vals] if L >= 16])
# careful: re-extract
y = np.array([c2 for L,c,c2 in vals if L >= 16])
coef, res, rank, sv = np.linalg.lstsq(A, y, rcond=None)
print("  a=%.10f  b=%.4f  c=%.4f" % tuple(coef))

print("\n=== V1(theta) scan, theta along one direction ===")
def V1(L, th):
    n = np.arange(L); k = 2*np.pi*n/L
    kk = np.stack(np.meshgrid(k,k,k,k, indexing='ij'), axis=-1).reshape(-1,4)
    Q0 = 4*np.sum(np.sin(kk/2)**2, axis=1)
    q = 4*np.sum(np.sin((kk+np.array(th))/2)**2, axis=1)
    m = np.linalg.norm(kk,axis=1) > 1e-12
    return 3.0*np.sum(np.log(q[m]/Q0[m]))

for L in [4,8,16]:
    print("  L=%d" % L)
    for th in [0.02,0.05,0.1,0.2,0.4,0.6,0.8,1.0,1.4,1.8,2.2,2.6,3.0]:
        v = V1(L, [th,0,0,0])
        print("    theta=%4.2f  V1=%+14.8f   V1/theta^2=%+12.6f" % (th, v, v/th**2))
        guard()

print("\nelapsed %.1f s" % (time.time()-t0))
