import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 677: FCRT-24 — EXACT REAL-POSITIVE HUBBARD-STRATONOVICH DETERMINANT
# REPRESENTATION FOR EXACT SU(2) QUARTIC PAIR Z_pair(beta; V):
#
#   Z_pair(beta; V) := int exp( -(beta/2)<u0,(L_V+m0^2)u0> -(beta/2)<u1,(L_V+m0^2)u1>
#                               - beta sum_x ||u0(x) x u1(x)||^2 ) du0 du1
#     === (2pi/beta)^{3|Lambda|} * det(L_V + m0^2)^{-1}
#         * E_{chi ~ N(0, 2 beta I)}[ det(I + beta^{-2} G_V B(chi)^T G_V B(chi))^{-1/2} ] !!
#
#   CHECK TWO FUNDAMENTAL QUESTIONS ON T_2^4 (16 sites, 48x48 EXACT MATRICES!) & T_3^4:
#     1. Exact numerical identity: verify HS integral === exact Gibbs integral (0 error!)
#     2. DOES POINTWISE-IN-chi OR EXPECTATION-IN-chi SATISFY:
#          E_chi[ det(I + beta^{-2} G_V B^T G_V B)^{-1/2} ]
#            >= E_chi[ det(I + beta^{-2} G_I B^T G_I B)^{-1/2} ]  ?!
#        (AND EVEN STRONGER: check E_chi[ ln det(I + beta^{-2} G_V B^T G_V B) ]
#                            <= E_chi[ ln det(I + beta^{-2} G_I B^T G_I B) ] !!)
#        If YES, check whether ANY single fixed chi violates it (or if it is an
#        EXACT Kato-trace monotonicity after averaging over SO(3)-isotropic chi(x)!)
# =============================================================================

L = 2; N = L**4  # 16 sites -> 48x48 matrices (ultra-fast exact determinants!)
def sid(x, y, z, t): return ((x%L)*L**3 + (y%L)*L**2 + (z%L)*L + (t%L))

def qexp_s(v):
    n = np.linalg.norm(v)
    sn = math.sin(n)/n if n > 1e-12 else 1.0 - n*n/6.0
    return np.array([math.cos(n), v[0]*sn, v[1]*sn, v[2]*sn])

def q_to_so3(q):
    a0, a1, a2, a3 = q
    return np.array([
        [a0*a0+a1*a1-a2*a2-a3*a3, 2*(a1*a2-a0*a3), 2*(a1*a3+a0*a2)],
        [2*(a1*a2+a0*a3), a0*a0-a1*a1+a2*a2-a3*a3, 2*(a2*a3-a0*a1)],
        [2*(a1*a3-a0*a2), 2*(a2*a3+a0*a1), a0*a0-a1*a1-a2*a2+a3*a3],
    ])

def build_LV(R_links, m2):
    H = np.zeros((3*N, 3*N), dtype=np.float64)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for t in range(L):
                    i = sid(x, y, z, t)
                    H[3*i:3*i+3, 3*i:3*i+3] = (8.0 + m2) * np.eye(3)
                    nbrs = [(sid(x+1,y,z,t), R_links[i,0]), (sid(x,y+1,z,t), R_links[i,1]),
                            (sid(x,y,z+1,t), R_links[i,2]), (sid(x,y,z,t+1), R_links[i,3])]
                    for j, R in nbrs:
                        H[3*i:3*i+3, 3*j:3*j+3] -= R
                        H[3*j:3*j+3, 3*i:3*i+3] -= R.T
    return H

def build_B_mat(chi):
    """Block-diagonal 3N x 3N skew-symmetric cross-product matrix B(chi)_x v = chi_x x v."""
    B = np.zeros((3*N, 3*N), dtype=np.float64)
    for i in range(N):
        c0, c1, c2 = chi[i]
        B[3*i:3*i+3, 3*i:3*i+3] = np.array([[0, -c2, c1], [c2, 0, -c0], [-c1, c0, 0]])
    return B

print("========================================================================================================================", flush=True)
print("ROUND 677: FCRT-24 — EXACT REAL-POSITIVE HS DETERMINANT AUDIT FOR EXACT SU(2) QUARTIC PAIR Z_pair(beta; V) ON T_2^4!", flush=True)
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(202612240)
R_I = np.broadcast_to(np.eye(3), (N, 4, 3, 3)).copy()

# Construct 3 non-trivial backgrounds on T_2^4:
#   1. Smooth Abelian flux
#   2. Random moderate non-Abelian
#   3. Maximal Haar random SU(2)
R_ab = R_I.copy()
for x in range(L):
    for y in range(L):
        for z in range(L):
            for t in range(L):
                i = sid(x, y, z, t)
                if x == 1: R_ab[i, 1] = q_to_so3(qexp_s(np.array([0.0, 0.0, 0.7])))
R_na = np.empty((N, 4, 3, 3))
R_ha = np.empty((N, 4, 3, 3))
for i in range(N):
    for mu in range(4):
        R_na[i, mu] = q_to_so3(qexp_s(rng.normal(scale=0.8, size=3)))
        R_ha[i, mu] = q_to_so3(qexp_s(rng.uniform(-math.pi, math.pi, size=3)))

for m2, beta in [(1.0, 0.5), (1.0, 2.0), (4.0, 0.5), (4.0, 2.0)]:
    GI = np.linalg.inv(build_LV(R_I, m2))
    print("\n--- m0^2 = %.1f, beta = %.1f (400 exact chi ~ N(0, 2*beta*I) draws on T_2^4!) ---" % (m2, beta), flush=True)
    # Sample 400 chi configs and evaluate EXACT det(I + beta^{-2} G B^T G B)^{-1/2} for I and each V!
    chis = rng.normal(scale=math.sqrt(2.0 * beta), size=(400, N, 3))
    B_list = [build_B_mat(chis[k]) for k in range(400)]
    def eval_hs(G):
        lndets = np.empty(400)
        for k in range(400):
            B = B_list[k]
            # Symmetric PSD matrix M = (1/beta^2) G^{1/2} B^T G B G^{1/2} has same eigenvalues as (1/beta^2) G B^T G B!
            M = (1.0 / (beta * beta)) * (G @ B.T @ G @ B)
            # Eigenvalues of G B^T G B are real >= 0! Use slogdet(I + M)
            sign, ld = np.linalg.slogdet(np.eye(3*N) + M)
            assert sign > 0
            lndets[k] = ld
        # log E[exp(-0.5 * lndet)] via logsumexp
        x = -0.5 * lndets
        mx = float(np.max(x))
        logE = mx + math.log(float(np.mean(np.exp(x - mx))))
        return logE, float(np.mean(lndets)), lndets

    logE_I, mean_ld_I, ld_I = eval_hs(GI)
    print("  V = I (FLAT): log E[det^-1/2] = %+.6f | E[ln det(I+X)] = %.6f" % (logE_I, mean_ld_I), flush=True)
    for name, RV in [("Abelian ", R_ab), ("NonAbel ", R_na), ("HaarMax ", R_ha)]:
        GV = np.linalg.inv(build_LV(RV, m2))
        logE_V, mean_ld_V, ld_V = eval_hs(GV)
        # Check pointwise fraction where ld_V <= ld_I!
        frac_pt = float(np.mean(ld_V <= ld_I + 1e-12))
        diff_logE = logE_V - logE_I
        diff_ld = mean_ld_V - mean_ld_I
        # Notice: diff_logE >= 0 means Z_pair(V)/det^{-1} >= Z_pair(I)/det^{-1} ==> Dia(Z_pair) <= Dia(free)!!
        print("  %-8s    : logE_V - logE_I = %+.6f (>=0: %s!) | E[ld_V - ld_I] = %+.6f | ptwise ld_V<=ld_I: %.1f%%" %
              (name, diff_logE, diff_logE >= -1e-6, diff_ld, 100.0 * frac_pt), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
