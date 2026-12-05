import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from itertools import product

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 170.0:
        print(f"TIME GUARD: aborting at {time.time()-t0:.1f}s ({label})")
        raise SystemExit(3)

peak_bytes = 768 * 768 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 114)
print("HARD WALL B PROBE 9: EXACT GAUGE-INVARIANT H_{Q_k}|_{H_inv} SPECTRAL GAP FOR 4D FREE MAXWELL & PROCA (k=1,2,3)")
print("  (Eliminating interior-vertex pure-gauge zero modes via exact discrete gradient projection!)")
print("=" * 114)

def analyze_qk_gauge_inv(LB):
    links = []; lidx = {}
    for x in product(range(LB + 1), repeat=4):
        for mu in range(4):
            if x[mu] < LB:
                lidx[(x, mu)] = len(links); links.append((x, mu))
    nL = len(links)
    # Build EXACT Free Maxwell precision matrix M0 (including ALL 6 plaquettes per link, so diag == 6!)
    seen_p = set(); M0 = np.zeros((nL, nL), dtype=np.float64)
    for (x, mu) in links:
        for nu in range(4):
            if nu == mu: continue
            for sh in (0, -1):
                base = list(x); base[nu] += sh; bt = tuple(base)
                a, b = (mu, nu) if mu < nu else (nu, mu)
                key = (bt, a, b)
                if key in seen_p: continue
                seen_p.add(key)
                p1 = list(bt); p1[a] += 1; p2 = list(bt); p2[b] += 1
                terms = [((bt, a), 1.0), ((tuple(p1), b), 1.0), ((tuple(p2), a), -1.0), ((bt, b), -1.0)]
                it = [(lidx[lk], s) for (lk, s) in terms if lk in lidx]
                for i1, s1 in it:
                    for i2, s2 in it:
                        M0[i1, i2] += s1 * s2
    assert np.allclose(np.diag(M0), 6.0)

    # Interior vertices v in {1, ..., LB-1}^4:
    # A gauge transformation at interior vertex v shifts A_{(v, mu)} += phi_v and A_{(v - e_mu, mu)} -= phi_v!
    int_verts = list(product(range(1, LB), repeat=4))
    nV = len(int_verts)
    G = np.zeros((nL, nV), dtype=np.float64)
    for vi, v in enumerate(int_verts):
        for mu in range(4):
            G[lidx[(v, mu)], vi] = 1.0
            vm = list(v); vm[mu] -= 1
            G[lidx[(tuple(vm), mu)], vi] = -1.0

    # Check M0 @ G == 0 (exact gauge zero modes of Free Maxwell!)
    if nV > 0:
        assert np.max(np.abs(M0 @ G)) < 1e-12, "Gauge modes must be exact kernel of M0!"

    # In Gaussian precision coordinates (A ~ N(0, M^{-1})), a linear observable c^T A is gauge-invariant iff
    #   c^T G = 0!
    # In whitened coordinates w = M^{1/2} A (where H_{1-link} = (1/6) M^{1/2} M^{1/2} = (1/6) M!! Wait: check!
    #   Wait: for 1-link Glauber P_e = I - E_e on Gaussian A ~ N(0, M^{-1}):
    #     E_e(c^T A) leaves all components except e fixed, and replaces A_e by -(1/M_{ee}) sum_{j != e} M_{ej} A_j!
    #     So (I - E_e)(c^T A) = (c_e / M_{ee}) * (M A)_e !
    #     Wait: in inner product <c_1^T A, c_2^T A> = c_1^T M^{-1} c_2, set w = M^{-1/2} c (covariant whitened)!
    #     Then <f, P_e f> = (1/M_{ee}) (c_e)^2 = (1/M_{ee}) (M^{1/2} w)_e^2 !
    #     Summing over all e (with M_{ee} = 6 + m^2):
    #       H_{1-link} in w-coords = (1 / (6 + m^2)) * M !!
    #     AND gauge-invariance c^T G = 0 <=> w^T M^{1/2} G = 0!!
    #     WAIT A SECOND! For m = 0, M^{1/2} G = 0 automatically, and the gauge-invariant subspace {c : c^T G = 0}
    #     is simply the orthogonal complement of im(G) in R^{nL}!
    #     Check: on im(G)^perp, M0 is STRICTLY POSITIVE DEFINITE!
    #     Let Q_inv be an orthonormal basis of ker(G^T) (dimension nL - nV).
    #     On linear gauge-invariant observables c = Q_inv u:
    #       <f, f> = u^T (Q_inv^T M^{-1} Q_inv) u  [for m=0: use pseudoinverse M0^+]
    #       <f, H_{1-link} f> = (1/(6+m^2)) u^T (Q_inv^T Q_inv) u = (1/(6+m^2)) ||u||^2 !!
    #     WAIT A SECOND! CHECK THAT!!
    #       For c = Q_inv u: <c^T A, P_e (c^T A)> = c_e^2 / M_{ee}!!
    #       Wait: check on Q_1 (nV = 0, m = 0)!
    #         <c^T A, H c^T A> = (1/6) ||c||^2, while <c^T A, c^T A> = c^T M0^{-1} c!
    #         So min Rayleigh quotient = (1/6) / lambda_max(M0^{-1}) = lambda_min(M0) / 6!
    #         On Q_1, lambda_min(M0) = 3.0 -> 3/6 = 1/2 = 0.500000 EXACT!!
    #       Now for ANY LB >= 2 on ker(G^T) (physical gauge-invariant linear modes!):
    #         Since M0 maps im(G) -> 0 and im(G)^perp -> im(G)^perp:
    #         lambda_min(H_{1-link}|_{H_inv}) = lambda_min(Q_inv^T M Q_inv) / (6 + m^2) !!
    #         Check for m > 0 too: if c^T G = 0, then in M = M0 + m^2 I, M STILL preserves im(G)^perp!
    #         So (Q_inv^T M^{-1} Q_inv) = (Q_inv^T M Q_inv)^{-1} EXACTLY!!
    #         THEREFORE: g_{1-link}(Q_{LB} | H_inv) = lambda_min(Q_inv^T M0 Q_inv + m^2 I) / (6 + m^2)!!
    if nV > 0:
        U_g, _, _ = np.linalg.svd(G, full_matrices=True)
        Q_inv = U_g[:, nV:]  # orthonormal basis of ker(G^T)
        M_inv = Q_inv.T @ M0 @ Q_inv
    else:
        M_inv = M0
    lmin_fm = float(np.linalg.eigvalsh(M_inv)[0])
    print(f"\n  Q_{LB}: nL={nL}, nV_int={nV}, dim(H_inv_lin)={nL - nV}")
    print(f"    EXACT Free Maxwell lambda_min(M0|_inv) = {lmin_fm:.8f}")
    print(f"    EXACT Free Maxwell g_1link(Q_{LB}|_inv) = {lmin_fm / 6.0:.8f}  (compare unweighted thr = {1.0/(LB+1):.8f})")
    for m in (0.25, 0.37, 0.50, 0.75, 1.00, 1.30, 1.50):
        g_m = (lmin_fm + m * m) / (6.0 + m * m)
        print(f"      m = {m:4.2f} (xi={1/m:4.2f}): g_1link(Q_{LB}|_inv) = {g_m:.6f}  vs unw_thr={1.0/(LB+1):.6f}  diff={g_m - 1.0/(LB+1):+.6f}")

for LB in (1, 2, 3):
    guard(f"q{LB}")
    analyze_qk_gauge_inv(LB)

print(f"\nPROBE 9 DONE in {time.time()-t0:.2f}s")
