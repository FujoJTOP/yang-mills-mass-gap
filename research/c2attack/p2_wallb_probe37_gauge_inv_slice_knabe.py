import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.special import ive
from scipy.sparse.linalg import LinearOperator, eigsh
from itertools import product

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 170.0:
        print(f"TIME GUARD: aborting at {time.time()-t0:.1f}s ({label})")
        raise SystemExit(3)

peak_bytes = 4096 * 64 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 114)
print("HARD WALL B PROBE 37: EXACT k = 2 GAUGE-INVARIANT SLICE-KNABE CRITERION (ZERO SLACK AT FREE MAXWELL!)")
print("  Criterion: sup_{U_{-1}, U_2} rho_inv(U_0, U_1 | U_{-1}, U_2) < 1/2  ==>  gamma(H_slice) > 0  ==>  m_4D > 0!")
print("  (4D Free Maxwell: rho == 1/2 EXACT! 4D Proca: rho = 1/(2 + m^2) < 1/2 for EVERY m > 0!)")
print("=" * 114)

# ==============================================================================
# PART 37A: EXACT 2-SLICE 1P TUBE rho_inv(P_0, P_1 | P_{-1}, P_2): SU(2) vs MATCHED-u U(1)!
#   On a 1P tube of 2 slices (P_0, P_1) with pinned outer slices P_{-1}, P_2 (conjugacy classes th_{-1}, th_2):
#   In temporal gauge with integrated-out temporal links (gauge-invariant!), the joint kernel is:
#     J(P_0, P_1) = K_{4}(P_{-1}, P_0) * V(P_0) * K_{4}(P_0, P_1) * V(P_1) * K_{4}(P_1, P_2),
#   where K_{4}(A, B) = sum_j d_j * u_j(beta)^4 * chi_j(A) chi_j(B)  (exact 4-link plaquette heat kernel!)
#   and V(P) = exp(beta cos th(P))!
#   Notice: for P_{-1} = P_2 = I (flat) vs P_{-1} = P_2 = -I (frustrated!) vs P_{-1} = I, P_2 = -I (opposite!):
#   Compute the EXACT maximal correlation rho_inv(P_0, P_1 | P_{-1}, P_2) across beta in [0.65, 2.40]!
# ==============================================================================
def exact_2sl_1P_rho_su2(beta, th_L, th_R, n_q=48, max_k=16):
    gx, gw = np.polynomial.legendre.leggauss(n_q)
    th = 0.5 * math.pi * (gx + 1.0)
    haar = (2.0 / math.pi) * (np.sin(th) ** 2) * (0.5 * math.pi * gw)
    s_th = np.sin(th)
    # Build K4(i, j) = sum_{k=0}^{max_k} u_k^4 * chi_k(th_i) * chi_k(th_j)
    # Note: Haar weight is ALREADY in sin^2(th), and int chi_k chi_l haar = delta_{kl}!
    # So K4(A, B) = sum_k u_k^4 chi_k(A) chi_k(B) has eigenvalues u_k^4 on L^2(haar)!
    u4 = np.array([float(ive(k + 1, beta) / ive(1, beta)) ** 4 for k in range(max_k + 1)])
    Chi = np.array([np.sin((k + 1) * th) / s_th for k in range(max_k + 1)])  # (max_k+1, n_q)
    def chi_pt(ang):
        if abs(ang) < 1e-12: return np.array([float(k + 1) for k in range(max_k + 1)])
        if abs(ang - math.pi) < 1e-12: return np.array([float((k + 1) if k % 2 == 0 else -(k + 1)) for k in range(max_k + 1)])
        return np.array([math.sin((k + 1) * ang) / math.sin(ang) for k in range(max_k + 1)])
    cL = chi_pt(th_L); cR = chi_pt(th_R)
    wL = (u4 * cL) @ Chi  # K4(P_{-1}, th)
    wR = (u4 * cR) @ Chi  # K4(th, P_2)
    V = np.exp(beta * (np.cos(th) - 1.0))
    K4 = (Chi.T * u4[None, :]) @ Chi
    # Joint matrix J(i, j) = haar[i] * wL[i] * V[i] * K4[i, j] * V[j] * wR[j] * haar[j]
    pL = np.maximum(wL * V, 1e-300) * haar
    pR = np.maximum(wR * V, 1e-300) * haar
    J = (pL[:, None] * K4) * pR[None, :]
    J /= np.sum(J)
    sx = np.sqrt(np.maximum(np.sum(J, axis=1), 1e-300))
    sy = np.sqrt(np.maximum(np.sum(J, axis=0), 1e-300))
    sv = np.linalg.svd(J / np.outer(sx, sy), compute_uv=False)
    assert abs(sv[0] - 1.0) < 1e-8
    return float(sv[1])

print("\n[PART 37A] EXACT 2-SLICE 1P TUBE GAUGE-INVARIANT rho_inv(P_0, P_1 | P_{-1}, P_2) FOR SU(2) (vs 1/2 = 0.5000):")
print(f"  {'beta':5s} | {'(I, I)':9s} | {'(-I, -I)':9s} | {'(I, -I)':9s} | {'(pi/2,pi/2)':11s} | {'<< 0.500?':9s}")
print("  " + "-" * 66)
for b in (0.65, 1.00, 1.50, 2.00, 2.40, 4.00, 8.00):
    r_pp = exact_2sl_1P_rho_su2(b, 0.0, 0.0)
    r_mm = exact_2sl_1P_rho_su2(b, math.pi, math.pi)
    r_pm = exact_2sl_1P_rho_su2(b, 0.0, math.pi)
    r_90 = exact_2sl_1P_rho_su2(b, 0.5*math.pi, 0.5*math.pi)
    print(f"  {b:5.2f} | {r_pp:9.6f} | {r_mm:9.6f} | {r_pm:9.6f} | {r_90:11.6f} | {str(max(r_pp,r_mm,r_pm,r_90) < 0.5):9s}")

# ==============================================================================
# PART 37B: EXACT 4096-STATE Z_2 2-SLICE C_3 TUBE rho(C_3^{(0)}, C_3^{(1)} | C_3^{(-1)}, C_3^{(2)})!
#   Compare FULL temporal-gauge space (4096 states) vs GAUGE-INVARIANT subspace (32 closed-cycle states!)
#   Wait: in Z_2, on a single cube C_3 (12 links, 8 vertices), the gauge group Z_2^8 (with 1 global flip)
#   has 2^7 = 128 elements, so 4096 / 128 = 32 gauge orbits (= 32 closed-cycle / face-flux states!!)!
#   Integrating out the 8 temporal links between slice 0 and slice 1 projects K12 onto the 32-dim gauge-invariant space!
#   In the 32-dim closed-cycle basis |c>, K_{inv} is DIAGONAL with eigenvalue tanh(b)^{|c|} (EXACT!!)!
#   And V(c) = exp(b * sum_{f=1}^6 sigma_f) is DIAGONAL in the 32-dim face-flux basis (the 32 valid 6-face sign
#   assignments with prod_{f=1}^6 sigma_f = +1!!)!
#   OH!! WE CAN COMPUTE THE *EXACT* 32x32 GAUGE-INVARIANT 2-SLICE C_3 CORRELATION FOR *ALL* 32x32 BOUNDARY
#   CONDITIONS (C_3^{(-1)}, C_3^{(2)}) IN 0.01 SECONDS — ZERO APPROXIMATION!!
# ==============================================================================
verts = list(product((0, 1), repeat=3))
edges = []; eidx = {}
for v in verts:
    for d in range(3):
        if v[d] == 0:
            eidx[(v, d)] = len(edges); edges.append((v, d))
faces = []
for fdim in range(3):
    for fval in (0, 1):
        d1, d2 = [d for d in range(3) if d != fdim]
        fl = []
        for s in (0, 1):
            v = [0,0,0]; v[fdim] = fval; v[d2] = s; fl.append(eidx[(tuple(v), d1)])
            v = [0,0,0]; v[fdim] = fval; v[d1] = s; fl.append(eidx[(tuple(v), d2)])
        faces.append(sorted(fl))
face_masks = [sum(1 << e for e in fl) for fl in faces]

# 32 valid face-sign configurations s = (s_0..s_5) in {+1, -1}^6 with prod s_f == +1:
fluxes = []
for m in range(64):
    s = np.array([1.0 - 2.0 * ((m >> f) & 1) for f in range(6)])
    if np.prod(s) > 0:
        fluxes.append(s)
fluxes = np.array(fluxes)  # (32, 6)
assert fluxes.shape == (32, 6)

# 32 closed Z_2 cycles c on the 12 edges of C_3 (generated by faces 0..4):
# For each flux state s (32) and cycle c (32), the character chi_c(s) = prod_{f in filling(c)} s_f!
# Build exact 32x32 orthonormal Walsh-Hadamard transform W_fc between flux basis (32) and cycle basis (32):
cyc_masks = []
W_fc = np.zeros((32, 32))  # W_fc[i_flux, i_cyc] = (1/sqrt(32)) * chi_{cyc}(flux)
for m in range(32):
    cm = 0
    chi = np.ones(32)
    for f in range(5):
        if (m >> f) & 1:
            cm ^= face_masks[f]
            chi *= fluxes[:, f]
    cyc_masks.append(cm)
    W_fc[:, m] = chi / math.sqrt(32.0)
assert np.allclose(W_fc.T @ W_fc, np.eye(32))
cyc_lens = np.array([bin(c).count('1') for c in cyc_masks], dtype=np.float64)

print("\n[PART 37B] EXACT 32x32 GAUGE-INVARIANT 2-SLICE Z_2 C_3 TUBE sup_{s_L, s_R} rho_inv(C_3^{(0)}, C_3^{(1)} | s_L, s_R):")
print("  (4D Z_2 critical point: b_c = 0.4407, tanh(b_c) = 0.4142; compare against k=2 Slice-Knabe threshold 0.5000!)")
print(f"  {'b':5s} | {'tanh(b)':7s} | {'rho_inv(+,+)':12s} | {'rho_inv(-,-)':12s} | {'MAX over ALL 32x32':18s} | {'< 0.500?':8s}")
print("  " + "-" * 78)
for b in (0.16, 0.24, 0.32, 0.40, 0.44, 0.54, 0.70, 1.00):
    th = math.tanh(b)
    # K_inv in flux basis: W_fc @ diag(th^{cyc_lens}) @ W_fc.T  (exact positive kernel!)
    K_inv = (W_fc * (th ** cyc_lens)[None, :]) @ W_fc.T
    assert np.min(K_inv) > -1e-12
    K_inv = np.maximum(K_inv, 0.0)
    V = np.exp(b * np.sum(fluxes, axis=1))
    # Scan ALL 32x32 boundary pairs (s_L, s_R)!
    # Notice: for each (iL, iR), pL = K_inv[iL, :] * V, pR = K_inv[:, iR] * V!
    max_r = 0.0; r_pp = 0.0; r_mm = 0.0
    # Find index of all +1 and all -1 fluxes:
    idx_p = int(np.argmax(np.sum(fluxes, axis=1)))
    idx_m = int(np.argmin(np.sum(fluxes, axis=1)))
    for iL in range(32):
        pL = K_inv[iL, :] * V
        for iR in range(iL, 32):
            pR = K_inv[:, iR] * V
            J = (pL[:, None] * K_inv) * pR[None, :]
            J /= np.sum(J)
            sx = np.sqrt(np.maximum(np.sum(J, axis=1), 1e-300))
            sy = np.sqrt(np.maximum(np.sum(J, axis=0), 1e-300))
            sv = np.linalg.svd(J / np.outer(sx, sy), compute_uv=False)
            r = float(sv[1])
            if r > max_r: max_r = r
            if iL == idx_p and iR == idx_p: r_pp = r
            if iL == idx_m and iR == idx_m: r_mm = r
    print(f"  {b:5.2f} | {th:7.4f} | {r_pp:12.6f} | {r_mm:12.6f} | {max_r:18.6f} | {str(max_r < 0.5):8s}")

print(f"\nPROBE 37 DONE in {time.time()-t0:.2f}s")
