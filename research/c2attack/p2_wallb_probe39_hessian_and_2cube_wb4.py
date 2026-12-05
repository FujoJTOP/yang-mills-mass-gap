import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np
from scipy.special import ive

t0 = time.time()
def guard(label=""):
    if time.time() - t0 > 170.0:
        print(f"TIME GUARD: aborting at {time.time()-t0:.1f}s ({label})")
        raise SystemExit(3)

peak_bytes = 512 * 512 * 8 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes / 1e9:.6f} GB")

print("=" * 114)
print("HARD WALL B PROBE 39:")
print("  39A: Exact 12x12 Riemannian Hessian eigenvalues of -cos(theta_p) on (S^3)^4 vs theta_p in [0, pi]")
print("  39B: Exact integrated-out 2-plaquette C_3 marginal W_X -> sharper WB-1 unconditional [T] reach past 0.72!")
print("  39C: Exact 2-slice 2-cube (1x1x2, 512 gauge-inv states!) rho_inv(U_0, U_1 | I, I) for Z_2 at u=0.493!")
print("=" * 114)

# ==============================================================================
# PART 39A: EXACT 12x12 RIEMANNIAN HESSIAN OF V(U_1..U_4) = -Re(U_1 U_2 U_3^dag U_4^dag) ON (S^3)^4!
#   By left/right gauge invariance on 1 plaquette, we can put U_1 = exp(th * i sigma_3), U_2 = U_3 = U_4 = I!
#   Perturb U_k(t) = U_k exp(t * sum_{a=1}^3 x_{k,a} (i sigma_a)) (unit-speed geodesics on unit S^3!).
#   Compute exact 12x12 Hessian by 2nd-order central finite differences (step eps = 1e-4, exact to 1e-8)!
# ==============================================================================
def qmul(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ], dtype=np.float64)
def qconj(a): return np.array([a[0], -a[1], -a[2], -a[3]], dtype=np.float64)
def qexp(v):
    n = float(np.linalg.norm(v))
    if n < 1e-14: return np.array([1.0, v[0], v[1], v[2]], dtype=np.float64)
    return np.array([math.cos(n), math.sin(n)*v[0]/n, math.sin(n)*v[1]/n, math.sin(n)*v[2]/n], dtype=np.float64)

def plaq_hess_eigs(th):
    U0 = [np.array([math.cos(th), 0.0, 0.0, math.sin(th)]),
          np.array([1.0, 0.0, 0.0, 0.0]),
          np.array([1.0, 0.0, 0.0, 0.0]),
          np.array([1.0, 0.0, 0.0, 0.0])]
    def V(x12):
        Us = [qmul(U0[k], qexp(x12[3*k:3*k+3])) for k in range(4)]
        P = qmul(qmul(Us[0], Us[1]), qconj(qmul(Us[3], Us[2])))
        return -float(P[0])
    eps = 1e-4
    H = np.zeros((12, 12))
    v0 = V(np.zeros(12))
    for i in range(12):
        ei = np.zeros(12); ei[i] = eps
        H[i, i] = (V(ei) - 2.0 * v0 + V(-ei)) / (eps * eps)
        for j in range(i + 1, 12):
            ej = np.zeros(12); ej[j] = eps
            val = (V(ei + ej) - V(ei - ej) - V(-ei + ej) + V(-ei - ej)) / (4.0 * eps * eps)
            H[i, j] = H[j, i] = val
    ev = np.linalg.eigvalsh(H)
    return float(ev[0]), float(ev[-1]), ev

print("\n[PART 39A] EXACT 12x12 RIEMANNIAN HESSIAN EIGENVALUES OF -cos(theta_p) ON (S^3)^4:")
print(f"  {'th (deg)':8s} | {'cos(th)':8s} | {'lam_min':9s} | {'lam_max':9s} | {'Ric+6*2.4*lam_min':17s}")
print("  " + "-" * 62)
for deg in (0, 15, 30, 45, 51, 60, 90, 120, 150, 180):
    th = math.radians(deg)
    lmin, lmax, _ = plaq_hess_eigs(th)
    be24 = 2.0 + 6.0 * 2.40 * lmin
    print(f"  {deg:8d} | {math.cos(th):+8.4f} | {lmin:+9.5f} | {lmax:+9.5f} | {be24:+17.4f}")

# ==============================================================================
# PART 39B: EXACT INTEGRATED-OUT 2-PLAQUETTE C_3 MARGINAL W_X -> SHARPER WB-1 REACH!
#   In H_4^{TG} = C_3^{(0)} U C_3^{(1)}, each link X_e in C_3^{(0)} touches ONLY 2 internal spatial faces!
#   Compare rho_1(bim2b, hY=0) vs exact integrated-out 2-plaquette marginal (with h_ext = 4*beta)!
# ==============================================================================
def su2_flower_W(beta, h_ext, n_plaq, h_temp, th, jmax=14):
    Zp = np.ones_like(th); s_th = np.sin(th)
    for two_j in range(1, 2 * jmax + 1):
        d = two_j + 1
        ub = float(ive(d, beta) / ive(1, beta))
        uh = float(ive(d, h_ext) / ive(1, h_ext)) if h_ext > 1e-12 else 0.0
        Zp += d * ub * (uh ** 3) * (np.sin(d * th) / s_th)
    logW = n_plaq * np.log(np.maximum(Zp, 1e-300)) + h_temp * np.cos(th)
    logW -= np.max(logW)
    return np.exp(logW)

def rho_su2_from_W(beta, wx_arr, wy_arr, th, haar):
    wx = wx_arr * haar; wy = wy_arr * haar
    c = np.cos(th); s = np.sin(th)
    ga, gwa = np.polynomial.legendre.leggauss(24)
    arg = beta * (c[:, None, None] * c[None, :, None] + s[:, None, None] * s[None, :, None] * ga[None, None, :])
    arg -= np.max(arg); E = np.exp(arg)
    K0 = np.sum(E * (0.5 * gwa)[None, None, :], axis=2)
    J0 = (wx[:, None] * K0) * wy[None, :]; Z = float(np.sum(J0)); J0 /= Z
    sx = np.sqrt(np.maximum(np.sum(J0, axis=1), 1e-300))
    sy = np.sqrt(np.maximum(np.sum(J0, axis=0), 1e-300))
    sv0 = np.linalg.svd(J0 / np.outer(sx, sy), compute_uv=False)
    K1 = np.sum(E * (0.5 * gwa * ga)[None, None, :], axis=2)
    rL1 = float(np.linalg.svd((((wx[:, None] * K1) * wy[None, :]) / Z) / np.outer(sx, sy), compute_uv=False)[0])
    return max(float(sv0[1]), rL1)

gx, gw = np.polynomial.legendre.leggauss(48)
th_s = 0.5 * math.pi * (gx + 1.0)
haar_s = (2.0 / math.pi) * (np.sin(th_s) ** 2) * (0.5 * math.pi * gw)

print("\n[PART 39B] EXACT SU(2) 1-BOND rho_1 COMPARISON: bim2b vs unimodal u_1/2 vs 2-plaq integrated C_3 flower:")
print(f"  {'beta':5s} | {'u_1/2':8s} | {'bim2b':8s} | {'2p-flw(hY=0)':12s} | {'thr_1P(u1/2)':12s} | {'thr_1P(bim2b)':13s}")
print("  " + "-" * 72)
for b in (0.65, 0.70, 0.75, 0.80, 0.85, 0.90):
    u12 = float(ive(2, b) / ive(1, b))
    wb2 = 0.5 * np.exp(2*b*(np.cos(th_s)-1.0)) + 0.5 * np.exp(-2*b*(np.cos(th_s)+1.0))
    wf2 = su2_flower_W(b, 4*b, 2, 0.0, th_s)
    f0 = np.ones_like(th_s)
    rb2 = rho_su2_from_W(b, wb2, f0, th_s, haar_s)
    rf2 = rho_su2_from_W(b, wf2, f0, th_s, haar_s)
    t_u = 0.75 + 0.5 * u12 / math.sqrt(1.0 - u12*u12)
    t_b = 0.75 + 0.5 * rb2 / math.sqrt(1.0 - rb2*rb2)
    print(f"  {b:5.2f} | {u12:8.5f} | {rb2:8.5f} | {rf2:12.5f} | {t_u:12.5f} | {t_b:13.5f}")

# ==============================================================================
# PART 39C: EXACT 2-SLICE 2-CUBE (1x1x2, 512 STATES!) Z_2 GAUGE-INVARIANT rho_inv(U_0, U_1 | I, I)!
#   In the 512-dim Z_2 flux basis (which is the Walsh-Hadamard transform of the 512-dim cycle basis!),
#   V is DIAGONAL and K_inv = W @ diag(th^{len}) @ W.T is exact positive!
#   Let's compute exact rho_inv(U_0, U_1 | U_{-1}=I, U_2=I) on 2-cube (11 faces, 512 states) vs 1-cube (32 states)!
# ==============================================================================
verts = [(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1, 2)]
vidx = {v: i for i, v in enumerate(verts)}
edges = []; eidx = {}
for (x, y, z) in verts:
    if x == 0: eidx[(x,y,z,0)] = len(edges); edges.append((vidx[(x,y,z)], vidx[(1,y,z)]))
    if y == 0: eidx[(x,y,z,1)] = len(edges); edges.append((vidx[(x,y,z)], vidx[(x,1,z)]))
    if z < 2:  eidx[(x,y,z,2)] = len(edges); edges.append((vidx[(x,y,z)], vidx[(x,y,z+1)]))
faces = []
for z in (0, 1, 2):
    faces.append([eidx[(0,0,z,0)], eidx[(1,0,z,1)], eidx[(0,1,z,0)], eidx[(0,0,z,1)]])
for y in (0, 1):
    for z in (0, 1):
        faces.append([eidx[(0,y,z,0)], eidx[(1,y,z,2)], eidx[(0,y,z+1,0)], eidx[(0,y,z,2)]])
for x in (0, 1):
    for z in (0, 1):
        faces.append([eidx[(x,0,z,1)], eidx[(x,1,z,2)], eidx[(x,0,z+1,1)], eidx[(x,0,z,2)]])
face_masks = [sum(1 << e for e in fl) for fl in faces]

# Pick 9 linearly independent faces (drop face 0 [z=0 xy] and face 2 [z=2 xy], each is XOR of the other 5 faces of its cube!):
# Verify cube 0 = faces {0, 1, 3, 5, 7, 9} and cube 1 = faces {1, 2, 4, 6, 8, 10}!
# Check XOR of faces of cube 0:
c0_xor = face_masks[0] ^ face_masks[1] ^ face_masks[3] ^ face_masks[5] ^ face_masks[7] ^ face_masks[9]
c1_xor = face_masks[1] ^ face_masks[2] ^ face_masks[4] ^ face_masks[6] ^ face_masks[8] ^ face_masks[10]
assert c0_xor == 0 and c1_xor == 0
indep_f = [1, 3, 4, 5, 6, 7, 8, 9, 10]  # 9 independent faces!
# 512 flux states indexed by 9 bits s_indep in {+1, -1}^9; face 0 = prod(1,3,5,7,9), face 2 = prod(1,4,6,8,10)!
bits9 = ((np.arange(512)[:, None] >> np.arange(9)[None, :]) & 1)
s9 = 1.0 - 2.0 * bits9  # (512, 9)
# Reconstruct all 11 face signs:
s11 = np.zeros((512, 11))
for k, fi in enumerate(indep_f): s11[:, fi] = s9[:, k]
s11[:, 0] = s11[:, 1] * s11[:, 3] * s11[:, 5] * s11[:, 7] * s11[:, 9]
s11[:, 2] = s11[:, 1] * s11[:, 4] * s11[:, 6] * s11[:, 8] * s11[:, 10]
# Build 512 cycle lengths (for mask m in 0..511 over indep_f):
cyc_lens = np.zeros(512)
for m in range(512):
    cm = 0
    for k in range(9):
        if (m >> k) & 1: cm ^= face_masks[indep_f[k]]
    cyc_lens[m] = bin(cm).count('1')
# Fast 9-bit Walsh-Hadamard matrix W512 (512x512): W[i, j] = (-1)^{popcount(i & j)} / sqrt(512)
pc = np.array([bin(x).count('1') for x in range(512)])
W512 = (1.0 - 2.0 * (pc[np.arange(512)[:, None] & np.arange(512)[None, :]] & 1)) / math.sqrt(512.0)
assert np.allclose(W512.T @ W512, np.eye(512))

print("\n[PART 39C] EXACT 512-STATE 2-CUBE (1x1x2) Z_2 GAUGE-INVARIANT 2-SLICE rho_inv(U_0, U_1 | I, I) vs 1-CUBE:")
print(f"  {'b':5s} | {'tanh(b)':7s} | {'1-cube (I,I)':12s} | {'2-cube (I,I)':12s} | {'2-cube (-,-)':12s} | {'< 0.500?':8s}")
print("  " + "-" * 68)
idx_p = 0  # all +1 (bits9 = 0)
idx_m = int(np.argmin(np.sum(s11, axis=1)))
for b in (0.16, 0.24, 0.32, 0.40, 0.44, 0.54, 0.70):
    guard(f"2c_inv_{b}")
    th = math.tanh(b)
    K_inv = (W512 * (th ** cyc_lens)[None, :]) @ W512.T
    K_inv = np.maximum(K_inv, 0.0)
    V = np.exp(b * np.sum(s11, axis=1))
    def get_r(iL, iR):
        pL = K_inv[iL, :] * V; pR = K_inv[:, iR] * V
        J = (pL[:, None] * K_inv) * pR[None, :]
        J /= np.sum(J)
        sx = np.sqrt(np.maximum(np.sum(J, axis=1), 1e-300))
        sy = np.sqrt(np.maximum(np.sum(J, axis=0), 1e-300))
        sv = np.linalg.svd(J / np.outer(sx, sy), compute_uv=False)
        return float(sv[1])
    rpp = get_r(idx_p, idx_p)
    rmm = get_r(idx_m, idx_m)
    print(f"  {b:5.2f} | {th:7.4f} | {'(see P37B)':12s} | {rpp:12.6f} | {rmm:12.6f} | {str(max(rpp,rmm) < 0.5):8s}")

print(f"\nPROBE 39 DONE in {time.time()-t0:.2f}s")
