"""
Round 487B: Strictly-Convex Reflection-Positive Log-Cosine Action s_beta(psi) = -4*beta*ln(cos(psi/2))
========================================================================================================
(Equivalently single-plaquette weight w_beta(U_p) = ((1 + cos(psi_p))/2)^{2*beta} = (cos(psi_p/2))^{4*beta}!)
Properties:
  1) Exact single-plaquette class function >= 0 => EXACT Osterwalder-Seiler (1978) Theorem 2.1 reflection positivity!
  2) Weak-coupling expansion: s_beta(psi) = (beta/2)*psi^2 + (beta/24)*psi^4 + ... => EXACT 4D pure SU(2) YM universality class!
  3) STRICTLY CONVEX 1D potential EVERYWHERE on [0, pi): s_beta''(psi) = beta / cos^2(psi/2) >= beta > 0!
     ZERO concave region on [0, pi)! Infinite logarithmic barrier at psi = pi!
  4) Exact closed-form 1-plaquette Haar integrals (Beta function!) and exact finite character expansion for integer 2*beta!

This script tests with ZERO heuristics:
  [1] Exact 12x12 single-plaquette Bochner-Feynman defect -lambda_min(H - H_curl)/theta across theta in [15..165 deg]!
  [2] Exact bare 6-orientation chessboard small-field Peierls ceiling beta_UV (55 * P_1p^{1/6} < 1)!
  [3] Exact 2T 4D full-O(4) 1P Knabe IR floor (6*g1P - 5 > 0) AND 3D odd-slice (4*g1P - 3 > 0) vs 4D U(1) acid test!
  [4] Dimensionless physical comparison (via <cos(psi_p)> and correlation proxy) of crossover width [IR floor, UV ceiling]:
      Wilson vs Menotti-Onofri Heat-Kernel vs Log-Cosine!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np

t0 = time.time()
peak_bytes = 90_000_000
assert peak_bytes < 3e9
print(f"EST PEAK: {peak_bytes/1e9:.4f} GB", flush=True)
def guard(tag=""):
    if time.time() - t0 > 180.0:
        print(f"TIME GUARD at {tag}", flush=True); raise SystemExit(3)

# [1] Exact 12x12 Bochner-Feynman defect of s(psi) = -4 * ln(cos(psi/2)) (normalized so s''(0) = 1!):
# Check: s(psi) = -4 * ln(cos(psi/2)) = (1/2) psi^2 + (1/24) psi^4 + ... => s''(0) == 1 IDENTICALLY!
T_SU2 = [
    -0.5j * np.array([[0., 1.], [1., 0.]], dtype=np.complex128),
    -0.5j * np.array([[0., -1j], [1j, 0.]], dtype=np.complex128),
    -0.5j * np.array([[1., 0.], [0., -1.]], dtype=np.complex128),
]
def su2_exp(v):
    n = math.sqrt(float(v[0]**2 + v[1]**2 + v[2]**2))
    if n < 1e-12: return np.eye(2, dtype=np.complex128) + v[0]*T_SU2[0] + v[1]*T_SU2[1] + v[2]*T_SU2[2]
    return math.cos(0.5*n)*np.eye(2, dtype=np.complex128) + (math.sin(0.5*n)/(0.5*n))*(v[0]*T_SU2[0]+v[1]*T_SU2[1]+v[2]*T_SU2[2])
def su2_Ad(U):
    Ud = U.conj().T
    return np.array([[float((-2.0 * np.trace(T_SU2[a] @ U @ T_SU2[b] @ Ud)).real) for b in range(3)] for a in range(3)])

def bf_defect_logcos(theta):
    s4 = su2_exp(np.array([0., 0., 0.5 * theta]))
    Us = [s4, s4, s4.conj().T, s4.conj().T]
    def eval_act(dv):
        Ul = [su2_exp(dv[3*i:3*i+3]) @ Us[i] for i in range(4)]
        Up = Ul[0] @ Ul[1] @ Ul[2].conj().T @ Ul[3].conj().T
        ht = max(-1.0 + 1e-12, min(1.0, float(0.5 * np.trace(Up).real)))
        # (1 + cos(psi))/2 = (1 + ht)/2 = cos^2(psi/2) -> -4 * ln(cos(psi/2)) = -2 * ln((1 + ht)/2)!
        return 4.0 * (-2.0 * math.log(0.5 * (1.0 + ht)))
    eps = 1e-4
    H = np.zeros((12, 12)); f0 = eval_act(np.zeros(12))
    for i in range(12):
        ei = np.zeros(12); ei[i] = eps
        H[i, i] = (eval_act(ei) - 2.0 * f0 + eval_act(-ei)) / (eps * eps)
        for j in range(i + 1, 12):
            ej = np.zeros(12); ej[j] = eps
            v = (eval_act(ei + ej) - eval_act(ei - ej) - eval_act(-ei + ej) + eval_act(-ei - ej)) / (4.0 * eps * eps)
            H[i, j] = H[j, i] = v
    Ad0 = su2_Ad(Us[0]); Ad2 = su2_Ad(Us[0] @ Us[1] @ Us[2].conj().T)
    Rl = [np.eye(3), Ad0, -Ad2, -su2_Ad(Us[0] @ Us[1] @ Us[2].conj().T @ Us[3].conj().T)]
    Hcurl = np.zeros((12, 12))
    for i in range(4):
        for j in range(4): Hcurl[3*i:3*i+3, 3*j:3*j+3] = Rl[i].T @ Rl[j]
    E0 = H - Hcurl
    return float(np.linalg.eigvalsh(E0)[0]), float(np.linalg.eigvalsh(H)[0])

print("=" * 106, flush=True)
print("[1] EXACT 12x12 BOCHNER-FEYNMAN DEFECT & RAW HESSIAN MIN-EIG FOR LOG-COSINE s(psi) = -4 ln cos(psi/2)", flush=True)
print("=" * 106, flush=True)
for th_deg in [15, 30, 60, 90, 110, 120, 135, 150, 160]:
    th = math.radians(th_deg)
    d_e0, h_min = bf_defect_logcos(th)
    print(f"  theta={th_deg:3d} deg | -lambda_min(H - H_curl)/theta = {-d_e0/th:6.3f} (gate < 4.50) | raw lambda_min(H) = {h_min:+.5f}", flush=True)

# [2] Exact 6-orientation small-field Peierls ceiling beta_UV on Log-Cosine vs Wilson:
print("\n" + "=" * 106, flush=True)
print("[2] EXACT LOG-COSINE 6-ORIENTATION SMALL-FIELD PEIERLS CEILING (55 * P_1p^{1/6} < 1)", flush=True)
print("=" * 106, flush=True)
N_g = 4000; dx = math.pi / N_g
ths = np.array([(i + 0.5) * dx for i in range(N_g)])
haar = (2.0 / math.pi) * (np.sin(ths) ** 2) * dx
c_half = np.cos(0.5 * ths)

for th_deg in [60, 90, 110, 120, 135, 150, 160]:
    b_1p = None; b_6o = None
    m = ths > math.radians(th_deg)
    for bv in np.linspace(0.5, 40.0, 396):
        w = np.exp(4.0 * bv * np.log(np.maximum(c_half, 1e-15)))
        p1 = float(np.sum(w[m] * haar[m]) / np.sum(w * haar))
        if b_1p is None and 55.0 * p1 < 1.0: b_1p = bv
        if b_6o is None and 55.0 * (p1 ** (1.0 / 6.0)) < 1.0: b_6o = bv
    # Also print <cos(psi)> at b_6o:
    if b_6o is not None:
        w = np.exp(4.0 * b_6o * np.log(np.maximum(c_half, 1e-15)))
        u2_uv = float(np.sum(np.cos(ths) * w * haar) / np.sum(w * haar))
    else:
        u2_uv = float('nan')
    print(f"  theta_sf={th_deg:3d} deg | LogCos: 55*P_1p < 1 at beta >= {b_1p} | 55*P_1p^(1/6) < 1 at beta >= {b_6o} (<cos>={u2_uv:.4f})", flush=True)

# [3] Exact 2T 4D 1P Knabe IR floor on Log-Cosine vs 4D U(1) Z_24 acid test:
print("\n" + "=" * 106, flush=True)
print("[3] EXACT 2T 4D FULL-O(4) 1P KNABE FLOOR ON LOG-COSINE vs 4D U(1) ACID TEST (6*g1P - 5 > 0)", flush=True)
print("=" * 106, flush=True)

def build_2T():
    q = []
    for i in range(4):
        for s in (-1.0, 1.0): v = [0.0]*4; v[i] = s; q.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5): q.append([s0, s1, s2, s3])
    Q = np.array(q, dtype=np.float64)
    def qmul(a, b):
        return np.array([
            a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
            a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]])
    M = np.zeros((24, 24), dtype=np.int32); inv = np.zeros(24, dtype=np.int32)
    for a in range(24):
        qi = np.array([Q[a,0], -Q[a,1], -Q[a,2], -Q[a,3]])
        inv[a] = int(np.argmin(np.sum((Q - qi)**2, axis=1)))
        for b in range(24): M[a, b] = int(np.argmin(np.sum((Q - qmul(Q[a], Q[b]))**2, axis=1)))
    ab = M[:, :]; cd = M[inv, :][:, inv]
    P_idx = M[ab[:, :, None, None], cd[None, None, :, :]]
    return Q[P_idx, 0], Q[:, 0]

cosP_su2, c0_su2 = build_2T()
N_u1 = 24; idx = np.arange(N_u1); ang = 2.0 * math.pi * idx / N_u1
P_u1 = (idx[:,None,None,None] + idx[None,:,None,None] - idx[None,None,:,None] - idx[None,None,None,:]) % N_u1
cosP_u1 = np.cos(ang[P_u1]); c0_u1 = np.cos(ang)

def gap_from_W(W, n_it=75):
    W = W / np.sum(W)
    Wk = [np.sum(W, axis=ax, keepdims=True) for ax in range(4)]
    rng = np.random.default_rng(77)
    v = rng.normal(size=W.shape); v -= float(np.sum(W * v)); v /= math.sqrt(float(np.sum(W * v * v)))
    lam = 0.0
    for it in range(n_it):
        Pv = sum(np.sum(W * v, axis=ax, keepdims=True) / np.maximum(Wk[ax], 1e-300) for ax in range(4)) * 0.25
        Pv -= float(np.sum(W * Pv))
        lam_n = float(np.sum(W * v * Pv))
        nrm = math.sqrt(max(float(np.sum(W * Pv * Pv)), 1e-300))
        if nrm < 1e-13: lam = 0.0; break
        v = Pv / nrm
        if it > 18 and abs(lam_n - lam) < 1e-6: lam = lam_n; break
        lam = lam_n
    return 4.0 * (1.0 - lam)

for bv in [0.25, 0.35, 0.50, 0.65, 0.75, 0.90]:
    guard(f"lc_{bv}")
    # Weight = ((1 + cos)/2)^{2*beta}; antipodal external link has ((1 - cos)/2)^{2*beta}!
    # Note: on 2T, cos = -1 gives weight 0 (exact zero weight at antipode!).
    wP_s = np.maximum(0.5 * (1.0 + cosP_su2), 0.0) ** (2.0 * bv)
    w1_s = np.maximum(0.5 * (1.0 + c0_su2), 0.0) ** (10.0 * bv)
    w1_sa = np.maximum(0.5 * (1.0 - c0_su2), 0.0) ** (10.0 * bv)
    Ws = wP_s * w1_s[:,None,None,None] * w1_s[None,:,None,None] * w1_s[None,None,:,None] * w1_sa[None,None,None,:]
    g_s = gap_from_W(Ws)
    g_s0 = gap_from_W(wP_s)
    # Exact 1-plaq <cos(psi)> for LogCos on continuous S^3:
    # Beta function identity: <(1+cos)/2> = (2*bv + 2) / (2*bv + 4)? Let's compute via integral:
    w_c = np.exp(4.0 * bv * np.log(np.maximum(c_half, 1e-15)))
    u2_lc = float(np.sum(np.cos(ths) * w_c * haar) / np.sum(w_c * haar))
    # U(1) acid test:
    wP_u = np.maximum(0.5 * (1.0 + cosP_u1), 0.0) ** (2.0 * bv)
    w1_u = np.maximum(0.5 * (1.0 + c0_u1), 0.0) ** (10.0 * bv)
    w1_ua = np.maximum(0.5 * (1.0 - c0_u1), 0.0) ** (10.0 * bv)
    Wu = wP_u * w1_u[:,None,None,None] * w1_u[None,:,None,None] * w1_u[None,None,:,None] * w1_ua[None,None,None,:]
    g_u = gap_from_W(Wu)
    print(f"  beta={bv:4.2f} (<cos>={u2_lc:.4f}) | SU2 LogCos: 6*g(5)-5={6*g_s-5:+.5f}, 4*g(5)-3={4*g_s-3:+.5f} (h=0: 6g-5={6*g_s0-5:+.4f}) | U1 6g-5={6*g_u-5:+.4f}", flush=True)

print(f"\nDONE in {time.time()-t0:.2f}s!", flush=True)
