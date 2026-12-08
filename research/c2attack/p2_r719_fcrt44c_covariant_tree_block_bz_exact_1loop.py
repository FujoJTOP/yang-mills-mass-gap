import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 50_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 719: FCRT-44c [T] — 100% GAUGE-COVARIANT 15-EDGE BLOCK-TREE PROJECTOR
#   Q_V^dag Q_V IN EXACT L = INFINITY BLOCH MOMENTUM SPACE ON CONST NON-ABELIAN V(c)!
#
#   Work directly in the 16-site 2^4-block Bloch basis d in {0,1}^4 (48x48 scalar, 96x96 spin-1)
#   at coarse momentum p in [-pi/2, pi/2]^4:
#     1) Pure Abelian check (V_0 = exp(ic s3), V_1 = exp(ic s3), P_01 === I):
#        Verify exact gauge covariance: ln det(c) - ln det(0) === 0.000000e+00 (ZERO O(c^2) artifact!)
#     2) Pure Non-Abelian commutator background V(c) = (exp(ic s1), exp(ic s2), I, I):
#        Compute EXACT L = infinity 2^4-block 1-loop anti-screening step dBeta_2pol(c) & dBeta_NOGH(c)
#        for c in [0.05 .. 0.90] (including zero-tachyon radius c_max where lam_min_sp1 > 0)!
# =============================================================================

print("========================================================================================================================", flush=True)
print("ROUND 719: FCRT-44c [T] -- 100% GAUGE-COVARIANT 15-EDGE BLOCK-TREE L = INF BLOCH SPECTRUM ON V(c)!", flush=True)
print("========================================================================================================================", flush=True)

def rot_x(a):
    c, s = math.cos(a), math.sin(a)
    return np.array([[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]])
def rot_y(a):
    c, s = math.cos(a), math.sin(a)
    return np.array([[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]])
def rot_z(a):
    c, s = math.cos(a), math.sin(a)
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])

SITES = [(d0, d1, d2, d3) for d0 in (0,1) for d1 in (0,1) for d2 in (0,1) for d3 in (0,1)]
SITE_IDX = {s: i for i, s in enumerate(SITES)}

def build_covariant_bloch_ops(p4, R0, R1, F01, m_blk2=8.0):
    """Exact 48x48 scalar H_sc(p4) = L_V(p4) + m_blk2 * Q_V^dag Q_V and 96x96 spin-1 H_01(p4) in 16-site Bloch basis!"""
    Rs = [R0, R1, np.eye(3), np.eye(3)]
    H_sc = np.zeros((48, 48), dtype=np.complex128)
    # 1) Exact covariant Laplacian L_V in Bloch basis:
    #    (L_V phi)(d) = sum_{mu=0}^3 [ 2 phi(d) - R_mu phi(d + e_mu) - R_mu^T phi(d - e_mu) ]
    #    where stepping outside {0,1}^4 picks up Bloch phase exp(+/- 2 i p_mu)!
    for i, d in enumerate(SITES):
        H_sc[3*i:3*i+3, 3*i:3*i+3] += 8.0 * np.eye(3)
        for mu in range(4):
            # Forward step d + e_mu:
            dp = list(d); phase_f = 1.0
            if dp[mu] == 0: dp[mu] = 1
            else:           dp[mu] = 0; phase_f = np.exp(2j * p4[mu])
            jf = SITE_IDX[tuple(dp)]
            H_sc[3*i:3*i+3, 3*jf:3*jf+3] -= phase_f * Rs[mu]
            # Backward step d - e_mu:
            dm = list(d); phase_b = 1.0
            if dm[mu] == 1: dm[mu] = 0
            else:           dm[mu] = 1; phase_b = np.exp(-2j * p4[mu])
            jb = SITE_IDX[tuple(dm)]
            H_sc[3*i:3*i+3, 3*jb:3*jb+3] -= phase_b * Rs[mu].T

    # 2) Exact 100% GAUGE-COVARIANT 15-edge maximal-tree projector Q_V^dag Q_V!
    #    Tree transport from root (0,0,0,0) to d = (d0, d1, d2, d3): Gamma(d) = R_0^{d0} R_1^{d1}!
    #    (Action of Q_V: average Gamma(d) phi(d) over d in {0,1}^4 => Q_V = (1/4) [Gamma(d_0), ..., Gamma(d_15)]!)
    Q = np.zeros((3, 48), dtype=np.complex128)
    for i, (d0, d1, d2, d3) in enumerate(SITES):
        G = np.eye(3)
        if d0 == 1: G = G @ R0
        if d1 == 1: G = G @ R1
        Q[:, 3*i:3*i+3] = 0.25 * G
    H_sc += m_blk2 * (Q.conj().T @ Q)

    # 3) Spin-1 96x96 (mu=0, 1) block with exact Zeeman coupling 2*[F01]_x!
    Fx = np.array([[0.0, -F01[2], F01[1]], [F01[2], 0.0, -F01[0]], [-F01[1], F01[0], 0.0]], dtype=np.complex128)
    H_01 = np.zeros((96, 96), dtype=np.complex128)
    H_01[:48, :48] = H_sc; H_01[48:, 48:] = H_sc
    Z48 = np.kron(np.eye(16), 2.0 * Fx)
    H_01[:48, 48:] = Z48; H_01[48:, :48] = -Z48
    return H_sc, H_01

pts1 = (np.arange(4) + 0.5) * (math.pi / 4.0) - 0.5 * math.pi
bz_pts = np.array([[p0, p1, p2, p3] for p0 in pts1 for p1 in pts1 for p2 in pts1 for p3 in pts1])

# Check flat vacuum c = 0 vs PURE ABELIAN CONSTANT GAUGE V_0 = V_1 = exp(i*0.6*s3) (ZERO CURVATURE!)
ld_sc0 = 0.0; ld_010 = 0.0; ld_ab = 0.0
Rz = rot_z(1.2)
for p4 in bz_pts:
    Hs0, H01_0 = build_covariant_bloch_ops(p4, np.eye(3), np.eye(3), np.zeros(3))
    HsA, _     = build_covariant_bloch_ops(p4, Rz, Rz, np.zeros(3))
    ld_sc0 += float(np.sum(np.log(np.linalg.eigvalsh(Hs0))))
    ld_010 += float(np.sum(np.log(np.linalg.eigvalsh(H01_0))))
    ld_ab  += float(np.sum(np.log(np.linalg.eigvalsh(HsA))))
ld_sc0 /= len(bz_pts); ld_010 /= len(bz_pts); ld_ab /= len(bz_pts)
print("  GAUGE COVARIANCE CHECK (Pure Abelian flat V_0=V_1=exp(0.6 i s3)): |ln det(Ab) - ln det(0)| = %.3e (MUST BE ~1e-13!)" % (
    abs(ld_ab - ld_sc0)), flush=True)

print("\n  Exact L = inf COVARIANT 15-edge tree 2^4-block Balaban UV shell (m_0^2 === 0, m_blk^2 = 8.0):")
print("  %6s | %6s | %10s | %10s | %12s | %12s | %12s" % (
    "c_amp", "th_01", "lam_min_sc", "lam_min_sp1", "dBeta_2pol", "dBeta_NOGH", "Cont 1-loop"), flush=True)

def qm(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ])

cont_1loop_geo = 2.0 * 11.0 / (12.0 * math.pi**2) * math.log(2.0) # 0.12875 in (beta/2)*th^2 units

for c_amp in [0.05, 0.15, 0.30, 0.50, 0.70, 0.85, 1.00]:
    guard()
    cc, sc = math.cos(c_amp), math.sin(c_amp)
    V0 = np.array([cc, sc, 0.0, 0.0]); V1 = np.array([cc, 0.0, sc, 0.0])
    P01 = qm(qm(V0, V1), qm(np.array([cc, -sc, 0.0, 0.0]), np.array([cc, 0.0, -sc, 0.0])))
    th01 = math.acos(max(-1.0, min(1.0, float(P01[0]))))
    nv = P01[1:]; nn = float(np.linalg.norm(nv))
    F01 = (th01 / nn) * nv if nn > 1e-12 else np.zeros(3)
    R0 = rot_x(2.0 * c_amp); R1 = rot_y(2.0 * c_amp)
    lmin_sc = 1e9; lmin_01 = 1e9; ld_sc = 0.0; ld_01 = 0.0; n_neg = 0
    for p4 in bz_pts:
        H_sc, H_01 = build_covariant_bloch_ops(p4, R0, R1, F01, m_blk2=8.0)
        es = np.linalg.eigvalsh(H_sc); ev = np.linalg.eigvalsh(H_01)
        if es[0] < lmin_sc: lmin_sc = float(es[0])
        if ev[0] < lmin_01: lmin_01 = float(ev[0])
        if ev[0] <= 0.0: n_neg += 1
        ld_sc += float(np.sum(np.log(es)))
        if ev[0] > 0.0: ld_01 += float(np.sum(np.log(ev)))
    ld_sc /= len(bz_pts); ld_01 /= len(bz_pts)
    S_blk = 8.0 * th01 * th01
    if n_neg == 0:
        dB_2pol = -0.5 * (ld_01 - ld_010) / S_blk
        dB_nogh = -0.5 * ((ld_01 - ld_010) + 2.0 * (ld_sc - ld_sc0)) / S_blk
        print("  %6.2f | %6.4f | %+10.5f | %+10.5f | %+12.5f | %+12.5f | %12.5f" % (
            c_amp, th01, lmin_sc, lmin_01, dB_2pol, dB_nogh, cont_1loop_geo), flush=True)
    else:
        print("  %6.2f | %6.4f | %+10.5f | %+10.5f |  TACHYON (%3d/256 BZ pts < 0!)" % (
            c_amp, th01, lmin_sc, lmin_01, n_neg), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
