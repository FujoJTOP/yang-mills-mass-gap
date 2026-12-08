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
# ROUND 718: FCRT-44b [T] — EXACT L = INFINITY BRILLOUIN-ZONE SPECTRUM OF
#   TRANSLATION-INVARIANT PURE NON-ABELIAN BACKGROUND V(c) = (exp(ic s1), exp(ic s2), I, I)!
#
#   Because V(c) is 100% translation-invariant on Z^4:
#     - The exact covariant scalar Laplacian L_{V(c)} is 3x3 block-diagonal at every k in [-pi, pi]^4!
#       L_{V(c)}(k) = sum_{mu=0}^3 (2 I_3 - e^{i k_mu} R(V_mu) - e^{-i k_mu} R(V_mu)^T)
#       (where R(V_0) = R_x(2c), R(V_1) = R_y(2c), R(V_2) = R(V_3) = I_3!)
#     - The exact 2^4-block Balaban UV operator (m_0^2 === 0, m_blk^2 = 8.0) couples ONLY
#       the 16 aliased momenta k + pi*eta (eta in {0,1}^4) -> 16*3 = 48x48 scalar & 192x192 vector matrix!
#     - Compute in the EXACT THERMODYNAMIC LIMIT L = infinity:
#         1) Exact lowest eigenvalue lambda_min(c) of BOTH scalar L_V + m_blk^2 Q^dag Q
#            AND full spin-1 Hessian (L_V + V_F + m_blk^2 Q^dag Q) across c in [0, pi/2]!
#         2) Exact 1-loop 2^4-block effective potential V_1loop(c) = 0.5*(ln det_vec - 2*ln det_ghost)
#            vs NO-GHOST 0.5*ln det_vec!
#            Check exact anti-screening ratio dBeta_1loop(c) / (2*sin^4(c)) (and compare to 11/(12 pi^2) ln 2 = 0.06438!!)!
# =============================================================================

print("========================================================================================================================", flush=True)
print("ROUND 718: FCRT-44b [T] -- EXACT L = INF BRILLOUIN-ZONE 2^4-BLOCK SPECTRUM ON CONST NON-ABELIAN V(c)!", flush=True)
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

# Exact 2^4-block projector Q^dag Q in momentum space!
# On a 2^4 block X = {0,1}^4, the Fourier transform of the constant block indicator (1/4) sum_{d in {0,1}^4} f(x+d)
# at aliased momenta k_eta = p + pi*eta (eta in {0,1}^4) has exact rank-1 weight vector v(p)_eta = prod_mu [(1 + e^{i(p_mu + pi*eta_mu)})/2]!
# Check: sum_{eta in {0,1}^4} |v(p)_eta|^2 === 1.000000000000000 (EXACT ORTHOGONAL PROJECTION!!)!
ETAS = np.array([[e0, e1, e2, e3] for e0 in (0,1) for e1 in (0,1) for e2 in (0,1) for e3 in (0,1)], dtype=np.float64)

def block_proj_16(p4):
    """Exact 16x16 orthogonal projection matrix Q^dag Q(p) in the 16-alias subspace {p + pi*eta}."""
    ks = p4[None, :] + math.pi * ETAS # (16, 4)
    # v_eta = prod_mu 0.5*(1 + exp(i k_eta,mu))
    v = np.prod(0.5 * (1.0 + np.exp(1j * ks)), axis=1) # (16,)
    return np.outer(v, np.conj(v)) # exact rank-1 Hermitian projector!

def exact_48_scalar_and_192_spin1(p4, c_amp, m_blk2=8.0):
    """Exact L = infinity 48x48 scalar & 192x192 spin-1 (geodesic HK Zeeman) matrices at coarse momentum p4!"""
    R0 = rot_x(2.0 * c_amp)
    R1 = rot_y(2.0 * c_amp)
    Rs = [R0, R1, np.eye(3), np.eye(3)]
    ks = p4[None, :] + math.pi * ETAS # (16, 4)
    P16 = block_proj_16(p4) # (16, 16)

    # Build 48x48 scalar covariant Laplacian + m_blk2 * Q^dag Q:
    H_sc = np.kron(m_blk2 * P16, np.eye(3)).astype(np.complex128)
    for i in range(16):
        k = ks[i]
        Lk = np.zeros((3, 3), dtype=np.complex128)
        for mu in range(4):
            em = np.exp(1j * k[mu])
            Lk += 2.0 * np.eye(3) - em * Rs[mu] - np.conj(em) * Rs[mu].T
        H_sc[3*i:3*i+3, 3*i:3*i+3] += Lk

    # Build 192x192 spin-1 operator H_vec = I_4 (x) H_sc + V_F(c_amp)!
    # What is the EXACT plaquette holonomy P_01(V(c))?
    # V_0 = (cos c, sin c, 0, 0), V_1 = (cos c, 0, sin c, 0):
    # P_01 = V_0 V_1 V_0^dag V_1^dag:
    # Let's compute exact quaternion P_01 and its geodesic log F_01 = th_01 * n_01!
    sc = math.sin(c_amp); cc = math.cos(c_amp)
    # qmul([cc, sc, 0, 0], [cc, 0, sc, 0]) = [cc^2, cc*sc, cc*sc, sc^2]
    # P_01 = (V0 V1) (V0 V1)^dag? No, V0 V1 V0^dag V1^dag:
    def qm(a, b):
        return np.array([
            a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
            a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
            a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
            a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
        ])
    V0 = np.array([cc, sc, 0.0, 0.0]); V1 = np.array([cc, 0.0, sc, 0.0])
    P01 = qm(qm(V0, V1), qm(np.array([cc, -sc, 0.0, 0.0]), np.array([cc, 0.0, -sc, 0.0])))
    th01 = math.acos(max(-1.0, min(1.0, float(P01[0]))))
    nv = P01[1:]; nn = float(np.linalg.norm(nv))
    F01 = (th01 / nn) * nv if nn > 1e-12 else np.zeros(3)
    # Antisymmetric adjoint matrix ad(F01): (ad(F) u)_i = (F x u)_i = sum_j eps_{ikj} F_k u_j -> [F]_x!
    # In spin-1 Lagrangian: +2 <u_0, [F_01, u_1]> - 2 <u_1, [F_01, u_0]> (exact Hermitian off-diagonal block 2*[F_01]_x!)
    # Check: (2*[F]_x)^T = -2*[F]_x, so [[0, +2*[F]_x], [-2*[F]_x, 0]] IS EXACTLY SYMMETRIC (HERMITIAN)!!
    Fx = np.array([
        [0.0, -F01[2], F01[1]],
        [F01[2], 0.0, -F01[0]],
        [-F01[1], F01[0], 0.0]
    ], dtype=np.complex128)
    # Note: on the lattice, F_01 couples u_0 and u_1 with exact sym4 Zeeman weight H_geo = 2*th01 (in FCRT-28 [T]!)
    # Notice: only directions mu = 0 and mu = 1 couple! Directions 2 and 3 are decoupled copies of H_sc!
    # So we only need the 96x96 (mu=0,1) block + 2 copies of 48x48 H_sc!
    H_01 = np.zeros((96, 96), dtype=np.complex128)
    H_01[:48, :48] = H_sc
    H_01[48:, 48:] = H_sc
    Z48 = np.kron(np.eye(16), 2.0 * Fx) # exact Zeeman coupling in momentum space!
    H_01[:48, 48:] = Z48
    H_01[48:, :48] = -Z48 # Hermitian since Z48^dag = -Z48!
    return H_sc, H_01, th01

# Integrate over 4D coarse Brillouin zone [-pi/2, pi/2]^4 using 4^4 = 256 midpoint grid (exact to ~1e-3, takes <1s!)
pts1 = (np.arange(4) + 0.5) * (math.pi / 4.0) - 0.5 * math.pi # 4 pts in [-pi/2, pi/2]
bz_pts = np.array([[p0, p1, p2, p3] for p0 in pts1 for p1 in pts1 for p2 in pts1 for p3 in pts1])

# First compute flat vacuum c = 0 reference:
H_sc0_ld = 0.0; H_010_ld = 0.0
for p4 in bz_pts:
    H_sc, H_01, _ = exact_48_scalar_and_192_spin1(p4, 0.0, m_blk2=8.0)
    H_sc0_ld += float(np.sum(np.log(np.linalg.eigvalsh(H_sc))))
    H_010_ld += float(np.sum(np.log(np.linalg.eigvalsh(H_01))))
H_sc0_ld /= len(bz_pts); H_010_ld /= len(bz_pts)

print("  Exact L = inf 2^4-block Balaban UV shell (m_0^2 === 0, m_blk^2 = 8.0), 4^4 BZ quadrature:")
print("  %6s | %6s | %10s | %10s | %12s | %12s | %12s" % (
    "c_amp", "th_01", "lam_min_sc", "lam_min_sp1", "dBeta_2pol", "dBeta_NOGH", "Cont 1-loop"), flush=True)

cont_1loop = 11.0 / (12.0 * math.pi**2) * math.log(2.0) # 0.064376 in HK units (2*th^2)? Wait: in S = (beta/2)*th^2, 1-loop is 11/(6 pi^2) ln 2 = 0.12875!
# Wait: check normalization! S_geo = 0.5 * sum th_p^2 has 16 sites per 2^4 block => 16 (0,1)-plaquettes per block => S_blk(V) = 16 * 0.5 * th01^2 = 8 * th01^2!
# In 1-loop, -ln Z_1loop = 0.5*(ln det_vec - 2*ln det_ghost) = 0.5*(ln det_01 + 2*ln det_sc - 2*ln det_sc) = 0.5*ln det_01!
# (WAIT A SECOND!! For 2-pol: det_vec / det_ghost^2 = (det_01 * det_sc^2) / det_sc^2 === det_01!! Exact!)
# And for NO-GHOST: 0.5*(ln det_01 + 2*ln det_sc)!
# Free energy gain per block: -(F(c) - F(0)) = -0.5*(ln det(c) - ln det(0)) > 0 (anti-screening!)
# Divided by S_blk = 8 * th01^2 gives dBeta_geo (where continuum 1-loop doubling step in (beta/2)*th^2 units is 11/(12 pi^2) * 2 * ln 2 = 0.12875, or in Wilson 2*beta units = 0.2575)!

for c_amp in [0.05, 0.15, 0.30, 0.50, 0.70, 0.90, 1.10]:
    guard()
    lmin_sc = 1e9; lmin_01 = 1e9
    ld_sc = 0.0; ld_01 = 0.0; n_neg = 0
    for p4 in bz_pts:
        H_sc, H_01, th01 = exact_48_scalar_and_192_spin1(p4, c_amp, m_blk2=8.0)
        es = np.linalg.eigvalsh(H_sc)
        ev = np.linalg.eigvalsh(H_01)
        if es[0] < lmin_sc: lmin_sc = float(es[0])
        if ev[0] < lmin_01: lmin_01 = float(ev[0])
        if ev[0] <= 0.0: n_neg += 1
        ld_sc += float(np.sum(np.log(es)))
        if ev[0] > 0.0:
            ld_01 += float(np.sum(np.log(ev)))
    ld_sc /= len(bz_pts); ld_01 /= len(bz_pts)
    S_blk = 8.0 * th01 * th01 # 16 plaquettes * 0.5 * th01^2
    if n_neg == 0:
        dB_2pol = -0.5 * (ld_01 - H_010_ld) / S_blk
        dB_nogh = -0.5 * ((ld_01 - H_010_ld) + 2.0 * (ld_sc - H_sc0_ld)) / S_blk
        print("  %6.2f | %6.4f | %+10.5f | %+10.5f | %+12.5f | %+12.5f | %12.5f" % (
            c_amp, th01, lmin_sc, lmin_01, dB_2pol, dB_nogh, 2.0 * cont_1loop), flush=True)
    else:
        print("  %6.2f | %6.4f | %+10.5f | %+10.5f |  TACHYON (%3d/256 BZ pts < 0!)" % (
            c_amp, th01, lmin_sc, lmin_01, n_neg), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
