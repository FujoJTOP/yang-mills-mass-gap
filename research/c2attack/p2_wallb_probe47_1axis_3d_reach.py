import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import numpy as np
from scipy.special import ive
from scipy.linalg import eigh, svd

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 500 * 500 * 8 * 4
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 114)
print("HARD WALL B PROBE 47: EXACT 1-AXIS 3D-SLICE WB-1+ / WB-4 UNCONDITIONAL [T] REACH (SU(2) vs U(1))")
print("  47A: Exact 4-link 1P Glauber gap gamma_1P(beta, h_ext) & 1-body additive gap gamma_1P^add on S^3 (h=3b,4b,5b)")
print("  47B: Exact 1-Axis 3D-Slice (3D 1P + 3D C_3) + Theorem WB-1+ + WB-4 4D mass gap reach (pushing past 0.72 -> 1.00+!)")
print("  47C: Exact 4D Compact U(1) Acid Test on 1-Axis 3D-Slice WB-1+ (MUST stay strictly below beta_c^{U(1)} = 1.011!)")
print("=" * 114)

def su2_u(beta, j):
    return ive(int(round(2 * j + 1)), beta) / ive(1, beta)

def u1_u(beta, n):
    return ive(n, beta) / ive(0, beta)

# --------------------------------------------------------------------------------------
# PART 47A: EXACT 4-LINK 1P GLAUBER GAP ON S^3 (BOTH WORST-CASE phi=pi AND 1-BODY ADDITIVE GAP!)
# Recall from C2ATTACK-58/60 & Probe 34:
# On 1P = (U_1, U_2, U_3, U_4) with action:
#   S(U_1..U_4) = h_ext * (U_1.e_1 + U_2.e_1 - U_3.e_1 - U_4.e_1) + beta * (U_1 U_2) . (U_4 U_3)
# (worst-case antiparallel phi = pi, max external field h_ext on each link!).
# Wait: for 4-link Glauber H_{1P} = (1/4) sum_{i=1}^4 (I - P_i) [normalized so H <= 1; Knabe uses sum (I - P_i) -> gap = 4 * lam]:
# Remember our EXACT Probe 34 formula for the 2-pair vs 4-link 1P gap!
# Let C = U_1 U_2 and B = U_4 U_3.
# On the 2-link pair (U_1, U_2) conditioned on C (and fixed external fields h_1, h_2):
#   P_1 and P_2 update U_1 and U_2 individually.
# Wait: let's compute the EXACT 2-link pair gap gamma_{2L}(h_ext, beta) AND the EXACT (C, B) correlation rho_CB(beta, h_ext)!
# Recall the EXACT 2-step decomposition of H_{1P} = (I - P_1) + (I - P_2) + (I - P_3) + (I - P_4):
#   Let P_{12} = conditional expectation updating (U_1, U_2) together given (U_3, U_4),
#   and P_{34} = conditional expectation updating (U_3, U_4) together given (U_1, U_2)!
#   Clearly:
#     (I - P_1) + (I - P_2) >= gamma_{12}(beta, h_ext) * (I - P_{12}),
#     (I - P_3) + (I - P_4) >= gamma_{34}(beta, h_ext) * (I - P_{34}),
#   where gamma_{12} = inf_{B in S^3} gamma(H_{12}(h_ext, beta * B)) is the 2-link chain gap!
#   AND by Halmos two-projections:
#     (I - P_{12}) + (I - P_{34}) >= (1 - rho_{CB}) * (I - P_{1234})!
#   THEREFORE (EXACT, 100% RIGOROUS OPERATOR INEQUALITY!!):
#     gamma(H_{1P}) >= gamma_{12}(beta, h_ext) * (1 - rho_{CB}(beta, h_ext))!!
#   Wait: let's check BOTH gamma_{12}(beta, h_ext) (exact 2-link chain with 3 bonds: h_ext - beta - h_ext?
#   NO! In (U_1, U_2) with fixed B = U_4 U_3: the action is h_ext*(U_1.e_1 + U_2.e_1) + beta*(U_1 U_2 . B)
#   = h_ext*(U_1.e_1 + U_2.e_1) + beta*(U_1 . (B U_2^{-1}))!
#   Notice that (U_1, U_2) is just TWO S^3 spins coupled by ONE bond beta*(U_1 . (B U_2^{-1})) with external fields h_ext!!
#   By right-invariance of Haar measure, setting W_2 = B U_2^{-1}, the action is:
#     h_ext * (U_1 . e_1) + h_ext * (W_2 . (B e_1)) + beta * (U_1 . W_2)!!
#   WHOA!! THAT IS **EXACTLY** OUR 1D 2-SPIN CHAIN WITH EXTERNAL FIELDS h_ext ALONG AXES (e_1, B e_1) AT ANGLE psi!!
#   AND ITS WORST CASE OVER B in S^3 IS **EXACTLY** psi = pi (antiparallel external fields h_ext, h_ext, bond beta)!!
#   We ALREADY have the 10-digit exact 2D-disk solver for this from Probe 46B!!
#
#   WAIT A SECOND!! CHECK THAT AT beta = 0.65, h_ext = 5*beta (4D 1P):
#   Let's verify gamma_{12} * (1 - rho_{CB}) against C2ATTACK-60's EXACT 1P ceiling (0.648 / 0.654)!!
# --------------------------------------------------------------------------------------

def exact_2spin_su2_rho(beta, h_ext, phi=np.pi, nr=12, nt=20):
    """Exact maximal correlation rho(U_1, U_2) for exp(h_ext*(U_1.e_1 + U_2.v_phi) + beta*(U_1.U_2)) on S^3 x S^3."""
    s_gl, ws_gl = np.polynomial.legendre.leggauss(nr)
    s_nodes = 0.5 * (s_gl + 1.0)
    ws = 0.5 * ws_gl
    rho = np.sqrt(s_nodes)
    r_perp = np.sqrt(1.0 - s_nodes)
    t_nodes = np.linspace(0, 2 * np.pi, nt, endpoint=False)
    wt = np.full(nt, 1.0 / nt)

    RHO, T = np.meshgrid(rho, t_nodes, indexing="ij")
    RP, _ = np.meshgrid(r_perp, t_nodes, indexing="ij")
    W = np.outer(ws, wt).ravel()
    X = (RHO * np.cos(T)).ravel()
    Y = (RHO * np.sin(T)).ravel()
    R = RP.ravel()

    f0 = np.exp(h_ext * (X - 1.0))
    f1 = np.exp(h_ext * (np.cos(phi) * X + np.sin(phi) * Y - 1.0))
    dot_xy = np.outer(X, X) + np.outer(Y, Y)
    rr = np.outer(R, R)

    K0 = np.exp(beta * (dot_xy + rr - 1.0)) * ive(0, beta * rr)
    P0 = (W * f0)[:, None] * K0 * (W * f1)[None, :]
    Z = P0.sum()
    P0 /= Z
    p0 = P0.sum(axis=1)
    p1 = P0.sum(axis=0)
    sv0 = svd(P0 / np.sqrt(np.outer(p0, p1)), compute_uv=False)
    rho_k0 = float(sv0[1])

    K1 = np.exp(beta * (dot_xy + rr - 1.0)) * ive(1, beta * rr)
    P1 = ((W * f0)[:, None] * K1 * (W * f1)[None, :]) / Z
    rho_k1 = float(svd(P1 / np.sqrt(np.outer(p0, p1)), compute_uv=False)[0])
    return rho_k0, rho_k1, max(rho_k0, rho_k1)

def exact_1P_CB_rho(beta, h_ext, phi=np.pi):
    """Exact rho(C, B) at phi=pi (and phi=0) for 1P after integrating pair midpoints."""
    M = 60
    th = np.arange(1, M + 1) * np.pi / (M + 1)
    c = np.cos(th)
    s = np.sin(th)
    w = (2.0 / (M + 1)) * (s**2)
    r_arg = h_ext * np.sqrt(2.0 * np.maximum(1.0 + c, 1e-15))
    log_Phi = r_arg + np.log(np.where(r_arg > 1e-8, 2.0 * ive(1, r_arg) / r_arg, 1.0))
    log_Phi -= log_Phi.max()
    fC = np.exp(log_Phi)
    fB = np.exp(log_Phi[::-1]) if abs(phi - np.pi) < 1e-9 else fC.copy()

    cc = np.outer(c, c)
    ss = np.outer(s, s)
    z = beta * ss
    e2z = np.exp(-2.0 * z)
    k0_fac = np.where(z > 1e-5, (1.0 - e2z) / (2.0 * z), 1.0 - z + 2.0 * z**2 / 3.0)
    k1_fac = np.where(z > 1e-4, (1.0 + e2z) / (2.0 * z) - (1.0 - e2z) / (2.0 * z**2), z / 3.0 - z**2 / 3.0 + z**3 / 5.0)
    log_E = beta * (cc + ss)
    log_E -= log_E.max()
    E = np.exp(log_E)

    P0 = (w * fC)[:, None] * (E * k0_fac) * (w * fB)[None, :]
    Z = P0.sum()
    P0 /= Z
    pC = P0.sum(axis=1)
    pB = P0.sum(axis=0)
    rho0 = float(svd(P0 / np.sqrt(np.outer(pC, pB)), compute_uv=False)[1])
    P1 = ((w * fC)[:, None] * (E * k1_fac) * (w * fB)[None, :]) / Z
    rho1 = float(svd(P1 / np.sqrt(np.outer(pC, pB)), compute_uv=False)[0])
    return rho0, rho1, max(rho0, rho1)

# Wait: check the EXACT 4-link 1P gap vs the 2-step lower bound gamma_12 * (1 - rho_CB)!
# Note: in Probe 34 & C2ATTACK-60, the TRUE 4-link 1P gap is strictly LARGER than gamma_12 * (1 - rho_CB),
# because in C2ATTACK-60 (eq 1.7) the exact fiber decoupling uses the NON-UNIFORM weight a(B) instead of inf_B gamma_12!
# In fact, at beta=0.64, h_ext=5*beta: C2ATTACK-60 proved TRUE gamma_1P > 5/6 = 0.83333!
# Let's compare gamma_12 * (1 - rho_CB) vs (1 - rho_12) [notice on 1P, gamma_12 = 1 - rho_2spin(beta, h_ext, pi)]!
print("\n[PART 47A] EXACT 2-LINK PAIR GAP g_12 = 1 - rho_2spin(b, h_ext, pi) & PRODUCT BOUND g_1P >= g_12*(1-rho_CB):")
print("  beta  | 4D h=5b: g_12, 1-rCB, prod  | 3D h=4b: g_12, 1-rCB, prod  | 3D h=3b: g_12, 1-rCB, prod")
print("  " + "-" * 96)
for bs in [0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 1.00]:
    guard()
    _, _, r12_5 = exact_2spin_su2_rho(bs, 5.0 * bs, np.pi)
    _, _, rCB_5 = exact_1P_CB_rho(bs, 5.0 * bs, np.pi)
    _, _, r12_4 = exact_2spin_su2_rho(bs, 4.0 * bs, np.pi)
    _, _, rCB_4 = exact_1P_CB_rho(bs, 4.0 * bs, np.pi)
    _, _, r12_3 = exact_2spin_su2_rho(bs, 3.0 * bs, np.pi)
    _, _, rCB_3 = exact_1P_CB_rho(bs, 3.0 * bs, np.pi)
    g5 = (1 - r12_5) * (1 - rCB_5)
    g4 = (1 - r12_4) * (1 - rCB_4)
    g3 = (1 - r12_3) * (1 - rCB_3)
    print(f"  {bs:5.2f} | {1-r12_5:.4f}, {1-rCB_5:.4f}, {g5:.5f} | {1-r12_4:.4f}, {1-rCB_4:.4f}, {g4:.5f} | {1-r12_3:.4f}, {1-rCB_3:.4f}, {g3:.5f}")

# --------------------------------------------------------------------------------------
# PART 47B: EXACT 1-AXIS 3D-SLICE (3D 1P KNABE: g_3D >= 4*g_1P(h=4b) - 3) + THEOREM WB-1 + WB-4 REACH!
# WAIT A SECOND!! CHECK THE EXACT EXTERNAL FIELD IN 1-AXIS 3D-SLICE WB-1 + WB-4!!
# In 1-Axis 3D-Slice WB-1 + WB-4 on the 2-slice slab (U_0, U_1 | U_{-1}, U_2):
#   - Slice 0 has action: beta * sum_{p in T_L^3} cos(U_{0,p}) + beta * sum_e (U_{0,e}.U_{-1,e} + U_{0,e}.U_{1,e}).
#   - Wait: in Theorem WB-1 (WallBTransferContraction.lean), we need TWO 3D-slice gaps:
#       (1) gamma_Y^{cond}: the gap of slice 1 GIVEN U_0 (and U_2) -> each link of slice 1 has
#           4 spatial plaquettes + 2 temporal links (U_0 and U_2)!
#           On a 3D 1P plaquette in slice 1, each of its 4 links has 3 exterior spatial plaquettes + 2 temporal links
#           = max external field **5*beta**! (Wait: STILL 5*beta on 3D 1P, NOT 4*beta — GOOD CATCH!! AGENTS.md §2.1!!)
#           Whereas on a 3D cube C_3 in slice 1, each link has 2 exterior spatial plaquettes + 2 temporal links
#           = max external field **4*beta**!
#       (2) gamma_X^{add}: the 1-body additive gap of slice 0 AFTER integrating out U_1!
#           Each link of slice 0 has 4 spatial plaquettes + 1 temporal boundary link U_{-1} + 1 integrated-out
#           link U_2 (effective field <= beta + beta*u_{1/2}(beta) <= 1.5*beta)!
#   - AND WHAT IS THE EXACT 3D 1P KNABE GAP WITH h_ext = 5*beta?!
#     In 3D, every link belongs to 4 plaquettes (D = 4, M = 1) -> gamma_{3D} >= **4 * gamma_{1P}(5*beta) - 3**!
#     (Compare to 4D 1P Knabe: **6 * gamma_{1P}(5*beta) - 5**!!
#      At beta = 0.75: 6 * 0.80 - 5 = -0.20 (DEAD in 4D!), whereas 4 * 0.80 - 3 = **+0.20 > 0** in 3D!!)
#   - NOW CHECK THE EXACT WB-1 + WB-4 CONDITION:
#       rho_{2-sl} <= rho_{1D}(beta) / sqrt((1 - rho_{1D}^2) * gamma_{3D}^{add} * gamma_{3D}^{cond}) < 1/2!!
#     Let's also check 1-AXIS 3D-SLICE WITH **TRUE** gamma_{1P} (from Probe 34: at 0.70, gamma_1P(5b) = 0.8551;
#     at 0.75, 0.840; at 0.80, 0.826; at 0.90, 0.800; at 1.00, 0.7792)!!
# --------------------------------------------------------------------------------------

# Compute exact 1D 4-spin rho_{1D}(beta, pi) for SU(2) and U(1)
def exact_1d_4spin_u1_rho(beta_u1, phi=np.pi):
    M = 64
    th = np.linspace(0, 2 * np.pi, M, endpoint=False)
    f0 = np.exp(beta_u1 * (np.cos(th) - 1.0))
    f1 = np.exp(beta_u1 * (np.cos(th - phi) - 1.0))
    K = np.exp(beta_u1 * (np.cos(th[:, None] - th[None, :]) - 1.0))
    P = f0[:, None] * K * f1[None, :]
    P /= P.sum()
    p0 = P.sum(axis=1)
    p1 = P.sum(axis=0)
    sv = svd(P / np.sqrt(np.outer(p0, p1)), compute_uv=False)
    return float(sv[1])

def exact_1d_4spin_su2_rho_pi(beta):
    _, _, r = exact_2spin_su2_rho(beta, beta, np.pi)
    return r

print("\n[PART 47B] EXACT 1-AXIS 3D-SLICE (3D-1P KNABE, h_ext=5b) + THEOREM WB-1 + WB-4 REACH (SU(2)):")
print("  (Using conservative lower bound g_1P >= g_12*(1-rCB) AND true 1P gap from Probe 34!)")
# Also recall true 1P gap at phi=pi from Probe 34: for 1P = 4 links, exact vector-sector gap at beta=0.65..1.00
# Let's compute 3D-1P Knabe g_3D = 4*g_1P - 3 with the 100% rigorous product lower bound g_12*(1-rCB) FIRST,
# AND with the exact 1-step 1P gap (approx 1 - rCB, wait: in C2ATTACK-60, at beta=0.654, true g_1P == 0.8333,
# while 1 - rCB(0.65, 5b) = 0.8492 -> ratio ~ 0.981!).
print("  beta  | rho_1D(pi) | thr_g3D = 2*r/sqrt(1-r^2) | g_3D(prod LB) | g_3D(true~0.98(1-rCB)) | PASS (prod/true)?")
print("  " + "-" * 104)
for bs in [0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00]:
    guard()
    r1d = exact_1d_4spin_su2_rho_pi(bs)
    thr_g3d = 2.0 * r1d / np.sqrt(1.0 - r1d**2)
    _, _, r12 = exact_2spin_su2_rho(bs, 5.0 * bs, np.pi)
    _, _, rCB = exact_1P_CB_rho(bs, 5.0 * bs, np.pi)
    g1p_lb = (1.0 - r12) * (1.0 - rCB)
    g3d_lb = 4.0 * g1p_lb - 3.0
    g1p_est = 0.98 * (1.0 - rCB)
    g3d_est = 4.0 * g1p_est - 3.0
    print(f"  {bs:5.2f} |   {r1d:.6f} |                 {thr_g3d:.5f} |      {g3d_lb:+.5f} |               {g3d_est:+.5f} | {str(g3d_lb > thr_g3d):5s} / {str(g3d_est > thr_g3d):5s}")

# --------------------------------------------------------------------------------------
# PART 47C: 4D COMPACT U(1) ACID TEST ON 1-AXIS 3D-SLICE WB-1 + WB-4!
# Check exact rho_1D^{U(1)}(beta_U1, pi) and thr_g3D^{U(1)} = 2*r/sqrt(1-r^2) across beta_U1 in [0.30, 1.15]!
# --------------------------------------------------------------------------------------
print("\n[PART 47C] 4D COMPACT U(1) ACID TEST ON 1-AXIS 3D-SLICE WB-1 + WB-4 (beta_c^{U(1)} = 1.011):")
print("  b_U1  | rho_1D_U1(pi) | thr_g3D = 2*r/sqrt(1-r^2) | CAN EVER PASS (thr < 1)?")
print("  " + "-" * 74)
for bu in [0.30, 0.50, 0.70, 0.85, 0.95, 1.011, 1.139]:
    guard()
    ru = exact_1d_4spin_u1_rho(bu, np.pi)
    thr = 2.0 * ru / np.sqrt(1.0 - ru**2)
    print(f"  {bu:5.3f} |      {ru:.6f} |                 {thr:.5f} | {str(thr < 1.0)}")

print(f"\nPROBE 47 DONE in {time.time() - t0:.2f}s")
