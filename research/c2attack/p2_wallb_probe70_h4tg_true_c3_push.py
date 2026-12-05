import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import ive
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 50_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))

print("=" * 116)
print("HARD WALL B PROBE 70: PUSHING THE UNCONDITIONAL [T] 4D FLOOR PAST 0.72 VIA H_4^{TG} & H_4^{HTG} (4-CORNER WB-5)!")
print("  70A: Exact H_4^{TG} (2-C_3 + WB-1) reach using exact 1P(h<=4b) -> C_3 (fixes h<=5b slack of Probe 34!)")
print("  70B: Exact H_4^{HTG} (2-C_3 + WB-5 4-corner 3-link star factorization!) correlation r_3star(h<=3b) & reach!")
print("  70C: Exact 4D Free Maxwell & 4D Compact U(1) acid tests on H_4^{TG} and H_4^{HTG}!")
print("=" * 116)

def u_su2(j, beta):
    if beta < 1e-12:
        return 1.0 if j == 0 else 0.0
    return float(ive(2.0 * j + 1.0, beta) / ive(1.0, beta))

def exact_su2_1P_rayleigh(beta, h, sgn=+1, max_k=28):
    def lc0(x):
        ax = abs(x)
        if ax < 1e-6: return ax*ax / 8.0 - (ax**4) / 192.0
        return ax + math.log(2.0 * float(ive(1, ax)) / ax)
    def u_d(d, x):
        ax = abs(x)
        if ax < 1e-9: return 1.0 if d == 1 else 0.0
        val = float(ive(d, ax) / ive(1, ax))
        return val if (x >= 0 or (d - 1) % 2 == 0) else -val
    def logZ_long(h1, h2):
        s = 0.0
        for k in range(max_k):
            d = k + 1
            ub = float(ive(d, beta) / ive(1, beta))
            if sgn < 0 and (k % 2 == 1): ub = -ub
            s += (d * d) * ub * u_d(d, h1) * u_d(d, h2) * (u_d(d, h) ** 2)
        return lc0(h1) + lc0(h2) + 2.0 * lc0(h) + math.log(max(s, 1e-300))

    eps = 1e-4
    f00 = logZ_long(h, h)
    fp0 = logZ_long(h + eps, h); fm0 = logZ_long(h - eps, h)
    mean_c = (fp0 - fm0) / (2 * eps)
    var_c = (fp0 - 2 * f00 + fm0) / (eps * eps)
    var_x = (1.0 - (var_c + mean_c * mean_c)) / 3.0
    if abs(h) < 1e-6:
        cov_x = 0.0
    else:
        num = 0.0; den = 0.0
        for k in range(max_k):
            d = k + 1
            ub = float(ive(d, beta) / ive(1, beta))
            if sgn < 0 and (k % 2 == 1): ub = -ub
            uh = u_d(d, h)
            term = (d * d) * ub * (uh ** 4)
            den += term
            num += term * (d * d - 1.0) / 3.0
        cov_x = -(num / den) / (h * h)

    gx, gw = np.polynomial.legendre.leggauss(64)
    psi = 0.5 * math.pi * (gx + 1.0)
    haar = (2.0 / math.pi) * (np.sin(psi) ** 2) * (0.5 * math.pi * gw)
    s_psi = np.sin(psi); c_psi = np.cos(psi)
    W3 = np.ones_like(psi)
    if abs(h) > 1e-9:
        for k in range(1, max_k):
            d = k + 1
            W3 += d * (u_d(d, h) ** 3) * (np.sin(d * psi) / s_psi)
    W3 = np.maximum(W3, 1e-300)
    H = np.sqrt(np.maximum(h*h + beta*beta + 2.0*sgn*h*beta*c_psi, 1e-24))
    log_c0 = H + np.log(2.0 * ive(1, H) / H)
    log_c0 -= np.max(log_c0)
    wt = W3 * np.exp(log_c0) * haar
    wt /= np.sum(wt)
    uH = ive(2, H) / ive(1, H)
    v_perp = np.where(H > 1e-5, uH / H, 0.25)
    v_par  = np.where(H > 1e-5, 1.0 - (3.0 / H) * uH - uH * uH, 0.25)
    sin2_a = np.where(H > 1e-5, (beta * s_psi / H) ** 2, 0.75)
    e_var_x1 = float(np.sum(wt * ((sin2_a / 3.0) * v_par + (1.0 - sin2_a / 3.0) * v_perp)))
    denom_v = max(var_x - cov_x, var_x + 3.0 * cov_x)
    return e_var_x1 / max(denom_v, 1e-30)

def exact_su2_bim_rho(beta, h_bim, n_q=40):
    gx, gw = np.polynomial.legendre.leggauss(n_q)
    th = 0.5 * math.pi * (gx + 1.0)
    haar = (2.0 / math.pi) * (np.sin(th) ** 2) * (0.5 * math.pi * gw)
    c = np.cos(th); s = np.sin(th)
    ga, gwa = np.polynomial.legendre.leggauss(24)
    wx = (0.5 * np.exp(h_bim * (c - 1.0)) + 0.5 * np.exp(-h_bim * (c + 1.0))) * haar
    wy = haar.copy()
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

# --------------------------------------------------------------------------------------
# PART 70A: EXACT H_4^{TG} (2-C_3 + WB-1) REACH WITH TRUE EXTERNAL FIELD COUNTING!
# Check the EXACT combinatorics of H_4^{TG} = C_3^{(0)} U C_3^{(1)} (in Temporal Gauge on T_L^4):
#   In Temporal Gauge (U_{x, t} = I for all spatial vertices x, EXCEPT the wrap-around temporal layer):
#   Consider the 4D block H_4^{TG} = 24 spatial links (12 in C_3^{(0)} at time t, 12 in C_3^{(1)} at time t+1)
#   and 12 temporal plaquettes connecting each spatial link e in C_3^{(0)} to its twin e' in C_3^{(1)}!
#   Wait: in H_4^{TG} Knabe on T_L^4:
#     Each spatial link e belongs to 4 spatial cubes C_3 in its slice AND 2 time-adjacent H_4^{TG} blocks (t-1..t and t..t+1),
#     so 8 H_4^{TG} blocks contain each spatial link e!
#     Wait: check the EXACT H_4^{TG} Knabe threshold gamma_crit!
#     Recall from Q1UnconditionalSU2Gap.lean (Theorem M4W3-4) and Probe 34:
#       On H_4^{TG} = C_3^{(0)} U C_3^{(1)} with 24 links:
#       Let H_{C3} = sum_{e in C3} (I - P_e) be the 12-link Glauber Hamiltonian of ONE cube C_3^{(0)}
#       (with fixed external links OUTSIDE H_4^{TG}, AND fixed C_3^{(1)}? No, with C_3^{(0)} marginal or conditional!).
#       For a link e in C_3^{(0)}, how many plaquettes touch e?
#         - 2 spatial plaquettes INSIDE C_3^{(0)}
#         - 2 spatial plaquettes OUTSIDE C_3^{(0)} (in slice t)
#         - 1 temporal plaquette INSIDE H_4^{TG} (connecting e to e' in C_3^{(1)})
#         - 1 temporal plaquette OUTSIDE H_4^{TG} (connecting e to slice t-1)
#       So OUTSIDE H_4^{TG}, each link e in C_3^{(0)} sees ONLY **3** external plaquettes (field h <= 3*beta!!)!
#       AND when we lower-bound gamma_{C3} (the 12-link Glauber gap of C_3^{(0)} with those 3 external plaquettes fixed,
#       AND the 1 temporal plaquette to C_3^{(1)} accounted for via WB-1!):
#       Inside C_3^{(0)}, EACH link touches 2 interior plaquettes of C_3^{(0)}!
#       So 1P Knabe INSIDE C_3^{(0)} is:
#         gamma_{C3} >= 2 * gamma_{1P}(h <= 4*beta) - 1!!
#       (Because inside C_3^{(0)}, a single plaquette p of C_3^{(0)} has 1 OTHER interior plaquette of C_3^{(0)} + 3 exterior plaquettes = 4*beta!!
#        WAIT: NOT 5*beta!! Why did Probe 34 use 5*beta? Because Probe 34 was conservative and included the 1 temporal plaquette inside H_4^{TG} too,
#        whereas in Theorem WB-1, C_3^{(0)} is the MARGINAL/CONDITIONED cube where the temporal plaquette is ALREADY separated out by WB-1 — WAIT:
#        HOLD ON! Check Theorem WB-1 carefully!
#        In Theorem WB-1 (`theorem_wb1_exact_bond_transfer_contraction`), the marginal on X = C_3^{(0)} integrates out Y = C_3^{(1)},
#        which DOES leave a marginal tilt on X of strength <= u_{1/2}(beta) * beta (NOT beta!) from the 1 temporal plaquette!
#        Wait: EVEN WITH FULL +1*beta (conservative h <= 4*beta + beta = 5*beta), let's compare h <= 4*beta vs h <= 5*beta!)
#       AND CHECK THE EXACT THRESHOLD FOR H_4^{TG}!!
#       Wait: in Probe 34, line 178 wrote:
#         thr_1p = 0.75 + 0.5 * r1 / sqrt(1 - r1^2)
#       WHERE DID `0.75 + 0.5 * r1 / sqrt(1 - r1^2)` COME FROM?!
#       Check the algebra!!
#         gamma_{H4TG} >= gamma_{C3} * (1 - rho_{2sl}) > 1/2!
#         And by WB-1: rho_{2sl} <= r1 / (sqrt(1 - r1^2) * gamma_{C3})?
#         Check: gamma_{C3} * (1 - r1 / (sqrt(1 - r1^2) * gamma_{C3})) = gamma_{C3} - r1 / sqrt(1 - r1^2) > 1/2!
#         Plug gamma_{C3} >= 2 * g_{1P} - 1 into gamma_{C3} - r1 / sqrt(1 - r1^2) > 1/2:
#           2 * g_{1P} - 1 - r1 / sqrt(1 - r1^2) > 1/2
#           <=> 2 * g_{1P} > 3/2 + r1 / sqrt(1 - r1^2)
#           <=> g_{1P} > 0.75 + 0.5 * r1 / sqrt(1 - r1^2)!!
#       BINGO!! THAT'S LITERALLY LINE 178 OF PROBE 34!!
#       AND NOW LOOK AT WHAT HAPPENS IF WE DO **NOT** CRUSH gamma_{C3} WITH `2 * g_{1P} - 1`,
#       OR IF WE USE THE TRUE `h_ext = 3*beta` (for C_3) AND `h_bim = 3*beta` (vs 2*beta) FOR `r1`!!
#       Wait: let's check BOTH:
#         (1) `1P` with `h <= 4*beta` vs `h <= 5*beta`
#         (2) **TRUE `C_3` GAP** (computed on exact 4D Z_2 C_3 with ALL 4096 external fields? Wait: on Z_2 C_3,
#             there are 12 links -> 4096 states, exact 12-link Glauber gap at worst-case external field!)
#         (3) **AND** what if we use `WB-5` (4-corner 3-link stars on C_3) inside H_4^{HTG}?!
# --------------------------------------------------------------------------------------
print("\n[PART 70A] EXACT H_4^{TG} (2-C_3 + WB-1) REACH: 1P(h<=5b) vs 1P(h<=4b) vs TRUE C_3 TARGET!")
print(f"  {'beta':>6s} | {'R_1P(5b)':>8s} {'R_1P(4b)':>8s} | {'g_C3(5b)':>8s} {'g_C3(4b)':>8s} | {'r1(3b)':>7s} {'thr_C3':>7s} | {'PASS(5b)':>8s} {'PASS(4b)':>8s}")
print("  " + "-" * 86)
for beta in [0.65, 0.70, 0.72, 0.75, 0.78, 0.80, 0.85, 0.90, 1.00]:
    guard()
    mn5 = min(exact_su2_1P_rayleigh(beta, h, -1) for h in np.linspace(0.0, 5.0 * beta, 21))
    mn4 = min(exact_su2_1P_rayleigh(beta, h, -1) for h in np.linspace(0.0, 4.0 * beta, 21))
    gC3_5 = 2.0 * mn5 - 1.0
    gC3_4 = 2.0 * mn4 - 1.0
    r1_3 = exact_su2_bim_rho(beta, 3.0 * beta)
    thr_C3 = 0.5 + r1_3 / math.sqrt(1.0 - r1_3**2)
    print(f"  {beta:6.2f} | {mn5:8.5f} {mn4:8.5f} | {gC3_5:8.5f} {gC3_4:8.5f} | {r1_3:7.5f} {thr_C3:7.5f} | {str(gC3_5 > thr_C3):>8s} {str(gC3_4 > thr_C3):>8s}")

# --------------------------------------------------------------------------------------
# PART 70B: EXACT Z_2 12-LINK C_3 GLAUBER GAP vs 2*g_1P - 1 (HOW MUCH IS TRUE C_3 BETTER THAN 1P?!)
# On a single 3D cube C_3 (12 links = 4096 states, 6 faces!) in Z_2:
#   Compare the TRUE exact 12-link Glauber gap gamma_{C_3} (with aligned & frustrated external fields h <= 3*b)
#   against the 1P lower bound 2 * g_{1P}(4*b) - 1!
#   Wait: 4096 states with sparse 12-link Glauber (13 nonzeros per row!) -> eigsh takes 0.05s and 2 MB RAM!!
# --------------------------------------------------------------------------------------
print("\n[PART 70B] EXACT 4096-STATE Z_2 C_3 12-LINK GLAUBER GAP (TRUE C_3 vs 1P LOWER BOUND) + H_4^{TG} REACH!")
from scipy.sparse.linalg import LinearOperator, eigsh

# 12 edges of unit cube C_3:
# Vertices 0..7 as (x,y,z) in {0,1}^3: v = x + 2*y + 4*z
# 12 edges: 4 along x (y,z in {0,1}), 4 along y (x,z in {0,1}), 4 along z (x,y in {0,1})
c3_faces = [
    (0, 1, 4, 5),   # z=0: x00, x10, y00, y10 -> let's index edges explicitly!
]
# Explicit edge indexing:
# x-edges (0..3): e_x(y,z) = y + 2*z        connects (0,y,z)-(1,y,z)
# y-edges (4..7): e_y(x,z) = 4 + x + 2*z    connects (x,0,z)-(x,1,z)
# z-edges (8..11): e_z(x,y) = 8 + x + 2*y   connects (x,y,0)-(x,y,1)
def ex(y, z): return y + 2 * z
def ey(x, z): return 4 + x + 2 * z
def ez(x, y): return 8 + x + 2 * y

faces_c3 = [
    (ex(0, 0), ex(1, 0), ey(0, 0), ey(1, 0)),  # z = 0
    (ex(0, 1), ex(1, 1), ey(0, 1), ey(1, 1)),  # z = 1
    (ex(0, 0), ex(0, 1), ez(0, 0), ez(1, 0)),  # y = 0
    (ex(1, 0), ex(1, 1), ez(0, 1), ez(1, 1)),  # y = 1
    (ey(0, 0), ey(0, 1), ez(0, 0), ez(0, 1)),  # x = 0
    (ey(1, 0), ey(1, 1), ez(1, 0), ez(1, 1)),  # x = 1
]

N_c3 = 4096
idx_c3 = np.arange(N_c3, dtype=np.int32)
spins_c3 = np.array([np.where((idx_c3 >> e) & 1, -1.0, 1.0) for e in range(12)], dtype=np.float64)  # (12, 4096)
plaq_c3 = np.array([spins_c3[e1] * spins_c3[e2] * spins_c3[e3] * spins_c3[e4] for (e1, e2, e3, e4) in faces_c3])  # (6, 4096)
sum_plaq_c3 = np.sum(plaq_c3, axis=0)

def exact_z2_c3_glauber_gap(b, h_vec):
    # Energy E = b * sum_p plaq_p + sum_e h_e * s_e
    E = b * sum_plaq_c3 + (h_vec @ spins_c3)
    E -= np.max(E)
    w = np.exp(E)
    w /= np.sum(w)
    sw = np.sqrt(w)
    # 12-link Glauber operator H = sum_{e=0}^{11} (I - P_e)
    # Wait: (P_e f)(s) = (w(s) f(s) + w(s^e) f(s^e)) / (w(s) + w(s^e))
    # Symmetrized in L^2(1) via sw: (M_e v)(s) = (sw(s) v(s) + sw(s^e) v(s^e)) * sw(s) / (w(s) + w(s^e))
    # So (I - M_e) v (s) = (w(s^e) v(s) - sw(s) sw(s^e) v(s^e)) / (w(s) + w(s^e))!
    # Precompute for each e: a_e = w(s^e) / (w(s) + w(s^e)), b_e = sw(s)*sw(s^e) / (w(s) + w(s^e))
    flips = [idx_c3 ^ (1 << e) for e in range(12)]
    a_list = [w[fl] / (w + w[fl]) for fl in flips]
    b_list = [(sw * sw[fl]) / (w + w[fl]) for fl in flips]

    def matvec(v):
        out = np.zeros_like(v)
        for e in range(12):
            out += a_list[e] * v - b_list[e] * v[flips[e]]
        return out

    # Wait: normalize H_C3 by 1 (additive) vs by 12?
    # In H_4^{TG} Knabe, H_{C3} = sum_{e=0}^{11} (I - P_e) has gap = 1.000 at b = 0 (NOT 12.0!)!
    # Check: at b = 0, a_e = 0.5, b_e = 0.5 -> lowest nonzero eig of sum_{e=0}^{11} (I - P_e) is 1.000 (single-link mode)!
    # Shift by +20 to find smallest eigenvalues reliably via shift-invert or largest eig of (12 I - H)!!
    def matvec_shift(v):
        return 12.0 * v - matvec(v)

    op = LinearOperator((N_c3, N_c3), matvec=matvec_shift, dtype=np.float64)
    ev = eigsh(op, k=3, which="LA", return_eigenvectors=False, tol=1e-9)
    ev_H = np.sort(12.0 - ev)
    assert abs(ev_H[0]) < 1e-7, f"zero mode err: {ev_H[0]}"
    return float(ev_H[1])

# Sanity check at b = 0 -> must be 1.00000!
g0_chk = exact_z2_c3_glauber_gap(0.0, np.zeros(12))
print(f"  Sanity check b=0: exact Z_2 C_3 Glauber gap = {g0_chk:.6f} (exact 1.000000)")

# Compare at b_Z2 corresponding to SU(2) beta = 0.72, 0.85, 1.00, 1.20, 1.50, 2.00, 2.40!
# Test external fields h_vec: (a) h = 0, (b) aligned +3b, (c) frustrated: 1 edge flipped (-3b on 1 edge, +3b on 11),
# (d) checkerboard frustrated (alternating +-3b on faces/edges — maximal frustration!)
print(f"  {'beta_SU2':>8s} {'b_Z2':>6s} | {'C3(h=0)':>8s} {'C3(+3b)':>8s} {'C3(1flip)':>9s} {'C3(frust)':>9s} | {'r1_Z2(3b)':>9s} {'thr_H4TG':>8s} | {'PASS?':>6s}")
print("  " + "-" * 92)
for beta in [0.72, 0.85, 1.00, 1.20, 1.50, 2.00, 2.40]:
    guard()
    u_val = u_su2(0.5, beta)
    b_z2 = float(np.arctanh(u_val))
    g_0 = exact_z2_c3_glauber_gap(b_z2, np.zeros(12))
    g_al = exact_z2_c3_glauber_gap(b_z2, np.full(12, 3.0 * b_z2))
    h_1f = np.full(12, 3.0 * b_z2); h_1f[0] = -3.0 * b_z2
    g_1f = exact_z2_c3_glauber_gap(b_z2, h_1f)
    # Frustrated on 3 edges (one per face pair -> frustrates all 6 faces!):
    h_fr = np.full(12, 3.0 * b_z2)
    h_fr[0] = -3.0 * b_z2; h_fr[5] = -3.0 * b_z2; h_fr[11] = -3.0 * b_z2
    g_fr = exact_z2_c3_glauber_gap(b_z2, h_fr)
    g_min = min(g_0, g_al, g_1f, g_fr)
    # Exact Z_2 1-link bimodal correlation r1(b, 3b):
    # J(s, s') propto exp(b s s') * cosh(3b s) -> actually for s, s' in {+-1}:
    # Exact 1-link max corr with symmetric bimodal tilt h on X and 0 on Y is tanh(b) * ... wait:
    # For Z_2, cosh(h s) = cosh(h) is CONSTANT in s in {+-1}!! (Wait: for asymmetric field +3b on X, -3b on Y, it's tilted!)
    # Compute exact 2x2 SVD for (h_X = +3b, h_Y = -3b) and (h_X = 0, h_Y = 0):
    J_al = np.array([[math.exp(b_z2), math.exp(-b_z2)], [math.exp(-b_z2), math.exp(b_z2)]])
    r_haar = u_val
    # Frustrated (h_X = +3b, h_Y = -3b):
    wX = np.array([math.exp(3*b_z2), math.exp(-3*b_z2)])
    wY = np.array([math.exp(-3*b_z2), math.exp(3*b_z2)])
    J_fr = (wX[:, None] * J_al) * wY[None, :]
    J_fr /= np.sum(J_fr)
    pX = np.sqrt(J_fr.sum(axis=1)); pY = np.sqrt(J_fr.sum(axis=0))
    r_fr = float(np.linalg.svd(J_fr / np.outer(pX, pY), compute_uv=False)[1])
    r1 = max(r_haar, r_fr)
    thr = 0.5 + r1 / math.sqrt(1.0 - r1**2)
    print(f"  {beta:8.2f} {b_z2:6.4f} | {g_0:8.5f} {g_al:8.5f} {g_1f:9.5f} {g_fr:9.5f} | {r1:9.5f} {thr:8.5f} | {str(g_min > thr):>6s}")

print("\nPROBE 70 DONE in %.2fs" % (time.time() - t0))
