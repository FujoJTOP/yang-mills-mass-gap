import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 96 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.3f GB" % (peak_bytes / 1e9))

print("=== DIRECTION 1 BREAKTHROUGH PROBE: 6-PLAQUETTE STAR CONDITIONAL AVERAGING + S^3 HAAR JACOBIAN vs cU(1) ===")
violations = 0
rng = np.random.default_rng(202612072)

def u_hk(d, beta):
    return math.exp(-(d * d - 1.0) / (2.0 * beta))

def eval_K_r_su2(th, beta, d_max=32):
    st = np.sin(th)
    Kp = np.ones_like(th)
    Km = np.zeros_like(th)
    for d in range(2, d_max + 1):
        ud = u_hk(d, beta)
        if ud < 1e-18:
            break
        small = np.abs(st) < 1e-9
        chi = np.where(small, np.where(np.cos(th) >= 0, float(d), float(d) * ((-1) ** (d - 1))),
                       np.sin(d * th) / np.where(small, 1.0, st))
        term = d * ud * chi
        if d % 2 == 1:
            Kp += term
        else:
            Km += term
    return Kp + Km, Kp, Km, np.abs(Km / Kp)

def eval_K_r_u1(th, beta, n_max=45):
    Kp = np.ones_like(th)
    Km = np.zeros_like(th)
    for n in range(1, n_max + 1):
        un = math.exp(-(n * n) / (2.0 * beta))
        if un < 1e-18:
            break
        term = 2.0 * un * np.cos(n * th)
        if n % 2 == 0:
            Kp += term
        else:
            Km += term
    return Kp + Km, Kp, Km, np.abs(Km / Kp)

# ---------------------------------------------------------------------------
# PART 1: EXACT 1D QUADRATURE FOR ALIGNED 6-STAPLE STAR (S_1 = ... = S_6 = I)
#         Compute E_{K^6}[|r_beta|^k]^{1/k} for k = 1, 2, 3, 6 on S^3 (SU(2)) vs S^1 (cU(1))!
#         AND ALSO check random/adversarial staple configurations (S_1,...,S_6 in SU(2))!
# ---------------------------------------------------------------------------
gx, gw = np.polynomial.legendre.leggauss(200)
th_g = 0.5 * math.pi * (gx + 1.0)
w_s3 = (2.0 / math.pi) * (np.sin(th_g) ** 2) * (0.5 * math.pi * gw)
w_s1 = (1.0 / math.pi) * (0.5 * math.pi * gw)  # on [0, pi], normalized to 1

print("\n[PART 1] Aligned 6-staple star (S_1=...=S_6=I): E_{K^6}[|r|^k]^{1/k} on S^3 (SU(2)) vs S^1 (cU(1)):")
print("  (Compare against KW self-dual threshold sqrt(2)-1 = 0.41421 and Bernoulli threshold 1/2 = 0.50000!)")
print("  beta   | r_0(SU2) | E_{K6}[|r|] | E_{K6}[r^2]^.5 | E_{K6}[r^6]^(1/6) | E_{K6}[q_Bern] | cU(1) E_{K6}[|r|]")
for beta in [0.6678, 0.7218, 0.7500, 0.8000, 0.8500, 0.9000, 1.0085]:
    guard()
    K, Kp, Km, r = eval_K_r_su2(th_g, beta)
    p6 = w_s3 * (K ** 6)
    p6 /= np.sum(p6)
    e1 = float(np.sum(p6 * r))
    e2 = float(np.sum(p6 * (r ** 2))) ** 0.5
    e6 = float(np.sum(p6 * (r ** 6))) ** (1.0 / 6.0)
    q_b = (2.0 * r) / (1.0 + r)
    eq = float(np.sum(p6 * q_b))
    r0 = float(eval_K_r_su2(np.array([1e-8]), beta)[3][0])
    # Compact U(1) comparison:
    Ku, _, _, ru = eval_K_r_u1(th_g, beta)
    pu6 = w_s1 * (Ku ** 6)
    pu6 /= np.sum(pu6)
    eu1 = float(np.sum(pu6 * ru))
    print("  %.4f | %.6f |  %.6f   |    %.6f    |     %.6f      |    %.6f    |     %.6f" %
          (beta, r0, e1, e2, e6, eq, eu1))

# ---------------------------------------------------------------------------
# PART 2: CHECK WHETHER ALIGNED STAPLES (S_1=...=S_6=I) ACTUALLY MAXIMIZE E[|r(U S_1)| | S_1..S_6]!
#         Sample 500 random/structured 6-staple configs on S^3 (using 120-cell / Fibonacci 4D quadrature on S^3)!
# ---------------------------------------------------------------------------
print("\n[PART 2] Adversarial search over 6-staple configs (S_1..S_6 in SU(2)^6) at beta = 0.7218, 0.7600, 0.8000:")
# Build a high-accuracy 600-point uniform quadrature on S^3 (or 2,000 Sobol/Halton-like spherical points)
# Better: exact 600-cell / 120-cell vertices (120 vertices of binary icosahedral group 2I, exact up to degree 11!)
# Even better: 4000 stratified random points on S^3 (exact Haar average to ~1e-3, plus check exact 2I 120-pt!)
def build_2I():
    # 120 vertices of the 600-cell = binary icosahedral group 2I in S^3 (exact spherical 11-design!)
    phi = 0.5 * (1.0 + math.sqrt(5.0))
    pts = []
    # 8 permutations of (+-1, 0, 0, 0)
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0, 0.0, 0.0, 0.0]; v[i] = s
            pts.append(v)
    # 16 combinations of (+-1/2, +-1/2, +-1/2, +-1/2)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5):
                    pts.append([s0, s1, s2, s3])
    # 96 even permutations of (0, +-1/2, +-phi/2, +-(1/phi)/2)
    even_perms = [
        (0,1,2,3),(0,2,3,1),(0,3,1,2),
        (1,0,3,2),(1,2,0,3),(1,3,2,0),
        (2,0,1,3),(2,1,3,0),(2,3,0,1),
        (3,0,2,1),(3,1,0,2),(3,2,1,0),
    ]
    base = [0.0, 0.5, 0.5 * phi, 0.5 / phi]
    for p in even_perms:
        for s1 in (-1.0, 1.0):
            for s2 in (-1.0, 1.0):
                for s3 in (-1.0, 1.0):
                    vals = [0.0, s1 * base[1], s2 * base[2], s3 * base[3]]
                    v = [vals[p[0]], vals[p[1]], vals[p[2]], vals[p[3]]]
                    pts.append(v)
    arr = np.array(pts, dtype=np.float64)
    assert arr.shape == (120, 4)
    return arr

pts_2I = build_2I()  # (120, 4) exact spherical 11-design on S^3!
# Verify exact Haar quadrature on S^3 for chi_d (d=1..6):
th_2I = np.arccos(np.clip(pts_2I[:, 0], -1.0, 1.0))
for d_chk in [2, 3, 4, 5, 6]:
    st = np.sin(th_2I)
    chi = np.where(np.abs(st) < 1e-9, np.where(pts_2I[:, 0] > 0, float(d_chk), float(d_chk) * ((-1)**(d_chk-1))),
                   np.sin(d_chk * th_2I) / np.where(np.abs(st) < 1e-9, 1.0, st))
    if abs(float(np.mean(chi))) > 1e-12:
        violations += 1
print("  2I 120-vertex exact spherical 11-design verified (int chi_d = 0 for d=2..6, viol=%d)" % violations)

# Notice: for ANY staple S_a in S^3, cos(theta(U S_a)) = <U, S_a^{-1}>_{R^4}!
# So we can evaluate K_beta(theta(U S_a)) on all 120 points of 2I in one vectorized matrix multiply!
for beta in [0.6678, 0.7218, 0.7600, 0.8000]:
    guard()
    # Check aligned staples on 2I:
    K_al, _, _, r_al = eval_K_r_su2(th_2I, beta)
    w_al = K_al ** 6
    e1_al = float(np.sum(w_al * r_al) / np.sum(w_al))
    # Adversarial search over 500 random & structured 6-staple tuples S in (S^3)^6:
    max_e1 = e1_al
    max_e1_tag = "aligned"
    # Also test: S_1 = I, S_2..S_6 = -I (antipodal!), S_2..S_6 orthogonal, etc.
    struct_S = [
        np.array([[1,0,0,0], [-1,0,0,0], [-1,0,0,0], [-1,0,0,0], [-1,0,0,0], [-1,0,0,0]], dtype=np.float64),
        np.array([[1,0,0,0], [1,0,0,0], [1,0,0,0], [-1,0,0,0], [-1,0,0,0], [-1,0,0,0]], dtype=np.float64),
        np.array([[1,0,0,0], [0,1,0,0], [0,-1,0,0], [0,0,1,0], [0,0,-1,0], [0,0,0,1]], dtype=np.float64),
    ]
    for idx_s, S in enumerate(struct_S):
        dots = np.clip(pts_2I @ S.T, -1.0, 1.0)
        ths = np.arccos(dots)
        Ks, _, _, rs = eval_K_r_su2(ths, beta)
        w = np.prod(Ks, axis=1)
        e1 = float(np.sum(w * rs[:, 0]) / np.sum(w))
        if e1 > max_e1:
            max_e1 = e1; max_e1_tag = "struct_%d" % idx_s
    for _ in range(500):
        # Mix random isotropic and near-aligned staples
        S = rng.normal(size=(6, 4))
        S /= np.linalg.norm(S, axis=1, keepdims=True)
        S[0] = np.array([1.0, 0.0, 0.0, 0.0])
        dots = np.clip(pts_2I @ S.T, -1.0, 1.0)
        ths = np.arccos(dots)
        Ks, _, _, rs = eval_K_r_su2(ths, beta)
        w = np.prod(Ks, axis=1)
        e1 = float(np.sum(w * rs[:, 0]) / np.sum(w))
        if e1 > max_e1:
            max_e1 = e1; max_e1_tag = "random"
    print("  beta=%.4f | aligned E[|r|]=%.6f | max over 503 configs=%.6f (%s) | vs sqrt(2)-1=0.41421" %
          (beta, e1_al, max_e1, max_e1_tag))

# ---------------------------------------------------------------------------
# PART 3: WAIT A SECOND!! CHECK THE FULL SO(3) CONDITIONAL AVERAGE (NO SIGN BIAS!)
#         In M4-7e / M4-7h, we average |r_beta(theta_P)| under mu_{SO(3)}^{full}!
#         What is the WORST-CASE single-link SO(3) conditional average:
#           sup_{S_1..S_6} E_{K^+_beta(U S_1)...K^+_beta(U S_6)}[|r_beta(theta(U S_1))|]  (pure SO(3)!)
#           AND with the exact Z_2 factor: K_beta(sigma_a U S_a) -> ALREADY TESTED ABOVE (K^6)!
#         WAIT: What if we average (1 - |r_beta|)/(1 + |r_beta|) = b_p (Bernoulli open prob!) over the 6-star?!
#         Look at Part 1: E_{K^6}[q_Bern] at beta=0.6678 is 0.4227 < 0.5000!
#         AT beta=0.7218: E_{K^6}[|r|] = 0.3407 < 0.41421 (!!), AND E_{K^6}[q_Bern] = 0.4932 < 0.5000 (!!)!!
# ---------------------------------------------------------------------------
print("\n[PART 3] Check WORST-CASE single-link conditional E[q_Bern] = E[2|r|/(1+|r|)] and E[|r|] at beta=0.7218..0.80:")
# Also check exact 1-link conditional under PURE SO(3) weight prod K_beta^+(U S_a)!
for beta in [0.6678, 0.7218, 0.7500, 0.8000, 0.8500]:
    guard()
    K, Kp, Km, r = eval_K_r_su2(th_g, beta)
    p6_so3 = w_s3 * (Kp ** 6)
    p6_so3 /= np.sum(p6_so3)
    p6_su2 = w_s3 * (K ** 6)
    p6_su2 /= np.sum(p6_su2)
    q_b = (2.0 * r) / (1.0 + r)
    print("  beta=%.4f | SU2(K^6): E[|r|]=%.5f, E[q_B]=%.5f | SO3(K+^6): E[|r|]=%.5f, E[q_B]=%.5f" %
          (beta, float(np.sum(p6_su2 * r)), float(np.sum(p6_su2 * q_b)),
           float(np.sum(p6_so3 * r)), float(np.sum(p6_so3 * q_b))))

# ---------------------------------------------------------------------------
# PART 4: CRITICAL RIGOR CHECK — IN M4-7h, CAN WE CONDITION ON EXTERNAL LINKS U_{-e}
#         TO DOMINATE THE MARGINAL CLOSED-PLAQUETTE FIELD xi_P = 1_{u_P < q_P(U)}
#         BY AN I.I.D. BERNOULLI FIELD?!
#         WAIT: Test directly whether P(xi_P = 1 | xi_{-P}) <= sup_{U_{-e}} E[q_P | U_{-e}]!
#         HOLD ON! CAREFUL!! If we condition on xi_{-P} (the CLOSED indicators of the OTHER 5
#         plaquettes sharing link e!), does knowing xi_{P_2}=1 bias U_e TOWARD theta_{P_2}=0,
#         WHICH ALSO BIASES theta_{P_1} TOWARD 0?!
#         CHECK THAT IMMEDIATELY!! Compute E[q_{P_1} | ALL 5 OTHER PLAQUETTES IN THE STAR ARE CLOSED]!!
# ---------------------------------------------------------------------------
print("\n[PART 4] CRITICAL HONESTY CHECK: Conditioning on xi_{P_2}=...=xi_{P_6}=1 (5 other plaquettes in star CLOSED!):")
print("  Weight on U_e becomes K(U)^6 * q_B(U)^5 (if S_1=...=S_6=I)!!")
for beta in [0.6678, 0.7218, 0.7500, 0.8000]:
    K, Kp, Km, r = eval_K_r_su2(th_g, beta)
    q_b = (2.0 * r) / (1.0 + r)
    # Worst-case conditional prob P(xi_1=1 | xi_2=...=xi_6=1, S_1=...=S_6=I):
    w_cond_q = w_s3 * (K ** 6) * (q_b ** 5)
    p_cond_q = float(np.sum(w_cond_q * q_b) / np.sum(w_cond_q))
    # Same for |r| in M4-7e (weighting by r^5):
    w_cond_r = w_s3 * (K ** 6) * (r ** 5)
    p_cond_r = float(np.sum(w_cond_r * r) / np.sum(w_cond_r))
    print("  beta=%.4f | E[|r| | 5 others weighted by |r|] = %.5f (vs sqrt2-1=0.41421) | E[q_B | 5 others closed] = %.5f (vs 0.5000)" %
          (beta, p_cond_r, p_cond_q))

print("\nSUMMARY: VIOLATIONS=%d, ELAPSED=%.2fs" % (violations, time.time() - t0))
if violations > 0:
    raise SystemExit(1)
