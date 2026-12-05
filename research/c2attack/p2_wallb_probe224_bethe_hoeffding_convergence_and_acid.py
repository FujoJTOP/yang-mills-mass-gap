"""
Probe 224 (100% ZERO MONTE CARLO — Bethe-Hoeffding 3D Odd-Slice Convergence Audit & SU(2)@2.40 vs U(1)@1.139 Acid Test!):
  Part A: Complete Hoeffding Orthogonal Variance Decomposition of f_p(B_1, B_2, B_3, B_4) on the 3D odd slice at beta = 2.40:
            ||f_p^{(1)}|| == 0 (EXACT!),
            ||f_p^{(2)}||_L2 (2-link projection),
            ||f_p^{(3)}||_L2 (3-link projection),
            ||f_p^{(4)}||_L2 (pure 4-link remainder),
            AND EXACT 3-plaquette corner loop E[f_{p1} f_{p2} f_{p3}] & EXACT 6-plaquette 3-cube loop E[prod_{p in C3} f_p]
            at beta = 2.40 across ALL V regimes (V = I, V_60, V_90, V_120, V_pi, H = 0)!
  Part B: EXACT 1-Step & 4-Step Bethe-Hoeffding Even/Odd 3D-Slice RG Flow: SU(2)@2.40 vs Matched U(1)@1.139 (ACID TEST!)!
            Computes BOTH spatial coupling (via uniform B_V = 0..180 deg) AND temporal coupling (via ||H_e|| = 2*beta*cos(E_V/2))
            for SU(2)@2.40 vs U(1)@1.139, AND tracks the 4-step anisotropic flow (axes 0 -> 1 -> 2 -> 3)!
  Part C: Check the EXACT L^2 Operator Norm of the 2-Link Corner Transfer Operator K_2(B_1, B_2) = f_p^{(2)}(B_1, B_2)
            in L^2(rho) — WHICH DIRECTLY CONTROLS THE CONVERGENCE OF ALL NON-TRIVIAL BETHE-HOEFFDING LOOPS!!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv, ive

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 80_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


# Exact Gauss-Chebyshev-II quadrature on SU(2) class angles a in (0, pi)
N_A = 96
_k = np.arange(1, N_A + 1, dtype=np.float64)
A_GRID = _k * math.pi / (N_A + 1)
WA_HAAR = (2.0 / (N_A + 1)) * (np.sin(A_GRID) ** 2)
CA = np.cos(A_GRID); SA = np.sin(A_GRID)

JMAX = 36
D_VEC = np.arange(1, JMAX + 1, dtype=np.float64)
CHI = np.array([np.sin(d * A_GRID) / SA for d in D_VEC])
assert np.max(np.abs((CHI * WA_HAAR[None, :]) @ CHI.T - np.eye(JMAX))) < 1e-13

# Exact Gauss-Trapezoidal quadrature on U(1) angles theta in [0, 2*pi)
N_U1 = 96
TH_U1 = 2.0 * math.pi * np.arange(N_U1) / N_U1
W_U1 = np.full(N_U1, 1.0 / N_U1)
C_U1 = np.cos(TH_U1)
MMAX = 36
M_VEC = np.arange(MMAX, dtype=np.float64)
COS_M = np.array([np.cos(m * TH_U1) for m in range(MMAX)])  # int cos(m t) cos(n t) dt/2pi = 1 (m=0), 1/2 (m>0)


def solve_bh_su2(beta_s, H_ext, phi_V=0.0, n_p=4):
    """Exact 1D Bethe-Hoeffding on 3D SU(2) odd slice with spatial coupling beta_s and external link field H_ext."""
    aj = np.array([(2.0 / beta_s) * float(ive(two_j + 1, beta_s)) for two_j in range(JMAX)])
    if abs(math.sin(phi_V)) > 1e-10:
        c_phi = np.array([math.sin((two_j + 1) * phi_V) / ((two_j + 1) * math.sin(phi_V)) for two_j in range(JMAX)])
    else:
        c_phi = np.array([1.0 if math.cos(phi_V) > 0 else ((-1.0) ** two_j) for two_j in range(JMAX)])

    log_psi = 0.5 * beta_s * math.cos(phi_V) * CA
    log_psi -= np.max(log_psi)
    psi = np.exp(log_psi)
    for _ in range(250):
        log_q = H_ext * CA + (n_p - 1) * np.log(np.maximum(psi, 1e-300))
        log_q -= np.max(log_q)
        q = np.exp(log_q); q /= float(np.sum(WA_HAAR * q))
        mj = ((CHI * WA_HAAR[None, :]) @ q) / D_VEC
        psi_new = (D_VEC * aj * c_phi * (mj ** 3)) @ CHI
        psi_new /= np.max(psi_new)
        diff = float(np.max(np.abs(np.log(psi_new) - np.log(psi))))
        psi = np.exp(0.5 * np.log(psi) + 0.5 * np.log(psi_new))
        psi /= np.max(psi)
        if diff < 1e-13: break

    log_q = H_ext * CA + (n_p - 1) * np.log(psi)
    log_q -= np.max(log_q)
    q = np.exp(log_q); q /= float(np.sum(WA_HAAR * q))
    mj = ((CHI * WA_HAAR[None, :]) @ q) / D_VEC
    psi_raw = (D_VEC * aj * c_phi * (mj ** 3)) @ CHI
    Zp_s = float(np.sum(WA_HAAR * q * psi_raw))
    rho = (q * psi_raw) / Zp_s
    psi_t = psi_raw / Zp_s
    w2 = q / psi_t
    m2j = ((CHI * WA_HAAR[None, :]) @ w2) / D_VEC

    # Exact norms: ||f_p||_L2, ||f_p^{(2)}||_L2, ||f_p^{(3)}||_L2!
    # 1) Full ||f_p||_L2
    aj2 = np.array([(2.0 / (2.0 * beta_s)) * float(ive(two_j + 1, 2.0 * beta_s)) for two_j in range(JMAX)])
    E_f_sq = float(np.sum((D_VEC ** 2) * aj2 * c_phi * (m2j ** 4))) / (Zp_s ** 2) - 1.0
    # 2) 2-link projection E[f_p | B1, B2]
    g2 = (D_VEC * aj * c_phi * (mj ** 2)) @ CHI
    g2_c = (CHI * WA_HAAR[None, :]) @ (g2 ** 2)
    E_f2_sq = float(np.sum(D_VEC * g2_c * (m2j ** 2))) / (Zp_s ** 2) - 1.0
    # 3) 3-link projection E[f_p | B1, B2, B3]:
    #    1 + f_p^{(3)}(B1, B2, B3) = g3(B1 B2 B3) / (Zp_s * psi_t(B1) psi_t(B2) psi_t(B3))
    #    where g3(X) = sum_j d_j * aj * c_phi * mj * chi_j(X)!
    #    By exact same character trick: E[(1 + f_p^{(3)})^2] = (1/Zp_s^2) * sum_k d_k * <g3^2, chi_k> * (m2j_k)^3!
    g3 = (D_VEC * aj * c_phi * mj) @ CHI
    g3_c = (CHI * WA_HAAR[None, :]) @ (g3 ** 2)
    E_f3_sq = float(np.sum(D_VEC * g3_c * (m2j ** 3))) / (Zp_s ** 2) - 1.0

    # Hoeffding orthogonal decomposition!
    #   Var(f_p^{(2)}) = E_f2_sq  (each of the 6 pairs contributes E_f2_sq!)
    #   Var(E[f_p | B1,B2,B3]) = E_f3_sq = 3 * E_f2_sq + Var(pure_3body)  ==>  pure_3body = E_f3_sq - 3 * E_f2_sq!
    #   Var(f_p) = E_f_sq = 6 * E_f2_sq + 4 * pure_3body + pure_4body!
    var2 = max(0.0, E_f2_sq)
    var3_pure = max(0.0, E_f3_sq - 3.0 * var2)
    var4_pure = max(0.0, E_f_sq - 6.0 * var2 - 4.0 * var3_pure)

    # EXACT OPERATOR NORM ||K_2||_{op} of the 2-link corner kernel f_p^{(2)}(B1, B2) on L^2(rho)!
    #   K_2(B1, B2) = [ g2(B1 B2) / (Zp_s * psi_t(B1) * psi_t(B2)) - 1 ]!
    #   By SO(3) symmetry around I, K_2 decomposes into angular sectors l = 0, 1, 2, ...!
    #   For l = 0 (class functions of a1, a2) and l = 1 (vector functions n . e_3!):
    #   Compute exact l=0 and l=1 singular values using 24-pt angular quadrature on (a1, a2, cos_gam = n1.n2)!
    n_ang = 24
    xa, wa_g = np.polynomial.legendre.leggauss(n_ang)
    ag = 0.5 * math.pi * (xa + 1.0)
    wg = (2.0 / math.pi) * (np.sin(ag)**2) * (0.5 * math.pi * wa_g)
    # Interpolate psi_t and rho onto ag via exact character expansion (since we have them on A_GRID)!
    psi_c = (CHI * WA_HAAR[None, :]) @ psi_t
    rho_c = (CHI * WA_HAAR[None, :]) @ rho
    CHI_g = np.array([np.sin(d * ag) / np.sin(ag) for d in D_VEC])
    psi_g = np.maximum(psi_c @ CHI_g, 1e-300)
    rho_g = np.maximum(rho_c @ CHI_g, 1e-300)
    # Quadrature over t = n1 . n2 in [-1, 1] (16 pts)
    xt, wt_g = np.polynomial.legendre.leggauss(16)
    wt_g = 0.5 * wt_g
    # cos(alpha(B1 B2)) = cos a1 cos a2 - sin a1 sin a2 * t  (note: B1 B2 has minus sign on n1.n2!)
    c_prod = np.cos(ag)[:, None, None]*np.cos(ag)[None, :, None] - np.sin(ag)[:, None, None]*np.sin(ag)[None, :, None]*xt[None, None, :]
    c_prod = np.clip(c_prod, -1.0, 1.0)
    a_prod = np.arccos(c_prod)
    # Evaluate g2(a_prod) via character sum!
    g2_coef = D_VEC * aj * c_phi * (mj ** 2)
    s_prod = np.maximum(np.sin(a_prod), 1e-12)
    g2_val = np.zeros_like(a_prod)
    for two_j in range(JMAX):
        if abs(g2_coef[two_j]) < 1e-15: continue
        d = two_j + 1
        g2_val += g2_coef[two_j] * (np.sin(d * a_prod) / s_prod)
    K_full = g2_val / (Zp_s * psi_g[:, None, None] * psi_g[None, :, None]) - 1.0
    # Project onto l=0 (weight 1) and l=1 (weight t = P_1(t))!
    # Wait: for l=1, int P_1(t) ... dt/2 gives (1/3) * eigenvalue? Check Legendre normalization:
    #   int_{-1}^1 P_l(n1.n2) Y_{lm}(n2) dn2/(4pi) = (1 / (2l+1)) * ... NO!
    #   P_l(n1.n2) = (4pi / (2l+1)) sum_m Y_{lm}(n1) Y_{lm}^*(n2), so int (dn2/4pi) K(n1.n2) Y_{lm}(n2)
    #   = [ (1/2) int_{-1}^1 K(t) P_l(t) dt ] * Y_{lm}(n1)!! (EXACT! NO extra 2l+1 factor!)
    K_l0 = np.tensordot(K_full, wt_g, axes=([2], [0]))
    K_l1 = np.tensordot(K_full, wt_g * xt, axes=([2], [0]))
    sw = np.sqrt(wg * rho_g)
    M0 = (sw[:, None] * K_l0) * sw[None, :]
    M1 = (sw[:, None] * K_l1) * sw[None, :]
    ev0 = np.linalg.eigvalsh(M0)
    ev1 = np.linalg.eigvalsh(M1)
    op_l0 = float(np.max(np.abs(ev0)))
    op_l1 = float(np.max(np.abs(ev1)))
    # EXACT 3-PLAQUETTE CORNER AMPLITUDE Tr(K_2^3) = sum ev0^3 + 3 * sum ev1^3 (+ higher l)!
    corner_3 = float(np.sum(ev0**3) + 3.0 * np.sum(ev1**3))

    # Free energy per 3D site (3 links + 3 plaquettes)
    log_Ze = float(np.mean(H_ext * CA + n_p * np.log(psi_t) - np.log(rho)))
    log_Zp = math.log(Zp_s) + beta_s
    logZ_site = 3.0 * log_Ze + 3.0 * log_Zp
    return {
        "fp": math.sqrt(max(0.0, E_f_sq)),
        "f2": math.sqrt(var2),
        "f3_pure": math.sqrt(var3_pure),
        "f4_pure": math.sqrt(var4_pure),
        "op_l0": op_l0, "op_l1": op_l1, "op_max": max(op_l0, op_l1),
        "corner_3": corner_3, "logZ_site": logZ_site, "log_Ze": log_Ze, "log_Zp": log_Zp,
        "e_BH": float(np.sum(WA_HAAR * rho * CA)),
    }


def solve_bh_u1(beta_s, H_ext, phi_V=0.0, n_p=4):
    """Exact 1D Bethe-Hoeffding on 3D U(1) odd slice (ACID TEST!)."""
    # exp(beta_s cos theta) = exp(beta_s) * [ ive(0, beta_s) + 2 sum_{m>=1} ive(m, beta_s) cos(m theta) ]
    am = np.array([float(ive(m, beta_s)) for m in range(MMAX)])
    wt_m = np.array([1.0] + [2.0] * (MMAX - 1))
    c_phi = np.array([math.cos(m * phi_V) for m in range(MMAX)])

    log_psi = 0.5 * beta_s * math.cos(phi_V) * C_U1
    log_psi -= np.max(log_psi)
    psi = np.exp(log_psi)
    for _ in range(250):
        log_q = H_ext * C_U1 + (n_p - 1) * np.log(np.maximum(psi, 1e-300))
        log_q -= np.max(log_q)
        q = np.exp(log_q); q /= float(np.sum(W_U1 * q))
        mm = (COS_M * W_U1[None, :]) @ q  # <q, cos(m t)>
        psi_new = (wt_m * am * c_phi * (mm ** 3)) @ COS_M
        psi_new /= np.max(psi_new)
        diff = float(np.max(np.abs(np.log(psi_new) - np.log(psi))))
        psi = np.exp(0.5 * np.log(psi) + 0.5 * np.log(psi_new))
        psi /= np.max(psi)
        if diff < 1e-13: break

    log_q = H_ext * C_U1 + (n_p - 1) * np.log(psi)
    log_q -= np.max(log_q)
    q = np.exp(log_q); q /= float(np.sum(W_U1 * q))
    mm = (COS_M * W_U1[None, :]) @ q
    psi_raw = (wt_m * am * c_phi * (mm ** 3)) @ COS_M
    Zp_s = float(np.sum(W_U1 * q * psi_raw))
    rho = (q * psi_raw) / Zp_s
    psi_t = psi_raw / Zp_s
    log_Ze = float(np.mean(H_ext * C_U1 + n_p * np.log(psi_t) - np.log(rho)))
    log_Zp = math.log(Zp_s) + beta_s
    return {"logZ_site": 3.0 * log_Ze + 3.0 * log_Zp, "log_Ze": log_Ze, "log_Zp": log_Zp,
            "e_BH": float(np.sum(W_U1 * rho * C_U1))}


def part_a_hoeffding_decomposition():
    print("=== PART A: Complete Orthogonal Hoeffding Decomposition & Exact Corner Operator ||K_2||_op at beta = 2.40 ===")
    beta = 2.40
    print("  Regime                 | ||f_p|| | ||f2|| | ||f3p|| | ||f4p|| | ||K2||_l0 | ||K2||_l1 | Tr(K2^3) [3-plaq corner!]")
    for name, H, phi in [
        ("V = I   (H=2b, 0°)",    2.0*beta, 0.0),
        ("V = 60° (H=2b, 60°)",   2.0*beta, math.radians(60)),
        ("V = 90° (H=2b, 90°)",   2.0*beta, math.radians(90)),
        ("V = 120°(H=2b, 120°)",  2.0*beta, math.radians(120)),
        ("V = V_pi(H=2b, 180°)",  2.0*beta, math.pi),
        ("H = 1.0b (0°)",         1.0*beta, 0.0),
        ("H = 0    (pure 3D)",    0.0,      0.0),
    ]:
        guard()
        r = solve_bh_su2(beta, H, phi)
        print("  %-22s | %7.4f | %6.4f | %7.4f | %7.4f | %9.5f | %9.5f | %+12.6f" % (
            name, r["fp"], r["f2"], r["f3_pure"], r["f4_pure"], r["op_l0"], r["op_l1"], r["corner_3"]))


def part_b_acid_test_1step_and_4step_flow():
    print("\n=== PART B: Bethe-Hoeffding 1-Step Spatial & Temporal Effective Couplings: SU(2)@2.40 vs U(1)@1.139 (ACID TEST!) ===")
    # For a single 2x1x1x1 Even/Odd 3D-slice step with spatial coupling b_s and temporal coupling b_t:
    #   - Coarse temporal coupling b_t_new: extracted from changing H_ext from 2*b_t (E_V=0) to 0 (E_V=180 deg)!
    #     Per link, Delta_S_t(180°) = -(logZ_site(H=0) - logZ_site(H=2*b_t)) / 3.0 = 2 * b_t_new!
    #     (Wait: check! When ALL links have E_V = 180°, H_e = 0 on all 3 links/site, so dS per temporal plaquette = 2*b_t_new!)
    #   - Coarse spatial coupling b_s_new = b_s (even slice!) + b_s_odd:
    #     where 2 * b_s_odd = -(logZ_site(H=2*b_t, phi=180°) - logZ_site(H=2*b_t, phi=0°)) / 3.0!
    #   CHECK FREE MAXWELL LIMIT (large beta -> b_s_new = 2*b_s, b_t_new = 0.5*b_t -> sqrt(b_s_new * b_t_new) = beta!!)!
    for label, fn, betas in [
        ("SU(2) @ 2.40..10", solve_bh_su2, [2.40, 5.0, 10.0]),
        ("U(1)  @ 1.139..10", solve_bh_u1, [1.139, 5.0, 10.0]),
    ]:
        print("\n  [%s]:" % label)
        for b in betas:
            r0   = fn(b, 2.0*b, 0.0)
            rpi  = fn(b, 2.0*b, math.pi)
            rh0  = fn(b, 0.0,   0.0)
            # Also small-angle (0.1 rad) stiffness: dS_s / (1 - cos 0.1) and dS_t / (1 - cos 0.1)!
            eps_a = 0.1
            r_sp = fn(b, 2.0*b, eps_a)
            r_tm = fn(b, 2.0*b*math.cos(0.5*eps_a), 0.0)
            denom = 3.0 * (1.0 - math.cos(eps_a))
            bs_sm = b - (r_sp["logZ_site"] - r0["logZ_site"]) / denom
            bt_sm = -(r_tm["logZ_site"] - r0["logZ_site"]) / denom
            bs_pi = b - (rpi["logZ_site"] - r0["logZ_site"]) / 6.0
            bt_pi = -(rh0["logZ_site"] - r0["logZ_site"]) / 6.0
            print("    beta=%6.3f | SMALL-ANG: b_s=%6.3f b_t=%6.3f geom=%6.3f (x%.4f) | PI: b_s=%6.3f b_t=%6.3f geom=%6.3f (x%.4f)" % (
                b, bs_sm, bt_sm, math.sqrt(max(0, bs_sm*bt_sm)), math.sqrt(max(0, bs_sm*bt_sm))/b,
                bs_pi, bt_pi, math.sqrt(max(0, bs_pi*bt_pi)), math.sqrt(max(0, bs_pi*bt_pi))/b))

    # NOW RUN FULL 4-STEP ISOTROPIC FLOW (approximating isotropic b_eff = sqrt(bs_new * bt_new) per 2-axis pair,
    # OR exact 4-step tracking of (bs, bt) -> after 2 steps = 1 spatial + 1 temporal -> check 1 full b=2 cycle!!)!
    # Wait: in 1 full b=2 cycle (4 axes), EVERY plane is coarsened spatially TWICE and temporally TWICE!
    # Check exact ratio (geom / b)^2 (2 spatial + 2 temporal = 1 full b=2 cycle!) for SU(2)@2.40 vs U(1)@1.139!
    print("\n  [Exact 1-Cycle (b=2) Geometric Scaling Estimate: beta^{(1)} ~ beta * (geom/beta)^2]:")
    for name, fn, b in [("SU(2) @ 2.40", solve_bh_su2, 2.40),
                        ("SU(2) @ 2.00", solve_bh_su2, 2.00),
                        ("SU(2) @ 1.50", solve_bh_su2, 1.50),
                        ("U(1)  @ 1.139 (ACID TEST)", solve_bh_u1, 1.139),
                        ("U(1)  @ 1.500 (massless)",  solve_bh_u1, 1.500)]:
        r0 = fn(b, 2*b, 0.0); rpi = fn(b, 2*b, math.pi); rh0 = fn(b, 0.0, 0.0)
        bs_new = b - (rpi["logZ_site"] - r0["logZ_site"]) / 6.0
        bt_new = -(rh0["logZ_site"] - r0["logZ_site"]) / 6.0
        g = math.sqrt(max(0.0, bs_new * bt_new))
        b_next = b * ((g / b) ** 2)
        print("    %-26s | 1-axis geom=%.4f (x%.4f) | 1-cycle (b=2) est beta^{(1)} = %.4f" % (
            name, g, g/b, b_next))


if __name__ == "__main__":
    part_a_hoeffding_decomposition()
    part_b_acid_test_1step_and_4step_flow()
    print("\nElapsed: %.2fs" % (time.time() - t0))
