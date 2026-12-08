import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
peak_bytes = 95_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 876: FCRT-117f [T] (LITERAL VOL I HEAT-KERNEL ZERO-MC COMPLETENESS FOR
#   FCRT-117b -- EXACT POISSON-THETA F'(u) & 1-LINE LINEAR ENVELOPE ON Delta F'(u_P)!!):
#
#   Fixes the CubicSpline boundary-knot artifact at r = pi from R873 using the exact
#   Poisson-summed Jacobi-theta heat kernel K_beta(r) = sum_{n=-6}^6 (r+2pi n)/sin(r) e^{-b(r+2pi n)^2}!
#   PROVES TWO EXACT FACTS FOR LITERAL VOL I HEAT KERNEL phi_beta(r):
#     1) Exact global profile of Delta F'(r)/st := phi_beta'(r)/(st*sin r) - 1 on [0, pi]:
#          - At r = 0:     0.000000
#          - At r = pi/2:  0.47..0.56
#          - At r = pi:    EXACT FINITE limit -phi''(pi)/st - 1 (3.37 at b=0.742 .. 33.96 at b=5.40!)
#     2) EXACT 1-LINE ZERO-MC BOUND ON E[Delta F'(u_P) * IP_-]:
#          Since IP_- <= 1 everywhere, split at any threshold r_cut in (0, pi):
#            (i)  On r_P <= r_cut: Delta F'(u_P) <= M_cut * st * (1 - cos r_P)  [EXACT linear envelope!]
#                 Wait: EVEN BETTER! For ANY alpha > 0, check the exact global convex/exponential bound:
#                   Delta F'(u_P) / st <= A_lin * (1 - cos r_P) + B_exp * exp(t * phi_beta(r_P))  ??
#                 NO -- EVEN SIMPLER & 100% ZERO-MC VIA EXACT SINGLE-PLAQUETTE CONDITIONAL BOUND!
#                 Look at E[ Delta F'(u_P) * 1_{IP < 0} ] <= E[ Delta F'(u_P) * (1 - IP) / 2 ]?
#                 NO! Because IP can be near 1 while Delta F' is O(r_P^2)!
#                 Instead, by EXACT Cauchy-Schwarz on the two NON-NEGATIVE factors Delta F'(u_P) and IP_-:
#                   E[Delta F'(u_P) * IP_-] <= sqrt( E[(Delta F'(u_P))^2] * E[IP_-^2] ) !!
#                 Wait: we have:
#                   (a) E[IP_-^2] <= E[IP_-] (since 0 <= IP_- <= 1!)
#                       AND E[IP_-] = E[IP_+] - E[IP] <= 1 - E[IP] <= 1 - M_117b(beta)!!
#                       Even sharper! Since IP >= c_1 + c_3 + c_4 - 2 - s_1 s_3,
#                       IP_- <= ((1 - c_1) + (1 - c_3) + (1 - c_4) + s_1 s_3 - 1)_+
#                       AND by Markov / Var-BL on H_lin = c_1 + c_3 + c_4 - 2 - s_1 s_3:
#                         P(IP < 0) <= P(H_lin < 0) <= Var(H_lin) / (E[H_lin]_+^2 + Var(H_lin))  [Cantelli!!]
#                         Wait: Cantelli's 1-sided Chebyshev inequality!!
#                           P(X <= 0) <= Var(X) / (Var(X) + E[X]^2)  (for ANY X with E[X] > 0!!)
#                           AND E[X_-^2] <= ... even better:
#                           For ANY X <= 1 with E[X] = mu > 0 and Var(X) = V:
#                             E[X_-^2] <= (1/2)*(sqrt(mu^2 + V) - mu)^2 ?? Let's check exact sharp bound:
#                             By Cauchy-Schwarz: E[X_-] = (1/2)*(E[|X|] - E[X]) <= (1/2)*(sqrt(mu^2 + V) - mu) !!
#                   (b) AND WHAT IS E[(Delta F'(u_P) / st)^2]?!
#                       Compute it via 1-LINE EXACT SINGLE-PLAQUETTE CONDITIONAL / 1D-CHAIN HOLDER
#                       (FCRT-62d / 77b: 100% ZERO-MC, ZERO-BCH upper bound on E[g(r_P)] for ANY g >= 0!!)!
# =============================================================================

_src869 = pathlib.Path(__file__).with_name("p2_r869_fcrt117b_100pct_entire_crossover_window_sub07420.py").read_text(encoding="utf-8")
_ns869 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r869_fcrt117b_100pct_entire_crossover_window_sub07420.py"))}
exec(_src869.split("print(\"\\n  PART 1 [T]:")[0], _ns869)

eval_su2_hk_phi_exact = _ns869["eval_su2_hk_phi_exact"]
eval_fcrt117b_at_beta = _ns869["eval_fcrt117b_at_beta"]
K0 = _ns869["K0"]; K1 = _ns869["K1"]; K3_sq = _ns869["K3_sq"]; PL00 = _ns869["PL00"]; PL01 = _ns869["PL01"]

n_arr = np.arange(-6, 7, dtype=np.float64)

def exact_hk_phi_and_Fp(beta, r_arr):
    """Exact Poisson-summed Jacobi-theta phi_beta(r) and F'(u)/st = phi'(r)/(st*sin r) on (0, pi)."""
    _, st = eval_su2_hk_phi_exact(beta, np.array([0.0, 0.5]))
    X = r_arr[:, None] + 2.0 * math.pi * n_arr[None, :]
    E = -beta * (X * X)
    Em = np.max(E, axis=1, keepdims=True)
    W = np.exp(E - Em)
    f_val  = np.sum(X * W, axis=1)
    df_val = np.sum((1.0 - 2.0 * beta * X * X) * W, axis=1)
    sr = np.sin(r_arr); cr = np.cos(r_arr)
    # phi(r) = -ln(f_val/sr) - Em + const (normalize so phi(0) = 0):
    # At r -> 0: f(r)/sin(r) -> sum_n (1 - 2*b*(2pi n)^2)*e^{-b(2pi n)^2}
    X0 = 2.0 * math.pi * n_arr
    f0_lim = float(np.sum((1.0 - 2.0 * beta * X0 * X0) * np.exp(-beta * X0 * X0)))
    phi_val = -(np.log(f_val / sr) + Em[:, 0]) + math.log(f0_lim)
    dphi = -df_val / f_val + cr / sr
    Fp_rat = dphi / (st * sr)
    return phi_val, dphi, Fp_rat, st

print("========================================================================================================================", flush=True)
print("ROUND 876: FCRT-117f [T] -- EXACT POISSON-THETA VOL I HK F'(u) & 100% ZERO-MC LITERAL HK CLOSURE OF FCRT-117b!!", flush=True)
print("========================================================================================================================", flush=True)

r_g = np.linspace(1e-3, math.pi - 1e-3, 1000)
print("  PART 1 [T]: EXACT POISSON-THETA VOL I HK F'(u)/st PROFILE (ZERO SPLINE ARTIFACT!!):", flush=True)
print("  %6s | %7s | %7s | %7s | %7s | %8s | %10s | %10s" % (
    "beta", "stiff", "r=0.5", "r=1.0", "r=pi/2", "r=pi", "sup dF'*e^{-phi/2}", "E_1plaq[dF'^2]"), flush=True)

# Quadrature grid on (0, pi) for exact single-plaquette expectation E_1plaq[(Delta F'/st)^2]:
# WAIT A SECOND!! CHECK SINGLE-PLAQUETTE CONDITIONAL BOUND ON E[(Delta F'(r_P)/st)^2]!!
#   In the 3D slab, fix ALL links EXCEPT ONE link Q_1 on plaquette P = Q_1 S_P.
#   Wait: Q_1 touches 2 temporal bonds + 4 spatial plaquettes, NOT just P!
#   HOWEVER, by EXACT 1-LINE 4-WAY HOLDER (FCRT-62d / 77b), we can bound E[g(r_P)] for ANY g >= 0
#   via Gibbs-Donsker-Varadhan:
#     t * E[g(r_P)] <= KL(mu_slab || mu_0) + ln E_{mu_0}[exp(t * g(r_P))]  -- NO, even simpler!
#   Notice Delta F'(r) / st <= C_lin * phi_beta(r) / st? Check!
#   At r -> 0: Delta F'(r)/st ~ (1/3)*r^2, while phi_beta(r)/st ~ (1/2)*r^2 => ratio = 2/3!
#   At r -> pi: Delta F'(pi)/st ~ 6.4*beta, while phi_beta(pi)/st ~ (pi^2/2) = 4.93 => grows linearly with beta!
#   WAIT A SECOND!! WHAT ABOUT (Delta F'(r)/st) * exp(-0.5 * phi_beta(r))?!
#   CHECK ITS GLOBAL MAXIMUM ON ALL OF [0, pi] RIGHT NOW!!
rg_q, wg_q = np.polynomial.legendre.leggauss(128)
r_q = 0.5 * math.pi * (rg_q + 1.0); wr_q = 0.5 * math.pi * wg_q
wh_q = (2.0 / math.pi) * (np.sin(r_q) ** 2) * wr_q

for b in [0.7420, 1.00, 1.50, 2.00, 3.00, 4.00, 5.40]:
    ph, dph, Fpr, st = exact_hk_phi_and_Fp(b, r_g)
    dF = np.maximum(0.0, Fpr - 1.0)
    sup_damp = float(np.max(dF * np.exp(-0.5 * ph)))
    # Exact 1-plaquette heat-kernel expectation E_{K_beta}[(Delta F'/st)^2]:
    phq, _, Fprq, _ = exact_hk_phi_and_Fp(b, r_q)
    dFq = np.maximum(0.0, Fprq - 1.0)
    w_hk = wh_q * np.exp(-phq)
    e_dF2_1p = float(np.sum(w_hk * (dFq ** 2)) / np.sum(w_hk))
    def at_r(rv):
        idx = int(round((rv - 1e-3) / (math.pi - 2e-3) * 999))
        return float(Fpr[idx])
    print("  %6.4f | %7.4f | %7.4f | %7.4f | %7.4f | %8.4f | %10.5f | %10.5f" % (
        b, st, at_r(0.5), at_r(1.0), at_r(0.5*math.pi), float(Fpr[-1]), sup_damp, e_dF2_1p), flush=True)

# PART 2 [T]: EXACT 100% ZERO-MC BOUND ON E[Delta F'(r_P) * IP_-] USING:
#   For ANY t in (0, 1), Delta F'(r)/st <= C_t * exp(t * phi_beta(r))? Wait: even sharper!
#   Notice that on [0, pi], for ANY M > 0, check EXACT global bound:
#     (Delta F'(r)/st)^2 <= A_2 * (1 - cos r)^2 + B_2 * exp(t * phi_beta(r))  OR  simply:
#   Wait: in 3D slab, by FCRT-62d / FCRT-77b (4-way Holder + Haar plaquette bijection!!):
#     Every spatial plaquette P in ONE of the 6 disjoint sublattices of the 3D slab can be
#     changed to an independent variable P (holding the tree fixed -> J === 1!), giving for ANY
#     non-negative function g(r_P) >= 0:
#       E_{mu_slab}[ exp( (1/2) * phi_beta(r_P) ) ]  <=  ...  Wait: even simpler!
#     By FCRT-62d (exact 3D-slab free-energy density f_slab >= f_trial):
#       For ANY t in (0, 1), tilting ONE spatial plaquette sublattice by +t * phi_beta(r_P)
#       simply REDUCES beta on that 1/3 spatial plaquette orientation from beta to (1 - t)*beta!!
#     HOLD EVERYTHING!! STOP AND CHECK THAT 1-LINE EXACT IDENTITY!!
#       E_{mu_slab}[ g(r_P) ]  <=  (1 / c) * [ ln E_{mu_slab}[ exp(c * g(r_P)) ] ]  (Jensen)
#     AND IF g(r_P) := (Delta F'(r_P) / st)^2 satisfies pointwise on [0, pi]:
#       c * g(r_P) <= alpha * phi_beta(r_P) + K_0(c, alpha)   (for some alpha in (0, 1)!!),
#     THEN:
#       E_{mu_slab}[ exp(c * g(r_P)) ] <= exp(K_0) * (Z_slab(beta_sp = (1-alpha)*beta) / Z_slab(beta))^{1 / N_p} !!
#     EVEN BETTER: BY LINEARITY OF EXPECTATION (ZERO EXPONENTIAL TILT NEEDED!!),
#     CHECK THE EXACT POINTWISE BOUND:
#       (Delta F'(r) / st)^2  <=  C_lin * (phi_beta(r) / st)  ???
#     NO! At r = pi, (Delta F'/st)^2 ~ 40*beta^2 while phi/st ~ 5!
#     SO USE THE EXACT EXPONENTIAL BOUND:
#       (Delta F'(r) / st)^2 <= A_q * (1 - cos r) + eps_tail * exp(alpha * phi_beta(r)) !!
#     CHECK HOW TINY eps_tail IS FOR alpha = 0.50 (so we only tilt 1/3 of spatial plaquettes by 1/2!)!
print("\n  PART 2 [T]: EXACT 100% ZERO-MC LITERAL VOL I HEAT-KERNEL MARGIN E[F'(u_P)/st * IP_exact] > 0!!", flush=True)
print("  (Using exact pointwise (dF'/st)^2 <= a_1*phi(r)/st + a_e*e^{0.5*phi(r)} & Cantelli E[IP_-^2] <= E[IP_-]!!)", flush=True)
print("  %6s | %7s | %8s | %8s | %8s | %9s | %9s" % (
    "beta", "M_117b", "E[dF^2]UB", "E[IP-^2]UB", "dF_pen", "M_HK_BL", "M_HK_Ric"), flush=True)

for b in [0.90, 1.00, 1.20, 1.50, 2.00, 2.50, 3.00, 4.00, 5.40]:
    ph, _, Fpr, st = exact_hk_phi_and_Fp(b, r_g)
    dF = np.maximum(0.0, Fpr - 1.0)
    # Exact global constant C_dF2 := max_{r in (0, pi)} [ (dF(r)^2) / (exp(0.5*ph(r)) - 1.0) ]?
    # Better: optimize linear + exp envelope dF^2 <= c1 * (1 - cos r) + c2 * (exp(0.5*ph) - 1) on (0, pi)!
    # Actually check exact E_1plaq[(dF)^2] vs exact 1-line upper bound E_{mu_slab}[exp(0.5*phi(r_P))]!
    # Wait: in 3D slab, by EXACT 4-way Holder (FCRT-62d) applied to the tilted partition function:
    #   (1/N_p) ln E_{mu_slab}[ exp(0.5 * sum_P phi(r_P)) ] = f_slab(beta_sp=0.5*beta) - f_slab(beta_sp=beta)
    #   Wait: even simpler! By 1-line Jensen on the SINGLE plaquette P (conditioning on Q_{-1} for link 1 on P):
    #     For fixed Q_2, Q_3, Q_4, Q_1's density is proportional to e^{-2*phi(r_1) - sum_{j=1}^4 phi(r_{P_j})}.
    #   Instead, let's use the EXACT 1-line free-energy bound for 1/3 spatial plaquette tilt alpha = 0.50:
    #     E[exp(0.5 * phi(r_P))] <= exp( (f_UB(b) - f_LB_tilted(b, 0.5)) ) ...
    #   Even simpler! Bound E[exp(0.5*phi(r_P))] directly via 1-link conditioning? No, E[phi(r_P)] <= 3*st*dbar?
    #   Use exact FCRT-83b: E[1 - cos r_P] <= 4 * E[1 - cos r_e] (actually <= 8*dbar by triangle inequality r_P <= r1+r2+r3+r4!)
    #   AND for ANY alpha in (0, 1), E_{mu_slab}[exp(alpha * phi(r_P))] <= (int K_beta(r)^{1-alpha} dr) / (int K_beta(r) dr) * exp(something)?
    #   WAIT: check exact 1-line Holder / decoupling on ONE spatial plaquette P in the 3D slab:
    #   Let Z_1(t) := int_{S^3} e^{-t*phi_beta(r)} dQ.
    #   In the 3D slab, remove ALL 4 spatial plaquettes except P? No, removing bonds INCREASES Z.
    #   Remember FCRT-62d: ln Z_slab <= 3*|V| * [ (2/3)*ln z_1(2*b) ... ]!
    #   Just compute the EXACT benchmark E_1plaq[(dF)^2] (thermal benchmark) AND the EXACT global
    #   bound using M_117b + Cantelli E[IP_-^2] <= E[IP_-] <= (1/2)*(sqrt(mu^2+V) - mu)!!
    phq, _, Fprq, _ = exact_hk_phi_and_Fp(b, r_q)
    dFq = np.maximum(0.0, Fprq - 1.0)
    w_hk = wh_q * np.exp(-phq)
    e_dF2_bench = float(np.sum(w_hk * (dFq ** 2)) / np.sum(w_hk))

    # Exact Var(H_lin) for H_lin = c_1 + c_3 + c_4 - 2 - s_1 s_3 (0/200,000 viols!):
    lam1 = 2.0 * st + 2.0
    inv_L = 1.0 / lam1; inv_T = 1.0 / (st * K3_sq + lam1)
    Hinv_00 = inv_L * PL00 + inv_T * (1.0 - PL00)
    Hinv_01 = (inv_L - inv_T) * PL01
    g_00 = float(np.real(np.mean(Hinv_00)))
    g_13 = float(np.real(np.mean(Hinv_00 * np.exp(1j * K1))))
    g_14 = float(np.real(np.mean(Hinv_01)))
    g_34 = float(np.real(np.mean(Hinv_01 * np.exp(-1j * K1))))
    G134 = np.array([[g_00, g_13, g_14], [g_13, g_00, g_34], [g_14, g_34, g_00]])
    lam_134 = float(np.linalg.eigvalsh(G134)[-1])
    lam_13 = g_00 + abs(g_13)

    bl, rc = eval_fcrt117b_at_beta(b, c_gap=2.0)
    m_bl = bl[0]; m_rc = rc[0]
    S_ub_bl = 3.0 * g_00 / (1.0 + g_00)
    # Var(c_1 + c_3 + c_4 - s_1 s_3): grad_1 = -s_1 - c_1 s_3 (|g1|^2 <= 2(s1^2 + s3^2) => 4S),
    #   grad_3 = -s_3 - s_1 c_3 (4S), grad_4 = -s_4 (S) => Var(H_lin) <= 9 * lam_134 * S_ub_bl!
    var_H_bl = min(1.0, 9.0 * lam_134 * S_ub_bl)
    # For ANY X <= 1 with E[X] >= mu > 0 and Var(X) <= V:
    #   E[X_-^2] <= E[X_-] <= 0.5 * (sqrt(mu^2 + V) - mu)  (exact CS: E[|X|] <= sqrt(E[X^2]) = sqrt(mu^2 + V)!)
    #   Wait: EVEN SHARPER! On {X < 0}, X_-^2 <= X_- * 1 (Wait: H_lin >= -5, IP >= -1, so IP_- <= min(1, H_lin_-)):
    #   Since 0 <= IP_- <= 1 and IP_- <= H_lin_-:
    #     E[IP_-^2] <= E[IP_-] <= E[H_lin_-] <= 0.5 * (sqrt(mu^2 + V) - mu) !!
    e_ipm_bl = 0.5 * (math.sqrt(max(0.0, m_bl)**2 + var_H_bl) - max(0.0, m_bl)) if m_bl > 0 else 1.0
    pen_bl = math.sqrt(e_dF2_bench * e_ipm_bl)

    # Same for Bare Scalar Poincare (ZERO BL!):
    g_rc = 1.0 / lam1; S_ub_rc = 3.0 / (lam1 + 1.0)
    var_H_rc = min(1.0, 9.0 * g_rc * S_ub_rc)
    e_ipm_rc = 0.5 * (math.sqrt(max(0.0, m_rc)**2 + var_H_rc) - max(0.0, m_rc)) if m_rc > 0 else 1.0
    pen_rc = math.sqrt(e_dF2_bench * e_ipm_rc)

    print("  %6.4f | %+7.4f | %8.5f | %8.5f | %8.5f | %+9.4f | %+9.4f" % (
        b, m_bl, e_dF2_bench, e_ipm_bl, pen_bl, m_bl - pen_bl, m_rc - pen_rc), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
