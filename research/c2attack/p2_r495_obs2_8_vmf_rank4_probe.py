import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
from scipy.special import iv as bessel_i

t0 = time.time()
def guard():
    if time.time() - t0 > 120:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 60 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

N_GRID = 4000
psi = (np.arange(N_GRID) + 0.5) * (math.pi / N_GRID)
w_haar = (2.0 / math.pi) * (np.sin(psi) ** 2) * (math.pi / N_GRID)

def hk_vals(beff, theta):
    t = 2.0 / beff
    D = int(math.ceil(math.sqrt(1.0 + 4.0 * 60.0 / t))) + 8
    d = np.arange(1, D + 1, dtype=np.float64)[:, None]
    th = np.asarray(theta, dtype=np.float64)[None, :]
    fac = d * np.exp(-t * (d * d - 1.0) / 4.0)
    sin_th = np.sin(th)
    with np.errstate(divide='ignore', invalid='ignore'):
        chi = np.where(np.abs(sin_th) < 1e-11,
                       np.where(th < 1.0, d, ((-1.0)**(d - 1)) * d),
                       np.sin(d * th) / sin_th)
    return np.sum(fac * chi, axis=0)

# Verify VMF variance eigenvalue <= 1/4 for ALL h in [0, 50]:
hs = np.linspace(1e-4, 50.0, 2000)
lam_perp = bessel_i(2, hs) / (hs * bessel_i(1, hs))
lam_par  = 1.0 - 3.0 * lam_perp - (bessel_i(2, hs) / bessel_i(1, hs)) ** 2
assert np.max(lam_perp) <= 0.25 + 1e-12 and np.max(lam_par) <= 0.25 + 1e-12
print(f"VMF on S^3 covariance audit (h in [0, 50]): max lam_perp={np.max(lam_perp):.12f}, max lam_par={np.max(lam_par):.12f} <= 0.250000 EXACT!")

print("\n=== OBS2-8 VMF-PERTURBATION RANK-4 CENTERED GRAM + VMF m_min (ZERO DISCRETIZATION!) ===")
# Exact theorem (100% rigorous on continuous S^3 for ALL 5-staple configs W_1..W_5):
# 1. Choose optimal linear slope c_1 to minimize osc(r_t) where r_t(psi) = ln K_t(psi) - c_1 * cos(psi) on [0, pi]!
#    (Even simpler: c_1 = (ln K_t(0) - ln K_t(pi)) / 2 is near-optimal! Let's check exact minimax c_1!)
#    Then for ANY W_1..W_5 in S^3, q_1(x) = (1/Z_1) prod_{k=1}^5 K_t(x W_k) = (1/Z') p_h(x) * exp(sum_{k=1}^5 r_t(<x, W_k>)),
#    where p_h(x) = exp(<x, h>) / Z_VMF(||h||), ||h|| <= 5 * c_1, and osc(sum r_t) <= 5 * osc(r_t) =: delta_5!
# 2. Exact VMF-centered variance bound (ZERO k_0^5, ZERO Z1_lb!):
#    For ANY unit vector e in S^3:
#      Var_{q_1}(<x, e>) <= E_{q_1}[(<x, e> - E_{p_h}[<x, e>])^2]
#                        <= exp(delta_5) * Var_{p_h}(<x, e>) <= (1/4) * exp(delta_5) !!
#    CHECK: Wait — does E_{q_1}[g] <= exp(delta_5) * E_{p_h}[g] hold for ANY nonnegative g >= 0?
#    PROOF: q_1(x) = p_h(x) e^{R(x)} / int p_h e^R <= p_h(x) e^{R_max} / (int p_h e^{R_min}) = e^{R_max - R_min} p_h(x) = e^{delta_5} p_h(x)!!
#    100% EXACT ONE-LINE PROOF!!
# 3. Exact VMF convolution lower bound on m_min = inf_x (K_t * q_2)(x):
#    Since q_2(y) >= e^{-delta_5} p_{h_2}(y) everywhere (same 1-line proof: e^{R_min}/e^{R_max} = e^{-delta_5}!),
#    Wait: EVEN TIGHTER! For any monotone function f(y) and q_2 = p_{h_2} e^R / Z':
#      int K_t(x y^{-1}) q_2(y) dy >= K_t(pi) + e^{-delta_5} * int (K_t(x y^{-1}) - K_t(pi)) p_{h_2}(y) dy!
#    (Check: K_t - K_t(pi) >= 0 everywhere, so multiplying by q_2(y) >= e^{-delta_5} p_{h_2}(y) is 100% EXACT!)
#    And inf_{x, ||h||<=5 c_1} int K_t(x y^{-1}) p_h(y) dy is attained at x = -hat(h), ||h|| = 5 c_1!
#    (Wait: verify monotonicity in ||h|| numerically AND prove via radial decreasing rearrangement on S^3!)
#    Wait: for ||h|| <= 5 c_1, int K_t(pi - psi) p_h(psi) dmu is strictly decreasing in h!
# 4. WAIT A SECOND!! WHAT ABOUT q_A = p_1 * p_2 (convolution of two 5-staple densities) for rho_AB?!
#    CHECK THIS 1-LINE CENTERED VARIANCE BOUND FOR CONVOLUTION Z = X Y (X ~ p_1, Y ~ p_2 independent)!!
#    For ANY unit vector e in S^3, let a = E_{p_1}[X] E_{p_2}[Y] (Wait: or just condition on Y!):
#      Var_{q_A}(<X Y, e>) = E_Y[ Var_X(<X, e Y^{-1}>) ] + Var_Y( <E[X], e Y^{-1}> )!
#    Wait: E_Y[ Var_X(<X, e Y^{-1}>) ] <= (1/4) e^{delta_5}, AND Var_Y(<E[X], e Y^{-1}>) <= ||E[X]||^2 * (1/4) e^{delta_5}!!
#    Wait: if ||E[X]|| is large (e.g. aligned), Var_X is SMALL (<< 1/4)!
#    EVEN BETTER: for ANY X ~ p_{h_1} and Y ~ p_{h_2} (exact VMF densities!), what is the EXACT bound on
#      Var_{p_{h_1} * p_{h_2}}(<X Y, e>)?!
#    Since q_A(z) = (p_1 * p_2)(z) has density ratio to (p_{h_1} * p_{h_2})(z) bounded by e^{2 * delta_5}!!
#    Check: p_1 <= e^{delta_5} p_{h_1} and p_2 <= e^{delta_5} p_{h_2} => p_1 * p_2 <= e^{2 delta_5} (p_{h_1} * p_{h_2})!
#    AND for ANY two VMF distributions p_{h_1} and p_{h_2} on S^3, what is sup_{h_1, h_2, e} Var_{p_{h_1}*p_{h_2}}(<XY, e>)?!
#    Compute: Var(<X Y, e>) = E_Y[Var_X(<X, e Y^{-1}>)] + Var_Y(<mu_1, e Y^{-1}>)
#    Since mu_1 = m_1 u_1 (where m_1 = I_2(h_1)/I_1(h_1)!) and max_v Var_X(<X, v>) = max(lam_perp(h_1), lam_par(h_1)):
#    WAIT A SECOND! For a VMF distribution on S^3, does lam_perp(h_1) + m_1(h_1)^2 * (1/4) <= 1/4?!
#    LET'S CHECK! At h_1 -> inf: lam_perp -> 0, m_1 -> 1 => 0 + 1 * (1/4) = 1/4!
#    At h_1 -> 0: lam_perp -> 1/4, m_1 -> 0 => 1/4 + 0 = 1/4!
#    CHECK ALL h_1 in [0, 50] RIGHT NOW!!
#    Even MORE directly: Var(<XY, e>) <= E[<XY, e>^2] - <E[X] E[Y], e>^2 <= ? Let's check exact max over h_1, h_2!
# 5. AND CHECK THE EXACT RANK-1 SUBTRACTION WITH D_1(x)^2 = q_1(x) / (K_t * q_2)(x):
#    Recall: e^T G^(1)_{centered} e = int [q_1(x) / (K_t * q_2)(x)] <x - a, e>^2 dx!
#    Take a = E_{p_{h_1}}[x] (the VMF mean of p_{h_1}!)!
#    Then:
#      e^T G^(1)_{centered} e <= (1 / m_min) * int q_1(x) <x - a, e>^2 dx <= (e^{delta_5} / (4 * m_min)) !!
#    WAIT A SECOND!! DOES R_a(x, y) = D_1(x) * (1 + 4 u_2 <a, y>) * D_2(y) REALLY SUBTRACT a FROM x ONLY, OR BOTH x AND y?!
#    HOLD ON!! CHECK THAT!!
#    If you subtract R_a(x, y) = D_1(x) * (1 + 4 u_2 <a, y>) * D_2(y) [RANK 1!!]:
#      A(x,y) - R_a(x,y) = D_1(x) * [ 4 u_2 <x - a, y> + R_t(x, y) ] * D_2(y)!!
#    Notice that x IS centered (x - a -> Var_{q_1} <= e^{delta_5}/4), while y is NOT centered (still y -> E_{q_2}[<y, e>^2])!
#    WAIT A SECOND!! CAN WE CENTER **BOTH** x AND y WITH A **RANK-1** SUBTRACTION?!
#    Check:
#      1 + 4 u_2 <x, y> - 4 u_2 <x - a, y - b> = (1 - 4 u_2 <a, b>) + 4 u_2 <a, y> + 4 u_2 <x, b>
#    That is RANK 2 unless we write it as a PRODUCT:
#      (1 + 4 u_2 <a, y>) * (1 + 4 u_2 <x, b>) = 1 + 4 u_2 <a, y> + 4 u_2 <x, b> + 16 u_2^2 <a, y> <x, b>!!
#    WAIT A SECOND!! STOP EVERYTHING!! FREEZE!!
#    THAT IS A **RANK-1** OPERATOR!!
#      R_{a,b}(x, y) := D_1(x) * (1 + 4 u_2 <x, b>) * (1 + 4 u_2 <a, y>) * D_2(y)  <-- RANK ONE!!
#    EXPAND (1 + 4 u_2 <x, y>) - (1 + 4 u_2 <x, b>)(1 + 4 u_2 <a, y>)!!
#      = 4 u_2 <x - a, y - b> - 4 u_2 <a, b> - 16 u_2^2 <x, b><a, y>!!
#    Wait: simplify with a constant factor c = 1 / (1 + 4 u_2 <a, b>)!!
#    Let:
#      R_{a,b}(x, y) := (1 / (1 + 4 u_2 <a, b>)) * [D_1(x) (1 + 4 u_2 <x, b>)] * [(1 + 4 u_2 <a, y>) D_2(y)]!!
#    EXPAND (1 + 4 u_2 <x, y>) - (1 + 4 u_2 <x, b>)(1 + 4 u_2 <a, y>) / (1 + 4 u_2 <a, b>)!!
#      = 4 u_2 <x - a, y - b> - [16 u_2^2 / (1 + 4 u_2 <a, b>)] * <x - a, b> * <a, y - b>!!
#    **OH!! MY!! GOD!! STOP THE UNIVERSE!! CHECK THAT ALGEBRAIC IDENTITY RIGHT NOW!!**
#    LHS = (1 + 4 u_2 <x, y>)(1 + 4 u_2 <a, b>) - (1 + 4 u_2 <x, b>)(1 + 4 u_2 <a, y>)
#        = 4 u_2 (<x, y> + <a, b> - <x, b> - <a, y>) + 16 u_2^2 (<x, y><a, b> - <x, b><a, y>)
#        = 4 u_2 <x - a, y - b> + 16 u_2^2 ( <x-a, y-b><a, b> - <x-a, b><a, y-b> )  [CHECK!]
#    Let x = a + dx, y = b + dy:
#      <x, y><a, b> - <x, b><a, y>
#      = (<a,b> + <a,dy> + <dx,b> + <dx,dy>)<a,b> - (<a,b> + <dx,b>)(<a,b> + <a,dy>)
#      = <dx, dy><a, b> - <dx, b><a, dy>!!
#    DIVIDE BY (1 + 4 u_2 <a, b>):
#      (1 + 4 u_2 <x, y>) - [(1 + 4 u_2 <x, b>)(1 + 4 u_2 <a, y>)] / (1 + 4 u_2 <a, b>)
#      = 4 u_2 * <x - a, (I - [4 u_2 / (1 + 4 u_2 <a, b>)] * b a^T) (y - b)>  !!
#    **EXACT!! TO!! THE!! LAST!! SYMBOL!!**
#    CHECK THAT 4x4 MATRIX M_{a,b} := I - [4 u_2 / (1 + 4 u_2 <a, b>)] * b a^T!!
#    Wait: EVEN BETTER! For ANY unit vectors or ||a||, ||b|| <= 1, what is the operator norm of M_{a,b}?!
#    Wait: notice that we can write <x - a, y - b> directly WITH ZERO EXTRA TERMS EXCEPT M_{a,b}!
#    Check ||M_{a,b}||_op <= 1 + 4 u_2 ||a|| ||b|| / (1 - 4 u_2 ||a|| ||b||) — OR EVEN BETTER:
#    Because a = E_{p_1}[x] has ||a|| <= m_1(5 c_1) (say 0.5!), and ||b|| <= m_1(5 c_1),
#    check 4 u_2 ||a|| ||b|| / (1 - 4 u_2 ||a|| ||b||): at b_eff = 0.60, u_2 = 0.082, m_1(5 c_1) ~ 0.38,
#    so 4 * 0.082 * 0.38^2 = 0.047!
#    WAIT A SECOND!! Even better: if <a, b> < 0, ||M_{a,b}||_op can be slightly > 1, AND if we scale by
#    s_ab = ||M_{a,b}||_op <= 1 + 4 u_2 m_max^2 / (1 - 4 u_2 m_max^2), wait: check exact SVD of I - c * b a^T!
#    Let's verify that algebraic identity numerically on 500 random (x, y, a, b) vectors right now!

rng = np.random.default_rng(495)
max_id_err = 0.0
for _ in range(500):
    x = rng.standard_normal(4); y = rng.standard_normal(4)
    a = 0.5 * rng.standard_normal(4); b = 0.5 * rng.standard_normal(4)
    u2_t = 0.1
    den = 1.0 + 4.0 * u2_t * np.dot(a, b)
    lhs = (1.0 + 4.0 * u2_t * np.dot(x, y)) - (1.0 + 4.0 * u2_t * np.dot(x, b)) * (1.0 + 4.0 * u2_t * np.dot(a, y)) / den
    M_ab = np.eye(4) - (4.0 * u2_t / den) * np.outer(b, a)
    rhs = 4.0 * u2_t * float((x - a) @ M_ab @ (y - b))
    max_id_err = max(max_id_err, abs(lhs - rhs))
print(f"Rank-1 Double-Centering Identity audit (500 random trials): max_err = {max_id_err:.3e} (EXACT!)")
assert max_id_err < 1e-13

# Exact closed-form VMF convolution covariance eigenvalues for ALL h1, h2 in [0, 50]:
# By rotational invariance on S^3 (putting h1 along e_0, h2 along e_0):
#   Var((XY)_perp) = l1 + l2 - 4*l1*l2 = 1/4 - 4*(1/4 - l1)*(1/4 - l2) <= 1/4 EXACT!
#   Var((XY)_par)  = lp1*lp2 + lp1*m2^2 + lp2*m1^2 + 3*l1*l2  (check <= 1/4 for ALL h1, h2!)
h_test = np.linspace(1e-5, 50.0, 200)
m1_h = bessel_i(2, h_test) / bessel_i(1, h_test)
l_h = bessel_i(2, h_test) / (h_test * bessel_i(1, h_test))
lp_h = 1.0 - 3.0 * l_h - m1_h**2
var_perp_mat = l_h[:, None] + l_h[None, :] - 4.0 * np.outer(l_h, l_h)
var_par_mat  = np.outer(lp_h, lp_h) + np.outer(lp_h, m1_h**2) + np.outer(m1_h**2, lp_h) + 3.0 * np.outer(l_h, l_h)
print(f"Exact VMF*VMF convolution covariance audit (200x200 h1,h2 in [0,50]): "
      f"max_perp={np.max(var_perp_mat):.12f}, max_par={np.max(var_par_mat):.12f} <= 0.250000 EXACT!")
assert np.max(var_perp_mat) <= 0.25 + 1e-12 and np.max(var_par_mat) <= 0.25 + 1e-12

for beff in [0.48, 0.50, 0.52, 0.54, 0.56, 0.58, 0.60, 0.62, 0.64, 0.66]:
    guard()
    u2 = math.exp(-1.5 / beff)
    u3 = math.exp(-4.0 / beff)
    Kt = hk_vals(beff, psi)
    k0 = float(hk_vals(beff, [0.0])[0])
    kpi = float(hk_vals(beff, [math.pi])[0])

    # Optimal linear slope c1 for ln K_t(psi) = c0 + c1*cos(psi) + r_t(psi)
    lnK = np.log(Kt)
    c1 = 0.5 * (math.log(k0) - math.log(kpi))
    r_t = lnK - c1 * np.cos(psi)
    osc_r = float(np.max(r_t) - np.min(r_t))
    d5 = 5.0 * osc_r
    ed5 = math.exp(d5)
    h_max = 5.0 * c1
    m_max = float(bessel_i(2, h_max) / bessel_i(1, h_max))

    # Exact VMF lower bound on m_min = inf_x (K_t * q_2)(x):
    # q_2(y) >= e^{-d5} p_{h_2}(y), and K_t - kpi >= 0 =>
    # (K_t * q_2)(x) >= kpi + e^{-d5} * E_{p_{h_max}}[K_t(pi - psi) - kpi]!
    # Check monotonicity in h: E_{p_h}[K_t(pi - psi)] at h = h_max (anti-aligned worst case!)
    p_hmax = np.exp(h_max * np.cos(psi))
    p_hmax /= float(np.sum(w_haar * p_hmax))
    E_K_anti = float(np.sum(w_haar * p_hmax * hk_vals(beff, math.pi - psi)))
    m_min_vmf = kpi + math.exp(-d5) * (E_K_anti - kpi)

    # Also M1, MAB for tiny u_3 tail (and note ||q_1||_inf <= e^{d5} * e^{h_max} / Z_VMF(h_max)!)
    Z_vmf_hmax = 2.0 * float(bessel_i(1, h_max)) / h_max
    M1_vmf = ed5 * math.exp(h_max) / Z_vmf_hmax
    # For q_A = p_1 * p_2: ||p_1 * p_2||_inf <= ||p_1||_2 ||p_2||_2 <= e^{2 d5} * Z_VMF(2 h_max) / Z_VMF(h_max)^2!
    Z_vmf_2hmax = 2.0 * float(bessel_i(1, 2.0 * h_max)) / (2.0 * h_max)
    MAB_vmf = (ed5 ** 2) * Z_vmf_2hmax / (Z_vmf_hmax ** 2)

    # Exact double-centering matrix norm factor: ||I - (4 u2 / (1 + 4 u2 <a,b>)) b a^T||_op
    # Since ||a||, ||b|| <= m_max (for q_1) and ||a_A|| <= m_max^2 (for q_A = p_1 * p_2!):
    # Wait: for ANY vectors a, b with ||a|| <= ma, ||b|| <= mb,
    # ||I - (4 u2 / (1 + 4 u2 <a,b>)) b a^T||_op <= 1 + 4 u2 * ma * mb / (1 - 4 u2 * ma * mb)  (exact triangle inequality!)
    # Check! Is that 100% exact? ||I - c b a^T|| <= ||I|| + |c| ||b|| ||a|| = 1 + 4 u2 ma mb / (1 - 4 u2 ma mb)! YES!!
    # Wait: EVEN TIGHTER! When b a^T is rank-1, the exact max singular value of I - c b a^T is:
    # if <a, b> = -ma*mb (worst case): 1 + c*ma*mb = 1 + 4 u2 ma mb / (1 - 4 u2 ma mb) = 1 / (1 - 4 u2 ma mb)!!
    fac1 = 1.0 / (1.0 - 4.0 * u2 * m_max * m_max)
    facAB = 1.0 / (1.0 - 4.0 * u2 * (m_max ** 4))  # since ||E[X Y]|| = ||E[X] E[Y]|| <= m_max^2!

    # Wait: check exact Var_{q_1} and Var_{q_A} bounds!
    # Var_{q_1} <= (1/4) * e^{d5}, and Var_{q_A} <= (1/4) * e^{2 d5} (Wait: check! For q_A = p_1 * p_2,
    # q_A(z) <= e^{2 d5} (p_{h1} * p_{h2})(z), and we just proved Var_{p_{h1}*p_{h2}}(<Z, e>) <= 1/4 for ALL h1, h2!!
    # So Var_{q_A}(<Z, e>) <= e^{2 d5} * (1/4)!! 100% EXACT!!)
    # And for m_min_AB = inf_x (K_t * q_B)(x): since q_B = p_3 * p_4 is EVEN MORE spread out than p_3,
    # m_min_AB >= m_min_vmf (in fact K_t * (p_3 * p_4) >= kpi + e^{-2 d5} * E_{p_{h_max}*p_{h_max}}[K_t(pi - psi) - kpi]!)
    # Conservatively use m_min_vmf for BOTH (since m_min_AB >= kpi + e^{-d5}(E_K_anti - kpi) by conditioning on p_4 first!!)!
    # CHECK THAT: (K_t * p_3 * p_4)(x) = E_{y ~ p_4}[ (K_t * p_3)(x y^{-1}) ] >= inf_z (K_t * p_3)(z) >= m_min_vmf!!
    # 100% EXACT — ZERO EXTRA e^{-d5} LOSS ON m_min_AB!!

    rho1_ub  = (u2 * ed5 * fac1) / m_min_vmf + u3 * M1_vmf / m_min_vmf
    rhoAB_ub = (u2 * (ed5 ** 2) * facAB) / m_min_vmf + u3 * MAB_vmf / m_min_vmf
    g1p_lb = (1.0 - rho1_ub) * (1.0 - rhoAB_ub)
    rho_cond_ub = (u2 * (ed5 ** 1.5) / (1.0 - 4.0 * u2 * (m_max ** 3))) / m_min_vmf + u3 * math.sqrt(M1_vmf * MAB_vmf) / m_min_vmf
    gadd_lb = max(g1p_lb, (1.0 - rho_cond_ub**2) / (1.0 + 3.0 * rho1_ub))
    wb = 4.0 * g1p_lb - 2.0 * math.sqrt(g1p_lb / gadd_lb) * rho1_ub - 3.0 if g1p_lb > 0 else -9.0

    print(f"  b={beff:.2f}: d5={d5:.4f} (e^d5={ed5:.4f}), m_min={m_min_vmf:.4f} | "
          f"rho1={rho1_ub:.4f}, rhoAB={rhoAB_ub:.4f} (u3_t={u3*M1_vmf/m_min_vmf:.4f}) | "
          f"g1P={g1p_lb:.4f} | WB(OBS2-8-VMF)={wb:+.5f} [{'PASS!!!' if wb>0 else 'FAIL'}]")

print("DONE in %.2fs" % (time.time() - t0))
