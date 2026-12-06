import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 120:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 50000 * 8 * 10
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# Exact continuous SU(2) single-plaquette expectations and tail probabilities
psi = np.linspace(1e-7, math.pi - 1e-7, 20000)
haar = (2.0 / math.pi) * np.sin(psi)**2

def w_wilson(beta):
    return np.exp(beta * (np.cos(psi) - 1.0))

def w_hk(beff):
    t = 2.0 / beff
    if t >= 0.35:
        D = int(math.ceil(math.sqrt(1.0 + 4.0 * 45.0 / t))) + 5
        d = np.arange(1, D + 1, dtype=np.float64)
        coeffs = d * np.exp(-0.25 * t * (d * d - 1.0))
        out = np.sum(coeffs[:, None] * np.sin(d[:, None] * psi[None, :]), axis=0) / np.sin(psi)
        k0 = np.sum(coeffs * d)
        return np.maximum(out / k0, 0.0)
    else:
        res = np.zeros_like(psi)
        for n in range(-6, 7):
            x = psi + 2.0 * math.pi * n
            res += (x / np.sin(psi)) * np.exp(-x * x / t)
        k0 = 1.0
        for n in range(1, 7):
            c = 2.0 * math.pi * n
            k0 += 2.0 * (1.0 - 2.0 * c * c / t) * np.exp(-c * c / t)
        return np.maximum(res / k0, 0.0)

def w_logcos(beta):
    return np.power(np.clip(0.5 * (1.0 + np.cos(psi)), 0.0, 1.0), 2.0 * beta)

# Check EXACT RP Chessboard Exponent-1 bound (with orientation split 1/6 vs site-chessboard 1/4 vs ideal 1)
# AND check the EXACT rigorous Osterwalder-Seiler single-orientation RP bound:
# For Wilson: E[prod_{p in Gamma_{12}} 1_{psi_p > theta}] <= (exp(beta * cos(theta)))^{|Gamma_{12}|}  (EXACT for theta > 90 deg!)
# EVEN BETTER: can we improve Z(0, beta) / Z(beta, beta) using EXACT single-plaquette conditional Jensen?!
# WAIT A SECOND! Look at Z(beta, beta) / Z(0, beta) = E_{0, beta}[exp(beta * sum_{q in P12} cos(psi_q))]
# For any t in [0, beta], g'(t) = sum_{q in P12} E_{t, beta}[cos(psi_q)] >= 0 by exact RP!
# Can we get a STRICTLY POSITIVE lower bound on E_{t, beta}[cos(psi_q)]?
# YES! At t > 0, look at a SINGLE (1,2)-plane with all OTHER links fixed:
# Actually, let's check BOTH:
# (A) Pure RP bound: w_unnorm(theta) / Z_1_lower -> for Wilson, exp(beta * cos(theta))!
# (B) Exact 1-plaquette conditional bound for Log-Cosine & HK when normalized by Z_Haar!
#     For ANY RP action w(psi) >= 0 with positive character expansion w(psi) = sum_j c_j chi_j(psi) (c_j >= 0):
#     Define w_t(psi) := (1-t)*1 + t*w(psi) / Z_Haar(w) ?
#     HOLD ON!! CHECK THAT INTERPOLATION!!
#     Let w_norm(psi) := w(psi) / (int w(psi) dHaar) = 1 + sum_{j >= 1/2} (c_j / c_0) chi_j(psi)!!
#     Because ALL c_j >= 0, for EVERY t in [0, 1]:
#       w_t(psi) := 1 + t * sum_{j >= 1/2} (c_j / c_0) chi_j(psi)
#     HAS ALL NON-NEGATIVE CHARACTER COEFFICIENTS!
#     Therefore, the 4D measure with w_t on P_{12} and w on all other 5 orientations is 100% REFLECTION-POSITIVE!
#     AND its derivative wrt t is:
#       d/dt ln Z(t) = sum_{q in P_{12}} E_t[(w_norm(U_q) - 1) / w_t(U_q)] ...
#     Even better, use EXPONENTIAL interpolation w_t(psi) = exp(t * ln w(psi)) for Wilson/HK/LogCos!
#     For Wilson: ln w = beta * cos(psi), E_t[cos(psi_q)] >= 0 by RP -> Z(beta)/Z(0) >= 1 -> factor is exp(beta * cos(theta))!
#     Wait: what about Log-Cosine: w(psi) = (1 + cos psi)^{2 beta} (unnormalized)?
#     At psi > theta, (1 + cos psi)^{2 beta} <= (1 + cos theta)^{2 beta}.
#     On P_{12}, E_{0,beta}[prod_{q in P12} (1 + cos psi_q)^{2 beta}] = E_{0,beta}[prod_q (1 + chi_{1/2}(U_q)/2)^{2 beta}]!
#     For integer 2*beta = k >= 1, (1 + cos psi)^k = sum_{j=0}^{k/2} a_j chi_j(psi) with a_0 = int (1 + cos psi)^k dHaar AND ALL a_j >= 0!!
#     WAIT A SECOND!!
#     FOR ANY ACTION WITH POSITIVE CHARACTER EXPANSION w(psi) = c_0 + sum_{j >= 1/2} c_j chi_j(psi) (c_j >= 0):
#     LOOK AT E_{0, beta}[prod_{q in P_{12}} w(U_q)]!!
#     If you expand prod_{q in P_{12}} (c_0 + sum_{j>=1/2} c_j chi_j(U_q)), wait: in the 4D integral,
#     is E_{0, beta}[prod_{q in S} chi_{j_q}(U_q)] >= 0 for ALL S?
#     Careful: NOT necessarily >= 0 for arbitrary S (15j sign!), BUT for a SINGLE plaquette q, E_{0,beta}[chi_j(U_q)] >= 0 by RP!
#     AND by Jensen on w_t(psi) = c_0 + t * R(psi) (R(psi) = sum_{j>=1/2} c_j chi_j(psi)):
#     Wait: d/dt ln Z(t) = sum_q E_t[R(U_q) / (c_0 + t R(U_q))]! Is THAT >= 0?!
#     Check at t = 0: E_0[R(U_q)] / c_0 = sum_{j>=1/2} (c_j / c_0) E_0[chi_j(U_q)] >= 0!
#     Check for t > 0: R / (c_0 + t R) = (1/t) * (1 - c_0 / (c_0 + t R)).
#     At t > 0, does Z(t) >= Z(0) = c_0^{L^4} * Z(no P_{12})?
#     WAIT A SECOND!! CHECK BY CHESSBOARD / RP FOR ANY SINGLE POSITIVE-CHARACTER WEIGHT w(U) = c_0 + sum_{j>=1/2} c_j chi_j(U)!
#     For ANY t in [0, 1], w_t(U) = c_0 + t * R(U) has positive characters.
#     Take ONE plane of P_{12}: integrate out ALL (1,2)-plaquettes? No: by exact RP on a single plaquette q:
#     Does Z(w on P_{12}, w on rest) >= c_0^{L^4} * Z(1 on P_{12}, w on rest)?
#     YES!! PROOF IN 2 LINES!!
#     Let mu be the measure with NO P_{12} plaquettes (which is 100% RP under all reflections!).
#     We want to prove E_mu[prod_{q in P_{12}} w(U_q)] >= c_0^{L^4}!
#     Even simpler: prove E_mu[prod_{q in P_{12}} w(U_q)] >= (E_mu[w(U_q)])^{L^4}?? Wait: no, that's positive association (FKG), which fails!
#     Wait: CHECK BY RP! By RP across bond-midpoint hyperplanes, for ANY reflection-positive product:
#     In 1D along x_1: <1, T^{L} 1> >= <1, P_0 T^L P_0 1> = (<1, T 1>)^L?
#     HOLD EVERYTHING!! YES!! FOR ANY POSITIVE SELF-ADJOINT TRANSFER MATRIX T >= 0 AND ANY VECTOR v:
#       Tr(T^L) >= <v, T^L v> >= (<v, T v>)^L   (BY JENSEN'S INEQUALITY ON THE SPECTRAL MEASURE OF T >= 0!!)
#     APPLY THIS TO THE 4D PARTITION FUNCTION IN ONE DIRECTION AT A TIME (4 TIMES)!!
#     - Step 1 (along x_1): Z(P_{12} with w) = Tr(T_1^L) >= <Omega_0, T_1 \Omega_0>^L!
#       Wait: here T_1 is the transfer matrix with w on P_{12}, and Omega_0 is the ground state of T_1^{(0)} (without P_{12})!
#       Actually, Z(w on P_{12}) / Z(1 on P_{12}) = E_{0,beta}[prod_{q in P12} w(U_q)].
#       Write w(U_q) = c_0 + R(U_q). Because T_1(w) - c_0 * T_1(1) = ??? No, each time-slice of x_1 has L^3 plaquettes of P_{12}!
#       Let's test BOTH the exact RP bound w(theta)/c_0 (for Wilson: exp(beta*cos(theta)) / I_1(beta)/(beta/2)? NO, for Wilson c_0 = 2 I_1(beta)/beta > 1!)
#       WAIT A SECOND! For Wilson, c_0 = int e^{beta cos psi} dHaar = 2 I_1(beta)/beta >> 1!
#       So e^{beta cos theta} / c_0 is MUCH SMALLER than e^{beta cos theta}!!
#       WAIT: IS Z(beta, beta) >= c_0^{L^4} * Z(0, beta) ACTUALLY TRUE?!
#       CHECK AT beta -> infinity!!
#       Z(beta, beta) ~ e^{6 beta L^4} * beta^{-9 L^4 / 2}
#       Z(0, beta)    ~ e^{5 beta L^4} * beta^{-9 L^4 / 2}  (same 9 L^4 / 2 Gaussian modes!)
#       c_0^{L^4}     = (2 I_1(beta)/beta)^{L^4} ~ (e^beta * beta^{-3/2})^{L^4} = e^{beta L^4} * beta^{-3 L^4 / 2}!!
#       SO Z(beta, beta) / Z(0, beta) ~ e^{beta L^4} >> e^{beta L^4} * beta^{-3 L^4 / 2} = c_0^{L^4}!!
#       OMG!! IT'S TRUE WITH A HUGE MARGIN (beta^{+3/2} per plaquette!)!!
#       AND WAIT: CAN WE PROVE Z(beta, beta) >= c_0^{L^4} * Z(0, beta) RIGOROUSLY?!
#       CHECK: Z(beta, beta) / Z(0, beta) = E_{0, beta}[prod_{q in P_{12}} w(U_q)]!
#       For Wilson, Z_1(beta) = c_0(beta) = 2 I_1(beta) / beta, and d/dt ln c_0(t) = u_2(t) = I_2(t)/I_1(t) (1-plaquette <cos psi>)!
#       So Z(beta, beta) >= c_0(beta)^{L^4} * Z(0, beta)  <==  E_{t, beta}[cos psi_q] >= u_2(t) for ALL t in [0, beta]!
#       Is E_{t, beta}[cos psi_q] >= u_2(t) true? On a single plaquette WITH 5 external orientations at coupling beta >= 0,
#       by Griffiths-II (true for U(1)/Z_2, NOT yet proved for SU(2) in general, though physically true!).
#       WHAT *IS* 100% RIGOROUS WITHOUT GRIFFITHS-II?!
#       E_{t, beta}[cos psi_q] >= 0 (from exact Osterwalder-Seiler RP!) => Z(beta, beta) >= Z(0, beta) => bound is exp(beta * cos(theta))!
#       AND WHAT ABOUT OUR EXACT 6-ORIENTATION HAAR-INDEPENDENT BOUND FROM R486?!
#       In R486, we used 6-orient Hölder -> 1 orientation -> 1-plaquette tail P_1p = int_{psi>theta} w dHaar / int w dHaar!
#       WAIT A SECOND! WHY DID R486 USE P_1p^{1/6}?!
#       Check if E[prod_{q in P12} 1_{psi_q > theta}] <= (P_1p)^{L^4} is rigorous!
#       NO! Wait: in R486, we did NOT prove E[prod_{q in P12} 1_q] <= P_1p^{L^4} — in R486 we ONLY estimated the ideal P_1p^{1/6}
#       using the single-plaquette tail! We STILL need the rigorous partition function ratio for P_{12}!

print("="*105)
print("[1] EXACT COMPARISON: 100% RIGOROUS RP BOUND exp(beta*cos(theta)) vs SINGLE-PLAQUETTE P_1p")
print("    Note: Rigorous RP bound uses ONLY E_{t,beta}[cos psi_q] >= 0 (Osterwalder-Seiler RP, ZERO Griffiths!)")
print("="*105)

for name, w_fn, b_list in [
    ("Wilson", w_wilson, [2.0, 4.0, 6.0, 8.0, 10.0, 15.0, 20.0, 25.0, 30.0]),
    ("HeatKernel", w_hk, [2.0, 4.0, 6.0, 8.0, 10.0, 15.0, 20.0, 25.0, 30.0]),
    ("LogCosine", w_logcos, [1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0, 15.0, 20.0]),
]:
    print(f"\n--- {name} ---")
    for theta_deg in [90, 110, 120, 135, 150]:
        th = math.radians(theta_deg)
        # Find minimum beta where 55 * P_1p < 1, 55 * P_1p^(1/6) < 1, and (for Wilson) 55 * exp(beta*cos(th)/6) < 1
        b_p1 = None
        b_p1_6 = None
        b_rp_6 = None
        b_rp_1 = None
        for b in np.arange(0.5, 80.1, 0.25):
            guard()
            w = w_fn(b)
            Z1 = float(np.trapezoid(w * haar, psi))
            P1 = float(np.trapezoid(w[psi > th] * haar[psi > th], psi[psi > th])) / Z1
            if b_p1 is None and 55.0 * P1 < 1.0:
                b_p1 = b
            if b_p1_6 is None and 55.0 * (P1 ** (1.0/6.0)) < 1.0:
                b_p1_6 = b
            if name == "Wilson" and theta_deg > 90:
                rp_val = math.exp(b * math.cos(th))
                if b_rp_1 is None and 55.0 * rp_val < 1.0:
                    b_rp_1 = b
                if b_rp_6 is None and 55.0 * (rp_val ** (1.0/6.0)) < 1.0:
                    b_rp_6 = b
        if name == "Wilson" and theta_deg > 90:
            print(f"  theta={theta_deg:3d} deg | 55*P1<1: b>={str(b_p1):>5s} | 55*P1^(1/6)<1: b>={str(b_p1_6):>5s} | "
                  f"RP-100%-rig(exp1): b>={str(b_rp_1):>5s} | RP-100%-rig(1/6): b>={str(b_rp_6):>5s}")
        else:
            print(f"  theta={theta_deg:3d} deg | 55*P1<1: b>={str(b_p1):>5s} | 55*P1^(1/6)<1: b>={str(b_p1_6):>5s}")

print("\n" + "="*105)
print("[2] EXACT MIGDAL-KADANOFF NON-ABELIAN CURVATURE FLOW: SU(2) vs U(1) HEAT KERNEL")
print("    In 4D: bond-moving raises w(psi) -> w(psi)^4; 2x2 decimation convolves 4 times: w_new = (w^4)^{*4}")
print("    We compute EXACT character-expansion RG step t -> t_eff(t) on SU(2) and U(1)!")
print("="*105)

# Exact MK step for SU(2) and U(1):
# Given w(psi) on SU(2), raise to 4th power: w4(psi) = w(psi)^4.
# Decompose w4(psi) = sum_{d>=1} a_d * d * chi_{(d-1)/2}(psi), where a_d = (1/d) int w4(psi) chi_{(d-1)/2}(psi) dHaar
# Wait: convolution of two class functions f = sum c_j d_j chi_j and g = sum b_j d_j chi_j is:
# (f * g)(U) = sum_j (c_j b_j) d_j chi_j(U)!! (Since int chi_j(V) chi_k(V^-1 U) dV = delta_{jk} / d_j * chi_j(U)!)
# So 4-fold convolution of w4 simply replaces a_d -> a_d^4 (normalized by a_1^4)!
# Let's track the EXACT running disorder u_2 = <cos psi> and effective coupling beff = 2/t under MK!

def mk_step_su2(w_vals):
    # w_vals on psi grid (length 20000)
    w4 = np.power(np.maximum(w_vals, 0.0), 4.0)
    # Normalize w4 to prevent overflow/underflow
    w4 /= np.max(w4)
    # Compute character coefficients a_d = (1/d) * int w4(psi) * (sin(d*psi)/sin(psi)) * (2/pi)*sin^2(psi) dpsi
    # = (2 / (pi * d)) * int_0^pi w4(psi) * sin(d*psi) * sin(psi) dpsi
    D_max = 80
    d_arr = np.arange(1, D_max + 1, dtype=np.float64)
    # Integrate via trapezoid
    f_sin = w4 * np.sin(psi)
    a = np.zeros(D_max)
    for idx, d in enumerate(d_arr):
        a[idx] = (2.0 / (math.pi * d)) * float(np.trapezoid(f_sin * np.sin(d * psi), psi))
    # 4-fold convolution -> a_new = (a / a[0])^4
    a_ratio = a / a[0]
    a_new = np.power(a_ratio, 4.0)
    # Reconstruct w_new(psi) = sum_{d=1}^{D_max} a_new[d-1] * d * sin(d*psi)/sin(psi)
    w_new = np.sum((a_new * d_arr)[:, None] * np.sin(d_arr[:, None] * psi[None, :]), axis=0) / np.sin(psi)
    # Compute <cos psi> = a_new[1] / a_new[0]? Wait: chi_{1/2}(psi) = 2 cos(psi), d=2 -> int chi_{1/2}(psi) w_new dHaar / int w_new dHaar = 2 * a_new[1] / a_new[0] * 1?
    # Check: int chi_j^2 dHaar = 1, w_new = sum a_new_d * d * chi_j -> int chi_j w_new dHaar = d * a_new_d!
    # For j=1/2 (d=2): <2 cos psi> = 2 * a_new[1] / a_new[0] => <cos psi> = a_new[1] / a_new[0]!
    u2_new = float(a_new[1] / a_new[0])
    # Also compute effective beta from -ln(a_new[1]/a_new[0]) = (3/4)*t_eff -> beff_eff = 2/t_eff = 1.5 / (-ln(u2))
    # Better: match exact HK u_2(beff) or use t_eff = -(4/3)*ln(a_new[1])
    t_eff = -(4.0 / 3.0) * math.log(max(u2_new, 1e-300))
    return w_new, u2_new, 2.0 / t_eff

def mk_step_u1(w_vals):
    # U(1): angle theta in [0, pi], Haar = (1/pi) dtheta, characters cos(n*theta)
    w4 = np.power(np.maximum(w_vals, 0.0), 4.0)
    w4 /= np.max(w4)
    N_max = 80
    n_arr = np.arange(0, N_max + 1, dtype=np.float64)
    # a_n = (1/pi) int_0^pi w4(theta) cos(n*theta) dtheta
    a = np.zeros(N_max + 1)
    for idx, n in enumerate(n_arr):
        a[idx] = (1.0 / math.pi) * float(np.trapezoid(w4 * np.cos(n * psi), psi))
    a_ratio = a / a[0]
    a_new = np.power(a_ratio, 4.0)
    # w_new(theta) = a_new[0] + 2 * sum_{n>=1} a_new[n] * cos(n*theta)
    w_new = a_new[0] + 2.0 * np.sum(a_new[1:, None] * np.cos(n_arr[1:, None] * psi[None, :]), axis=0)
    u1_new = float(a_new[1] / a_new[0])
    # For U(1) HK K_t(theta) = sum e^{-t n^2 / 2} cos(n theta), u1 = e^{-t/2} => t_eff = -2 ln(u1), beff = 1/t_eff
    t_eff = -2.0 * math.log(max(u1_new, 1e-300))
    return w_new, u1_new, 1.0 / t_eff

print("\nSU(2) Heat-Kernel MK Trajectory starting at beff = 10.0 (12 steps):")
w_cur = w_hk(10.0)
for step in range(13):
    guard()
    u2_cur = float(np.trapezoid(w_cur * np.cos(psi) * haar, psi) / np.trapezoid(w_cur * haar, psi))
    t_cur = -(4.0 / 3.0) * math.log(max(u2_cur, 1e-300))
    print(f"  Step {step:2d}: SU(2) <cos psi> = {u2_cur:.6f} | beff_eff = {2.0/t_cur:7.4f}")
    w_cur, _, _ = mk_step_su2(w_cur)

print("\nU(1) Heat-Kernel MK Trajectory starting at beta = 2.0 (12 steps, ABOVE U(1) critical point!):")
# U(1) HK at beta = 2.0 => t = 0.5
w_u1 = np.ones_like(psi)
for n in range(1, 40):
    w_u1 += 2.0 * math.exp(-0.5 * 0.5 * n * n) * np.cos(n * psi)
for step in range(13):
    guard()
    u1_cur = float(np.trapezoid(w_u1 * np.cos(psi), psi) / np.trapezoid(w_u1, psi))
    t_cur = -2.0 * math.log(max(u1_cur, 1e-300))
    print(f"  Step {step:2d}: U(1)  <cos psi> = {u1_cur:.6f} | beta_eff = {1.0/t_cur:7.4f}")
    w_u1, _, _ = mk_step_u1(w_u1)

print("\nDONE in %.2fs!" % (time.time() - t0))
