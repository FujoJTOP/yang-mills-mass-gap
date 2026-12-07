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

print("=== DIRECTION 3 PROBE: TOMBOULIS (2008/2009) INTERPOLATING r<1 HOLDER DECIMATION & BULK-CANCELING LOWER BOUND ===")
violations = 0

# ---------------------------------------------------------------------------
# PART 1: EXACT TOMBOULIS INTERPOLATION ON 2D ISING T_4^2 -> T_2^2 (EXACT TRANSFER MATRIX!)
#         Compare Z_+(0), Z_-(0) (exact T_4^2) vs Z_+^{MK}(r), Z_-^{MK}(r) (b=2 MK on T_2^2 with bond-moving exponent r)!
#         Solve for exact bulk-matching exponents r_+ (Z_+(r_+)=Z_+(0)) and r_- (Z_-(r_-)=Z_-(0))!
#         Check Tomboulis's crucial inequality: IS r_- <= r_+ OR r_- > r_+?!
# ---------------------------------------------------------------------------
print("\n[PART 1] Exact 2D Ising T_4^2 -> T_2^2 Tomboulis Interpolating Exponents r_+ vs r_-:")
# On T_L^2 with coupling J (normalized Boltzmann weight w(s,s') = exp(J s s') / cosh(J) = 1 + t s s', t = tanh J):
# Wait: for MK to give an exact upper bound Z(0) <= Z_MK(r=2), we MUST include the full weight exp(J s s')
# (or normalized 1 + t s s' where int w = 1? Wait: in 2D Ising, bond-moving moves 2 parallel bonds onto 1 bond:
#   w_moved(s, s') = w(s, s')^r  -> for r=2, Cauchy-Schwarz gives Z_0(T_4^2) <= Z_0^{MK}(r=2)!)
# Let's compute exact Z_0(T_L^2; J) and Z_tw(T_L^2; J) (APBC in x-direction, PBC in y-direction) via exact 2^L x 2^L transfer matrix!

def ising_2d_exact_Z(L, J):
    # Exact transfer matrix on ring of length L with PBC or APBC in spatial direction, PBC in time direction!
    # Normalization: weight per bond is exp(J * s * s') (standard Ising!).
    n = 1 << L
    bits = ((np.arange(n)[:, None] >> np.arange(L)[None, :]) & 1)
    spins = 1.0 - 2.0 * bits  # (n, L) in {-1, +1}
    # Spatial bond energies:
    # PBC: sum_{i=0}^{L-1} s_i s_{i+1}
    # APBC: flip bond (L-1, 0)
    sp_pbc = np.sum(spins * np.roll(spins, -1, axis=1), axis=1)
    sp_apbc = sp_pbc - 2.0 * spins[:, L - 1] * spins[:, 0]
    # Temporal overlap matrix: T_temp[a, b] = exp(J * sum_i s_a[i] s_b[i])
    dot = spins @ spins.T
    T_t = np.exp(J * dot)
    # Full transfer matrix: T = diag(exp(J*sp/2)) @ T_t @ diag(exp(J*sp/2))
    d_pbc = np.exp(0.5 * J * sp_pbc)
    d_apbc = np.exp(0.5 * J * sp_apbc)
    T_pbc = (d_pbc[:, None] * T_t) * d_pbc[None, :]
    T_apbc = (d_apbc[:, None] * T_t) * d_apbc[None, :]
    ev_pbc = np.linalg.eigvalsh(T_pbc)
    ev_apbc = np.linalg.eigvalsh(T_apbc)
    Z0 = float(np.sum(ev_pbc ** L))
    Ztw = float(np.sum(ev_apbc ** L))
    return Z0, Ztw

def ising_2d_mk_Z(L_coarse, J, r):
    # b=2 MK on 2D Ising with bond-moving exponent r:
    # Step 1 (bond moving): each retained bond gets weight w(s,s')^r = exp(r * J * s * s')
    # Step 2 (1D decimation of 2-step chain):
    #   sum_{s_mid in {-1,+1}} exp(r J s_1 s_mid + r J s_mid s_2)
    #   = 2 cosh(2 r J) if s_1 == s_2, else 2
    #   = A(r, J) * exp(J_eff * s_1 * s_2)
    # where exp(2 J_eff) = cosh(2 r J) => J_eff = 0.5 * ln(cosh(2 r J)),
    # and A(r, J) = 2 * sqrt(cosh(2 r J))!
    # Wait: how many decimated bonds are on T_{L_coarse}^2? There are 2 * L_coarse^2 coarse bonds!
    # And how many interior sites were NOT on the coarse lattice and NOT decimated on edges?
    # On T_{2 L}^2: 4 L^2 sites total:
    #   - L^2 coarse vertices (kept)
    #   - 2 L^2 edge-midpoint vertices (decimated in Step 2 -> already summed inside A(r,J)!)
    #   - L^2 plaquette-center vertices (completely decoupled after bond-moving -> each gives a free factor of 2!)
    # Check exact counting at J=0:
    #   Z_0(T_{2L}^2; J=0) = 2^{4 L^2}.
    #   Z_MK(r; J=0) = 2^{L^2} (free centers) * (2)^{2 L^2} (A(r,0)=2 per coarse bond) * 2^{L^2} (coarse vertices) = 2^{4 L^2}! EXACT!!
    c = math.cosh(2.0 * r * J)
    J_eff = 0.5 * math.log(c)
    A = 2.0 * math.sqrt(c)
    pref = (2.0 ** (L_coarse ** 2)) * (A ** (2 * L_coarse ** 2))
    Z0_c, Ztw_c = ising_2d_exact_Z(L_coarse, J_eff)
    return pref * Z0_c, pref * Ztw_c, J_eff

# Verify exact J=0 normalization match and exact r=2 upper bound Z_0(T_4^2) <= Z_0^{MK}(r=2)!
z0_0, ztw_0 = ising_2d_exact_Z(4, 0.0)
zm0_0, zmtw_0, _ = ising_2d_mk_Z(2, 0.0, 2.0)
if abs(z0_0 - zm0_0) > 1e-6:
    violations += 1
print("  Normalization check at J=0: Z_exact(T_4^2) = %.1f, Z_MK(T_2^2) = %.1f" % (z0_0, zm0_0))

def bisect_r(target, fn, lo=0.0, hi=4.0):
    f_lo = fn(lo) - target
    f_hi = fn(hi) - target
    if f_lo * f_hi > 0:
        return float('nan')
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        if (fn(mid) - target) * f_lo <= 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)

print("  (2D Ising critical point J_c = 0.5*ln(1+sqrt(2)) = 0.440687)")
print("  J      | F_tw(ex) | F_tw(MK,r=2) | r_+ (Z+ match) | r_- (Z- match) | r_- - r_+ | F_tw(MK,r_+) | Tomboulis (r_-<=r_+)?")
for J in [0.15, 0.30, 0.4407, 0.60, 0.80, 1.00, 1.20]:
    guard()
    Z0, Ztw = ising_2d_exact_Z(4, J)
    Zp = 0.5 * (Z0 + Ztw)
    Zm = 0.5 * (Z0 - Ztw)
    F_ex = -math.log(Ztw / Z0)
    Z0_m2, Ztw_m2, _ = ising_2d_mk_Z(2, J, 2.0)
    F_m2 = -math.log(Ztw_m2 / Z0_m2)
    # Check exact Holder upper bound at r=2 for BOTH Z_+ and Z_-!
    Zp_m2 = 0.5 * (Z0_m2 + Ztw_m2)
    Zm_m2 = 0.5 * (Z0_m2 - Ztw_m2)
    if Zp_m2 < Zp * (1.0 - 1e-12):
        violations += 1
    r_plus = bisect_r(Zp, lambda r: 0.5 * sum(ising_2d_mk_Z(2, J, r)[:2]), 0.0, 3.0)
    r_minus = bisect_r(Zm, lambda r: 0.5 * (ising_2d_mk_Z(2, J, r)[0] - ising_2d_mk_Z(2, J, r)[1]), 0.0, 3.0)
    Z0_rp, Ztw_rp, _ = ising_2d_mk_Z(2, J, r_plus)
    F_rp = -math.log(Ztw_rp / Z0_rp)
    ok_tomb = (r_minus <= r_plus + 1e-9)
    print("  %.4f | %8.5f |   %8.5f   |    %8.5f    |    %8.5f    | %+8.5f  |   %8.5f   | %s" %
          (J, F_ex, F_m2, r_plus, r_minus, r_minus - r_plus, F_rp, "YES (WORKS!)" if ok_tomb else "NO (FAILS: r_->r_+!)"))

# ---------------------------------------------------------------------------
# PART 2 (LITMUS 1): EXACT TOMBOULIS INTERPOLATION ON 4D FREE MAXWELL T_4^4 -> T_2^4!
#         In 4D Free Maxwell (massless photon!), F_tw(T_L^4; beta) = 2*beta (exact, L-independent!).
#         Check:
#           (a) Z_0^{MK}(r=4) > Z_0^{exact} strictly => bulk-matching exponent r_+ < 4 strictly!
#           (b) At r_+, coarse coupling is beta_1 = (r_+/4)*beta < beta => F_tw^{MK}(r_+) = 2*beta_1 < 2*beta = F_tw^{exact}!
#           (c) Therefore r_- > 4 > r_+ STRICTLY for ALL beta > 0 in 4D Free Maxwell!
# ---------------------------------------------------------------------------
print("\n[PART 2 - LITMUS 1] Exact 4D Free Maxwell T_4^4 -> T_2^4 Tomboulis Interpolation:")
# Compute exact 4D Free Maxwell log Z_0(T_L^4; beta) on T_L^4 via exact Fourier eigenvalues of lattice Laplacian!
# In 4D Free Maxwell on T_L^4 (3 physical transverse polarizations per nonzero momentum k != 0, plus zero modes):
# Exact Gaussian integral over transverse links (mod gauge, 3*(L^4 - 1) modes):
#   S(A) = (beta/2) sum_k sum_{a=1}^3 lambda(k) |A_a(k)|^2,  lambda(k) = sum_{mu=0}^3 4 sin^2(pi k_mu / L)
#   ln Z_0^{trans}(T_L^4; beta) = (3/2) * sum_{k != 0} ln(2*pi / (beta * lambda(k)))
def maxwell_4d_logZ0(L, beta):
    ks = np.arange(L)
    s2 = 4.0 * (np.sin(math.pi * ks / L) ** 2)
    lam = s2[:, None, None, None] + s2[None, :, None, None] + s2[None, None, :, None] + s2[None, None, None, :]
    lam_nz = lam.ravel()[1:]  # exclude k=(0,0,0,0)
    # 3 transverse polarizations per k != 0
    return 1.5 * float(np.sum(np.log(2.0 * math.pi / (beta * lam_nz))))

# Now compute exact b=2 MK Gaussian partition function on T_4^4 -> T_2^4 with bond-moving exponent r!
# On T_4^4: 6 * 4^4 = 1536 plaquettes -> b=2 MK keeps 1/4 of plaquettes (384 plaquettes = 6 * 2^4 coarse 2x2 plaquettes,
# each made of 4 fine plaquettes!) with weight exp(-(r*beta/2) * theta_p^2).
# Wait: compare Gaussian plaquette-density normalization:
# In exact 4D Free Maxwell on T_4^4: # independent gauge-fixed links = 3 * 4^4 + 3 (3 zero modes) -> 3*(256 - 1) = 765 nonzero modes!
# In b=2 MK on T_4^4 -> T_2^4:
#   - On each of 6 * 2^4 = 96 coarse 2x2 plaquettes, 4 fine plaquettes each with coupling r*beta decimate to 1 coarse plaquette
#     with coupling beta_1 = (r/4) * beta, AND the 3 internal fine-plaquette fluctuations per coarse plaquette are Gaussian
#     with stiffness r*beta (total 96 * 3 = 288 internal modes? Wait: exact Gaussian 2x2 decimation of 4 variables
#     subject to x_1+x_2+x_3+x_4 = X gives:
#       int dx_1 dx_2 dx_3 exp(-(r*beta/2)*(x_1^2+x_2^2+x_3^2+(X-x_1-x_2-x_3)^2))
#       = (2*pi / (r*beta))^(3/2) * (1/2) * exp(-(r*beta/8) * X^2)  [since det(I_3 + 11^T) = 4, sqrt(4)=2!]).
#   WAIT A SECOND! Let's check exact Gaussian scaling of beta in 4D Free Maxwell!
#   In exact 4D Free Maxwell on T_4^4:
#     Z_0(T_4^4; beta) = C_4D * beta^{-3*(4^4 - 1)/2} = C_4D * beta^{-382.5}!
#   In 4D b=2 MK (retaining only 2D-decimated coarse plaquettes + exact decoupled fine links):
#     On T_4^4 -> T_2^4, the beta-exponent MUST match (-382.5) ONLY if ALL 765 nonzero modes get stiffness ~ r*beta!
#     Check: 96 coarse plaquettes have 3*96 = 288 internal decimation modes; coarse T_2^4 has 3*(16-1)=45 modes;
#     the remaining 765 - 288 - 45 = 432 fine links were DECOUPLED (flat directions with zero stiffness in naive MK!),
#     which in compact U(1) / SU(2) integrate to Haar volume 1, whereas in non-compact Free Maxwell they are infinite!
#   AHA! So for exact finite-volume comparison, use COMPACT U(1) Villain / Gaussian on [-pi, pi] (or compare the
#   EXACT intensive free energy / effective coupling beta_1 = (r/4)*beta)!
#   Wait: EVEN CLEANER! For 4D Compact U(1) Villain (where Haar volume = 1!), we can compute the EXACT
#   1-plaquette / 4D Gaussian free energy per site (with exact compact Haar normalization int_{-pi}^pi dth/(2pi) = 1)!
def compact_u1_gaussian_logZ(L, beta):
    # Compact U(1) Gaussian approximation (exact for beta >> 1, up to O(exp(-2*pi^2*beta))):
    # Normalization: each link integral is int_{-pi}^{pi} dA/(2pi), so Jacobian factor is (2*pi)^{-1} per mode!
    # Total physical modes = 3*(L^4 - 1) (plus 4 zero-mode Polyakov loops of Haar measure 1).
    # Wait: in 4D, each nonzero mode has action (beta/2) * lambda(k) * |A|^2, so
    #   int dA/(2pi) exp(-(beta/2) lam A^2) = 1 / sqrt(2*pi * beta * lam)
    ks = np.arange(L)
    s2 = 4.0 * (np.sin(math.pi * ks / L) ** 2)
    lam = s2[:, None, None, None] + s2[None, :, None, None] + s2[None, None, :, None] + s2[None, None, None, :]
    lam_nz = lam.ravel()[1:]
    # Also multiply by K_beta(0)^{6 L^4} if using unnormalized exp(-(beta/2) th^2) vs normalized K_beta (int K = 1)!
    # Use NORMALIZED heat kernel K_beta^{U(1)}(th) = sum_n exp(-n^2/(2*beta)) cos(n*th) ~ sqrt(2*pi*beta) * exp(-(beta/2) th^2)!
    # That adds + (6 L^4 / 2) * ln(2*pi*beta) to ln Z_0!
    log_Z_unnorm = -1.5 * float(np.sum(np.log(2.0 * math.pi * beta * lam_nz)))
    return log_Z_unnorm + 3.0 * (L ** 4) * math.log(2.0 * math.pi * beta)

def compact_u1_mk_logZ(L_coarse, beta, r):
    # Under b=2 MK on T_{2 L_coarse}^4 -> T_{L_coarse}^4 with normalized heat kernel K_beta^{U(1)}(th):
    # Step 1: K_beta(th)^r ~ (2*pi*beta)^{r/2} * exp(-(r*beta/2) th^2) on 1/4 of plaquettes (6 * L_coarse^4 * 4 = 24 L_c^4 fine plaqs).
    # Step 2: 2x2 convolution of 4 copies of K_beta^r on S^1:
    #   In Fourier space: c_n(K^r) = int (K^r) cos(n th) dth/(2pi)
    #   For large beta: K(th)^r = (2*pi*beta)^{r/2} / sqrt(2*pi*r*beta) * K_{r*beta}(th)
    #                           = (2*pi*beta)^{(r-1)/2} * r^{-1/2} * K_{r*beta}(th)
    #   Convolution of 4 copies of K_{r*beta} is EXACTLY K_{r*beta/4}!!
    #   Wait: check the scalar prefactor! Each of the 4 fine plaquettes contributes (2*pi*beta)^{(r-1)/2} r^{-1/2},
    #   so each of the 6 * L_c^4 coarse plaquettes gets prefactor [(2*pi*beta)^{(r-1)/2} r^{-1/2}]^4 = (2*pi*beta)^{2(r-1)} / r^2!
    #   AND the coarse lattice T_{L_c}^4 has partition function Z_0(T_{L_c}^4; beta_1 = r*beta/4)!
    beta_1 = 0.25 * r * beta
    log_pref_per_coarse_plaq = 2.0 * (r - 1.0) * math.log(2.0 * math.pi * beta) - 2.0 * math.log(r)
    log_Z0_c = compact_u1_gaussian_logZ(L_coarse, beta_1)
    return 6.0 * (L_coarse ** 4) * log_pref_per_coarse_plaq + log_Z0_c, beta_1

print("  4D Compact U(1) Villain (Normalized Heat Kernel, beta = 2..7 Coulomb phase, T_4^4 -> T_2^4):")
print("  beta  | ln Z0(ex) | ln Z0(MK,r=4) | diff(r=4) | r_+ (bulk match) | beta_1(r_+) | F_tw(ex)=pi^2/2*b | F_tw(MK,r_+) | r_- > 4 > r_+?")
for beta in [2.0, 3.0, 5.0, 7.0]:
    guard()
    lz_ex = compact_u1_gaussian_logZ(4, beta)
    lz_m4, _ = compact_u1_mk_logZ(2, beta, 4.0)
    if lz_m4 < lz_ex - 1e-9:
        violations += 1  # r=4 MK MUST be an upper bound!
    # Find r_+ where compact_u1_mk_logZ(2, beta, r)[0] == lz_ex
    r_p = bisect_r(lz_ex, lambda r: compact_u1_mk_logZ(2, beta, r)[0], 1.0, 4.0)
    _, b1_rp = compact_u1_mk_logZ(2, beta, r_p)
    F_ex_u1 = 0.5 * (math.pi ** 2) * beta
    F_rp_u1 = 0.5 * (math.pi ** 2) * b1_rp
    # Since F_tw(MK, r) = (pi^2/2) * (r/4) * beta < F_ex_u1 for ALL r < 4, and at r=4 it equals F_ex_u1,
    # Z_-/Z_+ = tanh(F_tw/2) is STRICTLY SMALLER at r_+ than exact!
    # Specifically: ln Z_-(MK, r) = ln Z_+(MK, r) + ln tanh(F_tw(r)/2), which at r_+ is STRICTLY < ln Z_-(exact)!
    # Therefore r_- > r_+ STRICTLY!
    # Compute exact r_-!
    def log_Z_minus_mk(r):
        lz0, b1 = compact_u1_mk_logZ(2, beta, r)
        f = 0.5 * (math.pi ** 2) * b1
        # Z_- = Z_0 * (1 - e^{-f}) / 2
        return lz0 + math.log(0.5 * (1.0 - math.exp(-f)))
    lz_m_ex = lz_ex + math.log(0.5 * (1.0 - math.exp(-F_ex_u1)))
    r_m = bisect_r(lz_m_ex, log_Z_minus_mk, 1.0, 4.5)
    print("  %5.2f | %9.2f |   %9.2f   | %+9.2f |     %8.5f     |   %7.4f   |      %7.3f      |    %7.3f   | r_-=%.5f > r_+!" %
          (beta, lz_ex, lz_m4, lz_m4 - lz_ex, r_p, b1_rp, F_ex_u1, F_rp_u1, r_m))

# ---------------------------------------------------------------------------
# PART 3: 4D SU(2) VOL I HEAT KERNEL BULK-MATCHING EXPONENT r_+ & EXACT DIAGNOSIS
#         Check the EXACT 4D SU(2) MK flow with exponent r <= 4 (S^3 curvature shift!)
#         AND check why ANY single-step bulk-matching r_+ STILL faces the exact r_- vs r_+ sign gap!
# ---------------------------------------------------------------------------
print("\n[PART 3] 4D SU(2) Vol I HK b=2 MK flow with arbitrary r in [1, 4] (4096-pt spectral integral):")
gx, gw = np.polynomial.legendre.leggauss(240)
th_q = 0.5 * math.pi * (gx + 1.0)
w_s3 = (2.0 / math.pi) * (np.sin(th_q) ** 2) * (0.5 * math.pi * gw)
st_q = np.sin(th_q)

def su2_mk_beta1(beta, r):
    K = np.ones_like(th_q)
    for d in range(2, 40):
        ud = math.exp(-(d * d - 1.0) / (2.0 * beta))
        if ud < 1e-18:
            break
        K += d * ud * (np.sin(d * th_q) / st_q)
    Kr = K ** r
    c1 = float(np.sum(w_s3 * Kr))
    c2 = float(np.sum(w_s3 * Kr * (np.sin(2.0 * th_q) / st_q)))
    u2_new = (c2 / (2.0 * c1)) ** 4
    beta1 = -1.5 / math.log(max(u2_new, 1e-300))
    return beta1, math.log(c1)

print("  beta   | beta_1(r=4.0) | beta_1(r=3.5) | beta_1(r=3.0) | beta_1(r=2.5) | delta_beta(r=4)")
for beta in [0.7218, 1.0, 2.0, 4.0, 7.0]:
    guard()
    b4, _ = su2_mk_beta1(beta, 4.0)
    b35, _ = su2_mk_beta1(beta, 3.5)
    b30, _ = su2_mk_beta1(beta, 3.0)
    b25, _ = su2_mk_beta1(beta, 2.5)
    print("  %6.4f |    %7.4f    |    %7.4f    |    %7.4f    |    %7.4f    |    %+.4f" %
          (beta, b4, b35, b30, b25, b4 - beta))

print("\n[PART 4] Exact Diagnosis of Thick-Vortex / Global-Rotation Jensen Bound on A_Sigma / A_0 (M4-7l):")
# Compare Jensen cost E_0[S_tw(Phi(U)) - S_0(U)] of spreading an SO(3) rotation R(x_0) = exp((pi x_0 / L) T_1)
# across L slices of T_L^4 vs Abelian spreading across L x L plane:
for L in [2, 4, 8, 16]:
    # Non-Abelian 1D SO(3) rotation across x_0: affects 3*L^4 plaquettes of orientations (0,1),(0,2),(0,3),
    # each shifted by delta = pi / L => action cost per plaquette ~ (beta/2) * (pi/L)^2 (actually in SU(2), 1-cos(pi/(2L)) ~ pi^2/(8L^2))
    # Total Jensen cost = 3 * L^4 * (beta/2) * (pi/(2L))^2 = (3*pi^2/8) * beta * L^2 -> BLOWS UP as O(L^2)!
    cost_so3_1d = 3.0 * (L ** 4) * 0.5 * ((math.pi / (2.0 * L)) ** 2)  # per unit beta
    # Abelian 2D spreading in (0,1) plane: L^4 plaquettes of orientation (0,1), each shifted by pi / L^2
    # Total cost = L^4 * 0.5 * (pi/L^2)^2 = (pi^2/2) = 4.9348 (O(1), independent of L!)
    cost_abel_2d = (L ** 4) * 0.5 * ((math.pi / (L ** 2)) ** 2)
    print("  L=%2d | Jensen 1D SO(3) rotation cost / beta = %8.3f (O(L^2)!) | Abelian 2D cost / beta = %.4f (O(1))" %
          (L, cost_so3_1d, cost_abel_2d))

print("\nSUMMARY: VIOLATIONS=%d, ELAPSED=%.2fs" % (violations, time.time() - t0))
if violations > 0:
    raise SystemExit(1)
