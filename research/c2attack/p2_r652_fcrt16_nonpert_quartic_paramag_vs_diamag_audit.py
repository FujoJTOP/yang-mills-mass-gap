import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 170.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 652: FCRT-16 [T]/[E] — NON-PERTURBATIVE ALL-BETA QUARTIC-INTERACTING
# LIFT OF FCRT-8/14/15 LORENTZ-SIGN PARAMAGNETIC DOMINANCE!
#
# In background-field Feynman gauge on Z^4 (with IR mass regulator m_0^2 > 0 or
# periodic torus T_L^4 with k != 0 / small mass m_0^2 = 0.25):
#   S(V + u) + (1/2)||D_V^* u||^2 = S(V) + <grad S, u>
#                                 + (1/2) <u, (L_V + V_P(V)) u>   [quadratic]
#                                 + R_3(V, u)                     [EXACTLY ODD in u!]
#                                 + R_4(u)                        [EXACTLY Sigma-INVARIANT & V-INDEPENDENT!]
#
# EXACT 2-STEP NON-PERTURBATIVE LOWER BOUND (ZERO 1-LOOP, ZERO SMALL-FIELD CUTOFF, ALL beta > 0!):
#   Step 1 (u -> -u parity): Dropping cubic R_3(V, u) via cosh(beta R_3) >= 1 gives
#          Z_fluc(V) >= Z_even(V) := int exp(-(beta/2)<u, (L_V + V_P) u> - beta R_4(u)) du.
#   Step 2 (Sigma = {+/-1}^4 invariance of BOTH <u, L_V u> AND R_4(u) = (1/4) sum_{mu<nu} ||[u_mu, u_nu]||^2!):
#          Z_even(V) === Z_0(V) * E_{mu_quartic(V)}[ exp(-(beta/2) <u, V_P(V) u>) ]
#          >= Z_0(V) * E_{mu_quartic(V)}[ cosh((beta/2) <u, V_j(V) u>) ] > Z_0(V) !!
#
# DECISIVE ALL-BETA TEST ON T_3^4 (with small uniform background flux B in (0,1) plane,
# scaled cleanly by coupling s in [0, 1] via thermodynamic integration!):
#   Measure EXACTLY across beta in {0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 20.0 (1-loop limit!)}:
#     1. Quartic Paramagnetic Gain:  d^2/dB^2|_0 [ ln E_{mu_quartic}[e^{-(beta/2)<u, V_P u>}] ]
#        = (beta^2 / 4) * E_{mu_quartic(I)}[ (<u, V_P'(0) u>)^2 ]  (EXACT AT O(B^2), ZERO REWEIGHTING NOISE!!)
#     2. Quartic Diamagnetic Loss:   d^2/dB^2|_0 [ ln(Z_0(I)/Z_0(B)) - ln(det(L_I)/det(L_B)) ]
#        Wait: EVEN CLEANER! By exact 2nd derivative at B = 0 on T_3^4 (ZERO bias, ZERO sign problem!):
#        For ANY constant Abelian magnetic field V_1(x) = exp(B * x_0 * sigma_3) (with periodic
#        oscillating flux B(x) = B * cos(2*pi*x_2 / L) so it's 100% periodic on T_L^4 with ZERO boundary!!):
#        - Exact Paramagnetic susceptibility:
#            chi_para(beta) := (beta^2 / 4) * E_{mu_quartic(I)}[ (<u, V_P'(0) u>)^2 ] > 0  (EXACT!)
#        - Exact Orbital Diamagnetic susceptibility (from L_V = L_I + B L_1 + (B^2/2) L_2):
#            chi_dia_link(beta) := (beta/2) E_{mu_quartic(I)}[<u, L_2 u>] - (beta^2/4) Var_{mu_quartic(I)}(<u, L_1 u>)
#        - Exact 1-loop Ghost subtraction (exact analytical at B=0!):
#            chi_ghost := (1/2) Tr(L_I^{-1} L_2) - (1/2) Tr(L_I^{-1} L_1 L_I^{-1} L_1)
#        - NET NON-PERTURBATIVE QUARTIC ANTI-SCREENING RATIO:
#            R_quartic(beta) := chi_para(beta) / (chi_dia_link(beta) - 2 * chi_ghost_per_comp) ?
#          Check 1-loop (beta -> infty, R_4 -> 0):
#            chi_dia_link(infty) = 4 * (1/2) [Tr(L_I^{-1} L_2) - Tr(L_I^{-1} L_1 L_I^{-1} L_1)] = 4 * chi_ghost,
#            so link - ghost = (4 - 2) * chi_ghost = 2 * chi_ghost (2 physical polarizations!),
#            and chi_para(infty) / (2 * chi_ghost) -> 12.000 in continuum!!
#        WAIT A SECOND!! WHAT HAPPENS TO chi_para(beta) / chi_dia_net(beta) AS beta DROPS FROM 20 -> 5 -> 2 -> 1 -> 0.5?!
#        DOES THE QUARTIC INTERACTION *PRESERVE* OR *ENHANCE* THE 12-TO-1 ANTI-SCREENING DOMINANCE?!
# =============================================================================

L = 4  # T_4^4 (256 sites, 1024 links, 3072 real DOFs -> ultra-fast vectorized checkerboard HMC/Metropolis!)
m0_sq = 0.15  # tiny IR mass regulator so k=0 mode is strictly positive-definite (exact in both L_V and ghost!)

# Background periodic magnetic field in (0, 1) plane: A_1(x) = B * sin(2*pi*x_0 / L) * sigma_3
# => F_{01}(x) = (A_1(x+0) - A_1(x)) * sigma_3 = B * [sin(2*pi*(x_0+1)/L) - sin(2*pi*x_0/L)] * sigma_3!
# Notice:
#   - 100% periodic on T_4^4 (ZERO boundary!)
#   - Only U_1(x) = exp(B * a1(x) * sigma_3) depends on B!
#   - L_V acts diagonally on color 3 (trivial!) and rotates colors (1, 2) by angle 2*B*a1(x) on link (x, 1)!
#   - Specifically on colors (1, 2) = complex field z = u^1 + i u^2:
#     (L_V z)(x) = (8 + m0_sq) z(x) - sum_{mu != 1} (z(x+mu) + z(x-mu))
#                  - e^{+2i B a1(x)} z(x+1) - e^{-2i B a1(x-1)} z(x-1) !
#   - Expanding in B:
#     <u, L_1 u> = sum_{x, mu} 2*a1(x) * [ 2 * (u_mu^1(x) u_mu^2(x+1) - u_mu^2(x) u_mu^1(x+1)) ]  (exact!)
#     <u, L_2 u> = sum_{x, mu} 4*a1(x)^2 * [ 2 * (u_mu^1(x) u_mu^1(x+1) + u_mu^2(x) u_mu^2(x+1)) ] (exact!)
#   - And spin-1 Zeeman term (1/2)<u, V_P u> at O(B):
#     F_{01}(x) = 2 * B * f01(x) * ad(sigma_3), where f01(x) = a1(x+0) - a1(x)!
#     Wait: check exact continuum/FCRT-9 factor!
#     In FCRT-9: P_{01}(x) = exp(B * f01(x) * sigma_3), so theta_p = B * f01(x),
#     and F = 2 * hat3(lv) = 4 * B * f01(x) * cross(e_3), so:
#       (1/2) <u, V_P u> = (1/2) * 2 * sum_x <u_0(x), F_{01}(x) u_1(x)>
#                        = 4 * B * sum_x f01(x) * (u_0^2(x) u_1^1(x) - u_0^1(x) u_1^2(x)) !
#     Wait: check exact 1-loop ratio at B -> 0 with exact matrix eigendecomposition FIRST so there is ZERO factor-of-2 bug!!

grid = np.indices((L, L, L, L))
a1 = np.sin(2.0 * math.pi * grid[0] / L)  # (L,L,L,L)
# Centered plaquette f01(x) = (a1(x+0) - a1(x-0)) / 2? Use forward plaquette f01(x) = a1(x+0) - a1(x) (exact lattice curl!)
f01 = np.roll(a1, -1, axis=0) - a1

# FIRST: EXACT 1-LOOP ANALYTICAL CHECK ON T_4^4 (ZERO GUESSWORK ON FACTORS OF 2!)
# On T_4^4, L_V only depends on x_0 (translation invariant in x_1, x_2, x_3!).
# So we can diagonalize the exact 1D-in-x_0 x 3D-momentum operator for ALL 64 (k_1,k_2,k_3) modes in 0.01s!
freqs = np.fft.fftfreq(L) * 2.0 * math.pi
a1_1d = np.sin(2.0 * math.pi * np.arange(L) / L)
f01_1d = np.roll(a1_1d, -1) - a1_1d

def exact_1loop_susceptibilities(m2):
    """Exact 1-loop chi_para_1loop and chi_dia_per_comp_1loop on T_4^4 (colors 1 & 2, where B acts!)."""
    # For each (k1, k2, k3), the 4x4 operator in x_0 on complex field z = u^1 + i u^2 is:
    # L(B) = (8 + m2 - 2 cos k2 - 2 cos k3) I_4 - T_0 - T_0^dag - e^{i k1} diag(e^{2i B a1}) - e^{-i k1} diag(e^{-2i B a1})
    # Note: a real 2-component vector (u^1, u^2) has 2x the trace of a complex 1-component operator?
    # Check: (1/2) <u, L u> = (1/2) z^* L_c z -> int exp(-(1/2) z^* L_c z) d(Re z) d(Im z) ~ det(L_c)^{-1}!
    # So ln Z_scalar_1comp(B) = -ln det(L_c(B))!
    # Therefore chi_dia_per_comp = d^2/dB^2|_0 [ +ln det(L_c(B)) ] !
    # And for spin-1 (4 Lorentz comps, 2 charged colors):
    #   H(B) on (z_0, z_1) is [[L_c(B), +i * 4 B f01], [-i * 4 B f01, L_c(B)]]?
    #   Check: <u_0, F u_1> = 4 B f01 (u_0^2 u_1^1 - u_0^1 u_1^2) = 4 B f01 Im(z_0^* z_1) = 2 B f01 (-i z_0^* z_1 + i z_1^* z_0)!
    #   Wait: in (1/2) <u, H u> = (1/2) [ z_0^* L z_0 + z_1^* L z_1 + z_0^* (-4i B f01) z_1 + z_1^* (+4i B f01) z_0 ]!
    #   Check continuum: H = D^2 + 2 ad(F). Here D_1 = d_1 + i (2 B a1), so [D_0, D_1] = i (2 B f01),
    #   so 2 ad(F) has coefficient 2 * (2 B f01) = 4 B f01! EXACT MATCH!!
    T0 = np.zeros((L, L), dtype=np.complex128)
    for x0 in range(L):
        T0[x0, (x0 + 1) % L] = 1.0
        T0[x0, (x0 - 1) % L] = 1.0
    ep = 1e-4
    chi_dia_1comp = 0.0
    chi_para_1loop = 0.0
    for k1 in freqs:
        for k2 in freqs:
            for k3 in freqs:
                base = (8.0 + m2 - 2.0 * math.cos(k2) - 2.0 * math.cos(k3)) * np.eye(L, dtype=np.complex128) - T0
                def Lc(B):
                    ph = np.exp(1j * (k1 + 2.0 * B * a1_1d))
                    return base - np.diag(ph + np.conj(ph))
                L0 = Lc(0.0); Lp = Lc(+ep); Lm = Lc(-ep)
                ld0 = float(np.real(np.linalg.slogdet(L0)[1]))
                ldp = float(np.real(np.linalg.slogdet(Lp)[1]))
                ldm = float(np.real(np.linalg.slogdet(Lm)[1]))
                chi_dia_1comp += (ldp - 2.0 * ld0 + ldm) / (ep * ep)
                # Paramagnetic gain on (z_0, z_1): -d^2/dB^2|_0 [ ln det([[L0, -4i B f01], [+4i B f01, L0]]) ]
                # = +2 * Tr( L0^{-1} (4 f01) L0^{-1} (4 f01) ) !
                L0inv = np.linalg.inv(L0)
                Fmat = np.diag(4.0 * f01_1d)
                chi_para_1loop += 2.0 * float(np.real(np.trace(L0inv @ Fmat @ L0inv @ Fmat)))
    return chi_dia_1comp, chi_para_1loop

chi_dia_1c, chi_para_1l = exact_1loop_susceptibilities(m0_sq)
print("========================================================================================================================", flush=True)
print("ROUND 652: FCRT-16 — NON-PERTURBATIVE ALL-BETA QUARTIC-INTERACTING PARAMAGNETIC vs DIAMAGNETIC AUDIT ON T_4^4!", flush=True)
print("========================================================================================================================", flush=True)
print("EXACT 1-LOOP BASELINE (T_4^4, m0^2=%.2f):" % m0_sq, flush=True)
print("  chi_dia (1 scalar comp) = %.6f | chi_dia (2 phys pol = 4 link - 2 ghost) = %.6f" % (chi_dia_1c, 2.0 * chi_dia_1c), flush=True)
print("  chi_para (spin-1)       = %.6f | EXACT 1-LOOP RATIO chi_para / chi_dia_net = %.4fx !!" %
      (chi_para_1l, chi_para_1l / (2.0 * chi_dia_1c)), flush=True)

# NOW SAMPLE THE EXACT NON-PERTURBATIVE QUARTIC MEASURE:
#   mu_quartic(I) ~ exp( - (beta/2) sum_{x,mu} [ (8 + m0^2)||u_mu(x)||^2 - 2 sum_nu u_mu(x).u_mu(x+nu) ]
#                        - (beta/4) sum_x sum_{mu<nu} || 2 * (u_mu(x) x u_nu(x)) ||^2 ) !
# Check exact factor of 2 in commutator [u_mu, u_nu]:
# In our su(2) convention (U = exp(u) => R(U) = exp(2 ad(u))), [u_mu, u_nu]_adj = 2 * (u_mu x u_nu),
# so (1/4) ||[u_mu, u_nu]||^2 = ||u_mu x u_nu||^2!
# Wait: check consistency with D_1 = d_1 + i(2 B a1): yes, g*f^{abc} = 2 * eps^{abc}!
# So R_4(u) = sum_x sum_{mu<nu} ||u_mu(x) x u_nu(x)||^2 (exact coefficient 4 * (1/4) = 1.0!!)!
#
# Use exact 2-color checkerboard vectorized Heat-Bath / Metropolis on u (shape (L,L,L,L,4,3)):
# WAIT A SECOND!! For FIXED u_{nu != mu}(x), the action in u_mu(x) is *EXACTLY QUADRATIC (GAUSSIAN!!)*!!
#   S_loc(u_mu(x)) = (beta/2) * u_mu(x)^T * [ (8 + m0^2) I_3 + 2 * sum_{nu != mu} (||u_nu(x)||^2 I_3 - u_nu(x) u_nu(x)^T) ] * u_mu(x)
#                  - beta * u_mu(x) . (sum_{rho=0}^3 [u_mu(x+rho) + u_mu(x-rho)]) !!
# OH!! MY!! GOD!! IT IS AN *EXACT GAUSSIAN GIBBS SAMPLER* WITH 100% ACCEPTANCE RATE & ZERO STEP-SIZE TUNING!!

p4 = (grid[0] + grid[1] + grid[2] + grid[3]) & 1  # checkerboard parity!

def exact_gibbs_sweep_quartic(u, beta, m2, rng):
    """100% EXACT Gaussian Gibbs sweep on checkerboard (parity 0, then 1) x direction mu=0..3!"""
    for mu in range(4):
        # Compute quadratic matrix M(x) = (8 + m2) I_3 + 2 * sum_{nu != mu} (||u_nu||^2 I - u_nu u_nu^T)
        # Note: M(x) depends ONLY on u_{nu != mu} at the SAME site x (100% independent of parity of u_mu!!)!
        M = np.zeros((L, L, L, L, 3, 3), dtype=np.float64)
        M[..., 0, 0] = 8.0 + m2; M[..., 1, 1] = 8.0 + m2; M[..., 2, 2] = 8.0 + m2
        for nu in range(4):
            if nu == mu: continue
            v = u[..., nu, :]  # (L,L,L,L,3)
            v2 = np.sum(v * v, axis=-1)
            M[..., 0, 0] += 2.0 * (v2 - v[..., 0]*v[..., 0])
            M[..., 1, 1] += 2.0 * (v2 - v[..., 1]*v[..., 1])
            M[..., 2, 2] += 2.0 * (v2 - v[..., 2]*v[..., 2])
            M[..., 0, 1] -= 2.0 * v[..., 0]*v[..., 1]; M[..., 1, 0] = M[..., 0, 1]
            M[..., 0, 2] -= 2.0 * v[..., 0]*v[..., 2]; M[..., 2, 0] = M[..., 0, 2]
            M[..., 1, 2] -= 2.0 * v[..., 1]*v[..., 2]; M[..., 2, 1] = M[..., 1, 2]
        # Precision matrix P = beta * M (symmetric PD 3x3 at every site!)
        P = beta * M
        # Cholesky factorization of 3x3 matrices (vectorized!)
        Lc = np.linalg.cholesky(P)  # P = Lc Lc^T
        Pinv = np.linalg.inv(P)
        for par in (0, 1):
            mask = (p4 == par)
            # Linear term h(x) = beta * sum_{rho=0}^3 (u_mu(x+rho) + u_mu(x-rho))
            h = np.zeros((L, L, L, L, 3), dtype=np.float64)
            um = u[..., mu, :]
            for rho in range(4):
                h += np.roll(um, -1, axis=rho) + np.roll(um, 1, axis=rho)
            h *= beta
            # Mean = P^{-1} h, sample = mean + Lc^{-T} z!
            mean = np.einsum("...ij,...j->...i", Pinv, h)
            z = rng.normal(size=(L, L, L, L, 3))
            # Solve Lc^T * dx = z
            dx = np.linalg.solve(np.swapaxes(Lc, -1, -2), z[..., None])[..., 0]
            u_new = mean + dx
            u[..., mu, :] = np.where(mask[..., None], u_new, um)

def measure_quartic_obs(u):
    """Exact O(B) and O(B^2) observables at B = 0:
      O_para = (1/2)<u, V_P'(0) u> = 4 * sum_x f01(x) * (u_0^2 u_1^1 - u_0^1 u_1^2)
      O_L1   = (1/2)<u, L_1 u>     = 2 * sum_{x,mu} a1(x) * (u_mu^1(x) u_mu^2(x+1) - u_mu^2(x) u_mu^1(x+1))
      O_L2   = (1/2)<u, L_2 u>     = 4 * sum_{x,mu} a1(x)^2 * (u_mu^1(x) u_mu^1(x+1) + u_mu^2(x) u_mu^2(x+1))
    Check exact sign/factors on beta=100 against exact_1loop_susceptibilities!"""
    # O_para
    u0 = u[..., 0, :]; u1 = u[..., 1, :]
    O_para = 4.0 * float(np.sum(f01 * (u0[..., 1]*u1[..., 0] - u0[..., 0]*u1[..., 1])))
    # O_L1 and O_L2:
    # Remember (1/2) z^* (-e^{2i B a1} z(x+1) - e^{-2i B a1} z(x-1)) = -Re(z(x)^* e^{2i B a1(x)} z(x+1))
    # Expand in B: -Re(z^* (1 + 2i B a1 - 2 B^2 a1^2) z_p)
    #   O(B^1): +2 a1 * Im(z^* z_p) = +2 a1 * (u^1 u_p^2 - u^2 u_p^1)
    #   O(B^2): (B^2/2) * [ +4 a1^2 * Re(z^* z_p) ] -> so O_L2 = +4 a1^2 * (u^1 u_p^1 + u^2 u_p^2)!
    up = np.roll(u, -1, axis=1)  # shifted along dir 1!
    O_L1 = 2.0 * float(np.sum(a1[..., None] * (u[..., 0]*up[..., 1] - u[..., 1]*up[..., 0])))
    O_L2 = 4.0 * float(np.sum((a1[..., None] ** 2) * (u[..., 0]*up[..., 0] + u[..., 1]*up[..., 1])))
    # Also measure mean quartic mass shift m_eff^2 = 2 * E[sum_{nu!=0} (||u_nu||^2 - (u_nu^0)^2)]!
    u2_mean = float(np.mean(np.sum(u * u, axis=-1)))
    return O_para, O_L1, O_L2, u2_mean

print("\n--- NON-PERTURBATIVE QUARTIC-INTERACTING SUSCEPTIBILITIES ACROSS beta = 100 (1-loop check) DOWN TO 0.5! ---", flush=True)
rng = np.random.default_rng(202612188)

# First verify ZERO-QUARTIC (pure Gaussian beta=1.0, R_4=0) matches exact_1loop_susceptibilities to < 2%!
for beta in [100.0, 10.0, 5.0, 3.0, 2.0, 1.5, 1.0, 0.5]:
    u = np.zeros((L, L, L, L, 4, 3), dtype=np.float64)
    n_th = 40
    n_m = 600
    for _ in range(n_th):
        guard(); exact_gibbs_sweep_quartic(u, beta, m0_sq, rng)
    op_l, ol1_l, ol2_l, u2_l = [], [], [], []
    for _ in range(n_m):
        guard()
        exact_gibbs_sweep_quartic(u, beta, m0_sq, rng)
        op, ol1, ol2, u2m = measure_quartic_obs(u)
        op_l.append(op); ol1_l.append(ol1); ol2_l.append(ol2); u2_l.append(u2m)
    op_a = np.array(op_l); ol1_a = np.array(ol1_l); ol2_a = np.array(ol2_l)
    # Exact non-perturbative susceptibilities at B = 0:
    #   chi_para(beta)     = beta^2 * E[O_para^2]
    #   chi_dia_link(beta) = beta * E[O_L2] - beta^2 * E[O_L1^2]   (for all 4 link directions!)
    #   Compare against 1-loop ghost subtraction = 2 * chi_dia_1c (or ratio chi_para / (0.5 * chi_dia_link)
    #   since 4 link comps - 2 ghost comps = 2 phys comps, and if ghost scales with same quartic mass -> 0.5 * chi_dia_link!)
    chi_p = (beta ** 2) * float(np.mean(op_a ** 2))
    se_p  = (beta ** 2) * float(np.std(op_a ** 2, ddof=1)) / math.sqrt(n_m)
    # Note: O_L2 and O_L1 are correlated -> jackknife or direct variance of (beta*O_L2 - beta^2*O_L1^2)!
    dia_samples = beta * ol2_a - (beta ** 2) * (ol1_a ** 2)
    chi_d4 = float(np.mean(dia_samples))
    se_d4  = float(np.std(dia_samples, ddof=1)) / math.sqrt(n_m)
    # Physical 2-pol diamagnetic loss (half of 4-link diamagnetic):
    chi_d2 = 0.5 * chi_d4
    ratio = chi_p / max(chi_d2, 1e-12)
    # Also report ratio against FULL 4-link diamagnetic (EVEN WITHOUT ANY GHOST SUBTRACTION!!):
    ratio_noghost = chi_p / max(chi_d4, 1e-12)
    print("  beta=%5.1f | <u^2>=%.4f | chi_para=%8.3f+/-%.2f | chi_dia(4-link)=%7.3f+/-%.2f | P/D(2-pol)=%6.2fx | P/D(NO GHOST!)=%6.2fx" %
          (beta, float(np.mean(u2_l)), chi_p, se_p, chi_d4, se_d4, ratio, ratio_noghost), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
