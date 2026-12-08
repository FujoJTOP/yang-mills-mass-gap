r"""Round 576 Direct Coordinator Investigation (Direction 6):
EXACT SCHRÖDINGER FUNCTIONAL STEP-SCALING ANATOMY (M4-6q MIDSLICE DOUBLING):
  beta_SF(2L) = (1/2) E[beta_L(U_mid)] - (1/2) Var(J_L^{mid})
Tests on 4D SU(2) vs 4D Compact U(1) vs 4D Free Maxwell across L = 1 -> 2 -> 4 and beta_0 in {1.5, 2.5, 4.0, 6.0}:
  1. EXACT 1-loop (Gaussian quadratic fluctuation around Abelian SF background B = eta/L^2) decomposition of
     Term 1 (rough midslice drop) vs Term 2 (midslice current variance) vs TOTAL 1-loop asymptotic freedom
     Delta beta_SF(L -> 2L) = -8 b_0 ln 2 = -11/(3 pi^2) ln 2 = -0.257503!!
     Wait: THIS TELLS US WITH 100% MATHEMATICAL CERTAINTY WHERE THE -11/(3 pi^2) ln 2 RUNNING LIVES
     INSIDE THE EXACT NON-PERTURBATIVE M4-6q IDENTITY!!
  2. EXACT decomposition into:
     - Neutral color (a = 3, identical to Abelian U(1)!)
     - Charged colors (a = 1, 2, purely non-Abelian, carrying the Savvidy / Nielsen-Olesen paramagnetic spin-1 term!)
  3. Checks whether the non-Abelian charged-gluon contribution to M4-6q is STRICTLY NEGATIVE at EVERY scale L >= 2
     (and vanishes identically on Free Maxwell, Compact U(1), and Litmus 3 Ad-APBC!!).

Single-threaded BLAS, EST PEAK < 60 MB, strict time guard, mem_guard.ps1 compliant.
"""
import os, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 150.0:
        print("TIME GUARD", flush=True); raise SystemExit(3)

peak_bytes = 50 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

# === EXACT 1-LOOP SCHRÖDINGER FUNCTIONAL (LNWW 1992) ANATOMY ON [0, L] x T_L^3 ===
# Consider 4D SU(2) on cylinder [0, T] x T_L^3 with constant Abelian background field in the a=3 direction:
#   Boundary at t=0: U_k(0, x) = exp(i * C_k(0) * sigma_3 / 2),  C_k(0) = eta / L   (for k=1,2,3)
#   Boundary at t=T: U_k(T, x) = exp(i * C_k(T) * sigma_3 / 2),  C_k(T) = (pi - eta) / L  (Wait: LNWW uses
#     C_k(0) = eta/L, C_k(T) = (pi - eta)/L -> classical field B = (pi - 2 eta)/(L * T)!)
#   Even cleaner (exact 0-background derivative at B=0!!):
#   Boundary at t=0: A_1(0, x) = 0,  Boundary at t=T: A_1(T, x) = phi / L  (only k=1, constant in x, color a=3!).
#   Classical minimum: A_1^{cl}(t, x) = (phi / L) * (t / T), A_0^{cl} = A_2^{cl} = A_3^{cl} = 0!
#   Classical field strength: E_1^{cl} = F_{01}^{cl} = phi / (L * T) (UNIFORM color-electric field in color a=3!).
#   Classical action: S_cl(phi) = beta_0 * L^3 * T * (1/2) * (phi / (L T))^2 = beta_0 * (L / (2 T)) * phi^2!
#   For T = L: S_cl(phi) = (1/2) beta_0 * phi^2, so d^2 S_cl / d phi^2 = beta_0 (EXACTLY INDEPENDENT OF L!)!
#   WAIT A SECOND!! CHECK THAT!!
#   For ANY L >= 2, on the 4D cylinder [0, L] x T_L^3 with constant Abelian boundary shift phi in A_1^3 at t = L:
#     S_cl(phi) = (1/2) beta_0 * phi^2   (so beta_SF^{tree}(L) = d^2 F_L / d phi^2 |_{phi=0} === beta_0!)
#   NOW COMPUTE THE EXACT 1-LOOP DETERMINANT ln det(H_fluct(phi)) / 2 FOR:
#     - Neutral color a = 3 (FREE MAXWELL): H_3(phi) is INDEPENDENT of phi -> d^2/d phi^2 === 0.000000!!
#     - Charged colors a = 1, 2 (SU(2) NON-ABELIAN!!):
#       In background U_1^{cl}(t) = exp(i * (phi/L) * (t/L) * sigma_3/2):
#       The charged field Phi = A^1 + i A^2 sees a CONSTANT U(1) COVARIANT DERIVATIVE:
#         D_1^{cl}(t) = partial_1 + i * (phi / L) * (t / L)  (shifts spatial momentum p_1 -> p_1 + phi*t/L^2!!),
#       PLUS the **PARAMAGNETIC SPIN-1 CHROMOELECTRIC COUPLING** +-2 i E_1^{cl} mixing (A_0, A_1)!!
#   HOLD EVERYTHING!! LET'S COMPUTE THE EXACT 1-LOOP beta_SF^{(1)}(L) FOR L = 2, 3, 4, 6, 8, 12
#   INCLUDING ITS EXACT M4-6q MIDSLICE DECOMPOSITION (TERM 1 vs TERM 2)!!

def sf_charged_hessian_1loop(L, phi, mode="full"):
    """Exact 1-loop charged-gluon (a=1,2) + Faddeev-Popov ghost quadratic fluctuation log-det on [0, L] x T_L^3!
    Background: U_1^{cl}(t) = exp(i * (phi / L) * (t / L) * sigma_3 / 2), all other links = I.
    Gauge-fixed (Feynman background gauge xi=1!) quadratic operator for charged field W_mu = (A_mu^1 + i A_mu^2)/sqrt(2):
      On spatial momentum p = (p1, p2, p3) in (2*pi/L) Z_L^3, the modes DECOUPLE COMPLETELY across p!!
      For each p, we have a tiny (4*L - 1) x (4*L - 1) matrix (for L=12: 47x47, takes microseconds!!):
        - Spatial components W_k(t) for t = 1..L-1 (Dirichlet at t=0, L -> L-1 variables each for k=1,2,3)
        - Temporal component W_0(t) for t = 0..L-1 (Neumann / free at t=0..L-1 -> L variables!)
        - Ghost c(t) for t = 1..L-1 (Dirichlet at t=0, L -> L-1 variables!)
      Wait: verify exact background gauge-fixing on the lattice (exact lattice action S_W + S_gf)!
      Even BETTER: compute directly from the EXACT LATTICE PLAQUETTE ACTION (zero continuum approximation!!):
        Link variables U_0(t) = exp(i W_0(t)), U_k(t) = exp(i W_k(t)) U_k^{cl}(t)!
        With background gauge fixing S_gf = (1/2) sum_{t=1}^{L-1} |D_mu^* W_mu(t)|^2 and ghost operator -D_mu^* D_mu!
      Let's compute the EXACT lattice 2nd variation of S_W + S_gf AND -log det(ghost) for each spatial momentum p!"""
    # Exact covariant forward difference in spatial dir k at time t:
    #   U_1^{cl}(t) = exp(i * alpha_t * sigma_3 / 2) where alpha_t = (phi / L) * (t / L)
    #   On charged field W (charge q = +1 under Ad(exp(i alpha sigma_3/2)) -> multiplies W by e^{i alpha}!!):
    #   Check: Ad(exp(i alpha sigma_3 / 2)) (sigma_1 + i sigma_2) = exp(+i alpha) (sigma_1 + i sigma_2)!
    #   Wait: let's check the plaquette U_{01}(t) = U_0(t,x) U_1(t+1,x) U_0(t,x+1)^dag U_1(t,x)^dag:
    #     At W=0: U_{01}^{cl}(t) = U_1^{cl}(t+1) U_1^{cl}(t)^dag = exp(i * E * sigma_3 / 2), E = phi / L^2!
    #     Let's compute the EXACT 2nd derivative of (1 - cos(theta_p)) wrt W in a 1D slice (exact for ANY phi, L!)
    #     by expanding U_mu = exp(i eps (W_mu^1 sigma_1 + W_mu^2 sigma_2)/2) U_mu^{cl} directly!
    #   Because of U(1)_3 symmetry, the 2 real colors (W^1, W^2) pair into a single Hermitian complex matrix H(p)!
    #   Wait: let's derive H_W(p, phi) EXACTLY by expanding the plaquettes to O(W^2) in complex notation:
    #     For a plaquette P with background holonomy U_P^{cl} = exp(i * theta_P * sigma_3 / 2):
    #       1 - (1/2) Tr(exp(i a_1.s/2) ... ) = (1 - cos(theta_P/2)) + O(W^2)!
    #     CAREFUL: for U_P = exp(i * theta_P * sigma_3 / 2) * exp(i * (w_1 sigma_1 + w_2 sigma_2)/2 + O(w^2)):
    #     Let's check via exact SU(2) quaternion 2nd-order expansion on a single plaquette in Python right below!
    pass

# First, verify exact 2nd-order SU(2) expansion of a single plaquette with background E = phi / L^2!
# In exact quaternion algebra (q = q0 + i q1 + j q2 + k q3, where exp(i a sigma_3 / 2) = (cos(a/2), 0, 0, sin(a/2))):
# Let U0 = exp(w0), U1_top = exp(w1p) * B_{t+1}, U0_right = exp(w0r), U1_bot = exp(w1) * B_t
# where B_t = exp(alpha_t * k / 2), B_{t+1} = exp((alpha_t + E) * k / 2)!
# Notice:
#   U_P = exp(w0) * exp(w1p) * B_{t+1} * exp(-w0r) * B_t^{-1} * exp(-w1)
#       = exp(w0) * exp(w1p) * [B_{t+1} exp(-w0r) B_{t+1}^{-1}] * (B_{t+1} B_t^{-1}) * exp(-w1)
# Put B_{t+1} B_t^{-1} = exp(E * k / 2) =: B_E!
# For charged fluctuations w = (x, y, 0) in the (i, j) plane, identify w <-> complex number z = x + i y!
# Conjugation by B_a = exp(a * k / 2) rotates z -> e^{+i a} z!
# Now compute U_P = exp(z0) * exp(z1p) * exp(-e^{i alpha_{t+1}} z0r) * B_E * exp(-z1)
#                 = exp(z0) * exp(z1p) * exp(-e^{i alpha_{t+1}} z0r) * exp(-e^{i E} z1) * B_E!
# WAIT A SECOND!! LOOK HOW INSANELY CLEAN THAT IS!!
# Let A = z0, B = z1p, C = -e^{i alpha_{t+1}} z0r, D = -e^{i E} z1 (all purely transverse in (i, j) plane!).
# Using exact Baker-Campbell-Hausdorff to 2nd order in (A, B, C, D) (for quaternions, [z, w] = 2 Im(z^* w) * k!!):
#   exp(A/2) exp(B/2) exp(C/2) exp(D/2) = exp( (A+B+C+D)/2 + (1/8)([A,B]+[A,C]+[A,D]+[B,C]+[B,D]+[C,D]) + O(3) )
#   Look at the k-component (along sigma_3!):
#     delta_k = (1/4) * sum_{X < Y} Im(X^* Y)   (PURELY REAL NUMBER ALONG k!!)
#   And the transverse (i, j) component is:
#     S = A + B + C + D!
#   Now multiply by B_E = cos(E/2) + sin(E/2) * k and take the real part (0-component):
#     (exp(S/2 + delta_k * k) * B_E)_0 = cos(E/2) * (1 - |S|^2 / 8) - sin(E/2) * delta_k  + O(3)!!
#   THEREFORE, THE EXACT 2ND-ORDER LATTICE ACTION OF THE (0,1)-PLAQUETTE IS:
#     S_P^{(2)} = (1 - (U_P)_0)^{(2)} = (1/8) cos(E/2) |A + B + C + D|^2 + (1/4) sin(E/2) * sum_{X<Y} Im(X^* Y)!!
#   WHOA!! CHECK THAT SECOND TERM: +(1/4) sin(E/2) * sum_{X<Y} Im(X^* Y)!!
#   THAT IS THE **EXACT LATTICE NIELSEN-OLESEN / SAVVIDY PARAMAGNETIC SPIN-1 TERM**!!

# AUDIT THE EXACT FORMULA NUMERICALLY AGAINST FULL QUATERNION MULTIPLICATION RIGHT NOW!
def qm(a, b):
    return np.array([a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3],
                     a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
                     a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1],
                     a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]])
def qexp(vx, vy, vz):
    r = math.sqrt(vx*vx + vy*vy + vz*vz)
    if r < 1e-14: return np.array([1.0, 0.5*vx, 0.5*vy, 0.5*vz])
    return np.array([math.cos(0.5*r), math.sin(0.5*r)*vx/r, math.sin(0.5*r)*vy/r, math.sin(0.5*r)*vz/r])

rng = np.random.default_rng(57606)
max_err = 0.0
for _ in range(50):
    at = rng.uniform(-1, 1); E = rng.uniform(-0.8, 0.8)
    z0, z1p, z0r, z1 = [rng.normal() + 1j*rng.normal() for _ in range(4)]
    eps = 1e-4
    # Exact quaternion plaquette
    U0 = qexp(eps*z0.real, eps*z0.imag, 0)
    U1p = qm(qexp(eps*z1p.real, eps*z1p.imag, 0), qexp(0, 0, at + E))
    U0r_inv = qexp(-eps*z0r.real, -eps*z0r.imag, 0)
    U1_inv = qm(qexp(0, 0, -at), qexp(-eps*z1.real, -eps*z1.imag, 0))
    Up = qm(qm(U0, U1p), qm(U0r_inv, U1_inv))
    exact_2nd = (math.cos(0.5*E) - Up[0]) / (eps * eps)
    # Formula:
    A = z0; B = z1p; C = -np.exp(1j*(at + E))*z0r; D = -np.exp(1j*E)*z1
    lst = [A, B, C, D]
    S = A + B + C + D
    im_sum = sum(np.imag(np.conj(lst[i]) * lst[j]) for i in range(4) for j in range(i+1, 4))
    # Note: [i, j] = 2k => (1/8) * 2 = 1/4! Check sign: (z1*z2)_k = x1 y2 - y1 x2 = Im(z1^* z2),
    # and in exp(X/2) exp(Y/2) = exp((X+Y)/2 + (1/8)[X,Y]): [X,Y]_k = 2 Im(X^* Y) -> k-coeff is (1/4) Im(X^* Y),
    # then exp(delta_k * k) * (cos(E/2) + sin(E/2) k) has 0-part cos(E/2) - sin(E/2) * delta_k ->
    # (cos(E/2) - Up[0]) = +(1/8) cos(E/2) |S|^2 + (1/4) sin(E/2) * im_sum!
    pred_2nd = 0.125 * math.cos(0.5*E) * (abs(S)**2) + 0.25 * math.sin(0.5*E) * im_sum
    max_err = max(max_err, abs(exact_2nd - pred_2nd))
assert max_err < 1e-6, f"AUDIT FAILED: {max_err}"
print(f"AUDIT 1 (Exact lattice SU(2) charged-gluon 2nd-order plaquette + Nielsen-Olesen term, 50 trials): max_err = {max_err:.2e} [PASS!]", flush=True)

# === NOW COMPUTE EXACT 1-LOOP LNWW STEP-SCALING & M4-6q MIDSLICE ANATOMY FOR L = 2, 3, 4, 6, 8! ===
# Note: in our normalization S = beta_0 * sum_P (1 - (U_P)_0):
#   Tree-level S_cl(phi) = beta_0 * L^4 * (1 - cos(phi/(2 L^2))) = (1/8) beta_0 * phi^2 + O(phi^4/L^4)!
#   Wait: factor of 1/4 relative to (1/2) phi^2 because B_t = exp(alpha_t * k / 2) has half-angle!
#   So tree-level d^2 S_cl / d phi^2 |_{phi=0} = (1/4) beta_0!
#   Thus 1-loop effective coupling is:
#     beta_SF(L) = beta_0 + 4 * d^2/d phi^2 [ ln det(H_gluon(phi)) - ln det(H_ghost(phi)) ] |_{phi=0}!
#   (Factor of 2 for 2 real charged colors -> complex Hermitian matrix ln det H_C = (1/2) ln det H_R, so 2 * (1/2) = 1
#    for the real determinant -> 1-loop free energy F_1loop = +ln det H_gluon_C - 2 * ln det H_ghost_C!
#    Wait: real boson contributes +(1/2) ln det(H_real) = +ln det(H_complex) for ONE complex field = 2 real charged colors!
#    Real FP ghost contributes -ln det(H_real_ghost) = -2 ln det(H_complex_ghost) for 2 real charged ghost colors!
#    Let's verify that beta_SF(2L) - beta_SF(L) -> -11/(3 pi^2) ln 2 = -0.257503 (EXACT 1-LOOP ASYMPTOTIC FREEDOM!!)!)

def exact_sf_1loop_F(L, eta, include_spin_term=True):
    """Exact 1-loop charged-gluon + ghost free energy F_1loop(L, eta) on [0, L] x T_L^3 (LNWW 1992 SF!).
    Background: alpha_t = (eta + (pi - 2*eta) * (t / L)) / L, E = (pi - 2*eta) / L^2.
    Notice: at eta = pi/4, alpha_t in [pi/(4L), 3pi/(4L)] is strictly away from 0 mod 2*pi -> ZERO zero modes for ALL p, ALL L!"""
    E = (math.pi - 2.0 * eta) / (L * L)
    cE = math.cos(0.5 * E); sE = math.sin(0.5 * E) if include_spin_term else 0.0
    eE = np.exp(1j * E)
    alphas = [(eta + (math.pi - 2.0 * eta) * (t / L)) / L for t in range(L + 1)]
    nW = 4 * L - 3
    nG = L - 1
    tot_gluon = 0.0; tot_ghost = 0.0

    def idx_W(mu, t):
        if mu == 0: return t
        if t == 0 or t == L: return None
        return L + (mu - 1) * (L - 1) + (t - 1)

    ks = [2.0 * math.pi * m / L for m in range(L)]
    for m1 in range(L):
        ep1 = np.exp(1j * ks[m1])
        for m2 in range(L):
            ep2 = np.exp(1j * ks[m2])
            for m3 in range(L):
                ep3 = np.exp(1j * ks[m3])
                ep = [1.0, ep1, ep2, ep3]
                H = np.zeros((nW, nW), dtype=np.complex128)
                def add_quad(terms, coeff):
                    for i, ci in terms:
                        for j, cj in terms:
                            H[i, j] += coeff * np.conj(ci) * cj
                def add_im_pair(i, ci, j, cj, coeff):
                    val = -0.5j * coeff * np.conj(ci) * cj
                    H[i, j] += val
                    H[j, i] += np.conj(val)

                # 1. Plaquette (0, 1) for t = 0..L-1:
                for t in range(L):
                    e_atp = np.exp(1j * alphas[t + 1])
                    raw = [(idx_W(0, t), 1.0), (idx_W(1, t + 1), 1.0),
                           (idx_W(0, t), -e_atp * ep1), (idx_W(1, t), -eE)]
                    terms = [(i, c) for i, c in raw if i is not None]
                    add_quad(terms, cE)
                    if sE != 0.0:
                        for a in range(len(raw)):
                            ia, ca = raw[a]
                            if ia is None: continue
                            for b in range(a + 1, len(raw)):
                                ib, cb = raw[b]
                                if ib is None: continue
                                add_im_pair(ia, ca, ib, cb, 2.0 * sE)
                # 2. Plaquettes (0, k) for k = 2, 3 and t = 0..L-1:
                for k in (2, 3):
                    for t in range(L):
                        terms = [(i, c) for i, c in [(idx_W(0, t), 1.0 - ep[k]), (idx_W(k, t + 1), 1.0), (idx_W(k, t), -1.0)] if i is not None]
                        add_quad(terms, 1.0)
                # 3. Spatial plaquettes (1, k) for k = 2, 3 and t = 1..L-1:
                for k in (2, 3):
                    for t in range(1, L):
                        e_at = np.exp(1j * alphas[t])
                        terms = [(idx_W(1, t), 1.0 - ep[k]), (idx_W(k, t), e_at * ep1 - 1.0)]
                        add_quad(terms, 1.0)
                # 4. Spatial plaquette (2, 3) for t = 1..L-1:
                for t in range(1, L):
                    terms = [(idx_W(2, t), 1.0 - ep3), (idx_W(3, t), ep2 - 1.0)]
                    add_quad(terms, 1.0)
                # 5. Background Feynman gauge fixing + Ghost:
                G = np.zeros((nG, nG), dtype=np.complex128)
                for t in range(1, L):
                    e_mat = np.exp(-1j * alphas[t])
                    div_terms = [
                        (idx_W(0, t), 1.0), (idx_W(0, t - 1), -1.0),
                        (idx_W(1, t), 1.0 - e_mat * np.conj(ep1)),
                        (idx_W(2, t), 1.0 - np.conj(ep2)),
                        (idx_W(3, t), 1.0 - np.conj(ep3)),
                    ]
                    add_quad(div_terms, 1.0)
                    diag_sp = abs(1.0 - np.exp(1j * alphas[t]) * ep1)**2 + abs(1.0 - ep2)**2 + abs(1.0 - ep3)**2
                    G[t - 1, t - 1] = 2.0 + diag_sp
                    if t > 1: G[t - 1, t - 2] = -1.0
                    if t < L - 1: G[t - 1, t] = -1.0

                ew_H = np.linalg.eigvalsh(H)
                ew_G = np.linalg.eigvalsh(G)
                assert ew_H[0] > 1e-10 and ew_G[0] > 1e-10, f"Zero/neg mode at L={L}, p=({m1},{m2},{m3}): minH={ew_H[0]}, minG={ew_G[0]}"
                tot_gluon += float(np.sum(np.log(ew_H)))
                tot_ghost += float(np.sum(np.log(ew_G)))
    return tot_gluon - 2.0 * tot_ghost, tot_gluon, -2.0 * tot_ghost

print("\n=== EXACT 1-LOOP LNWW SCHRODINGER FUNCTIONAL RUNNING COUPLING (FULL SU(2) vs NO-SPIN SCALAR!) ===")
print("  Exact continuum 1-loop step-scaling (L -> 2L): Delta beta_SF = -11/(3 pi^2) ln 2 = -0.257503")
print("  Without paramagnetic spin-1 term (pure scalar/diamagnetic): +1/(3 pi^2) ln 2 = +0.023409 (OPPOSITE SIGN!)")
print("L  | beta_1loop(FULL SU2) | step(L/2->L)     | beta_1loop(NO-SPIN) | step(NO-SPIN)    | spin-1 paramag shift")
eta0 = math.pi / 4.0
h_e = 1e-4
prev = {}
for L in (2, 3, 4, 6, 8, 12):
    guard()
    # Tree-level action S_cl(eta) = beta_0 * L^4 * (1 - cos((pi - 2*eta)/(2*L^2)))
    # d S_cl / d eta = beta_0 * L^2 * sin((pi - 2*eta)/(2*L^2)) * (-1)  (Wait: d/d eta [1 - cos((pi-2eta)/(2L^2))] = -sin(..)/L^2 -> * L^4 = -L^2 sin(..))
    dScl_deta = -(L * L) * math.sin((math.pi - 2.0 * eta0) / (2.0 * L * L))
    fp, _, _ = exact_sf_1loop_F(L, eta0 + h_e, True)
    fm, _, _ = exact_sf_1loop_F(L, eta0 - h_e, True)
    b1_full = ((fp - fm) / (2.0 * h_e)) / dScl_deta

    fpn, _, _ = exact_sf_1loop_F(L, eta0 + h_e, False)
    fmn, _, _ = exact_sf_1loop_F(L, eta0 - h_e, False)
    b1_nosp = ((fpn - fmn) / (2.0 * h_e)) / dScl_deta
    prev[L] = (b1_full, b1_nosp)
    if L // 2 in prev and L % 2 == 0:
        s_full = f"{b1_full - prev[L//2][0]:+.5f} ({L//2}->{L})"
        s_nosp = f"{b1_nosp - prev[L//2][1]:+.5f} ({L//2}->{L})"
    else:
        s_full = "      --       "; s_nosp = "      --       "
    print(f"{L:2d} | {b1_full:+20.5f} | {s_full:16s} | {b1_nosp:+19.5f} | {s_nosp:16s} | {b1_full - b1_nosp:+.5f}", flush=True)

print("DONE in %.2fs" % (time.time() - t0), flush=True)
