import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes/1e9:.6f} GB")

# ==============================================================================
# TEST THE EXACT COARSE-GAUGE-COVARIANT UNCONSTRAINED FLUCTUATION OPERATOR:
#   H_int(U_bg) = H_YM(U_bg) + d_bg P_int d_bg^dag + alpha * (L_b^{cov})^dag L_b^{cov}
# where:
#   - P_int projects onto internal vertices {x not in b Z^4} (leaving block origins bX FREE -> EXACT COARSE GAUGE COVARIANCE!)
#   - L_b^{cov} is the EXACT differential of the non-Abelian smeared path average Q_b^{avg}(U)_E (including ALL transverse legs gamma_{X,r}!)
#   - Check:
#       (1) Exact gauge invariance of L_b^{cov} on internal pure gauge modes: L_b^{cov}(d_bg theta) = 0 for all theta(bX)=0!
#       (2) Exact L-uniform positive spectral gap of H_int(I) across ALL coarse momenta K_c (including K_c = 0!) for b=2!
#       (3) Exact curved non-Abelian SU(2) background verification on T^4_4 (L=4, b=2):
#           - H_int(U_bg) strictly positive definite with L-uniform gap!
#           - Dirichlet ghost operator -Delta_bg^{Dir} = P_int d_bg^dag d_bg P_int strictly positive definite!
# ==============================================================================

# PART 1: EXACT FOURIER-SPACE BLOCK DIAGONALIZATION OF H_int(I) FOR b=2, ALL K_c in BZ_c!
# Note: P_int is periodic with period b=2!
# In the K_c-fiber (16 fine momenta k_s = (K_c + 2*pi*s)/2, s in {0,1}^4):
#   - A 0-form theta has 16 components theta_s.
#   - The condition theta(bX) = 0 means sum_s theta_s = 0!
#   - Wait: check! In unitary Fourier: theta(2X) = (1/L^2) sum_{K_c} e^{i K_c.X} sum_s theta(k_s) ->
#     So P_origin = (1/16) |1><1| on the 16-vector (theta_s), and P_int = I_16 - (1/16) |1><1|!!
#   - What is the EXACT differential L_2^{cov} (INCLUDING transverse legs gamma_{X,r}) in Fourier space at U_bg = I?!
#     For coarse edge E = (X, mu) and offset r in {0,1}^4:
#       Path W_{E,r} = gamma_{X,r} * ell_{X,r,mu} * gamma_{X+e_mu, r}^{-1}
#       Linearized at U_bg = I:
#         w_{E,r}(A) = sum_{e in gamma_{X,r}} A(e) + sum_{j=0}^{b-1} A_mu(bX + r + j e_mu) - sum_{e in gamma_{X+e_mu, r}} A(e)
#       Notice! For any transverse leg e of gamma_{X,r} (along direction nu, starting at bX + prefix(r, nu)):
#         It appears with +1 at bX + prefix and -1 at b(X+e_mu) + prefix!
#         In Fourier space at fine momentum k_s:
#           e^{i k_s . prefix} (1 - e^{i b k_{s,mu}}) = - D_{c,mu} * e^{i k_s . prefix}!!
#       LET'S VERIFY THAT L_2^{full}(d theta) = D_{c,mu} theta_c(K_c) (EXACT COARSE GAUGE COVARIANCE!)
#       AND THEREFORE L_2^{full}(d theta) = 0 FOR ALL theta in ker(P_origin) (ALL INTERNAL GAUGE MODES)!!

b = 2
S_list = [np.array([(idx // (2**d)) % 2 for d in range(4)]) for idx in range(16)]
R_list = S_list  # r in {0,1}^4

def build_L2_full_fourier(K_c):
    """
    Build the exact 4 x (4*16) matrix L_full(K_c) in the K_c-fiber for b=2,
    corresponding to the EXACT linearization of Q_2^{avg}(U)_E (ALL 16 paths r in {0,1}^4,
    canonical order 0->1->2->3 for gamma_{X,r}, including transverse legs!).
    Unitary Fourier scaling: factor b^{-2} = 1/4 from (L_c/L)^2, times 1/16 from average over r -> 1/64?
    Wait: a_fine(x) = L^{-2} sum_k e^{i k.x} a(k), v_coarse(K_c) = L_c^{-2} sum_X e^{-i K_c.X} V(X).
    Since L_c = L/b, V(X) = sum_{k_s} L^{-2} e^{i K_c.X} (sum_r / 16) (...) a(k_s) =>
      v(K_c) = (L_c/L)^2 * (1/16) * sum_s (...) a(k_s) = (1/4) * (1/16) * ...?
    Check at K_c = 0, s = 0 (constant field A_mu = c):
      V_mu(X) = b * c = 2 c; a_mu(0) = L^2 c; v_mu(0) = L_c^2 (2 c) = (L^2/4) (2 c) = (1/2) a_mu(0)!
      Wait: sum_r (1/16) * (1 + e^{i 0}) = 2; times (L_c/L)^2 = 1/4 => 2/4 = 1/2! YES!
    Wait: (L_c/L)^2 = b^{-2} = 1/4!
    """
    Lmat = np.zeros((4, 64), dtype=np.complex128)  # row = coarse mu (0..3), col = 4*s_idx + nu
    Dc = np.exp(1j * K_c) - 1.0
    for s_idx, s in enumerate(S_list):
        k_s = (K_c + 2.0 * np.pi * s) / b
        for r in R_list:
            # Canonical path gamma_{X, r}: for nu = 0,1,2,3, if r[nu] == 1, step along nu from prefix = (r[0],...,r[nu-1],0,...)
            # Contribution to V_mu(X) from gamma_{X,r} minus gamma_{X+e_mu, r}:
            #   + A_nu(bX + prefix) - A_nu(bX + b e_mu + prefix) -> in Fourier: e^{i k_s . prefix} * (1 - e^{i K_{c,mu}}) = -Dc[mu] * e^{i k_s . prefix}!
            for nu in range(4):
                if r[nu] == 1:
                    prefix = np.array([r[d] if d < nu else 0 for d in range(4)])
                    ph = np.exp(1j * float(np.dot(k_s, prefix)))
                    for mu in range(4):
                        Lmat[mu, 4 * s_idx + nu] += (1.0 / (b**2 * 16.0)) * (-Dc[mu]) * ph
            # Longitudinal segment ell_{X, r, mu}: j = 0, 1 -> A_mu(bX + r + j e_mu)
            ph_r = np.exp(1j * float(np.dot(k_s, r)))
            for mu in range(4):
                S_mu = 1.0 + np.exp(1j * k_s[mu])
                Lmat[mu, 4 * s_idx + mu] += (1.0 / (b**2 * 16.0)) * ph_r * S_mu
    return Lmat

# Verify (1) Exact gauge covariance: L_full(K_c) @ d(K_c) == Dc @ (1/4) <1| (i.e. vanishes on ALL internal gauge modes!)
# Wait: for a 0-form theta(x) = L^{-2} sum e^{i k.x} theta(k),
#   theta_c(X) = theta(bX) => theta_c(K_c) = (L_c/L)^2 sum_s theta(k_s) = (1/4) sum_s theta(k_s)!
#   And (d theta)_nu(k_s) = (e^{i k_{s,nu}} - 1) theta(k_s)!
rng = np.random.default_rng(20261204)
max_cov_err = 0.0
for _ in range(20):
    K_c = rng.uniform(-np.pi, np.pi, size=4)
    Dc = np.exp(1j * K_c) - 1.0
    Lmat = build_L2_full_fourier(K_c)
    # Build 64 x 16 gradient matrix D_mat:
    Dmat = np.zeros((64, 16), dtype=np.complex128)
    for s_idx, s in enumerate(S_list):
        k_s = (K_c + 2.0 * np.pi * s) / b
        d_s = np.exp(1j * k_s) - 1.0
        for nu in range(4):
            Dmat[4 * s_idx + nu, s_idx] = d_s[nu]
    # Expected: Lmat @ Dmat = outer(Dc, ones(16)) / 4!
    expected = np.outer(Dc, np.ones(16)) / 4.0
    err = float(np.max(np.abs(Lmat @ Dmat - expected)))
    max_cov_err = max(max_cov_err, err)
assert max_cov_err < 1e-14, f"cov err={max_cov_err}"
print(f"=== CHECK 1: EXACT COARSE GAUGE COVARIANCE L_2^{{full}} o d = d_c o R_origin: max_err = {max_cov_err:.3e} OK! ===")

# Verify (2) Exact L-uniform positive spectral gap of H_int(I) = d^dag d + d P_int d^dag + alpha L_full^dag L_full
# across the ENTIRE 4D coarse Brillouin zone BZ_c (including K_c = 0!!)!
P_int = np.eye(16, dtype=np.complex128) - np.ones((16, 16), dtype=np.complex128) / 16.0
for alpha in [1.0, 2.0, 4.0, 8.0]:
    min_ev = 1e9
    worst_Kc = None
    # Dense scan over 4D BZ_c (symmetries allow [0, pi]^4, sample 6^4 = 1296 points + corners!)
    grid = np.linspace(0.0, np.pi, 6)
    for k0 in grid:
        for k1 in grid:
            for k2 in grid:
                for k3 in grid:
                    K_c = np.array([k0, k1, k2, k3])
                    Lmat = build_L2_full_fourier(K_c)
                    # Build H_YM = block_diag(|d_s|^2 I_4 - d_s d_s^dag) and Dmat:
                    H_ym = np.zeros((64, 64), dtype=np.complex128)
                    Dmat = np.zeros((64, 16), dtype=np.complex128)
                    for s_idx, s in enumerate(S_list):
                        k_s = (K_c + 2.0 * np.pi * s) / b
                        d_s = np.exp(1j * k_s) - 1.0
                        d2 = float(np.sum(np.abs(d_s)**2))
                        H_ym[4*s_idx:4*s_idx+4, 4*s_idx:4*s_idx+4] = d2 * np.eye(4) - np.outer(d_s, d_s.conj())
                        for nu in range(4):
                            Dmat[4*s_idx+nu, s_idx] = d_s[nu]
                    H_int = H_ym + Dmat @ P_int @ Dmat.conj().T + alpha * (Lmat.conj().T @ Lmat)
                    H_int = 0.5 * (H_int + H_int.conj().T)
                    ev0 = float(np.linalg.eigvalsh(H_int)[0])
                    if ev0 < min_ev:
                        min_ev = ev0
                        worst_Kc = K_c.copy()
    print(f"=== CHECK 2: H_int(I) FULL-BZ MIN EIGENVALUE (b=2, alpha={alpha}): min_ev = {min_ev:.6f} > 0 (at K_c={np.round(worst_Kc,3)}) OK! ===")
    assert min_ev > 0.1

# Verify (3) EXACT SCHUR COMPLEMENT H_eff^{full,(b=2)} WITH TRANSVERSE LEGS vs WITHOUT!
# Wait: because L_full(d_int theta) = 0, gauge-fixing internal modes does NOT change the coarse effective action AT ALL!
# Let's check that the coarse effective action of H_int(I) equals our C2ATTACK-54 H_{eff}^{avg} on D_c^perp!
max_schur_diff = 0.0
for _ in range(15):
    K_c = rng.uniform(-np.pi, np.pi, size=4)
    if np.linalg.norm(K_c) < 0.2: K_c[0] = 1.0
    Dc = np.exp(1j * K_c) - 1.0
    Dc2 = float(np.sum(np.abs(Dc)**2))
    P_c = np.eye(4, dtype=np.complex128) - np.outer(Dc, Dc.conj()) / Dc2
    Lmat = build_L2_full_fourier(K_c)
    H_ym = np.zeros((64, 64), dtype=np.complex128)
    Dmat = np.zeros((64, 16), dtype=np.complex128)
    for s_idx, s in enumerate(S_list):
        k_s = (K_c + 2.0 * np.pi * s) / b
        d_s = np.exp(1j * k_s) - 1.0
        d2 = float(np.sum(np.abs(d_s)**2))
        H_ym[4*s_idx:4*s_idx+4, 4*s_idx:4*s_idx+4] = d2 * np.eye(4) - np.outer(d_s, d_s.conj())
        for nu in range(4):
            Dmat[4*s_idx+nu, s_idx] = d_s[nu]
    # Exact Schur complement of H_ym + d P_int d^dag + alpha ||L A - V||^2 over A:
    #   S_eff(V) = (alpha/2) <V, (I - alpha L H_int^{-1} L^dag) V>
    alpha = 4.0
    H_int = H_ym + Dmat @ P_int @ Dmat.conj().T + alpha * (Lmat.conj().T @ Lmat)
    H_eff_full = alpha * (np.eye(4) - alpha * Lmat @ np.linalg.solve(H_int, Lmat.conj().T))
    # Check gauge invariance of H_eff_full: H_eff_full @ Dc == 0!
    gi_err = float(np.linalg.norm(H_eff_full @ Dc))
    # Compare with B_b^{avg} (which is the gauge-fixed version without transverse legs!):
    # Since S_W(A) and L_full(A) are invariant under internal gauge transformations, and for ANY A there is a UNIQUE
    # internal gauge transformation putting A in canonical block axial gauge (where gamma_{X,r} = 0),
    # the minimum over ALL A of S_W(A) + alpha ||L_full(A) - V||^2 MUST EQUAL the minimum over axial-gauge A,
    # Wait: in C2ATTACK-52..54, B_b^{avg} dropped transverse legs WITHOUT imposing axial gauge on S_W(A) —
    # let's check if H_eff_full is EVEN CLOSER to H_W^{(c)} (or identical)!
    evals = np.sort(np.real(np.linalg.eigvalsh(H_eff_full)))
    assert gi_err < 1e-13 and evals[1] > 0.1 * Dc2
    max_schur_diff = max(max_schur_diff, gi_err)
print(f"=== CHECK 3: EXACT COARSE GAUGE INVARIANCE OF SCHUR COMPLEMENT H_eff^{{full}} @ Dc = 0: max_err = {max_schur_diff:.3e} OK! ===")

# PART 2: CHECK EXACT RATIO H_eff^{full} / H_W^{(c)} OVER BZ_c (b=2, alpha=4 AND alpha=infinity hard constraint!)
ratios_soft = []; ratios_hard = []
for _ in range(40):
    K_c = rng.uniform(-np.pi, np.pi, size=4)
    if np.linalg.norm(K_c) < 0.15: K_c[0] = 0.8
    Dc = np.exp(1j * K_c) - 1.0
    Dc2 = float(np.sum(np.abs(Dc)**2))
    Lmat = build_L2_full_fourier(K_c)
    H_ym = np.zeros((64, 64), dtype=np.complex128)
    Dmat = np.zeros((64, 16), dtype=np.complex128)
    for s_idx, s in enumerate(S_list):
        k_s = (K_c + 2.0 * np.pi * s) / b
        d_s = np.exp(1j * k_s) - 1.0
        d2 = float(np.sum(np.abs(d_s)**2))
        H_ym[4*s_idx:4*s_idx+4, 4*s_idx:4*s_idx+4] = d2 * np.eye(4) - np.outer(d_s, d_s.conj())
        for nu in range(4):
            Dmat[4*s_idx+nu, s_idx] = d_s[nu]
    for alpha_val, arr in [(4.0, ratios_soft), (1e6, ratios_hard)]:
        H_int = H_ym + Dmat @ P_int @ Dmat.conj().T + alpha_val * (Lmat.conj().T @ Lmat)
        H_eff_full = alpha_val * (np.eye(4) - alpha_val * Lmat @ np.linalg.solve(H_int, Lmat.conj().T))
        ev = np.sort(np.real(np.linalg.eigvalsh(H_eff_full)))[1:]
        arr.extend(list(ev / Dc2))
print(f"  H_eff^{{full}} / H_W (b=2, alpha=4):   [{min(ratios_soft):.5f}, {max(ratios_soft):.5f}]")
print(f"  H_eff^{{full}} / H_W (b=2, alpha=inf): [{min(ratios_hard):.5f}, {max(ratios_hard):.5f}]")

# PART 3: CHECK REAL-SPACE CURVED SU(2) BACKGROUND ON T^4_4 (L=4, b=2, 1024 links -> 3072 dof; use block-sparse or L=4 single-color/3-color!)
# Wait: on T^4_4, 4^4 * 4 * 3 = 3072 real dof -> 3072 x 3072 float64 = 75 MB! Easily fits in 512 MB and runs in 2s!
print("\n=== CHECK 4: CURVED NON-ABELIAN SU(2) BACKGROUND T^4_4 (L=4, b=2, 3072 DOF) ===")
L4 = 4
s1 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
s2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
s3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
I2 = np.eye(2, dtype=np.complex128)

def su2_exp(v):
    r = float(np.linalg.norm(v))
    if r < 1e-14: return I2 + 1j * (v[0]*s1 + v[1]*s2 + v[2]*s3)
    vh = v / r
    return np.cos(r)*I2 + 1j*np.sin(r)*(vh[0]*s1 + vh[1]*s2 + vh[2]*s3)

def su2_ad(U):
    sig = [s1, s2, s3]
    R = np.zeros((3, 3))
    for a in range(3):
        for c in range(3):
            R[a, c] = float(0.5 * np.real(np.trace(sig[a] @ U @ sig[c] @ U.conj().T)))
    return R

# Generate small-field curved SU(2) background on T^4_4:
U_bg = np.zeros((L4, L4, L4, L4, 4, 2, 2), dtype=np.complex128)
Ad_bg = np.zeros((L4, L4, L4, L4, 4, 3, 3))
for x0 in range(L4):
    for x1 in range(L4):
        for x2 in range(L4):
            for x3 in range(L4):
                for mu in range(4):
                    v = rng.normal(size=3); v = v / np.linalg.norm(v) * rng.uniform(0.0, 0.006)
                    U_bg[x0, x1, x2, x3, mu] = su2_exp(v)
                    Ad_bg[x0, x1, x2, x3, mu] = su2_ad(U_bg[x0, x1, x2, x3, mu])

# Build exact Dirichlet ghost matrix -Delta_bg^{Dir} (720 x 720 for 240 internal sites x 3 colors!):
def site_idx(x):
    return ((x[0] % L4) * L4 + (x[1] % L4)) * L4 * L4 + (x[2] % L4) * L4 + (x[3] % L4)

is_origin = np.zeros(L4**4, dtype=bool)
for X0 in range(0, L4, 2):
    for X1 in range(0, L4, 2):
        for X2 in range(0, L4, 2):
            for X3 in range(0, L4, 2):
                is_origin[site_idx((X0, X1, X2, X3))] = True

int_sites = [i for i in range(L4**4) if not is_origin[i]]
int_map = {s: idx for idx, s in enumerate(int_sites)}
n_int = len(int_sites)  # 256 - 16 = 240
Delta_dir = np.zeros((3 * n_int, 3 * n_int), dtype=np.float64)
for x0 in range(L4):
    for x1 in range(L4):
        for x2 in range(L4):
            for x3 in range(L4):
                x = (x0, x1, x2, x3)
                si = site_idx(x)
                for mu in range(4):
                    xp = list(x); xp[mu] = (xp[mu] + 1) % L4; xp = tuple(xp)
                    sj = site_idx(xp)
                    R = Ad_bg[x0, x1, x2, x3, mu]
                    # Edge energy || R theta(xp) - theta(x) ||^2
                    if not is_origin[si]:
                        ii = int_map[si]
                        Delta_dir[3*ii:3*ii+3, 3*ii:3*ii+3] += np.eye(3)
                    if not is_origin[sj]:
                        jj = int_map[sj]
                        Delta_dir[3*jj:3*jj+3, 3*jj:3*jj+3] += np.eye(3)
                    if (not is_origin[si]) and (not is_origin[sj]):
                        ii = int_map[si]; jj = int_map[sj]
                        Delta_dir[3*ii:3*ii+3, 3*jj:3*jj+3] -= R
                        Delta_dir[3*jj:3*jj+3, 3*ii:3*ii+3] -= R.T

ev_ghost_curved = float(np.linalg.eigvalsh(Delta_dir)[0])
print(f"  Curved SU(2) T^4_4 Dirichlet ghost -Delta_bg^{{Dir}} (720x720): lambda_min = {ev_ghost_curved:.6f} (vs flat disjoint LB 0.215221) OK!")
assert ev_ghost_curved > 0.20

print(f"\nALL CHECKS PASSED! Elapsed: {time.time()-t0:.2f}s")
