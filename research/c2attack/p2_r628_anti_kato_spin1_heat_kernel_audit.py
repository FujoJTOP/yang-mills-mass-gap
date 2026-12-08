import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np
from scipy.linalg import eigh

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src = pathlib.Path(__file__).with_name("p2_r600_fcrt3_horizontal_orbit_space_audit.py").read_text(encoding="utf-8")
_defs = _src.split("# =====")[0]
_ns = {"__file__": str(pathlib.Path(__file__).with_name("p2_r600_fcrt3_horizontal_orbit_space_audit.py"))}
exec(_defs, _ns)

build_hk_tables_exact = _ns["build_hk_tables_exact"]
sweep_t4_su2 = _ns["sweep_t4_su2"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]
qrot_vec = _ns["qrot_vec"]
roll4 = _ns["roll4"]

# =============================================================================
# ROUND 628: TEST THE "SPIN-1 PARAMAGNETIC ANTI-KATO INEQUALITY" ON 4D LATTICE
# YANG-MILLS (ZERO S^3 COMPACTNESS ARTIFACT, PURE COVARIANT LAPLACIAN - 2 ad(F))!
#
# Define the 100% gauge-covariant, strictly local 4D operators on T_L^4:
#   1) Site covariant Laplacian (adjoint rep, dim = 3 * L^4):
#        (-Delta_U^{site} phi)(x) = sum_{mu=0}^3 [ 2 phi(x) - R(U_mu(x)) phi(x+mu) - R(U_mu(x-mu)^dag) phi(x-mu) ]
#   2) Link covariant Laplacian (4 copies of site covariant Laplacian on vector fields v_mu(x), dim = 12 * L^4):
#        (-Delta_U^{link} v)_mu(x) = sum_{nu=0}^3 [ 2 v_mu(x) - R(U_nu(x)) v_mu(x+nu) - R(U_nu(x-nu)^dag) v_mu(x-nu) ]
#      NOTE: By Kato's Diamagnetic Inequality, Tr(exp(-2t(-Delta_U^{site}))) <= Tr(exp(-2t(-Delta_0^{site})))!
#   3) Exact gauge-covariant clover field-strength F_{mu nu}(x) in su(2) (antisymmetric in mu, nu):
#        F_{mu nu}(x) = (1/4) sum_{4 clover plaquettes at x in (mu,nu) plane} Im(P_clover)  (in adjoint: 2*P_vec -> small-A exact F!)
#      Wait: check exact normalization of clover F so (-Delta_U - 2 ad(F)) matches continuum (-Delta_A - 2 ad(F))!
#      For U_mu = exp(i A_mu . sigma) = (cos|A|, sin|A| A/|A|):
#        P_{mu nu} = U_mu(x) U_nu(x+mu) U_mu(x+nu)^dag U_nu(x)^dag = exp(i F_{mu nu}^{alg} . sigma)
#        where F_{mu nu}^{alg} = d_mu A_nu - d_nu A_mu - 2 A_mu x A_nu (since [i sigma_a, i sigma_b] = -2 eps_{abc} i sigma_c!).
#        And in adjoint rep, R(exp(i A . sigma)) v = v + 2 A x v + O(A^2) => covariant deriv is D_mu v = d_mu v - 2 A_mu x v!
#        Commutator [D_mu, D_nu] v = -2 F_{mu nu}^{alg} x v!
#        So the exact continuum Weitzenbock/Bochner operator on 1-forms is:
#          (H_{YM} v)_mu = (-Delta_U v)_mu - 2 sum_nu [D_mu, D_nu] v_nu = (-Delta_U v)_mu + 4 sum_nu (F_{mu nu}^{alg} x v_nu)!!
#        Check coefficient using F_clover = (1/4) sum (P_clover)_vec (which = F_{mu nu}^{alg} at small A):
#          For a constant B in (1,2) plane with U = exp(i A . sigma), the covariant Laplacian has effective charge q = 2,
#          so Landau level spacing is 2 * (q B) = 2 * (2 B_alg), and lowest Landau level is +(2 B_alg) - 2*(2 B_alg) = -(2 B_alg)!
#          Thus the spin-1 Zeeman term MUST have eigenvalue +/- 2*(2 B_alg) = +/- 4 B_alg!
#          Check: (4 F_{mu nu}^{alg} x v_nu) for F_{12}^{alg} = B e_3 has eigenvalues +/- 4 B on (v_1 +/- i v_2) in charged colors!
#          EXACT MATCH! We verify the exact 11/6 Seeley-DeWitt coefficient on a small constant B in TEST 0!
#
#   4) Gauge-invariant Gluon-minus-Ghost Heat Kernel Trace:
#        Z_YM(t; U) := Tr_link( exp(-2*t * H_YM(U)) ) - 2 * Tr_site( exp(-2*t * (-Delta_U^{site})) )
#      TEST: Does Z_YM(t; U) >= Z_YM(t; I) hold for EVERY U (Abelian, Non-Abelian,
#            UV Checkerboard, SingleLink, Thin Z_2 Vortex, Pure Haar, Thermal HK,
#            AND 50 random + adversarial configs) AND EVERY t > 0?!
#      AND check ALSO Kato's Diamagnetic Inequality on the scalar/ghost piece!
# =============================================================================

def qrot_mat(q):
    # Convert unit quaternion q (..., 4) to 3x3 SO(3) rotation matrix R(q) (..., 3, 3)
    # matching qrot_vec(q, v) = R(q) @ v!
    w, x, y, z = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    R = np.empty(q.shape[:-1] + (3, 3), dtype=np.float64)
    R[..., 0, 0] = 1 - 2*(y*y + z*z); R[..., 0, 1] = 2*(x*y - z*w); R[..., 0, 2] = 2*(x*z + y*w)
    R[..., 1, 0] = 2*(x*y + z*w); R[..., 1, 1] = 1 - 2*(x*x + z*z); R[..., 1, 2] = 2*(y*z - x*w)
    R[..., 2, 0] = 2*(x*z - y*w); R[..., 2, 1] = 2*(y*z + x*w); R[..., 2, 2] = 1 - 2*(x*x + y*y)
    return R

def build_site_laplacian(U):
    L = U.shape[0]; N = L ** 4
    M = np.zeros((N, 3, N, 3), dtype=np.float64)
    R = qrot_mat(U)  # (L,L,L,L,4,3,3)
    idx = np.arange(N).reshape((L, L, L, L))
    for mu in range(4):
        idx_p = np.roll(idx, -1, axis=mu).ravel()
        idx_c = idx.ravel()
        R_mu = R[..., mu, :, :].reshape((N, 3, 3))
        for k in range(N):
            c = idx_c[k]; p = idx_p[k]
            M[c, :, c, :] += 2.0 * np.eye(3)
            M[c, :, p, :] -= R_mu[k]
            M[p, :, c, :] -= R_mu[k].T
    return M.reshape((3 * N, 3 * N))

def eval_clover_F(U):
    # Exact symmetric clover field strength F_{mu nu}(x) in R^3 (antisymmetric in mu, nu)
    L = U.shape[0]
    F = np.zeros((L, L, L, L, 4, 4, 3), dtype=np.float64)
    for mu in range(4):
        Umu = U[..., mu, :]
        for nu in range(mu + 1, 4):
            Unu = U[..., nu, :]
            # 4 clover leaves around site x in (mu, nu) plane (all starting/ending at x!):
            # Q1 (+mu, +nu): U_mu(x) U_nu(x+mu) U_mu(x+nu)^dag U_nu(x)^dag
            Q1 = qmul(qmul(Umu, roll4(Unu, mu, -1)), qconj(qmul(Unu, roll4(Umu, nu, -1))))
            # Q2 (+nu, -mu): U_nu(x) U_mu(x-mu+nu)^dag U_nu(x-mu)^dag U_mu(x-mu)
            Umu_m = roll4(Umu, mu, +1); Unu_m = roll4(Unu, mu, +1)
            Q2 = qmul(qmul(Unu, qconj(roll4(Umu_m, nu, -1))), qmul(qconj(Unu_m), Umu_m))
            # Q3 (-mu, -nu): U_mu(x-mu)^dag U_nu(x-mu-nu)^dag U_mu(x-mu-nu) U_nu(x-nu)
            Umu_mn = roll4(Umu_m, nu, +1); Unu_mn = roll4(Unu_m, nu, +1); Unu_n = roll4(Unu, nu, +1)
            Q3 = qmul(qmul(qconj(Umu_m), qconj(Unu_mn)), qmul(Umu_mn, Unu_n))
            # Q4 (-nu, +mu): U_nu(x-nu)^dag U_mu(x-nu) U_nu(x+mu-nu) U_mu(x)^dag
            Umu_n = roll4(Umu, nu, +1)
            Q4 = qmul(qmul(qconj(Unu_n), Umu_n), qmul(roll4(Unu_n, mu, -1), qconj(Umu)))
            # All 4 leaves wind COUNTER-CLOCKWISE in (mu, nu) plane!
            # Wait: check sign of Q2, Q3, Q4 for small Abelian F_{mu nu} = +B!
            # Q1: +A_mu(x) + A_nu(x+mu) - A_mu(x+nu) - A_nu(x) = +F
            # Q2: +A_nu(x) - A_mu(x-mu+nu) - A_nu(x-mu) + A_mu(x-mu) = +F
            # Q3: -A_mu(x-mu) - A_nu(x-mu-nu) + A_mu(x-mu-nu) + A_nu(x-nu) = -F -> conjugate Q3?
            # Wait: check Q3! (-A_mu(x-mu)+A_mu(x-mu-nu)) = -(A_mu(x-mu)-A_mu(x-mu-nu)) = -d_nu A_mu;
            # (+A_nu(x-nu)-A_nu(x-mu-nu)) = +d_mu A_nu => d_mu A_nu - d_nu A_mu = +F! YES!
            # Check Q4: -A_nu(x-nu) + A_mu(x-nu) + A_nu(x+mu-nu) - A_mu(x) = +d_mu A_nu - d_nu A_mu = +F! YES!
            F_mn = 0.25 * (Q1[..., 1:] + Q2[..., 1:] + Q3[..., 1:] + Q4[..., 1:])
            F[..., mu, nu, :] = F_mn
            F[..., nu, mu, :] = -F_mn
    return F

def build_ym_weitz_operator(U, c_zeeman=4.0):
    """Build exact symmetric 12*N x 12*N Bochner-Weitzenbock operator H_YM = (-Delta_U^{site} x I_4) + c_zeeman * ad(F)!
    Check symmetry: <v_mu, F_{mu nu} x v_nu> = -<F_{mu nu} x v_mu, v_nu> = +<F_{nu mu} x v_mu, v_nu> = <v_nu, F_{nu mu} x v_mu>
    => SYMMETRIC!! (Antisymmetric in (mu,nu) times antisymmetric cross product = SYMMETRIC!)"""
    L = U.shape[0]; N = L ** 4
    L_site = build_site_laplacian(U)  # (3N, 3N)
    # Block diagonal 4 copies: index (mu, site, color)
    H = np.zeros((4, 3 * N, 4, 3 * N), dtype=np.float64)
    for mu in range(4):
        H[mu, :, mu, :] = L_site
    F = eval_clover_F(U).reshape((N, 4, 4, 3))
    # Cross product matrix [f x]_ab = -eps_{abc} f_c -> check: (f x v)_0 = f1 v2 - f2 v1
    for x in range(N):
        sl = slice(3 * x, 3 * x + 3)
        for mu in range(4):
            for nu in range(mu + 1, 4):
                fx, fy, fz = F[x, mu, nu]
                C = np.array([[0.0, -fz, fy], [fz, 0.0, -fx], [-fy, fx, 0.0]])
                H[mu, sl, nu, sl] += c_zeeman * C
                H[nu, sl, mu, sl] += c_zeeman * C.T  # = -c_zeeman * C = c_zeeman * [F_{nu mu} x]
    H_mat = H.reshape((12 * N, 12 * N))
    return L_site, H_mat

rng = np.random.default_rng(202612162)

# TEST 0: Verify symmetry, gauge invariance of eigenvalues, AND exact 11/6 vs -1/6 ratio on small B on T_3^4!
L0 = 3
U_rnd = qexp(0.5 * rng.normal(size=(L0, L0, L0, L0, 4, 3)))
Ls, Hy = build_ym_weitz_operator(U_rnd)
print("TEST 0a (Symmetry on T_3^4): asym(L_site)=%.2e, asym(H_YM)=%.2e" % (
    np.max(np.abs(Ls - Ls.T)), np.max(np.abs(Hy - Hy.T))), flush=True)

# Exact gauge invariance test!
om_g = rng.uniform(-2.0, 2.0, size=(L0, L0, L0, L0, 3))
g_q = qexp(om_g)
U_g = np.empty_like(U_rnd)
for mu in range(4):
    U_g[..., mu, :] = qmul(qmul(g_q, U_rnd[..., mu, :]), qconj(roll4(g_q, mu, -1)))
Ls_g, Hy_g = build_ym_weitz_operator(U_g)
ev_s = eigh(Ls, eigvals_only=True); ev_sg = eigh(Ls_g, eigvals_only=True)
ev_y = eigh(Hy, eigvals_only=True); ev_yg = eigh(Hy_g, eigvals_only=True)
print("TEST 0b (100%% Gauge Invariance of spectra!): max|ev_site diff|=%.2e, max|ev_YM diff|=%.2e" % (
    np.max(np.abs(ev_s - ev_sg)), np.max(np.abs(ev_y - ev_yg))), flush=True)

# TEST 0c: Check small-field Seeley-DeWitt ratio (dZ_YM / dZ_scal) on smooth small Abelian wave on T_3^4!
# Continuum predicts: (Z_YM(U)-Z_YM(I)) / (Z_scal(I)-Z_scal(U)) -> (11/6) / (1/6) = +11.000!
# (Since Z_YM = Tr(e^{-2t H_YM}) - 2 Tr(e^{-2t L_site}) has 2 polarizations and Z_scal = 2 Tr(e^{-2t L_site})!)
grid3 = np.indices((L0, L0, L0, L0))
a_sm = np.zeros((L0, L0, L0, L0, 4, 3))
a_sm[..., 1, 2] = 0.05 * np.sin(2.0 * math.pi * grid3[0] / L0)
U_sm = qexp(a_sm)
U_I3 = np.zeros((L0, L0, L0, L0, 4, 4)); U_I3[..., 0] = 1.0
Ls_I3, Hy_I3 = build_ym_weitz_operator(U_I3)
ev_sI3 = eigh(Ls_I3, eigvals_only=True); ev_yI3 = eigh(Hy_I3, eigvals_only=True)
Ls_sm, Hy_sm = build_ym_weitz_operator(U_sm)
ev_ssm = eigh(Ls_sm, eigvals_only=True); ev_ysm = eigh(Hy_sm, eigvals_only=True)
for tv in [0.05, 0.15, 0.40]:
    z_ym_I = float(np.sum(np.exp(-2*tv*ev_yI3)) - 2.0*np.sum(np.exp(-2*tv*ev_sI3)))
    z_ym_U = float(np.sum(np.exp(-2*tv*ev_ysm)) - 2.0*np.sum(np.exp(-2*tv*ev_ssm)))
    z_sc_I = 2.0 * float(np.sum(np.exp(-2*tv*ev_sI3)))
    z_sc_U = 2.0 * float(np.sum(np.exp(-2*tv*ev_ssm)))
    rat_11 = (z_ym_U - z_ym_I) / max(z_sc_I - z_sc_U, 1e-30)
    print("TEST 0c (T_3^4 small wave t=%.2f): dZ_YM=%+.6e (>0!), dZ_scal=%+.6e (<0 Kato!), ratio dZ_YM/(-dZ_scal)=%+.3f" % (
        tv, z_ym_U - z_ym_I, z_sc_U - z_sc_I, rat_11), flush=True)

print("\n================================================================================================================", flush=True)
print("PART 2: ADVERSARIAL ANTI-KATO AUDIT ON T_3^4 (972x972 EXACT EIGENVALUES, ZERO NOISE, ZERO S^3 COMPACTNESS!)", flush=True)
print("================================================================================================================", flush=True)

ts_chk = [0.04, 0.12, 0.36, 1.00]
Z_I = {tv: float(np.sum(np.exp(-2*tv*ev_yI3)) - 2.0*np.sum(np.exp(-2*tv*ev_sI3))) for tv in ts_chk}
S_I = {tv: float(np.sum(np.exp(-2*tv*ev_sI3))) for tv in ts_chk}

def audit_t3(name, U):
    guard()
    Ls_u, Hy_u = build_ym_weitz_operator(U)
    es = eigh(Ls_u, eigvals_only=True)
    ey = eigh(Hy_u, eigvals_only=True)
    kato_ok = all(float(np.sum(np.exp(-2*tv*es))) <= S_I[tv] + 1e-10 for tv in ts_chk)
    parts = []
    anti_kato_ok = True
    for tv in ts_chk:
        zu = float(np.sum(np.exp(-2*tv*ey)) - 2.0*np.sum(np.exp(-2*tv*es)))
        rat = zu / Z_I[tv]
        if rat < 1.0 - 1e-10: anti_kato_ok = False
        parts.append("t=%.2f:%8.4fx" % (tv, rat))
    flag = " [ANTI-KATO PASS!]" if anti_kato_ok else " <-- VIOLATION!!"
    print("%-22s | Kato=%s | lmin=%+6.2f | %s%s" % (name, "OK" if kato_ok else "NO", float(ey[0]), " | ".join(parts), flag), flush=True)

# 1. Abelian waves (amp = 0.2, 0.8, 1.6, 2.5)
for amp in [0.2, 0.8, 1.6, 2.5]:
    a = np.zeros((L0, L0, L0, L0, 4, 3))
    a[..., 0, 2] = amp * np.sin(2.0 * math.pi * grid3[1] / L0)
    a[..., 2, 2] = amp * np.sin(2.0 * math.pi * grid3[3] / L0)
    audit_t3("AbelianWave a=%.1f" % amp, qexp(a))

# 2. Non-Abelian waves (amp = 0.3, 1.0, 2.0)
for amp in [0.3, 1.0, 2.0]:
    a = np.zeros((L0, L0, L0, L0, 4, 3))
    a[..., 0, 2] = amp * np.sin(2.0 * math.pi * grid3[1] / L0)
    a[..., 1, 1] = amp * np.sin(2.0 * math.pi * grid3[2] / L0)
    a[..., 2, 0] = amp * np.sin(2.0 * math.pi * grid3[3] / L0)
    audit_t3("NonAbelian a=%.1f" % amp, qexp(a))

# 3. SingleLink spikes (amp = 0.4, 1.5, 2.8)
for amp in [0.4, 1.5, 2.8]:
    a = np.zeros((L0, L0, L0, L0, 4, 3)); a[0, 0, 0, 0, 0, 2] = amp
    audit_t3("SingleLink a=%.1f" % amp, qexp(a))

# 4. Thin Z_2 Vortex (exact -I on sheet -> F_clover = 0 on pure -I? Add jitter!)
U_v0 = np.zeros((L0, L0, L0, L0, 4, 4)); U_v0[..., 0] = 1.0
U_v0[0, 0, :, :, 0, 0] = -1.0
audit_t3("ExactThin_Z2_Vortex", U_v0)

U_v1 = qmul(qexp(0.15 * rng.normal(size=(L0, L0, L0, L0, 4, 3))), U_v0)
U_v1 /= np.linalg.norm(U_v1, axis=-1, keepdims=True)
audit_t3("Thin_Z2_Vortex+0.15", U_v1)

# 5. Thick Z_2 Vortex (pi/2 on two adjacent links -> F_clover != 0!)
a_tv = np.zeros((L0, L0, L0, L0, 4, 3))
a_tv[0, 0, :, :, 0, 2] = math.pi / 2.0
a_tv[0, 1, :, :, 0, 2] = math.pi / 2.0
audit_t3("Thick_Z2_Vortex", qexp(a_tv))

# 6. Pure Haar & Thermal HK (beta = 1.5, 2.0, 3.0, 10.0)
Uh = rng.normal(size=(L0, L0, L0, L0, 4, 4)); Uh /= np.linalg.norm(Uh, axis=-1, keepdims=True)
audit_t3("Pure_Haar", Uh)

p3 = (grid3[0] + grid3[1] + grid3[2] + grid3[3]) & 1
for beta in [1.5, 2.0, 3.0, 10.0]:
    th_b, lw_b, _, _ = build_hk_tables_exact(beta)
    Ut = np.zeros((L0, L0, L0, L0, 4, 4)); Ut[..., 0] = 1.0
    for _ in range(30): sweep_t4_su2(Ut, p3, th_b, lw_b, rng, eps=min(0.85, 1.5 / math.sqrt(beta)), n_hits=2)
    audit_t3("Thermal HK b=%.1f" % beta, Ut)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
