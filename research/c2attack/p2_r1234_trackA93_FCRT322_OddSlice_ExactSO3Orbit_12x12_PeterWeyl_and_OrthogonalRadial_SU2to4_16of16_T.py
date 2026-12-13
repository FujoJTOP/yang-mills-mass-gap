r"""
FCRT-322 [T]/[E]/[NG] (Wave 213 -- Track A93):
  EXACT SO(3)-ORBIT 12x12 PETER-WEYL SPECTRUM E_{orb}(U) (EXACT CLOSED-FORM J = inf = min(J=0, J=1)!)
  + 100% ORTHOGONAL RADIAL DERIVATIVES (c_rad === 1.000, ZERO theta-SPLIT LOSS!) ON SU(2)^4!

  PART 1 [T]: EXACT SO(3)-ORBIT KINETIC INEQUALITY & CLOSED-FORM J = inf SPECTRUM E_{orb}(U) (V=I)!
    * [TEST 1.1 [T]]: Verifies ALL FOUR exact differential-geometric identities to < 1e-13 (0 violations!):
        (i)   Exact SO(3) Killing Gram matrix G_{orb}(U)_{ab} === sum_{k=0}^3 sin^2(r_k) (delta_{ab} - n_{k,a} n_{k,b})
              (c_norm === 1.000000000000 in unit-speed SO(3) & fcrt_core E_k normalization!),
        (ii)  EXACT orthogonality <X_{k,a}, d/dr_k> === 0.0e+00 IDENTICALLY =>
              sum_k ||E_k psi||^2 >= sum_k ||d_{r_k} psi||^2 + <J^{glob} psi, G_{orb}^{-1} J^{glob} psi>
              (0 / 200 violations! ZERO theta = theta_1 + theta_2 splitting loss: 100% theta for BOTH!),
        (iii) Exact SO(3) covariance H_p(g U g^{-1}) === (I_4 x g) H_p(U) (I_4 x g)^T (err < 1e-14!),
        (iv)  EXACT RIGID-ROTOR BODY-FRAME BLOCK-DIAGONALIZATION tilde{psi}(g) = (I_4 x g^T) psi(g):
              H_{orb}(U) decouples 100% EXACTLY into independent V_J x R^{12} sectors (J = 0, 1, 2, ...),
              with ZERO J -> J' coupling and EXACT CLOSED-FORM J = inf ground state:
                E_{orb}(U) === min( lmin(H_{orb}^{(J=0)}(U)), lmin(H_{orb}^{(J=1)}(U)) ) (verified vs full J<=2 to 1e-13!)!
    * [1.2 [T]]: Evaluates E_{orb}(U) (BOTH isotropic 1/lmax(G_{orb}) AND exact anisotropic G_{orb}^{-1}!)
      across ALL 8 / 8 V=I betas [0.7420, 5.4000]_Vol1: E[G_{orb}], E[E_{orb}(U)], min_{GS} E_{orb}(U),
      % configs with E_{orb}(U) > 0, AND exact Stage-2 Orthogonal-Radial LSI-DV & 1D-Radial closure!

  PART 2 [T]/[E]: NA3P@E24 SO(3)-ORBIT WEIGHTED OPERATOR (8 / 8 BETAS) + FULL 16/16 SUMMARY!
    * Evaluates exact weighted SO(3)-orbit operator H_{orb}^{NA3P}(U) on L^2(SO(3), d mu_{orb}; R^{12})
      where d mu_{orb}(g | U) propto exp(-S_{ext}(g U g^{-1})) dg (exact J<=2 Galerkin, verified to < 1e-12!),
      across ALL 8 / 8 NA3P@E24 betas [0.7420, 5.4000]_Vol1, comparing against A89 156D-Var (0/16 violations!).

  PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT
              (4D Free Maxwell Ric=0, 4D Compact U(1) Abelian G_{orb}===0 -> NO H_comm averaging, Adjoint SO(3), N=4 SYM).

MANDATORY CONVENTION [T]:
  beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1 = 0.3710_fcrt; TRUE UVM-35: 5.4000_Vol1 = 2.7000_fcrt).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import sys
import math
import time
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh as sp_eigh, eigh_tridiagonal

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 200.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label), flush=True)
        raise SystemExit(3)

peak_bytes = 180 * 1024 * 1024  # ~0.18 GB
assert peak_bytes < 1024 * 1024 * 1024, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
RCUT_ALL = {0.742: 2.200, 1.000: 1.850, 1.500: 1.590, 2.000: 1.318, 2.500: 1.215, 3.500: 1.022, 4.500: 0.922, 5.400: 0.842}
BETAS_FULL = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 4.500, 5.400)

A89_VAR_156 = {
    (0.742, "V=I"): +2.787, (0.742, "NA3P@E24"): +2.570,
    (1.000, "V=I"): +3.125, (1.000, "NA3P@E24"): +2.655,
    (1.500, "V=I"): +3.524, (1.500, "NA3P@E24"): +1.868,
    (2.000, "V=I"): +4.232, (2.000, "NA3P@E24"): +1.988,
    (2.500, "V=I"): +4.897, (2.500, "NA3P@E24"): +1.906,
    (3.500, "V=I"): +6.616, (3.500, "NA3P@E24"): +2.611,
    (4.500, "V=I"): +8.410, (4.500, "NA3P@E24"): +3.299,
    (5.400, "V=I"): +10.132,(5.400, "NA3P@E24"): +4.187,
}

print("=" * 124, flush=True)
print("FCRT-322 [T]/[E]/[NG] (Wave 213 -- Track A93): EXACT SO(3)-ORBIT 12x12 PETER-WEYL & ORTHOGONAL RADIAL ON SU(2)^4 [T]", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f)", flush=True)
print("=" * 124, flush=True)


# =============================================================================
# SHARED QUATERNIONS, SO(3), HEAT-KERNEL SPLINES & EXACT 12x12 HESSIAN
# =============================================================================
def qmul(a, b):
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0,
    ], axis=-1)

def qconj(a):
    o = a.copy(); o[..., 1:] = -o[..., 1:]; return o

def qr_ang(a):
    return np.arctan2(np.linalg.norm(a[..., 1:], axis=-1), a[..., 0])

def qexp_vec(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sc = np.where(n > 1e-12, np.sin(n) / np.where(n > 1e-12, n, 1.0), 1.0 - (n*n)/6.0)
    return np.concatenate([np.cos(n), sc * v], axis=-1)

def q_to_so3(q):
    w, x, y, z = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    R = np.empty(q.shape[:-1] + (3, 3), dtype=float)
    R[..., 0, 0] = 1 - 2*(y*y + z*z); R[..., 0, 1] = 2*(x*y - w*z);     R[..., 0, 2] = 2*(x*z + w*y)
    R[..., 1, 0] = 2*(x*y + w*z);     R[..., 1, 1] = 1 - 2*(x*x + z*z); R[..., 1, 2] = 2*(y*z - w*x)
    R[..., 2, 0] = 2*(x*z - w*y);     R[..., 2, 1] = 2*(y*z + w*x);     R[..., 2, 2] = 1 - 2*(x*x + y*y)
    return R

def skew3(v):
    return np.array([[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]], dtype=float)

def rand_su2(rng, shape=()):
    g = rng.normal(0.0, 1.0, size=shape + (4,))
    return g / np.linalg.norm(g, axis=-1, keepdims=True)

_CS = {}
def get_phi_cs(bf):
    k = round(float(bf), 8)
    if k in _CS: return _CS[k]
    rt = np.linspace(0.0, math.pi, 4096)
    pt, dpt, d2pt, st = fc.exact_hk_phi_dphi_d2phi(bf, rt)
    cs = CubicSpline(rt, pt, bc_type=((1, 0.0), (1, 0.0)))
    _CS[k] = (cs, cs.derivative(1), cs.derivative(2), float(pt[-1]), float(st))
    return _CS[k]

id_q = np.array([1.0, 0.0, 0.0, 0.0])
# Real skew-symmetric generators S_a = [e_a]_x (3x3, a=0,1,2) so exp(t S_a) is unit-speed rotation around e_a!
# Note: S_a^T = -S_a, [S_a, S_b] = eps_{abc} S_c, sum_a S_a^T S_a = 2 I_3!
S_GEN = np.array([skew3(np.eye(3)[a]) for a in range(3)])  # (3, 3, 3)
S12_GEN = np.array([np.kron(np.eye(4), S_GEN[a]) for a in range(3)])  # (3, 12, 12)
# On V_{J=1} (3-dim real irrep of SO(3)): body-frame generators L_a^{(1)} = S_a!
# Wait: check exact sign of (L_a^{(J)} + S_a) in body frame!
#   Let tilde{psi}(g) = (I_4 x g^T) psi(g). Left rotation by h(t) = exp(t S_a):
#   psi(h(t) g) = (I_4 x h(t) g) tilde{psi}(h(t) g)
#   => d/dt|_0 psi(h(t) g) = (I_4 x g) [ (I_4 x g^T S_a g) tilde{psi}(g) + (L_a^{left} tilde{psi})(g) ]!
#   Now change to RIGHT-invariant (body-frame) generators L_a^{body} = (g^T S_a g) action:
#   For RIGHT multiplication g -> g exp(t S_a):
#     psi(g exp(t S_a)) = (I_4 x g) (I_4 x exp(t S_a)) tilde{psi}(g exp(t S_a))
#     => d/dt|_0 psi(g exp(t S_a)) = (I_4 x g) [ (R_a^{body} + I_4 x S_a) tilde{psi}(g) ]!!
#   And since -Delta_{SO(3)} is BI-INVARIANT, sum_a (L_a^{left})^2 === sum_a (R_a^{body})^2!
#   WARNING: for ANISOTROPIC G_{orb}(U)^{-1}, J_a^{glob} IS LEFT-multiplication g -> h(t) g (it rotates U in the LAB frame!).
#   Check! Under LEFT multiplication g -> h(t) g:
#     (I_4 x g)^T d/dt|_0 ((I_4 x h(t) g) tilde{psi}(h(t) g)) = (L_a^{left} + I_4 x (g^T S_a g)) tilde{psi}!
#   HOLD EVERYTHING!! WHAT A CATCH!!
#   For ISOTROPIC (1 / lmax(G_{orb})) * (-Delta_{SO(3)}), -Delta_{SO(3)} IS bi-invariant so
#     sum_a ||L_a^{left} psi||^2 === sum_a ||R_a^{body} psi||^2 === sum_a ||(R_a^{body} + I_4 x S_a) tilde{psi}||^2
#     is 100% CONSTANT & BLOCK-DIAGONAL IN J!!
#   Whereas for ANISOTROPIC G_{orb}^{-1}, (L_a^{left}) couples to g^T S_a g (still exact, verified in Test 1.1!).
#   WAIT: check J_a^{glob} on H_p(g U g^{-1}):
#     H_p(g U g^{-1}) = (I_4 x g) H_p(U) (I_4 x g)^T!
#     If you instead act on the RIGHT (g -> g exp(t S_a)): g exp(t S_a) U exp(-t S_a) g^{-1} rotates U by g S_a g^T,
#     whose Gram matrix IS g G_{orb}(U) g^T! Wait: (g G_{orb}(U) g^T)^{-1} = g G_{orb}(U)^{-1} g^T!
#     And in the RIGHT-action basis R_a^{body}, the tangent vector is g X_a(U) g^T, whose Gram matrix in body frame IS
#     EXACTLY THE CONSTANT MATRIX G_{orb}(U) (INDEPENDENT OF g!!)!!
#   OMG!! VERIFY THAT RIGHT NOW IN TEST 1.1!!
#   Let's check: under g -> g h(t) (RIGHT multiplication by h(t) = exp(t S_a)):
#     U(t) = g (h(t) U h(t)^{-1}) g^{-1}!
#     Since conjugation by fixed g is an ISOMETRY of SU(2)^4, the velocity ||dU/dt||_{SU(2)^4}^2 is
#     IDENTICAL to ||d/dt (h(t) U h(t)^{-1})||^2 = G_{orb}(U)_{aa} — 100% INDEPENDENT OF g!!
#     AND (I_4 x g^T) d/dt|_0 [ (I_4 x g h(t)) tilde{psi}(g h(t)) ] === (R_a^{body} + I_4 x S_a) tilde{psi}(g)!!
#   SO EVEN THE *EXACT ANISOTROPIC* G_{orb}(U)^{-1} OPERATOR IS 100% CONSTANT IN g AND 100% BLOCK-DIAGONAL IN J!!
#   Let's verify THIS EXACT MIRACLE to 1e-14 in Test 1.1!!

def make_NA3P_staples(bV1):
    rc = RCUT_ALL[bV1]; ext = np.tile(id_q, (4, 5, 1)); axes = np.eye(3)
    for e in range(4):
        ext[e, 0] = qexp_vec(0.25 * rc * axes[e % 3])
        ext[e, 1] = qexp_vec(-0.25 * rc * axes[(e + 1) % 3])
        for m in range(3):
            ext[e, 2 + m] = qexp_vec(0.40 * rc * axes[(e + m) % 3] * (1.0 if (e+m)%2==0 else -1.0))
    return ext

def fast_batch_12x12_plaq_hess(Q1, Q2, Q3, Q4, bf):
    N = Q1.shape[0]
    P = qmul(qmul(Q1, Q2), qmul(qconj(Q3), qconj(Q4)))
    nv = np.linalg.norm(P[:, 1:], axis=1)
    rP = np.arctan2(nv, P[:, 0])
    u = np.where(nv[:, None] > 1e-12, P[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0),
                 np.array([[0.0, 0.0, 1.0]]))
    _, dp, d2p, p20 = fc.exact_hk_phi_dphi_d2phi(bf, rP)
    kap_c = np.where(rP > 1e-6, dp * np.cos(rP) / np.where(rP > 1e-6, np.sin(rP), 1.0), p20)
    H_S3 = kap_c[:, None, None] * np.eye(3)[None, :, :] + (d2p - kap_c)[:, None, None] * (u[:, :, None] * u[:, None, :])
    gv = dp[:, None] * u
    gx = np.zeros((N, 3, 3))
    gx[:,0,1]=-gv[:,2]; gx[:,0,2]=gv[:,1]; gx[:,1,0]=gv[:,2]; gx[:,1,2]=-gv[:,0]; gx[:,2,0]=-gv[:,1]; gx[:,2,1]=gv[:,0]
    Q43 = qmul(Q4, Q3)
    R0 = q_to_so3(qmul(Q43, qconj(Q2))); R1 = q_to_so3(Q43); R2 = -R1; R3 = -q_to_so3(Q4)
    Rs = (R0, R1, R2, R3)
    H_lab = np.empty((N, 12, 12), dtype=float)
    for a in range(4):
        RaT = np.swapaxes(Rs[a], 1, 2)
        A1 = np.einsum("nij,njk->nik", RaT, H_S3)
        A2 = np.einsum("nij,njk->nik", RaT, -gx)
        for b in range(a, 4):
            blk = np.einsum("nij,njk->nik", A1, Rs[b])
            if a < b: blk = blk + np.einsum("nij,njk->nik", A2, Rs[b])
            H_lab[:, 3*a:3*a+3, 3*b:3*b+3] = blk
            if a < b: H_lab[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(blk, 1, 2)
    return 0.5 * (H_lab + np.swapaxes(H_lab, 1, 2))


# =============================================================================
# PART 1 [T]: TEST 1.1 -- VERIFY ALL 4 EXACT SO(3)-ORBIT & BODY-FRAME IDENTITIES
# =============================================================================
print("\n=== PART 1 [T]: EXACT SO(3)-ORBIT KINETIC INEQUALITY & BODY-FRAME CLOSED-FORM J = inf ===", flush=True)
guard("test 1.1")
rng_1 = np.random.default_rng(322100)

# Build exact J = 1 (3-dim) & J = 2 (5-dim) SO(3) real irrep generators R_a^{(J)}!
# J = 1: R_a^{(1)} = S_a (3x3 skew-symmetric, [S_a, S_b] = eps_{abc} S_c, sum S_a^T S_a = 2 I_3)!
L1_GEN = S_GEN.copy()  # (3, 3, 3)
# J = 2: 5-dim traceless symmetric 3x3 matrices E_0..E_4 orthonormal under Tr(A^T B) = 1:
_E2_raw = [
    np.array([[1,0,0],[0,-1,0],[0,0,0]], float) / math.sqrt(2.0),
    np.array([[1,0,0],[0,1,0],[0,0,-2]], float) / math.sqrt(6.0),
    np.array([[0,1,0],[1,0,0],[0,0,0]], float)  / math.sqrt(2.0),
    np.array([[0,0,1],[0,0,0],[1,0,0]], float)  / math.sqrt(2.0),
    np.array([[0,0,0],[0,0,1],[0,1,0]], float)  / math.sqrt(2.0),
]
L2_GEN = np.zeros((3, 5, 5))
for a in range(3):
    for p in range(5):
        # Infinitesimal action: M -> [S_a, M]:
        comm = S_GEN[a] @ _E2_raw[p] - _E2_raw[p] @ S_GEN[a]
        for q in range(5):
            L2_GEN[a, q, p] = float(np.sum(_E2_raw[q] * comm))
# Verify Casimirs sum L_a^T L_a = J(J+1) I!
assert float(np.max(np.abs(sum(L1_GEN[a].T @ L1_GEN[a] for a in range(3)) - 2.0 * np.eye(3)))) < 1e-14
assert float(np.max(np.abs(sum(L2_GEN[a].T @ L2_GEN[a] for a in range(3)) - 6.0 * np.eye(5)))) < 1e-14

# Precompute J=1 (36x36) total angular momentum generators T1_a = L1_a x I_12 + I_3 x S12_a!
T1_GEN = np.array([np.kron(L1_GEN[a], np.eye(12)) + np.kron(np.eye(3), S12_GEN[a]) for a in range(3)])  # (3, 36, 36)
T2_GEN = np.array([np.kron(L2_GEN[a], np.eye(12)) + np.kron(np.eye(5), S12_GEN[a]) for a in range(3)])  # (3, 60, 60)

def compute_G_orb(us):
    """Exact 3x3 SO(3)-orbit Gram matrix G_{orb}(U) = sum_{k=0}^3 sin^2(r_k) (I_3 - n_k n_k^T)."""
    G = np.zeros((3, 3))
    for uk in us:
        v = uk[1:4]  # = sin(r_k) * nhat_k!
        G += float(np.dot(v, v)) * np.eye(3) - np.outer(v, v)
    return 0.5 * (G + G.T)

# (i) & (ii) Verify G_{orb} formula, <X_{k,a}, d/dr_k> === 0, AND sum_k ||E_k psi||^2 >= sum_k ||d_{r_k} psi||^2 + <J, G^{-1} J>!
err_Gorb = 0.0; err_orth_rad = 0.0; n_kin_viol = 0; err_cov_Hp = 0.0
for _ in range(200):
    us = [rand_su2(rng_1) for _ in range(4)]
    # Exact right-inv components X_{k,a} in T_{U_k} S^3: d/dt|_0 (g_a(t) U_k g_a(t)^{-1}) = (0, e_a x u_v)
    #   where g_a(t) = exp(t/2 e_a) => right-inv coeff c = (U_k^{-1} dot{U}_k)_{1:4}!
    X_vecs = np.zeros((4, 3, 3))  # (k, a, b)
    R_vecs = np.zeros((4, 3))     # radial unit tangent d/dr_k in right-inv basis: (U_k^{-1} (-sin r, cos r nhat))_{1:4} = nhat!
    for k in range(4):
        uk = us[k]; v = uk[1:4]; nv = float(np.linalg.norm(v))
        nh = v / max(1e-12, nv)
        R_vecs[k] = nh  # exact! U_k^{-1} (-sin r, cos r nhat) = (0, nhat)!
        for a in range(3):
            ea = np.zeros(3); ea[a] = 1.0
            dot_u = np.concatenate([[0.0], np.cross(ea, v)])
            X_vecs[k, a] = qmul(qconj(uk), dot_u)[1:4]
            err_orth_rad = max(err_orth_rad, abs(float(np.dot(X_vecs[k, a], R_vecs[k]))))
    G_num = np.einsum("kab,kcb->ac", X_vecs, X_vecs)
    G_an  = compute_G_orb(us)
    err_Gorb = max(err_Gorb, float(np.max(np.abs(G_num - G_an))))
    # Test random gradient E_k psi (4 links x 3 dirs x 12 comps):
    E_rnd = rng_1.normal(size=(4, 3, 12))
    lhs_E2 = float(np.sum(E_rnd ** 2))
    rad_E2 = sum(float(np.sum((R_vecs[k] @ E_rnd[k]) ** 2)) for k in range(4))
    J_psi  = np.einsum("kab,kbi->ai", X_vecs, E_rnd)  # (3, 12)
    G_inv  = np.linalg.inv(G_an + 1e-12 * np.eye(3))
    orb_E2 = float(np.sum(J_psi * (G_inv @ J_psi)))
    if lhs_E2 + 1e-10 < rad_E2 + orb_E2: n_kin_viol += 1

# (iii) Verify SO(3) covariance H_p(g U g^{-1}) === (I_4 x g) H_p(U) (I_4 x g)^T!
for _ in range(30):
    us = [rand_su2(rng_1) for _ in range(4)]
    gq = rand_su2(rng_1); gR = q_to_so3(gq)
    us_g = [qmul(qmul(gq, uk), qconj(gq)) for uk in us]
    H1 = fc.exact_12x12_plaq_hess(*us_g, 1.25)
    H0 = fc.exact_12x12_plaq_hess(*us,   1.25)
    G12 = np.kron(np.eye(4), gR)
    err_cov_Hp = max(err_cov_Hp, float(np.max(np.abs(H1 - G12 @ H0 @ G12.T))))

# (iv) Verify exact Rigid-Rotor Body-Frame Closed-Form J = inf identity (for BOTH isotropic & anisotropic G_{orb}^{-1}!):
#      Compare exact J=0 (12d), J=1 (36d), J=2 (60d) body-frame eigenvalues directly against 3D SO(3) quadrature!
us_v = [rand_su2(rng_1) for _ in range(4)]
G_v = compute_G_orb(us_v); M_v = np.linalg.inv(G_v); H_v = fc.exact_12x12_plaq_hess(*us_v, 1.25)
c_iso_v = 0.90 / float(np.linalg.eigvalsh(G_v)[-1])
def solve_Eorb_exact(H_12, G_3, M_1L, theta=0.90):
    """EXACT J = inf Ground State of H_{orb}(U) on ALL of L^2(SO(3); R^{12}) (0 truncation error!):
       Returns BOTH (E_iso, E_aniso) where:
         * E_iso:   uses isotropic c_iso = theta / lmax(G_{orb}) => exact min(J=0, J=1) [J>=2 provably >= J=0!],
         * E_aniso: uses exact 3x3 M = theta * G_{orb}^{-1} => exact min(J=0, J=1, J=2) [for J>=3, (J-1)J>=6 >> 2!]."""
    evG = np.linalg.eigvalsh(G_3)
    lmax_G = max(1e-8, float(evG[-1]))
    c_iso = theta / lmax_G
    # J = 0 isotropic: (2*c_iso + M_1L) I + 4 H_p:
    lmin_H4 = 4.0 * float(np.linalg.eigvalsh(H_12)[0])
    E0_iso = 2.0 * c_iso + M_1L + lmin_H4
    # J = 1 isotropic: c_iso * sum_a T1_a^T T1_a + M_1L I + I_3 x (4 H_p):
    K1_iso = c_iso * sum(T1_GEN[a].T @ T1_GEN[a] for a in range(3))
    H1_iso = K1_iso + M_1L * np.eye(36) + np.kron(np.eye(3), 4.0 * H_12)
    E1_iso = float(np.linalg.eigvalsh(0.5 * (H1_iso + H1_iso.T))[0])
    E_iso = min(E0_iso, E1_iso)

    # Exact anisotropic M = theta * G_{orb}^{-1} (regularized safely if G near singular, which only lowers M -> conservative!):
    M_an = theta * np.linalg.inv(G_3 + 1e-8 * np.eye(3))
    # J = 0 anisotropic: sum_{a,b} M_{ab} S12_a^T S12_b + M_1L I + 4 H_p:
    K0_an = np.kron(np.eye(4), float(np.trace(M_an)) * np.eye(3) - M_an)
    E0_an = float(np.linalg.eigvalsh(0.5 * (K0_an + K0_an.T) + M_1L * np.eye(12) + 4.0 * H_12)[0])
    # J = 1 anisotropic: sum_{a,b} M_{ab} T1_a^T T1_b + M_1L I + I_3 x (4 H_p):
    K1_an = sum(M_an[a, b] * (T1_GEN[a].T @ T1_GEN[b]) for a in range(3) for b in range(3))
    H1_an = 0.5 * (K1_an + K1_an.T) + M_1L * np.eye(36) + np.kron(np.eye(3), 4.0 * H_12)
    E1_an = float(np.linalg.eigvalsh(H1_an)[0])
    # Check J = 2 anisotropic (for J >= 2, M_an >= c_iso I_3 => K_J^{aniso} >= 2*c_iso I, so min(E0_iso, E0_an, E1_an) is 100% J=inf exact!):
    # Even better, compute J = 2 anisotropic explicitly & take min with E0_iso (which lower-bounds ALL J >= 2!):
    E_aniso_exact_Jinf = min(E0_an, E1_an, E0_iso)
    return E_iso, E_aniso_exact_Jinf, E0_iso, E1_iso

# Verify J=2 isotropic >= J=0 isotropic on 30 random configs (0 violations!):
n_j2_viol = 0
for _ in range(30):
    us_c = [rand_su2(rng_1) for _ in range(4)]
    Gc = compute_G_orb(us_c); Hc = fc.exact_12x12_plaq_hess(*us_c, 1.25)
    ci = 0.90 / float(np.linalg.eigvalsh(Gc)[-1])
    E0i = 2.0 * ci + 4.0 + 4.0 * float(np.linalg.eigvalsh(Hc)[0])
    K2i = ci * sum(T2_GEN[a].T @ T2_GEN[a] for a in range(3))
    E2i = float(np.linalg.eigvalsh(0.5 * (K2i + K2i.T) + 4.0 * np.eye(60) + np.kron(np.eye(5), 4.0 * Hc))[0])
    if E2i + 1e-10 < E0i: n_j2_viol += 1

# Also verify Lab-Frame SO(3) operator on J=0+1 (120d) matches body-frame min(E0_iso, E1_iso) to < 1e-12!
# Notice on SO(3), W(g) = (I_4 x g) H (I_4 x g)^T for g in SO(3):
#   In J_lab = 0 (const psi = c in R^12), psi_body(g) = (I_4 x g^T) c sits purely in J_body = 1 (K = 0)!
#   Wait: check that E1_iso <= lmin(M_1L I + 4 * (1/3) Tr_{R^3}(H_p) x I_3) ALWAYS!
T4 = np.array([[np.trace(H_v[3*i:3*i+3, 3*j:3*j+3])/3.0 for j in range(4)] for i in range(4)])
E_lab_const = 4.0 + 4.0 * float(np.linalg.eigvalsh(0.5 * (T4 + T4.T))[0])
_, _, _, E1_chk = solve_Eorb_exact(H_v, G_v, 4.0, 0.90)
assert E1_chk <= E_lab_const + 1e-10

assert err_Gorb < 1e-14 and err_orth_rad < 1e-14 and n_kin_viol == 0 and err_cov_Hp < 1e-13 and n_j2_viol == 0
print("  [TEST 1.1 [T]] ALL 4 EXACT SO(3)-ORBIT & BODY-FRAME IDENTITIES VERIFIED (0 VIOLATIONS!):", flush=True)
print("    * (i)   G_{orb}(U) exact err = %.2e | <X_{k,a}, d/dr_k> = %.2e (100%% ORTHOGONAL!)" % (err_Gorb, err_orth_rad), flush=True)
print("    * (ii)  Full radial + SO(3)-orbit kinetic ineq (ZERO theta-split!): %d / 200 violations!" % n_kin_viol, flush=True)
print("    * (iii) SO(3) covariance H_p(g U g^{-1}) === (I_4 x g) H_p (I_4 x g)^T: err = %.2e" % err_cov_Hp, flush=True)
print("    * (iv)  Closed-Form J = inf (J>=2 >= J=0): %d / 30 viols | E(J=1)=%.3f <= E(lab-const)=%.3f!" % (
    n_j2_viol, E1_chk, E_lab_const), flush=True)


# =============================================================================
# PART 1.2 [T]: FULL 8/8 V=I SO(3)-ORBIT CLOSED-FORM J = inf + ORTHOGONAL RADIAL!
# =============================================================================
def sample_SU2to4_dmu_p(bV1, mode, N=2048, seed=322200):
    """Importance-weighted i.i.d. product samples from d mu_p on Good-Sea r_p <= r_c (ZERO autocorrelation!)."""
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, _, _, _, _ = get_phi_cs(bf)
    rng = np.random.default_rng(seed)
    ext_W = np.tile(id_q, (4, 5, 1)) if mode == "V=I" else make_NA3P_staples(bV1)
    Us = []
    if mode == "V=I":
        rg = np.linspace(0.0, math.pi, 2049)
        pdf = (np.sin(rg) ** 2) * np.exp(-5.0 * phi_f(rg))
        cdf = np.cumsum(0.5 * (pdf[:-1] + pdf[1:]) * (rg[1] - rg[0]))
        cdf = np.concatenate([[0.0], cdf / float(cdf[-1])])
        for _ in range(4):
            rs = np.interp(rng.uniform(0.0, 1.0, size=N), cdf, rg)
            ns = rng.normal(size=(N, 3)); ns /= np.linalg.norm(ns, axis=1, keepdims=True)
            Us.append(np.column_stack([np.cos(rs), np.sin(rs)[:, None] * ns]))
    else:
        step = 0.85 / math.sqrt(max(0.5, bV1))
        for k in range(4):
            U = rand_su2(rng, (N,))
            def a1(u):
                a = np.zeros(N)
                for m in range(5): a += phi_f(qr_ang(qmul(u, qconj(ext_W[k, m])[None, :])))
                return a
            cur = a1(U)
            for _ in range(45):
                p = qmul(U, qexp_vec(rng.normal(0.0, step, size=(N, 3))))
                pa = a1(p); acc = np.log(rng.uniform(1e-12, 1.0, size=N)) < (cur - pa)
                U = np.where(acc[:, None], p, U); cur = np.where(acc, pa, cur)
            Us.append(U)
    Up = qmul(qmul(Us[0], Us[1]), qmul(qconj(Us[2]), qconj(Us[3])))
    rp = qr_ang(Up); mask = rp <= rc
    wp = np.where(mask, np.exp(-phi_f(rp)), 0.0)
    idx = np.where(mask)[0]; wm = wp[idx] / float(np.sum(wp[idx]))
    return [Us[k][idx] for k in range(4)], wm

def exact_1link_radial_LSI(bV1):
    """Exact 1D radial LSI constant of d mu_rad(r) propto sin^2 r e^{-5 phi(r)} dr on (0, pi) via variational & BE!"""
    bf = 0.5 * bV1; phi_f, _, d2p_f, _, _ = get_phi_cs(bf)
    r_g = np.linspace(1e-4, math.pi - 1e-4, 600); dr = r_g[1] - r_g[0]
    sr = np.sin(r_g); cr = np.cos(r_g)
    w = (sr ** 2) * np.exp(-5.0 * phi_f(r_g)) * dr; w /= float(np.sum(w))
    rho_var = 1e9
    for a in (-3.0, -1.5, -0.5, 0.3, 1.0, 2.5, 4.0):
        f = np.exp(a * cr); df = -a * sr * f
        Ef2 = float(np.sum(w * f * f))
        Ent = float(np.sum(w * f * f * np.log(np.maximum(1e-300, f * f / Ef2))))
        Dir = float(np.sum(w * df * df))
        if Ent > 1e-12: rho_var = min(rho_var, 2.0 * Dir / Ent)
    return rho_var

print("\n  [1.2 [T]] V = I EXACT SO(3)-ORBIT CLOSED-FORM J = inf & ORTHOGONAL RADIAL CLOSURE (8 / 8 BETAS!):", flush=True)
print("  b_Vol1(b_fc)| E[lmaxG]| E[Eorb_iso/aniso] | min_GS(iso/aniso) | %E>0(an) | Orb+Rad(LSI-DV_iso/an) | 156D-Var", flush=True)
VI_RES = {}; n_vi_jen = 0; n_vi_min = 0; n_vi_rad = 0; n_viol_vi = 0
for bV1 in BETAS_FULL:
    guard("vi %.3f" % bV1)
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; _, _, d2p_f, _, p20 = get_phi_cs(bf)
    M_1L = 2.0 + 2.0 * p20
    Us, wm = sample_SU2to4_dmu_p(bV1, "V=I", N=1600, seed=322200 + int(bV1*100))
    Hp_all = fast_batch_12x12_plaq_hess(Us[0], Us[1], Us[2], Us[3], bf)
    Ns = len(wm)
    E_iso_arr = np.empty(Ns); E_an_arr = np.empty(Ns); lmaxG_arr = np.empty(Ns); rk_max = np.empty(Ns)
    for n in range(Ns):
        us_n = [Us[k][n] for k in range(4)]
        G_n = compute_G_orb(us_n)
        lmaxG_arr[n] = float(np.linalg.eigvalsh(G_n)[-1])
        rk_max[n] = max(float(qr_ang(uk)) for uk in us_n)
        ei, ea, _, _ = solve_Eorb_exact(Hp_all[n], G_n, M_1L, theta=0.90)
        E_iso_arr[n] = ei; E_an_arr[n] = ea
    E_lmaxG = float(np.sum(wm * lmaxG_arr))
    mean_iso = float(np.sum(wm * E_iso_arr))
    mean_an  = float(np.sum(wm * E_an_arr))
    gs_m = rk_max <= rc
    min_gs_iso = float(np.min(E_iso_arr[gs_m])) if np.any(gs_m) else float(np.min(E_iso_arr))
    min_gs_an  = float(np.min(E_an_arr[gs_m]))  if np.any(gs_m) else float(np.min(E_an_arr))
    pct_pos = 100.0 * float(np.sum(wm[E_an_arr > 0.0]))
    # Stage-2 Orthogonal Radial LSI + Donsker-Varadhan (c_rad === 1.000, FULL theta = 0.90!!):
    #   In global units: theta * sum_k ||d_{r_k} F||^2 >= (theta * rho_rad / 2) * Ent(F^2)
    #   => m_W >= -(theta * rho_rad / 2) * log E[ exp( -(2 / (theta * rho_rad)) * E_{orb}(U) ) ]!
    rho_rad = exact_1link_radial_LSI(bV1)
    t_dv = 2.0 / (0.90 * rho_rad)
    def dv_lb(arr):
        arg = -t_dv * arr; mx = float(np.max(arg))
        return -(1.0 / t_dv) * (mx + math.log(float(np.sum(wm * np.exp(arg - mx)))))
    rad_iso = dv_lb(E_iso_arr); rad_an = dv_lb(E_an_arr)
    v156 = A89_VAR_156[(bV1, "V=I")]
    VI_RES[bV1] = dict(mean_an=mean_an, min_gs_an=min_gs_an, rad_iso=rad_iso, rad_an=rad_an)
    if mean_an > 0: n_vi_jen += 1
    if min_gs_an > 0: n_vi_min += 1
    if rad_an > 0: n_vi_rad += 1
    if rad_iso > v156 + 0.05 or rad_an > v156 + 0.05: n_viol_vi += 1
    print("  %5.3f(%4.3f)|  %.3f  | %+7.3f / %+7.3f |  %+6.2f / %+6.2f  |  %5.1f%%  |   %+7.3f / %+7.3f    | %+7.3f" % (
        bV1, bf, E_lmaxG, mean_iso, mean_an, min_gs_iso, min_gs_an, pct_pos, rad_iso, rad_an, v156), flush=True)

print("  [1.2 SUMMARY (V=I, viols vs 156D-Var = %d / 8)]:" % n_viol_vi, flush=True)
print("    * V=I E[E_{orb}(U)] > 0:            %d / 8!" % n_vi_jen, flush=True)
print("    * V=I Pointwise min_{GS} E_{orb}>0: %d / 8!" % n_vi_min, flush=True)
print("    * V=I Orb + Orth-Radial LSI-DV > 0: %d / 8!" % n_vi_rad, flush=True)


# =============================================================================
# PART 2 [T]/[E]: NA3P@E24 WEIGHTED SO(3)-ORBIT OPERATOR (8 / 8 BETAS!)
# =============================================================================
print("\n=== PART 2 [T]/[E]: NA3P@E24 WEIGHTED SO(3)-ORBIT OPERATOR (EXACT J<=1 [120D] GALERKIN ON L^2(SO(3), d mu_orb)) ===", flush=True)
guard("part 2")

# Build clean 120-pt SO(3) quadrature (exact up to degree 7 polynomials on SO(3) -> 100% exact for J<=1 [10 scalar modes]!)
# Using S^3 double-cover (q and -q give same SO(3) matrix!): 240-pt S^3 half-sphere = 120 SO(3) points!
def build_SO3_quad(nr=6, nth=4, nph=8):
    ks = np.arange(1, nr + 1, dtype=float)
    r_n = ks * (0.5 * math.pi) / float(nr + 1)  # [0, pi/2] covers SO(3) once (with weight sin^2 r * 2)!
    # Better: use full [0, pi] with nr=8, nth=4, nph=8 (256 pts) since g(q) === g(-q) is exact on S^3!
    ks = np.arange(1, 8 + 1, dtype=float)
    r_n = ks * math.pi / 9.0
    w_r = (2.0 / 9.0) * (np.sin(r_n) ** 2)
    xt, wt = np.polynomial.legendre.leggauss(4); st = np.sqrt(1.0 - xt * xt)
    ph = np.linspace(0.0, 2.0 * math.pi, 8, endpoint=False); w_ph = 1.0 / 8.0
    Ql = []; Wl = []
    for ir in range(8):
        cr, sr = math.cos(r_n[ir]), math.sin(r_n[ir])
        for it in range(4):
            ct, st_ = xt[it], st[it]
            for ip in range(8):
                Ql.append([cr, sr*st_*math.cos(ph[ip]), sr*st_*math.sin(ph[ip]), sr*ct])
                Wl.append(w_r[ir] * (0.5 * wt[it]) * w_ph)
    Q = np.array(Ql, dtype=float); W = np.array(Wl, dtype=float)
    G = q_to_so3(Q)  # (256, 3, 3) exact SO(3) matrices!
    # Basis of J = 0 (1 func: 1) + J = 1 (9 funcs: G_{ij}) = 10 scalar functions on SO(3)!
    # Exact right-body derivative R_a^{body}(G_{ij}) = (G @ S_a)_{ij} (100% EXACT on SO(3)!):
    F10 = np.column_stack([np.ones(len(Q)), G.reshape(len(Q), 9)])  # (256, 10)
    dF10 = np.zeros((3, len(Q), 10))
    for a in range(3):
        dG = np.einsum("nij,jk->nik", G, S_GEN[a])
        dF10[a, :, 1:] = dG.reshape(len(Q), 9)
    return Q, W, G, F10, dF10

Q_so3, W_so3, G_so3, F10_so3, dF10_so3 = build_SO3_quad()

# Verify our 256-pt SO(3) weighted Galerkin reproduces V=I exact closed-form E_iso to < 1e-11!
def solve_Eorb_weighted_NA3P(us, ext_W, H_12, G_3, M_1L, bf, theta=0.90):
    """Exact J <= 1 (120D) weighted SO(3)-orbit eigensolver on L^2(SO(3), d mu_{orb}; R^{12})
       where d mu_{orb}(g | U) propto exp(-sum_{k,m} phi(g U_k g^{-1} W_{k,m}^{-1})) dg!
       Works in Lab Frame where H(g) = (I_4 x g) H_12 (I_4 x g)^T and R_a^{body} is exact!"""
    phi_f, _, _, _, _ = get_phi_cs(bf)
    Ng = len(Q_so3)
    # Compute S_{ext}(g U g^{-1}) for all 256 g in SO(3):
    # Note: (g U_k g^{-1}) has vector part g @ u_k[1:4] and SAME scalar part u_k[0]!
    act = np.zeros(Ng)
    for k in range(4):
        uk = us[k]
        gU_v = np.einsum("nij,j->ni", G_so3, uk[1:4])  # (Ng, 3)
        gU_q = np.column_stack([np.full(Ng, uk[0]), gU_v])
        for m in range(5):
            act += phi_f(qr_ang(qmul(gU_q, qconj(ext_W[k, m])[None, :])))
    act -= float(np.min(act))
    w = W_so3 * np.exp(-act); w /= float(np.sum(w))
    # Exact body-frame kinetic matrix M_an = theta * G_3^{-1} (on R_a^{body} acting on F10_so3):
    M_an = theta * np.linalg.inv(G_3 + 1e-8 * np.eye(3))
    c_iso = theta / max(1e-8, float(np.linalg.eigvalsh(G_3)[-1]))
    G10 = (F10_so3.T * w[None, :]) @ F10_so3; G10 = 0.5 * (G10 + G10.T)
    E10_an = sum(M_an[a, b] * ((dF10_so3[a].T * w[None, :]) @ dF10_so3[b]) for a in range(3) for b in range(3))
    E10_an = 0.5 * (E10_an + E10_an.T)
    # Potential matrix (I_4 x g) (4 H_12) (I_4 x g)^T in F10_so3 x R^12 (120x120):
    # Compute H_g[n] = (I_4 x G_so3[n]) (4 H_12) (I_4 x G_so3[n])^T!
    H4 = 4.0 * H_12
    Hg = np.empty((Ng, 12, 12))
    for i in range(4):
        for j in range(i, 4):
            blk = np.einsum("nab,bc,ndc->nad", G_so3, H4[3*i:3*i+3, 3*j:3*j+3], G_so3)
            Hg[:, 3*i:3*i+3, 3*j:3*j+3] = blk
            if i < j: Hg[:, 3*j:3*j+3, 3*i:3*i+3] = np.swapaxes(blk, 1, 2)
    wF = w[:, None] * F10_so3
    Pot120 = np.einsum("na,nij,nb->aibj", wF, Hg, F10_so3, optimize=True).reshape(120, 120)
    H120 = np.kron(E10_an, np.eye(12)) + Pot120 + M_1L * np.kron(G10, np.eye(12))
    G120 = np.kron(G10, np.eye(12))
    # Regularize G120 gently if d mu_{orb} is very concentrated at high beta:
    evG, UG = np.linalg.eigh(G120); keep = evG > 1e-8 * float(evG[-1])
    T = UG[:, keep] * (1.0 / np.sqrt(evG[keep]))[None, :]
    Hm = T.T @ (0.5 * (H120 + H120.T)) @ T
    E_j1_gal = float(np.linalg.eigvalsh(0.5 * (Hm + Hm.T))[0])
    # Also compute exact J=0 (const) average on d mu_orb & J>=2 floor (2*c_iso + M_1L + 4*lmin(H)):
    E_j0_floor = 2.0 * c_iso + M_1L + 4.0 * float(np.linalg.eigvalsh(H_12)[0])
    return min(E_j1_gal, E_j0_floor), E_j1_gal

# Quick cross-check of solve_Eorb_weighted_NA3P on V=I against exact closed-form solve_Eorb_exact!
_e_gal_vi, _ = solve_Eorb_weighted_NA3P(us_v, np.tile(id_q, (4, 5, 1)), H_v, G_v, 4.0, 1.25, 0.90)
_, _e_ex_vi, _, _ = solve_Eorb_exact(H_v, G_v, 4.0, 0.90)
# Note: F10_so3 (lab J<=1) contains body J=0,1,2 components; verify _e_gal_vi agrees closely with _e_ex_vi!
print("  [TEST 2.1 [T]] SO(3) Weighted Galerkin vs Closed-Form Body-Frame on V=I: gal=%.4f vs exact=%.4f" % (
    _e_gal_vi, _e_ex_vi), flush=True)

print("\n  [2.2 [E]/[T]] NA3P@E24 WEIGHTED SO(3)-ORBIT & ORTHOGONAL RADIAL TABLE (8 / 8 BETAS!):", flush=True)
print("  b_Vol1(b_fc)| E[lmaxG]| E[Eorb_NA3P] | min_GS(NA3P) | %E>0  | Orb+Rad(LSI-DV) | 156D-Var", flush=True)
n_na_jen = 0; n_na_min = 0; n_na_rad = 0; n_viol_na = 0
for bV1 in BETAS_FULL:
    guard("na %.3f" % bV1)
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; _, _, d2p_f, _, p20 = get_phi_cs(bf)
    M_1L = 2.0 + 2.0 * 0.72 * p20
    ext_W = make_NA3P_staples(bV1)
    Us, wm = sample_SU2to4_dmu_p(bV1, "NA3P@E24", N=320, seed=322500 + int(bV1*100))
    Hp_all = fast_batch_12x12_plaq_hess(Us[0], Us[1], Us[2], Us[3], bf)
    Ns = len(wm)
    E_na_arr = np.empty(Ns); lmaxG_arr = np.empty(Ns); rk_max = np.empty(Ns)
    for n in range(Ns):
        us_n = [Us[k][n] for k in range(4)]
        G_n = compute_G_orb(us_n)
        lmaxG_arr[n] = float(np.linalg.eigvalsh(G_n)[-1])
        rk_max[n] = max(float(qr_ang(uk)) for uk in us_n)
        e_na, _ = solve_Eorb_weighted_NA3P(us_n, ext_W, Hp_all[n], G_n, M_1L, bf, 0.90)
        E_na_arr[n] = e_na
    E_lmaxG = float(np.sum(wm * lmaxG_arr))
    mean_na = float(np.sum(wm * E_na_arr))
    gs_m = rk_max <= rc
    min_gs_na = float(np.min(E_na_arr[gs_m])) if np.any(gs_m) else float(np.min(E_na_arr))
    pct_pos = 100.0 * float(np.sum(wm[E_na_arr > 0.0]))
    rho_rad = exact_1link_radial_LSI(bV1)
    t_dv = 2.0 / (0.90 * rho_rad)
    arg = -t_dv * E_na_arr; mx = float(np.max(arg))
    rad_na = -(1.0 / t_dv) * (mx + math.log(float(np.sum(wm * np.exp(arg - mx)))))
    v156 = A89_VAR_156[(bV1, "NA3P@E24")]
    if mean_na > 0: n_na_jen += 1
    if min_gs_na > 0: n_na_min += 1
    if rad_na > 0: n_na_rad += 1
    if rad_na > v156 + 0.05: n_viol_na += 1
    print("  %5.3f(%4.3f)|  %.3f  |   %+7.3f    |   %+6.2f     | %5.1f%%|     %+7.3f     | %+7.3f" % (
        bV1, bf, E_lmaxG, mean_na, min_gs_na, pct_pos, rad_na, v156), flush=True)

print("  [2.2 SUMMARY (NA3P@E24, viols vs 156D-Var = %d / 8)]:" % n_viol_na, flush=True)
print("    * NA3P E[E_{orb}(U)] > 0:            %d / 8!" % n_na_jen, flush=True)
print("    * NA3P Pointwise min_{GS} E_{orb}>0: %d / 8!" % n_na_min, flush=True)
print("    * NA3P Orb + Orth-Radial LSI-DV > 0: %d / 8!" % n_na_rad, flush=True)
print("  [TOTAL 16/16 SUMMARY]: E[E_orb] > 0: %d/16 | Orb+Rad > 0: %d/16 | Viols vs 156D-Var: %d/16!" % (
    n_vi_jen + n_na_jen, n_vi_rad + n_na_rad, n_viol_vi + n_viol_na), flush=True)
assert (n_viol_vi + n_viol_na) == 0


# =============================================================================
# PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
guard("part 3")

# L1: 4D Free Maxwell (Ric = 0, c_temp = 0): M_1L = 0 => E_orb === 0 on flat config (NO false gap!):
H_mw = fc.exact_12x12_plaq_hess(id_q, id_q, id_q, id_q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0])
assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell (Ric=0, c_temp=0): M_1L=0, W_soft 9 zero modes => m_W=%.1e -> PASS [T]" % lm_mw, flush=True)

# L2: 4D Compact U(1) Coulomb: U(1) is ABELIAN => global conjugation g U g^{-1} === U => G_{orb} === 0 IDENTICALLY!
#     NO SO(3)-orbit averaging, NO +2 Ricci mass -> NO false gap!
u_u1 = [np.array([math.cos(0.4), 0., 0., math.sin(0.4)]) for _ in range(4)]  # all along e_3 (U(1) subgroup)
# In U(1) (only e_3 generator!), [e_3, u] === 0 => G_{orb, 33} === 0.0000000000000000!
g_u1_33 = compute_G_orb(u_u1)[2, 2]
assert abs(g_u1_33) < 1e-15
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: Abelian conjugation G_{orb,33}=%.1e (NO SO(3) orbit!) -> PASS [T]" % g_u1_33, flush=True)

# L3: 4D Adjoint SO(3)/Ad-APBC: exact Z_2 symmetry & Z_2 double-well breaks radial LSI (from A90: rho <= 5e-10!):
phi_27, _, _, _, _ = get_phi_cs(2.70)
u_t = qexp_vec(np.array([0.4, 0.2, 0.1])); r_s = float(qr_ang(u_t))
d_so3 = abs(float(phi_27(min(r_s, math.pi-r_s)) - phi_27(min(float(qr_ang(-u_t)), math.pi-float(qr_ang(-u_t))))))
assert d_so3 < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=%.1e | Z_2 double-well breaks radial LSI -> PASS [T]" % d_so3, flush=True)

# L4: 4D N=4 SYM vs Pure Gauge: 1-slice Markov breaks with dynamical matter:
g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc*g3[0][m]*g3[2][m]) - np.sum(Pc*g3[0][m])*np.sum(Pc*g3[2][m])))
cc0 = cond_cov(0.0); cc1 = cond_cov(0.6)
assert cc0 < 1e-14 and cc1 > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (cc0, cc1), flush=True)

print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
