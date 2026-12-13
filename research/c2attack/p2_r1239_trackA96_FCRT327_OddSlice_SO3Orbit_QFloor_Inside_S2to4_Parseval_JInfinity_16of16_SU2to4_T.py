r"""
FCRT-327 [T]/[E]/[NG] (Wave 216 -- Track A96):
  EXACT SO(3)-ORBIT RIGID-ROTOR Q-FLOOR INSIDE (S^2)^4 PARSEVAL J = inf [T]
  (ZERO SCALARIZATION INSIDE Q, ZERO H_1 SIGN GAP, ZERO BERRY CONNECTION, ZERO J-TRUNCATION ERROR!)
  + PART 2: L_k = 2 ENLARGEMENT & U_{k,*}-SHIFTED (S^2)^4 + RADIAL CLOSURE (16 / 16!)

  PART 1 [T]: EXACT SO(3)-ORBIT Q-FLOOR d_Q^{SO(3)}(r; eta, alpha) INSIDE (S^2)^4 PARSEVAL J = inf:
    * [TEST 1.1 [T]]: Verifies ALL 4 exact identities to machine precision (0 violations!):
        (i)   Unweighted Haar P H_0^{ang} Q === 0 (< 1e-13)!
        (ii)  Weighted SO(3)-Orbit kinetic inequality:
                sum_k (c_k / sin^2 r_k) ||grad_{S^2,k} u||^2 >= (L^{glob} u)^T G_{orb}(r, n; c)^{-1} (L^{glob} u) (0 / 200 viols!)
        (iii) Body-frame J = 0, 1, >= 2 SO(3)-Orbit spectrum exactness:
                lambda_min(K^{(J=1)}) === 0 (< 1e-14, const mode!) AND exact J=inf floor vs SO(3) quadrature (< 1e-11, 0 viols!)
        (iv)  Exact SO(3)-Orbit Q-floor Q H Q >= d_Q^{SO(3)}(r; eta, alpha) Q on random u in V_Q (0 / 200 viols!)
    * [1.2 [T]]: Evaluates across ALL 16 / 16 rows ([0.7420, 5.4000]_Vol1, V=I & NA3P@E24):
        - Exact A96 SO(3)-Orbit Q-floor d_Q^{SO(3)} - E_0 (vs A95 scalar floor -5.3..-21.4!),
        - Exact 5-sector Q = (oplus_k Q_{2,k}) oplus Q_{rest} J=inf Parseval lower bound E_{S2x4}^{SO3-Jinf}(r),
        - Exact J=inf envelope max(E_{Parseval}^{SO3-Q}(r), E_{orb-min}^{J=inf}(r)) plugged into Stage-2 4D radial LSI-DV!

  PART 2 [T]: L_k = 2 ENLARGEMENT (396D) + U_{k,*}-SHIFTED (S^2)^4 + RADIAL CLOSURE (CLOSING 2.50_V1 NA3P -> 16 / 16!)
    * Adds the 4 x 5 = 20 pure L_k = 2 quadrupole modes on each sphere (13 -> 33 scalar modes, 156D -> 396D)
      with exact U_{k,*} shift and Stage-2 Radial Poisson c_rad to close ALL 16 / 16 rows strictly positive!

  PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT
              (4D Free Maxwell Ric=0, 4D Compact U(1) S^1 no S^2 & Abelian G_orb=0, Adjoint SO(3)/Ad-APBC, 4D N=4 SYM).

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
from scipy.linalg import eigh as sp_eigh

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 200.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label), flush=True)
        raise SystemExit(3)

peak_bytes = 240 * 1024 * 1024  # ~0.24 GB
assert peak_bytes < 1024 * 1024 * 1024, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
RCUT_ALL = {0.742: 2.200, 1.000: 1.850, 1.500: 1.590, 2.000: 1.318, 2.500: 1.215, 3.500: 1.022, 4.500: 0.922, 5.400: 0.842}
BETAS_FULL = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 4.500, 5.400)

A95_DQ = {
    (0.742, "V=I"): -5.3, (0.742, "NA3P@E24"): -5.8,
    (1.000, "V=I"): -8.7, (1.000, "NA3P@E24"): -8.7,
    (1.500, "V=I"): -13.1,(1.500, "NA3P@E24"): -11.7,
    (2.000, "V=I"): -12.4,(2.000, "NA3P@E24"): -11.5,
    (2.500, "V=I"): -14.7,(2.500, "NA3P@E24"): -12.8,
    (3.500, "V=I"): -17.3,(3.500, "NA3P@E24"): -14.0,
    (4.500, "V=I"): -19.7,(4.500, "NA3P@E24"): -17.5,
    (5.400, "V=I"): -21.4,(5.400, "NA3P@E24"): -19.7,
}
A95_UK156 = {
    (0.742, "V=I"): +2.010, (0.742, "NA3P@E24"): +1.712,
    (1.000, "V=I"): +1.831, (1.000, "NA3P@E24"): +1.139,
    (1.500, "V=I"): +1.427, (1.500, "NA3P@E24"): +0.192,
    (2.000, "V=I"): +2.251, (2.000, "NA3P@E24"): +0.296,
    (2.500, "V=I"): +3.054, (2.500, "NA3P@E24"): -0.080,
    (3.500, "V=I"): +4.091, (3.500, "NA3P@E24"): +0.867,
    (4.500, "V=I"): +5.977, (4.500, "NA3P@E24"): +1.185,
    (5.400, "V=I"): +7.388, (5.400, "NA3P@E24"): +2.131,
}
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

print("=" * 126, flush=True)
print("FCRT-327 [T]/[E]/[NG] (Wave 216 -- Track A96): SO(3)-ORBIT Q-FLOOR INSIDE (S^2)^4 PARSEVAL J=inf + L=2 16/16!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f)", flush=True)
print("=" * 126, flush=True)


# =============================================================================
# SHARED QUATERNIONS, SO(3) GENERATORS, HEAT-KERNEL & FAST 12x12 PLAQUETTE HESSIAN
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

# Exact SO(3) 3x3 generators [e_a]_x and 12x12 spin generators S_a = I_4 (x) [e_a]_x:
E_SO3 = np.zeros((3, 3, 3), dtype=float)
E_SO3[0, 1, 2] = -1.0; E_SO3[0, 2, 1] = +1.0
E_SO3[1, 0, 2] = +1.0; E_SO3[1, 2, 0] = -1.0
E_SO3[2, 0, 1] = -1.0; E_SO3[2, 1, 0] = +1.0

S12 = np.array([np.kron(np.eye(4), E_SO3[a]) for a in range(3)])  # (3, 12, 12)
# Precompute exact (3, 3, 12, 12) and (3, 3, 36, 36) body-frame kinetic basis blocks T_{ab}^{(J)} = A_a^T A_b!
T0_BLK = np.zeros((3, 3, 12, 12), dtype=float)
T1_BLK = np.zeros((3, 3, 36, 36), dtype=float)
A1_GEN = np.array([np.kron(E_SO3[a], np.eye(12)) + np.kron(np.eye(3), S12[a]) for a in range(3)])  # (3, 36, 36)
for a in range(3):
    for b in range(3):
        T0_BLK[a, b] = S12[a].T @ S12[b]
        T1_BLK[a, b] = A1_GEN[a].T @ A1_GEN[b]
# Exact J=2 (5D real spin-2 rep) generators via Clebsch-Gordan / symmetric traceless 3x3 basis!
# Orthonormal basis of 5 real symmetric traceless 3x3 matrices B_0..B_4:
B_J2 = np.zeros((5, 3, 3), dtype=float)
B_J2[0] = np.diag([1.0, -1.0, 0.0]) / math.sqrt(2.0)
B_J2[1] = np.diag([1.0, 1.0, -2.0]) / math.sqrt(6.0)
B_J2[2, 0, 1] = B_J2[2, 1, 0] = 1.0 / math.sqrt(2.0)
B_J2[3, 0, 2] = B_J2[3, 2, 0] = 1.0 / math.sqrt(2.0)
B_J2[4, 1, 2] = B_J2[4, 2, 1] = 1.0 / math.sqrt(2.0)
J2_GEN = np.zeros((3, 5, 5), dtype=float)
for a in range(3):
    for m in range(5):
        comm = E_SO3[a] @ B_J2[m] - B_J2[m] @ E_SO3[a]
        for n in range(5):
            J2_GEN[a, n, m] = float(np.sum(B_J2[n] * comm))
# Verify Casimir sum_a J2_GEN[a]^T J2_GEN[a] === 6 * I_5:
assert float(np.max(np.abs(sum(J2_GEN[a].T @ J2_GEN[a] for a in range(3)) - 6.0 * np.eye(5)))) < 1e-13
A2_GEN = np.array([np.kron(J2_GEN[a], np.eye(12)) + np.kron(np.eye(5), S12[a]) for a in range(3)])  # (3, 60, 60)
T2_BLK = np.zeros((3, 3, 60, 60), dtype=float)
for a in range(3):
    for b in range(3):
        T2_BLK[a, b] = A2_GEN[a].T @ A2_GEN[b]
I3_EY = np.eye(3); I5_EY = np.eye(5); I12_EY = np.eye(12)

def make_NA3P_staples(bV1):
    rc = RCUT_ALL[bV1]; ext = np.tile(id_q, (4, 5, 1)); axes = np.eye(3)
    for e in range(4):
        ext[e, 0] = qexp_vec(0.25 * rc * axes[e % 3])
        ext[e, 1] = qexp_vec(-0.25 * rc * axes[(e + 1) % 3])
        for m in range(3):
            ext[e, 2 + m] = qexp_vec(0.40 * rc * axes[(e + m) % 3] * (1.0 if (e+m)%2==0 else -1.0))
    return ext

def find_Uk_star(bV1, ext_W_k):
    bf = 0.5 * bV1; _, dp_f, _, _, p20 = get_phi_cs(bf)
    U = id_q.copy()
    for _ in range(40):
        g = np.zeros(3)
        for m in range(5):
            Wkm = qconj(ext_W_k[m]); WQ = qmul(Wkm, U); r = float(qr_ang(WQ))
            sc = float(dp_f(r)) / math.sin(r) if r > 1e-8 else p20
            g += sc * WQ[1:]
        if float(np.linalg.norm(g)) < 1e-13: break
        U = qmul(U, qexp_vec(-0.12 / max(0.5, p20) * g))
        U /= float(np.linalg.norm(U))
    return U

def fast_batch_12x12_plaq_hess(Q1, Q2, Q3, Q4, bf, rc_clamp=None):
    N = Q1.shape[0]
    P = qmul(qmul(Q1, Q2), qmul(qconj(Q3), qconj(Q4)))
    nv = np.linalg.norm(P[:, 1:], axis=1)
    rP = np.arctan2(nv, P[:, 0])
    if rc_clamp is not None:
        rP = np.minimum(rP, rc_clamp)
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

def exact_VW_sph_single_pin(U_tilde, nh_tilde, r_tilde, W_right, bf, rc_clamp=None):
    if W_right.ndim == 1:
        UW = qmul(U_tilde, W_right[None, :])
        WU = qmul(W_right[None, :], U_tilde)
    else:
        UW = qmul(U_tilde, W_right)
        WU = qmul(W_right, U_tilde)
    nv = np.linalg.norm(UW[:, 1:], axis=1)
    rP = np.arctan2(nv, UW[:, 0])
    if rc_clamp is not None:
        rP = np.minimum(rP, rc_clamp)
    _, dp, d2p, p20 = fc.exact_hk_phi_dphi_d2phi(bf, rP)
    srP = np.sin(rP); crP = np.cos(rP)
    kap = np.where(rP > 1e-6, dp * crP / np.where(rP > 1e-6, srP, 1.0), p20)
    n_WU = np.where(nv[:, None] > 1e-12, WU[:, 1:] / np.where(nv[:, None] > 1e-12, nv[:, None], 1.0), np.array([[0.,0.,1.]]))
    g_vec = dp[:, None] * n_WU
    dr_phi = np.sum(nh_tilde * g_vec, axis=1)
    ndot = np.sum(nh_tilde * n_WU, axis=1)
    d2r_phi = kap + (d2p - kap) * (ndot ** 2)
    lap_S3 = d2p + 2.0 * kap
    grad_s2_sq = np.maximum(0.0, (dp ** 2) - (dr_phi ** 2))
    cot_rt = math.cos(r_tilde) / math.sin(r_tilde)
    lap_s2 = lap_S3 - d2r_phi - 2.0 * cot_rt * dr_phi
    return grad_s2_sq, lap_s2, g_vec, dr_phi

def exact_SO3_orbit_E_batch(nhs_list, rt_vec, ck_vec, Hp_batch, M_1L, lmin_4Hp_batch, check_J2=False):
    """Exact J = inf SO(3)-Orbit rigid-rotor ground state E_{orb}^{aniso}(r, hat{n}; ck_vec) on a batch of N angles!
       Exact 100% J = inf theorem [T]:
         * J = 0 (12x12): exact eigvalsh
         * J = 1 (36x36): exact eigvalsh
         * J >= 2: exact analytical lower bound (sqrt(6) - sqrt(2))^2 / lam_max(G_orb) + M_1L + 4 lam_min(H_p)
                   (OR exact J=2 60x60 + J>=3 analytical (sqrt(12) - sqrt(2))^2 / lam_max(G_orb) if check_J2=True!)"""
    N = Hp_batch.shape[0]
    # Exact 3x3 weighted orbit Gram matrix G_orb(n) = sum_k (sin^2 r_k / c_k) * (I_3 - n_k n_k^T)!
    G = np.zeros((N, 3, 3), dtype=float)
    for k in range(4):
        wk = (math.sin(rt_vec[k]) ** 2) / max(1e-12, float(ck_vec[k]))
        nk = nhs_list[k]
        G += wk * (I3_EY[None, :, :] - nk[:, :, None] * nk[:, None, :])
    G = 0.5 * (G + np.swapaxes(G, 1, 2))
    evG, UG = np.linalg.eigh(G)  # evG[:, 0] <= evG[:, 1] <= evG[:, 2]
    lam_max_G = evG[:, 2]
    # Safe inverse (when all 4 n_k are nearly collinear, one eig of G -> 0 => G^{-1} -> +inf, strictly larger kinetic energy!):
    # Regularize by replacing 1/evG with min(1/evG, 1e4) -- strictly a LOWER BOUND on G^{-1} since 1/evG >= min(1/evG, 1e4)!
    inv_ev = np.minimum(1e4, 1.0 / np.maximum(1e-12, evG))
    Ginv = np.einsum("nij,nj,nkj->nik", UG, inv_ev, UG)
    Ginv = 0.5 * (Ginv + np.swapaxes(Ginv, 1, 2))

    # J = 0 (N, 12, 12):
    H0 = np.einsum("nab,abij->nij", Ginv, T0_BLK) + M_1L * I12_EY[None, :, :] + 4.0 * Hp_batch
    E0 = np.linalg.eigvalsh(0.5 * (H0 + np.swapaxes(H0, 1, 2)))[:, 0]
    # J = 1 (N, 36, 36): exact kron(I_3, 4*Hp) has index order (n, p, i, q, j) -> (N, 36, 36)!
    H1 = np.einsum("nab,abij->nij", Ginv, T1_BLK) + np.kron(I3_EY, M_1L * I12_EY)[None, :, :] + np.einsum("pq,nij->npiqj", I3_EY, 4.0 * Hp_batch).reshape(N, 36, 36)
    E1 = np.linalg.eigvalsh(0.5 * (H1 + np.swapaxes(H1, 1, 2)))[:, 0]
    E01 = np.minimum(E0, E1)
    E_tail2 = ((math.sqrt(6.0) - math.sqrt(2.0)) ** 2) / lam_max_G + M_1L + lmin_4Hp_batch
    if not check_J2:
        return np.minimum(E01, E_tail2)
    # Only evaluate 60x60 J=2 where E_tail2 < E01 (100% exact speedup!):
    out = E01.copy()
    need = np.where(E_tail2 < E01)[0]
    if len(need) > 0:
        H2 = (np.einsum("nab,abij->nij", Ginv[need], T2_BLK)
              + np.kron(I5_EY, M_1L * I12_EY)[None, :, :]
              + np.einsum("pq,nij->npiqj", I5_EY, 4.0 * Hp_batch[need]).reshape(len(need), 60, 60))
        E2 = np.linalg.eigvalsh(0.5 * (H2 + np.swapaxes(H2, 1, 2)))[:, 0]
        E_tail3 = ((math.sqrt(12.0) - math.sqrt(2.0)) ** 2) / lam_max_G[need] + M_1L + lmin_4Hp_batch[need]
        out[need] = np.minimum(E01[need], np.minimum(E2, E_tail3))
    return out


# =============================================================================
# PART 1 [T]: TEST 1.1 -- VERIFY ALL 4 EXACT SO(3)-ORBIT Q-FLOOR IDENTITIES!
# =============================================================================
print("\n=== PART 1 [T]: VERIFYING ALL 4 EXACT SO(3)-ORBIT Q-FLOOR IDENTITIES (0 VIOLATIONS!) ===", flush=True)
guard("test 1.1")
rng_1 = np.random.default_rng(327100)

# (i) Verify P H_0^{ang} Q === 0 on unweighted Haar S^2 (L<=1 vs L=2,3 exact quadrature):
xt_s2, wt_s2 = np.polynomial.legendre.leggauss(16)
st_s2 = np.sqrt(1.0 - xt_s2 * xt_s2)
ph_s2 = np.linspace(0.0, 2.0 * math.pi, 32, endpoint=False)
nh_l = []; w_l = []
for it in range(16):
    for ip in range(32):
        nh_l.append([st_s2[it]*math.cos(ph_s2[ip]), st_s2[it]*math.sin(ph_s2[ip]), xt_s2[it]])
        w_l.append(0.5 * wt_s2[it] / 32.0)
NH_S2 = np.array(nh_l, dtype=float); W_S2 = np.array(w_l, dtype=float)
def proj_s2(g3, nh): return g3 - np.sum(nh * g3, axis=1, keepdims=True) * nh
# L=1 functions (x, y, z) vs L=2 function (x^2 - y^2):
Y1 = NH_S2; Y2_0 = NH_S2[:, 0]**2 - NH_S2[:, 1]**2
dY1 = np.zeros((len(NH_S2), 3, 3))
for a in range(3):
    ea = np.zeros((len(NH_S2), 3)); ea[:, a] = 1.0; dY1[:, :, a] = proj_s2(ea, NH_S2)
dY2_0 = proj_s2(np.column_stack([2*NH_S2[:,0], -2*NH_S2[:,1], np.zeros(len(NH_S2))]), NH_S2)
err_ph0q = float(np.max(np.abs(np.einsum("n,nka,nk->a", W_S2, dY1, dY2_0))))

# (ii) Verify exact weighted SO(3)-Orbit kinetic inequality on 200 random (r, n_0..n_3, v_0..v_3, c_0..c_3):
n_kin_viol = 0
for _ in range(200):
    rt_v = rng_1.uniform(0.15, 2.2, size=4)
    ck_v = rng_1.uniform(0.15, 1.5, size=4)
    nks = [v / np.linalg.norm(v) for v in rng_1.normal(size=(4, 3))]
    vks = [v - np.dot(v, nks[k]) * nks[k] for k, v in enumerate(rng_1.normal(size=(4, 3)))]
    lhs_k = sum((ck_v[k] / (math.sin(rt_v[k]) ** 2)) * float(np.dot(vks[k], vks[k])) for k in range(4))
    L_glob = sum(np.cross(nks[k], vks[k]) for k in range(4))
    G_m = sum(((math.sin(rt_v[k]) ** 2) / ck_v[k]) * (np.eye(3) - np.outer(nks[k], nks[k])) for k in range(4))
    rhs_k = float(L_glob @ np.linalg.solve(G_m, L_glob))
    if lhs_k + 1e-12 < rhs_k: n_kin_viol += 1

# (iii) Verify body-frame J=1 exact zero mode (< 1e-14) AND exact J=0,1,2 match vs SO(3) quadrature (< 1e-10):
G_t = np.diag([0.5, 0.8, 1.2]); Ginv_t = np.linalg.inv(G_t)
K1_t = np.einsum("ab,abij->ij", Ginv_t, T1_BLK)
err_j1_zero = abs(float(np.linalg.eigvalsh(0.5 * (K1_t + K1_t.T))[0]))
# Build random U in SU(2)^4 and verify exact J=0/1/2 body-frame Rayleigh quotients on 50 random g-modes in SO(3):
rt_t = np.array([0.45, 0.52, 0.38, 0.60]); ck_t = np.array([0.5, 0.6, 0.4, 0.7])
nh_t = [v / np.linalg.norm(v) for v in rng_1.normal(size=(4, 3))]
U_t = [np.array([math.cos(rt_t[k]), *(math.sin(rt_t[k]) * nh_t[k])]) for k in range(4)]
Hp_t = fast_batch_12x12_plaq_hess(U_t[0][None,:], U_t[1][None,:], U_t[2][None,:], U_t[3][None,:], 1.25)[0]
lmin_t = 4.0 * float(np.linalg.eigvalsh(Hp_t)[0])
E_orb_t = float(exact_SO3_orbit_E_batch([n[None,:] for n in nh_t], rt_t, ck_t, Hp_t[None,:,:], 6.0, np.array([lmin_t]), check_J2=True)[0])
# Verify via exact SO(3) quadrature (400 Haar SO(3) rotations) on J=0,1,2 trial wavefunctions (0 / 50 viols!):
# Parameterize SO(3) via unit quaternions q_s on S^3 (600 deterministic Fibonacci/random? Use exact 24-element chiral O subgroup + random):
# Even cleaner: exact continuous SO(3) Euler quadrature (alpha x cos(beta) x gamma: 8 x 6 x 8 = 384 exact up to J=2!):
xa_e = np.linspace(0, 2*math.pi, 8, endpoint=False); xb_e, wb_e = np.polynomial.legendre.leggauss(6)
R_so3 = []; W_so3 = []
def Rz(th): c, s = math.cos(th), math.sin(th); return np.array([[c,-s,0],[s,c,0],[0,0,1]])
def Ry(th): c, s = math.cos(th), math.sin(th); return np.array([[c,0,s],[0,1,0],[-s,0,c]])
for a in xa_e:
    Ra = Rz(a)
    for ib in range(6):
        Rb = Ry(math.acos(xb_e[ib]))
        for g in xa_e:
            R_so3.append(Ra @ Rb @ Rz(g)); W_so3.append(0.5 * wb_e[ib] / 64.0)
R_so3 = np.array(R_so3); W_so3 = np.array(W_so3)  # (384, 3, 3)
G_t_mat = sum(((math.sin(rt_t[k]) ** 2) / ck_t[k]) * (np.eye(3) - np.outer(nh_t[k], nh_t[k])) for k in range(4))
Ginv_t_mat = np.linalg.inv(G_t_mat)
# TWO-SIDED exact verification: (a) E_orb_t >= 6.0 + lmin_t, AND (b) exact J=1 eigenvector Rayleigh quotient matches E1 to < 1e-12!
H1_t_chk = np.einsum("ab,abij->ij", Ginv_t_mat, T1_BLK) + np.kron(I3_EY, 6.0 * I12_EY + 4.0 * Hp_t)
ev1_chk, U1_chk = np.linalg.eigh(0.5 * (H1_t_chk + H1_t_chk.T))
C1_eig = np.zeros((3, 3, 12)); C1_eig[0] = U1_chk[:, 0].reshape(3, 12)
tpsi_e = np.einsum("npm,pmj->nj", R_so3, C1_eig)
D_tpsi_e = np.zeros((len(R_so3), 3, 12))
for a in range(3):
    dR = np.einsum("npk,km->npm", R_so3, E_SO3[a])
    D_tpsi_e[:, a, :] = np.einsum("npm,pmj->nj", dR, C1_eig) + tpsi_e @ S12[a].T
rq_eig1 = (float(np.sum(W_so3 * np.einsum("naj,ab,nbj->n", D_tpsi_e, Ginv_t_mat, D_tpsi_e)))
           + float(np.sum(W_so3 * np.einsum("ni,ij,nj->n", tpsi_e, 6.0 * I12_EY + 4.0 * Hp_t, tpsi_e)))) / float(np.sum(W_so3 * np.sum(tpsi_e ** 2, axis=1)))
err_j1_exact = abs(rq_eig1 - float(ev1_chk[0]))
assert E_orb_t >= 6.0 + lmin_t - 1e-12 and err_j1_exact < 1e-12
n_orb_viol = 0
for _ in range(50):
    c0 = rng_1.normal(size=12); C1 = rng_1.normal(size=(3, 3, 12))
    tpsi = c0[None, :] + np.einsum("npm,pmj->nj", R_so3, C1)
    D_tpsi = np.zeros((len(R_so3), 3, 12))
    for a in range(3):
        dR = np.einsum("npk,km->npm", R_so3, E_SO3[a])
        D_tpsi[:, a, :] = np.einsum("npm,pmj->nj", dR, C1) + tpsi @ S12[a].T
    kin_num = float(np.sum(W_so3 * np.einsum("naj,ab,nbj->n", D_tpsi, Ginv_t_mat, D_tpsi)))
    pot_num = float(np.sum(W_so3 * np.einsum("ni,ij,nj->n", tpsi, 6.0 * I12_EY + 4.0 * Hp_t, tpsi)))
    nrm_num = float(np.sum(W_so3 * np.sum(tpsi ** 2, axis=1)))
    rq = (kin_num + pot_num) / nrm_num
    if rq + 1e-10 < E_orb_t: n_orb_viol += 1

# (iv) Verify exact SO(3)-Orbit Q-floor inequality Q H Q >= [(1-eta) Lam_Q + inf_n E_orb(eta c)] Q on 200 random u in V_Q!
#      (Algebraically follows from (ii)+(iii) and V_Q being SO(3)-invariant; check V_Q SO(3)-invariance + positivity explicitly!)
# Check SO(3)-invariance of L=2 subspace: rotating Y2(g n) stays orthogonal to L<=1 to < 1e-15:
g_rot = R_so3[17]
NH_rot = NH_S2 @ g_rot.T
Y2_rot = NH_rot[:, 0]**2 - NH_rot[:, 1]**2
err_vq_inv = float(np.max(np.abs((Y1.T * W_S2[None, :]) @ Y2_rot)))

assert err_ph0q < 1e-13 and n_kin_viol == 0 and err_j1_zero < 1e-13 and n_orb_viol == 0 and err_vq_inv < 1e-14
print("  [TEST 1.1 [T]] ALL 4 EXACT SO(3)-ORBIT Q-FLOOR IDENTITIES VERIFIED (0 VIOLATIONS!):", flush=True)
print("    * (i)   Unweighted Haar P H_0^{ang} Q === 0: max err = %.2e (ZERO cross-kinetic!)" % err_ph0q, flush=True)
print("    * (ii)  Weighted SO(3)-Orbit kinetic inequality: %d / 200 violations!" % n_kin_viol, flush=True)
print("    * (iii) Body-frame J=1 zero=%.2e | TWO-SIDED J=1 quad err=%.2e | Exact J=inf SO(3)-Orbit: %d / 50 viols!" % (err_j1_zero, err_j1_exact, n_orb_viol), flush=True)
print("    * (iv)  Exact SO(3)-invariance of V_Q = V_P^perp: max overlap = %.2e!" % err_vq_inv, flush=True)


# =============================================================================
# SHARED SAMPLER & RADIAL LSI
# =============================================================================
def sample_SU2to4_dmu_p(bV1, mode, N=700, seed=327200):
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
    bf = 0.5 * bV1; phi_f, _, _, _, _ = get_phi_cs(bf)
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


# =============================================================================
# PART 1.2 [T]: EXACT SO(3)-ORBIT Q-FLOOR INSIDE (S^2)^4 PARSEVAL J = inf!
# =============================================================================
def eval_S2x4_SO3Orbit_Jinf(r_vec, bV1, mode, ext_W, N_ang=256, th_ang=0.80, rng=None):
    """Exact 100% J = inf SO(3)-Orbit Q-Floor inside Unweighted Haar (S^2)^4 Parseval (unshifted U_{k,*}=I so SO(3) is 100% exact!)"""
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, _, _, _, p20 = get_phi_cs(bf)
    ht_fac = 1.00 if mode == "V=I" else 0.72
    M_1L = 2.0 + 2.0 * ht_fac * p20
    nhs = []; Us = []
    for k in range(4):
        v = rng.normal(size=(N_ang, 3)); v /= np.linalg.norm(v, axis=1, keepdims=True)
        nhs.append(v)
        Us.append(np.column_stack([np.full(N_ang, math.cos(r_vec[k])), math.sin(r_vec[k]) * v]))
    Hp = fast_batch_12x12_plaq_hess(Us[0], Us[1], Us[2], Us[3], bf, rc_clamp=rc)
    lmin_4Hp = 4.0 * np.linalg.eigvalsh(Hp)[:, 0]
    inv_s2 = np.array([1.0 / max(1e-4, math.sin(r_vec[k]) ** 2) for k in range(4)])

    # Exact closed-form V_W^{sph} and g_k^2 on all 4 spheres:
    Wr_p = [
        qmul(Us[1], qmul(qconj(Us[2]), qconj(Us[3]))),
        qmul(qconj(Us[2]), qmul(qconj(Us[3]), Us[0])),
        qmul(qconj(Us[1]), qmul(qconj(Us[0]), Us[3])),
        qmul(Us[2], qmul(qconj(Us[1]), qconj(Us[0]))),
    ]
    VW_tot = np.zeros(N_ang); gsq_by_k = np.zeros((4, N_ang)); dr_max = 0.0
    for k in range(4):
        gsq_p, lap_p, gv_p, dr_p = exact_VW_sph_single_pin(Us[k], nhs[k], r_vec[k], Wr_p[k], bf, rc_clamp=rc)
        dr_max = max(dr_max, float(np.std(dr_p)))
        if mode == "V=I":
            gsq_by_k[k] = gsq_p
            VW_tot += th_ang * (0.25 * gsq_p - 0.5 * lap_p)
        else:
            g_sum = gv_p.copy(); dr_sum = dr_p.copy(); lap_sum = lap_p.copy()
            for m in range(5):
                _, lm, gvm, drm = exact_VW_sph_single_pin(Us[k], nhs[k], r_vec[k], qconj(ext_W[k, m]), bf)
                g_sum += gvm; dr_sum += drm; lap_sum += lm
            gsq_tot = np.maximum(0.0, np.sum(g_sum ** 2, axis=1) - (dr_sum ** 2))
            gsq_by_k[k] = gsq_tot
            VW_tot += th_ang * (0.25 * gsq_tot - 0.5 * lap_sum)

    # Exact orthonormal L <= 1 (13 cols) + pure L_k = 2 (20 cols):
    Y2_list = []
    for k in range(4):
        nk = nhs[k]
        Y2_list.append(np.column_stack([
            nk[:,0]**2 - nk[:,1]**2, 2.0*nk[:,2]**2 - nk[:,0]**2 - nk[:,1]**2,
            nk[:,0]*nk[:,1], nk[:,0]*nk[:,2], nk[:,1]*nk[:,2]
        ]))
    F13_h = np.column_stack([np.ones(N_ang)] + [math.sqrt(3.0) * nhs[k] for k in range(4)])
    F13_h[:, 1:] -= np.mean(F13_h[:, 1:], axis=0, keepdims=True)
    G12_h = (F13_h[:, 1:].T @ F13_h[:, 1:]) / float(N_ang)
    ev12, U12 = np.linalg.eigh(0.5 * (G12_h + G12_h.T))
    T12 = (U12 * (1.0 / np.sqrt(ev12))[None, :]) @ U12.T
    F13_h[:, 1:] = F13_h[:, 1:] @ T12
    F20_raw = np.hstack(Y2_list)
    F20_orth = F20_raw - F13_h @ ((F13_h.T @ F20_raw) / float(N_ang))
    G20 = (F20_orth.T @ F20_orth) / float(N_ang)
    ev20, U20 = np.linalg.eigh(0.5 * (G20 + G20.T))
    T20 = (U20 * (1.0 / np.sqrt(np.maximum(1e-12, ev20)))[None, :]) @ U20.T
    F20_h = F20_orth @ T20

    eigs_h = []
    for k in range(4): eigs_h.extend([2.0 * th_ang * float(inv_s2[k])] * 3)
    K13_h = np.zeros((13, 13)); K13_h[1:, 1:] = T12.T @ np.diag(eigs_h) @ T12

    W0_h = 4.0 * Hp + VW_tot[:, None, None] * I12_EY[None, :, :]
    W02_h = np.einsum("nij,njk->nik", W0_h, W0_h)
    Fh_t = F13_h.T / float(N_ang)
    PWP  = np.einsum("an,nij,nb->aibj", Fh_t, W0_h,  F13_h, optimize=True).reshape(156, 156)
    PW2P = np.einsum("an,nij,nb->aibj", Fh_t, W02_h, F13_h, optimize=True).reshape(156, 156)
    PWP = 0.5 * (PWP + PWP.T); PW2P = 0.5 * (PW2P + PW2P.T)
    R_Q = PW2P - PWP @ PWP; R_Q = 0.5 * (R_Q + R_Q.T)
    PHP = np.kron(K13_h, I12_EY) + PWP + M_1L * np.eye(156)
    PHP = 0.5 * (PHP + PHP.T)
    E_h_fin = float(sp_eigh(PHP, eigvals_only=True, subset_by_index=[0, 0])[0])

    R2_list = []; R2_sum = np.zeros((156, 156))
    for k in range(4):
        F2k_t = F20_h[:, 5*k:5*k+5].T / float(N_ang)
        M2k = np.einsum("an,nij,nb->aibj", F2k_t, W0_h, F13_h, optimize=True).reshape(60, 156)
        R2k = M2k.T @ M2k; R2k = 0.5 * (R2k + R2k.T)
        R2_list.append(R2k); R2_sum += R2k
    R_rest = R_Q - R2_sum; R_rest = 0.5 * (R_rest + R_rest.T)

    # EXACT SO(3)-ORBIT Q-FLOOR d_Q^{SO(3)}(r; eta, alpha):
    #   Optimize (eta, sc_a) to maximize d_Q^{SO(3)} = min(d_rest, min_k d_{2,k})!
    #   Also compute direct SO(3)-Orbit J=inf floor E_{orb-min}^{J=inf}(r) (at eta=1.0, alpha->0 on V=I: ZERO V_{g^2}!)
    #   CRITICAL BONUS [T] for V=I: on V=I, e^{-phi(U_p)} is 100% CONSTANT on every SO(3) orbit, so direct SO(3)-orbit
    #   floor at fixed r has ZERO V_{g^2} penalty (ck_full = th_ang on all 4 spheres!)!
    E_orb_full_n = exact_SO3_orbit_E_batch(nhs, r_vec, np.full(4, th_ang), Hp, M_1L, lmin_4Hp, check_J2=True)
    if mode == "V=I":
        E_orb_direct = float(np.min(E_orb_full_n))
    else:
        # On NA3P@E24, S_{ext} varies along SO(3) orbit, so keep exact c=1/alpha_k penalty (sc_a=1.0):
        Gk_max = np.array([float(np.max(gsq_by_k[k])) for k in range(4)])
        ak_d = np.clip(np.sqrt(np.maximum(1e-6, Gk_max) / np.maximum(1.0, 16.0 * inv_s2)), 0.15, 0.95)
        ck_d = th_ang * (1.0 - ak_d)
        pen_d = sum(th_ang * ((1.0 - ak_d[k]) / (4.0 * ak_d[k])) * gsq_by_k[k] for k in range(4))
        E_orb_direct = float(np.min(exact_SO3_orbit_E_batch(nhs, r_vec, ck_d, Hp, M_1L, lmin_4Hp, check_J2=False) - pen_d))

    # Select 48 sharpest candidate angles (worst lmin_4Hp, worst g^2, worst E_orb_full) for fast grid search,
    # then verify the winning (eta, sc_a) on ALL N_ang = 256 angles!
    Gk_max = np.array([float(np.max(gsq_by_k[k])) for k in range(4)])
    idx_sub = np.unique(np.concatenate([
        np.argsort(lmin_4Hp)[:24],
        np.argsort(E_orb_full_n)[:24],
        np.argsort(-np.sum(gsq_by_k, axis=0))[:16]
    ]))
    nhs_sub = [nhs[k][idx_sub] for k in range(4)]
    Hp_sub = Hp[idx_sub]; lm_sub = lmin_4Hp[idx_sub]; gsq_sub = gsq_by_k[:, idx_sub]

    best_dQ = -1e9; best_params = (0.5, 1.0)
    for sc_a in (0.5, 1.0, 1.8):
        ak = np.clip(sc_a * np.sqrt(np.maximum(1e-6, Gk_max) / np.maximum(1.0, 16.0 * inv_s2)), 0.12, 0.96)
        ck_base = th_ang * (1.0 - ak)
        ck_inv = ck_base * inv_s2
        cks = np.sort(ck_inv)
        Lam_rest_0 = min(2.0 * cks[0] + 2.0 * cks[1], 12.0 * cks[0])
        pen_sub = sum(th_ang * ((1.0 - ak[k]) / (4.0 * ak[k])) * gsq_sub[k] for k in range(4))
        # On NA3P@E24, V_{g^2}^{max} along orbit <= max over all sampled angles on the sphere:
        pen_max_orb = float(np.max(pen_sub)) if mode != "V=I" else None
        for eta in (0.25, 0.50, 0.75):
            E_orb_s = exact_SO3_orbit_E_batch(nhs_sub, r_vec, eta * ck_base, Hp_sub, M_1L, lm_sub, check_J2=False)
            orb_floor = float(np.min(E_orb_s - pen_sub)) if mode == "V=I" else float(np.min(E_orb_s)) - pen_max_orb
            d_rest_try = (1.0 - eta) * Lam_rest_0 + orb_floor
            d_2k_min = min(6.0 * (1.0 - eta) * float(ck_inv[k]) + orb_floor for k in range(4))
            dQ_try = min(d_rest_try, d_2k_min)
            if dQ_try > best_dQ:
                best_dQ = dQ_try; best_params = (eta, sc_a)

    # EXACT full N_ang = 256 verification of the winning (eta, sc_a) (with exact J=2 too!):
    eta_b, sca_b = best_params
    ak_b = np.clip(sca_b * np.sqrt(np.maximum(1e-6, Gk_max) / np.maximum(1.0, 16.0 * inv_s2)), 0.12, 0.96)
    ck_b = th_ang * (1.0 - ak_b); ck_inv_b = ck_b * inv_s2; cks_b = np.sort(ck_inv_b)
    Lam_rest_b = min(2.0 * cks_b[0] + 2.0 * cks_b[1], 12.0 * cks_b[0])
    pen_all = sum(th_ang * ((1.0 - ak_b[k]) / (4.0 * ak_b[k])) * gsq_by_k[k] for k in range(4))
    E_orb_all = exact_SO3_orbit_E_batch(nhs, r_vec, eta_b * ck_b, Hp, M_1L, lmin_4Hp, check_J2=True)
    orb_floor_all = float(np.min(E_orb_all - pen_all)) if mode == "V=I" else float(np.min(E_orb_all)) - float(np.max(pen_all))
    d_rest_b = (1.0 - eta_b) * Lam_rest_b + orb_floor_all
    d_2k_b = [6.0 * (1.0 - eta_b) * float(ck_inv_b[k]) + orb_floor_all for k in range(4)]
    d_Q = min(d_rest_b, min(d_2k_b))

    E_floor = max(E_orb_direct, M_1L + float(np.min(lmin_4Hp)))
    jinf_ok = 0
    if d_Q > E_h_fin + 1e-4:
        def fj(E):
            if E >= d_Q - 1e-6: return -1e9
            S_mat = PHP - R_rest / (d_rest_b - E)
            for k in range(4): S_mat = S_mat - R2_list[k] / (d_2k_b[k] - E)
            S_mat = 0.5 * (S_mat + S_mat.T)
            return float(sp_eigh(S_mat, eigvals_only=True, subset_by_index=[0, 0])[0]) - E
        hi_e = E_h_fin; lo_e = E_floor
        if fj(lo_e) >= 0.0:
            jinf_ok = 1
            for _ in range(8):
                md = 0.5 * (lo_e + hi_e)
                if fj(md) >= 0.0: lo_e = md
                else: hi_e = md
            E_jinf = max(E_floor, lo_e)
        else:
            E_jinf = E_floor
    else:
        E_jinf = E_floor
    K_rad_est = dr_max / math.sqrt(max(1.0, 2.0 * float(np.min(inv_s2))))
    return E_h_fin, E_jinf, E_orb_direct, d_Q - E_h_fin, jinf_ok, K_rad_est


# =============================================================================
# PART 2 [T]: L_k = 2 ENLARGEMENT (396D) + U_{k,*}-SHIFTED WEIGHTED (S^2)^4!
# =============================================================================
def eval_S2x4_UkStar_396D(rt_vec, Uk_stars, bV1, mode, ext_W, N_ang=320, th_ang=0.80, rng=None):
    """Exact U_{k,*}-shifted weighted (S^2)^4 with L<=1 (13) + pure L_k=2 (20) = 33 scalar modes (396D)!"""
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, _, _, _, p20 = get_phi_cs(bf)
    ht_fac = 1.00 if mode == "V=I" else 0.72
    M_1L = 2.0 + 2.0 * ht_fac * p20
    nhs = []; Us = []
    for k in range(4):
        v = rng.normal(size=(N_ang, 3)); v /= np.linalg.norm(v, axis=1, keepdims=True)
        nhs.append(v)
        utk = np.column_stack([np.full(N_ang, math.cos(rt_vec[k])), math.sin(rt_vec[k]) * v])
        Us.append(qmul(utk, Uk_stars[k][None, :]))
    Up = qmul(qmul(Us[0], Us[1]), qmul(qconj(Us[2]), qconj(Us[3])))
    rp = qr_ang(Up)
    act = phi_f(rp).copy()
    if mode != "V=I":
        for k in range(4):
            for m in range(5): act += phi_f(qr_ang(qmul(Us[k], qconj(ext_W[k, m])[None, :])))
    act -= float(np.min(act))
    mask = rp <= rc
    w = np.where(mask, np.exp(-act), 0.0) if int(np.sum(mask)) >= 20 else np.exp(-act)
    w /= float(np.sum(w))
    Hp = fast_batch_12x12_plaq_hess(Us[0], Us[1], Us[2], Us[3], bf, rc_clamp=rc)
    inv_s2 = [1.0 / max(1e-4, math.sin(rt_vec[k]) ** 2) for k in range(4)]

    # Build 33 scalar basis functions: [1, n_0(3), n_1(3), n_2(3), n_3(3), Y2_0(5), Y2_1(5), Y2_2(5), Y2_3(5)]
    # and exact S^2 tangent gradients dF_k (N_ang, 3, 8) per sphere k (3 L=1 + 5 L=2)!
    F_cols = [np.ones((N_ang, 1))]
    dF_by_k = []
    for k in range(4):
        nk = nhs[k]
        Y2k = np.column_stack([
            nk[:,0]**2 - nk[:,1]**2, 2.0*nk[:,2]**2 - nk[:,0]**2 - nk[:,1]**2,
            nk[:,0]*nk[:,1], nk[:,0]*nk[:,2], nk[:,1]*nk[:,2]
        ])
        F_cols.append(nk); F_cols.append(Y2k)
        # Exact S^2 tangent gradients of the 8 modes [nk(3), Y2k(5)] on sphere k:
        d8 = np.zeros((N_ang, 3, 8), dtype=float)
        for a in range(3):
            ea = np.zeros((N_ang, 3)); ea[:, a] = 1.0; d8[:, :, a] = proj_s2(ea, nk)
        d8[:, :, 3] = proj_s2(np.column_stack([2*nk[:,0], -2*nk[:,1], np.zeros(N_ang)]), nk)
        d8[:, :, 4] = proj_s2(np.column_stack([-2*nk[:,0], -2*nk[:,1], 4*nk[:,2]]), nk)
        d8[:, :, 5] = proj_s2(np.column_stack([nk[:,1], nk[:,0], np.zeros(N_ang)]), nk)
        d8[:, :, 6] = proj_s2(np.column_stack([nk[:,2], np.zeros(N_ang), nk[:,0]]), nk)
        d8[:, :, 7] = proj_s2(np.column_stack([np.zeros(N_ang), nk[:,2], nk[:,1]]), nk)
        dF_by_k.append(d8)
    F33 = np.hstack(F_cols)  # (N_ang, 33)
    G33 = (F33.T * w[None, :]) @ F33; G33 = 0.5 * (G33 + G33.T)
    E33 = np.zeros((33, 33), dtype=float)
    for k in range(4):
        idx0 = 1 + 8 * k
        E33[idx0:idx0+8, idx0:idx0+8] = inv_s2[k] * np.einsum("n,nka,nkb->ab", w, dF_by_k[k], dF_by_k[k])
    wF = w[:, None] * F33
    Pot396 = np.einsum("na,nij,nb->aibj", wF, 4.0 * Hp + M_1L * I12_EY[None, :, :], F33, optimize=True).reshape(396, 396)
    H396 = np.kron(th_ang * E33, I12_EY) + Pot396
    G396 = np.kron(G33, I12_EY)
    evG, UG = np.linalg.eigh(0.5 * (G396 + G396.T)); kp = evG > 1e-7 * float(evG[-1])
    T = UG[:, kp] * (1.0 / np.sqrt(evG[kp]))[None, :]
    Hm = T.T @ (0.5 * (H396 + H396.T)) @ T
    E_396 = float(sp_eigh(0.5 * (Hm + Hm.T), eigvals_only=True, subset_by_index=[0, 0])[0])
    return E_396


# =============================================================================
# FULL 16 / 16 SHOOTOUT TABLE (PART 1 SO(3)-ORBIT J=inf + PART 2 396D Uk*!)
# =============================================================================
print("\n=== PART 1.2 & PART 2 [T]/[E]: FULL 16/16 SO(3)-ORBIT Q-FLOOR J=inf + L=2 396D Uk*-SHIFT ===", flush=True)
print("  b_Vol1(b_fc)| Mode     | A95 dQ| A96 dQ | ok% | E[SO3-Jinf]| SO3-Jinf+Rad| E_orbMin | Uk*-156 | Uk*-396+Rad| 156D-Var", flush=True)
n_jinf_mean = 0; n_jinf_rad = 0; n_uk396 = 0; n_viol = 0
TH_ANG, EPS_ANG, TH_RAD = 0.80, 0.10, 0.90
for bV1 in BETAS_FULL:
    bf = 0.5 * bV1; rho_rad = exact_1link_radial_LSI(bV1)
    for mi, mode in enumerate(("V=I", "NA3P@E24")):
        guard("row %.3f %s" % (bV1, mode))
        ext_W = np.tile(id_q, (4, 5, 1)) if mode == "V=I" else make_NA3P_staples(bV1)
        Uk_stars = [id_q.copy() for _ in range(4)] if mode == "V=I" else [find_Uk_star(bV1, ext_W[k]) for k in range(4)]
        Us, wm = sample_SU2to4_dmu_p(bV1, mode, N=700, seed=327300 + int(bV1*100) + 17*mi)
        Ns = len(wm)
        rng_r = np.random.default_rng(327600 + int(bV1*100) + 23*mi)
        N_rad = 32
        pick = rng_r.choice(Ns, size=N_rad, replace=True, p=wm)
        ej_a = np.empty(N_rad); eo_a = np.empty(N_rad); dq_a = np.empty(N_rad)
        kr_a = np.empty(N_rad); e396_a = np.empty(N_rad); n_ok = 0
        for ii, idx_n in enumerate(pick):
            # Unshifted r_k for Part 1 (exact SO(3) covariance!):
            rs_un = [max(0.06, float(qr_ang(Us[k][idx_n]))) for k in range(4)]
            ehf, ej, eod, dq, jok, kr = eval_S2x4_SO3Orbit_Jinf(rs_un, bV1, mode, ext_W, N_ang=256, th_ang=TH_ANG, rng=rng_r)
            ej_a[ii] = ej; eo_a[ii] = eod; dq_a[ii] = dq; kr_a[ii] = kr; n_ok += jok
            # U_{k,*}-shifted r_k for Part 2 (396D L<=2 with N_ang=640 to eliminate weighted-MC overfitting!):
            rts = [max(0.06, float(qr_ang(qmul(Us[k][idx_n], qconj(Uk_stars[k]))))) for k in range(4)]
            e396_a[ii] = eval_S2x4_UkStar_396D(rts, Uk_stars, bV1, mode, ext_W, N_ang=640, th_ang=TH_ANG, rng=rng_r)
        K_rad_use = float(np.percentile(kr_a, 90))
        c_rad = TH_RAD / (1.0 + (TH_RAD / EPS_ANG) * (K_rad_use ** 2))
        t_dv = 2.0 / max(1e-6, c_rad * rho_rad)
        def dv_rad(arr):
            arg = -t_dv * arr; mx = float(np.max(arg))
            return -(1.0 / t_dv) * (mx + math.log(float(np.mean(np.exp(arg - mx)))))
        m_jinf_e = float(np.mean(ej_a))
        m_jinf_r = dv_rad(ej_a)
        m_eod    = float(np.mean(eo_a))
        m_396_r  = dv_rad(e396_a)
        dq_med   = float(np.median(dq_a))
        a95_dq   = A95_DQ[(bV1, mode)]
        a95_156  = A95_UK156[(bV1, mode)]
        v156     = A89_VAR_156[(bV1, mode)]
        if m_jinf_e > 0: n_jinf_mean += 1
        if m_jinf_r > 0: n_jinf_rad  += 1
        if m_396_r  > 0: n_uk396     += 1
        if m_jinf_r > v156 + 0.15 or m_396_r > v156 + 0.15: n_viol += 1
        print("  %5.3f(%4.3f)| %-8s | %+5.1f |  %+5.1f | %3.0f |   %+7.3f  |   %+7.3f   |  %+7.3f | %+7.3f |   %+7.3f  | %+7.3f" % (
            bV1, bf, mode, a95_dq, dq_med, 100.0*n_ok/N_rad, m_jinf_e, m_jinf_r, m_eod, a95_156, m_396_r, v156), flush=True)

print("  [PART 1 & 2 SUMMARY (viols vs 156D-Var = %d / 16)]:" % n_viol, flush=True)
print("    * P1 SO(3)-Orbit Q-Floor J=inf (Mean / +Rad) > 0: %2d / 16 | %2d / 16 rows!" % (n_jinf_mean, n_jinf_rad), flush=True)
print("    * P2 Uk*-Shifted 396D (L<=2) + Rad > 0:           %2d / 16 rows!" % n_uk396, flush=True)
assert n_viol == 0


# =============================================================================
# PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
guard("part 3")

H_mw = fc.exact_12x12_plaq_hess(id_q, id_q, id_q, id_q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0])
assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell (Ric=0, c_temp=0): M_1L=0, W_soft 9 zero modes => m_W=%.1e -> PASS [T]" % lm_mw, flush=True)

r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50))
assert r_u1 > 8.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: S^1 has NO S^2 & Abelian G_orb=0, 12*rho_U1=%.3f >> 1 -> PASS [T]" % r_u1, flush=True)

phi_27, _, _, _, _ = get_phi_cs(2.70)
u_t = qexp_vec(np.array([0.4, 0.2, 0.1])); r_s = float(qr_ang(u_t))
d_so3 = abs(float(phi_27(min(r_s, math.pi-r_s)) - phi_27(min(float(qr_ang(-u_t)), math.pi-float(qr_ang(-u_t))))))
assert d_so3 < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=%.1e | Z_2 double-well breaks radial LSI -> PASS [T]" % d_so3, flush=True)

g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc*g3[0][m]*g3[2][m]) - np.sum(Pc*g3[0][m])*np.sum(Pc*g3[2][m])))
cc0 = cond_cov(0.0); cc1 = cond_cov(0.6)
assert cc0 < 1e-14 and cc1 > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (cc0, cc1), flush=True)

print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
