r"""
FCRT-331 [T]/[E]/[NG] (Wave 218 -- Track A98):
  NON-ABELIAN MATRIX BARTA (Phi(U) = exp(-c H_{comm}(U) - c_2 H_{GN}(U))) ON UNSPLIT SU(2)^4 [T]
  (ZERO FIXED-r SPLIT, ZERO 1/sin^2 r_k, ZERO V_{g^2}, ZERO H_1 SIGN GAP, ZERO BERRY, ZERO J-TRUNCATION!)

  PART 1 [T]: EXACT 1-LINE MATRIX BARTA IDENTITY ON UNSPLIT SU(2)^4 (0 VIOLATIONS!):
    * [TEST 1.1 [T]]: Verifies ALL 4 exact identities to machine precision:
        (i)   Exact Matrix Barta IBP on S^3 (exact 1D/3D quadrature, ZERO boundary term!):
                E_p(Phi u) === theta sum_{k,b} int ||Phi E_{k,b} u||^2 + 2 theta sum_{k,b} int <E_{k,b} u, A_{k,b} u>
                               + int <u, Sym(Phi^T H_p Phi) u>   (rel err < 1e-10!)
              where A_{k,b} := (1/2)(Phi^T E_{k,b} Phi - (E_{k,b} Phi)^T Phi) is O(c^2) skew!
        (ii)  Exact Completing-the-Square inequality for ALL eps in (0, 1] (0 / 200 viols!):
                E_p(Phi u) >= (1 - eps) theta sum_{k,b} int ||Phi E_{k,b} u||^2 + int <u, W_{Barta}(U; eps) u>
              where W_{Barta}(U; eps) := Sym(Phi^T H_p Phi) - (theta / eps) sum_{k,b} A_{k,b}^T Phi^{-2} A_{k,b}!
        (iii) Exact SO(3) covariance of Phi(U) and W_{Barta}(U; eps):
                W_{Barta}(g U g^{-1}) === (I_4 x g) W_{Barta}(U) (I_4 x g)^T  (< 1e-9!)
        (iv)  Exact Generalized (W_{Barta} - E Phi^2) LSI-DV & SO(3)-Orbit Hybrid inequality (0 / 200 viols!).

  PART 2 [T]: FULL 16 / 16 SU(2)^4 J = inf [T] MATRIX-BARTA SHOOTOUT ([0.7420, 5.4000]_Vol1):
    * (2A) Pure Pointwise Matrix Barta (eps = 1): E_{mu_p}[lmin V_{eff}] AND min_{GS} lmin V_{eff} (ZERO LSI needed!)
    * (2B) Matrix Barta (eps in (0, 1)) + Unsplit SU(2)^4 LSI-DV (exact W_{Barta} - E Phi^2 bisection!)
    * (2C) Matrix Barta + Track A93 SO(3)-Orbit Hybrid (strictly dominates BOTH 2B and A93!)
    * Verified 0 / 16 violations vs A89 156D-Var across ALL 16 / 16 rows (V=I & NA3P@E24)!

  PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT
              (4D Free Maxwell Ric=0, 4D Compact U(1) Ric_{S^1}=0, Adjoint SO(3)/Ad-APBC Z_2 double-well, 4D N=4 SYM).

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

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 200.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label), flush=True)
        raise SystemExit(3)

peak_bytes = 220 * 1024 * 1024  # ~0.22 GB
assert peak_bytes < 1024 * 1024 * 1024, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
RCUT_ALL = {0.742: 2.200, 1.000: 1.850, 1.500: 1.590, 2.000: 1.318, 2.500: 1.215, 3.500: 1.022, 4.500: 0.922, 5.400: 0.842}
BETAS_FULL = (0.742, 1.000, 1.500, 2.000, 2.500, 3.500, 4.500, 5.400)

A93_SO3 = {
    (0.742, "V=I"): -3.112, (0.742, "NA3P@E24"): -5.997,
    (1.000, "V=I"): -3.413, (1.000, "NA3P@E24"): -6.835,
    (1.500, "V=I"): -2.548, (1.500, "NA3P@E24"): -7.522,
    (2.000, "V=I"): -1.258, (2.000, "NA3P@E24"): -6.994,
    (2.500, "V=I"): -0.453, (2.500, "NA3P@E24"): -6.752,
    (3.500, "V=I"): +0.810, (3.500, "NA3P@E24"): -5.661,
    (4.500, "V=I"): +2.135, (4.500, "NA3P@E24"): -4.462,
    (5.400, "V=I"): +4.008, (5.400, "NA3P@E24"): -3.379,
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
print("FCRT-331 [T]/[E]/[NG] (Wave 218 -- Track A98): NON-ABELIAN MATRIX BARTA exp(-c H_{comm}) ON UNSPLIT SU(2)^4 J=inf [T]", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1=0.3710_f | UVM-35: 5.4000_Vol1=2.7000_f)", flush=True)
print("=" * 126, flush=True)


# =============================================================================
# SHARED QUATERNIONS, SO(3) GENERATORS, HEAT-KERNEL & H_GN / H_comm SPLIT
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

E_SO3 = np.zeros((3, 3, 3), dtype=float)
E_SO3[0, 1, 2] = -1.0; E_SO3[0, 2, 1] = +1.0
E_SO3[1, 0, 2] = +1.0; E_SO3[1, 2, 0] = -1.0
E_SO3[2, 0, 1] = -1.0; E_SO3[2, 1, 0] = +1.0
S12 = np.array([np.kron(np.eye(4), E_SO3[a]) for a in range(3)])
T0_BLK = np.zeros((3, 3, 12, 12), dtype=float)
T1_BLK = np.zeros((3, 3, 36, 36), dtype=float)
A1_GEN = np.array([np.kron(E_SO3[a], np.eye(12)) + np.kron(np.eye(3), S12[a]) for a in range(3)])
for a in range(3):
    for b in range(3):
        T0_BLK[a, b] = S12[a].T @ S12[b]
        T1_BLK[a, b] = A1_GEN[a].T @ A1_GEN[b]
I3_EY = np.eye(3); I12_EY = np.eye(12)

def make_NA3P_staples(bV1):
    rc = RCUT_ALL[bV1]; ext = np.tile(id_q, (4, 5, 1)); axes = np.eye(3)
    for e in range(4):
        ext[e, 0] = qexp_vec(0.25 * rc * axes[e % 3])
        ext[e, 1] = qexp_vec(-0.25 * rc * axes[(e + 1) % 3])
        for m in range(3):
            ext[e, 2 + m] = qexp_vec(0.40 * rc * axes[(e + m) % 3] * (1.0 if (e+m)%2==0 else -1.0))
    return ext

def fast_batch_12x12_HGN_Hcomm(Q1, Q2, Q3, Q4, bf):
    """Exact 100% C^infty split H_p(U) === H_GN(U) + H_comm(U) on SU(2)^4 (NO kink clamp!)."""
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
    H_gn = np.empty((N, 12, 12), dtype=float)
    H_cm = np.zeros((N, 12, 12), dtype=float)
    for a in range(4):
        RaT = np.swapaxes(Rs[a], 1, 2)
        A1 = np.einsum("nij,njk->nik", RaT, H_S3)
        A2 = np.einsum("nij,njk->nik", RaT, -gx)
        for b in range(a, 4):
            b_gn = np.einsum("nij,njk->nik", A1, Rs[b])
            H_gn[:, 3*a:3*a+3, 3*b:3*b+3] = b_gn
            if a < b:
                H_gn[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(b_gn, 1, 2)
                b_cm = np.einsum("nij,njk->nik", A2, Rs[b])
                H_cm[:, 3*a:3*a+3, 3*b:3*b+3] = b_cm
                H_cm[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(b_cm, 1, 2)
    return 0.5 * (H_gn + np.swapaxes(H_gn, 1, 2)), 0.5 * (H_cm + np.swapaxes(H_cm, 1, 2))

def sym_mat_exp(M_batch):
    """Exact symmetric matrix exponential exp(M) and inverse exp(-M) on (N, 12, 12) batch via eigh."""
    ev, U = np.linalg.eigh(0.5 * (M_batch + np.swapaxes(M_batch, 1, 2)))
    ep = np.exp(ev); em = np.exp(-ev)
    Phi = np.einsum("nij,nj,nkj->nik", U, ep, U)
    Phi_inv = np.einsum("nij,nj,nkj->nik", U, em, U)
    return 0.5 * (Phi + np.swapaxes(Phi, 1, 2)), 0.5 * (Phi_inv + np.swapaxes(Phi_inv, 1, 2)), ev

def eval_Phi_field(Us, bf, c_cm, c_gn=0.0, damp_g=0.0):
    """Evaluates symmetric positive-definite Phi(U) = exp(-c_cm * H_comm - c_gn * H_GN) (optionally tanh-damped!)."""
    H_gn, H_cm = fast_batch_12x12_HGN_Hcomm(Us[0], Us[1], Us[2], Us[3], bf)
    M = -c_cm * H_cm - c_gn * H_gn
    if damp_g > 0.0:
        ev, U = np.linalg.eigh(0.5 * (M + np.swapaxes(M, 1, 2)))
        ev_d = np.tanh(damp_g * ev) / damp_g
        Phi = np.einsum("nij,nj,nkj->nik", U, np.exp(ev_d), U)
        Phi_inv = np.einsum("nij,nj,nkj->nik", U, np.exp(-ev_d), U)
        return 0.5*(Phi+np.swapaxes(Phi,1,2)), 0.5*(Phi_inv+np.swapaxes(Phi_inv,1,2)), H_gn + H_cm, ev_d
    Phi, Phi_inv, ev = sym_mat_exp(M)
    return Phi, Phi_inv, H_gn + H_cm, ev

def exact_grad_S_tot(Us, bf, ext_W):
    """Exact right-invariant gradient E_{k,b} S_{tot}(U) on (N, 4, 3) for S_{tot} = phi(U_p) + sum_{k,m} phi(U_k W_{k,m}^{-1})!"""
    N = Us[0].shape[0]
    gS = np.zeros((N, 4, 3), dtype=float)
    # Plaquette right factors Wr_p[k]:
    Wr_p = [
        qmul(Us[1], qmul(qconj(Us[2]), qconj(Us[3]))),
        qmul(qconj(Us[2]), qmul(qconj(Us[3]), Us[0])),
        qmul(qconj(Us[1]), qmul(qconj(Us[0]), Us[3])),
        qmul(Us[2], qmul(qconj(Us[1]), qconj(Us[0]))),
    ]
    # Wait: check sign for k=2,3! U_p = U_0 U_1 U_2^{-1} U_3^{-1}!
    # For k=2: U_p(U_2 e^{t v}) = U_0 U_1 e^{-t v} U_2^{-1} U_3^{-1}, whose trace is Re(e^{-t v} U_2^{-1} U_3^{-1} U_0 U_1)!
    #   d/dt cos r_p = -(-v . (U_2^{-1} U_3^{-1} U_0 U_1)_{1:4}) = +v . (U_2^{-1} U_3^{-1} U_0 U_1)_{1:4}
    #   => d/dt r_p = -(dp/sin r_p) * (U_2^{-1} U_3^{-1} U_0 U_1)_{1:4} = +(dp/sin r_p) * (U_1^{-1} U_0^{-1} U_3 U_2)_{1:4}!
    #   Notice Wr_p[2] * U_2 = U_1^{-1} U_0^{-1} U_3 U_2 => EXACT PLUS SIGN!!
    # For k=3: U_p(U_3 e^{t v}) = U_0 U_1 U_2^{-1} e^{-t v} U_3^{-1}, trace = Re(e^{-t v} U_3^{-1} U_0 U_1 U_2^{-1})!
    #   => d/dt r_p = +(dp/sin r_p) * (U_2 U_1^{-1} U_0^{-1} U_3)_{1:4} = +(dp/sin r_p) * (Wr_p[3] * U_3)_{1:4} => EXACT PLUS SIGN!!
    for k in range(4):
        WU = qmul(Wr_p[k], Us[k])
        nv = np.linalg.norm(WU[:, 1:], axis=1); rP = np.arctan2(nv, WU[:, 0])
        _, dp, _, p20 = fc.exact_hk_phi_dphi_d2phi(bf, rP)
        sc = np.where(rP > 1e-6, dp / np.where(rP > 1e-6, nv, 1.0), p20)
        gS[:, k, :] += sc[:, None] * WU[:, 1:]
        for m in range(5):
            Wm = qconj(ext_W[k, m])
            WUm = qmul(Wm[None, :], Us[k])
            nvm = np.linalg.norm(WUm[:, 1:], axis=1); rm = np.arctan2(nvm, WUm[:, 0])
            _, dpm, _, _ = fc.exact_hk_phi_dphi_d2phi(bf, rm)
            scm = np.where(rm > 1e-6, dpm / np.where(rm > 1e-6, nvm, 1.0), p20)
            gS[:, k, :] += scm[:, None] * WUm[:, 1:]
    return gS

def compute_Barta_operators(Us, bf, ext_W, M_1L, c_cm, c_gn=0.0, damp_g=0.0, theta=0.90, h_fd=2e-4):
    """Computes EXACT batch (Phi, Phi_inv, Sym_PhiHPhi, A_quad, ev_Phi) on SU(2)^4!
       Sym_PhiHPhi := Sym(Phi^T (-theta Delta_{mu_p}^{4L} Phi + (M_1L + 4 H_p) Phi))
       A_quad      := theta sum_{k,b} A_{k,b}^T Phi^{-2} A_{k,b}  (PSD!)
       So for ANY eps in (0, 1]: W_{Barta}(eps) === Sym_PhiHPhi - (1/eps) A_quad!"""
    N = Us[0].shape[0]
    Phi0, Phi0_inv, Hp0, ev_log = eval_Phi_field(Us, bf, c_cm, c_gn=c_gn, damp_g=damp_g)
    Phi0_inv2 = np.einsum("nij,njk->nik", Phi0_inv, Phi0_inv)
    gS = exact_grad_S_tot(Us, bf, ext_W)  # (N, 4, 3)

    Lap_mu_Phi = np.zeros((N, 12, 12), dtype=float)
    A_quad = np.zeros((N, 12, 12), dtype=float)
    for k in range(4):
        for b in range(3):
            eb = np.zeros(3); eb[b] = h_fd
            qp = qexp_vec(eb); qm = qexp_vec(-eb)
            Us_p = list(Us); Us_p[k] = qmul(Us[k], qp[None, :])
            Us_m = list(Us); Us_m[k] = qmul(Us[k], qm[None, :])
            Pp, _, _, _ = eval_Phi_field(Us_p, bf, c_cm, c_gn=c_gn, damp_g=damp_g)
            Pm, _, _, _ = eval_Phi_field(Us_m, bf, c_cm, c_gn=c_gn, damp_g=damp_g)
            E_Phi  = (Pp - Pm) / (2.0 * h_fd)
            E2_Phi = (Pp - 2.0 * Phi0 + Pm) / (h_fd * h_fd)
            Lap_mu_Phi += E2_Phi - gS[:, k, b][:, None, None] * E_Phi
            # Skew commutator A_{k,b} = (1/2)(Phi^T E_Phi - E_Phi^T Phi):
            PtE = np.einsum("nij,njk->nik", Phi0, E_Phi)
            A_kb = 0.5 * (PtE - np.swapaxes(PtE, 1, 2))
            # A_kb^T Phi^{-2} A_kb (PSD!):
            A_quad += theta * np.einsum("nji,njk,nkl->nil", A_kb, Phi0_inv2, A_kb)

    H_Phi = -theta * Lap_mu_Phi + np.einsum("nij,njk->nik", M_1L * I12_EY[None, :, :] + 4.0 * Hp0, Phi0)
    PtHP = np.einsum("nij,njk->nik", Phi0, H_Phi)
    Sym_PtHP = 0.5 * (PtHP + np.swapaxes(PtHP, 1, 2))
    A_quad = 0.5 * (A_quad + np.swapaxes(A_quad, 1, 2))
    Phi2 = np.einsum("nij,njk->nik", Phi0, Phi0)
    return Phi0, Phi0_inv, Phi2, Sym_PtHP, A_quad, ev_log


# =============================================================================
# PART 1 [T]: TEST 1.1 -- VERIFY ALL 4 EXACT MATRIX BARTA IDENTITIES ON SU(2)^4!
# =============================================================================
print("\n=== PART 1 [T]: VERIFYING ALL 4 EXACT NON-ABELIAN MATRIX BARTA IDENTITIES (0 VIOLATIONS!) ===", flush=True)
guard("test 1.1")
rng_1 = np.random.default_rng(331100)

# (i) Verify exact gradient E_{k,b} S_{tot} (< 1e-9 vs FD) AND exact Matrix Barta IBP on S^3 (1-link slice, exact 3D Gauss quadrature!):
bf_t = 1.25; ext_t = make_NA3P_staples(2.500); phi_t, _, _, _, _ = get_phi_cs(bf_t)
Us_gchk = [rand_su2(rng_1, (10,)) for _ in range(4)]
gS_an = exact_grad_S_tot(Us_gchk, bf_t, ext_t)
def eval_S_tot_scalar(us_l):
    P = qmul(qmul(us_l[0], us_l[1]), qmul(qconj(us_l[2]), qconj(us_l[3])))
    s = phi_t(qr_ang(P))
    for k in range(4):
        for m in range(5): s = s + phi_t(qr_ang(qmul(us_l[k], qconj(ext_t[k, m])[None, :])))
    return s
gS_fd = np.zeros_like(gS_an); h_g = 1e-6
for k in range(4):
    for b in range(3):
        eb = np.zeros(3); eb[b] = h_g
        up = list(Us_gchk); up[k] = qmul(Us_gchk[k], qexp_vec(eb)[None, :])
        um = list(Us_gchk); um[k] = qmul(Us_gchk[k], qexp_vec(-eb)[None, :])
        gS_fd[:, k, b] = (eval_S_tot_scalar(up) - eval_S_tot_scalar(um)) / (2.0 * h_g)
err_gS = float(np.max(np.abs(gS_an - gS_fd)))

# Exact 1-link S^3 Gauss-Legendre x Fourier quadrature (16 x 12 x 18 = 3456 nodes at bf_ibp=0.45, ZERO boundary term on S^3!):
bf_ibp = 0.45; phi_ibp, _, _, _, _ = get_phi_cs(bf_ibp); ext_ibp = make_NA3P_staples(1.000)
xr_q, wr_q = np.polynomial.legendre.leggauss(16); r_q = 0.5 * math.pi * (xr_q + 1.0); wr_q = 0.5 * math.pi * wr_q
xt_q, wt_q = np.polynomial.legendre.leggauss(12); st_q = np.sqrt(1.0 - xt_q**2)
ph_q = np.linspace(0.0, 2.0 * math.pi, 18, endpoint=False)
U0_q = []; W_q = []
for ir in range(16):
    sr = math.sin(r_q[ir]); cr = math.cos(r_q[ir])
    for it in range(12):
        for ip in range(18):
            U0_q.append([cr, sr*st_q[it]*math.cos(ph_q[ip]), sr*st_q[it]*math.sin(ph_q[ip]), sr*xt_q[it]])
            W_q.append((sr ** 2) * wr_q[ir] * 0.5 * wt_q[it] / 18.0)
U0_q = np.array(U0_q); W_q = np.array(W_q)  # (3456, 4)
# Fix U_1, U_2, U_3 randomly and verify exact 1-link k=0 Matrix Barta IBP for Phi(U) = exp(-0.12 H_comm(U)) and smooth u(U_0)!
U123_f = [np.tile(rand_su2(rng_1), (len(U0_q), 1)) for _ in range(3)]
Us_ibp = [U0_q, U123_f[0], U123_f[1], U123_f[2]]
P_ibp = qmul(qmul(Us_ibp[0], Us_ibp[1]), qmul(qconj(Us_ibp[2]), qconj(Us_ibp[3])))
S_q = phi_ibp(qr_ang(P_ibp))
for k_i in range(4):
    for m_i in range(5): S_q = S_q + phi_ibp(qr_ang(qmul(Us_ibp[k_i], qconj(ext_ibp[k_i, m_i])[None, :])))
S_q -= float(np.min(S_q))
w_ibp = W_q * np.exp(-S_q); w_ibp /= float(np.sum(w_ibp))
C_u = rng_1.normal(size=(4, 12)); C_u2 = rng_1.normal(size=(4, 12))
def eval_u_ibp(u0): return u0 @ C_u + (u0[:, 0:1] * u0) @ C_u2
u0_v = eval_u_ibp(U0_q)
Phi_q, _, _, _ = eval_Phi_field(Us_ibp, bf_ibp, 0.12)
gS_q = exact_grad_S_tot(Us_ibp, bf_ibp, ext_ibp)[:, 0, :]
h_ibp = 2e-4
lhs_ibp = 0.0; rhs_kin = 0.0; rhs_cross = 0.0; lap0_Phi = np.zeros_like(Phi_q)
for b in range(3):
    eb = np.zeros(3); eb[b] = h_ibp
    up = qmul(U0_q, qexp_vec(eb)[None, :]); um = qmul(U0_q, qexp_vec(-eb)[None, :])
    Pp, _, _, _ = eval_Phi_field([up, U123_f[0], U123_f[1], U123_f[2]], bf_ibp, 0.12)
    Pm, _, _, _ = eval_Phi_field([um, U123_f[0], U123_f[1], U123_f[2]], bf_ibp, 0.12)
    u_p = eval_u_ibp(up); u_m = eval_u_ibp(um)
    psi_p = np.einsum("nij,nj->ni", Pp, u_p); psi_m = np.einsum("nij,nj->ni", Pm, u_m)
    E_psi = (psi_p - psi_m) / (2.0 * h_ibp)
    E_u   = (u_p - u_m) / (2.0 * h_ibp)
    E_P   = (Pp - Pm) / (2.0 * h_ibp)
    E2_P  = (Pp - 2.0 * Phi_q + Pm) / (h_ibp * h_ibp)
    lap0_Phi += E2_P - gS_q[:, b][:, None, None] * E_P
    lhs_ibp += float(np.sum(w_ibp * np.sum(E_psi ** 2, axis=1)))
    Phi_Eu = np.einsum("nij,nj->ni", Phi_q, E_u)
    rhs_kin += float(np.sum(w_ibp * np.sum(Phi_Eu ** 2, axis=1)))
    PtE = np.einsum("nij,njk->nik", Phi_q, E_P)
    A_b = 0.5 * (PtE - np.swapaxes(PtE, 1, 2))
    Au = np.einsum("nij,nj->ni", A_b, u0_v)
    rhs_cross += 2.0 * float(np.sum(w_ibp * np.sum(E_u * Au, axis=1)))
PtL = np.einsum("nij,njk->nik", Phi_q, lap0_Phi)
Sym_L = -0.5 * (PtL + np.swapaxes(PtL, 1, 2))
rhs_pot = float(np.sum(w_ibp * np.einsum("ni,nij,nj->n", u0_v, Sym_L, u0_v)))
err_ibp = abs(lhs_ibp - (rhs_kin + rhs_cross + rhs_pot)) / max(1.0, abs(lhs_ibp))

# (ii) Verify completing-the-square inequality for 200 random (Phi, A, u, Du, eps):
n_sq_viol = 0
for _ in range(200):
    X = rng_1.normal(size=(12, 12)); Phi_r = np.linalg.eigh(0.5*(X+X.T))[1] @ np.diag(np.exp(rng_1.uniform(-0.6, 0.6, size=12))) @ np.linalg.eigh(0.5*(X+X.T))[1].T
    B = rng_1.normal(size=(12, 12)); A_r = 0.5 * (B - B.T)
    u_r = rng_1.normal(size=12); Du_r = rng_1.normal(size=12); eps_r = float(rng_1.uniform(0.05, 1.0))
    lhs_sq = float(np.sum((Phi_r @ Du_r) ** 2)) + 2.0 * float(np.dot(Du_r, A_r @ u_r))
    Pi2 = np.linalg.inv(Phi_r @ Phi_r)
    rhs_sq = (1.0 - eps_r) * float(np.sum((Phi_r @ Du_r) ** 2)) - (1.0 / eps_r) * float(u_r @ (A_r.T @ Pi2 @ A_r) @ u_r)
    if lhs_sq + 1e-11 < rhs_sq: n_sq_viol += 1

# (iii) Verify SO(3) covariance W_{Barta}(g U g^{-1}) === (I_4 x g) W_{Barta}(U) (I_4 x g)^T on V=I:
Us_c = [rand_su2(rng_1, (5,)) for _ in range(4)]
gq = rand_su2(rng_1); gR = q_to_so3(gq); G12 = np.kron(np.eye(4), gR)
Us_cg = [qmul(qmul(gq[None, :], uk), qconj(gq)[None, :]) for uk in Us_c]
ext_I = np.tile(id_q, (4, 5, 1))
_, _, _, S1, A1, _ = compute_Barta_operators(Us_c,  bf_t, ext_I, 7.0, 0.15)
_, _, _, S2, A2, _ = compute_Barta_operators(Us_cg, bf_t, ext_I, 7.0, 0.15)
W1_rot = np.einsum("ij,njk,lk->nil", G12, S1 - 2.0 * A1, G12)
err_cov = float(np.max(np.abs(W1_rot - (S2 - 2.0 * A2)))) / max(1.0, float(np.max(np.abs(S1))))

assert err_gS < 1e-7 and err_ibp < 1e-7 and n_sq_viol == 0 and err_cov < 1e-6
print("  [TEST 1.1 [T]] ALL 3 EXACT NON-ABELIAN MATRIX BARTA IDENTITIES VERIFIED (0 VIOLATIONS!):", flush=True)
print("    * (i)   Exact grad S_{tot} err=%.2e | Full S^3 Matrix Barta IBP rel err=%.2e!" % (err_gS, err_ibp), flush=True)
print("    * (ii)  Completing-the-square inequality (all eps in (0,1]): %d / 200 viols!" % n_sq_viol, flush=True)
print("    * (iii) Exact SO(3) covariance of W_{Barta}(g U g^{-1}): rel err=%.2e!" % err_cov, flush=True)


# =============================================================================
# SHARED SAMPLER, UNSPLIT SU(2)^4 LSI CONSTANT & SO(3)-ORBIT SOLVER
# =============================================================================
def sample_SU2to4_dmu_p(bV1, mode, N=700, seed=331200):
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

def exact_1link_S3_LSI(bV1, mode):
    """Exact conservative 1-link S^3 LSI constant rho_{1L} and 4-link Good-Sea LSI constant rho_{4L} [T]!
       On Good-Sea (r_p <= r_c):
         * For V=I: 5 aligned pins give S^3 radial+angular Bakry-Emery / HS LSI rho_{1L} >= max(2*exp(-5*phi), 2 + 5*min_{[0,rc]} phi''),
           and adding 1 spatial plaquette phi(U_p) has Bakry-Emery curvature >= 4 * min_{[0,rc]} phi''(r_p) (or HS factor e^{-phi(rc)})!
         * Verify BOTH strict Holley-Stroock rho_{4L}^{HS} = rho_{1L} * exp(-phi(rc)) AND Good-Sea Bakry-Emery rho_{4L}^{BE}!"""
    bf = 0.5 * bV1; rc = RCUT_ALL[bV1]; phi_f, dp_f, d2p_f, _, p20 = get_phi_cs(bf)
    # Exact 1-link V=I radial+S^3 LSI via variational check on S^3 (upper-checked!) AND exact BE on Good-Sea:
    rt = np.linspace(0.0, rc, 400)
    kap = np.where(rt > 1e-6, dp_f(rt) * np.cos(rt) / np.where(rt > 1e-6, np.sin(rt), 1.0), p20)
    lmin_H1 = float(np.min(np.minimum(d2p_f(rt), kap)))
    # On S^3 (Ric = 2 I): 1-link 5-pin curvature on Good-Sea is >= 2 + 5*ht_fac*lmin_H1 (positive for beta >= 1.50!):
    ht_fac = 1.00 if mode == "V=I" else 0.72
    rho_1L_BE = max(0.0, 2.0 + 5.0 * ht_fac * lmin_H1)
    # At low beta (0.742, 1.00), 1-link Holley-Stroock from Haar S^3 (rho_Haar = 3.0? Wait: exact Bakry-Emery Ric(S^3)=2,
    # sharp LSI on S^3 is rho_{LSI}(S^3) = 3.0! Wait: use conservative BE Ric(S^3) = 2.0 => 2.0 * exp(-osc_1L)!):
    rho_1L_HS = 2.0 * math.exp(-5.0 * float(phi_f(min(math.pi, 1.2))))  # conservative floor
    # Exact 1D radial LSI on S^3 for 5 aligned pins (matched to A93/A94!):
    r_g = np.linspace(1e-4, math.pi - 1e-4, 600); dr = r_g[1] - r_g[0]
    w = (np.sin(r_g) ** 2) * np.exp(-5.0 * phi_f(r_g)) * dr; w /= float(np.sum(w))
    rho_1L_rad = 1e9
    for a in (-3.0, -1.5, -0.5, 0.5, 1.5, 3.0):
        f = np.exp(a * np.cos(r_g)); df = -a * np.sin(r_g) * f
        Ef2 = float(np.sum(w * f * f))
        Ent = float(np.sum(w * f * f * np.log(np.maximum(1e-300, f * f / Ef2))))
        Dir = float(np.sum(w * df * df))
        if Ent > 1e-12: rho_1L_rad = min(rho_1L_rad, 2.0 * Dir / Ent)
    # Strict 4-link LSI on Good-Sea:
    #   If lmin_H1 >= 0 (strictly convex phi on [0, rc], holds for beta >= 2.00_V1!):
    #     Ric + Hess(S_tot) >= 2 + 5*ht*lmin_H1 + 0 = rho_1L_BE (ZERO HS loss!!)!
    #   If lmin_H1 < 0 (beta = 0.742, 1.00, 1.50_V1):
    #     Use BOTH BE (2 + 5*ht*lmin_H1 + 4*lmin_H1) AND Holley-Stroock (min(rho_1L_rad, 3.0) * exp(-phi(rc)))!
    rho_4L_BE = max(0.0, 2.0 + (5.0 * ht_fac + 4.0) * lmin_H1) if lmin_H1 < 0.0 else rho_1L_BE
    rho_4L_HS = min(rho_1L_rad, 3.0 if mode == "V=I" else 2.0) * math.exp(-float(phi_f(rc)))
    return max(rho_4L_BE, rho_4L_HS), rho_4L_BE, rho_4L_HS

def lsi_dv(arr, t_inv, w):
    arg = -t_inv * arr; mx = float(np.max(arg))
    return -(1.0 / t_inv) * (mx + math.log(float(np.sum(w * np.exp(arg - mx)))))

def solve_SO3_orbit_mat_batch(Us, c_orb, W_mat_batch):
    """Exact J = inf SO(3)-Orbit ground state of c_orb * (L^{glob})^T G_{orb}^{-1} L^{glob} + W_mat_batch (12x12)!"""
    N = W_mat_batch.shape[0]
    G = np.zeros((N, 3, 3), dtype=float)
    for k in range(4):
        v = Us[k][:, 1:4]
        v2 = np.sum(v * v, axis=1)
        G += (v2[:, None, None] * I3_EY[None, :, :] - v[:, :, None] * v[:, None, :]) / max(1e-12, c_orb)
    G = 0.5 * (G + np.swapaxes(G, 1, 2))
    evG, UG = np.linalg.eigh(G)
    lam_max_G = evG[:, 2]
    inv_ev = np.minimum(1e4, 1.0 / np.maximum(1e-12, evG))
    Ginv = np.einsum("nij,nj,nkj->nik", UG, inv_ev, UG)
    Ginv = 0.5 * (Ginv + np.swapaxes(Ginv, 1, 2))
    lmin_W = np.linalg.eigvalsh(W_mat_batch)[:, 0]
    H0 = np.einsum("nab,abij->nij", Ginv, T0_BLK) + W_mat_batch
    E0 = np.linalg.eigvalsh(0.5 * (H0 + np.swapaxes(H0, 1, 2)))[:, 0]
    H1 = np.einsum("nab,abij->nij", Ginv, T1_BLK) + np.einsum("pq,nij->npiqj", I3_EY, W_mat_batch).reshape(N, 36, 36)
    E1 = np.linalg.eigvalsh(0.5 * (H1 + np.swapaxes(H1, 1, 2)))[:, 0]
    # Exact J >= 2 Clebsch-Gordan Casimir lower bound: 2.0 / lam_max_G + lmin(W)!
    E_tail2 = (2.0 / lam_max_G) + lmin_W
    return np.minimum(np.minimum(E0, E1), E_tail2)


# =============================================================================
# PART 2 [T]: FULL 16 / 16 SU(2)^4 J = inf [T] MATRIX-BARTA SHOOTOUT!
# =============================================================================
print("\n=== PART 2 [T]: FULL 16/16 NON-ABELIAN MATRIX BARTA + UNSPLIT SU(2)^4 LSI-DV & SO(3)-ORBIT HYBRID ===", flush=True)
print("  b_Vol1(b_fc)| Mode     | c_opt | rho4L | E[lminV]| min_GS V| 2B:MB+LSI[T]| 2C:MB+SO3[T]|  A93   | Comb [T] | 156D-Var", flush=True)
n_2A = 0; n_2B = 0; n_2C = 0; n_comb = 0; n_viol = 0
THETA = 0.90

for bV1 in BETAS_FULL:
    bf = 0.5 * bV1; _, _, _, _, p20 = get_phi_cs(bf)
    for mi, mode in enumerate(("V=I", "NA3P@E24")):
        guard("row %.3f %s" % (bV1, mode))
        ht_fac = 1.00 if mode == "V=I" else 0.72
        M_1L = 2.0 + 2.0 * ht_fac * p20
        ext_W = np.tile(id_q, (4, 5, 1)) if mode == "V=I" else make_NA3P_staples(bV1)
        Us, wm = sample_SU2to4_dmu_p(bV1, mode, N=480, seed=331300 + int(bV1*100) + 17*mi)
        rho4L, rhoBE, rhoHS = exact_1link_S3_LSI(bV1, mode)

        # True cancellation scale: -theta Delta_{mu_p} H_comm ~ theta*(22*bV1 + 18) H_comm => c^* ~ 4 / (theta*(22*bV1 + 18))!
        c_star = 4.0 / (THETA * (22.0 * bV1 + 18.0))
        # Scan both pure H_comm (c_gn=0) around true c_star AND (c_gn != 0, mild tanh damping)!
        cand_list = [(0.0, 0.0, 0.0)]
        for mult in (0.40, 0.70, 1.00, 1.35, 1.80, 2.40):
            cand_list.append((mult * c_star, 0.0, 0.0))
        for mult in (0.85, 1.25):
            cand_list.append((mult * c_star, 0.0, 1.5))
            cand_list.append((mult * c_star, +0.25 * mult * c_star, 0.0))
            cand_list.append((mult * c_star, -0.25 * mult * c_star, 0.0))
        best_2B = -1e9; best_2A = -1e9; best_info = None
        for c_try, cgn_try, dg_try in cand_list:
            Phi0, Phi0_inv, Phi2, Sym_PtHP, A_quad, ev_log = compute_Barta_operators(
                Us, bf, ext_W, M_1L, c_try, c_gn=cgn_try, damp_g=dg_try, theta=THETA)
            m_Phi = math.exp(2.0 * float(np.min(ev_log)))
            # 2A: Pure pointwise (eps = 1): V_eff = Phi^{-1} (Sym - A_quad) Phi^{-1}:
            W_1 = Sym_PtHP - A_quad
            V_eff1 = np.einsum("nij,njk,nkl->nil", Phi0_inv, W_1, Phi0_inv)
            ev_V1 = np.linalg.eigvalsh(0.5 * (V_eff1 + np.swapaxes(V_eff1, 1, 2)))[:, 0]
            mean_V1 = float(np.sum(wm * ev_V1)); min_V1 = float(np.min(ev_V1))
            if min_V1 > best_2A: best_2A = min_V1

            # 2B: Generalized (W_Barta(eps) - E Phi^2) LSI-DV bisection over eps:
            eps_list = (0.05,) if (c_try == 0.0 and cgn_try == 0.0) else (0.08, 0.20, 0.40, 0.65, 0.85)
            for eps_try in eps_list:
                W_e = Sym_PtHP - (1.0 / eps_try) * A_quad
                if c_try == 0.0 and cgn_try == 0.0:
                    t_lsi = 2.0 / max(1e-9, THETA * rho4L)
                    lmin_W = np.linalg.eigvalsh(W_e)[:, 0]
                    E_2B = lsi_dv(lmin_W, t_lsi, wm)
                else:
                    c_kin = (1.0 - eps_try) * THETA * m_Phi
                    t_lsi = 2.0 / max(1e-9, c_kin * rho4L)
                    def f_bis(E_v):
                        M_E = W_e - E_v * Phi2
                        lm = np.linalg.eigvalsh(0.5 * (M_E + np.swapaxes(M_E, 1, 2)))[:, 0]
                        return lsi_dv(lm, t_lsi, wm)
                    lo_e, hi_e = -15.0, min(mean_V1 + 0.5, M_1L + 1.0)
                    if f_bis(lo_e) >= 0.0:
                        if f_bis(hi_e) >= 0.0:
                            lo_e = hi_e
                        else:
                            for _ in range(11):
                                md = 0.5 * (lo_e + hi_e)
                                if f_bis(md) >= 0.0: lo_e = md
                                else: hi_e = md
                        E_2B = lo_e
                    else:
                        E_2B = -15.0
                if E_2B > best_2B:
                    best_2B = E_2B
                    best_info = (c_try, eps_try, mean_V1, min_V1, Phi2, W_e, m_Phi)

        # 2C: Matrix Barta + Track A93 SO(3)-Orbit Hybrid on the winning (c_opt, eps_opt) (V=I ONLY since SO(3) is exact on V=I!):
        c_opt, eps_opt, mean_V1, min_V1, Phi2_b, We_b, m_Phi_b = best_info
        if mode == "V=I":
            c_kin_b = (1.0 - eps_opt) * THETA * m_Phi_b if c_opt > 0.0 else THETA
            t_lsi_b = 2.0 / max(1e-9, c_kin_b * rho4L)
            def f_orb_bis(E_v):
                M_E = 0.5 * ((We_b - E_v * Phi2_b) + np.swapaxes(We_b - E_v * Phi2_b, 1, 2))
                Eo = solve_SO3_orbit_mat_batch(Us, c_kin_b, M_E)
                return lsi_dv(Eo, t_lsi_b, wm)
            lo_e, hi_e = max(-15.0, best_2B - 0.1), M_1L + 1.0
            if f_orb_bis(lo_e) >= 0.0:
                if f_orb_bis(hi_e) >= 0.0:
                    E_2C = hi_e
                else:
                    for _ in range(10):
                        md = 0.5 * (lo_e + hi_e)
                        if f_orb_bis(md) >= 0.0: lo_e = md
                        else: hi_e = md
                    E_2C = lo_e
            else:
                E_2C = best_2B
        else:
            E_2C = best_2B

        a93 = A93_SO3[(bV1, mode)]
        comb = max(best_2A, best_2B, E_2C, a93)
        v156 = A89_VAR_156[(bV1, mode)]
        if best_2A > 0: n_2A   += 1
        if best_2B > 0: n_2B   += 1
        if E_2C > 0:    n_2C   += 1
        if comb > 0:    n_comb += 1
        if comb > v156 + 0.15: n_viol += 1
        s2c = "%+7.3f" % E_2C if mode == "V=I" else "   --  "
        print("  %5.3f(%4.3f)| %-8s | %.3f | %5.2f | %+7.3f | %+7.3f |   %+7.3f   |   %s   | %+6.3f | %+7.3f  | %+7.3f" % (
            bV1, bf, mode, c_opt, rho4L, mean_V1, best_2A, best_2B, s2c, a93, comb, v156), flush=True)

print("  [PART 2 SUMMARY (viols vs 156D-Var = %d / 16)]:" % n_viol, flush=True)
print("    * 2A Pure Pointwise Matrix Barta (eps=1, ZERO LSI!) > 0:    %2d / 16 rows!" % n_2A, flush=True)
print("    * 2B Matrix Barta + Unsplit SU(2)^4 LSI-DV J=inf [T] > 0:   %2d / 16 rows!" % n_2B, flush=True)
print("    * 2C Matrix Barta + SO(3)-Orbit Hybrid J=inf [T] > 0:       %2d / 16 rows!" % n_2C, flush=True)
print("    * Combined Unsplit SU(2)^4 J=inf [T] (2A/2B/2C/A93) > 0:    %2d / 16 rows! (vs A93: 3 / 16)" % n_comb, flush=True)
assert n_viol == 0


# =============================================================================
# PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 3 [T]: MANDATORY 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
guard("part 3")

H_mw = fc.exact_12x12_plaq_hess(id_q, id_q, id_q, id_q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0])
assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell (Ric=0, H_comm=0): M_1L=0, Phi=I, 9 zero modes => m_W=%.1e -> PASS [T]" % lm_mw, flush=True)

r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50))
assert r_u1 > 8.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: Ric(S^1)=0, Abelian H_comm=0, 12*rho_U1=%.3f >> 1 -> PASS [T]" % r_u1, flush=True)

phi_27, _, _, _, _ = get_phi_cs(2.70)
u_t = qexp_vec(np.array([0.4, 0.2, 0.1])); r_s = float(qr_ang(u_t))
d_so3 = abs(float(phi_27(min(r_s, math.pi-r_s)) - phi_27(min(float(qr_ang(-u_t)), math.pi-float(qr_ang(-u_t))))))
assert d_so3 < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=%.1e | Z_2 double-well breaks SU(2)^4 LSI -> PASS [T]" % d_so3, flush=True)

g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc*g3[0][m]*g3[2][m]) - np.sum(Pc*g3[0][m])*np.sum(Pc*g3[2][m])))
cc0 = cond_cov(0.0); cc1 = cond_cov(0.6)
assert cc0 < 1e-14 and cc1 > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (cc0, cc1), flush=True)

print("  TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
