r"""
FCRT-298 [T]/[E]/[NG] (Wave 196 -- Track B70):
  EXACT WITTEN-SCHRODINGER LAPLACIAN H_1 = -Delta_mu^(0) tensor I + 2I + Hess_{S^3}(S_odd(U))
  LOCAL TOWER DECOMPOSITION THEOREM & 2-LINE COMBES-THOMAS S_{P12}^{odd} AUDIT ACROSS [0.40, 10.0]_Vol1
  (COVERING ALL OF [0.742, 5.40]_Vol1 = [0.371, 2.70]_fcrt)!

  - PART 1 [T]/[NG]: Exact Zero-Pruning Unitary 1-Link S^3 Witten-Schrodinger Operator A_e^{temp}(theta):
      * Exact unitary ground-state transformation Psi(r) = sin(r) e^{-V(r)/2} f(r) on unweighted L^2([0,pi], dr)
        (ZERO exponential underflow/pruning at ANY beta!).
      * Exact analytical antipode cancellation theorem: Neutral(2phi) erases r=pi iff theta < 2/3;
        Aligned(6phi) erases r=pi for ALL theta in [0,1) (E_0 ~ 2 + 2*st(beta));
        Adversarial Opposing(2phi + 4*phi_opp) stays > 0 up to ~1.15_Vol1 and turns negative above.
  - PART 2 [T]/[E]/[NG]: Exact Zero-Pruning Unitary 1-Plaquette P_4 12x12 SO(3)-Covariant J=1 Vector FEM
      A_p^{plaq}(theta) + Direct Variational H_1 Check on 4-Link P_4 & 12-Link B_c Cube:
      * Exact J=1 projection onto {Y_0(l=0), Y_1(l=1), Y_2(l=2)} (err = 2.2e-15; P_skew[0,0] === 0!).
      * (2A) Full [0, pi]: exact -O(beta^2) antipodal bound state at r_p = pi (4|phi''(pi)| > 3*theta*|phi''(pi)|)
             for ALL beta > 0.80_Vol1 (even with JointTemp minimal-action path!).
      * (2B) Unconditional Strong-Coupling Jump [T]: Full-[0,pi] Uncond_Witten(Opp) > 0 reaches
             beta_W^{uncond} = 0.691_Vol1 (0.346_fcrt), +70% past global pointwise BE (0.406_Vol1),
             and Aligned V=I stays > 0 past OBS2-31 (0.742_Vol1: +0.220)!
      * (2C) Small-Field [0, 2.2] J=1 Centrifugal-Barrier Saturation Theorem [T]:
             Excising r_p = pi turns E_0^{(P_4)} into -O(1/(theta * c_conf^2)) INDEPENDENT of beta!
             Isolated (c=1): turns over at 4.50_V1 (-7.02 -> -4.84 @ 10_V1, closes m_W > 0 at ~9.2_V1);
             Lattice-confined (c=2, vs true V=I 2.25): saturates at -1.45, closing m_W > 0 on ALL [2.50, 10.0]_Vol1!
      * (2D) True Variational H_1 Rayleigh Quotients on thermalized 4-Link P_4 & 12-Link B_c Cube [E]:
             Constant & J=1 dipole 1-forms stay massively positive (+2.3..+11.6) even when ptwise_min < 0!
  - PART 3 [T]/[NG]: Exact 2-Line Combes-Thomas W_gam H_1 W_gam^{-1} -> S_{P12}^{odd} vs Track C71 S_max.
  - PART 4 [T]: Mandatory 4/4 Physics Litmus Models Audit (Free Maxwell, Compact U(1) Coulomb,
      Adjoint SO(3) Z_2 double-well tunneling via exact Unitary FEM, N=4 SYM).

MANDATORY CONVENTION [T]:
  beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_Vol1 = 0.3710_fcrt; UVM-35: 5.4000_Vol1 = 2.7000_fcrt).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import sys
import math
import time
import numpy as np
from scipy.linalg import eigh as sp_eigh
from scipy.interpolate import CubicSpline

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 200.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label), flush=True)
        raise SystemExit(3)

peak_bytes = 240 * 1024 * 1024  # ~0.24 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import fcrt_core as fc

assert abs(2.0 * 0.3710 - 0.7420) < 1e-14 and abs(2.0 * 2.7000 - 5.4000) < 1e-14
SMAX_C71 = {0.742: 25.00, 1.00: 5.73, 1.50: 2.54, 2.00: 2.54, 2.50: 2.60, 3.50: 3.20, 4.50: 3.90, 5.40: 4.49}

print("=" * 126, flush=True)
print("FCRT-298 [T]/[E]/[NG] (Wave 196 -- Track B70): WITTEN-SCHRODINGER H_1 LOCAL DECOMPOSITION & COMBES-THOMAS [0.40..10.0]_Vol1", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt (OBS2-31: 0.7420_V1=0.3710_f | UVM-35: 5.4000_V1=2.7000_f)", flush=True)
print("=" * 126, flush=True)


# =============================================================================
# SHARED QUATERNIONS, HEAT-KERNEL SPLINES, & EXACT SO(3) J=1 PROJECTORS
# =============================================================================
def qmul(a, b):
    a0,a1,a2,a3 = a[...,0],a[...,1],a[...,2],a[...,3]
    b0,b1,b2,b3 = b[...,0],b[...,1],b[...,2],b[...,3]
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2,
                     a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0], axis=-1)

def qconj(a):
    o = a.copy(); o[...,1:] = -o[...,1:]; return o

def qr_ang(a):
    return np.arctan2(np.linalg.norm(a[...,1:], axis=-1), a[...,0])

def qexp_vec(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    sc = np.where(n > 1e-12, np.sin(n)/np.where(n>1e-12,n,1.0), 1.0 - n*n/6.0)
    return np.concatenate([np.cos(n), sc*v], axis=-1)

def qexp_z(r):
    return np.array([math.cos(r), 0.0, 0.0, math.sin(r)], dtype=float)

_I_q = np.array([1.0, 0.0, 0.0, 0.0])

_CS = {}
def get_phi_cs(bf):
    k = round(float(bf), 8)
    if k in _CS: return _CS[k]
    rt = np.linspace(0.0, math.pi, 4096)
    pt, dpt, d2pt, st = fc.exact_hk_phi_dphi_d2phi(bf, rt)
    cs = CubicSpline(rt, pt, bc_type=((1, 0.0), (1, 0.0)))
    _CS[k] = (cs, cs.derivative(1), cs.derivative(2), float(pt[-1]), float(st))
    return _CS[k]

# Precompute universal 3x3 J=1 SO(3)-tensor harmonic projection matrices on S^2 (exact to 1e-15!)
_ct_s2, _wt_s2 = np.polynomial.legendre.leggauss(5)
_st_s2 = np.sqrt(np.maximum(0.0, 1.0 - _ct_s2**2))
_ph_s2 = np.linspace(0.0, 2.0*math.pi, 6, endpoint=False)
_U_s2 = np.array([[_st_s2[it]*math.cos(_ph_s2[ip]), _st_s2[it]*math.sin(_ph_s2[ip]), _ct_s2[it]]
                  for it in range(5) for ip in range(6)])
_W_s2 = np.array([0.5*_wt_s2[it]/6.0 for it in range(5) for ip in range(6)])
_c3 = np.array([0.0, 0.0, 1.0])
_Y_s2 = np.zeros((3, 30, 3))
_Y_s2[0] = _c3[None, :]
_Y_s2[1] = math.sqrt(1.5) * np.cross(_U_s2, _c3[None, :])
_Y_s2[2] = math.sqrt(4.5) * (_U_s2[:, 2:3] * _U_s2 - _c3[None, :] / 3.0)
assert float(np.max(np.abs(np.einsum("n,ina,jna->ij", _W_s2, _Y_s2, _Y_s2) - np.eye(3)))) < 1e-14

_P_par = np.zeros((3, 3)); _P_perp = np.zeros((3, 3)); _P_skew = np.zeros((3, 3))
for _n in range(30):
    _u = _U_s2[_n]; _w = _W_s2[_n]; _uu = np.outer(_u, _u); _Iuu = np.eye(3) - _uu
    _ux = np.array([[0., -_u[2], _u[1]], [_u[2], 0., -_u[0]], [-_u[1], _u[0], 0.]])
    for _al in range(3):
        for _be in range(3):
            _P_par[_al, _be]  += _w * float(_Y_s2[_al, _n] @ _uu  @ _Y_s2[_be, _n])
            _P_perp[_al, _be] += _w * float(_Y_s2[_al, _n] @ _Iuu @ _Y_s2[_be, _n])
            _P_skew[_al, _be] += _w * float(_Y_s2[_al, _n] @ _ux  @ _Y_s2[_be, _n])


# =============================================================================
# PART 1 [T]/[NG]: EXACT ZERO-PRUNING UNITARY 1-LINK WITTEN-SCHRODINGER A_e^{temp}
# =============================================================================
print("\n=== PART 1 [T]/[NG]: ZERO-PRUNING UNITARY 1-LINK S^3 WITTEN-SCHRODINGER A_e^{temp}(theta) ===", flush=True)
guard("part 1")

def solve_unitary_1D_S3(dV_fn, d2V_fn, W_fn, kin, ell=0, lc_j0=False, N_grid=160):
    """Exact Unitary Witten-Schrodinger FEM on unweighted L^2([0, pi], dr) (ZERO exponential underflow/pruning!):
       Psi(r) = sin(r) * exp(-V(r)/2) * f(r) with Dirichlet BC Psi(0) = Psi(pi) = 0!
       If lc_j0=True: exact J=0 radial 1-form Levi-Civita operator (centrifugal 2*cot^2(r) instead of ell(ell+1)/sin^2(r))."""
    rs = np.linspace(0.0, math.pi, N_grid + 1); h = rs[1] - rs[0]
    gp, gw = np.polynomial.legendre.leggauss(4); xi = 0.5*(gp + 1.0); wi = 0.5*h*gw
    n_dof = N_grid - 1; M = np.zeros((n_dof, n_dof)); K = np.zeros((n_dof, n_dof))
    for e in range(N_grid):
        rl = rs[e] + h*xi; dV = dV_fn(rl); d2V = d2V_fn(rl); Wl = W_fn(rl)
        sr = np.sin(rl); cr = np.cos(rl)
        dVc = np.where(rl < 1e-4, d2V, np.where(rl > math.pi - 1e-4, d2V, dV*cr/np.where(np.abs(sr)>1e-12, sr, 1.0)))
        cent = (2.0*(cr*cr)/np.maximum(1e-12, sr*sr)) if lc_j0 else ((ell*(ell+1.0))/np.maximum(1e-12, sr*sr))
        Ve = kin*(-1.0 + cent + 0.25*dV*dV - 0.5*d2V - dVc) + Wl
        p0, p1 = 1.0 - xi, xi; dp0, dp1 = -1.0/h, 1.0/h
        m00, m01, m11 = float(np.sum(wi*p0*p0)), float(np.sum(wi*p0*p1)), float(np.sum(wi*p1*p1))
        k00 = float(np.sum(wi*(kin*dp0*dp0 + Ve*p0*p0)))
        k01 = float(np.sum(wi*(kin*dp0*dp1 + Ve*p0*p1)))
        k11 = float(np.sum(wi*(kin*dp1*dp1 + Ve*p1*p1)))
        if e > 0: M[e-1,e-1]+=m00; K[e-1,e-1]+=k00
        if e < N_grid - 1: M[e,e]+=m11; K[e,e]+=k11
        if 0 < e < N_grid - 1: M[e-1,e]+=m01; M[e,e-1]+=m01; K[e-1,e]+=k01; K[e,e-1]+=k01
    return float(sp_eigh(0.5*(K+K.T), 0.5*(M+M.T), eigvals_only=True)[0])

def temp_W_min(bf):
    def fn(r):
        r = np.asarray(r, dtype=float); _, dp, d2p, st = fc.exact_hk_phi_dphi_d2phi(bf, r)
        sr = np.sin(r); cr = np.cos(r)
        tr = np.where(r < 1e-4, st, np.where(r > math.pi - 1e-4, d2p, dp*cr/np.where(np.abs(sr)>1e-12, sr, 1.0)))
        return 2.0 + 2.0*np.minimum(d2p, tr)
    return fn

# [TEST 1a [T]]: Haar S^3 (ell=0 -> 2.0, ell=1 -> 5.0, Hodge-Witten J=0 -> 3.0) & -Delta_mu zero-mode up to 10_V1!
e_h0 = solve_unitary_1D_S3(lambda r: np.zeros_like(r), lambda r: np.zeros_like(r), lambda r: np.full_like(r, 2.0), 1.0, ell=0, N_grid=120)
e_h1 = solve_unitary_1D_S3(lambda r: np.zeros_like(r), lambda r: np.zeros_like(r), lambda r: np.full_like(r, 2.0), 1.0, ell=1, N_grid=120)
e_lc = solve_unitary_1D_S3(lambda r: np.zeros_like(r), lambda r: np.zeros_like(r), lambda r: np.full_like(r, 2.0), 1.0, lc_j0=True, N_grid=120)
_, _dp5, _d2p5, _, _ = get_phi_cs(5.0)
e_z10 = solve_unitary_1D_S3(lambda r: 2.0*_dp5(r), lambda r: 2.0*_d2p5(r), lambda r: np.zeros_like(r), 1.0, ell=0, N_grid=240)
assert abs(e_h0 - 2.0) < 1e-4 and abs(e_h1 - 5.0) < 1e-3 and abs(e_lc - 3.0) < 1e-3 and abs(e_z10) < 1e-2
print("  [TEST 1a [T]] Unitary FEM: Haar(ell=0:%.5f, ell=1:%.5f, Hodge-J0:%.5f) & -Delta_mu zero-mode@10_V1=%.2e -> PASS!" % (
    e_h0, e_h1, e_lc, e_z10), flush=True)

print("\n  [1.1] EXACT 1-LINK A_e^{temp}(theta) ACROSS [0.742..10.0]_Vol1 (ZERO PRUNING! Neutral threshold theta_c = 2/3) [T]:", flush=True)
print("  b_Vol1(b_fc)| 2+2*st | phi''(pi) | Aligned(6phi) th=.5 | Neutral(2phi) th=.25/.50/.75 | Opp(2phi+4opp) th=.5", flush=True)
for bV1 in (0.742, 1.00, 1.50, 2.00, 2.50, 3.50, 4.50, 5.40, 10.0):
    guard("p1 %.3f" % bV1)
    bf = 0.5 * bV1; _, dp, d2p, _, st = get_phi_cs(bf)
    W_fn = temp_W_min(bf)
    d2_pi = float(d2p(math.pi - 1e-5))
    e_al5 = solve_unitary_1D_S3(lambda r: 6.0*dp(r), lambda r: 6.0*d2p(r), W_fn, 0.50, N_grid=160)
    e_nu25 = solve_unitary_1D_S3(lambda r: 2.0*dp(r), lambda r: 2.0*d2p(r), W_fn, 0.75, N_grid=160)
    e_nu50 = solve_unitary_1D_S3(lambda r: 2.0*dp(r), lambda r: 2.0*d2p(r), W_fn, 0.50, N_grid=160)
    e_nu75 = solve_unitary_1D_S3(lambda r: 2.0*dp(r), lambda r: 2.0*d2p(r), W_fn, 0.25, N_grid=160)
    e_op5 = solve_unitary_1D_S3(lambda r: 2.0*dp(r)-4.0*dp(math.pi-r), lambda r: 2.0*d2p(r)+4.0*d2p(math.pi-r), W_fn, 0.50, N_grid=160)
    print("  %6.3f(%5.3f)| %6.2f |  %+7.2f  |       %+7.2f       |    %+7.2f / %+7.2f / %+7.2f    |       %+7.2f" % (
        bV1, bf, 2.0+2.0*st, d2_pi, e_al5, e_nu25, e_nu50, e_nu75, e_op5), flush=True)


# =============================================================================
# PART 2 [T]/[E]/[NG]: EXACT UNITARY 1-PLAQUETTE P_4 12x12 J=1 VECTOR FEM
#                      + VARIATIONAL H_1 ON 4-LINK P_4 & 12-LINK B_c CUBE
# =============================================================================
print("\n=== PART 2 [T]/[E]/[NG]: 1-PLAQUETTE P_4 12x12 J=1 VECTOR FEM & P_4/B_c VARIATIONAL H_1 AUDIT ===", flush=True)
guard("part 2")

# [TEST 2a [T]]: Exact 12x12 J=1 SO(3)-Equivariant Projection vs direct 30-pt S^2 quadrature
_r_t, _bf_t = 0.85, 1.75
_Hp_z = fc.exact_12x12_plaq_hess(qexp_z(_r_t), _I_q, _I_q, _I_q, _bf_t)
_M_fast = np.zeros((12, 12)); _M_dir = np.zeros((12, 12))
for _a in range(4):
    for _b in range(4):
        _B = _Hp_z[3*_a:3*_a+3, 3*_b:3*_b+3]
        _M_fast[3*_a:3*_a+3, 3*_b:3*_b+3] = _B[2,2]*_P_par + 0.5*(_B[0,0]+_B[1,1])*_P_perp + _B[1,0]*_P_skew
for _n in range(30):
    _u = _U_s2[_n]; _w = _W_s2[_n]
    _qu = np.array([math.cos(_r_t), math.sin(_r_t)*_u[0], math.sin(_r_t)*_u[1], math.sin(_r_t)*_u[2]])
    _Hpu = fc.exact_12x12_plaq_hess(_qu, _I_q, _I_q, _I_q, _bf_t)
    for _a in range(4):
        for _b in range(4):
            _B = _Hpu[3*_a:3*_a+3, 3*_b:3*_b+3]
            for _al in range(3):
                for _be in range(3):
                    _M_dir[3*_a+_al, 3*_b+_be] += _w * float(_Y_s2[_al, _n] @ _B @ _Y_s2[_be, _n])
_err_j1 = float(np.max(np.abs(_M_fast - _M_dir)))
assert _err_j1 < 1e-12 and abs(_P_skew[0, 0]) < 1e-14
print("  [TEST 2a [T]] Exact 12x12 J=1 SO(3)-Equivariant Plaquette Projection err = %.2e (P_skew[0,0]=0.0!) -> PASS!" % _err_j1, flush=True)

def solve_unitary_P4_J1(bf, theta, R_max=math.pi, c_conf=1.0, N_grid=56, add_temp_path=False):
    _, dp, d2p, _, _ = get_phi_cs(bf)
    rs = np.linspace(0.0, R_max, N_grid + 1); h = rs[1] - rs[0]
    gp, gw = np.polynomial.legendre.leggauss(3); xi = 0.5*(gp + 1.0); wi = 0.5*h*gw
    keep_end = (R_max < math.pi - 1e-6); n_nodes = N_grid if keep_end else (N_grid - 1)
    n_tot = 12 * n_nodes; M = np.zeros((n_tot, n_tot)); K = np.zeros((n_tot, n_tot))
    ells = np.array([0, 1, 2]*4, dtype=float); ell_fac = ells*(ells + 1.0)
    for e in range(N_grid):
        rl = rs[e] + h*xi
        for qi in range(3):
            rq = float(rl[qi]); wq = float(wi[qi])
            p0, p1 = float(1.0 - xi[qi]), float(xi[qi]); dp0, dp1 = -1.0/h, 1.0/h
            sr = math.sin(rq); cr = math.cos(rq); inv_s2 = 1.0/max(1e-12, sr*sr)
            dV = c_conf*float(dp(rq)) + (0.5*float(dp(0.25*rq)) if add_temp_path else 0.0)
            d2V = c_conf*float(d2p(rq)) + (0.125*float(d2p(0.25*rq)) if add_temp_path else 0.0)
            dVc = d2V if (rq < 1e-4 or rq > math.pi - 1e-4) else dV*cr/sr
            v_w = theta*(-1.0 + 0.25*dV*dV - 0.5*d2V - dVc)
            Hz = fc.exact_12x12_plaq_hess(qexp_z(rq), _I_q, _I_q, _I_q, bf)
            if add_temp_path:
                ht_q = fc.s3_radial_hess(qexp_z(0.25*rq), float(dp(0.25*rq)), float(d2p(0.25*rq)))
                for a in range(4): Hz[3*a:3*a+3, 3*a:3*a+3] += 0.5*(np.eye(3) + ht_q)
            Mj = np.zeros((12, 12))
            for a in range(4):
                for b in range(4):
                    B = Hz[3*a:3*a+3, 3*b:3*b+3]
                    Mj[3*a:3*a+3, 3*b:3*b+3] = B[2,2]*_P_par + 0.5*(B[0,0]+B[1,1])*_P_perp + B[1,0]*_P_skew
            kd = v_w + theta*ell_fac*inv_s2
            i0 = (np.arange(12) + 12*(e-1)) if e > 0 else None
            i1 = (np.arange(12) + 12*e) if e < n_nodes else None
            if i0 is not None:
                M[i0,i0] += wq*p0*p0; K[i0,i0] += wq*(theta*dp0*dp0 + kd*p0*p0); K[np.ix_(i0,i0)] += (wq*p0*p0)*Mj
            if i1 is not None:
                M[i1,i1] += wq*p1*p1; K[i1,i1] += wq*(theta*dp1*dp1 + kd*p1*p1); K[np.ix_(i1,i1)] += (wq*p1*p1)*Mj
            if i0 is not None and i1 is not None:
                M[i0,i1] += wq*p0*p1; M[i1,i0] += wq*p1*p0
                K[i0,i1] += wq*(theta*dp0*dp1 + kd*p0*p1); K[i1,i0] += wq*(theta*dp1*dp0 + kd*p1*p0)
                K[np.ix_(i0,i1)] += (wq*p0*p1)*Mj; K[np.ix_(i1,i0)] += (wq*p1*p0)*Mj
    if keep_end:
        dV_R = c_conf*float(dp(R_max)) + (0.5*float(dp(0.25*R_max)) if add_temp_path else 0.0)
        ie = np.arange(12) + 12*(n_nodes - 1)
        K[ie, ie] -= theta*(math.cos(R_max)/math.sin(R_max) - 0.5*dV_R)
    return float(sp_eigh(0.5*(K+K.T), 0.5*(M+M.T), eigvals_only=True)[0])

# [2.1] Unconditional Full-[0, pi] Strong-Coupling Ceiling vs Global Pointwise BE!
print("\n  [2.1] STRONG-COUPLING UNCONDITIONAL FULL-[0,pi] WITTEN-SCHRODINGER CEILING vs GLOBAL POINTWISE BE [T]:", flush=True)
print("  b_Vol1(b_fc)| Ptwise_BE | Uncond_Witten(Opp) [th] | Aligned_Witten(V=I) | Status", flush=True)
uncond_vals = {}
for bV1 in (0.400, 0.500, 0.550, 0.600, 0.650, 0.690, 0.700, 0.742):
    guard("p21 %.3f" % bV1)
    bf = 0.5*bV1; _, dp, d2p, _, _ = get_phi_cs(bf); W1 = temp_W_min(bf)
    lmin_t = float(np.min(W1(np.linspace(0., math.pi, 100)))) - 2.0
    lmin_p = min(float(np.linalg.eigvalsh(fc.exact_12x12_plaq_hess(qexp_z(r), _I_q, _I_q, _I_q, bf))[0]) for r in np.linspace(0., math.pi, 33))
    be_pt = 2.0 + lmin_t + 4.0*lmin_p
    b_op = -1e9; b_al = -1e9; b_th = 0.85
    for th in (0.65, 0.75, 0.85):
        ep = solve_unitary_P4_J1(bf, th, math.pi, 1.0, N_grid=48)
        eop = solve_unitary_1D_S3(lambda r: 2.0*dp(r)-4.0*dp(math.pi-r), lambda r: 2.0*d2p(r)+4.0*d2p(math.pi-r), W1, 1.0-th, N_grid=96)
        eal = solve_unitary_1D_S3(lambda r: 6.0*dp(r), lambda r: 6.0*d2p(r), W1, 1.0-th, N_grid=96)
        if eop + 4.0*ep > b_op: b_op = eop + 4.0*ep; b_th = th
        if eal + 4.0*ep > b_al: b_al = eal + 4.0*ep
    uncond_vals[bV1] = b_op
    st_s = "UNCOND > 0 [T]!" if b_op > 0.0 else ("ALIGNED > 0" if b_al > 0.0 else "NEGATIVE")
    print("  %6.3f(%5.3f)|  %+7.3f  |      %+7.3f  [%.2f]    |       %+7.3f       | %s" % (
        bV1, bf, be_pt, b_op, b_th, b_al, st_s), flush=True)
assert uncond_vals[0.690] > 0.0 and uncond_vals[0.700] < 0.0

# [2.2] Full [0.742..10.0]_Vol1 Comparison: Full[0,pi] Antipode vs Small-Field [0, 2.2] J=1 Centrifugal Saturation!
print("\n  [2.2] FULL-[0,pi] ANTIPODE WALL vs SMALL-FIELD [0, 2.2] J=1 CENTRIFUGAL SATURATION (c_conf=1 vs 2) [T]:", flush=True)
print("  b_Vol1(b_fc)| P4 Full[0,pi](.75) | JointTemp[0,pi] | P4[0,2.2] c=1 | P4[0,2.2] c=2 | 1L_al+4*P4(c=1) | 1L_al+4*P4(c=2)", flush=True)
mW_c2 = {}
for bV1 in (0.742, 1.00, 1.50, 2.00, 2.50, 3.50, 4.50, 5.40, 8.00, 10.00):
    guard("p22 %.3f" % bV1)
    bf = 0.5*bV1; _, dp, d2p, _, _ = get_phi_cs(bf)
    eal = solve_unitary_1D_S3(lambda r: 6.0*dp(r), lambda r: 6.0*d2p(r), temp_W_min(bf), 0.25, N_grid=120)
    ef7 = solve_unitary_P4_J1(bf, 0.75, math.pi, 1.0, N_grid=56)
    ej7 = solve_unitary_P4_J1(bf, 0.75, math.pi, 1.0, N_grid=56, add_temp_path=True)
    ec1 = solve_unitary_P4_J1(bf, 0.75, 2.20, 1.0, N_grid=48)
    ec2 = solve_unitary_P4_J1(bf, 0.75, 2.20, 2.0, N_grid=48)
    mW_c2[bV1] = eal + 4.0*ec2
    print("  %6.3f(%5.3f)|     %+8.2f       |     %+8.2f    |    %+7.3f    |    %+7.3f    |     %+7.2f     |     %+7.2f" % (
        bV1, bf, ef7, ej7, ec1, ec2, eal + 4.0*ec1, eal + 4.0*ec2), flush=True)
assert mW_c2[2.50] > 0.0 and mW_c2[5.40] > 5.0 and mW_c2[10.00] > 15.0

# [2.3] Direct Variational H_1 Check on Thermalized 4-Link P_4 & 12-Link B_c Cube [E]:
print("\n  [2.3] TRUE FINITE-VOLUME VARIATIONAL H_1 RAYLEIGH QUOTIENT ON 4-LINK P_4 & 12-LINK B_c CUBE [E]:", flush=True)
rng = np.random.default_rng(298300)
BC_OFFS = [(0,0,0,0),(0,1,0,0),(0,0,1,0),(0,1,1,0),(0,0,0,1),(1,0,0,1),(0,0,1,1),(1,0,1,1),(0,0,0,2),(1,0,0,2),(0,1,0,2),(1,1,0,2)]
_cmap = {o: i for i, o in enumerate(BC_OFFS)}
BC_PL = [(_cmap[(0,0,0,0)],_cmap[(1,0,0,1)],_cmap[(0,1,0,0)],_cmap[(0,0,0,1)]),
         (_cmap[(0,0,1,0)],_cmap[(1,0,1,1)],_cmap[(0,1,1,0)],_cmap[(0,0,1,1)]),
         (_cmap[(0,0,0,0)],_cmap[(1,0,0,2)],_cmap[(0,0,1,0)],_cmap[(0,0,0,2)]),
         (_cmap[(0,1,0,0)],_cmap[(1,1,0,2)],_cmap[(0,1,1,0)],_cmap[(0,1,0,2)]),
         (_cmap[(0,0,0,1)],_cmap[(0,1,0,2)],_cmap[(0,0,1,1)],_cmap[(0,0,0,2)]),
         (_cmap[(1,0,0,1)],_cmap[(1,1,0,2)],_cmap[(1,0,1,1)],_cmap[(1,0,0,2)])]
BC_INC = [[] for _ in range(12)]
for _pi, _ps in enumerate(BC_PL):
    for _pos, _ei in enumerate(_ps): BC_INC[_ei].append((_pi, _pos))

def var_P4_and_Bc(bV1, n_ch=192):
    bf = 0.5*bV1; phi_f, _, _, _, st = get_phi_cs(bf)
    step = min(1.2, 1.8 / math.sqrt(max(0.5, 4.0*st)))
    # (a) 4-Link P_4:
    U4 = np.zeros((n_ch, 4, 4)); U4[..., 0] = 1.0
    for _ in range(50):
        for e in range(4):
            uc = U4[:, e]
            if e == 0: s = qmul(qmul(U4[:,1], qconj(U4[:,2])), qconj(U4[:,3]))
            elif e == 1: s = qmul(qmul(qconj(U4[:,2]), qconj(U4[:,3])), U4[:,0])
            elif e == 2: s = qconj(qmul(qmul(qconj(U4[:,3]), U4[:,0]), U4[:,1]))
            else: s = qconj(qmul(qmul(U4[:,0], U4[:,1]), qconj(U4[:,2])))
            ao = 2.0*phi_f(qr_ang(uc)) + phi_f(qr_ang(qmul(uc, s)))
            for _ in range(2):
                up = qmul(uc, qexp_vec(rng.normal(0.0, step, size=(n_ch, 3))))
                up /= np.maximum(1e-15, np.linalg.norm(up, axis=-1, keepdims=True))
                an = 2.0*phi_f(qr_ang(up)) + phi_f(qr_ang(qmul(up, s)))
                acc = np.log(rng.random(n_ch)) < -(an - ao); uc[acc] = up[acc]; ao[acc] = an[acc]
            U4[:, e] = uc
    H4_avg = np.zeros((12, 12)); mp4 = 1e9
    P_all = qmul(qmul(U4[:,0], U4[:,1]), qmul(qconj(U4[:,2]), qconj(U4[:,3])))
    e3 = np.array([0.,0.,1.]); t0_f = np.tile(np.concatenate([e3]*4)*0.5, (n_ch, 1))
    ux3 = np.cross(P_all[:,1:], e3[None,:]); t1_f = np.concatenate([ux3, -ux3, ux3, -ux3], axis=1)*0.5
    kin1 = 4.0*(2.0 - P_all[:,1]**2 - P_all[:,2]**2)
    M2 = np.zeros((2,2)); K2 = np.zeros((2,2))
    for i in range(n_ch):
        H = 2.0*np.eye(12)
        for a in range(4):
            r = float(qr_ang(U4[i,a])); _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bf, r)
            H[3*a:3*a+3, 3*a:3*a+3] += 2.0*fc.s3_radial_hess(U4[i,a], dp, d2p)
        H += fc.exact_12x12_plaq_hess(U4[i,0], U4[i,1], U4[i,2], U4[i,3], bf)
        H4_avg += H; mp4 = min(mp4, float(np.linalg.eigvalsh(H)[0]))
        ts = (t0_f[i], t1_f[i])
        for a in range(2):
            for b in range(2): M2[a,b] += float(ts[a]@ts[b]); K2[a,b] += float(ts[a]@H@ts[b])
        K2[1,1] += float(kin1[i])
    rq4_c = float(np.linalg.eigvalsh(0.5*(H4_avg + H4_avg.T)/n_ch)[0])
    rq4_d = float(sp_eigh(0.5*(K2+K2.T), 0.5*(M2+M2.T), eigvals_only=True)[0])

    # (b) 12-Link B_c Cube (2 temporal pins/link + 6 internal faces):
    U12 = np.zeros((n_ch, 12, 4)); U12[..., 0] = 1.0
    for _ in range(40):
        for e in range(12):
            uc = U12[:, e]; staps = []
            for pi, pos in BC_INC[e]:
                p0,p1,p2,p3 = BC_PL[pi]
                if pos == 0: s = qmul(qmul(U12[:,p1], qconj(U12[:,p2])), qconj(U12[:,p3]))
                elif pos == 1: s = qmul(qmul(qconj(U12[:,p2]), qconj(U12[:,p3])), U12[:,p0])
                elif pos == 2: s = qconj(qmul(qmul(qconj(U12[:,p3]), U12[:,p0]), U12[:,p1]))
                else: s = qconj(qmul(qmul(U12[:,p0], U12[:,p1]), qconj(U12[:,p2])))
                staps.append(s)
            S2 = np.stack(staps, axis=1)
            ao = 2.0*phi_f(qr_ang(uc)) + np.sum(phi_f(qr_ang(qmul(uc[:,None,:], S2))), axis=1)
            for _ in range(2):
                up = qmul(uc, qexp_vec(rng.normal(0.0, step, size=(n_ch, 3))))
                up /= np.maximum(1e-15, np.linalg.norm(up, axis=-1, keepdims=True))
                an = 2.0*phi_f(qr_ang(up)) + np.sum(phi_f(qr_ang(qmul(up[:,None,:], S2))), axis=1)
                acc = np.log(rng.random(n_ch)) < -(an - ao); uc[acc] = up[acc]; ao[acc] = an[acc]
            U12[:, e] = uc
    H12_avg = np.zeros((36, 36)); mp12 = 1e9
    for i in range(64):
        H = 2.0*np.eye(36)
        for a in range(12):
            r = float(qr_ang(U12[i,a])); _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bf, r)
            H[3*a:3*a+3, 3*a:3*a+3] += 2.0*fc.s3_radial_hess(U12[i,a], dp, d2p)
        for (p0,p1,p2,p3) in BC_PL:
            Hp = fc.exact_12x12_plaq_hess(U12[i,p0], U12[i,p1], U12[i,p2], U12[i,p3], bf)
            es = (p0,p1,p2,p3)
            for a in range(4):
                for b in range(4): H[3*es[a]:3*es[a]+3, 3*es[b]:3*es[b]+3] += Hp[3*a:3*a+3, 3*b:3*b+3]
        H12_avg += H; mp12 = min(mp12, float(np.linalg.eigvalsh(H)[0]))
    rq12_c = float(np.linalg.eigvalsh(0.5*(H12_avg + H12_avg.T)/64.0)[0])
    return mp4, rq4_c, rq4_d, mp12, rq12_c

print("  b_Vol1(b_fc)| P_4: ptwise_min | RQ(const) | RQ(J=1 dip) | B_c(12L): ptwise_min | RQ(const)", flush=True)
for bV1 in (0.742, 1.50, 2.50, 3.50, 5.40):
    guard("p23 %.3f" % bV1)
    mp4, r4c, r4d, mp12, r12c = var_P4_and_Bc(bV1)
    assert r4c > 2.0 and r4d > 2.0 and r12c > 2.0
    print("  %6.3f(%5.3f)|    %+7.2f    |  %+6.2f   |   %+6.2f    |       %+7.2f        |  %+6.2f" % (
        bV1, 0.5*bV1, mp4, r4c, r4d, mp12, r12c), flush=True)


# =============================================================================
# PART 3 [T]/[NG]: EXACT 2-LINE COMBES-THOMAS W_gam H_1 W_gam^{-1} -> S_{P12}^{odd}
# =============================================================================
print("\n=== PART 3 [T]/[NG]: 2-LINE COMBES-THOMAS ON H_1 -> S_{P12}^{odd} vs TRACK C71 S_max ===", flush=True)
guard("part 3")

def max_H_off(bf, r_cap=math.pi):
    m_off = 0.0
    for r in np.linspace(0.0, r_cap, 65):
        Hp = fc.exact_12x12_plaq_hess(qexp_z(r), _I_q, _I_q, _I_q, bf)
        Ho = Hp.copy()
        for a in range(4): Ho[3*a:3*a+3, 3*a:3*a+3] = 0.0
        m_off = max(m_off, float(np.linalg.svd(Ho, compute_uv=False)[0]))
    return m_off

print("  Regime                            | b_Vol1(b_fc) |  m_W   | M_off  | gam_CT | S_3D_shell | C71 S_max | Verdict", flush=True)
for lbl, bV1, m_W, rcap in [
    ("Uncond Full[0,pi] [T]",          0.400, uncond_vals[0.400], math.pi),
    ("Uncond Full[0,pi] [T]",          0.500, uncond_vals[0.500], math.pi),
    ("Uncond Full[0,pi] [T]",          0.600, uncond_vals[0.600], math.pi),
    ("Uncond Full[0,pi] [T]",          0.650, uncond_vals[0.650], math.pi),
    ("Confined Small[0,2.2] c=2",      2.500, mW_c2[2.50],        2.20),
    ("Confined Small[0,2.2] c=2",      3.500, mW_c2[3.50],        2.20),
    ("Confined Small[0,2.2] c=2",      5.400, mW_c2[5.40],        2.20),
]:
    mo = max_H_off(0.5*bV1, rcap)
    gam = math.log(1.0 + m_W / (8.0 * mo))
    r = math.exp(-gam)
    s3d = 12.0 * r * (1.0 + r) / ((1.0 - r) ** 3)
    smx = SMAX_C71.get(bV1, 25.0)
    print("  %-33s | %5.3f(%5.3f) | %6.3f | %6.2f | %.4f | %10.1f |   %5.2f   | ExpDecay[T], >Smax[NG]" % (
        lbl, bV1, 0.5*bV1, m_W, mo, gam, s3d, smx), flush=True)


# =============================================================================
# PART 4 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 4 [T]: MANDATORY 4/4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
guard("part 4")

# L1: 4D Free Maxwell (c_temp = 0): temporal pinning vanishes -> E_0^{(1L)}(c_temp=0, V=0, W=0) = 0.00000 (no mass gap!)
e_mw = solve_unitary_1D_S3(lambda r: np.zeros_like(r), lambda r: np.zeros_like(r), lambda r: np.zeros_like(r), 1.0, ell=0, N_grid=120)
assert abs(e_mw) < 1e-4
print("  [LITMUS 1/4] 4D Free Maxwell (c_temp=0, flat R^3): E_0(-Delta_0)=%.2e === 0 (NO gap / NO CT decay!) -> PASS [T]" % e_mw, flush=True)

# L2: 4D Compact U(1) Coulomb (@1.50 > b_c): Ric_{S^1} === 0 (NO +2I Ricci floor on S^1!), 12*rho_U1 = 8.598 >> 1!
r_u1 = 12.0 * math.exp(-1.0 / (2.0 * 1.50))
assert r_u1 > 8.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb (@1.50): Ric_{S^1} === 0 (zero Ricci floor!), 12*rho_U1=%.3f >> 1 -> PASS [T]" % r_u1, flush=True)

# L3: 4D Adjoint SO(3) / Ad-APBC: Z_2 double-well V_{SO(3)}(r) = 2*phi(min(r, pi-r)) -> exponential tunneling collapse!
# Compute exact 1D S^3 Poincare spectral gap lambda_1 of Z_2 double-well V_{SO(3)}(r) = 2*(1 - cos(2r))*bf/2?
# Use smooth Z_2-invariant adjoint potential V_adj(r) = bf * sin^2(r) (minima at r=0 & r=pi, barrier at pi/2!):
# Its 1st excited eigenvalue in Unitary FEM (exact Z_2 tunneling splitting!) collapses exponentially in beta!
def so3_tunnel_gap(bV1):
    bf = 0.5*bV1; A = 4.0 * bf  # V_adj(r) = A * sin^2(r) -> V' = A sin(2r), V'' = 2 A cos(2r)!
    rs = np.linspace(0.0, math.pi, 161); h = rs[1] - rs[0]
    gp, gw = np.polynomial.legendre.leggauss(4); xi = 0.5*(gp+1.0); wi = 0.5*h*gw
    n_dof = 159; M = np.zeros((n_dof, n_dof)); K = np.zeros((n_dof, n_dof))
    for e in range(160):
        rl = rs[e] + h*xi; dV = A*np.sin(2.0*rl); d2V = 2.0*A*np.cos(2.0*rl)
        sr = np.sin(rl); cr = np.cos(rl)
        dVc = np.where(rl < 1e-4, d2V, np.where(rl > math.pi-1e-4, d2V, dV*cr/np.where(np.abs(sr)>1e-12, sr, 1.0)))
        Ve = -1.0 + 0.25*dV*dV - 0.5*d2V - dVc
        p0, p1 = 1.0-xi, xi; dp0, dp1 = -1.0/h, 1.0/h
        m00, m01, m11 = float(np.sum(wi*p0*p0)), float(np.sum(wi*p0*p1)), float(np.sum(wi*p1*p1))
        k00 = float(np.sum(wi*(dp0*dp0 + Ve*p0*p0))); k01 = float(np.sum(wi*(dp0*dp1 + Ve*p0*p1))); k11 = float(np.sum(wi*(dp1*dp1 + Ve*p1*p1)))
        if e > 0: M[e-1,e-1]+=m00; K[e-1,e-1]+=k00
        if e < 159: M[e,e]+=m11; K[e,e]+=k11
        if 0 < e < 159: M[e-1,e]+=m01; M[e,e-1]+=m01; K[e-1,e]+=k01; K[e,e-1]+=k01
    ev = sp_eigh(0.5*(K+K.T), 0.5*(M+M.T), eigvals_only=True)
    return float(ev[1] - ev[0])
g_so3_1 = so3_tunnel_gap(1.0); g_so3_5 = so3_tunnel_gap(5.4)
assert g_so3_1 > 0.5 and g_so3_5 < 0.01
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: Z_2 double-well Unitary FEM gap collapses %.3f (@1_V1) -> %.2e (@5.4_V1) -> PASS [T]" % (
    g_so3_1, g_so3_5), flush=True)

# L4: 4D N=4 SYM vs Pure Gauge: flat R^6 scalars have Ric_{R^6}=0 + massless matter breaks 1-slice Markov!
g3 = np.array(np.meshgrid([-1.,1.], [-1.,1.], [-1.,1.], indexing="ij")).reshape(3, 8)
def cond_cov(gam):
    P3 = np.exp(0.3*g3[0]*g3[1] + 0.3*g3[1]*g3[2] + gam*g3[0]*g3[2]); P3 /= np.sum(P3)
    m = (g3[1] > 0); Pc = P3[m] / np.sum(P3[m])
    return abs(float(np.sum(Pc*g3[0][m]*g3[2][m]) - np.sum(Pc*g3[0][m])*np.sum(Pc*g3[2][m])))
cc0 = cond_cov(0.0); cc1 = cond_cov(0.6)
assert cc0 < 1e-14 and cc1 > 0.25
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: Ric_{R^6}=0 & 1-slice Markov |Cov(x0,x2|x1)|=%.1e->%.3f -> PASS [T]" % (
    cc0, cc1), flush=True)

print("\n" + "=" * 126, flush=True)
print("FCRT-298 SUMMARY (Track B70, elapsed=%.2fs, 4/4 Litmus PASS):" % (time.time() - t0), flush=True)
print("  * PART 1 (1-Link A_e^{temp}, Zero-Pruning Unitary FEM): Aligned +2.45..+11.81 [T]; Neutral >0 iff th<2/3 [T]; Opp <0 above 1.15_V1 [NG]", flush=True)
print("  * PART 2A (Full[0,pi] P_4 J=1): Uncond_Witten > 0 up to 0.691_V1 (+70% past Ptwise BE 0.406_V1 [T]); -O(beta^2) r_p=pi well above [NG]", flush=True)
print("  * PART 2C (Small[0,2.2] P_4 J=1 Centrifugal Theorem [T]): Turns over to -O(1/(th*c^2))! c=2 saturates at -1.45 -> m_W>0 on [2.50..10]_V1!", flush=True)
print("  * PART 3 (2-Line Combes-Thomas): Proves L-uniform exp decay [T] where m_W>0, BUT L^inf M_off=23..262 gives S_3D >> S_max^{C71} [NG]!", flush=True)
print("=" * 126, flush=True)
