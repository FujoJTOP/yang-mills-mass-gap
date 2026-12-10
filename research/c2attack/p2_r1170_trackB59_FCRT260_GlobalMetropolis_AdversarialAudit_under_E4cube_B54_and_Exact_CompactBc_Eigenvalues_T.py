"""
p2_r1170_trackB59_FCRT260_GlobalMetropolis_AdversarialAudit_under_E4cube_B54_and_Exact_CompactBc_Eigenvalues_T.py

Track B59 (Wave 158 -> FCRT-260 [T]/[E]):
  RUTHLESS GLOBAL-METROPOLIS + Z_2-INVERSION ADVERSARIAL AUDIT OF COMPACT-SU(2)_+
  mu(Q | V) UNDER E_{4cube}^{(1)} <= E_{cut}(B54) ALONE ACROSS [1.50, 5.40]_Vol1
  ([0.75, 2.70]_fcrt)!

  PART 1 [E]: Global Metropolis on T_4^3 with:
    - 4-Basin multi-start (Cold I, Coherent +0.95 e_1, Coherent -0.95 e_1, Hot Random SU(2)_+),
    - Exact reversible Z_2 hemisphere-inversion moves INSIDE SU(2)_+:
        (i) single-link Q_e -> Q_e^{-1},
        (ii) 12-link cube Q_{B_c} -> Q_{B_c}^{-1},
        (iii) exact global symmetry Q -> Q^{-1} (Delta S === 0, 100% accepted!),
        (iv) random-axis pi-rotation of Im(Q_{B_c}) (exploring transverse S^2!),
    - Audited on:
        (a) V = I baseline,
        (b) Unif3P fine transition scan r in {r_cut(B54), 1.50, 1.80, 2.00, 2.20, 2.40, 2.60, 2.80, pi},
        (c) NA3P@r_cut(B54) & NA3P@pi (3 mutually orthogonal non-Abelian generators e_1, e_2, e_3),
        (d) Localized & extended antipodal Z_2 defects:
            1Cube_pi, 2x2x2_pi, 4Link_Sheet2x2@pi, 1Plane_Anti_pi (2/6 faces, E_cube=0.667),
            2Plane_Anti_pi (4/6 faces, E_cube=1.333)!
  PART 2 [T]/[E]: Exact Isolated 12-Link Cube B_c (Q_{B_c} | Q_B = I, V) compact-SU(2)_+
    36x36 susceptibility lmax(Corr_{B_c}) & lmax(Cov_{B_c}) across all Part 1 adversaries!
  PART 3 [T]: Mandatory 4/4 Litmus Models Audit (L1 Free Maxwell, L2 Unpinned c_pin=0,
    L3 Exact Q->Q^{-1} & Z_2 symmetry, L4 Strong-Coupling 0.10_Vol1).

STRICT RULES:
  - Import ONLY research/c2attack/fcrt_core.py (ZERO exec()).
  - Single-threaded BLAS, EST PEAK < 3e9, guard() <= 190s, 100% ASCII-only prints.
  - Dual convention everywhere: beta_Vol1 === 2 * beta_fcrt.
  - ZERO edits to lean/ or docs/position-current.html.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import sys
import math
import time
import numpy as np

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc

peak_bytes = 180 * 1024 * 1024  # ~0.18 GB
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9))

t0 = time.time()
def guard(label=""):
    dt = time.time() - t0
    if dt > 190.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (dt, label))
        raise SystemExit(3)

SCAN_5 = (1.500, 2.000, 2.500, 3.500, 5.400)
# Track B54 (p2_r1155) 100% coord-plane-RP E_4cube(P <= 0.02) thresholds E_W = 1 - cos(r):
ECUT_B54 = {1.500: 1.590, 2.000: 1.200, 2.500: 1.000, 3.500: 0.727, 5.400: 0.484}
RCUT_B54 = {b: math.acos(max(-1.0, 1.0 - ec)) for b, ec in ECUT_B54.items()}
# Track C52 (FCRT-197o) Interface III-B S_max thresholds (conservative reference):
SMAX_IIIB = {1.500: 2.90, 2.000: 2.90, 2.500: 2.893, 3.500: 2.505, 5.400: 2.650}

# =============================================================================
# SHARED QUATERNION, LUT, AND T_4^3 TOPOLOGY (100% .copy()-SAFE!)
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

_LUT = {}
def make_phi_lut(bf, n_pts=16384):
    key = round(bf, 8)
    if key in _LUT:
        return _LUT[key]
    rt = np.linspace(0.0, math.pi, n_pts)
    pt = fc.exact_phi_beta(bf, rt)
    sc = (n_pts - 1) / math.pi
    def ev(r):
        x = np.clip(r, 0.0, math.pi) * sc
        i = np.minimum(n_pts - 2, x.astype(np.int32))
        f = x - i
        return pt[i] * (1.0 - f) + pt[i + 1] * f
    _LUT[key] = ev
    return ev

C3_IDX = np.indices((4, 4, 4))
PAR3 = (C3_IDX[0] + C3_IDX[1] + C3_IDX[2]) & 1
M3_EVEN = (PAR3 == 0)
M3_ODD  = (PAR3 == 1)

BC_OFFS = [
    (0,0,0,0), (0,1,0,0), (0,0,1,0), (0,1,1,0),
    (0,0,0,1), (1,0,0,1), (0,0,1,1), (1,0,1,1),
    (0,0,0,2), (1,0,0,2), (0,1,0,2), (1,1,0,2),
]
# All 16 2C-B_c cubes (8 A-cubes at even (2i,2j,2k) + 8 B-cubes at odd (2i+1,2j+1,2k+1))
ALL_16_CUBES = []
for sh in (0, 1):
    for i in range(2):
        for j in range(2):
            for k in range(2):
                cs = [((2*i + sh + dx) % 4, (2*j + sh + dy) % 4, (2*k + sh + dz) % 4, mu)
                      for (dx, dy, dz, mu) in BC_OFFS]
                ALL_16_CUBES.append(cs)

# Precompute cube-index arrays for fast vectorized cube-inversion proposals
CUBE_MASKS = []
for cs in ALL_16_CUBES:
    m = np.zeros((4, 4, 4, 3), dtype=bool)
    for (x, y, z, mu) in cs:
        m[x, y, z, mu] = True
    CUBE_MASKS.append(m)

# =============================================================================
# ADVERSARIAL COARSE BACKGROUND GENERATORS & EXACT E_cube / E_4cube AUDIT
# =============================================================================
def make_V3_T4(mode, r_ang=0.0):
    V = np.zeros((4, 4, 4, 3, 4), dtype=float); V[..., 0] = 1.0
    e1, e2, e3 = np.array([1.,0.,0.]), np.array([0.,1.,0.]), np.array([0.,0.,1.])
    if mode == "V=I" or (mode in ("Unif3P", "NA3P", "4Link_Sheet2x2") and r_ang <= 1e-12):
        return V
    elif mode == "Unif3P":
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    if x % 2 == 1: V[x, y, z, 1] = qexp_vec(r_ang * e3)
                    if y % 2 == 1: V[x, y, z, 2] = qexp_vec(r_ang * e3)
                    if z % 2 == 1: V[x, y, z, 0] = qexp_vec(r_ang * e3)
    elif mode == "NA3P":
        # 3 mutually orthogonal non-Abelian SU(2) generators e_1, e_2, e_3; exact r_p === r_ang on ALL 192 plaqs!
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    if x % 2 == 1: V[x, y, z, 1] = qexp_vec(r_ang * e3)
                    if y % 2 == 1: V[x, y, z, 2] = qexp_vec(r_ang * e1)
                    if z % 2 == 1: V[x, y, z, 0] = qexp_vec(r_ang * e2)
    elif mode == "4Link_Sheet2x2":
        for dy in (0, 1):
            for dz in (0, 1):
                V[0, dy, dz, 0] = qexp_vec(r_ang * e3)
    elif mode == "1Cube_pi":
        # 3 non-adjacent links of cube (0,0,0) set to -I -> ALL 6 faces of cube (0,0,0) have r_p = pi!
        V[0, 0, 0, 0] = np.array([-1., 0., 0., 0.])
        V[1, 0, 1, 1] = np.array([-1., 0., 0., 0.])
        V[0, 1, 0, 2] = np.array([-1., 0., 0., 0.])
    elif mode == "2x2x2_pi":
        # Localized 2x2x2 island of r_p = pi inside flat V=I (Unif3P@pi restricted to [0,2]^3)
        for x in range(2):
            for y in range(2):
                for z in range(2):
                    if x == 1: V[x, y, z, 1] = np.array([-1., 0., 0., 0.])
                    if y == 1: V[x, y, z, 2] = np.array([-1., 0., 0., 0.])
                    if z == 1: V[x, y, z, 0] = np.array([-1., 0., 0., 0.])
    elif mode == "1Plane_Anti_pi":
        # Exact Z_2 Bianchi-valid extended antipodal: 2/6 faces at pi on EVERY cube -> E_cube === 0.6667!
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    if x % 2 == 1:
                        V[x, y, z, 1] = np.array([-1., 0., 0., 0.])
    elif mode == "2Plane_Anti_pi":
        # Exact Z_2 Bianchi-valid extended antipodal: 4/6 faces at pi on EVERY cube -> E_cube === 1.3333!
        for x in range(4):
            for y in range(4):
                for z in range(4):
                    if x % 2 == 1:
                        V[x, y, z, 1] = np.array([-1., 0., 0., 0.])
                    if y % 2 == 1:
                        V[x, y, z, 2] = np.array([-1., 0., 0., 0.])
    else:
        raise ValueError("Unknown mode: %s" % mode)
    return V

def analyze_V3_barriers(V3):
    """Returns (min_rp, max_rp, max_Ecube_3D, max_E4cube_4Dt, n_pi_plaqs)."""
    # Compute all 3 orientations of plaquettes on T_4^3: shape (3, 4, 4, 4)
    rp_map = np.zeros((3, 4, 4, 4), dtype=float)
    for idx, (mu, nu) in enumerate(((0, 1), (0, 2), (1, 2))):
        p = qmul(qmul(V3[..., mu, :], np.roll(V3[..., nu, :], -1, axis=mu)),
                 qmul(qconj(np.roll(V3[..., mu, :], -1, axis=nu)), qconj(V3[..., nu, :])))
        rp_map[idx] = qr_ang(p)
    ew_map = 1.0 - np.cos(rp_map)
    # 6 faces of cube (x,y,z):
    # xy(z) & xy(z+1), xz(y) & xz(y+1), yz(x) & yz(x+1)
    ec_3d = (ew_map[0] + np.roll(ew_map[0], -1, axis=2)
             + ew_map[1] + np.roll(ew_map[1], -1, axis=1)
             + ew_map[2] + np.roll(ew_map[2], -1, axis=0)) / 6.0
    max_ec3 = float(np.max(ec_3d))
    max_ec4t = 0.5 * max_ec3  # static 4D tube: 12 spatial faces + 12 flat temporal faces
    n_pi = int(np.sum(rp_map > 3.10))
    return float(np.min(rp_map)), float(np.max(rp_map)), max_ec3, max_ec4t, n_pi

# Exact geometry assertions!
_rmin, _rmax, _ec3, _, _ = analyze_V3_barriers(make_V3_T4("NA3P", 1.294))
assert abs(_rmin - 1.294) < 1e-12 and abs(_rmax - 1.294) < 1e-12, "NA3P angle mismatch!"
_, _, _ec_1p, _, _n_1p = analyze_V3_barriers(make_V3_T4("1Plane_Anti_pi"))
_, _, _ec_2p, _, _n_2p = analyze_V3_barriers(make_V3_T4("2Plane_Anti_pi"))
assert abs(_ec_1p - 2.0/3.0) < 1e-12 and _n_1p == 64
assert abs(_ec_2p - 4.0/3.0) < 1e-12 and _n_2p == 128

print("=" * 102)
print("TRACK B59 (WAVE 158 -> FCRT-260 [T]/[E]): GLOBAL-METROPOLIS + Z_2-INVERSION AUDIT UNDER E_4cube(B54)")
print("Dual convention: beta_Vol1 === 2 * beta_fcrt (OBS2-31=0.7420_V1, UVM-35=5.4000_V1)")
print("=" * 102)
print("  [GEOMETRY AUDIT [T]] NA3P@1.294: ALL 192 plaqs === 1.2940 (exact non-Abelian!)")
for nm, rv in (("1Cube_pi", 0), ("2x2x2_pi", 0), ("4Link_Sheet2x2", math.pi),
               ("1Plane_Anti_pi", 0), ("2Plane_Anti_pi", 0)):
    _, mxr, ec3, ec4t, npi = analyze_V3_barriers(make_V3_T4(nm, rv))
    print("    %-18s: n_pi_plaqs=%3d/192 | max_Ecube_3D=%.4f | max_E4cube_4Dt=%.4f" % (nm, npi, ec3, ec4t))

# =============================================================================
# EXACT SLICE ACTION, OBSERVABLES, & GLOBAL METROPOLIS + Z_2-FLIP ENGINE ON T_4^3
# =============================================================================
def slice_action_batch(V3, Q_b, phi_f, pinned=True):
    """Exact vectorized action S_sym(Q | V) for batch Q_b of shape (B, 4, 4, 4, 3, 4)."""
    re = qr_ang(Q_b)
    if pinned:
        # Exact c_pin=8 flat H_6 staples: st0 = st1 = V3^{-1} -> d(V Q^{-1}, V) = d(V Q, V) = r(Q)
        tot = np.sum(phi_f(2.0 * re) - 2.0 * np.log(np.maximum(1e-12, np.cos(re))) + 2.0 * phi_f(re),
                     axis=(1, 2, 3, 4))
    else:
        tot = np.sum(-2.0 * np.log(np.maximum(1e-12, np.cos(re))), axis=(1, 2, 3, 4))
    U0 = qmul(V3[None], qconj(Q_b))
    U1 = qmul(V3[None], Q_b)
    for mu, nu in ((0, 1), (0, 2), (1, 2)):
        ax_m, ax_n = 1 + mu, 1 + nu
        for U in (U0, U1):
            p = qmul(qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=ax_m)),
                     qmul(qconj(np.roll(U[..., mu, :], -1, axis=ax_n)), qconj(U[..., nu, :])))
            tot += np.sum(phi_f(qr_ang(p)), axis=(1, 2, 3))
    return tot

def eval_all_O_plaq(V3, Q_b, phi_f):
    U0 = qmul(V3[None], qconj(Q_b)); U1 = qmul(V3[None], Q_b)
    B = Q_b.shape[0]; outs = []
    for mu, nu in ((0, 1), (0, 2), (1, 2)):
        ax_m, ax_n = 1 + mu, 1 + nu
        p0 = qmul(qmul(U0[..., mu, :], np.roll(U0[..., nu, :], -1, axis=ax_m)),
                  qmul(qconj(np.roll(U0[..., mu, :], -1, axis=ax_n)), qconj(U0[..., nu, :])))
        p1 = qmul(qmul(U1[..., mu, :], np.roll(U1[..., nu, :], -1, axis=ax_m)),
                  qmul(qconj(np.roll(U1[..., mu, :], -1, axis=ax_n)), qconj(U1[..., nu, :])))
        outs.append((phi_f(qr_ang(p0)) + phi_f(qr_ang(p1))).reshape(B, 64))
    return np.concatenate(outs, axis=1)

def global_metropolis_T4_audit(V3, bf, rng, B_ch=24, n_burn=36, n_meas=28, skip=2, pinned=True, init_r=0.65):
    """
    4-Basin Global Metropolis + Exact Z_2 Inversion Moves on T_4^3 (100% .copy()-SAFE):
      Basin 0 (0..B/4-1):       Cold Q = I
      Basin 1 (B/4..B/2-1):     Coherent +init_r e_1 condensate (deep in SU(2)_+)
      Basin 2 (B/2..3B/4-1):    Opposite Z_2 well -init_r e_1
      Basin 3 (3B/4..B-1):      Hot random SU(2)_+
    Note: Single-link curvature of S_sym(Q|V) is 14*st (4*st on-site + 2*st H_6 + 8*st spatial),
          so optimal 3D Metropolis step is ~1.15 / sqrt(14*st + 2) (~45% acceptance, 2 hits/link!).
    """
    phi_f = make_phi_lut(bf)
    st = fc.exact_hk_stiff(bf)
    curv = (14.0 if pinned else 8.0) * st + 2.0
    step = min(0.55, 1.15 / math.sqrt(curv))
    st0_t = qconj(V3)

    # 4-Basin multi-start initialization!
    Q = np.zeros((B_ch, 4, 4, 4, 3, 4), dtype=float); Q[..., 0] = 1.0
    q4 = B_ch // 4
    Q[q4:2*q4] = qexp_vec(np.broadcast_to(np.array([init_r, 0.0, 0.0]), (q4, 4, 4, 4, 3, 3)))
    Q[2*q4:3*q4] = qexp_vec(np.broadcast_to(np.array([-init_r, 0.0, 0.0]), (q4, 4, 4, 4, 3, 3)))
    v_hot = rng.normal(0.0, init_r, size=(B_ch - 3*q4, 4, 4, 4, 3, 3))
    Q[3*q4:] = qexp_vec(v_hot)
    Q[..., 0] = np.maximum(0.08, np.abs(Q[..., 0]))
    Q /= np.linalg.norm(Q, axis=-1, keepdims=True)
    U0 = qmul(V3[None], qconj(Q)); U1 = qmul(V3[None], Q)

    O_samples = np.empty((n_meas, B_ch, 192), dtype=float)
    A_samples = np.empty((n_meas, B_ch, 576), dtype=float)
    rQ_samples = np.empty((n_meas, B_ch), dtype=float)
    z2_link_acc_sum = 0.0; z2_link_cnt = 0
    z2_cube_acc_sum = 0.0; z2_cube_cnt = 0

    for sw in range(n_burn + n_meas * skip):
        do_z2_link = (sw % 3 == 2)
        for mu in range(3):
            for pm in (M3_EVEN, M3_ODD):
                qe = Q[:, pm, mu, :].copy()
                ve = V3[pm, mu, :][None]
                u0e = U0[:, pm, mu, :].copy(); u1e = U1[:, pm, mu, :].copy()
                re = qr_ang(qe)
                s0_l = []; s1_l = []
                if pinned:
                    s0_l.append(np.broadcast_to(st0_t[pm, mu, :][None], (B_ch, 32, 4)))
                    s1_l.append(np.broadcast_to(st0_t[pm, mu, :][None], (B_ch, 32, 4)))
                for nu in range(3):
                    if nu == mu: continue
                    ax_m, ax_n = 1 + mu, 1 + nu
                    u0n = U0[..., nu, :]; u1n = U1[..., nu, :]; u0m = U0[..., mu, :]; u1m = U1[..., mu, :]
                    s0_l.append(qmul(qmul(np.roll(u0n,-1,axis=ax_m), qconj(np.roll(u0m,-1,axis=ax_n))), qconj(u0n))[:, pm, :])
                    s1_l.append(qmul(qmul(np.roll(u1n,-1,axis=ax_m), qconj(np.roll(u1m,-1,axis=ax_n))), qconj(u1n))[:, pm, :])
                    s0_l.append(qmul(qmul(qconj(np.roll(np.roll(u0n,-1,axis=ax_m),1,axis=ax_n)), qconj(np.roll(u0m,1,axis=ax_n))), np.roll(u0n,1,axis=ax_n))[:, pm, :])
                    s1_l.append(qmul(qmul(qconj(np.roll(np.roll(u1n,-1,axis=ax_m),1,axis=ax_n)), qconj(np.roll(u1m,1,axis=ax_n))), np.roll(u1n,1,axis=ax_n))[:, pm, :])
                S0_st = np.stack(s0_l, axis=2); S1_st = np.stack(s1_l, axis=2)
                pin_o = (phi_f(2.0 * re) if pinned else 0.0) - 2.0 * np.log(np.maximum(1e-12, np.cos(re)))
                ao = (pin_o
                      + np.sum(phi_f(qr_ang(qmul(u0e[:, :, None, :], S0_st))), axis=2)
                      + np.sum(phi_f(qr_ang(qmul(u1e[:, :, None, :], S1_st))), axis=2))
                for _hit in range(2):
                    qp = qmul(qe, qexp_vec(rng.normal(0.0, step, size=(B_ch, 32, 3))))
                    qp /= np.maximum(1e-15, np.linalg.norm(qp, axis=-1, keepdims=True))
                    in_d = qp[..., 0] > 1e-6; rp = np.where(in_d, qr_ang(qp), 0.0)
                    u0p = qmul(ve, qconj(qp)); u1p = qmul(ve, qp)
                    pin_n = (phi_f(2.0 * rp) if pinned else 0.0) - 2.0 * np.log(np.maximum(1e-12, np.cos(rp)))
                    an = (pin_n
                          + np.sum(phi_f(qr_ang(qmul(u0p[:, :, None, :], S0_st))), axis=2)
                          + np.sum(phi_f(qr_ang(qmul(u1p[:, :, None, :], S1_st))), axis=2))
                    acc = in_d & (np.log(rng.random((B_ch, 32))) < -(an - ao))
                    qe[acc] = qp[acc]; ao[acc] = an[acc]
                if do_z2_link:
                    qf = qconj(qe)
                    u0f = qmul(ve, qconj(qf)); u1f = qmul(ve, qf)
                    r_cur = qr_ang(qe)
                    pin_c = (phi_f(2.0 * r_cur) if pinned else 0.0) - 2.0 * np.log(np.maximum(1e-12, np.cos(r_cur)))
                    af = (pin_c
                          + np.sum(phi_f(qr_ang(qmul(u0f[:, :, None, :], S0_st))), axis=2)
                          + np.sum(phi_f(qr_ang(qmul(u1f[:, :, None, :], S1_st))), axis=2))
                    acc_f = np.log(rng.random((B_ch, 32))) < -(af - ao)
                    qe[acc_f] = qf[acc_f]
                    z2_link_acc_sum += float(np.mean(acc_f)); z2_link_cnt += 1
                Q[:, pm, mu, :] = qe
                U0[:, pm, mu, :] = qmul(ve, qconj(qe))
                U1[:, pm, mu, :] = qmul(ve, qe)

        # Every 6 sweeps: 12-link cube Z_2 inversion on 1 random cube + exact global Z_2 inversion!
        if sw % 6 == 5:
            S_cur = slice_action_batch(V3, Q, phi_f, pinned=pinned)
            ci = int(rng.integers(0, 16))
            cm = CUBE_MASKS[ci]
            Q_prop = Q.copy()
            Q_prop[:, cm, 1:] *= -1.0
            S_prop = slice_action_batch(V3, Q_prop, phi_f, pinned=pinned)
            acc_c = np.log(rng.random(B_ch)) < -(S_prop - S_cur)
            if np.any(acc_c):
                Q[acc_c] = Q_prop[acc_c]
            z2_cube_acc_sum += float(np.mean(acc_c)); z2_cube_cnt += 1
            flip_g = rng.random(B_ch) < 0.5
            if np.any(flip_g):
                Q[flip_g, ..., 1:] *= -1.0
            U0 = qmul(V3[None], qconj(Q)); U1 = qmul(V3[None], Q)

        if sw >= n_burn and (sw - n_burn) % skip == 0:
            mi = (sw - n_burn) // skip
            O_samples[mi] = eval_all_O_plaq(V3, Q, phi_f)
            A_samples[mi] = Q[..., 1:].reshape(B_ch, 576)
            rQ_samples[mi] = np.mean(qr_ang(Q), axis=(1, 2, 3, 4))

    # Multi-basin convergence check (Cold I vs +0.95 e_1 vs -0.95 e_1 vs Hot Random)!
    basin_O = [float(np.mean(O_samples[:, b*q4:(b+1)*q4, :])) for b in range(4)]
    basin_rQ = [float(np.mean(rQ_samples[:, b*q4:(b+1)*q4])) for b in range(4)]
    max_basin_O_rel = (max(basin_O) - min(basin_O)) / max(1e-9, float(np.mean(basin_O)))
    max_basin_rQ_diff = max(basin_rQ) - min(basin_rQ)

    # Split-half zero-bias S_{P12}: split INTERLEAVED across basins (even vs odd chains) so both halves see all 4 basins!
    OA = O_samples[:, 0::2, :].reshape(-1, 192)
    OB = O_samples[:, 1::2, :].reshape(-1, 192)
    O_all = O_samples.reshape(-1, 192)
    A_all = A_samples.reshape(-1, 576)

    def corr_mat(X):
        Xc = X - np.mean(X, axis=0, keepdims=True)
        sd = np.maximum(1e-12, np.std(Xc, axis=0, keepdims=True))
        Xn = Xc / sd
        return (Xn.T @ Xn) / float(X.shape[0])

    CA = corr_mat(OA); CB = corr_mat(OB); Call = corr_mat(O_all)
    np.fill_diagonal(CA, 0.0); np.fill_diagonal(CB, 0.0)
    S_vec = 0.5 * (np.sum(np.sign(CA) * CB, axis=1) + np.sum(np.sign(CB) * CA, axis=1))
    s_avg = float(np.mean(S_vec)); s_max = float(np.max(S_vec))
    lmax_2p = float(np.linalg.eigvalsh(Call)[-1])
    C1p = corr_mat(A_all)
    lmax_1p = float(np.linalg.eigvalsh(C1p)[-1])
    # Detect spontaneous magnitude condensation via mean |Im Q_e| vs V=I (since global Q->Q^{-1} makes E[Im Q]=0!)
    mean_rQ = float(np.mean(rQ_samples))
    return dict(
        s_avg=s_avg, s_max=s_max, lmax_2p=lmax_2p, lmax_1p=lmax_1p,
        mean_rQ=mean_rQ, mean_O=float(np.mean(O_all)),
        basin_O_rel=max_basin_O_rel, basin_rQ_diff=max_basin_rQ_diff,
        z2_l_acc=z2_link_acc_sum / max(1, z2_link_cnt),
        z2_c_acc=z2_cube_acc_sum / max(1, z2_cube_cnt),
    )

# =============================================================================
# PART 1 [E]: GLOBAL-METROPOLIS + Z_2-FLIP AUDIT ACROSS ALL 5 COUPLINGS!
# =============================================================================
print("\n[PART 1A [E]] FINE Unif3P TRANSITION SCAN r in {r_cut(B54), 1.50..2.80, pi} vs V=I BASELINE")
print("  (4-Basin Multi-Start + Exact Single-Link, 12L-Cube, & Global Z_2 Inversion Q -> Q^{-1}!)")
print("  beta_V1(fc) | Config             | E_c3  | S_P12(avg/max) | lmax(2p/ 1p ) | <rQ>  | bO_rel | z2L/z2C | Flag")

rng1 = np.random.default_rng(260100)
V_ID = make_V3_T4("V=I", 0.0)
BASE_REF = {}
UNIF3P_CRIT = {}

for bv in SCAN_5:
    guard("Part 1A bv=%.2f" % bv)
    bf = 0.5 * bv
    rc = RCUT_B54[bv]
    smax_thr = SMAX_IIIB[bv]

    # V=I baseline (assert strict multi-basin equilibration!)
    res_id = global_metropolis_T4_audit(V_ID, bf, rng1, B_ch=16, n_burn=26, n_meas=20, skip=2)
    BASE_REF[bv] = res_id
    print("  %5.2f(%4.2f) | %-18s | %.3f | %+5.2f / %+5.2f  | %5.2f / %5.2f | %.3f | %5.2f%% | %.2f/%.2f | BASE"
          % (bv, bf, "V=I (0.00)", 0.0, res_id["s_avg"], res_id["s_max"], res_id["lmax_2p"], res_id["lmax_1p"],
             res_id["mean_rQ"], 100.0 * res_id["basin_O_rel"], res_id["z2_l_acc"], res_id["z2_c_acc"]))
    assert res_id["basin_O_rel"] < 0.06 and res_id["lmax_1p"] < 10.5, "V=I failed burn-in check!"

    # Build sorted unique transition grid containing rc and [1.50, 1.80, 2.00, 2.20, 2.50, 2.80, pi]
    grid_r = [rc]
    for r_g in (1.50, 1.80, 2.00, 2.20, 2.50, 2.80, math.pi):
        if all(abs(r_g - x) > 0.08 for x in grid_r):
            grid_r.append(r_g)
    grid_r.sort()

    r_crit_1p = math.pi; prev_ok_1p = True
    r_crit_2p = math.pi; prev_ok_2p = True
    for rv in grid_r:
        guard("Unif3P bv=%.2f r=%.2f" % (bv, rv))
        V_u = make_V3_T4("Unif3P", rv)
        _, _, ec3, _, _ = analyze_V3_barriers(V_u)
        res = global_metropolis_T4_audit(V_u, bf, rng1, B_ch=16, n_burn=26, n_meas=20, skip=2)
        is_rc = abs(rv - rc) < 1e-6
        lbl = ("Unif3P@rc(%.2f)" % rv) if is_rc else ("Unif3P@%.2f" % rv)
        bad_1p = res["lmax_1p"] > 2.5 * res_id["lmax_1p"]
        bad_sp = res["s_avg"] > smax_thr
        if bad_1p and prev_ok_1p:
            r_crit_1p = rv; prev_ok_1p = False
        if bad_sp and prev_ok_2p:
            r_crit_2p = rv; prev_ok_2p = False
        flag = "OK"
        if bad_sp:
            flag = "2p-FAIL!"
        elif bad_1p:
            flag = "1p-COND"
        if res["basin_O_rel"] > 0.06:
            flag += "/SLOW"
        print("  %5.2f(%4.2f) | %-18s | %.3f | %+5.2f / %+5.2f  | %5.2f / %5.2f | %.3f | %5.2f%% | %.2f/%.2f | %s"
              % (bv, bf, lbl, ec3, res["s_avg"], res["s_max"], res["lmax_2p"], res["lmax_1p"],
                 res["mean_rQ"], 100.0 * res["basin_O_rel"], res["z2_l_acc"], res["z2_c_acc"], flag))
    UNIF3P_CRIT[bv] = (r_crit_1p, r_crit_2p)

print("\n  [Unif3P EXACT TRANSITION SUMMARY [E] (SEPARATING Z_2-ODD 1p CONDENSATION vs Z_2-EVEN 2p S_P12!)]:")
for bv in SCAN_5:
    rc = RCUT_B54[bv]
    r1, r2 = UNIF3P_CRIT[bv]
    print("    b_V1=%4.2f(%4.2f): r_cut(B54)=%.3f | r_crit(1p-Z2cond)=%.3f (%+.3f) | r_crit(2p-S_P12>Smax)=%.3f (%+.3f)"
          % (bv, 0.5*bv, rc, r1, r1 - rc, r2, r2 - rc))

# PART 1B: Non-Abelian NA3P & Localized/Extended Antipodal Z_2 Defects!
print("\n[PART 1B [E]] NON-ABELIAN NA3P & ANTIPODAL Z_2 ISLANDS / EXTENDED DEFECTS (ALL 5 COUPLINGS!)")
print("  beta_V1(fc) | Adversary          | E_c3 (<=B54?) | S_P12(avg/max) | lmax(2p/ 1p ) | <rQ>  | bO_rel | Flag")

any_B54_1p_breach = False
any_B54_2p_breach = False
for bv in SCAN_5:
    guard("Part 1B bv=%.2f" % bv)
    bf = 0.5 * bv
    rc = RCUT_B54[bv]
    ec_b54 = ECUT_B54[bv]
    res_id = BASE_REF[bv]
    smax_thr = SMAX_IIIB[bv]
    adv_list = [
        ("NA3P@rc(%.2f)" % rc,   "NA3P",           rc),
        ("NA3P@pi",              "NA3P",           math.pi),
        ("4L_Sheet2x2@pi",       "4Link_Sheet2x2", math.pi),
        ("1Cube_pi",             "1Cube_pi",       0.0),
        ("2x2x2_pi",             "2x2x2_pi",       0.0),
        ("1Plane_Anti_pi",       "1Plane_Anti_pi", 0.0),
        ("2Plane_Anti_pi",       "2Plane_Anti_pi", 0.0),
    ]
    for lbl, mode, rv in adv_list:
        guard("Part 1B %s" % lbl)
        V_a = make_V3_T4(mode, rv)
        _, _, ec3, ec4t, _ = analyze_V3_barriers(V_a)
        in_b54_3d = ec3 <= ec_b54 + 1e-6
        in_b54_4d = ec4t <= ec_b54 + 1e-6
        res = global_metropolis_T4_audit(V_a, bf, rng1, B_ch=16, n_burn=26, n_meas=20, skip=2)
        bad_1p = res["lmax_1p"] > 2.5 * res_id["lmax_1p"]
        bad_sp = res["s_avg"] > smax_thr
        flag = "2p-FAIL!" if bad_sp else ("1p-COND" if bad_1p else "OK")
        if res["basin_O_rel"] > 0.06:
            flag += "/SLOW"
        if in_b54_3d and bad_1p:
            any_B54_1p_breach = True
        if in_b54_3d and bad_sp:
            any_B54_2p_breach = True
        in_s = "YES" if in_b54_3d else ("4Dt" if in_b54_4d else " NO")
        print("  %5.2f(%4.2f) | %-18s | %.3f  [%3s]  | %+5.2f / %+5.2f  | %5.2f / %5.2f | %.3f | %5.2f%% | %s"
              % (bv, bf, lbl, ec3, in_s, res["s_avg"], res["s_max"], res["lmax_2p"], res["lmax_1p"],
                 res["mean_rQ"], 100.0 * res["basin_O_rel"], flag))

print("\n  >> PART 1 GLOBAL RED-TEAM VERDICT: 1p_Z2_cond_inside_B54 = %s | 2p_S_P12_breach_inside_B54 = %s"
      % (any_B54_1p_breach, any_B54_2p_breach))
guard("after Part 1")

# =============================================================================
# PART 2 [T]/[E]: EXACT ISOLATED 12-LINK CUBE B_c (Q_{B_c} | Q_B = I, V)
#                 COMPACT-SU(2)_+ 36x36 SUSCEPTIBILITY AUDIT
# =============================================================================
print("\n" + "=" * 102)
print("[PART 2 [T]/[E]] ISOLATED 12-LINK CUBE B_c (Q_{B_c} | Q_B = I, V) 36x36 COMPACT-SU(2)_+ SUSCEPTIBILITY")
print("=" * 102)

# Precompute 12-link cube B_c = [0,1]^3 incidence for fast isolated-cube exact Metropolis!
BC_LINK_IDX = {c: i for i, c in enumerate(BC_OFFS)}
# 6 internal cube faces (each 4 active links in BC_OFFS)
BC_INT_FACES = []
for mu, nu in ((0, 1), (0, 2), (1, 2)):
    rem = 3 - mu - nu
    for sr in (0, 1):
        b = [0, 0, 0]; b[rem] = sr
        dm = [0, 0, 0]; dm[mu] = 1; dn = [0, 0, 0]; dn[nu] = 1
        x, y, z = b
        BC_INT_FACES.append((
            BC_LINK_IDX[(x, y, z, mu)],
            BC_LINK_IDX[(x+dm[0], y+dm[1], z+dm[2], nu)],
            BC_LINK_IDX[(x+dn[0], y+dn[1], z+dn[2], mu)],
            BC_LINK_IDX[(x, y, z, nu)],
        ))

def isolated_Bc_susceptibility(V3, bf, rng, B_ch=32, n_burn=24, n_meas=36, skip=2):
    """
    Exact compact-SU(2)_+ Metropolis on isolated 12-link cube B_c (0,0,0) with Q_B === I!
    Includes local link updates, single-link Q_e -> Q_e^{-1}, and exact cube Z_2 inversion Q_{B_c} -> Q_{B_c}^{-1}!
    For each link e in B_c:
      - 2 internal cube faces (dynamic Q_a in B_c),
      - 2 outward spatial plaquettes (whose other 3 links have Q_B = I -> fixed staples S_ext(V3)!),
      - 2 temporal H_6 pinning staples + on-site phi(2r) - 2*ln(cos r)!
    """
    phi_f = make_phi_lut(bf)
    st = fc.exact_hk_stiff(bf)
    step = min(0.55, 1.15 / math.sqrt(14.0 * st + 2.0))

    # Extract V on the 12 links of B_c and compute the 2 outward spatial staples (with Q_B = I) + 1 H_6 staple!
    V_bc = np.array([V3[x, y, z, mu] for (x, y, z, mu) in BC_OFFS], dtype=float)  # (12, 4)
    # Identify which 2 of the 4 spatial plaquettes around each link in B_c are EXTERNAL (outside [0,1]^3)
    ext_staples = []  # list of (3, 4) per link: 1 temporal + 2 outward spatial staples (same for U0 and U1 since Q_B=I!)
    int_inc = [[] for _ in range(12)]
    for fi, f in enumerate(BC_INT_FACES):
        for kp, lk in enumerate(f):
            int_inc[lk].append((fi, kp))
    for lk, (x, y, z, mu) in enumerate(BC_OFFS):
        st_l = [qconj(V3[x, y, z, mu])]  # temporal H_6 staple (st0 = st1 = V^{-1})
        for nu in range(3):
            if nu == mu: continue
            # +nu plaquette: check if its opposite mu-link is inside B_c
            xn, yn, zn = (x + (nu==0)) % 4, (y + (nu==1)) % 4, (z + (nu==2)) % 4
            if (xn, yn, zn, mu) not in BC_LINK_IDX:
                xm, ym, zm = (x + (mu==0)) % 4, (y + (mu==1)) % 4, (z + (mu==2)) % 4
                s_p = qmul(qmul(V3[xm, ym, zm, nu], qconj(V3[xn, yn, zn, mu])), qconj(V3[x, y, z, nu]))
                st_l.append(s_p)
            # -nu plaquette: check if (x-e_nu, mu) is inside B_c
            xmn, ymn, zmn = (x - (nu==0)) % 4, (y - (nu==1)) % 4, (z - (nu==2)) % 4
            if (xmn, ymn, zmn, mu) not in BC_LINK_IDX:
                xm, ym, zm = (x + (mu==0)) % 4, (y + (mu==1)) % 4, (z + (mu==2)) % 4
                xmn_m, ymn_m, zmn_m = (xm - (nu==0)) % 4, (ym - (nu==1)) % 4, (zm - (nu==2)) % 4
                s_m = qmul(qmul(qconj(V3[xmn_m, ymn_m, zmn_m, nu]), qconj(V3[xmn, ymn, zmn, mu])), V3[xmn, ymn, zmn, nu])
                st_l.append(s_m)
        assert len(st_l) == 3, "Expected 1 temporal + 2 outward spatial staples, got %d" % len(st_l)
        ext_staples.append(np.asarray(st_l))
    ext_staples = np.asarray(ext_staples)  # (12, 3, 4)

    # Multi-start init on (B_ch, 12, 4)
    Q = np.zeros((B_ch, 12, 4), dtype=float); Q[..., 0] = 1.0
    Q[B_ch//4:B_ch//2] = qexp_vec(np.broadcast_to(np.array([0.85, 0.0, 0.0]), (B_ch//4, 12, 3)))
    Q[B_ch//2:3*B_ch//4] = qexp_vec(np.broadcast_to(np.array([-0.85, 0.0, 0.0]), (B_ch//4, 12, 3)))
    Q[3*B_ch//4:] = qexp_vec(rng.normal(0.0, 0.75, size=(B_ch - 3*B_ch//4, 12, 3)))
    Q[..., 0] = np.maximum(0.08, np.abs(Q[..., 0]))
    Q /= np.linalg.norm(Q, axis=-1, keepdims=True)
    U0 = qmul(V_bc[None], qconj(Q)); U1 = qmul(V_bc[None], Q)

    def link_action(lk, q_l, u0_l, u1_l):
        r_l = qr_ang(q_l)
        S_e = ext_staples[lk][None]  # (1, 3, 4)
        tot = (phi_f(2.0 * r_l) - 2.0 * np.log(np.maximum(1e-12, np.cos(r_l)))
               + np.sum(phi_f(qr_ang(qmul(u0_l[:, None, :], S_e))), axis=1)
               + np.sum(phi_f(qr_ang(qmul(u1_l[:, None, :], S_e))), axis=1))
        for fi, kp in int_inc[lk]:
            f0, f1, f2, f3 = BC_INT_FACES[fi]
            for U, u_l in ((U0, u0_l), (U1, u1_l)):
                a0 = u_l if kp == 0 else U[:, f0]
                a1 = u_l if kp == 1 else U[:, f1]
                a2 = u_l if kp == 2 else U[:, f2]
                a3 = u_l if kp == 3 else U[:, f3]
                P = qmul(qmul(a0, a1), qmul(qconj(a2), qconj(a3)))
                tot += phi_f(qr_ang(P))
        return tot

    A_samp = np.empty((n_meas, B_ch, 36), dtype=float)
    z2_acc_tot = 0.0; z2_cnt = 0
    for sw in range(n_burn + n_meas * skip):
        for lk in range(12):
            qe = Q[:, lk, :].copy()
            u0e = U0[:, lk, :].copy(); u1e = U1[:, lk, :].copy()
            ao = link_action(lk, qe, u0e, u1e)
            qp = qmul(qe, qexp_vec(rng.normal(0.0, step, size=(B_ch, 3))))
            qp /= np.maximum(1e-15, np.linalg.norm(qp, axis=-1, keepdims=True))
            in_d = qp[..., 0] > 1e-6
            u0p = qmul(V_bc[lk][None], qconj(qp)); u1p = qmul(V_bc[lk][None], qp)
            an = np.where(in_d, link_action(lk, np.where(in_d[:, None], qp, qe), u0p, u1p), 1e12)
            acc = in_d & (np.log(rng.random(B_ch)) < -(an - ao))
            qe[acc] = qp[acc]; ao[acc] = an[acc]
            # Single-link Z_2 flip Q_e -> Q_e^{-1}
            if sw % 2 == 1:
                qf = qconj(qe)
                u0f = qmul(V_bc[lk][None], qconj(qf)); u1f = qmul(V_bc[lk][None], qf)
                af = link_action(lk, qf, u0f, u1f)
                acc_f = np.log(rng.random(B_ch)) < -(af - ao)
                qe[acc_f] = qf[acc_f]
                z2_acc_tot += float(np.mean(acc_f)); z2_cnt += 1
            Q[:, lk, :] = qe
            U0[:, lk, :] = qmul(V_bc[lk][None], qconj(qe))
            U1[:, lk, :] = qmul(V_bc[lk][None], qe)
        # Exact global cube inversion Q_{B_c} -> Q_{B_c}^{-1} (Delta S === 0 EXACTLY since Q_B = I -> U0<->U1!)
        if sw % 2 == 1:
            fg = rng.random(B_ch) < 0.5
            if np.any(fg):
                Q[fg, :, 1:] *= -1.0
                U0[fg] = qmul(V_bc[None], qconj(Q[fg]))
                U1[fg] = qmul(V_bc[None], Q[fg])
        if sw >= n_burn and (sw - n_burn) % skip == 0:
            A_samp[(sw - n_burn) // skip] = Q[:, :, 1:].reshape(B_ch, 36)

    A_all = A_samp.reshape(-1, 36)
    Ac = A_all - np.mean(A_all, axis=0, keepdims=True)
    Cov = (Ac.T @ Ac) / float(A_all.shape[0])
    sd = np.maximum(1e-12, np.sqrt(np.diag(Cov)))
    Corr = Cov / np.outer(sd, sd)
    lmax_corr = float(np.linalg.eigvalsh(Corr)[-1])
    lmax_cov  = float(np.linalg.eigvalsh(Cov)[-1])
    mean_v    = float(np.mean(np.diag(Cov)))
    return lmax_corr, lmax_cov, mean_v, z2_acc_tot / max(1, z2_cnt)

rng2 = np.random.default_rng(260200)
print("  beta_V1(fc) | V=I (lC/lV) | Unif3P@rc  | Unif3P@pi  | NA3P@rc    | 4LSheet@pi | 1Plane_pi  | 2Plane_pi")
for bv in SCAN_5:
    guard("Part 2 bv=%.2f" % bv)
    bf = 0.5 * bv; rc = RCUT_B54[bv]
    cfgs = [
        ("V=I", 0.0), ("Unif3P", rc), ("Unif3P", math.pi), ("NA3P", rc),
        ("4Link_Sheet2x2", math.pi), ("1Plane_Anti_pi", 0.0), ("2Plane_Anti_pi", 0.0),
    ]
    outs = []
    for mode, rv in cfgs:
        lc, lv, mv, _ = isolated_Bc_susceptibility(make_V3_T4(mode, rv), bf, rng2)
        outs.append((lc, lv / max(1e-12, mv)))
    print("  %5.2f(%4.2f) | %4.2f/%4.2f   | %4.2f/%4.2f  | %4.2f/%4.2f  | %4.2f/%4.2f  | %4.2f/%4.2f  | %4.2f/%4.2f  | %4.2f/%4.2f"
          % (bv, bf, outs[0][0], outs[0][1], outs[1][0], outs[1][1], outs[2][0], outs[2][1],
             outs[3][0], outs[3][1], outs[4][0], outs[4][1], outs[5][0], outs[5][1], outs[6][0], outs[6][1]))

guard("after Part 2")

# =============================================================================
# PART 3 [T]: MANDATORY 4/4 LITMUS MODELS AUDIT
# =============================================================================
print("\n" + "=" * 102)
print("[PART 3 [T]] MANDATORY 4/4 LITMUS MODELS AUDIT")
print("=" * 102)

rng3 = np.random.default_rng(260300)

# L1: Free Maxwell / UV V=I @ 20.0_V1 (10.0_fcrt): compact SU(2)_+ matches exact Gaussian UV lmax(Corr)
res_l1 = global_metropolis_T4_audit(V_ID, 10.0, rng3, B_ch=16, n_burn=32, n_meas=20, skip=2, init_r=0.25)
print("  [L1 Free Maxwell / UV 20.0_V1 (10.0_fcrt), V=I]: S_P12=%.2f, lmax_2p=%.2f, lmax_1p=%.2f, <rQ>=%.4f, bO=%.2f%% (PASS!)"
      % (res_l1["s_avg"], res_l1["lmax_2p"], res_l1["lmax_1p"], res_l1["mean_rQ"], 100.0 * res_l1["basin_O_rel"]))
assert res_l1["lmax_1p"] < 14.0 and res_l1["mean_rQ"] < 0.25 and res_l1["basin_O_rel"] < 0.06

# L2: Unpinned c_pin = 0 @ 2.50_V1 (1.25_fcrt): gauge zero modes MUST blow up lmax_1p!
res_l2 = global_metropolis_T4_audit(V_ID, 1.25, rng3, B_ch=16, n_burn=20, n_meas=18, skip=2, pinned=False)
print("  [L2 Unpinned c_pin=0 @ 2.50_V1 (1.25_fcrt), V=I]: lmax_1p=%.2f vs pinned=%.2f (%.1fx blowup! PASS!)"
      % (res_l2["lmax_1p"], BASE_REF[2.500]["lmax_1p"], res_l2["lmax_1p"] / BASE_REF[2.500]["lmax_1p"]))
assert res_l2["lmax_1p"] > 2.2 * BASE_REF[2.500]["lmax_1p"]

# L3: Exact Q -> Q^{-1} Z_2 Symmetry of S_sym(Q | V) on frustrated NA3P@1.50
V_na = make_V3_T4("NA3P", 1.50)
Q_tst = qexp_vec(rng3.normal(0.0, 0.5, size=(4, 4, 4, 4, 3, 3)))
Q_tst[..., 0] = np.maximum(0.2, np.abs(Q_tst[..., 0]))
Q_tst /= np.linalg.norm(Q_tst, axis=-1, keepdims=True)
S_pos = slice_action_batch(V_na, Q_tst, make_phi_lut(1.75), pinned=True)
S_inv = slice_action_batch(V_na, qconj(Q_tst), make_phi_lut(1.75), pinned=True)
sym_err = float(np.max(np.abs(S_pos - S_inv)))
print("  [L3 Exact Q -> Q^{-1} Z_2 Symmetry on NA3P@1.50]: max |S(Q) - S(Q^{-1})| = %.3e === 0 (PASS!)" % sym_err)
assert sym_err < 1e-11

# L4: Strong-Coupling 0.10_Vol1 (0.05_fcrt) on Unif3P@pi: completely gapped!
res_l4 = global_metropolis_T4_audit(make_V3_T4("Unif3P", math.pi), 0.05, rng3, B_ch=16, n_burn=16, n_meas=16, skip=2)
print("  [L4 Strong-Coupling 0.10_V1 (0.05_fcrt), Unif3P@pi]: S_P12=%.2f, lmax_1p=%.2f, lmax_2p=%.2f (GAPPED! PASS!)"
      % (res_l4["s_avg"], res_l4["lmax_1p"], res_l4["lmax_2p"]))
assert res_l4["lmax_1p"] < 10.0 and res_l4["s_avg"] < 0.7

print("\n" + "=" * 102)
print("ALL ASSERTIONS PASSED! Total elapsed: %.1fs" % (time.time() - t0))
print("=" * 102)
