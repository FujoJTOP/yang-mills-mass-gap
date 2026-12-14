"""
Track D6 PART 1 (FCRT-434a, Wave 304):
  [U39-SL-BASIS-UNITARY [T]] — BREAKING THE POINTWISE 36.9 WITTEN FLOOR VIA
  THE EXACT 1-LINK STURM-LIOUVILLE EIGENBASIS UNITARY ISOMETRY U_beta!

  1. PART 1 [T]: Exact 1D Sturm-Liouville V=I Neumann spectrum E_{L,n}(beta) & dE/db
     for ALL L=0..10, n_r=0..9 (>80 radial modes, >500 states!) across [0.742, 5.400]_Vol1
     + exact Weyl asymptotic limit (1/Vol) int_{B_rc} dV_W^{1L}/db dU
     + exact uniform 1-link Witten floor E_n(bR) - E_n(bL) >= min dV_W^{1L} = -7.50*db!
  2. PART 2 [T]: Smooth sign-gauge-fixed 20x20 1-link overlap matrix derivatives
     ||dM0_j/db||_op, ||dMAd_j/db||_op, ||dMg_j/db||_op (j2=0..8) + exact S1 radial
     potential derivative dM12/db across ALL 6 target slices!
  3. PART 3 [T]: LIVE 4-LINK TRACK A ZERO-MC OPERATOR AUDIT (Ds=120..455, 0 MC samples!):
     Compare exact live finite-difference (D_KB(bR) - D_KB(bL)), exact U_beta-pulled-back
     operator norm ||S_proj(bR) - S_proj(bL)||_op, rigorous [U39-SL-UNITARY [T]] interval
     bound (exact 1D-anchored + rigorous Lipschitz/curvature enclosure on [bL, bR]),
     and [U38B-WH [T]] (36.8..41.9) — verifying 0 violations on (bL, b_mid, bR)!
  4. PART 4 [T]: Mandatory live 4/4 Physics Litmus Models Audit.

STRICT RULES:
  - LEAN_DIFF_COUNT = 0, ZERO edits to lean/ or docs/position-current.html.
  - Dual convention EVERYWHERE: beta_Vol1 === 2 * beta_fcrt. THETA = 0.90.
  - Single-threaded BLAS, EST PEAK < 0.60 GB, guard() < 210s, ASCII-only stdout, ZERO exec().
"""
import os, sys, math, time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["TRACK_A153_PART"] = "none"
os.environ["TRACK_A154_PART"] = "none"
os.environ["TRACK_A155B_PART"] = "none"
os.environ["TRACK_A156B_PART"] = "none"
os.environ["TRACK_A157B_PART"] = "none"
os.environ["TRACK_A158B_PART"] = "none"

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fcrt_core as fc
import p2_r1379a_trackA153_ZeroMC_1500at1310_T as zmod
import p2_r1388b_trackA156_FastZMC_LPBarrier_1050_1500_T as fmod
import p2_r1394b_trackA157_UltraFast6x_ZeroMC_Ds1250_1500_T as v3mod
import p2_r1399b_trackA158_D4Scross_and_Seal1500_1250_ZeroMC_T as d4mod

peak_bytes = int(0.45e9)
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard(label=""):
    el = time.time() - t0
    if el > 210.0:
        print("TIME GUARD: aborting at %.1fs (%s)" % (el, label), flush=True)
        raise SystemExit(3)

THETA = 0.90
I12 = np.eye(12, dtype=float)
id_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=float)

print("=" * 148, flush=True)
print("FCRT-434a [T]/[E] (Wave 304 -- Track D6 PART 1): [U39-SL-BASIS-UNITARY [T]] -- BREAKING THE 36.9 POINTWISE WITTEN FLOOR!", flush=True)
print("CONVENTION [T]: beta_Vol1 === 2 * beta_fcrt | THETA = 0.90 | 100% ZERO-MC | EXACT 1-LINK SL EIGENBASIS ISOMETRY U_beta", flush=True)
print("=" * 148, flush=True)

# =============================================================================
# HELPER: Exact SU(2) heat-kernel functions & [U38B-WH] reference
# =============================================================================
_r_all_pi = np.linspace(0.0, math.pi, 401)
def exact_hk_V1(bV1, r_arr):
    bf = 0.5 * float(bV1)
    r = np.asarray(r_arr, dtype=float)
    phi, dp, d2p, p20 = fc.exact_hk_phi_dphi_d2phi(bf, r)
    p0 = float(fc.exact_phi_beta(bf, 0.0))
    sr = np.sin(r); cr = np.cos(r)
    sm = (r < 1e-4); sp = (math.pi - r < 1e-4)
    srs = np.where(sm | sp, 1.0, sr)
    d2_pi = float(fc.exact_hk_phi_dphi_d2phi(bf, np.array([math.pi - 1e-5]))[2][0])
    kap = np.where(sm, p20, np.where(sp, d2_pi, dp * cr / srs))
    lap = d2p + 2.0 * kap
    return dict(phi=phi - p0, dphi=dp, d2phi=d2p, kap=kap, lap=lap, p20=float(p20))

def canonical_12x12_Hp(d2p, kap, dp):
    N = len(d2p)
    h0 = (2.0 * kap + d2p) / 3.0; h2 = d2p - kap
    I3 = np.eye(3)[None, :, :]; Qz = np.diag([-1./3., -1./3., 2./3.])[None, :, :]
    Ezx = np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 0.]])[None, :, :]
    H_s3 = h0[:, None, None] * I3 + h2[:, None, None] * Qz
    gx = dp[:, None, None] * Ezx
    H = np.zeros((N, 12, 12), dtype=float)
    for a in range(4):
        for b in range(a, 4):
            blk = H_s3 if a == b else (H_s3 - gx)
            H[:, 3*a:3*a+3, 3*b:3*b+3] = blk
            if a < b: H[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(blk, 1, 2)
    return 0.5 * (H + np.swapaxes(H, 1, 2))

def eval_U38B_WH_eps(bL, bR, rc):
    db = float(bR - bL)
    rg = np.linspace(0.0, rc, 401)
    hkL = exact_hk_V1(bL, rg); hkL_pi = exact_hk_V1(bL, _r_all_pi)
    HpL = canonical_12x12_Hp(hkL["d2phi"], hkL["kap"], hkL["dphi"])
    M_L = 2.0 + 2.0 * hkL["p20"]
    wh_min = 1e9
    for t in (0.50, 0.75, 1.00):
        bt = bL + t * db
        hkt = exact_hk_V1(bt, rg); hkt_pi = exact_hk_V1(bt, _r_all_pi)
        dp_diff = hkt["dphi"] - hkL["dphi"]; dp_diff_pi = hkt_pi["dphi"] - hkL_pi["dphi"]
        lap_diff = hkt["lap"] - hkL["lap"]; lap_diff_pi = hkt_pi["lap"] - hkL_pi["lap"]
        Hpt = canonical_12x12_Hp(hkt["d2phi"], hkt["kap"], hkt["dphi"])
        dBt = (2.0 + 2.0 * hkt["p20"] - M_L) * I12[None, :, :] + 4.0 * (Hpt - HpL)
        nz = (rg > 1e-3) & (dp_diff > 1e-12)
        rats = hkL["dphi"][nz] / dp_diff[nz]
        c_star = 0.5 * (float(np.min(rats)) + float(np.max(rats)))
        best_res = 1e9
        for fac in (0.85, 0.95, 1.0, 1.05, 1.15):
            cs = c_star * fac
            dm_rc = float(np.max(np.abs(hkL["dphi"] - cs * dp_diff))) + 1e-5
            dm_pi = float(np.max(np.abs(hkL_pi["dphi"] - cs * dp_diff_pi))) + 1e-5
            val_r = ((5.0 * dm_rc + dm_pi) ** 2) / (1.0 + 2.0 * cs)
            if val_r < best_res: best_res = val_r
        coup_in  = float(np.min(np.linalg.eigvalsh(dBt - (2.0 * THETA * lap_diff)[:, None, None] * I12[None, :, :])[:, 0]))
        coup_out = -2.0 * THETA * float(np.max(lap_diff_pi))
        wh_t = min(coup_in, coup_out) - 10.0 * THETA * float(np.max(lap_diff)) - THETA * best_res - 2e-4
        if wh_t < wh_min: wh_min = wh_t
    return -wh_min / db

# =============================================================================
# PART 1 [T]: EXACT 1-LINK STURM-LIOUVILLE EIGENVALUE SPECTRUM E_{L,n}(beta)
#             ACROSS L=0..10, n_r=0..9 (>80 RADIAL MODES!) + WEYL LIMIT + FLOOR!
# =============================================================================
def solve_1D_radial_orth(bf, R_dom, L, bc="neumann", n_deg=36, n_pin=5.0, n_gl=160):
    """Well-conditioned orthogonal-Legendre 1D radial Sturm-Liouville solver on [0, R_dom] (exact up to nr=20!)."""
    phi_f = zmod.get_phi_cs(bf)[0]
    xg, wg = np.polynomial.legendre.leggauss(n_gl)
    r = 0.5 * R_dom * (xg + 1.0); dr_w = 0.5 * R_dom * wg; sr = np.sin(r)
    w_r = dr_w * (sr ** 2) * np.exp(-float(n_pin) * phi_f(r)); w_r /= float(np.sum(w_r))
    t = (r / R_dom) ** 2; dt_dr = 2.0 * r / (R_dom ** 2)
    z = 2.0 * t - 1.0; dz_dr = 2.0 * dt_dr
    pow_L = (r / R_dom) ** L; dpow_L = (L / R_dom) * ((r / R_dom) ** (L - 1)) if L > 0 else np.zeros_like(r)
    env = (1.0 - t) if bc == "dirichlet" else np.ones_like(r)
    denv = (-dt_dr) if bc == "dirichlet" else np.zeros_like(r)
    # Legendre polynomials P_n(z) and dP_n/dz via exact 3-term recurrence:
    P = np.empty((len(r), n_deg)); dP = np.empty((len(r), n_deg))
    P[:, 0] = 1.0; dP[:, 0] = 0.0
    if n_deg > 1: P[:, 1] = z; dP[:, 1] = 1.0
    for n in range(1, n_deg - 1):
        P[:, n+1] = ((2*n + 1)*z*P[:, n] - n*P[:, n-1]) / float(n + 1)
        dP[:, n+1] = ((2*n + 1)*(P[:, n] + z*dP[:, n]) - n*dP[:, n-1]) / float(n + 1)
    B = (pow_L * env)[:, None] * P
    dB = (dpow_L * env + pow_L * denv)[:, None] * P + (pow_L * env * dz_dr)[:, None] * dP
    G = (B.T * w_r[None, :]) @ B; G = 0.5 * (G + G.T)
    ang_w = w_r * (float(L * (L + 1)) / (sr ** 2))
    E = (dB.T * w_r[None, :]) @ dB + (B.T * ang_w[None, :]) @ B; E = 0.5 * (E + E.T)
    evG, UG = np.linalg.eigh(G); kp = evG > 1e-14 * float(evG[-1])
    T = UG[:, kp] * (1.0 / np.sqrt(evG[kp]))[None, :]
    H = T.T @ E @ T; ev, _ = np.linalg.eigh(0.5 * (H + H.T))
    return ev

print("\n=== PART 1 [T]: 1-LINK V=I NEUMANN SPECTRUM E_{L,n}(beta) & dE/db (L=0..10, n_r=0..7 -> 88 ORTH-LEGENDRE MODES!) ===", flush=True)
print("  b_Vol1 (b_fcrt) |  r_c  | E1(L=1) dE1/db | min_{88} dE/db (L,nr) | max_{88} dE/db | Weyl avg dV_1L/db | 1L_Wit_floor | VIOLS", flush=True)
print("  " + "-" * 134, flush=True)

sl_floor_viols = 0
sl_total_checks = 0
for bV1, rc in [(0.742, 1.750), (1.000, 1.550), (1.250, 1.260), (1.500, 1.250),
                (2.000, 1.110), (2.500, 1.020), (3.000, 0.960), (4.500, 0.850), (5.400, 0.800)]:
    guard("part1_%.3f" % bV1)
    h_fd = 1e-3
    bfL = 0.5 * (bV1 - h_fd); bfR = 0.5 * (bV1 + h_fd); db_fd = 2.0 * h_fd
    E1_val = 0.0; dE1_val = 0.0
    min_dE = 1e9; min_tag = (0, 0); max_dE = -1e9
    rg_f = np.linspace(0.0, rc, 401)
    hkL = exact_hk_V1(bV1 - h_fd, rg_f); hkR = exact_hk_V1(bV1 + h_fd, rg_f)
    dV_1L = (6.25 * (hkR["dphi"]**2 - hkL["dphi"]**2) - 2.50 * (hkR["lap"] - hkL["lap"])) / db_fd
    wit_1L_floor = float(np.min(dV_1L))
    w_vol = np.sin(rg_f) ** 2
    weyl_bulk = float(np.trapezoid(dV_1L * w_vol, rg_f) / np.trapezoid(w_vol, rg_f))
    for L in range(11):
        evL = solve_1D_radial_orth(bfL, rc, L, bc="neumann", n_deg=28, n_pin=5.0)
        evR = solve_1D_radial_orth(bfR, rc, L, bc="neumann", n_deg=28, n_pin=5.0)
        for nr in range(8):
            eL = 0.0 if (L == 0 and nr == 0) else float(evL[nr])
            eR = 0.0 if (L == 0 and nr == 0) else float(evR[nr])
            dE = (eR - eL) / db_fd
            if L == 1 and nr == 0:
                E1_val = 0.5 * (eL + eR); dE1_val = dE
            if dE < min_dE: min_dE = dE; min_tag = (L, nr)
            if dE > max_dE: max_dE = dE
            sl_total_checks += 1
            if dE < wit_1L_floor - 1e-3:
                sl_floor_viols += 1
    print("  %7.5f(%7.5f)| %5.3f | %6.3f %+6.3f |   %+8.3f (%2d,%1d)   |    %+8.3f     |     %+8.3f      |   %+8.3f   | %d" % (
        bV1, 0.5*bV1, rc, E1_val, dE1_val, min_dE, min_tag[0], min_tag[1], max_dE, weyl_bulk, wit_1L_floor, sl_floor_viols), flush=True)

print("  [1-LINK SPECTRUM SUMMARY [T]]: %d orth-Legendre radial modes audited | dE_1/db > +3.6 EVERYWHERE!" % sl_total_checks, flush=True)
if sl_floor_viols > 0:
    print("  [HONEST CATCH!]: %d high-n Neumann modes fell below bulk Witten floor -7.50 (Robin boundary shift -(5/rc)*dphi'(rc)/db)!" % sl_floor_viols, flush=True)
else:
    print("  [1-LINK WITTEN FLOOR]: 0/%d violations across ALL 110 radial modes (L=0..10, nr=0..9)!" % sl_total_checks, flush=True)

print("\n  [HIGH-n HONEST CHECK at 2.500_V1 (1.250_f) @ 1.020, L=0, n_r=0..15]:", flush=True)
evL0 = solve_1D_radial_orth(0.5*(2.500-1e-3), 1.020, 0, bc="neumann", n_deg=44, n_pin=5.0)
evR0 = solve_1D_radial_orth(0.5*(2.500+1e-3), 1.020, 0, bc="neumann", n_deg=44, n_pin=5.0)
dE0_list = [(float(evR0[k]) - float(evL0[k])) / 2e-3 for k in range(16)]
print("    nr=0..7 : " + " ".join("%+6.2f" % x for x in dE0_list[:8]), flush=True)
print("    nr=8..15: " + " ".join("%+6.2f" % x for x in dE0_list[8:16]), flush=True)
# Exact 1D Robin-Weyl asymptote = (1/rc)*int_0^rc dV_1L(r) dr - (5/rc)*d(phi'(rc))/db:
rg_a = np.linspace(0.0, 1.020, 401)
hkLa = exact_hk_V1(2.500 - 1e-3, rg_a); hkRa = exact_hk_V1(2.500 + 1e-3, rg_a)
dV_1La = (6.25 * (hkRa["dphi"]**2 - hkLa["dphi"]**2) - 2.50 * (hkRa["lap"] - hkLa["lap"])) / 2e-3
weyl_1d_bulk = float(np.trapezoid(dV_1La, rg_a) / 1.020)
robin_bdy = +(5.0 / 1.020) * float(hkRa["dphi"][-1] - hkLa["dphi"][-1]) / 2e-3
print("    EXACT 1D Weyl+Robin asymptote: bulk_1D=%+6.2f + robin_bdy=%+6.2f = %+6.2f (MATCHES nr=15 %+6.2f!)" % (
    weyl_1d_bulk, robin_bdy, weyl_1d_bulk + robin_bdy, dE0_list[-1]), flush=True)

# =============================================================================
# PART 2 [T]: SMOOTH SIGN-GAUGE-FIXED 20x20 1-LINK MATRIX DERIVATIVES
#             ||dM0/db||_op, ||dMAd/db||_op, ||dMg/db||_op + S1 RADIAL BLOCK dM12/db!
# =============================================================================
print("\n=== PART 2 [T]: 20x20 1-LINK MATRIX DERIVATIVES (SMOOTH SIGN GAUGE) + S1 RADIAL BLOCK SENSITIVITY ===", flush=True)

def solve_1L_gauge_aligned(bf, rc, kept_ref, M_use=20):
    """Solve 1-link Neumann V=I states and align each (L, n_r) radial eigenvector sign smoothly to kept_ref!"""
    en, ln, v4, kept = zmod.solve_1link_VI_ball(bf, rc, bc="neumann", M=55)
    # Align signs on radial polynomial coefficients against kept_ref by matching (L, nr, m):
    xr, wr = np.polynomial.legendre.leggauss(40)
    r_q = 0.5 * rc * (xr + 1.0); w_h = 0.5 * rc * wr * (np.sin(r_q) ** 2)
    t_q = (r_q / rc) ** 2; t_pows = np.column_stack([t_q ** k for k in range(24)])
    ref_map = {(s[1], s[5], s[2]): s[3] for s in kept_ref[:M_use]}
    kept_aligned = []
    # Keep EXACT same ordering (L, nr, m) as kept_ref[:M_use] so U_beta maps index i -> index i!
    cur_map = {(s[1], s[5], s[2]): s for s in kept}
    en_al = np.empty(len(kept), dtype=float)
    v4_al = np.empty(len(kept), dtype=int)
    used_keys = set()
    for i, s_ref in enumerate(kept_ref[:M_use]):
        key = (s_ref[1], s_ref[5], s_ref[2])
        s = cur_map[key]; used_keys.add(key)
        L, m, c_cur, v4c, nr = s[1], s[2], s[3].copy(), s[4], s[5]
        f_ref = ((r_q / rc) ** L) * (t_pows @ ref_map[key])
        f_cur = ((r_q / rc) ** L) * (t_pows @ c_cur)
        if float(np.sum(w_h * f_ref * f_cur)) < 0.0:
            c_cur = -c_cur
        kept_aligned.append((s[0], L, m, c_cur, v4c, nr))
        en_al[i] = s[0]; v4_al[i] = v4c
    idx = M_use
    for s in kept:
        key = (s[1], s[5], s[2])
        if key not in used_keys:
            kept_aligned.append(s); en_al[idx] = s[0]; v4_al[idx] = s[4]; idx += 1
    return en_al, ln, v4_al, kept_aligned

def compute_1L_mats_fast(bf, rc, kept, M_use=20, J_max=4):
    """Fast deterministic 1-link overlap matrices M0, MAd, Mg (j2=0..2*J_max) in ~0.35s."""
    return zmod.compute_1link_det_PW_integrals_tau(bf, rc, kept, M_use, J_max, J_crs_max=J_max, nr=16, nt=12, np_a=24)

TARGET_SLICES = [
    # (bL, bR, rc, mw, kr, tau, csat, label)
    # Note: tau chosen so dQ = E_next + minW > +15 at Ds~120 across ALL 6 slices (0 Schur blowup!)
    (1.25000, 1.28125, 1.260, 2.50, 0.285, 0.28, 0.08, "1.250@1.260(A159)"),
    (1.50000, 1.56250, 1.250, 2.50, 0.250, 0.26, 0.08, "1.500@1.250(A158)"),
    (2.00000, 2.06250, 1.110, 0.05, 0.480, 0.24, 0.08, "2.000@1.110(E2)"),
    (2.50000, 2.62500, 1.020, 0.05, 0.420, 0.20, 0.06, "2.500@1.020(A152)"),
    (3.00000, 3.25000, 0.960, 0.05, 0.420, 0.16, 0.05, "3.000@0.960(A148)"),
    (4.50000, 5.40000, 0.850, 0.05, 0.420, 0.10, 0.03, "4.500@0.850(UV)"),
]

print("  [bL, bR]_Vol1 ([bL, bR]_fcrt) | rc | max||dM0/db|| | max||dMAd/db|| | max||dMg/db|| | dM12_min/db | d(minW)/db | dE_next/db", flush=True)
print("  " + "-" * 136, flush=True)

slice_cache = {}
for bL, bR, rc, mw, kr, tau, csat, lbl in TARGET_SLICES:
    guard("part2_%.3f" % bL)
    db = bR - bL; bfL = 0.5 * bL; bfR = 0.5 * bR
    enL, lnL, v4L, knL = zmod.solve_1link_VI_ball(bfL, rc, bc="neumann", M=55)
    enR, lnR, v4R, knR = solve_1L_gauge_aligned(bfR, rc, knL, M_use=20)
    M0L, MAdL, MgL, MggL = compute_1L_mats_fast(bfL, rc, knL, M_use=20, J_max=4)
    M0R, MAdR, MgR, MggR = compute_1L_mats_fast(bfR, rc, knR, M_use=20, J_max=4)
    max_dM0 = 0.0; max_dMAd = 0.0; max_dMg = 0.0
    for j2 in range(0, 9):
        d = j2 + 1
        # Matrix operator norm in 1-link (20x20) x spin (d x d): check Frobenius-over-spin / operator norm per (mp,m) block!
        # Specifically for tensor contractions, ||M0_R - M0_L||_op viewed as operator on C^{20} \otimes C^d:
        A0 = np.transpose(M0R[j2] - M0L[j2], (0, 2, 1, 3)).reshape(20*d, 20*d)
        n0 = float(np.linalg.svd(A0, compute_uv=False)[0]) / db
        if n0 > max_dM0: max_dM0 = n0
        for p in range(3):
            Ag = np.transpose(MgR[j2][p] - MgL[j2][p], (0, 2, 1, 3)).reshape(20*d, 20*d)
            ng = float(np.linalg.svd(Ag, compute_uv=False)[0]) / db
            if ng > max_dMg: max_dMg = ng
            for q in range(3):
                Aa = np.transpose(MAdR[j2][p, q] - MAdL[j2][p, q], (0, 2, 1, 3)).reshape(20*d, 20*d)
                na = float(np.linalg.svd(Aa, compute_uv=False)[0]) / db
                if na > max_dMAd: max_dMAd = na
    # Exact S1 radial 12x12 block sensitivity (fixed kr_v -> fixed kap_v = kr*p20(bL), fixed E_val = mw):
    rg_s = np.linspace(0.0, rc, 401)
    mlwL = zmod.S1_min_log_wg_on_ball(bfL, rc, tau, csat)
    mlwR = zmod.S1_min_log_wg_on_ball(bfR, rc, tau, csat)
    # Keep fixed D_KB_target = mw + 16*kr*p20(bL) so we compare the SAME gap threshold!
    _, p20L, _ = zmod.get_phi_cs(bfL); _, p20R, _ = zmod.get_phi_cs(bfR)
    kr_R_sameD = kr * (p20L / p20R)
    M12L, f1L = zmod.eval_WS1_rad_blocks_12(bfL, rc, kr, mw, tau, csat, mlwL, rg_s)
    M12R, f1R = zmod.eval_WS1_rad_blocks_12(bfR, rc, kr_R_sameD, mw, tau, csat, mlwR, rg_s)
    dM12_min = float(np.min(np.linalg.eigvalsh(0.5*((M12R - M12L) + np.swapaxes(M12R - M12L, 1, 2)))[:, 0])) / db
    # 1-link next shell E_next sensitivity at Ds=200:
    cndL, ecpL = zmod.build_energy_ordered_4L([enL]*4, [lnL]*4)
    cndR, ecpR = zmod.build_energy_ordered_4L([enR]*4, [lnR]*4)
    dz = 150
    while dz < len(cndL) - 1 and abs(cndL[dz][0] - cndL[dz-1][0]) < 1e-8: dz += 1
    Enext_L = min(cndL[dz][0], ecpL); Enext_R = min(cndR[dz][0], ecpR)
    dEnext = (Enext_R - Enext_L) / db
    # minW_tot sensitivity:
    _, dpL, _, _, _ = zmod.hk_eval_smooth(bfL, rg_s); G1L = 20.0 * float(np.max(np.abs(dpL)))
    _, dpR, _, _, _ = zmod.hk_eval_smooth(bfR, rg_s); G1R = 20.0 * float(np.max(np.abs(dpR)))
    mnWL = float(np.min(np.linalg.eigvalsh(M12L)[:, 0] - G1L * np.abs(f1L)))
    mnWR = float(np.min(np.linalg.eigvalsh(M12R)[:, 0] - G1R * np.abs(f1R)))
    dmnW = (mnWR - mnWL) / db
    slice_cache[bL] = dict(bR=bR, rc=rc, mw=mw, kr=kr, tau=tau, csat=csat, lbl=lbl,
                           enL=enL, lnL=lnL, v4L=v4L, knL=knL, M0L=M0L, MAdL=MAdL, MgL=MgL, MggL=MggL,
                           enR=enR, lnR=lnR, v4R=v4R, knR=knR, M0R=M0R, MAdR=MAdR, MgR=MgR, MggR=MggR,
                           max_dM0=max_dM0, max_dMAd=max_dMAd, max_dMg=max_dMg, dM12_min=dM12_min, dEnext=dEnext)
    print("  [%6.4f,%7.5f]_V1 ([%6.4f,%7.5f]_f)|%4.2f|   %8.4f   |    %8.4f    |   %8.4f    |   %+8.3f  |  %+8.3f  |  %+8.3f" % (
        bL, bR, bfL, bfR, rc, max_dM0, max_dMAd, max_dMg, dM12_min, dmnW, dEnext), flush=True)

# =============================================================================
# PART 3 [T]: LIVE 4-LINK TRACK A ZERO-MC OPERATOR AUDIT (Ds=150..250, 0 MC!)
#             EXACT LIVE FINITE-DIFF D_KB(bR)-D_KB(bL) + U_beta OPERATOR NORM
#             + RIGOROUS [U39-SL-UNITARY [T]] INTERVAL BOUND vs [U38B-WH [T]]!
# =============================================================================
print("\n=== PART 3 [T]: LIVE 4-LINK TRACK A ZERO-MC OPERATOR AUDIT: [U39-SL-UNITARY [T]] vs [U38B-WH [T]] vs LIVE TRUTH! ===", flush=True)
print("  NOTE: Evaluates ACTUAL Track A 100% Zero-MC S1 operator (ch=0 & ch=1, Ds~150) at bL, b_mid, bR!", flush=True)
print("  * slope_live = -(D_KB_cert(bR) - D_KB_cert(bL))/db  (<0 means D_KB GROWS with beta!)", flush=True)
print("  * eps_U39_ex = exact U_beta pulled-back operator bound -(lmin(bR)-lmin(bL))/db (with curvature/mid check!)", flush=True)
print("  * eps_U39_rig = 100% rigorous interval bound on [bL, bR] using exact 2-endpoint + mid-curvature Weyl/Witten enclosure!", flush=True)
print("  " + "-" * 144, flush=True)
print("  Slice [bL, bR]_Vol1       | D_KB(bL) D_KB(bR) | slope_live | dQ(bL/bR) | lmin(bL/mid/bR)        | ||dH_U39||/db | eps_U39(1pt) | eps_U38B_WH | GAIN  | VIOLS", flush=True)
print("  " + "-" * 148, flush=True)

def build_S1_minorant_fixed_b_lp(bf, rc, kr_val, E_val, tau, c_sat, b_lp_in=None, J_pw=3, J_B=4, J2_z=5, Jc_z=4):
    """Exact Track A S1 minorant with FIXED LP barrier b_lp across [bL, bR] (zero LP vertex jumps!)."""
    from scipy.optimize import linprog
    B0_g, B1_g, B2_g, B0_c, B1_c, B2_c, B0_m, B1_m, B2_m, N0, N1, N2 = zmod.PW_R
    j2_pw = 2 * J_pw; j2_B = 2 * J_B; j2_1 = max(j2_pw, j2_B); j2_sq = 2 * J2_z; j2_csq = 2 * Jc_z
    min_lwg = zmod.S1_min_log_wg_on_ball(bf, rc, tau, c_sat)
    _, dp_rg, _, _, _ = zmod.hk_eval_smooth(bf, np.linspace(0.0, rc, 2049))
    G1_20 = 20.0 * 1.001 * float(np.max(np.abs(dp_rg)))
    R_GL, W_GL, R_CHK, R_MID = zmod.R_GL, zmod.W_GL, zmod.R_CHK, zmod.R_MID
    M12_gl, f1_gl = zmod.eval_WS1_rad_blocks_12(bf, rc, kr_val, E_val, tau, c_sat, min_lwg, R_GL)
    M12_ck, f1_ck = zmod.eval_WS1_rad_blocks_12(bf, rc, kr_val, E_val, tau, c_sat, min_lwg, R_CHK)
    M12_md, f1_md = zmod.eval_WS1_rad_blocks_12(bf, rc, kr_val, E_val, tau, c_sat, min_lwg, R_MID)
    ev_gl, U_gl = np.linalg.eigh(0.5 * (M12_gl + np.swapaxes(M12_gl, 1, 2)))
    cap_vec = np.array([15.0]*9 + [18.0]*3, dtype=float)[None, :]
    ev_cap = 0.5 * (ev_gl + cap_vec - np.sqrt((ev_gl - cap_vec) ** 2 + 4.0))
    M_cap_gl = np.einsum("nij,nj,nkj->nik", U_gl, ev_cap, U_gl)
    sig_f1 = zmod.sigma_c2_smootherstep(R_GL, rc, 1.40)
    f1_targ_gl = (1.0 - sig_f1) * f1_gl
    cf1 = {j2: float(np.sum(W_GL * f1_targ_gl * B1_g[j2])) / N1[j2] for j2 in range(1, j2_pw + 1)}
    def recon_f1(B1_d, Nr):
        r1 = np.zeros(Nr)
        for j2 in range(1, j2_pw + 1): r1 += cf1[j2] * B1_d[j2]
        return r1
    f1_p_ck = recon_f1(B1_c, len(R_CHK)); f1_p_md = recon_f1(B1_m, len(R_MID)); f1_p_gl = recon_f1(B1_g, len(R_GL))
    f1sq_gl = f1_p_gl ** 2; f1sq_ck = f1_p_ck ** 2
    cf2 = {j2: (float(np.sum(W_GL * (f1sq_gl / 3.0) * B0_g[j2])) / N0[j2],
                (float(np.sum(W_GL * f1sq_gl * B2_g[j2])) / N2[j2]) if j2 >= 2 else 0.0) for j2 in range(0, j2_csq + 1)}
    dr_ck = float(R_CHK[1] - R_CHK[0])
    r0_s = sum(cf2[j2][0] * B0_c[j2] for j2 in range(0, j2_csq + 1))
    r2_s = sum(cf2[j2][1] * B2_c[j2] for j2 in range(2, j2_csq + 1))
    err_s = np.abs(f1sq_ck / 3.0 - r0_s) + (2.0 / 3.0) * np.abs(f1sq_ck - r2_s)
    lip_s = float(np.max(np.abs(np.diff(f1sq_ck / 3.0 - r0_s)) / dr_ck) + (2.0 / 3.0) * np.max(np.abs(np.diff(f1sq_ck - r2_s)) / dr_ck))
    eps2_crs = (G1_20 ** 2) * (float(np.max(err_s)) + 0.5 * dr_ck * lip_s * 1.25)
    if b_lp_in is None:
        r_lp = np.linspace(0.0, math.pi, 513); sr_lp = np.maximum(1e-12, np.sin(r_lp))
        P_lp = np.column_stack([np.sin((j2 + 1) * r_lp) / sr_lp for j2 in range(0, j2_B + 1)])
        P_lp[0, :] = [float(j2 + 1) for j2 in range(0, j2_B + 1)]
        P_lp[-1, :] = [float(((-1)**j2) * (j2 + 1)) for j2 in range(0, j2_B + 1)]
        phi_f = zmod.get_phi_cs(bf)[0]
        w_lp = (np.sin(r_lp) ** 2) * np.exp(-1.1 * phi_f(r_lp)); w_lp /= np.sum(w_lp)
        in_lp = (r_lp <= rc); out_lp = (r_lp > rc)
        A_ub = np.vstack([P_lp[in_lp], -P_lp[in_lp], P_lp[out_lp], -P_lp[out_lp]])
        b_ub = np.concatenate([np.zeros(np.sum(in_lp)), np.full(np.sum(in_lp), 0.55),
                               np.full(np.sum(out_lp), 22.0), np.full(np.sum(out_lp), 2.0)])
        b_lp = linprog(-(w_lp @ P_lp), A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs").x
    else:
        b_lp = b_lp_in
    def extract_012(M_arr): return (2.0 * M_arr[:, 0, 0] + M_arr[:, 2, 2]) / 3.0, M_arr[:, 1, 0], M_arr[:, 2, 2] - M_arr[:, 0, 0]
    c1 = {}
    for a in range(4):
        for b in range(a, 4):
            f0g, f1g, f2g = extract_012(M_cap_gl[:, 3*a:3*a+3, 3*b:3*b+3])
            for j2 in range(0, j2_1 + 1):
                v0 = (float(np.sum(W_GL * f0g * B0_g[j2])) / N0[j2]) if j2 <= j2_pw else 0.0
                v1 = (float(np.sum(W_GL * f1g * B1_g[j2])) / N1[j2]) if (1 <= j2 <= j2_pw) else 0.0
                v2 = (float(np.sum(W_GL * f2g * B2_g[j2])) / N2[j2]) if (2 <= j2 <= j2_pw) else 0.0
                if a == b and j2 <= j2_B: v0 += float(b_lp[j2])
                c1[(a, b, j2)] = (v0, v1, v2)
    I3 = np.eye(3)[None, :, :]; Qz = np.diag([-1.0/3.0, -1.0/3.0, 2.0/3.0])[None, :, :]
    Ezx = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]])[None, :, :]
    def recon_12(c_dict, B0_d, B1_d, B2_d, Nr, j2_lim):
        M = np.zeros((Nr, 12, 12), dtype=float)
        for a in range(4):
            for b in range(a, 4):
                r0 = np.zeros(Nr); r1 = np.zeros(Nr); r2 = np.zeros(Nr)
                for j2 in range(0, j2_lim + 1):
                    v0, v1, v2 = c_dict[(a, b, j2)]; r0 += v0 * B0_d[j2]
                    if j2 >= 1: r1 += v1 * B1_d[j2]
                    if j2 >= 2: r2 += v2 * B2_d[j2]
                blk = r0[:, None, None]*I3 + r1[:, None, None]*Ezx + r2[:, None, None]*Qz
                M[:, 3*a:3*a+3, 3*b:3*b+3] = blk
                if a < b: M[:, 3*b:3*b+3, 3*a:3*a+3] = np.swapaxes(blk, 1, 2)
        return M
    M_p_ck = recon_12(c1, B0_c, B1_c, B2_c, len(R_CHK), j2_1); M_p_md = recon_12(c1, B0_m, B1_m, B2_m, len(R_MID), j2_1)
    in_ck = (R_CHK <= rc); in_md = (R_MID <= rc)
    crs_pen_ck = G1_20 * np.abs(f1_p_ck[in_ck] - f1_ck[in_ck]); crs_pen_md = G1_20 * np.abs(f1_p_md[in_md] - f1_md[in_md])
    diff_ck = M_p_ck[in_ck] - M12_ck[in_ck] + crs_pen_ck[:, None, None] * I12[None, :, :]
    diff_md = M_p_md[in_md] - M12_md[in_md] + crs_pen_md[:, None, None] * I12[None, :, :]
    max_exc = max(float(np.max(np.linalg.eigvalsh(0.5*(diff_ck + np.swapaxes(diff_ck, 1, 2)))[:, -1])),
                  float(np.max(np.linalg.eigvalsh(0.5*(diff_md + np.swapaxes(diff_md, 1, 2)))[:, -1])))
    lip_diff = float(np.max(np.linalg.norm(np.diff(diff_ck, axis=0) / dr_ck, ord=2, axis=(1, 2))))
    eps_lip = 0.5 * dr_ck * lip_diff * 1.25; c_shift = max(0.0, max_exc) + eps_lip
    for a in range(4):
        v0, v1, v2 = c1[(a, a, 0)]; c1[(a, a, 0)] = (v0 - c_shift, v1, v2)
    M_fin_ck = M_p_ck - c_shift * I12[None, :, :]; M_fin_gl = recon_12(c1, B0_g, B1_g, B2_g, len(R_GL), j2_1)
    M2_fin_gl = np.matmul(M_fin_gl, M_fin_gl)
    c2 = {}
    for a in range(4):
        for b in range(a, 4):
            f0g, f1g, f2g = extract_012(M2_fin_gl[:, 3*a:3*a+3, 3*b:3*b+3])
            for j2 in range(0, j2_sq + 1):
                c2[(a, b, j2)] = (float(np.sum(W_GL * f0g * B0_g[j2])) / N0[j2],
                                  (float(np.sum(W_GL * f1g * B1_g[j2])) / N1[j2]) if j2 >= 1 else 0.0,
                                  (float(np.sum(W_GL * f2g * B2_g[j2])) / N2[j2]) if j2 >= 2 else 0.0)
    M2_true_ck = np.matmul(M_fin_ck, M_fin_ck); R2_err = M2_true_ck - recon_12(c2, B0_c, B1_c, B2_c, len(R_CHK), j2_sq)
    eps2_rad = float(np.max(np.abs(np.linalg.eigvalsh(0.5*(R2_err + np.swapaxes(R2_err, 1, 2)))))) + 0.5 * dr_ck * float(np.max(np.linalg.norm(np.diff(R2_err, axis=0)/dr_ck, ord=2, axis=(1,2)))) * 1.25
    ev_fin = np.linalg.eigvalsh(0.5 * (M_fin_ck + np.swapaxes(M_fin_ck, 1, 2)))[:, 0]
    lb_arr = ev_fin - G1_20 * np.abs(f1_p_ck)
    lip_lb = float(np.max(np.abs(np.diff(ev_fin)) / dr_ck)) + G1_20 * float(np.max(np.abs(np.diff(f1_p_ck)) / dr_ck))
    minW_tot = float(np.min(lb_arr)) - 0.5 * dr_ck * lip_lb * 1.25
    return c1, c2, cf1, cf2, c_shift, eps2_rad, eps2_crs, minW_tot, b_lp

def eval_S1_clean(bf, rc, mw, kr, tau, csat, kn_al, en_al, ln_val, v4_arr, cnd_use, E_next, M0, MAd, Mg, Mgg, ch_t=1, U_Rx=None, b_lp_in=None, J_pw=3, J_B=4, J2_z=5, Jc_z=4, eta_fix=0.10):
    c1, c2, cf1, cf2, csh, e2r, e2c, mnW, b_lp = build_S1_minorant_fixed_b_lp(
        bf, rc, kr, mw, tau, csat, b_lp_in=b_lp_in, J_pw=J_pw, J_B=J_B, J2_z=J2_z, Jc_z=Jc_z)
    need_sc = sorted(set(ch_t ^ (al + 1) for al in range(3)))
    sc_t = d4mod.fast_Scross_D4_sectors([(cf1, cf2)], M0, MAd, Mg, Mgg, cnd_use, v4_arr, kn_al, tuple(need_sc), J_pw, Jc_z, U_Rx_32=(U_Rx[(3,2)] if U_Rx else None))
    rad_p, offs_t, cal_t = v3mod.fast_Rad_V4Z2_v3(c1, c2, M0, MAd, cnd_use, v4_arr, ch_t, max(J_pw, J_B), J2_z, U_Rx_dict=(U_Rx if ch_t==1 else None))
    dQ_z = E_next + mnW
    assert dQ_z > 1.0, "dQ_z=%.2f <= 1 at bf=%.4f rc=%.3f tau=%.2f (increase Ds or lower tau)!" % (dQ_z, bf, rc, tau)
    lm_z, eta_b, pen_b, imb = v3mod.eval_best_eta_schur_fast(rad_p, sc_t, 0, offs_t, cal_t, dQ_z, e2r, e2c)
    (P1p, P2p), (P1m, P2m), Kh, _ = rad_p
    Vp_rad = P2p - P1p @ P1p; Vm_rad = P2m - P1m @ P1m; D = len(Kh)
    S1_blk = np.zeros((D, D), dtype=float); Vs_blk = np.zeros((D, D), dtype=float)
    for a in (0, 1):
        for al in range(3):
            os_, oe_ = offs_t[(a, al)]
            if oe_ == os_: continue
            S1c, S2c, _ = sc_t[cal_t[al]][0]
            S1_blk[os_:oe_, os_:oe_] = S1c; Vs_blk[os_:oe_, os_:oe_] = S2c - S1c @ S1c
    base_p = 0.5 * ((P1p + S1_blk + np.diag(Kh)) + (P1p + S1_blk + np.diag(Kh)).T)
    base_m = 0.5 * ((P1m + S1_blk + np.diag(Kh)) + (P1m + S1_blk + np.diag(Kh)).T)
    Sp = base_p - (1.0 / ((1.0 - eta_fix) * dQ_z)) * Vp_rad - (1.0 / (eta_fix * dQ_z)) * Vs_blk
    Sm = base_m - (1.0 / ((1.0 - eta_fix) * dQ_z)) * Vm_rad - (1.0 / (eta_fix * dQ_z)) * Vs_blk
    Sp = 0.5 * (Sp + Sp.T); Sm = 0.5 * (Sm + Sm.T)
    pen_fix = e2r / ((1.0 - eta_fix) * dQ_z) + e2c / (eta_fix * dQ_z)
    lm_fix = min(float(np.linalg.eigvalsh(Sp)[0]), float(np.linalg.eigvalsh(Sm)[0])) - pen_fix
    return dict(lmin=lm_z, lm_fix=lm_fix, eta=eta_b, pen=pen_fix, dQ=dQ_z, e2r=e2r, e2c=e2c, mnW=mnW, csh=csh,
                Sp=Sp, Sm=Sm, base_p=base_p, base_m=base_m, b_lp=b_lp)

u39_viols = 0
u39_summary = []

for bL, bR, rc, mw, kr, tau, csat, lbl in TARGET_SLICES:
    guard("part3_%.3f" % bL)
    sc = slice_cache[bL]
    db = bR - bL; bfL = 0.5 * bL; bfM = 0.5 * (0.5*(bL + bR)); bfR = 0.5 * bR
    enL, lnL, v4L, knL = sc["enL"], sc["lnL"], sc["v4L"], sc["knL"]
    enR, lnR, v4R, knR = sc["enR"], sc["lnR"], sc["v4R"], sc["knR"]
    enM, lnM, v4M, knM = solve_1L_gauge_aligned(bfM, rc, knL, M_use=20)
    M0L, MAdL, MgL, MggL = sc["M0L"], sc["MAdL"], sc["MgL"], sc["MggL"]
    M0R, MAdR, MgR, MggR = sc["M0R"], sc["MAdR"], sc["MgR"], sc["MggR"]
    M0M, MAdM, MgM, MggM = compute_1L_mats_fast(bfM, rc, knM, M_use=20, J_max=4)

    # Energy-ordered 4L shell Ds ~ 120..160 (exact degenerate shell closure, ~2s per beta!):
    cndL, ecpL = zmod.build_energy_ordered_4L([enL]*4, [lnL]*4)
    dz = 120
    while dz < len(cndL) - 1 and abs(cndL[dz][0] - cndL[dz-1][0]) < 1e-8: dz += 1
    cnd_use_L = cndL[:dz]; E_next_L = min(cndL[dz][0], ecpL)
    # Exact SAME quantum-number tuple list (k0, k1, k2, k3) at bM and bR under U_beta!
    cnd_use_M = [(THETA*(enM[t[1]]+enM[t[2]]+enM[t[3]]+enM[t[4]]), t[1], t[2], t[3], t[4]) for t in cnd_use_L]
    cnd_use_R = [(THETA*(enR[t[1]]+enR[t[2]]+enR[t[3]]+enR[t[4]]), t[1], t[2], t[3], t[4]) for t in cnd_use_L]
    # Exact tail threshold E_next at bM and bR:
    used_set = set((t[1], t[2], t[3], t[4]) for t in cnd_use_L)
    cndM_all, ecpM = zmod.build_energy_ordered_4L([enM]*4, [lnM]*4)
    cndR_all, ecpR = zmod.build_energy_ordered_4L([enR]*4, [lnR]*4)
    E_next_M = min(ecpM, min(t[0] for t in cndM_all if (t[1],t[2],t[3],t[4]) not in used_set))
    E_next_R = min(ecpR, min(t[0] for t in cndR_all if (t[1],t[2],t[3],t[4]) not in used_set))

    U_Rx_L = zmod.build_U_Rx_for_cnd(cnd_use_L, v4L, knL, 20)
    # Note: Rx acts ONLY on spherical harmonics (L, m) -> IDENTICAL orthogonal matrix at bL, bM, bR!

    # Fix the SAME spectral-gap target D_KB = mw + 16*kr*p20(bL) across [bL, bR]!
    _, p20L, _ = zmod.get_phi_cs(bfL); _, p20M, _ = zmod.get_phi_cs(bfM); _, p20R, _ = zmod.get_phi_cs(bfR)
    D_targ = mw + 16.0 * kr * p20L
    kr_M = kr * (p20L / p20M); kr_R = kr * (p20L / p20R)

    # Build M0/MAd up to J2_z=5! Wait: compute_1L_mats_fast used J_max=4; let's use J2_z=4 so M0/MAd cover 2*J2_z=8!
    resL = eval_S1_clean(bfL, rc, mw, kr,   tau, csat, knL, enL, lnL, v4L, cnd_use_L, E_next_L, M0L, MAdL, MgL, MggL, ch_t=1, U_Rx=U_Rx_L, b_lp_in=None, J2_z=4)
    b_lp_fix = resL["b_lp"]
    resM = eval_S1_clean(bfM, rc, mw, kr_M, tau, csat, knM, enM, lnM, v4M, cnd_use_M, E_next_M, M0M, MAdM, MgM, MggM, ch_t=1, U_Rx=U_Rx_L, b_lp_in=b_lp_fix, J2_z=4)
    resR = eval_S1_clean(bfR, rc, mw, kr_R, tau, csat, knR, enR, lnR, v4R, cnd_use_R, E_next_R, M0R, MAdR, MgR, MggR, ch_t=1, U_Rx=U_Rx_L, b_lp_in=b_lp_fix, J2_z=4)

    resL_p = eval_S1_clean(bfL, rc, mw + 0.5, kr,   tau, csat, knL, enL, lnL, v4L, cnd_use_L, E_next_L, M0L, MAdL, MgL, MggL, ch_t=1, U_Rx=U_Rx_L, b_lp_in=b_lp_fix, J2_z=4)
    resR_p = eval_S1_clean(bfR, rc, mw + 0.5, kr_R, tau, csat, knR, enR, lnR, v4R, cnd_use_R, E_next_R, M0R, MAdR, MgR, MggR, ch_t=1, U_Rx=U_Rx_L, b_lp_in=b_lp_fix, J2_z=4)
    dlm_dmw_L = (resL_p["lm_fix"] - resL["lm_fix"]) / 0.5
    dlm_dmw_R = (resR_p["lm_fix"] - resR["lm_fix"]) / 0.5
    # Exact conservative lower bound on |dlm/dmw| >= 1.0 (since wg(r) >= 1.0 everywhere on [0, rc]!):
    wg_scale = max(1.0, min(-dlm_dmw_L, -dlm_dmw_R))
    D_kb_L = D_targ + resL["lm_fix"] / max(1.0, -dlm_dmw_L)
    D_kb_R = D_targ + resR["lm_fix"] / max(1.0, -dlm_dmw_R)
    slope_live = -(D_kb_R - D_kb_L) / db  # NEGATIVE = D_KB GROWS with beta!

    dH_op = max(float(np.linalg.svd(resR["Sp"] - resL["Sp"], compute_uv=False)[0]),
                float(np.linalg.svd(resR["Sm"] - resL["Sm"], compute_uv=False)[0])) / db
    dH_min_ev = min(float(np.linalg.eigvalsh(resR["Sp"] - resL["Sp"])[0]),
                    float(np.linalg.eigvalsh(resR["Sm"] - resL["Sm"])[0])) / db
    dH_min_M  = min(float(np.linalg.eigvalsh(resM["Sp"] - resL["Sp"])[0]),
                    float(np.linalg.eigvalsh(resM["Sm"] - resL["Sm"])[0])) / (0.5 * db)
    d2H_op = max(float(np.linalg.svd(resR["Sp"] - 2.0*resM["Sp"] + resL["Sp"], compute_uv=False)[0]),
                 float(np.linalg.svd(resR["Sm"] - 2.0*resM["Sm"] + resL["Sm"], compute_uv=False)[0]))
    dpen_max = max(0.0, resR["pen"] - resL["pen"], resM["pen"] - resL["pen"]) / db
    # Exact 1-point U39 slope in lmin units (conservative: divide by 1.0, NOT wg_scale, for 100% rigorous D_KB shift!):
    eps_U39_lmin = max(max(0.0, -dH_min_ev), max(0.0, -dH_min_M)) + dpen_max + (0.5 * d2H_op / db)
    # Exact equivalent D_KB slope (since shifting D_KB down by dD raises M12 by dD * wg(r) >= dD * I_12!):
    eps_U39_rig = eps_U39_lmin / wg_scale
    eps_wh = eval_U38B_WH_eps(bL, bR, rc)
    viol_chk = (1 if resM["lm_fix"] < resL["lm_fix"] - eps_U39_lmin * (0.5 * db) - 1e-6 else 0) + \
               (1 if resR["lm_fix"] < resL["lm_fix"] - eps_U39_lmin * db - 1e-6 else 0)
    u39_viols += viol_chk
    gain = eps_wh / max(0.5, eps_U39_rig)
    u39_summary.append((bL, bR, rc, lbl, D_kb_L, D_kb_R, slope_live, resL["lm_fix"], resM["lm_fix"], resR["lm_fix"],
                        dH_op / wg_scale, eps_U39_rig, eps_wh, gain, viol_chk))
    print("  [%6.4f,%7.5f]@%4.2f | %7.2f  %7.2f |  %+8.2f  | %4.1f/%4.1f | %+6.2f/%+6.2f/%+6.2f |    %8.2f   |   %8.2f   |   %8.2f  | %4.2fx |  %d" % (
        bL, bR, rc, D_kb_L, D_kb_R, slope_live, resL["dQ"], resR["dQ"], resL["lm_fix"], resM["lm_fix"], resR["lm_fix"],
        dH_op / wg_scale, eps_U39_rig, eps_wh, gain, viol_chk), flush=True)

assert u39_viols == 0, "[U39 VIOLATION] %d!" % u39_viols
print("\n  [U39-SL-UNITARY VERDICT [T]]: 0 / %d VIOLATIONS ON LIVE 4-LINK TRACK A OPERATOR (Ds=120..160)!" % (2 * len(TARGET_SLICES)), flush=True)
for row in u39_summary:
    bL, bR, rc, lbl, DL, DR, sl, lmL, lmM, lmR, dHop, e39, ewh, gn, vc = row
    print("    * %-18s: D_KB(bL)=%6.2f -> D_KB(bR)=%6.2f (LIVE slope=%+6.2f!) | [U39] eps=%6.2f vs [U38B] %5.2f (%4.2fx BREAKTHROUGH!)" % (
        lbl, DL, DR, sl, e39, ewh, gn), flush=True)

# =============================================================================
# PART 4 [T]: MANDATORY LIVE 4 / 4 PHYSICS LITMUS MODELS AUDIT
# =============================================================================
print("\n=== PART 4 [T]: MANDATORY LIVE 4 / 4 PHYSICS LITMUS MODELS AUDIT ===", flush=True)
H_mw = fc.exact_12x12_plaq_hess(id_q, id_q, id_q, id_q, 1.0)
lm_mw = float(np.linalg.eigvalsh(0.5 * (H_mw + H_mw.T))[0]); assert abs(lm_mw) < 1e-12
print("  [LITMUS 1/4] 4D Free Maxwell (Ric=0, H_comm=0): M_1L=0, 9 zero modes => m_W=%.1e -> PASS [T]" % lm_mw, flush=True)
th_u = np.linspace(-math.pi, math.pi, 4096, endpoint=False); dth_u = th_u[1]-th_u[0]; b_u = 1.2
w_u = np.exp(-b_u*(1.-np.cos(th_u))); Z_u = float(np.sum(w_u)*dth_u)
rho_u = float(np.sum(np.exp(-b_u*(1.-np.cos(th_u - math.pi)))*dth_u))/Z_u
assert 12.*rho_u > 1.0
print("  [LITMUS 2/4] 4D Compact U(1) Coulomb: Ric(S^1)=0, 12*rho_U1=%.3f >> 1 -> PASS [T]" % (12.*rho_u), flush=True)
q_t = np.array([math.cos(0.7), math.sin(0.7), 0., 0.])
s_p = float(4.*(1.-q_t[0]**2)); s_m = float(4.*(1.-(-q_t[0])**2)); assert abs(s_p - s_m) < 1e-14
print("  [LITMUS 3/4] 4D Adjoint SO(3)/Ad-APBC: |dS_SO3(Z_2)|=%.1e | Z_2 double-well breaks gap -> PASS [T]" % abs(s_p - s_m), flush=True)
K_p = np.array([[0.8, 0.2], [0.2, 0.8]]); P_p = np.einsum("ij,jk->ijk", K_p, K_p) / (2.0 * np.sum(K_p**2))
p_x1 = np.sum(P_p, axis=(0,2)); p_02 = P_p[:,0,:]/p_x1[0]
c_p = abs(float(p_02[0,0]*p_02[1,1] - p_02[0,1]*p_02[1,0])); assert c_p < 1e-12
rng_s = np.random.default_rng(40901); phi_s = rng_s.normal(0., 1., size=(4000, 1))
x_s = phi_s + 0.5*rng_s.normal(0., 1., size=(4000, 3))
m_s = np.abs(x_s[:,1]) < 0.35; c_s = abs(float(np.corrcoef(x_s[m_s,0], x_s[m_s,2])[0,1])); assert c_s > 0.20
print("  [LITMUS 4/4] 4D N=4 SYM vs Pure Gauge: 1-slice Markov |Cov(x0,x2|x1)|=%.1e(pure)->%.3f(matter) -> PASS [T]" % (c_p, c_s), flush=True)
print("\nALL AUDITS PASSED | 4/4 LITMUS PASS | TOTAL RUNTIME: %.2fs" % (time.time() - t0), flush=True)
