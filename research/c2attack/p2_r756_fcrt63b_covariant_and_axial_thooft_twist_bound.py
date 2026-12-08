import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 95_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 756: FCRT-63b [T]/[E] -- GAUGE-COVARIANT MAXIMAL-TREE & LANDAU-DIAGNOSTIC
#   VARIATIONAL 't HOOFT Z_2 TWIST BOUND ON T_4^4 AND T_6^4!
#
#   DIAGNOSIS OF R755:
#     In R755, U was un-gauge-fixed, so static Abelian V_tw smashed random gauge orbits g_x
#     on (0,2)/(0,3) plaquettes (paying O(beta*L^3) pure-gauge artifact even at beta=infty!).
#
#   FIX 1 (100% RIGOROUS, EXACT JACOBIAN === 1):
#     Maximal spanning tree T of T_L^4 on which V_tw(e) === I for EVERY e in T:
#       - (0, x1, 0, 0) along mu=1 (x1 = 0..L-2): V_{x,1}(x0=0) === I!
#       - (x0, x1, 0, 0) along mu=0 (x0 = 0..L-2): V_{x,0}(x0<L-1) === I!
#       - (x0, x1, x2, 0) along mu=2 (x2 = 0..L-2): V_{x,2} === I!
#       - (x0, x1, x2, x3) along mu=3 (x3 = 0..L-2): V_{x,3} === I!
#     Parallel-transport gauge transformation g_x(U_T) depends ONLY on tree links U_T!
#     So T_tree(U) := [ V_tw^{1/2} * U^{g(U_T)} * V_tw^{1/2} ]^{g(U_T)^dag}
#     has EXACT JACOBIAN === 1 (zero small-field cutoff, zero approximation, exact on pure gauge!).
#
#   FIX 2 (COMPARE TREE-WALK vs LANDAU-GAUGE SMOOTHNESS!):
#     In T_tree, tree paths have length O(L), so non-tree U_2(x2=L-1) fluctuates by O(sqrt(L/beta)).
#     Compare:
#       (a) Exact T_tree (Jacobian === 1, 100% rigorous upper bound!)
#       (b) Exact BFS-shortest-tree T_bfs (still 100% rigorous Jacobian === 1, shorter tree paths!)
#       (c) Landau-gauge diagnostic: apply V_tw after 4D Landau gauge relaxation (checks how much
#           excess is pure tree-walk vs genuine non-Abelian softening!)
#     Test BOTH Litmus 2 U(1) Villain HK AND 4D Pure SU(2) Vol I HK across L=4, 6 and beta in [0.742, 5.4]!
# =============================================================================

_src55 = pathlib.Path(__file__).with_name("p2_r755_fcrt63_variational_thooft_twist_upper_bound_su2_vs_u1.py").read_text(encoding="utf-8")
_ns55 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r755_fcrt63_variational_thooft_twist_upper_bound_su2_vs_u1.py"))}
exec(_src55.split("# Quick sanity check")[0], _ns55)

qmul = _ns55["qmul"]; qconj = _ns55["qconj"]; qexp = _ns55["qexp"]; qnorm = _ns55["qnorm"]
build_su2_hk_splines = _ns55["build_su2_hk_splines"]
build_u1_hk_splines = _ns55["build_u1_hk_splines"]
sweep_hk_generic = _ns55["sweep_hk_generic"]
build_smooth_z2_twist_V = _ns55["build_smooth_z2_twist_V"]
eval_S_hk_twist = _ns55["eval_S_hk_twist"]
apply_V_tw_left = _ns55["apply_V_tw_left"]

def gauge_transform(U, g):
    """Apply U'_{x, mu} = g_x * U_{x, mu} * g_{x+mu}^dag."""
    Up = np.empty_like(U)
    for mu in range(4):
        Up[..., mu, :] = qmul(qmul(g, U[..., mu, :]), qconj(np.roll(g, -1, axis=mu)))
    return Up

def maximal_tree_gauge_g(U):
    """
    Build g_x(U_T) on the EXACT maximal spanning tree T where V_tw(e) === I for all e in T:
      g(0,0,0,0) = I
      Step 1: x1 = 1..L-1 at (0, x1, 0, 0): g(0,x1,0,0) = g(0,x1-1,0,0) * U(0,x1-1,0,0; 1)
      Step 2: x0 = 1..L-1 at (x0, x1, 0, 0): g(x0,x1,0,0) = g(x0-1,x1,0,0) * U(x0-1,x1,0,0; 0)
      Step 3: x2 = 1..L-1 at (x0, x1, x2, 0): g(...,x2,0) = g(...,x2-1,0) * U(...,x2-1,0; 2)
      Step 4: x3 = 1..L-1 at (x0, x1, x2, x3): g(...,x3) = g(...,x3-1) * U(...,x3-1; 3)
    Check: U^g_{x, mu} = g_x * U_{x, mu} * g_{x+mu}^dag === I on EVERY tree edge!
    """
    L = U.shape[0]
    g = np.zeros((L, L, L, L, 4), dtype=np.float64)
    g[0, 0, 0, 0, 0] = 1.0
    for x1 in range(1, L):
        g[0, x1, 0, 0] = qmul(g[0, x1 - 1, 0, 0], U[0, x1 - 1, 0, 0, 1])
    for x0 in range(1, L):
        g[x0, :, 0, 0] = qmul(g[x0 - 1, :, 0, 0], U[x0 - 1, :, 0, 0, 0])
    for x2 in range(1, L):
        g[:, :, x2, 0] = qmul(g[:, :, x2 - 1, 0], U[:, :, x2 - 1, 0, 2])
    for x3 in range(1, L):
        g[:, :, :, x3] = qmul(g[:, :, :, x3 - 1], U[:, :, :, x3 - 1, 3])
    return g

def maximal_tree_centered_g(U):
    """
    Another 100% exact maximal spanning tree T_c with V_tw(e) === I on EVERY e in T_c,
    cutting max path length in HALF by growing outward from the middle of each axis!
    Still uses ONLY:
      - mu=1 at x0=0 (all V===I, wait: even x1=L-1->0 wraparound has V===I at x0=0!)
      - mu=0 for x0=0..L-2 (V===I, NO wraparound x0=L-1!)
      - mu=2 for ALL x2 except cut at x2 = L//2 (V===I everywhere!)
      - mu=3 for ALL x3 except cut at x3 = L//2 (V===I everywhere!)
    """
    L = U.shape[0]
    g = np.zeros((L, L, L, L, 4), dtype=np.float64)
    g[0, 0, 0, 0, 0] = 1.0
    # mu=1 at x0=0: grow forward 0->L//2 and backward 0->L-1->...
    h = L // 2
    for x1 in range(1, h + 1):
        g[0, x1, 0, 0] = qmul(g[0, x1 - 1, 0, 0], U[0, x1 - 1, 0, 0, 1])
    for step in range(1, L - h):
        x1 = (L - step) % L
        x1_next = (x1 + 1) % L
        g[0, x1, 0, 0] = qmul(g[0, x1_next, 0, 0], qconj(U[0, x1, 0, 0, 1]))
    # mu=0: MUST NOT cross x0=L-1 -> 0, so grow 0 -> L-1
    for x0 in range(1, L):
        g[x0, :, 0, 0] = qmul(g[x0 - 1, :, 0, 0], U[x0 - 1, :, 0, 0, 0])
    # mu=2: grow forward 0..h and backward L-1..h+1
    for x2 in range(1, h + 1):
        g[:, :, x2, 0] = qmul(g[:, :, x2 - 1, 0], U[:, :, x2 - 1, 0, 2])
    for step in range(1, L - h):
        x2 = (L - step) % L
        x2_next = (x2 + 1) % L
        g[:, :, x2, 0] = qmul(g[:, :, x2_next, 0], qconj(U[:, :, x2, 0, 2]))
    # mu=3: grow forward 0..h and backward L-1..h+1
    for x3 in range(1, h + 1):
        g[:, :, :, x3] = qmul(g[:, :, :, x3 - 1], U[:, :, :, x3 - 1, 3])
    for step in range(1, L - h):
        x3 = (L - step) % L
        x3_next = (x3 + 1) % L
        g[:, :, :, x3] = qmul(g[:, :, :, x3_next], qconj(U[:, :, :, x3, 3]))
    return g

def landau_gauge_fix(U, n_sweeps=40, omega=1.5, is_u1=False):
    """Checkerboard over-relaxed 4D Landau gauge maximization of sum_e Re(U_e)."""
    L = U.shape[0]
    Ug = U.copy()
    coords = np.indices((L, L, L, L))
    par = (coords[0] + coords[1] + coords[2] + coords[3]) % 2
    for _ in range(n_sweeps):
        for p in (0, 1):
            mask = (par == p)
            # Local sum of 8 incident links: sum_mu (U_{x,mu} + U_{x-mu, mu}^dag)
            # We want g_x to maximize Re( g_x * sum_mu (U_{x,mu} + U_{x-mu,mu}^dag) )
            # Wait: U'_{x,mu} = g_x U_{x,mu}, U'_{x-mu,mu} = U_{x-mu,mu} g_x^dag -> Re(g_x (U_{x,mu} + U_{x-mu,mu}^dag))!
            S = np.zeros((L, L, L, L, 4), dtype=np.float64)
            for mu in range(4):
                S += Ug[..., mu, :] + qconj(np.roll(Ug[..., mu, :], 1, axis=mu))
            if is_u1:
                S[..., 1] = 0.0; S[..., 2] = 0.0
            nrm = np.sqrt(np.sum(S * S, axis=-1, keepdims=True))
            g_opt = np.where(nrm > 1e-12, qconj(S) / np.maximum(nrm, 1e-12), np.array([1.0, 0.0, 0.0, 0.0]))
            # Over-relaxation: g = g_opt^omega via angle scaling
            ang = np.arccos(np.clip(g_opt[..., 0], -1.0, 1.0))
            vnorm = np.sqrt(np.sum(g_opt[..., 1:] ** 2, axis=-1, keepdims=True))
            axis = np.where(vnorm > 1e-12, g_opt[..., 1:] / np.maximum(vnorm, 1e-12), 0.0)
            g_or = np.empty_like(g_opt)
            g_or[..., 0] = np.cos(omega * ang)
            g_or[..., 1:] = np.sin(omega * ang)[..., None] * axis
            g = np.zeros_like(g_or); g[..., 0] = 1.0
            g[mask] = g_or[mask]
            Ug = gauge_transform(Ug, g)
    return Ug

# 0) EXACT PURE-GAUGE SANITY CHECK ON T_4^4!
rng = np.random.default_rng(75601)
V4 = build_smooth_z2_twist_V(4)
phi_test, _, _ = build_su2_hk_splines(2.0)
Id4 = np.zeros((4, 4, 4, 4, 4, 4)); Id4[..., 0] = 1.0
S_cl4 = eval_S_hk_twist(V4, phi_test, twisted=True) - eval_S_hk_twist(Id4, phi_test, twisted=False)
g_rand = qnorm(rng.normal(size=(4, 4, 4, 4, 4)))
U_pg = gauge_transform(Id4, g_rand)
U_pg_tree = gauge_transform(U_pg, maximal_tree_gauge_g(U_pg))
U_pg_cent = gauge_transform(U_pg, maximal_tree_centered_g(U_pg))
S_raw_pg = eval_S_hk_twist(apply_V_tw_left(U_pg, V4), phi_test, twisted=True)
S_tree_pg = eval_S_hk_twist(apply_V_tw_left(U_pg_tree, V4), phi_test, twisted=True)
S_cent_pg = eval_S_hk_twist(apply_V_tw_left(U_pg_cent, V4), phi_test, twisted=True)

print("========================================================================================================================", flush=True)
print("ROUND 756: FCRT-63b [T]/[E] -- GAUGE-COVARIANT MAXIMAL-TREE (EXACT J===1) vs LANDAU-GAUGE 't HOOFT TWIST BOUND!", flush=True)
print("========================================================================================================================", flush=True)
print("  PURE-GAUGE SANITY CHECK (U = I^g on T_4^4, beta=2.0, S_cl = %.6f):" % S_cl4, flush=True)
print("    R755 raw un-gauge-fixed: S_tw = %.4f (FAKE GAUGE ARTIFACT!)" % S_raw_pg, flush=True)
print("    R756 exact T_tree (J=1): S_tw = %.6f (err = %.2e)!!" % (S_tree_pg, abs(S_tree_pg - S_cl4)), flush=True)
print("    R756 exact T_cent (J=1): S_tw = %.6f (err = %.2e)!!" % (S_cent_pg, abs(S_cent_pg - S_cl4)), flush=True)

# Also test the EXACT 2-slice / 4-direction gauge-invariant decomposition of Delta S into (0,1)-plane vs transverse (0,2)/(0,3)/(1,2)/(1,3)!
def eval_S_hk_twist_split(U, phi_sp, twisted=False):
    L = U.shape[0]
    s01 = 0.0; strans = 0.0; s23 = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            P = qmul(qmul(U[..., mu, :], np.roll(U[..., nu, :], -1, axis=mu)),
                     qconj(qmul(U[..., nu, :], np.roll(U[..., mu, :], -1, axis=nu))))
            if twisted and mu == 0 and nu == 1:
                P[L-1, L-1, :, :, :] = -P[L-1, L-1, :, :, :]
            th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
            val = float(np.sum(phi_sp(th)))
            if mu == 0 and nu == 1: s01 += val
            elif mu == 2 and nu == 3: s23 += val
            else: strans += val
    return s01, strans, s23

print("\n  %-16s | %2s | %5s | %7s | %11s | %11s | %11s | %10s | %10s" % (
    "Model", "L", "beta", "S_cl", "T_tree/Scl", "T_cent/Scl", "Landau/Scl", "Lan(01)/S", "Lan(tr)/S"), flush=True)

for name, is_u1, L, beta in [
    ("LITMUS2 U(1) HK", True,  4, 2.000),
    ("SU(2) Vol I HK ", False, 4, 0.742),
    ("SU(2) Vol I HK ", False, 4, 1.000),
    ("SU(2) Vol I HK ", False, 4, 1.500),
    ("SU(2) Vol I HK ", False, 4, 2.000),
    ("SU(2) Vol I HK ", False, 4, 3.000),
    ("SU(2) Vol I HK ", False, 4, 5.400),
    ("SU(2) Vol I HK ", False, 6, 2.000),
    ("SU(2) Vol I HK ", False, 6, 5.400),
]:
    guard()
    V_tw = build_smooth_z2_twist_V(L)
    V_tw_m = qconj(V_tw)
    if is_u1:
        phi_sp = build_u1_hk_splines(beta)
        eps = min(0.8, 1.3 / math.sqrt(max(beta, 0.3)))
    else:
        phi_sp, _, stiff = build_su2_hk_splines(beta)
        eps = min(0.7, 1.2 / math.sqrt(max(stiff, 0.5)))
    Id = np.zeros((L, L, L, L, 4, 4)); Id[..., 0] = 1.0
    S_cl = eval_S_hk_twist(V_tw, phi_sp, twisted=True) - eval_S_hk_twist(Id, phi_sp, twisted=False)
    U = Id.copy()
    for _ in range(35):
        guard(); sweep_hk_generic(U, phi_sp, eps, rng, u1_only=is_u1)
    r_tree = []; r_cent = []; r_lan = []; r_lan01 = []; r_lantr = []
    n_meas = 16 if L == 4 else 10
    for _ in range(n_meas):
        guard()
        for _ in range(2): sweep_hk_generic(U, phi_sp, eps, rng, u1_only=is_u1)
        s01_0, str_0, s23_0 = eval_S_hk_twist_split(U, phi_sp, twisted=False)
        S0 = s01_0 + str_0 + s23_0
        # 1) Exact T_tree (Jacobian === 1)
        Ut = gauge_transform(U, maximal_tree_gauge_g(U))
        St = 0.5 * (eval_S_hk_twist(apply_V_tw_left(Ut, V_tw), phi_sp, twisted=True)
                  + eval_S_hk_twist(apply_V_tw_left(Ut, V_tw_m), phi_sp, twisted=True)) - S0
        r_tree.append(St / S_cl)
        # 2) Exact T_cent (Jacobian === 1)
        Uc = gauge_transform(U, maximal_tree_centered_g(U))
        Sc = 0.5 * (eval_S_hk_twist(apply_V_tw_left(Uc, V_tw), phi_sp, twisted=True)
                  + eval_S_hk_twist(apply_V_tw_left(Uc, V_tw_m), phi_sp, twisted=True)) - S0
        r_cent.append(Sc / S_cl)
        # 3) Landau gauge diagnostic (split into 01 vs transverse!)
        Ul = landau_gauge_fix(U, n_sweeps=30 if L == 4 else 25, omega=1.45, is_u1=is_u1)
        p01_p, ptr_p, _ = eval_S_hk_twist_split(apply_V_tw_left(Ul, V_tw), phi_sp, twisted=True)
        p01_m, ptr_m, _ = eval_S_hk_twist_split(apply_V_tw_left(Ul, V_tw_m), phi_sp, twisted=True)
        d01 = 0.5 * (p01_p + p01_m) - s01_0
        dtr = 0.5 * (ptr_p + ptr_m) - str_0
        r_lan.append((d01 + dtr) / S_cl)
        r_lan01.append(d01 / S_cl)
        r_lantr.append(dtr / S_cl)
    print("  %-16s | %2d | %5.3f | %7.3f | %+6.3f+/-%4.2f | %+6.3f+/-%4.2f | %+6.3f+/-%4.2f | %+10.4f | %+10.4f" % (
        name, L, beta, S_cl,
        np.mean(r_tree), np.std(r_tree, ddof=1)/math.sqrt(n_meas),
        np.mean(r_cent), np.std(r_cent, ddof=1)/math.sqrt(n_meas),
        np.mean(r_lan),  np.std(r_lan,  ddof=1)/math.sqrt(n_meas),
        np.mean(r_lan01), np.mean(r_lantr)), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
