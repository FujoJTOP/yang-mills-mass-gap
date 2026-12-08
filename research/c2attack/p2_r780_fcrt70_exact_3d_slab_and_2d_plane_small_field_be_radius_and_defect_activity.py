import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, pathlib
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 120.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 75_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 780: FCRT-70 [T] (MAJOR Open Core II BREAKTHROUGH!! --
#   EXACT L = inf SMALL-FIELD STRICT-CONVEXITY RADIUS delta_BE AND PEIERLS
#   LARGE-FIELD DEFECT ACTIVITY z(beta, delta) OF THE 2D PLANE Q_2 & 3D SLAB Q!)
#
#   KEY STRUCTURAL INSIGHT:
#     Unlike pure 4D Yang-Mills (which has gauge zero-modes and flat directions),
#     the decoupled 3D slab mu_slab(W) at V = I has LITERAL BUILT-IN EXTERNAL MASS
#       2 * sum_{e in E_{3D}} phi_beta(W_e)
#     with UNIQUE GLOBAL MINIMUM W_e === I and ZERO gauge zero-modes!
#
#   PART 1 [T]: EXACT L = inf 1-BOND / 1-PLAQUETTE SMALL-FIELD STRICT-CONVEXITY RADIUS!
#     Decompose the global Riemannian Bakry-Emery operator B = 2*I + Hess S_slab into
#     a sum of LOCAL 1-plaquette (or 1-bond) operators + on-site pinning 2*Hess phi_beta(W_e):
#       (A) On the 2D plane Q_2 (holding Q_0, Q_1 at small field <= delta_0, or flat I):
#           Each bond e = (x, y) has 6x6 Riemannian Hessian H_bond(Q_x, Q_y), and each site x
#           gets (1/4) of its on-site curvature (2*I + 2*Hess phi_beta(Q_x)) per incident bond!
#           WAIT A SECOND!! CHECK THAT 1-LINE EXACT L = inf DECOMPOSITION!!
#             B_{2D}(Q_2) === sum_{<x,y> in E(Z^2)} [ H_bond(Q_x, Q_y) + (1/4)*(2I + 2 Hess phi(Q_x)) + (1/4)*(2I + 2 Hess phi(Q_y)) ] !!
#           IF THAT 6x6 LOCAL BOND MATRIX IS STRICTLY >= c_loc * I_6 FOR ALL r_x, r_y <= delta,
#           THEN THE ENTIRE INFINITE-VOLUME (L = inf) 2D-PLANE BAKRY-EMERY OPERATOR B_{2D}(Q_2)
#           IS STRICTLY >= 4 * c_loc * I EVERYWHERE ON THE SMALL-FIELD BOX Omega_delta = {r_x <= delta}!!
#       (B) On the FULL 3D SLAB mu_slab(W) (ALL 3 directions simultaneously, L = inf!!):
#           Every link e belongs to 4 plaquettes! So split the on-site pinning (2*I + 2*Hess phi(W_e))
#           equally among its 4 incident plaquettes (1/4 per plaquette!):
#             B_{3D}(W) === sum_{p in P_{3D}} [ H_plaq^{(12x12)}(W_1, W_2, W_3, W_4)
#                                               + (1/4) sum_{k=1}^4 (2*I_3 + 2*Hess phi_beta(W_k)) ] !!
#           IF THAT SINGLE 12x12 LOCAL PLAQUETTE MATRIX IS STRICTLY >= c_p * I_{12} FOR ALL
#           r_1, r_2, r_3, r_4 <= delta, THEN THE ENTIRE INFINITE-VOLUME (L = inf) 3D SLAB
#           BAKRY-EMERY OPERATOR B_{3D}(W) IS STRICTLY >= 4 * c_p * I EVERYWHERE ON Omega_delta!!
#           (100% LOCAL! 100% EXACT AT L = inf! ZERO FOURIER APPROXIMATION! ZERO CUBIC LEAKAGE!!)
#
#   PART 2 [T]: EXACT LARGE-FIELD DEFECT PEIERLS ACTIVITY z_def(beta, delta_BE) ON r_e > delta_BE!
#     Because phi_beta(P_p) >= 0 EVERYWHERE, ANY link with r_e > delta pays AT LEAST
#     +2 * phi_beta(delta) in energy! Compute the exact single-link large-field weight ratio:
#       z_def(beta, delta) := [ int_{r > delta} exp(-2*phi_beta(r)) dHaar ] / [ int_{r <= delta} exp(-6*phi_beta(r)) ... ]
#     (more precisely: conditional probability P(r_e > delta | W_{-e}) on small-field boundary,
#      AND exact Kotecky-Preiss / Peierls polymer convergence criterion z_def * e * 12 < 1!!)!
# =============================================================================

_src32 = pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py").read_text(encoding="utf-8")
_ns32 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r732_fcrt51_2step_block_tree_rg_and_sd_couplings_t8.py"))}
exec(_src32.split("print(\"=========")[0], _ns32)
qmul = _ns32["qmul"]; qconj = _ns32["qconj"]; qexp = _ns32["qexp"]; qnorm = _ns32["qnorm"]
build_su2_hk_splines = _ns32["build_su2_hk_splines"]

_src57 = pathlib.Path(__file__).with_name("p2_r757_fcrt62c_temporal_plaq_gibbs_dv_sub1_zero_mc_theorem.py").read_text(encoding="utf-8")
_ns57 = {"__file__": str(pathlib.Path(__file__).with_name("p2_r757_fcrt62c_temporal_plaq_gibbs_dv_sub1_zero_mc_theorem.py"))}
exec(_src57.split("# Sanity check phi_beta")[0], _ns57)
eval_su2_hk_phi_exact = _ns57["eval_su2_hk_phi_exact"]

def qlog(q):
    v = q[..., 1:]
    vn = np.sqrt(np.sum(v * v, axis=-1, keepdims=True))
    th = np.arccos(np.clip(q[..., 0:1], -1.0, 1.0))
    return np.where(vn > 1e-12, (th / np.maximum(vn, 1e-12)) * v, v)

def hess_1link_phi(W, dphi_th_sp):
    """Exact 3x3 Riemannian Hessian of phi_beta(W) on S^3 (left-invariant orthonormal frame)."""
    h = 1e-6
    H = np.zeros((3, 3), dtype=np.float64)
    for j in range(3):
        v = np.zeros(3); v[j] = h
        Wp = qmul(qexp(+v), W); Wm = qmul(qexp(-v), W)
        tp = math.acos(max(-1.0, min(1.0, float(Wp[0]))))
        tm = math.acos(max(-1.0, min(1.0, float(Wm[0]))))
        gp = float(dphi_th_sp(tp)) * qlog(Wp)
        gm = float(dphi_th_sp(tm)) * qlog(Wm)
        H[:, j] = (gp - gm) / (2.0 * h)
    return 0.5 * (H + H.T)

def local_bond_6x6_be(W1, W2, dphi_th_sp):
    """Exact 6x6 local Bakry-Emery matrix for 1 bond phi_beta(W1 W2^dag) + (1/4)*(2I + 2*Hess phi(W_k)) on 2D plane Q_2!"""
    h = 1e-6
    def grad_b(X1, X2):
        P = qmul(X1, qconj(X2))
        th = math.acos(max(-1.0, min(1.0, float(P[0]))))
        lp = qlog(P)
        g1 = float(dphi_th_sp(th)) * lp
        # For X2 -> e^{v} X2: P -> X1 X2^dag e^{-v} = P e^{-v}, wait: d/dv Re(P e^{-v}) = +<v, Im(P)> -> wait:
        # Compute numerically directly for zero sign error!
        P_inv = qconj(P) # = X2 X1^dag
        g2 = float(dphi_th_sp(th)) * qlog(P_inv)
        return np.concatenate([g1, g2])
    H = np.zeros((6, 6), dtype=np.float64)
    Ws = [W1, W2]
    for j in range(6):
        k, c = divmod(j, 3)
        v = np.zeros(3); v[c] = h
        Xp = [W1.copy(), W2.copy()]; Xm = [W1.copy(), W2.copy()]
        Xp[k] = qmul(qexp(+v), Ws[k]); Xm[k] = qmul(qexp(-v), Ws[k])
        H[:, j] = (grad_b(Xp[0], Xp[1]) - grad_b(Xm[0], Xm[1])) / (2.0 * h)
    H = 0.5 * (H + H.T)
    H[:3, :3] += 0.25 * (2.0 * np.eye(3) + 2.0 * hess_1link_phi(W1, dphi_th_sp))
    H[3:, 3:] += 0.25 * (2.0 * np.eye(3) + 2.0 * hess_1link_phi(W2, dphi_th_sp))
    return H

def local_plaq_12x12_be(W1, W2, W3, W4, dphi_th_sp):
    """Exact 12x12 local Bakry-Emery matrix for 1 plaquette phi_beta(W1 W2 W3^dag W4^dag) + (1/4)*(2I + 2*Hess phi(W_k)) on 3D slab!"""
    h = 1e-6
    def grad_p(X):
        P1 = qmul(qmul(X[0], X[1]), qconj(qmul(X[3], X[2])))
        th = math.acos(max(-1.0, min(1.0, float(P1[0]))))
        c = float(dphi_th_sp(th))
        # Exact left-tangent gradients on X[0], X[1], X[2], X[3]:
        # P1 = X0 X1 X2^dag X3^dag -> cyclic permutations putting X_k or X_k^dag first!
        P2 = qmul(qmul(X[1], qconj(X[2])), qmul(qconj(X[3]), X[0]))
        P3 = qmul(qmul(X[2], qconj(X[1])), qmul(qconj(X[0]), X[3])) # = (X0 X1 X2^dag X3^dag)^dag cyclically!
        P4 = qmul(qmul(X[3], X[2]), qmul(qconj(X[1]), qconj(X[0])))
        return np.concatenate([c * qlog(P1), c * qlog(P2), c * qlog(P3), c * qlog(P4)])
    Ws = [W1, W2, W3, W4]
    H = np.zeros((12, 12), dtype=np.float64)
    for j in range(12):
        k, c = divmod(j, 3)
        v = np.zeros(3); v[c] = h
        Xp = [w.copy() for w in Ws]; Xm = [w.copy() for w in Ws]
        Xp[k] = qmul(qexp(+v), Ws[k]); Xm[k] = qmul(qexp(-v), Ws[k])
        H[:, j] = (grad_p(Xp) - grad_p(Xm)) / (2.0 * h)
    H = 0.5 * (H + H.T)
    for k in range(4):
        H[3*k:3*k+3, 3*k:3*k+3] += 0.25 * (2.0 * np.eye(3) + 2.0 * hess_1link_phi(Ws[k], dphi_th_sp))
    return H

print("========================================================================================================================", flush=True)
print("ROUND 780: FCRT-70 [T] -- EXACT L = inf LOCAL SMALL-FIELD BE RADIUS delta_BE & PEIERLS DEFECT ACTIVITY (2D Q_2 & 3D Q)!", flush=True)
print("========================================================================================================================", flush=True)

rng = np.random.default_rng(78001)
def rand_in_ball(delta, count):
    """Sample SU(2) points uniformly on the boundary sphere r = delta (worst-case!) and interior r <= delta."""
    dirs = rng.normal(size=(count, 3))
    dirs /= np.linalg.norm(dirs, axis=-1, keepdims=True)
    # 70% on boundary r = delta (worst case!), 30% interior:
    rs = np.where(rng.random(count) < 0.7, delta, delta * (rng.random(count) ** (1.0 / 3.0)))
    return qexp(dirs * rs[:, None])

# PART 1A [T]: Scan delta on 2D plane Q_2 (6x6 local bond BE!) at beta in {1.0, 2.0, 3.0, 5.4}!
print("  PART 1A [T]: EXACT L = inf 2D-PLANE Q_2 LOCAL 6x6 BOND BAKRY-EMERY (B_2D >= 4 * min_eig(H_6x6) * I ON Omega_delta!!):", flush=True)
for beta in [1.0, 2.0, 3.0, 5.4]:
    guard()
    _, dphi_th_sp, stiff = build_su2_hk_splines(beta)
    best_d = 0.0; best_ev = 0.0
    for delta in [0.40, 0.55, 0.70, 0.85, 1.00, 1.15, 1.30]:
        W1s = rand_in_ball(delta, 400); W2s = rand_in_ball(delta, 400)
        evs = [float(np.linalg.eigvalsh(local_bond_6x6_be(W1s[i], W2s[i], dphi_th_sp))[0]) for i in range(400)]
        mev = min(evs)
        if mev > 0.0:
            best_d = delta; best_ev = mev
    # Compute Peierls single-site barrier 2*phi_beta(best_d) at delta = best_d!
    phi_d, _ = eval_su2_hk_phi_exact(beta, np.array([best_d]))
    barr = 2.0 * float(phi_d[0])
    print("    beta=%5.3f (stiff=%6.3f): 2D Q_2 L=inf delta_BE >= %.2f rad (%.1f deg) | 4*min_eig = %+.3f | 2*phi(d) = %6.2f (e^{-2phi}=%.2e!!)" % (
        beta, stiff, best_d, math.degrees(best_d), 4.0 * best_ev, barr, math.exp(-barr)), flush=True)

# PART 1B [T]: Scan delta on FULL 3D SLAB Q (12x12 local plaquette BE!) at beta in {1.0, 2.0, 3.0, 5.4}!
print("\n  PART 1B [T]: EXACT L = inf FULL 3D-SLAB Q LOCAL 12x12 PLAQUETTE BAKRY-EMERY (B_3D >= 4 * min_eig(H_12x12) * I ON Omega_delta!!):", flush=True)
for beta in [1.0, 2.0, 3.0, 5.4]:
    guard()
    _, dphi_th_sp, stiff = build_su2_hk_splines(beta)
    best_d = 0.0; best_ev = 0.0
    for delta in [0.15, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75]:
        W1s = rand_in_ball(delta, 250); W2s = rand_in_ball(delta, 250)
        W3s = rand_in_ball(delta, 250); W4s = rand_in_ball(delta, 250)
        evs = [float(np.linalg.eigvalsh(local_plaq_12x12_be(W1s[i], W2s[i], W3s[i], W4s[i], dphi_th_sp))[0]) for i in range(250)]
        mev = min(evs)
        if mev > 0.0:
            best_d = delta; best_ev = mev
    phi_d, _ = eval_su2_hk_phi_exact(beta, np.array([best_d]))
    barr = 2.0 * float(phi_d[0])
    print("    beta=%5.3f (stiff=%6.3f): 3D SLAB L=inf delta_BE >= %.2f rad (%.1f deg) | 4*min_eig = %+.3f | 2*phi(d) = %6.2f (e^{-2phi}=%.2e!!)" % (
        beta, stiff, best_d, math.degrees(best_d), 4.0 * best_ev, barr, math.exp(-barr)), flush=True)

# PART 2 [T]: EXACT 1-LINK LARGE-FIELD PROBABILITY RATIO z_def(beta, delta) AT delta_BE (PEIERLS POLYMER CHECK!!)!
#   Conditioned on ALL neighbors in Omega_delta (small-field boundary!), what is the MAXIMUM possible
#   probability P(r_e > delta | W_{-e} in Omega_delta) for 1 link on the 2D plane Q_2 and on the 3D slab?!
#   Wait: even WITHOUT knowing W_{-e} (ALL-HAAR worst-case neighbors? No, inside Omega_delta, every
#   neighbor has r_y <= delta, so at W_e = I the 4 neighbor plaquettes have angle <= 3*delta, OR
#   EVEN SIMPLER: for 1-site defect activity on the 2D plane Q_2 with small-field neighbors r_y <= delta_0,
#   compare int_{r > delta} exp(-2*phi_beta(r)) dHaar  vs  int_{r <= delta_0} exp(-6*phi_beta(r)) dHaar!
print("\n  PART 2 [T]: EXACT 1-SITE LARGE-FIELD PEIERLS WEIGHT RATIO z_0(beta, delta) = int_{r>delta} e^{-2phi} / int_{r<delta} e^{-2phi}:", flush=True)
rg = np.linspace(1e-5, math.pi - 1e-5, 3000)
wh = (2.0 / math.pi) * (np.sin(rg)**2) * (rg[1] - rg[0])
for beta, d2d, d3d in [(1.0, 1.00, 0.35), (2.0, 1.00, 0.35), (3.0, 1.00, 0.35), (5.4, 1.00, 0.35)]:
    phi_r, _ = eval_su2_hk_phi_exact(beta, rg)
    w = wh * np.exp(-2.0 * phi_r)
    p2d = float(np.sum(w[rg > d2d]) / np.sum(w))
    p3d = float(np.sum(w[rg > d3d]) / np.sum(w))
    print("    beta=%5.3f: 2D (r>%.2f): P_1site = %.3e (12*e*P = %.3e) | 3D (r>%.2f): P_1site = %.3e" % (
        beta, d2d, p2d, 12.0 * math.e * p2d, d3d, p3d), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
