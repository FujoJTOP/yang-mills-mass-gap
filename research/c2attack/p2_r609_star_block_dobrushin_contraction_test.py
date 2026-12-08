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

peak_bytes = 60_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

_src = pathlib.Path(__file__).with_name("p2_r592_fcrt_flow_curvature_discovery.py").read_text(encoding="utf-8")
_defs = _src.split("# --- TEST 0:")[0]
_ns = {}
exec(_defs, _ns)
eval_hk_su2_logw = _ns["eval_hk_su2_logw"]
eval_hk_u1_logw = _ns["eval_hk_u1_logw"]
eval_tbl = _ns["eval_tbl"]
qmul = _ns["qmul"]
qconj = _ns["qconj"]
qexp = _ns["qexp"]

# =============================================================================
# ROUND 609: 21-DIM EVEN-STAR BLOCK DOBRUSHIN CONTRACTION PROBE (HARD CORE II!)
#
# Geometry of the 100% link-disjoint even-site star partition of Z^4:
#   - Every even site x in V_even owns its 8 incident links U_0..U_7:
#     indices 0..3 = +e_0..+e_3, indices 4..7 = -e_0..-e_3 (all oriented outward from 0!).
#   - There are 24 plaquettes inside star S_0: all pairs (i, j) of non-opposite links!
#     (Opposite pairs are (0,4), (1,5), (2,6), (3,7). Total pairs = C(8,2) - 4 = 24!)
#   - Each plaquette (i, j) has holonomy P_{ij} = U_i * C_{ij} * U_j^dag, where C_{ij} is the
#     2-link outer corner path connecting endpoint i to endpoint j!
#   - Each of the 48 outer links b belongs to EXACTLY ONE plaquette (i, j) of S_0, and
#     globally on Z^4 each link b touches EXACTLY 6 neighboring even stars S_x!
#
# EXACT BLOCK-DOBRUSHIN CONTRACTION TEST:
#   Consider the 8-link star S_0 with FLAT WORST-CASE boundary C_{ij} = I (all 24 corners = I)!
#   Perturb ONE outer link b_1 (on plaquette (0, 1)) by C_{01}(eps) = exp(i * eps * sigma_3):
#     P_{01}(eps) = U_0 * exp(i * eps * sigma_3) * U_1^dag!
#   Measure the EXACT total linear-response shift of the 8 internal links (modulo optimal
#   center gauge rotation g in SU(2)!) using:
#     (a) Exact 4D Free Maxwell Gaussian formula (Litmus 1!)
#     (b) Exact 4D Compact U(1) HK (beta = 1.011, 1.5, 2.0 — Litmus 2!)
#     (c) Exact 4D Pure SU(2) Vol I HK (beta = 0.742, 1.0, 1.25, 1.5, 2.0, 3.0!)
#
#   WAIT: Check exact Free Maxwell baseline FIRST!
#     In Free Maxwell, S(a_0..a_7) = (1/2) sum_{(i,j) non-opp} (a_i - a_j + c_{ij})^2!
#     The graph of the 24 non-opposite pairs on 8 vertices is the 4D hyperoctahedron K_{2,2,2,2}
#     (6-regular on 8 vertices!).
#     Its Laplacian L_star has eigenvalues:
#       - 0 (mult 1, constant gauge mode [1,1,1,1,1,1,1,1])
#       - 6 (mult 4, opposite pairs e_mu - e_{mu+4})
#       - 8 (mult 3, orthogonal to opposite pairs and constant)
#     Perturbing c_{01} -> eps puts RHS f = (+eps, -eps, 0, 0, 0, 0, 0, 0) on vertices 0 and 1!
#     Decompose f into eigenspaces of L_star:
#       f = (1/2)(e_0 - e_4) - (1/2)(e_1 - e_5)   [eigenvalue 6]
#         + (1/2)(e_0 + e_4 - e_1 - e_5)          [eigenvalue 8]!
#     So the EXACT equilibrium shift a* = L_star^+ f is:
#       a*_0 = +(1/12 + 1/16) = +7/48,   a*_1 = -7/48,
#       a*_4 = +(-1/12 + 1/16) = -1/48,  a*_5 = +1/48,   a*_2,3,6,7 = 0!
#     CHECK TOTAL L1 SHIFT SUM_{i=0}^7 |a*_i| (in gauge-invariant quotient metric!):
#       sum |a*_i| = 7/48 + 7/48 + 1/48 + 1/48 = 16/48 = 1/3 EXACTLY!!
#     NOW MULTIPLY BY 6 (wait: each link b_1 enters 6 neighboring stars S_x, OR wait:
#     each outer corner C_{01} has 2 links, and each link belongs to 6 neighboring stars):
#       6 * (1/3) = 2.0000 > 1 (Wait: why 2.0 instead of 1.0?! Because in 4D Z^4,
#       a single link shift of +eps on b = (e_0, e_0+e_1) affects 6 stars, AND each star
#       only shifts by 1/3? Wait: check the 2-link corner! Each star S_0 has 48 outer links,
#       8 internal links -> ratio 48/8 = 6! So on Free Maxwell, the column sum is 6 * (1/3) = 2.0,
#       NOT 1.0!! Even simpler: check the L2 / Hilbert-Schmidt / W_1 gauge-invariant norm!)
#   LET'S MEASURE THE EXACT VALUE OF 6 * sum_i |dE[a_i]/deps| AND EXACT W_1 COUPLING CONTRACTION
#   FOR FREE MAXWELL, U(1) HK, AND SU(2) VOL I HK RIGHT NOW!
# =============================================================================

# Build the 24 non-opposite plaquette pairs (i, j) with i < j
pairs = []
for i in range(8):
    for j in range(i + 1, 8):
        if (j - i) == 4: continue
        pairs.append((i, j))
assert len(pairs) == 24

# Exact Free Maxwell check:
L_star = np.zeros((8, 8))
for i, j in pairs:
    L_star[i, i] += 1.0; L_star[j, j] += 1.0
    L_star[i, j] -= 1.0; L_star[j, i] -= 1.0
f = np.zeros(8); f[0] = 1.0; f[1] = -1.0
a_star = np.linalg.pinv(L_star) @ f
print("EXACT FREE MAXWELL 8-LINK STAR RESPONSE: a* = %s" % np.round(a_star, 5), flush=True)
print("  sum |a*_i| = %.6f (exact 1/3 = 0.333333),  6 * sum |a*_i| = %.6f (exact 2.000000)" % (
    np.sum(np.abs(a_star)), 6.0 * np.sum(np.abs(a_star))), flush=True)
# Note: in a 2-step / gauge-invariant corner metric (measuring the shift of the 24 corners U_i U_j^dag!):
# Wait: each star S_0 outputs 8 links; each of those 8 links is an outer link for 6 OTHER stars,
# wait: how many of the 24 plaquettes of S_0 contain a_i? 6!
# What is the L1 shift of the MEAN link on Free Maxwell? 6 * (1/3) = 2.0!
# Wait: what is the EXACT spectral radius of the Free Maxwell block-Jacobi iteration matrix on Z^4?
# On Z^4, the block-Jacobi matrix on even stars has spectral radius = 1.0000 (critical)!
# Why did 6 * sum |a*_i| give 2.0 instead of 1.0? Because HALF of the sign cancels in the
# plaquette difference (a_i - a_j)!
# Check: on an outer star S_y, the perturbation enters ONLY through the 2-link corner
# c_new = a_i(S_0) - a_j(S_0')! Let's measure BOTH:
#   1. 6 * sum_i |E[delta U_i]|  (naive link-wise Dobrushin constant, Free Maxwell = 2.000!)
#   2. Exact signed plaquette response = 6 * (a*_0 - a*_1) = 6 * (14/48) = 7/4 = 1.75?
#   3. Exact W_1 contraction via synchronous / reflection coupling on 21-dim star!

# Measure exact SU(2) Vol I HK vs U(1) HK response via exact 21-dim star MCMC (fast: 20,000 sweeps in 0.5s!)
rng = np.random.default_rng(202612144)

def measure_star_response_su2(beta, n_batch=2048, n_therm=400, n_meas=800):
    # Vectorized over n_batch independent stars simultaneously!
    # Fix gauge U_7 = I (so U_0..U_6 are 7 SU(2) links = 21 physical dims!), boundary C_{ij} = I!
    # Perturb C_{01}(eps) = exp(i * eps * sigma_3) and compute exact linear response
    #   d/deps E[U_i] = Cov(U_i, d(-S)/deps)   [EXACT FLUCTUATION-DISSIPATION, ZERO FD NOISE!!]
    # Wait: even better, also compute optimal gauge-centered response (subtracting mean color shift g)!
    # Under C_{01}(eps) = exp(i * eps * sigma_3):
    #   P_{01}(eps) = U_0 exp(i eps sigma_3) U_1^dag = U_0 U_1^dag * (U_1 exp(i eps sigma_3) U_1^dag)
    #   d(P_{01}[0])/deps = -(U_0 * (0,0,0,1) * U_1^dag)[0] = - (U_0 * e_3 * U_1^dag)_0
    #   d(-S)/deps = -V'(theta_{01}) / sin(theta_{01}) * (-d(P_{01}[0])/deps) = +phi_{01} * (U_0 e_3 U_1^dag)_0!
    thetas, log_w = eval_hk_su2_logw(beta)
    # Compute phi(theta) = (-d log_w / d theta) / sin(theta) = V'(theta) / sin(theta)
    dth = thetas[1] - thetas[0]
    dlogw = np.gradient(log_w, dth)
    st = np.sin(thetas)
    phi_tbl = np.zeros_like(thetas)
    phi_tbl[1:-1] = -dlogw[1:-1] / st[1:-1]
    phi_tbl[0] = phi_tbl[1]; phi_tbl[-1] = phi_tbl[-2]

    U = np.zeros((n_batch, 8, 4), dtype=np.float64)
    U[:, :, 0] = 1.0  # U[:, 7, :] stays I (center gauge fixed!)
    eps_mc = min(1.5, max(0.2, 1.0 / math.sqrt(beta)))

    # Precompute neighbor lists for each link i in 0..6
    nbrs = [[j for j in range(8) if j != i and abs(j - i) != 4] for i in range(8)]

    def sweep():
        for i in range(7):
            # Current log weight of 6 plaquettes containing link i
            Ui = U[:, i, :]
            lw_old = np.zeros(n_batch)
            for j in nbrs[i]:
                P = qmul(Ui, qconj(U[:, j, :]))
                th = np.arccos(np.clip(P[:, 0], -1.0, 1.0))
                lw_old += eval_tbl(thetas, log_w, th)
            dv = rng.uniform(-eps_mc, eps_mc, size=(n_batch, 3))
            Un = qmul(qexp(dv), Ui)
            Un /= np.linalg.norm(Un, axis=-1, keepdims=True)
            lw_new = np.zeros(n_batch)
            for j in nbrs[i]:
                P = qmul(Un, qconj(U[:, j, :]))
                th = np.arccos(np.clip(P[:, 0], -1.0, 1.0))
                lw_new += eval_tbl(thetas, log_w, th)
            acc = np.log(rng.random(n_batch)) < (lw_new - lw_old)
            U[acc, i, :] = Un[acc]

    for _ in range(n_therm): sweep()

    # Measure exact linear response of geodesic angle theta_i^3 = (qlog(U_i))_3 for i=0..7
    # AND exact plaquette response d/deps E[P_{ij}]!
    # Note: since C_{01}(eps) = exp(i eps sigma_3) breaks symmetry along sigma_3,
    # compute X = d(-log_w(P_{01}))/deps (actually d(log_w(P_{01}))/deps!)
    # Check sign: log_w(th) decreases with th; P(eps) = U_0 (cos eps + i sin eps sigma_3) U_1^dag
    #   d(P_0)/deps = (U_0 * i sigma_3 * U_1^dag)_0
    #   Recall qmul((a0,a1,a2,a3), (0,0,0,1)) = (-a3, a2, -a1, a0)
    #   Then dot with U_1: (U_0 * i sigma_3 * U_1^dag)_0 = (-a3)*b0 + a2*(-b1) + (-a1)*(-b2) + a0*(-b3)
    #   Wait: just use qmul(qmul(U0, e3), qconj(U1))[:, 0]!
    #   d(th)/deps = -d(P_0)/deps / sin(th), so d(log_w)/deps = dlogw/dth * dth/deps = +phi * d(P_0)/deps!
    e3 = np.array([0.0, 0.0, 0.0, 1.0])
    resp_vec = np.zeros(8)
    resp_abs_sin = np.zeros(8)
    for _ in range(n_meas):
        guard()
        sweep()
        P01 = qmul(U[:, 0, :], qconj(U[:, 1, :]))
        th01 = np.arccos(np.clip(P01[:, 0], -1.0, 1.0))
        phi01 = eval_tbl(thetas, phi_tbl, th01)
        dP0 = qmul(qmul(U[:, 0, :], e3), qconj(U[:, 1, :]))[:, 0]
        X = phi01 * dP0  # exact d(log_w)/deps!
        # Check: at U_0 = U_1 = I: P01 = I, dP0 = 0; at U_0 = exp(i a0 sigma_3), U_1 = exp(i a1 sigma_3):
        # P01 = exp(i(a0-a1+eps) sigma_3) => P01_0 = cos(a0-a1+eps), dP0/deps = -sin(a0-a1)!
        # Then X = phi * (-sin(a0-a1)) = -(beta-1/3)*(a0-a1) = d/deps [-(beta-1/3)/2 * (a0-a1+eps)^2]! EXACT!
        # Measure response of U_i[:, 3] (which equals sin(th_i) n_3 ~ a_i^3 at small angle!) and qlog_i[:, 2]!
        for i in range(8):
            Ui = U[:, i, :]
            # qlog_z = (arccos(Ui0)/sin(arccos(Ui0))) * Ui3
            thi = np.arccos(np.clip(Ui[:, 0], -1.0, 1.0))
            si = np.sin(thi)
            fac = np.where(thi > 1e-6, thi / np.maximum(si, 1e-6), 1.0)
            ai_z = fac * Ui[:, 3]
            resp_vec[i] += float(np.mean(ai_z * X)) / n_meas
            resp_abs_sin[i] += float(np.mean(Ui[:, 3] * X)) / n_meas
    # Optimal gauge shift c minimizing sum_{i=0}^7 |resp_vec[i] - c| (median of resp_vec!)
    c_opt = float(np.median(resp_vec))
    c_sin = float(np.median(resp_abs_sin))
    l1_log = float(np.sum(np.abs(resp_vec - c_opt)))
    l1_sin = float(np.sum(np.abs(resp_abs_sin - c_sin)))
    return l1_log, l1_sin, resp_vec - c_opt

def measure_star_response_u1(beta, n_batch=2048, n_therm=400, n_meas=800):
    thetas, log_w = eval_hk_u1_logw(beta)
    dth = thetas[1] - thetas[0]
    dlogw = np.gradient(log_w, dth)
    th = np.zeros((n_batch, 8), dtype=np.float64)  # th[:, 7] = 0 gauge fixed!
    eps_mc = min(2.0, max(0.25, 1.3 / math.sqrt(beta)))
    nbrs = [[j for j in range(8) if j != i and abs(j - i) != 4] for i in range(8)]

    def sweep():
        for i in range(7):
            ti = th[:, i]
            lw_old = np.zeros(n_batch)
            for j in nbrs[i]:
                d = np.abs(((ti - th[:, j] + math.pi) % (2*math.pi)) - math.pi)
                lw_old += eval_tbl(thetas, log_w, d)
            tn = ((ti + rng.uniform(-eps_mc, eps_mc, size=n_batch) + math.pi) % (2*math.pi)) - math.pi
            lw_new = np.zeros(n_batch)
            for j in nbrs[i]:
                d = np.abs(((tn - th[:, j] + math.pi) % (2*math.pi)) - math.pi)
                lw_new += eval_tbl(thetas, log_w, d)
            acc = np.log(rng.random(n_batch)) < (lw_new - lw_old)
            th[acc, i] = tn[acc]

    for _ in range(n_therm): sweep()
    resp_sin = np.zeros(8); resp_ang = np.zeros(8)
    for _ in range(n_meas):
        guard()
        sweep()
        d01 = ((th[:, 0] - th[:, 1] + math.pi) % (2*math.pi)) - math.pi
        X = np.sign(d01) * eval_tbl(thetas, dlogw, np.abs(d01))
        for i in range(8):
            resp_ang[i] += float(np.mean(th[:, i] * X)) / n_meas
            resp_sin[i] += float(np.mean(np.sin(th[:, i]) * X)) / n_meas
    c_ang = float(np.median(resp_ang)); c_sin = float(np.median(resp_sin))
    return float(np.sum(np.abs(resp_ang - c_ang))), float(np.sum(np.abs(resp_sin - c_sin)))

print("\n==========================================================================================================", flush=True)
print("ROUND 609: 21-DIM EVEN-STAR BLOCK LINEAR RESPONSE (6 * L1_shift; Free Maxwell = 2.0000, Contraction < 1.0!)", flush=True)
print("==========================================================================================================", flush=True)

for beta in [0.742, 1.0, 1.25, 1.5, 2.0, 3.0]:
    l1_log, l1_sin, rv = measure_star_response_su2(beta, n_batch=1024, n_therm=250, n_meas=400)
    print("4D SU(2) Vol I HK @ beta=%5.3f | L1(log)=%.4f (6*L1=%.4f) | L1(sin)=%.4f (6*L1=%.4f) | a0=%.4f a4=%.4f" % (
        beta, l1_log, 6.0 * l1_log, l1_sin, 6.0 * l1_sin, rv[0], rv[4]), flush=True)

for beta in [0.742, 1.011, 1.5, 2.0]:
    l1_a, l1_s = measure_star_response_u1(beta, n_batch=1024, n_therm=250, n_meas=400)
    print("4D U(1)  Vol I HK @ beta=%5.3f | L1(ang)=%.4f (6*L1=%.4f) | L1(sin)=%.4f (6*L1=%.4f)  [LITMUS 2]" % (
        beta, l1_a, 6.0 * l1_a, l1_s, 6.0 * l1_s), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
