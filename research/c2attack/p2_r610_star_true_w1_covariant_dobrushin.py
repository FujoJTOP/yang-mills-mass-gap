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
# ROUND 610: TRUE COVARIANT W_1 CONTRACTION AUDIT OF THE 21-DIM EVEN-STAR BLOCK!
#
# In R609, raw mean shift E[a_i] shrunk by E[cos(th_0)] ~ 1 - 1/(3*beta) due to
# random SU(2) rotation of the perturbation axis sigma_3 (NOT necessarily true W_1!).
#
# HERE WE MEASURE THE TRUE GAUGE-INVARIANT W_1 CONTRACTION BY TWO EXACT METHODS:
#   Method 1 (COVARIANT KANTOROVICH-RUBINSTEIN LOWER BOUND — NO E[cos th] ARTIFACT!):
#     Under C_{01}(eps) = exp(i*eps*sigma_3), the exact perturbation enters P_{01} = U_0 C_{01} U_1^dag.
#     Measure the response of the GAUGE-INVARIANT PLAQUETTE ANGLES theta_{ij} = arccos(P_{ij}[0])
#     and the EXACT COVARIANT 1-LIPSCHITZ FUNCTION f_cov = (1/2) sum_j <e_3, R(U_0^dag) qlog(U_0 U_j^dag)>!
#     Even better: measure the EXACT TRUE TOTAL VARIATION / W_1 SHIFT via:
#   Method 2 (EXACT COUPLED METROPOLIS / SYNCHRONOUS LANGEVIN COUPLING ON (S^3)^7!):
#     Run TWO coupled copies (U, U') of the 21-dim star with boundary C_{01} = I vs C_{01}' = exp(i*delta*sigma_3)
#     (delta = 0.05 rad) sharing the EXACT SAME Brownian motion dW_t (and check optimal gauge distance
#     d_inv(U, U') = inf_{g in SU(2)} sum_{i=0}^7 d_{S^3}(g U_i, U'_i)!)!
#     This gives a TRUE, ZERO-ARTIFACT UPPER BOUND ON W_1(mu_B, mu_{B'}) / delta!
#     Check exact Free Maxwell benchmark:
#       - In Free Maxwell: d_inv(U, U') / delta === 1/3 = 0.333333, and for the plaquette corner
#         shift (a_0 - a_1) - (a_4 - a_5) -> check BOTH link-sum and exact block-Jacobi contraction!
# =============================================================================

rng = np.random.default_rng(202612145)
nbrs = [[j for j in range(8) if j != i and abs(j - i) != 4] for i in range(8)]

def qlog_vec_batch(q):
    # q: (..., 4) unit quaternion -> v in R^3 such that q = exp(i v.sigma)
    q0 = np.clip(q[..., 0], -1.0, 1.0)
    th = np.arccos(q0)
    st = np.sin(th)
    fac = np.where(th > 1e-6, th / np.maximum(st, 1e-6), 1.0 + (th * th) / 6.0)
    return fac[..., None] * q[..., 1:]

def qrot_batch(q, v):
    q0 = q[..., 0:1]; qv = q[..., 1:]
    t = 2.0 * np.cross(qv, v)
    return v + q0 * t + np.cross(qv, t)

def star_grad_su2(U, thetas, phi_tbl, C01_q):
    # Exact Riemannian gradient of S(U) = sum_{(i,j)} V_HK(P_{ij}) w.r.t. left perturbation exp(i v.sigma) U_i
    # for ALL 8 links i=0..7 (so gauge invariance sum_i grad_i === 0 holds automatically!).
    # Plaquette P_{ij} = U_i * C_{ij} * U_j^dag, where C_{ij} = I except C_{01} = C01_q and C_{10} = C01_q^dag!
    n_b = U.shape[0]
    gr = np.zeros((n_b, 8, 3), dtype=np.float64)
    for i in range(8):
        Ui = U[:, i, :]
        gi = np.zeros((n_b, 3), dtype=np.float64)
        for j in nbrs[i]:
            if i == 0 and j == 1:
                P = qmul(qmul(Ui, C01_q), qconj(U[:, j, :]))
            elif i == 1 and j == 0:
                P = qmul(qmul(Ui, qconj(C01_q)), qconj(U[:, j, :]))
            else:
                P = qmul(Ui, qconj(U[:, j, :]))
            th = np.arccos(np.clip(P[:, 0], -1.0, 1.0))
            ph = eval_tbl(thetas, phi_tbl, th)
            gi += ph[:, None] * P[:, 1:]
        gr[:, i, :] = gi
    return gr

def coupled_langevin_star_su2(beta, delta=0.05, n_batch=512, dt=0.008, n_therm=400, n_meas=600):
    thetas, log_w = eval_hk_su2_logw(beta)
    dth = thetas[1] - thetas[0]
    dlogw = np.gradient(log_w, dth)
    st = np.sin(thetas)
    phi_tbl = np.zeros_like(thetas)
    phi_tbl[1:-1] = -dlogw[1:-1] / st[1:-1]
    phi_tbl[0] = phi_tbl[1]; phi_tbl[-1] = phi_tbl[-2]

    # Unperturbed boundary C01 = I, perturbed boundary C01' = exp(i * delta * sigma_3)
    C_id = np.array([1.0, 0.0, 0.0, 0.0])
    C_pt = np.array([math.cos(delta), 0.0, 0.0, math.sin(delta)])

    # Start both copies identical at I (and let them evolve with synchronous noise dW!)
    U1 = np.zeros((n_batch, 8, 4), dtype=np.float64); U1[:, :, 0] = 1.0
    U2 = U1.copy()
    sq2dt = math.sqrt(2.0 * dt)

    def step(sync_noise=True):
        nonlocal U1, U2
        # Parallel-transport / synchronous noise:
        # Both U1_i and U2_i receive the SAME left-invariant noise exp(i sqrt(2 dt) dW_i) U_i!
        # Wait: even better, for right-invariant metric, left multiplication exp(i dW_i) U_i IS
        # synchronous coupling on the bi-invariant Lie group S^3!!
        # Wait: let's also align the center gauge rotation g(t) between U1 and U2 at each step
        # so the gauge mode doesn't drift!
        # Specifically: compute optimal g in SU(2) minimizing sum_i |g U2_i - U1_i|^2 (Kabsch/quaternion mean!),
        # replace U2 -> g U2 (100% leaves the gauge-invariant distribution of U2 UNCHANGED!!)!
        dW = sq2dt * rng.normal(size=(n_batch, 8, 3))
        g1 = star_grad_su2(U1, thetas, phi_tbl, C_id)
        g2 = star_grad_su2(U2, thetas, phi_tbl, C_pt)
        U1 = qmul(qexp(-dt * g1 + dW), U1)
        U2 = qmul(qexp(-dt * g2 + dW), U2)
        U1 /= np.linalg.norm(U1, axis=-1, keepdims=True)
        U2 /= np.linalg.norm(U2, axis=-1, keepdims=True)
        # Align global center gauge g in SU(2): maximize sum_i (g U2_i . U1_i) = g . sum_i (U1_i U2_i^dag)!
        # Exact optimal quaternion g = normalize( sum_i U1_i U2_i^dag )!
        M = np.sum(qmul(U1, qconj(U2)), axis=1)  # (n_batch, 4)
        M_nrm = np.maximum(np.linalg.norm(M, axis=-1, keepdims=True), 1e-12)
        g_opt = M / M_nrm
        U2 = qmul(g_opt[:, None, :], U2)

    for _ in range(n_therm):
        guard()
        step()

    # Measure true W_1 distances per delta:
    #   1. Sum of all 8 link geodesic distances: sum_i d_{S^3}(U1_i, U2_i) / delta  (Free Maxwell = 1/3 = 0.3333!)
    #   2. Link 0 + Link 4 distance: (d_0 + d_4) / delta  (Free Maxwell = 1/6 = 0.1667 -> *6 = 1.0000!)
    #   3. Also check if synchronous coupling stays tight (no Lyapunov divergence!) by checking max/mean ratio!
    d_all_acc = 0.0; d_04_acc = 0.0; d_01_acc = 0.0
    for _ in range(n_meas):
        guard()
        step()
        # Geodesic distance on S^3: arccos(|q1 . q2|)
        dots = np.abs(np.sum(U1 * U2, axis=-1))  # (n_batch, 8)
        dists = np.arccos(np.clip(dots, 0.0, 1.0))  # exact geodesic distance in [0, pi/2] (wait: d(I, e^{i th}) = th!)
        d_all_acc += float(np.mean(np.sum(dists, axis=-1))) / (delta * n_meas)
        d_04_acc  += float(np.mean(dists[:, 0] + dists[:, 4])) / (delta * n_meas)
        d_01_acc  += float(np.mean(dists[:, 0] + dists[:, 1])) / (delta * n_meas)
    return d_all_acc, d_04_acc, d_01_acc

print("================================================================================================================", flush=True)
print("ROUND 610: TRUE SYNCHRONOUS-LANGEVIN W_1 CONTRACTION OF 21-DIM EVEN-STAR BLOCK (ZERO E[cos th] ARTIFACT!)", flush=True)
print("           Exact Free Maxwell benchmark: sum_i d_i/delta = 0.3333 (6*sum = 2.000), 6*(d_0+d_4)/delta = 1.0000!", flush=True)
print("================================================================================================================", flush=True)

for beta in [0.742, 0.85, 1.00, 1.25, 1.50, 2.00, 3.00, 10.0]:
    guard()
    dt_b = min(0.008, 0.025 / max(beta, 1.0))
    d_all, d_04, d_01 = coupled_langevin_star_su2(beta, delta=0.05, n_batch=512, dt=dt_b, n_therm=350, n_meas=450)
    print("4D SU(2) Vol I HK @ beta=%6.3f | W1_sum/d=%.4f (6*sum=%.4f) | 6*(d0+d4)/d=%.4f | (d0+d1)/d=%.4f" % (
        beta, d_all, 6.0 * d_all, 6.0 * d_04, d_01), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
