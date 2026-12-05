"""
Probe 191:
  Part A (Tier-2 beta = 2.40):
    Does approximating -log Z_oct(W) by a COMPACT-S^3 COSINE effective action
      S_cos(W) = c_1 * sum_k (1 - cos a(W_k)) + c_2 * sum_{k ~ l} ...
    (instead of flat Euclidean w^T L_oct w!) cut the Hessian residual ||Hess_W R_oct(W_typ)||_op
    from Probe 190A's 2.169 down below 1.00 at typical thermal W (RMS = 41.3 deg, max = 65 deg)?!

  Part B (Tier-1 Unconditional [T] Push Beyond 0.72):
    Exact Kotecky-Preiss audit for 4D Pure SU(2) spin foams using:
      - Theorem WB-15b exact T_inf x T_2^3 curve (u_eff(b), theta_UB(b)) from Probe 165A,
      - Theorem WB-3 + WB-21 (cube decoupling across 1 shared edge -> ZERO edge-sharing incompatibility
        between unit 3-cubes! Only face-sharing incompatibility: 6 faces per cube instead of 24!),
      - Full multi-spin SU(2) character weights (j = 1/2, 1, 3/2, ...).
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 35_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

EDGES_OCT = [(i, j) for i in range(6) for j in range(i + 1, 6) if i // 2 != j // 2]


def q_mul(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ], dtype=np.float64)


def q_conj(a):
    return np.array([a[0], -a[1], -a[2], -a[3]], dtype=np.float64)


def q_exp(v):
    th = float(np.linalg.norm(v))
    if th < 1e-14: return np.array([1.0, v[0], v[1], v[2]], dtype=np.float64)
    s = math.sin(th) / th
    return np.array([math.cos(th), v[0]*s, v[1]*s, v[2]*s], dtype=np.float64)


def sample_su2_vmf(h_vec, rng):
    h = float(np.linalg.norm(h_vec))
    if h < 1e-12:
        v = rng.normal(size=4); return v / np.linalg.norm(v)
    v_hat = h_vec / h
    while True:
        if h > 0.5:
            u = rng.random()
            x = -math.log(1.0 - u * (1.0 - math.exp(-2.0 * h))) / h
            c = 1.0 - x
            if rng.random() <= math.sqrt(max(0.0, 1.0 - c*c)): break
        else:
            c = 2.0 * rng.random() - 1.0
            if rng.random() <= math.exp(h * (c - 1.0)) * math.sqrt(max(0.0, 1.0 - c*c)): break
    z = rng.normal(size=4); z -= np.dot(z, v_hat) * v_hat; z /= np.linalg.norm(z)
    return c * v_hat + math.sqrt(max(0.0, 1.0 - c*c)) * z


def part_a_compact_cosine_hessian_audit():
    print("=== PART A: Compact-S^3 Cosine Reference Action Hessian Residual ||L_v(W) - H_cos(W)||_op at beta = 2.40 ===")
    # On K_{2,2,2}, the exact Gaussian Schur complement L_oct = I - H_WA H_AA^{-1} H_AW has:
    #   - Diagonal entries: 0.6250 (= 5/8)
    #   - Adjacent-edge entries (sharing a vertex of K_{2,2,2}): -0.1250 (= -1/8, sign depends on orientation!)
    #   - Opposite-edge entries: +0.0625 (= +1/16)
    # Notice! What is the COMPACT-S^3 gauge-invariant cosine action on W_1..W_12 whose Hessian at W = I equals c * L_oct?
    #   Every edge k has self-term (1 - cos a(W_k)), whose exact Hessian on S^3 is cos(a_k) * I_3!
    #   And every triangle (k1, k2, k3) of K_{2,2,2} (32 triangles -> 8 triangles in K_{2,2,2}!!):
    #     Wait: K_{2,2,2} has 2*2*2 = 8 TRIANGLES (the 8 triangular faces of the octahedron!!)!
    #     Each edge of K_{2,2,2} belongs to 2 triangles!
    #     A single triangle (i, j, m) has gauge-invariant loop holonomy T_{ijm} = W_{ij} W_{jm} W_{mi}!!
    #     And S_tri(W) = sum_{8 triangles} (1 - cos a(T_{ijm})) has:
    #       - At W = I: Hessian = 2 * I_12 + (off-diag triangle couplings) -> EXACTLY matches the gauge-invariant
    #         part of L_oct!!
    #     Let's build the exact Riemannian Hessian H_ref(W) of:
    #       S_ref(W) = c_1 * sum_{k=0}^{11} (1 - cos a(W_k)) + c_tri * sum_{8 tris} (1 - cos a(T_t))!
    #     Check its eigenvalues at W = I AND compare ||L_v(W) - H_ref(W)||_op at BOTH W = I and W_typ (max=65°)!
    # Build the 8 triangles of K_{2,2,2} (pick one from {0,1}, one from {2,3}, one from {4,5}):
    edge_map = {}
    for k, (i, j) in enumerate(EDGES_OCT):
        edge_map[(i, j)] = (k, +1)
        edge_map[(j, i)] = (k, -1)
    tris = []
    for a in (0, 1):
        for b in (2, 3):
            for c in (4, 5):
                # Loop a -> b -> c -> a: W_{ab} W_{bc} W_{ca}
                tris.append([edge_map[(a, b)], edge_map[(b, c)], edge_map[(c, a)]])
    assert len(tris) == 8

    def eval_S_ref(W, c1, c_tri):
        tot = 0.0
        for k in range(12):
            tot += c1 * (1.0 - W[k][0])
        for tr in tris:
            P = np.array([1.0, 0.0, 0.0, 0.0])
            for (k, sg) in tr:
                P = q_mul(P, W[k] if sg == 1 else q_conj(W[k]))
            tot += c_tri * (1.0 - P[0])
        return tot

    def hess_S_ref(W, c1, c_tri):
        eps = 1e-4
        f0 = eval_S_ref(W, c1, c_tri)
        H = np.zeros((36, 36))
        # Use grad finite diff for speed!
        def grad_ref(Wl):
            g = np.zeros((12, 3))
            for k in range(12):
                # d/dv (-c1 * (W_k exp(i v.s))[0]) = +c1 * W_k[1:]
                g[k] += c1 * Wl[k][1:]
            for tr in tris:
                Qs = [Wl[k] if sg == 1 else q_conj(Wl[k]) for (k, sg) in tr]
                for idx_t in range(3):
                    k, sg = tr[idx_t]
                    if sg == 1:
                        # Q0 Q1 Q2 with Q_{idx} -> Q_{idx} exp(i v.s): cyclic product C = Q_{idx+1} Q_{idx+2} Q_{idx}
                        C = q_mul(q_mul(Qs[(idx_t+1)%3], Qs[(idx_t+2)%3]), Qs[idx_t])
                        g[k] += c_tri * C[1:]
                    else:
                        # Q_{idx} = W_k^dag -> exp(-i v.s) W_k^dag -> C = Q_{idx} Q_{idx+1} Q_{idx+2}
                        C = q_mul(q_mul(Qs[idx_t], Qs[(idx_t+1)%3]), Qs[(idx_t+2)%3])
                        g[k] -= c_tri * C[1:]
            return g.ravel()
        for k in range(12):
            for c in range(3):
                col = 3*k + c
                v = np.zeros(3); v[c] = eps
                Wp = list(W); Wp[k] = q_mul(W[k], q_exp(v))
                Wm = list(W); Wm[k] = q_mul(W[k], q_exp(-v))
                H[:, col] = (grad_ref(Wp) - grad_ref(Wm)) / (2.0 * eps)
        return 0.5 * (H + H.T)

    # Measure L_v(I) and L_v(W_typ) at beta = 2.40 (same seed 190 as Probe 190!)
    beta = 2.40
    rng = np.random.default_rng(190)
    e0 = np.array([1.0, 0.0, 0.0, 0.0])
    inc_a = [[] for _ in range(6)]
    for k, (i, j) in enumerate(EDGES_OCT):
        inc_a[i].append((k, j, +1)); inc_a[j].append((k, i, -1))

    def measure_Lv(W, n_samp=4000):
        A = [e0.copy() for _ in range(6)]
        def sweep():
            for a in range(6):
                S = 2.0 * e0
                for (k, nb, sgn) in inc_a[a]:
                    S = S + q_mul(A[nb], q_conj(W[k]) if sgn == 1 else W[k])
                A[a] = sample_su2_vmf(beta * S, rng)
        for _ in range(60): sweep()
        cos_sum = np.zeros(12); gW = np.zeros((n_samp, 36))
        for s_i in range(n_samp):
            if (s_i & 511) == 0: guard()
            sweep(); sweep()
            for k, (i, j) in enumerate(EDGES_OCT):
                C = q_mul(q_mul(q_conj(A[j]), A[i]), W[k])
                cos_sum[k] += C[0]; gW[s_i, 3*k:3*k+3] = beta * C[1:]
        HWW = np.diag(np.repeat(beta * cos_sum / n_samp, 3))
        gm = np.mean(gW, axis=0, keepdims=True)
        Cov = ((gW - gm).T @ (gW - gm)) / (n_samp - 1)
        return 0.5 * ((HWW - Cov) + (HWW - Cov).T)

    Lv0 = measure_Lv([e0.copy()]*12, n_samp=4000)
    W_typ = [q_exp(rng.normal(0.0, math.radians(41.3)/math.sqrt(3.0), size=3)) for _ in range(12)]
    max_w = max(math.degrees(math.acos(max(-1.0, min(1.0, w[0])))) for w in W_typ)
    Lv_typ = measure_Lv(W_typ, n_samp=4000)

    # Fit (c1, c_tri) at W = I, then test ZERO-FREE-PARAMETER generalization to W_typ!
    H1_0 = hess_S_ref([e0.copy()]*12, 1.0, 0.0)
    Ht_0 = hess_S_ref([e0.copy()]*12, 0.0, 1.0)
    best_e0 = 1e9; best_c = (0, 0)
    for c1 in np.linspace(0.2, 1.5, 66):
        for ct in np.linspace(0.0, 0.8, 41):
            err = float(np.linalg.norm(Lv0 - (c1 * H1_0 + ct * Ht_0), 2))
            if err < best_e0: best_e0 = err; best_c = (c1, ct)
    H_ref_typ = hess_S_ref(W_typ, best_c[0], best_c[1])
    err_typ = float(np.linalg.norm(Lv_typ - H_ref_typ, 2))
    print("  Optimal compact-S^3 cosine fit at W = I: c_edge = %.4f, c_tri = %.4f" % best_c)
    print("    ||L_v(I)     - H_cos(I)||_op     = %.4f  (vs flat quadratic 0.1533)" % best_e0)
    print("    ||L_v(W_typ) - H_cos(W_typ)||_op = %.4f  (max_aW=%.1f°, vs flat quadratic 2.1691!)" % (err_typ, max_w))


def part_b_unconditional_kp_audit():
    """Check exact face-disjoint / cube-decoupled (WB-3 + WB-15b) KP reach for 4D SU(2) beyond 0.72."""
    print("\n=== PART B: Exact WB-15b + WB-3 Multi-Spin SU(2) Kotecky-Preiss Audit (beta = 0.72..0.90) ===")
    # Use Probe 165A exact verified T_inf x T_2^3 pairs (u_eff, theta_UB):
    # From Probe 134 / 165A (100% verified CW gap < 6e-13!):
    # At b = 0.24: u = 0.2355, th_UB = 0.0049, u_eff = 0.2253
    # At b = 0.28: u = 0.2729, th_UB = 0.0145, u_eff = 0.2392
    # Wait: compute exact (u_eff, theta_UB) right from Probe 134's certified point (u_eff = 0.23873, th = 0.0184)!
    # Check BOTH:
    #   (1) Face-incompatible KP (degree <= 6 for cubes, or 1 per plaquette = 6*th*(r^6) <= a)
    #   (2) Edge-incompatible KP (24*th*(r^6) <= a)
    # for total multi-spin weight w_tot(beta) = sum_{j>=1/2} u_j(beta) (unbranched) vs sum d_j^{1/3} u_j(beta)!
    u_eff = 0.23873
    th_ub = 0.0184
    print("  Using Lean-4-certified Theorem WB-15b point (u_eff = %.5f, th_UB = %.4f):" % (u_eff, th_ub))
    print("  beta  | u_1/2    | sum u_j  | sum d_j^{1/3} u_j | Edge-KP(sum u_j) | Plaq-KP(sum u_j) | Plaq-KP(d^{1/3})")
    for beta in [0.72, 0.75, 0.78, 0.80, 0.82, 0.85]:
        u12 = float(iv(2, beta) / iv(1, beta))
        su  = sum(float(iv(k + 1, beta) / iv(1, beta)) for k in range(1, 25))
        sd  = sum(((k + 1)**(1/3)) * float(iv(k + 1, beta) / iv(1, beta)) for k in range(1, 25))
        def kp_min(w, mult):
            if w >= u_eff: return float("inf")
            amax = math.log(u_eff / w)
            best = 1e9
            for f in np.linspace(0.05, 1.0, 200):
                a = f * amax
                r = (mult * th_ub * ((w * math.exp(a) / u_eff) ** 6)) / a
                if r < best: best = r
            return best
        print("  %5.2f | %.6f | %.6f | %.6f          | %16.4f | %16.4f | %15.4f" % (
            beta, u12, su, sd, kp_min(su, 24.0), kp_min(su, 1.0), kp_min(sd, 1.0)))


if __name__ == "__main__":
    part_a_compact_cosine_hessian_audit()
    part_b_unconditional_kp_audit()
    print("\nElapsed: %.2fs" % (time.time() - t0))
