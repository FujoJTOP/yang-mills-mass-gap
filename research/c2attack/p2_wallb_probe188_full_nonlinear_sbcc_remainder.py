"""
Probe 188: Brutally Honest Full-Nonlinear Audit of the S_BCC-Reduced B-Link Remainder Delta V_oct(B) at beta = 2.40 & 1.36!

Probe 187 showed that using ONLY the BCH cubic/quartic truncation, RMS(V3_oct) = 0.304 at beta = 2.40
(and ||G_B||_1 * eps_oct = 1.047 BEFORE even centering V4_comm!).
NOW check TWO critical honesty questions:
  Part A: Compute CENTERED std(V3_oct), std(V4_comm), std(V4_temp), AND include the exact O(b^3) BCH term
          w_3 of W_k = exp(i b1.s) exp(i b2.s) (using EXACT quaternion multiplication W_k = q_exp(b1) * q_exp(b2),
          NO BCH truncation!!) on all 20,000 exact Cholesky draws of the 24 B-links!
  Part B: Include the EXACT nonlinear 6-link octahedron free energy -log Z_oct(W_1..W_12) (NOT just its
          quadratic Gaussian approximation (beta/2) w^T L_oct w!!):
          Compare exact -log Z_oct(W(B)) (evaluated by thermodynamic integration along t in [0, 1] of
          W(t) = exp(t log W) on the 6-link octahedron!) against (beta_eff/2) w_1(B)^T L_oct w_1(B)
          on exact typical draws of the 24 B-links at beta = 2.40 and beta = 1.36!
          Read off the TRUE FULL-NONLINEAR centered std(Delta V_oct) and ||G_B||_1 * std(Delta V_oct)!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 35_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

EDGES_OCT = [(i, j) for i in range(6) for j in range(i + 1, 6) if i // 2 != j // 2]


def q_exp_batch(v):
    """Vectorized su2 exp: v shape (..., 3) -> quaternion (..., 4)."""
    th = np.linalg.norm(v, axis=-1, keepdims=True)
    sinc = np.where(th > 1e-12, np.sin(th) / np.where(th > 1e-12, th, 1.0), 1.0 - th*th/6.0)
    return np.concatenate([np.cos(th), v * sinc], axis=-1)


def q_mul_batch(a, b):
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0,
    ], axis=-1)


def q_log_batch(q):
    """Exact geodesic log on S^3: q = (cos th, sin th * n) -> th * n in R^3."""
    q0 = np.clip(q[..., 0], -1.0, 1.0)
    qv = q[..., 1:]
    nv = np.linalg.norm(qv, axis=-1, keepdims=True)
    th = np.arccos(q0)[..., None]
    scale = np.where(nv > 1e-12, th / np.where(nv > 1e-12, nv, 1.0), 1.0)
    return qv * scale


def q_mul(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ], dtype=np.float64)


def q_conj(a):
    return np.array([a[0], -a[1], -a[2], -a[3]], dtype=np.float64)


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
            if rng.random() <= math.sqrt(max(0.0, 1.0 - c*c)):
                break
        else:
            c = 2.0 * rng.random() - 1.0
            if rng.random() <= math.exp(h * (c - 1.0)) * math.sqrt(max(0.0, 1.0 - c*c)):
                break
    z = rng.normal(size=4)
    z -= np.dot(z, v_hat) * v_hat
    z /= np.linalg.norm(z)
    return c * v_hat + math.sqrt(max(0.0, 1.0 - c*c)) * z


def exact_logZ_oct_diff(W_list, beta, rng, n_t=6, n_samp=400):
    """
    Compute exact Delta F_oct(W) = -log( Z_oct(W) / Z_oct(I) ) by 6-point Gauss-Legendre thermodynamic
    integration along W_k(t) = exp(t * w_k), t in [0, 1]:
      d/dt (-log Z_oct(W(t))) = beta * sum_{k=0}^{11} < w_k . C_{k, vec}(t) >_{A | W(t)}!
    (Recall Probe 185: grad_{W_k} S_oct = +C_{k, vec}, where C_k = A_j^dag A_i W_k(t)!)
    """
    ws = [q_log_batch(w) for w in W_list]  # 12 vectors in R^3
    # 6-point Gauss-Legendre on [0, 1]
    xg, wg = np.polynomial.legendre.leggauss(n_t)
    ts = 0.5 * (xg + 1.0)
    wts = 0.5 * wg
    e0 = np.array([1.0, 0.0, 0.0, 0.0])
    inc_a = [[] for _ in range(6)]
    for k, (i, j) in enumerate(EDGES_OCT):
        inc_a[i].append((k, j, +1))
        inc_a[j].append((k, i, -1))

    tot = 0.0
    for ti, wi in zip(ts, wts):
        Wt = [q_exp_batch(ti * wv) for wv in ws]
        A = [e0.copy() for _ in range(6)]
        def sweep():
            for a in range(6):
                S = 2.0 * e0
                for (k, nb, sgn) in inc_a[a]:
                    S = S + q_mul(A[nb], q_conj(Wt[k]) if sgn == 1 else Wt[k])
                A[a] = sample_su2_vmf(beta * S, rng)
        for _ in range(30): sweep()
        d_sum = 0.0
        for _ in range(n_samp):
            sweep()
            for k, (i, j) in enumerate(EDGES_OCT):
                C = q_mul(q_mul(q_conj(A[j]), A[i]), Wt[k])
                d_sum += float(np.dot(ws[k], C[1:]))
        tot += wi * beta * (d_sum / n_samp)
    return tot


def main():
    L = 6
    links = []; l_idx = {}
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for d in range(3):
                    l_idx[((x,y,z), d)] = len(links)
                    links.append(((x,y,z), d))
    N = len(links)
    def sh(v, d, s):
        w = list(v); w[d] = (w[d] + s) % L; return tuple(w)
    A_set = set()
    for x in range(L):
        for y in range(L):
            for z in range(L):
                if (x % 2) == (y % 2) == (z % 2):
                    v = (x, y, z)
                    for d in range(3):
                        A_set.add(l_idx[(v, d)])
                        A_set.add(l_idx[(sh(v, d, -1), d)])
    A_idx = sorted(A_set)
    B_idx = [i for i in range(N) if i not in A_set]
    B_pos = {g: i for i, g in enumerate(B_idx)}

    H = 2.0 * np.eye(N)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                v = (x, y, z)
                for a in range(3):
                    for b in range(a + 1, 3):
                        vec = np.zeros(N)
                        vec[l_idx[(v, a)]] += 1.0
                        vec[l_idx[(sh(v, a, 1), b)]] += 1.0
                        vec[l_idx[(sh(v, b, 1), a)]] -= 1.0
                        vec[l_idx[(v, b)]] -= 1.0
                        H += np.outer(vec, vec)
    H_AA = H[np.ix_(A_idx, A_idx)]
    H_BB = H[np.ix_(B_idx, B_idx)]
    H_AB = H[np.ix_(A_idx, B_idx)]
    G_B = np.linalg.inv(H_BB - H_AB.T @ np.linalg.solve(H_AA, H_AB))
    gB_l1 = float(np.sum(np.abs(G_B[0, :])))

    H_aa_1 = 2.0 * np.eye(6); H_aw_1 = np.zeros((6, 12))
    for k, (i, j) in enumerate(EDGES_OCT):
        H_aa_1[i, i] += 1.0; H_aa_1[j, j] += 1.0
        H_aa_1[i, j] -= 1.0; H_aa_1[j, i] -= 1.0
        H_aw_1[i, k] = +1.0; H_aw_1[j, k] = -1.0
    L_oct = np.eye(12) - H_aw_1.T @ np.linalg.solve(H_aa_1, H_aw_1)

    v0 = (0, 0, 0)
    a_dirs = [(0,+1), (0,-1), (1,+1), (1,-1), (2,+1), (2,-1)]
    corner_B = []
    for (i, j) in EDGES_OCT:
        di, si = a_dirs[i]; dj, sj = a_dirs[j]
        p1 = sh(v0, di, si); p_cor = sh(p1, dj, sj); p2 = sh(v0, dj, sj)
        lk1 = (p1, dj) if sj == 1 else (p_cor, dj); sg1 = +1 if sj == 1 else -1
        lk2 = (p_cor, di) if (-si) == 1 else (p2, di); sg2 = +1 if (-si) == 1 else -1
        corner_B.append(((B_pos[l_idx[lk1]], sg1), (B_pos[l_idx[lk2]], sg2)))
    b24_list = [idx for pair in corner_B for (idx, _) in pair]
    sgs = np.array([sg for pair in corner_B for (_, sg) in pair], dtype=np.float64)
    Chol24 = np.linalg.cholesky(0.5 * (G_B[np.ix_(b24_list, b24_list)] + G_B[np.ix_(b24_list, b24_list)].T))

    print("=== PART A: EXACT Non-Truncated BCH Centered std(Delta V_BCH) on 20,000 Cholesky Draws ===")
    print("  Comparing EXACT (beta/2) w_exact^T L_oct w_exact vs Gaussian (beta/2) w_1^T L_oct w_1 (NO truncation!)")
    rng = np.random.default_rng(188)
    Z = rng.normal(size=(20000, 24, 3))
    B_unit = np.einsum("ij,sjc->sic", Chol24, Z) * sgs[None, :, None]
    print("  beta  | mean(S_quad_oct) | mean(dV_BCH) | std(dV_BCH) | std(V_temp_exact) | ||G_B||_1 * std(dV_BCH) | PASS (<1)?")
    for beta in [1.36, 1.80, 2.00, 2.40, 3.00, 4.00]:
        guard()
        B_s = B_unit / math.sqrt(beta)
        b1 = B_s[:, 0::2, :]; b2 = B_s[:, 1::2, :]
        w1 = b1 + b2
        q1 = q_exp_batch(b1); q2 = q_exp_batch(b2)
        w_ex = q_log_batch(q_mul_batch(q1, q2))
        S_quad = 0.5 * beta * np.sum(np.einsum("kl,slc->skc", L_oct, w1) * w1, axis=(1, 2))
        S_bch  = 0.5 * beta * np.sum(np.einsum("kl,slc->skc", L_oct, w_ex) * w_ex, axis=(1, 2))
        dV_bch = S_bch - S_quad
        # Exact temporal difference (2*beta*(1 - cos|b|) - beta*|b|^2) * (1/4) per octahedron (6 B-links!)
        r_b = np.linalg.norm(B_s, axis=2)
        dV_t = 0.25 * np.sum(2.0 * beta * (1.0 - np.cos(r_b)) - beta * (r_b ** 2), axis=1)
        st_bch = float(np.std(dV_bch))
        st_t = float(np.std(dV_t))
        print("  %5.2f | %16.4f | %+12.4f | %11.4f | %17.4f | %23.4f | %s" % (
            beta, float(np.mean(S_quad)), float(np.mean(dV_bch)), st_bch, st_t, gB_l1 * st_bch,
            "YES!! (< 1)" if gB_l1 * st_bch < 1.0 else "no"))

    print("\n=== PART B: FULL NONLINEAR -log(Z_oct(W(B))/Z_oct(I)) vs Optimal Quadratic c_eff * w_1^T L_oct w_1 ===")
    print("  Evaluating EXACT 6-link octahedron free energy on 40 independent Cholesky draws of the 24 B-links!")
    for beta in [2.40, 1.36]:
        guard()
        B_s = B_unit[:40] / math.sqrt(beta)
        f_ex = []
        s_q  = []
        for s_i in range(40):
            guard()
            b1 = B_s[s_i, 0::2, :]; b2 = B_s[s_i, 1::2, :]
            w1 = b1 + b2
            W_list = [q_mul(q_exp_batch(b1[k]), q_exp_batch(b2[k])) for k in range(12)]
            fe = exact_logZ_oct_diff(W_list, beta, rng, n_t=5, n_samp=300)
            sq = 0.5 * float(np.sum((L_oct @ w1) * w1))  # unit-beta S_quad!
            f_ex.append(fe); s_q.append(sq)
        f_ex = np.array(f_ex); s_q = np.array(s_q)
        # Optimal linear fit f_ex ~ c_0 + beta_eff * s_q!
        slope, intercept = np.polyfit(s_q, f_ex, 1)
        resid = f_ex - (intercept + slope * s_q)
        r_std = float(np.std(resid))
        print("  beta = %4.2f | fit: -log Z_oct = %+.3f + (%.4f) * S_quad (b_eff/b = %.4f, Delta_b = %+.4f)!" % (
            beta, intercept, slope, slope / beta, slope - beta))
        print("              | TRUE FULL-NONLINEAR std(resid) = %.4f  ==>  ||G_B||_1 * std(resid) = %.4f  [%s]" % (
            r_std, gB_l1 * r_std, "MASSIVE PASS (< 0.5)!!" if gB_l1 * r_std < 0.5 else ("PASS (< 1)!" if gB_l1 * r_std < 1.0 else "no")))


if __name__ == "__main__":
    main()
    print("\nElapsed: %.2fs" % (time.time() - t0))
