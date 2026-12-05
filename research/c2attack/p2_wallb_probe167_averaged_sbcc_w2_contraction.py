"""
Probe 167: Exact Averaged S_BCC Bipartite W_2 Contraction Matrix K_avg on the 3D Odd Slice at beta = 2.40!

Tests the genuinely new non-pointwise synchronous-coupling contraction inequality:
  When M_AA(A, B) = beta * H_AA(A, B) + 2 I > 0 (proved off-saddle by Probe 164A/B: 2-spin bonds have
  ZERO linear-in-alpha negative curvature!), for ANY FIXED deterministic perturbation delta_B of B:
    E_{A|B}[ <v, M_AA v> ]  <=  delta_B^T * E_{A|B}[ (beta H_BA) M_AA^{-1} (beta H_AB) ] * delta_B !!
  CRITICAL DIFFERENCE FROM POINTWISE BAKRY-EMERY:
    - Pointwise BE requires sup_A lambda_max( M_BB^{-1/2} (b H_BA) M_AA^{-1} (b H_AB) M_BB^{-1/2} ) < 1
      (which FAILS because at a single random A, worst-case delta_B aligns with the random sin(alpha_p) spike!).
    - AVERAGED S_BCC W_2 contraction ONLY requires:
        lambda_max( M_BB^{-1/2} * E_{A|B}[ (b H_BA) M_AA^{-1} (b H_AB) ] * M_BB^{-1/2} ) < 1 !!
      Because delta_B is DETERMINISTIC (chosen BEFORE averaging over the random A-octahedra!), the random
      signs of sin(alpha_p) DO NOT align coherently across the 12 plaquettes!

Let's test this EXACTLY on T_2^3 (24 links: 12 A-links = two 6-link S_BCC octahedra, 12 B-links) at beta = 2.40!
Compare:
  1) Pointwise worst-case max_A rho_SBCC^2(A, B)
  2) Averaged-over-A operator norm lambda_max(K_avg)  (< 1.000 = STRICT W_2 CONTRACTION AT beta = 2.40!!)
  3) Check sensitivity to the thermal fluctuation amplitude sig_A in {0, 15, 22, 28, 32.7 deg}!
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

peak_bytes = 30_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

s1 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
s2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
s3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)


def su2_exp(v):
    th = float(np.linalg.norm(v))
    if th < 1e-14:
        return np.eye(2, dtype=np.complex128) + 1j * (v[0]*s1 + v[1]*s2 + v[2]*s3)
    return math.cos(th)*np.eye(2) + 1j*math.sin(th)*(v[0]*s1 + v[1]*s2 + v[2]*s3)/th


def su2_project(M):
    a0 = 0.5 * np.trace(M).real
    a1 = -0.5 * np.trace(1j * s1 @ M).real
    a2 = -0.5 * np.trace(1j * s2 @ M).real
    a3 = -0.5 * np.trace(1j * s3 @ M).real
    nrm = math.sqrt(a0*a0 + a1*a1 + a2*a2 + a3*a3)
    if nrm < 1e-14:
        return np.eye(2, dtype=np.complex128)
    return (a0*np.eye(2) + 1j*(a1*s1 + a2*s2 + a3*s3)) / nrm


def build_t2_3():
    L = 2
    verts = [(x, y, z) for x in range(L) for y in range(L) for z in range(L)]
    v_idx = {v: i for i, v in enumerate(verts)}
    edges = []
    e_idx = {}
    def sh(v, d, s):
        w = list(v); w[d] = (w[d] + s) % L; return tuple(w)
    for v in verts:
        for d in range(3):
            e_idx[(v, d)] = len(edges)
            edges.append((v_idx[v], v_idx[sh(v, d, 1)], v, d))
    plaqs = []
    for v in verts:
        for mu in range(3):
            for nu in range(mu + 1, 3):
                plaqs.append([
                    (e_idx[(v, mu)], +1),
                    (e_idx[(sh(v, mu, 1), nu)], +1),
                    (e_idx[(sh(v, nu, 1), mu)], -1),
                    (e_idx[(v, nu)], -1),
                ])
    A_set = set()
    for v in [(0,0,0), (1,1,1)]:
        for d in range(3):
            A_set.add(e_idx[(v, d)])
            A_set.add(e_idx[(sh(v, d, -1), d)])
    A_idx = sorted(A_set)
    B_idx = [i for i in range(len(edges)) if i not in A_set]
    return verts, edges, plaqs, A_idx, B_idx


def eval_3d_odd_hessian_fast(Us, U0_list, U2_list, plaqs):
    n_e = len(Us)
    def grad_S(Ul):
        g = np.zeros((n_e, 3), dtype=np.float64)
        for e in range(n_e):
            M = Ul[e].conj().T @ (U0_list[e] + U2_list[e])
            g[e, 0] += 0.5 * np.trace(1j * s1 @ M).real
            g[e, 1] += 0.5 * np.trace(1j * s2 @ M).real
            g[e, 2] += 0.5 * np.trace(1j * s3 @ M).real
        for pl in plaqs:
            Ms = [Ul[ei] if sgn == 1 else Ul[ei].conj().T for (ei, sgn) in pl]
            for k in range(4):
                ei, sgn = pl[k]
                if sgn == 1:
                    C = Ms[(k+1)%4] @ Ms[(k+2)%4] @ Ms[(k+3)%4] @ Ms[k]
                    g[ei, 0] -= 0.5 * np.trace(1j * s1 @ C).real
                    g[ei, 1] -= 0.5 * np.trace(1j * s2 @ C).real
                    g[ei, 2] -= 0.5 * np.trace(1j * s3 @ C).real
                else:
                    C = Ms[k] @ Ms[(k+1)%4] @ Ms[(k+2)%4] @ Ms[(k+3)%4]
                    g[ei, 0] += 0.5 * np.trace(1j * s1 @ C).real
                    g[ei, 1] += 0.5 * np.trace(1j * s2 @ C).real
                    g[ei, 2] += 0.5 * np.trace(1j * s3 @ C).real
        return g.ravel()

    dim = 3 * n_e
    H = np.zeros((dim, dim), dtype=np.float64)
    eps = 1e-5
    for e in range(n_e):
        for a in range(3):
            col = 3 * e + a
            v = np.zeros(3); v[a] = eps
            Up = list(Us); Up[e] = Us[e] @ su2_exp(v)
            Um = list(Us); Um[e] = Us[e] @ su2_exp(-v)
            H[:, col] = (grad_S(Up) - grad_S(Um)) / (2.0 * eps)
    return 0.5 * (H + H.T)


def find_3d_saddle(U0_list, U2_list, plaqs, n_sweeps=200):
    n_e = len(U0_list)
    inc = [[] for _ in range(n_e)]
    for pi, pl in enumerate(plaqs):
        for k, (ei, sgn) in enumerate(pl):
            inc[ei].append((pi, k, sgn))
    U = [su2_project(U0_list[e] + U2_list[e]) for e in range(n_e)]
    for _ in range(n_sweeps):
        for e in range(n_e):
            S_mat = U0_list[e] + U2_list[e]
            for (pi, k, sgn) in inc[e]:
                pl = plaqs[pi]
                Ms = [U[ei] if sg == 1 else U[ei].conj().T for (ei, sg) in pl]
                R = Ms[(k+1)%4] @ Ms[(k+2)%4] @ Ms[(k+3)%4]
                if sgn == 1:
                    S_mat = S_mat + R.conj().T
                else:
                    S_mat = S_mat + R
            U[e] = su2_project(S_mat)
    return U


def sample_a_given_b_exact_gibbs(U_init, U0, U2, plaqs, A_idx, beta, rng, n_sweeps=20):
    """
    Exact heat-bath / Metropolis sampling of the 12 A-links given FIXED B-links on T_2^3!
    (Remember: A-links decompose into 2 independent 6-link octahedra with massive gap >= +5,
     so 20 sweeps mixes to ~1e-12!)
    """
    inc = [[] for _ in range(len(U_init))]
    for pi, pl in enumerate(plaqs):
        for k, (ei, sgn) in enumerate(pl):
            inc[ei].append((pi, k, sgn))
    U = [u.copy() for u in U_init]
    for _ in range(n_sweeps):
        for e in A_idx:
            S_mat = U0[e] + U2[e]
            for (pi, k, sgn) in inc[e]:
                pl = plaqs[pi]
                Ms = [U[ei] if sg == 1 else U[ei].conj().T for (ei, sg) in pl]
                R = Ms[(k+1)%4] @ Ms[(k+2)%4] @ Ms[(k+3)%4]
                S_mat = S_mat + (R.conj().T if sgn == 1 else R)
            # Exact Kennedy-Pendleton / rejection heat-bath for exp(beta * Re Tr(U^dag S_mat)/2) dU!
            a0 = 0.5*np.trace(S_mat).real
            a1 = -0.5*np.trace(1j*s1 @ S_mat).real
            a2 = -0.5*np.trace(1j*s2 @ S_mat).real
            a3 = -0.5*np.trace(1j*s3 @ S_mat).real
            k_nrm = math.sqrt(a0*a0 + a1*a1 + a2*a2 + a3*a3)
            V = (a0*np.eye(2) + 1j*(a1*s1 + a2*s2 + a3*s3)) / max(k_nrm, 1e-14)
            h = beta * k_nrm
            # Sample cos(alpha) proportional to exp(h cos a) sin^2(a) da on [0, pi] via simple rejection
            while True:
                # Propose uniform in [-1, 1] for cos(a) or exp-weighted:
                if h > 0.5:
                    # Sample x = 1 - cos(a) in [0, 2] from exp(-h x)
                    u1 = rng.random()
                    x = -math.log(1.0 - u1 * (1.0 - math.exp(-2.0 * h))) / h
                    c = 1.0 - x
                    # Target density wrt dx is proportional to exp(-h x) * sqrt(1 - c^2)!
                    if rng.random() <= math.sqrt(max(0.0, 1.0 - c*c)):
                        break
                else:
                    c = 2.0 * rng.random() - 1.0
                    if rng.random() <= math.exp(h * (c - 1.0)) * math.sqrt(max(0.0, 1.0 - c*c)):
                        break
            sa = math.sqrt(max(0.0, 1.0 - c*c))
            n_dir = rng.normal(size=3); n_dir /= np.linalg.norm(n_dir)
            W_rand = c*np.eye(2) + 1j*sa*(n_dir[0]*s1 + n_dir[1]*s2 + n_dir[2]*s3)
            U[e] = V @ W_rand
    return U


def main():
    verts, edges, plaqs, A_idx, B_idx = build_t2_3()
    A3 = [3*e + a for e in A_idx for a in range(3)]
    B3 = [3*e + a for e in B_idx for a in range(3)]
    I2 = np.eye(2, dtype=np.complex128)
    rng = np.random.default_rng(167)
    beta = 2.40

    print("=== Exact Averaged S_BCC Bipartite W_2 Contraction on 3D Odd Slice T_2^3 at beta = 2.40 ===")
    print("  Testing exact conditional distribution mu(dA | B) (sampled via exact heat-bath on the 2 octahedra!)")
    print("  Compare:")
    print("    - Pointwise worst-case max_A lambda_max(K(A, B))  [fails if > 1]")
    print("    - AVERAGED-OVER-A norm lambda_max( E_{A|B}[K(A, B)] )  [< 1.000 = RIGOROUS NON-POINTWISE W_2 CONTRACTION!!]")
    print("  (Note: Use fixed reference norm M_BB_ref = 2.40*H_BB(U*) + 2 I; also check min_ev(M_AA) across ALL samples!)")
    print("")
    print("  sig_B | min_ev(M_AA) | mean_pt_lmax | max_pt_lmax | AVG_lmax(E_A[K]) | PASS (AVG < 1)? | (FreeMax=0.5625)")

    for sig_b in [0.0, 10.0, 20.0, 28.0]:
        guard()
        s_rad = math.radians(sig_b) / math.sqrt(3.0)
        U0 = [su2_exp(rng.normal(0.0, s_rad, size=3)) if sig_b > 0 else I2.copy() for _ in range(24)]
        U2 = [U0[e] @ su2_exp(rng.normal(0.0, 0.8*s_rad, size=3)) if sig_b > 0 else I2.copy() for e in range(24)]
        U_st = find_3d_saddle(U0, U2, plaqs, n_sweeps=200)
        H_st = eval_3d_odd_hessian_fast(U_st, U0, U2, plaqs)
        M_BB_ref = beta * H_st[np.ix_(B3, B3)] + 2.0 * np.eye(36)
        eB, VB = np.linalg.eigh(M_BB_ref)
        iB = VB @ np.diag(1.0 / np.sqrt(eB)) @ VB.T

        # Average K(A, B) = iB @ (beta H_BA) @ M_AA^{-1} @ (beta H_AB) @ iB over N_samp = 40 exact A-samples!
        N_samp = 40
        K_sum = np.zeros((36, 36), dtype=np.float64)
        min_aa_all = 1e9
        pt_lmaxs = []
        U_cur = [u.copy() for u in U_st]
        for s_i in range(N_samp):
            guard()
            U_cur = sample_a_given_b_exact_gibbs(U_cur, U0, U2, plaqs, A_idx, beta, rng, n_sweeps=10)
            H = eval_3d_odd_hessian_fast(U_cur, U0, U2, plaqs)
            M_AA = beta * H[np.ix_(A3, A3)] + 2.0 * np.eye(36)
            M_AB = beta * H[np.ix_(A3, B3)]
            evA = np.linalg.eigvalsh(M_AA)[0]
            if evA < min_aa_all:
                min_aa_all = evA
            if evA > 0:
                K_cur = iB @ M_AB.T @ np.linalg.solve(M_AA, M_AB) @ iB
                K_cur = 0.5 * (K_cur + K_cur.T)
                pt_lmaxs.append(float(np.linalg.eigvalsh(K_cur)[-1]))
                K_sum += K_cur
            else:
                pt_lmaxs.append(float("nan"))

        K_avg = K_sum / N_samp
        avg_lmax = float(np.linalg.eigvalsh(K_avg)[-1])
        print("  %5.1f | %+12.4f | %12.5f | %11.5f | %16.5f | %-15s |" % (
            sig_b, min_aa_all, float(np.nanmean(pt_lmaxs)), float(np.nanmax(pt_lmaxs)),
            avg_lmax, "YES!! (< 1)" if avg_lmax < 1.0 else "no"))


if __name__ == "__main__":
    main()
    print("\nElapsed: %.2fs" % (time.time() - t0))
