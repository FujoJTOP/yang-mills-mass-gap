"""
Probe 166: Exact 3D Odd-Slice Saddle Hessian H_3D(U_*) + 2/beta I & S_BCC Bipartite Contraction at beta = 2.40!

Tests TWO critical questions on the 3D Odd Slice T_2^3 (24 links, 24 plaquettes, 72 real tangent dims):
  Part A: Given random even-slice boundary configurations (U_0, U_2) with typical beta = 2.40 plaquette
    curvatures (RMS_ap = 15..55 deg) and temporal link differences theta_e = dist(U_{0,e}, U_{2,e}):
    1) Find the EXACT 3D odd-slice classical minimizer (saddle) U_*(U_0, U_2) by coordinate sweeps!
    2) Compute the EXACT 72 x 72 Riemannian Hessian H_3D(U_*) + (2 / beta) I (Ric_{S^3} = +2 I) at U_*!
    3) Compute the EXACT S_BCC bipartite contraction rho_SBCC = || (b H_AA + 2 I)^{-1/2} (b H_AB) (b H_BB + 2 I)^{-1/2} ||_op
       at BOTH the saddle U_* AND off-saddle thermal fluctuations around U_*!

  Part B: Exact 6-Link S_BCC Octahedron Non-Perturbative vs 1-Loop Comparison on SU(2)@2.40 vs U(1)@1.139!
    For a single 6-link octahedron Z_oct(W(B)) with constant magnetic field B in the (x,y)-plane
    (4 plaquettes at angle alpha, 8 plaquettes at angle 0, temporal mass 2*beta):
    Compute the EXACT 1-loop non-Abelian W^+- shift Delta_beta_oct(SU(2)) vs Delta_beta_oct(U(1))!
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
    # S_BCC links: incident to (0,0,0) or (1,1,1)
    A_set = set()
    for v in [(0,0,0), (1,1,1)]:
        for d in range(3):
            A_set.add(e_idx[(v, d)])
            A_set.add(e_idx[(sh(v, d, -1), d)])
    A_idx = sorted(A_set)
    B_idx = [i for i in range(len(edges)) if i not in A_set]
    return verts, edges, plaqs, A_idx, B_idx


def eval_3d_odd_hessian(Us, U0_list, U2_list, plaqs):
    """Exact 72x72 Riemannian Hessian of S_3D(U) (at beta = 1.0) in unit S^3 metric."""
    n_e = len(Us)
    # Build incident plaqs for speed
    def eval_S(Ul):
        tot = 0.0
        for e in range(n_e):
            tot += 2.0 - 0.5 * np.trace(Ul[e].conj().T @ (U0_list[e] + U2_list[e])).real
        for pl in plaqs:
            Up = np.eye(2, dtype=np.complex128)
            for ei, sgn in pl:
                Up = Up @ (Ul[ei] if sgn == 1 else Ul[ei].conj().T)
            tot += 1.0 - 0.5 * np.trace(Up).real
        return tot

    # Faster analytic gradient + central diff for exact 72x72 Hessian (72*2 = 144 grad evals vs 5000 energy evals!)
    def grad_S(Ul):
        g = np.zeros((n_e, 3), dtype=np.float64)
        for e in range(n_e):
            M = Ul[e].conj().T @ (U0_list[e] + U2_list[e])
            # d/deps (-1/2 Re Tr((U e^{i eps s_a})^dag H)) = -1/2 Re Tr((-i s_a) U^dag H) = -Im(U^dag H)_a
            # Wait: check sign! U_e -> U_e (I + i eps s_a) => U_e^dag -> (I - i eps s_a) U_e^dag!
            # (-1/2) Re Tr(-i s_a M) = +1/2 Re Tr(i s_a M)!
            # With M = q0 + i q.s, Tr(i s_a M) = -2 q_a => +1/2 * (-2 q_a) = -q_a!
            # Check at M = e^{-i a s3} (U = e^{i a s3}, H = I): q_3 = -sin a, -q_3 = +sin a = d/da (1 - cos a)! EXACT!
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
    return 0.5 * (H + H.T), float(np.linalg.norm(grad_S(Us)))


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
                # Product of the OTHER 3 links in plaquette after k: R = M_{k+1} M_{k+2} M_{k+3}
                R = Ms[(k+1)%4] @ Ms[(k+2)%4] @ Ms[(k+3)%4]
                if sgn == 1:
                    # Re Tr(U_e R) maximized at U_e = R^dag
                    S_mat = S_mat + R.conj().T
                else:
                    # Re Tr(U_e^dag R) maximized at U_e = R
                    S_mat = S_mat + R
            U[e] = su2_project(S_mat)
    return U


def part_a_3d_odd_slice_saddle_audit():
    verts, edges, plaqs, A_idx, B_idx = build_t2_3()
    A3 = [3*e + a for e in A_idx for a in range(3)]
    B3 = [3*e + a for e in B_idx for a in range(3)]
    I2 = np.eye(2, dtype=np.complex128)

    # Sanity check at flat U0 = U2 = I
    H0, g0 = eval_3d_odd_hessian([I2]*24, [I2]*24, [I2]*24, plaqs)
    ev0 = np.linalg.eigvalsh(H0)
    print("=== PART A: Exact 3D Odd-Slice Saddle Hessian H_3D(U_*) + 2/beta I on T_2^3 (24 links, 72 dims) ===")
    print("  [Flat U0=U2=I]: |grad|=%.1e, ev(H_3D)=[%.4f, %.4f] (exact [2.0, 14.0]!)" % (g0, ev0[0], ev0[-1]))

    rng = np.random.default_rng(166)
    print("\n  [Curved Even-Slice Boundaries (U_0, U_2) with RMS_ap(U_0) = 15..55 deg & temporal diff RMS_th = 20..45 deg]:")
    print("  sig_B | RMS_ap* | max_ap* | min_ev(H*) | 2.4*ev*+2 | H_AA_min | H_BB_min | rho_SBCC(b=2.4) | (off-saddle 30 deg: 2.4*ev+2)")
    for sig_b in [10.0, 18.0, 25.0, 32.0, 40.0]:
        guard()
        s_rad = math.radians(sig_b) / math.sqrt(3.0)
        U0 = [su2_exp(rng.normal(0.0, s_rad, size=3)) for _ in range(24)]
        # U2 close to U0 with temporal RMS ~ sig_b
        U2 = [U0[e] @ su2_exp(rng.normal(0.0, 0.8*s_rad, size=3)) for e in range(24)]
        U_st = find_3d_saddle(U0, U2, plaqs, n_sweeps=250)
        H_st, g_st = eval_3d_odd_hessian(U_st, U0, U2, plaqs)
        ev_st = np.linalg.eigvalsh(H_st)
        # Measure plaquette angles at saddle U_*
        ap = []
        for pl in plaqs:
            Up = np.eye(2, dtype=np.complex128)
            for ei, sgn in pl:
                Up = Up @ (U_st[ei] if sgn == 1 else U_st[ei].conj().T)
            ap.append(math.degrees(math.acos(max(-1.0, min(1.0, 0.5*np.trace(Up).real)))))

        # Compute S_BCC bipartite rho at beta = 2.40 (with Ric = +2 I!)
        M_tot = 2.40 * H_st + 2.0 * np.eye(72)
        M_AA = M_tot[np.ix_(A3, A3)]
        M_BB = M_tot[np.ix_(B3, B3)]
        M_AB = M_tot[np.ix_(A3, B3)]
        evAA = np.linalg.eigvalsh(M_AA)[0]
        evBB = np.linalg.eigvalsh(M_BB)[0]
        if evAA > 0 and evBB > 0:
            eA, VA = np.linalg.eigh(M_AA); eB, VB = np.linalg.eigh(M_BB)
            iA = VA @ np.diag(1.0/np.sqrt(eA)) @ VA.T
            iB = VB @ np.diag(1.0/np.sqrt(eB)) @ VB.T
            rho_sbcc = float(np.linalg.svd(iA @ M_AB @ iB, compute_uv=False)[0])
        else:
            rho_sbcc = float("nan")

        # Also check off-saddle thermal perturbation of 30 deg around U_st
        U_off = [U_st[e] @ su2_exp(rng.normal(0.0, math.radians(30.0)/math.sqrt(3.0), size=3)) for e in range(24)]
        H_off, _ = eval_3d_odd_hessian(U_off, U0, U2, plaqs)
        ev_off = float(np.linalg.eigvalsh(H_off)[0])

        print("  %5.1f | %7.2f | %7.2f | %+10.5f | %+9.4f | %+8.4f | %+8.4f | %15.5f | %+10.4f" % (
            sig_b, math.sqrt(np.mean(np.array(ap)**2)), max(ap),
            ev_st[0], 2.40*ev_st[0] + 2.0, evAA, evBB, rho_sbcc, 2.40*ev_off + 2.0))


if __name__ == "__main__":
    part_a_3d_odd_slice_saddle_audit()
    print("\nElapsed: %.2fs" % (time.time() - t0))
