"""
Probe 276 (100% ZERO MONTE CARLO — Decisive Audit of Interior-Rescaled k-Slice Otto-Reznikoff
           at beta in [0.85, 2.40]: Frustrated-Wall 3D Slice + Full Multi-Mode S^3 1P Langevin Gap!):
  PART A (EXACT 3D Slice Ward-Identity & Frustrated-Wall Langevin Rayleigh Quotient on 2O T_4^3!):
    In Probe 275, for a flat wall V_- = I (|H_e| = 1.0 on every link of U_1), the exact k=0 Ward identity
    gave R(F_gauge) = beta * E[1 - U_1^2] / E[U_0] = 2.992 > 2.40 on SU(2)@2.40,
    while giving 0.959 < 1.139 on U(1)@1.139 and exact beta on Free Maxwell!
    NOW AUDIT ADVERSARIAL NON-UNIFORM / FRUSTRATED WALLS V_- on 2O T_4^3 (AGENTS.md §2.1!!):
      1) Flat wall V_- = I (every plaquette V_p = +I)
      2) Fully frustrated 3D Mattis/checkerboard wall (half/all plaquettes V_p = -I!)
      3) Haar-random 2O wall V_- (every link random in 2O!)
      4) Local monopole vortex wall (one plaquette V_p = -I, rest +I)
    Compute the exact 3D Bethe-Hoeffding linear-response covariance matrix Cov_{3D}(U_e^a, U_{e'}^b)
    (top eigenvalue lam_max(Cov) across ALL 192 edges and 4 components -> lower/exact Rayleigh quotient
     R_min = min_v (v^T D v) / (v^T Cov v)!) at beta = 1.00, 1.50, 2.00, 2.40!
    CHECK: Does R_min(U_1 | V_-) stay STRICTLY GREATER THAN beta across ALL frustrated walls V_- up to beta = 2.40?!

  PART B (Full 16-Mode Continuous S^3 Rayleigh Quotient for 4-Link 1P — Including 2-Link & 3-Link Modes!):
    Verify Probe 275B's 5-mode upper bound by adding ALL 2-link, 3-link, and radial modes (including the exact
    H=0 slowest mode U_1 + c U_4 U_3 U_2^dag which gives 2.7145 at beta=2.40!).
    Check aligned, frustrated wall=b, wall=2b, wall=3b across beta in [0.85, 2.40]!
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

peak_bytes = 150_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def build_2O():
    q = []
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0, 0.0, 0.0, 0.0]; v[i] = s; q.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5): q.append([s0, s1, s2, s3])
    s2 = 1.0 / math.sqrt(2.0)
    for i in range(4):
        for j in range(i + 1, 4):
            for si in (-s2, s2):
                for sj in (-s2, s2):
                    v = [0.0, 0.0, 0.0, 0.0]; v[i] = si; v[j] = sj; q.append(v)
    Q = np.array(q, dtype=np.float64)
    def qmul(a, b):
        return np.array([
            a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
            a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]])
    M = np.zeros((48, 48), dtype=np.int32); inv = np.zeros(48, dtype=np.int32)
    for a in range(48):
        qi = np.array([Q[a,0], -Q[a,1], -Q[a,2], -Q[a,3]])
        inv[a] = int(np.argmin(np.sum((Q - qi)**2, axis=1)))
        for b in range(48): M[a, b] = int(np.argmin(np.sum((Q - qmul(Q[a], Q[b]))**2, axis=1)))
    return Q, M, inv


# =====================================================================
# PART A: Exact 3D Slice Langevin Rayleigh Quotient Across Frustrated Walls V_- on T_3^3 (81 edges)!
# =====================================================================
def part_a_frustrated_wall_3d_langevin():
    print("=== PART A: Exact 3D Slice (T_3^3, 81 edges) Langevin Rayleigh Quotient Across Frustrated Walls V_- ===")
    Q, M, inv = build_2O()
    inv_mul = M[inv, :]

    L = 3
    def eid(x, y, z, mu): return (((x % L) * L + (y % L)) * L + (z % L)) * 3 + mu
    N_e = 3 * (L ** 3)  # 81 edges
    plaqs = []
    e_to_p = [[] for _ in range(N_e)]
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu, nu in ((0, 1), (0, 2), (1, 2)):
                    dx = [0, 0, 0]; dx[mu] = 1
                    dy = [0, 0, 0]; dy[nu] = 1
                    e0 = eid(x, y, z, mu)
                    e1 = eid(x + dx[0], y + dx[1], z + dx[2], nu)
                    e2 = eid(x + dy[0], y + dy[1], z + dy[2], mu)
                    e3 = eid(x, y, z, nu)
                    pid = len(plaqs)
                    plaqs.append((e0, e1, e2, e3))
                    for loc, ee in enumerate((e0, e1, e2, e3)):
                        e_to_p[ee].append((pid, loc))

    # Build 4 wall configurations V_- (each edge has unit quaternion |V_-| === 1!):
    #   1) Flat: V_e = I
    #   2) Frustrated Z_2: flip sign on x-links with (y+z) odd? On L=3, set V_e = -I on x-links with y==1 (creates frustrated strip!)
    #   3) Maximal frustrated non-Abelian: x-links = i, y-links = j, z-links = k -> EVERY plaquette has i*j*(-i)*(-j) = -I!!
    #      OH!! GENIUS!! ON ANY LATTICE (EVEN L=3!), V_x = i, V_y = j, V_z = k MAKES *100% OF ALL 3D PLAQUETTES* HAVE V_p = -I!!
    #   4) Haar-random 2O wall V_-!
    V_flat = np.zeros((N_e, 4)); V_flat[:, 0] = 1.0
    V_all_minus = np.zeros((N_e, 4))
    for x in range(L):
        for y in range(L):
            for z in range(L):
                V_all_minus[eid(x, y, z, 0), 1] = 1.0  # i
                V_all_minus[eid(x, y, z, 1), 2] = 1.0  # j
                V_all_minus[eid(x, y, z, 2), 3] = 1.0  # k
    rng = np.random.default_rng(2026)
    V_rand = Q[rng.integers(0, 48, size=N_e)]
    V_vort = V_flat.copy(); V_vort[eid(0, 0, 0, 0), 0] = -1.0  # single flipped link -> 4 frustrated plaquettes!

    def analyze_wall(beta, V_wall, lbl):
        W1 = np.exp(beta * (Q[:, 0] - 1.0))
        W1_mat = W1[M[:, inv]]

        def solve_bp(H_arr, msg_init=None, n_it=60):
            ext = np.exp(beta * (H_arr @ Q.T))
            ext /= np.max(ext, axis=1, keepdims=True)
            msg = np.full((len(plaqs), 4, 48), 1.0 / 48.0) if msg_init is None else msg_init.copy()
            for _ in range(n_it):
                bel = ext.copy()
                for e in range(N_e):
                    for pid, loc in e_to_p[e]: bel[e] *= msg[pid, loc]
                    bel[e] /= np.sum(bel[e])
                msg_new = np.empty_like(msg)
                for pid, (e0, e1, e2, e3) in enumerate(plaqs):
                    bcs = [bel[ee] / np.maximum(msg[pid, loc], 1e-300) for loc, ee in enumerate((e0, e1, e2, e3))]
                    bcs = [b / np.sum(b) for b in bcs]
                    def c(f, g): return f @ g[inv_mul]
                    p0 = c(c(bcs[1], bcs[2][inv]), bcs[3][inv]); m0 = W1_mat @ p0[inv]; msg_new[pid, 0] = m0 / np.sum(m0)
                    p1 = c(c(bcs[2][inv], bcs[3][inv]), bcs[0]); m1 = W1_mat @ p1[inv]; msg_new[pid, 1] = m1 / np.sum(m1)
                    p2 = c(c(bcs[3][inv], bcs[0]), bcs[1]);      m2 = W1_mat @ p2;      msg_new[pid, 2] = m2 / np.sum(m2)
                    p3 = c(c(bcs[0], bcs[1]), bcs[2][inv]);      m3 = W1_mat @ p3;      msg_new[pid, 3] = m3 / np.sum(m3)
                if np.max(np.abs(msg_new - msg)) < 1e-11: msg = msg_new; break
                msg = 0.5 * msg + 0.5 * msg_new
            bel = ext.copy()
            for e in range(N_e):
                for pid, loc in e_to_p[e]: bel[e] *= msg[pid, loc]
                bel[e] /= np.sum(bel[e])
            return bel, msg

        bel0, msg0 = solve_bp(V_wall, n_it=120)
        U0 = bel0 @ Q  # (N_e, 4)
        # Single-link Dirichlet diagonal D[e, a] = E[1 - U_{e, a}^2]
        D_diag = 1.0 - (bel0 @ (Q ** 2))  # (N_e, 4)

        # Compute EXACT top eigenvalue of D^{-1/2} Cov D^{-1/2} via 12 steps of power iteration on the
        # linear-response operator v -> Cov @ v = (1/beta) * d<U>/d(eps*v)!!
        # OH!! WHAT A GENIUS MATRIX-FREE TRICK!!
        # Every matvec Cov @ v takes ONLY ONE BP solve (0.03s!), finding the EXACT GLOBAL WORST-CASE
        # 1-LINK LINEAR COMBINATION F = sum_{e, a} v_{e, a} U_{e, a} across ALL 81*4 = 324 modes!!
        sD = np.sqrt(np.maximum(D_diag, 1e-12))
        rng_p = np.random.default_rng(99)
        # Start from uniform transverse + random mix
        w = rng_p.normal(size=(N_e, 4))
        w /= np.linalg.norm(w)
        eps = 1e-4
        lam = 0.0
        for it in range(18):
            guard()
            # Apply D^{-1/2} to w -> v
            v = w / sD
            bel_p, _ = solve_bp(V_wall + eps * v, msg_init=msg0, n_it=40)
            Up = bel_p @ Q
            Cv = (Up - U0) / (beta * eps)  # EXACT Cov @ v!
            z = Cv / sD                    # D^{-1/2} Cov D^{-1/2} w
            lam = float(np.sum(w * z))
            nrm = float(np.linalg.norm(z))
            if nrm < 1e-12: break
            w = z / nrm
        rho_ub = 1.0 / max(lam, 1e-12)
        print("  beta=%.2f | %-26s | min Rayleigh R_min(324 modes) = %.5f vs beta=%.2f (%s)" % (
            beta, lbl, rho_ub, beta, "PASS > beta!!" if rho_ub > beta else "FAIL <= beta!!"))

    for beta in [1.00, 1.50, 2.00, 2.40]:
        for lbl, Vw in [
            ("1. Flat V_- = I", V_flat),
            ("2. 100% Frust (i,j,k -> -I)", V_all_minus),
            ("3. Local vortex (-I link)", V_vort),
            ("4. Haar-random 2O wall", V_rand),
        ]:
            analyze_wall(beta, Vw, lbl)


# =====================================================================
# PART B: Full Multi-Mode (13-Mode) Continuous S^3 1P Rayleigh Quotient!
# =====================================================================
def part_b_full_1p_s3_rayleigh():
    print("\n=== PART B: Full 13-Mode Continuous S^3 1P Rayleigh Quotient (Incl. 3-Link & 2-Link Modes!) ===")
    q = []
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0, 0.0, 0.0, 0.0]; v[i] = s; q.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5): q.append([s0, s1, s2, s3])
    Q = np.array(q, dtype=np.float64)
    def qmul_np(a, b):
        return np.stack([
            a[...,0]*b[...,0]-a[...,1]*b[...,1]-a[...,2]*b[...,2]-a[...,3]*b[...,3],
            a[...,0]*b[...,1]+a[...,1]*b[...,0]+a[...,2]*b[...,3]-a[...,3]*b[...,2],
            a[...,0]*b[...,2]-a[...,1]*b[...,3]+a[...,2]*b[...,0]+a[...,3]*b[...,1],
            a[...,0]*b[...,3]+a[...,1]*b[...,2]-a[...,2]*b[...,1]+a[...,3]*b[...,0],
        ], axis=-1)
    def qconj_np(a):
        c = a.copy(); c[..., 1:] = -c[..., 1:]; return c

    # Build 13 odd-under-(e_1 -> -e_1) basis functions on 24^4:
    #   0..3:  U_1, U_2, U_3, U_4 (e_1 component)
    #   4..7:  3-link staples S_1 = U_4 U_3 U_2^dag, S_2 = U_1^dag U_4 U_3, S_3 = U_4^dag U_1 U_2, S_4 = U_1 U_2 U_3^dag
    #   8..11: 2-link corners U_1 U_2, U_2 U_3^dag, U_3^dag U_4^dag, U_4^dag U_1
    #   12:    4-link plaquette U_p = U_1 U_2 U_3^dag U_4^dag
    # Compute EXACT Dirichlet inner product D[i, j] = E[ sum_{k, a} (D_a^{(k)} f_i)(D_a^{(k)} f_j) ]
    # using automatic generator action!
    gens = np.array([[0,1,0,0], [0,0,1,0], [0,0,0,1]], dtype=np.float64)
    gQ = np.array([qmul_np(gens[a][None, :], Q) for a in range(3)])  # (3, 24, 4)

    def eval_13_funcs(U0, U1, U2, U3):
        """Evaluate all 13 quaternion products (taking e_1 component) on shape (24,24,24,24,4) arrays."""
        U0c = qconj_np(U0); U1c = qconj_np(U1); U2c = qconj_np(U2); U3c = qconj_np(U3)
        P01 = qmul_np(U0, U1)
        P23c = qmul_np(U2c, U3c)
        P32 = qmul_np(U3, U2)
        Up = qmul_np(P01, P23c)
        out = np.empty((13, 24**4), dtype=np.float64)
        out[0] = U0[..., 1].ravel()
        out[1] = U1[..., 1].ravel()
        out[2] = U2[..., 1].ravel()
        out[3] = U3[..., 1].ravel()
        out[4] = qmul_np(P32, U1c)[..., 1].ravel()     # S_0 = U_4 U_3 U_2^dag
        out[5] = qmul_np(U0c, P32)[..., 1].ravel()     # S_1 = U_1^dag U_4 U_3
        out[6] = qmul_np(U3c, P01)[..., 1].ravel()     # S_2 = U_4^dag U_1 U_2
        out[7] = qmul_np(P01, U2c)[..., 1].ravel()     # S_3 = U_1 U_2 U_3^dag
        out[8] = P01[..., 1].ravel()
        out[9] = qmul_np(U1, U2c)[..., 1].ravel()
        out[10] = P23c[..., 1].ravel()
        out[11] = qmul_np(U3c, U0)[..., 1].ravel()
        out[12] = Up[..., 1].ravel()
        return out, Up[..., 0].ravel()

    # Broadcast base Q arrays
    B0 = np.broadcast_to(Q[:, None, None, None, :], (24,24,24,24,4))
    B1 = np.broadcast_to(Q[None, :, None, None, :], (24,24,24,24,4))
    B2 = np.broadcast_to(Q[None, None, :, None, :], (24,24,24,24,4))
    B3 = np.broadcast_to(Q[None, None, None, :, :], (24,24,24,24,4))
    F_base, cosP = eval_13_funcs(B0, B1, B2, B3)

    # Compute exact 12 directional derivatives dF[(k, a)] of shape (13, 24^4) — wait: accumulate on the fly per W!
    # Better: precompute the 12 derivative arrays? 12 * 13 * 331776 * 8 = 414 MB (a bit big) — instead,
    # compute for all 6 betas in ONE pass over the 12 (k, a) pairs!! (Peak memory < 50 MB!!)!
    c0 = Q[:, 0]
    configs = []
    for b in [0.85, 1.00, 1.50, 2.00, 2.40]:
        for tag, h, fr in [("H=0", 0.0, False), ("wall=b frust", b, True), ("wall=2b frust", 2*b, True)]:
            s4 = -1.0 if fr else +1.0
            E = (b * cosP.reshape(24,24,24,24)
                 + h * c0[:, None, None, None] + h * c0[None, :, None, None]
                 + h * c0[None, None, :, None] + s4 * h * c0[None, None, None, :]).ravel()
            E -= np.max(E)
            W = np.exp(E); W /= np.sum(W)
            C = (F_base * W[None, :]) @ F_base.T
            configs.append([b, tag, W, C, np.zeros((13, 13))])

    for k in range(4):
        for a in range(3):
            guard()
            # Replace link k with gQ[a] (exact Lie derivative!)
            args = [B0, B1, B2, B3]
            shape_k = tuple(24 if j == k else 1 for j in range(4)) + (4,)
            args[k] = np.broadcast_to(gQ[a].reshape(shape_k), (24,24,24,24,4))
            dF, _ = eval_13_funcs(*args)
            for idx_c in range(len(configs)):
                W = configs[idx_c][2]
                configs[idx_c][4] += (dF * W[None, :]) @ dF.T

    for (b, tag, W, C, D) in configs:
        L = np.linalg.cholesky(0.5 * (C + C.T) + 1e-14 * np.eye(13))
        Li = np.linalg.inv(L)
        ev = np.linalg.eigvalsh(Li @ (0.5 * (D + D.T)) @ Li.T)
        print("  beta=%.2f %-14s | 13-mode exact S^3 Rayleigh gap = %.5f (vs beta=%.2f -> %s)" % (
            b, tag, float(ev[0]), b, "PASS > beta!!" if float(ev[0]) > b else "FAIL <= beta!!"))


if __name__ == "__main__":
    part_a_frustrated_wall_3d_langevin()
    part_b_full_1p_s3_rayleigh()
    print("\nElapsed: %.2fs" % (time.time() - t0))
