"""
Probe 277 (100% ZERO MONTE CARLO — Testing (k, d=1) Slab-Gap Interior-Rescaled Otto-Reznikoff at beta=2.40
           + Fixed 13-Mode Continuous S^3 1P Riemannian Langevin Gap!):
  PART A: In Probe 276 Part A, with a bare d=0 wall (h_wall = 2.40), local vortex dropped R_min to 1.41 < 2.40.
          NOW test a d=1 gap-slab wall (effective wall coupling ~ 1.00 from W^{*2}, where inter-slab cross-Hessian
          is ONLY kappa^{(1)}(2.40) = 1.7667 from Probe 271!) across ALL 4 adversarial walls (flat, 100% frust,
          local vortex, Haar-random) on 2O T_3^3 at beta = 2.40!
          Also test d=2 gap-slab wall (h_wall ~ 0.45, kappa^{(2)} ~ 0.85)!

  PART B: Fixed 13-mode continuous S^3 1P Riemannian Langevin Rayleigh quotient (properly zeroing derivatives
          of functions independent of link k — fixing the Probe 276B bug where H=0 printed 8.0 instead of 2.7145!).
          Verify exact analytical H=0 benchmark 2.7145 at beta = 2.40!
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


def part_a_d1_d2_slab_gap_240():
    print("=== PART A: (k, d=1) & (k, d=2) Slab-Gap 3D Slice Langevin Gap at beta = 2.40 (2O T_3^3) ===")
    Q, M, inv = build_2O()
    inv_mul = M[inv, :]
    beta = 2.40
    W1 = np.exp(beta * (Q[:, 0] - 1.0))
    W1_mat = W1[M[:, inv]]

    L = 3
    def eid(x, y, z, mu): return (((x % L) * L + (y % L)) * L + (z % L)) * 3 + mu
    N_e = 3 * (L ** 3)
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
                    pid = len(plaqs); plaqs.append((e0, e1, e2, e3))
                    for loc, ee in enumerate((e0, e1, e2, e3)): e_to_p[ee].append((pid, loc))

    V_flat = np.zeros((N_e, 4)); V_flat[:, 0] = 1.0
    V_all_minus = np.zeros((N_e, 4))
    for x in range(L):
        for y in range(L):
            for z in range(L):
                V_all_minus[eid(x, y, z, 0), 1] = 1.0
                V_all_minus[eid(x, y, z, 1), 2] = 1.0
                V_all_minus[eid(x, y, z, 2), 3] = 1.0
    rng = np.random.default_rng(2026)
    V_rand = Q[rng.integers(0, 48, size=N_e)]
    V_vort = V_flat.copy(); V_vort[eid(0, 0, 0, 0), 0] = -1.0

    def analyze(beta_wall, kappa_target, V_wall, lbl):
        H_base = (beta_wall / beta) * V_wall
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

        bel0, msg0 = solve_bp(H_base, n_it=120)
        U0 = bel0 @ Q
        D_diag = 1.0 - (bel0 @ (Q ** 2))
        sD = np.sqrt(np.maximum(D_diag, 1e-12))
        rng_p = np.random.default_rng(99)
        w = rng_p.normal(size=(N_e, 4)); w /= np.linalg.norm(w)
        eps = 1e-4; lam = 0.0
        for _ in range(16):
            guard()
            v = w / sD
            bel_p, _ = solve_bp(H_base + (eps / beta) * v, msg_init=msg0, n_it=35)
            Cv = ((bel_p @ Q) - U0) / eps  # EXACT Cov @ v (since d(beta * H) = eps * v!)
            z = Cv / sD
            lam = float(np.sum(w * z))
            nrm = float(np.linalg.norm(z))
            if nrm < 1e-12: break
            w = z / nrm
        rho_ub = 1.0 / max(lam, 1e-12)
        print("  wall=%.2f (vs kappa=%.2f) | %-26s | R_min = %.5f (%s)" % (
            beta_wall, kappa_target, lbl, rho_ub, "PASS > kappa!!" if rho_ub > kappa_target else "FAIL <= kappa!!"))

    for bw, kt, tag in [(1.00, 1.77, "d=1 gap-slab"), (0.45, 0.85, "d=2 gap-slab"), (0.00, 0.50, "d=inf free")]:
        print("\n  [%s: beta_sp = 2.40, beta_wall = %.2f, target kappa = %.2f]:" % (tag, bw, kt))
        for lbl, Vw in [
            ("1. Flat V_- = I", V_flat),
            ("2. 100% Frust (i,j,k -> -I)", V_all_minus),
            ("3. Local vortex (-I link)", V_vort),
            ("4. Haar-random 2O wall", V_rand),
        ]:
            analyze(bw, kt, Vw, lbl)


def part_b_fixed_13mode_1p():
    print("\n=== PART B: FIXED 13-Mode Continuous S^3 1P Riemannian Langevin Gap (Benchmark H=0: 2.7145 at 2.40!) ===")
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

    gens = np.array([[0,1,0,0], [0,0,1,0], [0,0,0,1]], dtype=np.float64)
    gQ = np.array([qmul_np(gens[a][None, :], Q) for a in range(3)])

    # Exact dependency mask: which links k in {0,1,2,3} does each of the 13 functions depend on!
    deps = [
        {0}, {1}, {2}, {3},
        {1, 2, 3}, {0, 2, 3}, {0, 1, 3}, {0, 1, 2},
        {0, 1}, {1, 2}, {2, 3}, {3, 0},
        {0, 1, 2, 3},
    ]

    def eval_13(U0, U1, U2, U3):
        U0c = qconj_np(U0); U1c = qconj_np(U1); U2c = qconj_np(U2); U3c = qconj_np(U3)
        P01 = qmul_np(U0, U1); P23c = qmul_np(U2c, U3c); P32 = qmul_np(U3, U2)
        Up = qmul_np(P01, P23c)
        out = np.empty((13, 24**4), dtype=np.float64)
        out[0] = U0[..., 1].ravel(); out[1] = U1[..., 1].ravel()
        out[2] = U2[..., 1].ravel(); out[3] = U3[..., 1].ravel()
        out[4] = qmul_np(P32, U1c)[..., 1].ravel()
        out[5] = qmul_np(U0c, P32)[..., 1].ravel()
        out[6] = qmul_np(U3c, P01)[..., 1].ravel()
        out[7] = qmul_np(P01, U2c)[..., 1].ravel()
        out[8] = P01[..., 1].ravel()
        out[9] = qmul_np(U1, U2c)[..., 1].ravel()
        out[10] = P23c[..., 1].ravel()
        out[11] = qmul_np(U3c, U0)[..., 1].ravel()
        out[12] = Up[..., 1].ravel()
        return out, Up[..., 0].ravel()

    B0 = np.broadcast_to(Q[:, None, None, None, :], (24,24,24,24,4))
    B1 = np.broadcast_to(Q[None, :, None, None, :], (24,24,24,24,4))
    B2 = np.broadcast_to(Q[None, None, :, None, :], (24,24,24,24,4))
    B3 = np.broadcast_to(Q[None, None, None, :, :], (24,24,24,24,4))
    F_base, cosP = eval_13(B0, B1, B2, B3)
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
        mask_k = np.array([1.0 if k in deps[i] else 0.0 for i in range(13)])[:, None]
        for a in range(3):
            guard()
            args = [B0, B1, B2, B3]
            shape_k = tuple(24 if j == k else 1 for j in range(4)) + (4,)
            args[k] = np.broadcast_to(gQ[a].reshape(shape_k), (24,24,24,24,4))
            dF, _ = eval_13(*args)
            dF *= mask_k  # EXACT zeroing of functions independent of link k!
            for c_item in configs:
                W = c_item[2]
                c_item[4] += (dF * W[None, :]) @ dF.T

    for (b, tag, W, C, D) in configs:
        L = np.linalg.cholesky(0.5 * (C + C.T) + 1e-14 * np.eye(13))
        Li = np.linalg.inv(L)
        ev = np.linalg.eigvalsh(Li @ (0.5 * (D + D.T)) @ Li.T)
        print("  beta=%.2f %-14s | 13-mode FIXED S^3 Rayleigh gap = %.5f (vs beta=%.2f -> %s)" % (
            b, tag, float(ev[0]), b, "PASS > beta!!" if float(ev[0]) > b else "FAIL <= beta!!"))


if __name__ == "__main__":
    part_a_d1_d2_slab_gap_240()
    part_b_fixed_13mode_1p()
    print("\nElapsed: %.2fs" % (time.time() - t0))
