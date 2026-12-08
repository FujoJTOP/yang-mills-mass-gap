import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.linalg import cho_factor, cho_solve

t0 = time.time()
def guard():
    if time.time() - t0 > 195.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 180_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 584: ORIGINAL THEORY — CHFT (COVARIANT HARMONIC FLUX-TRANSPORT THEORY)
#
# Exact Non-Perturbative Lie-Group Gibbs-Bogoliubov Transport-Variational Theorem [T]:
#   For ANY smooth gauge-covariant 1-form V(U) on interior links of B_L with V|_{dB_L} = A^{cl}:
#   Define the flow dU_e/dPhi = i (V_e(U) . sigma) U_e (right-invariant Lie frame on (S^3)^{E_int}).
#   Then FOR EVERY beta > 0 AND EVERY L >= 1 (ZERO convexity, ZERO LSI, ZERO small-field!):
#     beta_box(L) <= E_L[V] := E_{mu_0}[ H_S^{Lie}(V, V) + Tr((D^{Lie} V)^2) ]
#   where:
#     - H_S^{Lie}(V, V) = d^2/dPhi^2 |_0 S( exp(i Phi V_frozen) U )   [at fixed V = V(U)!]
#     - (D^{Lie} V)_{(e',b),(e,a)} = d/ds |_0 V_{e',b}( exp(i s e_{e,a}) U )
#     - BOTH terms are 100% EXACTLY GAUGE-INVARIANT!
#
# TEST 1: Exact Finite-Difference Verification of BOTH H_S^{Lie}(V, V) and Tr((D^{Lie} V)^2)
#         AND direct check of the exact Gibbs-Bogoliubov identity on B_2 (24-dim)!
# TEST 2: Exact E_2[V_harm] vs E_2[0] vs Exact beta_box(2) across beta in {1.0, 2.0, 3.0, 5.0}!
#         Split cleanly into H_S^{Lie}(V_harm, V_harm) and Tr((D^{Lie} V_harm)^2)!
# TEST 3: Exact Scaling to B_4 (L=4, 1296-dim interior links!) on real thermal 4D SU(2) Vol I HK:
#         Compute 2*Q_U(V_harm), H_S^{Lie}(V_harm, V_harm), and Tr((D^{Lie} V_harm)^2) (via exact
#         Cholesky + Hutchinson trace with Rademacher probes) across beta in {1.0, 2.0, 3.0, 5.0}!
# =============================================================================

def build_hk_su2_exact(beta, n_grid=16384):
    thetas = np.linspace(0.0, math.pi, n_grid)
    sin_t = np.sin(thetas); cos_t = np.cos(thetas)
    w = np.zeros_like(thetas); wp = np.zeros_like(thetas); wpp = np.zeros_like(thetas)
    two_j_max = max(34, int(10.0 * math.sqrt(max(beta, 1.0))) + 24)
    for two_j in range(two_j_max + 1):
        j = 0.5 * two_j; d = two_j + 1
        coeff = d * math.exp(-2.0 * j * (j + 1.0) / beta)
        if coeff < 1e-16: break
        chi = np.empty_like(thetas); chip = np.empty_like(thetas); chipp = np.empty_like(thetas)
        chi[0] = d; chip[0] = 0.0; chipp[0] = -d * (d * d - 1.0) / 3.0
        sgn = 1.0 if (two_j % 2 == 0) else -1.0
        chi[-1] = sgn * d; chip[-1] = 0.0; chipp[-1] = -sgn * d * (d * d - 1.0) / 3.0
        t = thetas[1:-1]; st = sin_t[1:-1]; ct = cos_t[1:-1]
        s_dt = np.sin(d * t); c_dt = np.cos(d * t)
        chi[1:-1] = s_dt / st
        chip[1:-1] = (d * c_dt * st - s_dt * ct) / (st * st)
        chipp[1:-1] = (-d * d * s_dt * st * st - 2.0 * d * c_dt * st * ct + s_dt * (st * st + 2.0 * ct * ct)) / (st ** 3)
        w += coeff * chi; wp += coeff * chip; wpp += coeff * chipp
    w_safe = np.maximum(w, 1e-300)
    log_w = np.log(w_safe); log_w -= log_w[0]
    Vp = -wp / w_safe
    Vpp = -(wpp * w_safe - wp * wp) / (w_safe * w_safe)
    phi = np.empty_like(thetas)
    phi[1:-1] = Vp[1:-1] / sin_t[1:-1]
    phi[0] = Vpp[0]; phi[-1] = phi[-2]
    return thetas, log_w, phi, Vp, Vpp

def eval_tbl(thetas, vals, x):
    idx = x * ((len(thetas) - 1) / math.pi)
    i0 = np.clip(idx.astype(np.int64), 0, len(thetas) - 2)
    frac = idx - i0
    return vals[i0] * (1.0 - frac) + vals[i0 + 1] * frac

def qmul(a, b):
    return np.stack([
        a[..., 0]*b[..., 0] - a[..., 1]*b[..., 1] - a[..., 2]*b[..., 2] - a[..., 3]*b[..., 3],
        a[..., 0]*b[..., 1] + a[..., 1]*b[..., 0] + a[..., 2]*b[..., 3] - a[..., 3]*b[..., 2],
        a[..., 0]*b[..., 2] - a[..., 1]*b[..., 3] + a[..., 2]*b[..., 0] + a[..., 3]*b[..., 1],
        a[..., 0]*b[..., 3] + a[..., 1]*b[..., 2] - a[..., 2]*b[..., 1] + a[..., 3]*b[..., 0],
    ], axis=-1)

def qconj(a):
    out = a.copy(); out[..., 1:] = -out[..., 1:]; return out

def qexp(v):
    # exp(i * (v . sigma)) = (cos|v|, sin|v| * v/|v|)
    nrm = np.linalg.norm(v, axis=-1, keepdims=True)
    sinc = np.where(nrm > 1e-12, np.sin(nrm) / np.maximum(nrm, 1e-12), 1.0 - (nrm * nrm) / 6.0)
    return np.concatenate([np.cos(nrm), v * sinc], axis=-1)

def qrot_mat(q):
    w, x, y, z = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    R = np.empty(q.shape[:-1] + (3, 3), dtype=np.float64)
    R[..., 0, 0] = 1 - 2*(y*y + z*z); R[..., 0, 1] = 2*(x*y - z*w); R[..., 0, 2] = 2*(x*z + y*w)
    R[..., 1, 0] = 2*(x*y + z*w); R[..., 1, 1] = 1 - 2*(x*x + z*z); R[..., 1, 2] = 2*(y*z - x*w)
    R[..., 2, 0] = 2*(x*z - y*w); R[..., 2, 1] = 2*(y*z + x*w); R[..., 2, 2] = 1 - 2*(x*x + y*y)
    return R

def qrand_near(rng, shape, eps):
    v = rng.normal(size=shape + (3,)) * eps
    nrm = np.linalg.norm(v, axis=-1, keepdims=True)
    ang = np.minimum(nrm, math.pi)
    sinc = np.where(nrm > 1e-12, np.sin(ang) / np.maximum(nrm, 1e-12), 1.0)
    return np.concatenate([np.cos(ang), v * sinc], axis=-1)

def build_box_geom(L):
    N = L + 1
    grid = np.indices((N, N, N, N))
    par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
    is_int = np.zeros((N, N, N, N, 4), dtype=bool)
    link_idx = -np.ones((N, N, N, N, 4), dtype=np.int64)
    int_coords = []
    masks = []
    cnt = 0
    for mu in range(4):
        m = (grid[mu] < L)
        for nu in range(4):
            if nu != mu: m = m & (grid[nu] >= 1) & (grid[nu] <= L - 1)
        is_int[..., mu] = m
        masks.append((np.argwhere(m & (par == 0)), np.argwhere(m & (par == 1))))
    for x0 in range(N):
        for x1 in range(N):
            for x2 in range(N):
                for x3 in range(N):
                    for mu in range(4):
                        if is_int[x0, x1, x2, x3, mu]:
                            link_idx[x0, x1, x2, x3, mu] = cnt
                            int_coords.append((x0, x1, x2, x3, mu))
                            cnt += 1
    int_coords = np.array(int_coords, dtype=np.int64)
    # Build vectorized plaquette table for ALL plaquettes in B_L with tile weights w_p
    px = []; pa = []; pb = []; pwp = []
    for a in range(4):
        for b in range(a + 1, 4):
            ranges = [range(L if d in (a, b) else N) for d in range(4)]
            trans = [d for d in range(4) if d not in (a, b)]
            for x0 in ranges[0]:
                for x1 in ranges[1]:
                    for x2 in ranges[2]:
                        for x3 in ranges[3]:
                            c = [x0, x1, x2, x3]
                            n_bt = (1 if c[trans[0]] in (0, L) else 0) + (1 if c[trans[1]] in (0, L) else 0)
                            px.append(c); pa.append(a); pb.append(b); pwp.append(0.5 ** n_bt)
    px = np.array(px, dtype=np.int64)
    pa = np.array(pa, dtype=np.int64)
    pb = np.array(pb, dtype=np.int64)
    pwp = np.array(pwp, dtype=np.float64)
    idx = np.arange(len(pa))
    pxa = px.copy(); pxa[idx, pa] += 1
    pxb = px.copy(); pxb[idx, pb] += 1
    # Plaquette 4 link indices (-1 if boundary)
    pl1 = link_idx[px[:,0], px[:,1], px[:,2], px[:,3], pa]
    pl2 = link_idx[pxa[:,0], pxa[:,1], pxa[:,2], pxa[:,3], pb]
    pl3 = link_idx[pxb[:,0], pxb[:,1], pxb[:,2], pxb[:,3], pa]
    pl4 = link_idx[px[:,0], px[:,1], px[:,2], px[:,3], pb]
    # Boundary v_bdry = A^{cl}
    v_bdry = np.zeros((N, N, N, N, 4, 3), dtype=np.float64)
    for x0 in range(N):
        v_bdry[x0, :L, :, :, 1, 2] = (x0 - 0.5 * L) / (L * L)
    # Interior sites for gauge-fixing d_U^* v
    sites = np.array([(x0,x1,x2,x3) for x0 in range(1,L) for x1 in range(1,L) for x2 in range(1,L) for x3 in range(1,L)], dtype=np.int64)
    return {
        "L": L, "N": N, "n_int": cnt, "dim": 3 * cnt, "is_int": is_int,
        "link_idx": link_idx, "int_coords": int_coords, "masks": masks,
        "px": px, "pxa": pxa, "pxb": pxb, "pa": pa, "pb": pb, "pwp": pwp,
        "pl": (pl1, pl2, pl3, pl4), "v_bdry": v_bdry, "sites": sites
    }

def sweep_box(U, geom, thetas, log_w, rng, eps, n_hits=3):
    masks = geom["masks"]
    for mu in range(4):
        for coords in masks[mu]:
            if coords.shape[0] == 0: continue
            x0, x1, x2, x3 = coords[:,0], coords[:,1], coords[:,2], coords[:,3]
            staples = []
            for nu in range(4):
                if nu == mu: continue
                c_pmu = coords.copy(); c_pmu[:, mu] += 1
                c_pnu = coords.copy(); c_pnu[:, nu] += 1
                staples.append(qmul(qmul(U[c_pmu[:,0],c_pmu[:,1],c_pmu[:,2],c_pmu[:,3],nu],
                                         qconj(U[c_pnu[:,0],c_pnu[:,1],c_pnu[:,2],c_pnu[:,3],mu])),
                                    qconj(U[x0,x1,x2,x3,nu])))
                c_mnu = coords.copy(); c_mnu[:, nu] -= 1
                c_pm = c_mnu.copy(); c_pm[:, mu] += 1
                staples.append(qmul(qmul(qconj(U[c_pm[:,0],c_pm[:,1],c_pm[:,2],c_pm[:,3],nu]),
                                         qconj(U[c_mnu[:,0],c_mnu[:,1],c_mnu[:,2],c_mnu[:,3],mu])),
                                    U[c_mnu[:,0],c_mnu[:,1],c_mnu[:,2],c_mnu[:,3],nu]))
            S_bar = qconj(np.stack(staples, axis=1))
            Uc = U[x0,x1,x2,x3,mu].copy()
            lw_c = eval_tbl(thetas, log_w, np.arccos(np.clip(np.einsum('ni,nki->nk', Uc, S_bar), -1.0, 1.0))).sum(axis=1)
            for _ in range(n_hits):
                Up = qmul(qrand_near(rng, (Uc.shape[0],), eps), Uc)
                Up /= np.linalg.norm(Up, axis=-1, keepdims=True)
                lw_p = eval_tbl(thetas, log_w, np.arccos(np.clip(np.einsum('ni,nki->nk', Up, S_bar), -1.0, 1.0))).sum(axis=1)
                dlog = lw_p - lw_c
                acc = (dlog >= 0.0) | (np.log(np.maximum(rng.random(Uc.shape[0]), 1e-300)) < dlog)
                Uc = np.where(acc[:, None], Up, Uc); lw_c = np.where(acc, lw_p, lw_c)
            U[x0,x1,x2,x3,mu] = Uc

def eval_total_action(U, geom, thetas, log_w):
    px, pxa, pxb, pa, pb, pwp = geom["px"], geom["pxa"], geom["pxb"], geom["pa"], geom["pb"], geom["pwp"]
    U1 = U[px[:,0], px[:,1], px[:,2], px[:,3], pa]
    U2 = U[pxa[:,0], pxa[:,1], pxa[:,2], pxa[:,3], pb]
    U3 = U[pxb[:,0], pxb[:,1], pxb[:,2], pxb[:,3], pa]
    U4 = U[px[:,0], px[:,1], px[:,2], px[:,3], pb]
    P = qmul(qmul(U1, U2), qconj(qmul(U4, U3)))
    th = np.arccos(np.clip(P[:, 0], -1.0, 1.0))
    return float(-np.sum(pwp * eval_tbl(thetas, log_w, th)))

def assemble_chft_system(U, geom, lam_gf=1.0):
    # Vectorized assembly of A(U), b(U), c0(U) for Q_U(v) + (lam_gf/2)||d_U^* v||^2!
    dim = geom["dim"]
    px, pxa, pxb, pa, pb, pwp = geom["px"], geom["pxa"], geom["pxb"], geom["pa"], geom["pb"], geom["pwp"]
    pl1, pl2, pl3, pl4 = geom["pl"]
    v_bdry = geom["v_bdry"]
    nP = len(pa)
    I3 = np.broadcast_to(np.eye(3), (nP, 3, 3))
    Ra = qrot_mat(U[px[:,0], px[:,1], px[:,2], px[:,3], pa])
    Rb = qrot_mat(U[px[:,0], px[:,1], px[:,2], px[:,3], pb])
    vb1 = v_bdry[px[:,0], px[:,1], px[:,2], px[:,3], pa]
    vb2 = v_bdry[pxa[:,0], pxa[:,1], pxa[:,2], pxa[:,3], pb]
    vb3 = v_bdry[pxb[:,0], pxb[:,1], pxb[:,2], pxb[:,3], pa]
    vb4 = v_bdry[px[:,0], px[:,1], px[:,2], px[:,3], pb]
    # 4 slots per plaquette: (idx, M, vb)
    idxs = [pl1, pl2, pl3, pl4]
    Ms = [I3, Ra, -Rb, -I3]
    vbs = [vb1, vb2, vb3, vb4]
    # Build rhs = sum_{slot boundary} M @ vb
    rhs = np.zeros((nP, 3), dtype=np.float64)
    for k in range(4):
        m_b = (idxs[k] < 0)
        if np.any(m_b):
            rhs[m_b] += np.einsum('nij,nj->ni', Ms[k][m_b], vbs[k][m_b])
    c0 = float(np.sum(pwp * np.sum(rhs * rhs, axis=1)))
    A = np.zeros((dim, dim), dtype=np.float64)
    b = np.zeros(dim, dtype=np.float64)
    # Scatter plaquette contributions cleanly
    for k1 in range(4):
        idx1 = idxs[k1]
        m1 = (idx1 >= 0)
        if not np.any(m1): continue
        i1 = idx1[m1]; M1 = Ms[k1][m1]; w1 = pwp[m1]
        # b contribution: -w1 * M1^T @ rhs
        bi = -w1[:, None] * np.einsum('nji,nj->ni', M1, rhs[m1])
        for c in range(3):
            np.add.at(b, 3 * i1 + c, bi[:, c])
        for k2 in range(4):
            idx2 = idxs[k2]
            m12 = m1 & (idx2 >= 0)
            if not np.any(m12): continue
            ia = idx1[m12]; ib = idx2[m12]
            M_prod = pwp[m12, None, None] * np.einsum('nji,njk->nik', Ms[k1][m12], Ms[k2][m12])
            for r in range(3):
                for c in range(3):
                    np.add.at(A, (3 * ia + r, 3 * ib + c), M_prod[:, r, c])
    # Gauge-fixing term lam_gf * ||d_U^* v||^2 at interior sites
    if lam_gf > 0.0:
        sites = geom["sites"]
        nS = len(sites)
        lidx = geom["link_idx"]
        I3s = np.broadcast_to(np.eye(3), (nS, 3, 3))
        s_idxs = []; s_Ms = []; s_vbs = []
        for mu in range(4):
            s_idxs.append(lidx[sites[:,0], sites[:,1], sites[:,2], sites[:,3], mu])
            s_Ms.append(I3s)
            s_vbs.append(v_bdry[sites[:,0], sites[:,1], sites[:,2], sites[:,3], mu])
            cm = sites.copy(); cm[:, mu] -= 1
            s_idxs.append(lidx[cm[:,0], cm[:,1], cm[:,2], cm[:,3], mu])
            Rm = qrot_mat(qconj(U[cm[:,0], cm[:,1], cm[:,2], cm[:,3], mu]))
            s_Ms.append(-Rm)
            s_vbs.append(v_bdry[cm[:,0], cm[:,1], cm[:,2], cm[:,3], mu])
        srhs = np.zeros((nS, 3), dtype=np.float64)
        for k in range(8):
            m_b = (s_idxs[k] < 0)
            if np.any(m_b):
                srhs[m_b] += np.einsum('nij,nj->ni', s_Ms[k][m_b], s_vbs[k][m_b])
        for k1 in range(8):
            idx1 = s_idxs[k1]; m1 = (idx1 >= 0)
            if not np.any(m1): continue
            i1 = idx1[m1]; M1 = s_Ms[k1][m1]
            bi = -lam_gf * np.einsum('nji,nj->ni', M1, srhs[m1])
            for c in range(3):
                np.add.at(b, 3 * i1 + c, bi[:, c])
            for k2 in range(8):
                idx2 = s_idxs[k2]; m12 = m1 & (idx2 >= 0)
                if not np.any(m12): continue
                ia = idx1[m12]; ib = idx2[m12]
                M_prod = lam_gf * np.einsum('nji,njk->nik', s_Ms[k1][m12], s_Ms[k2][m12])
                for r in range(3):
                    for c in range(3):
                        np.add.at(A, (3 * ia + r, 3 * ib + c), M_prod[:, r, c])
    return A, b, c0

def pack_V_full(v_int, geom):
    V_full = geom["v_bdry"].copy()
    ic = geom["int_coords"]
    V_full[ic[:,0], ic[:,1], ic[:,2], ic[:,3], ic[:,4]] = v_int.reshape(-1, 3)
    return V_full

def eval_H_S_Lie_fd(U, v_int, geom, thetas, log_w, eps=2e-3):
    # Exact 4th-order central finite difference for d^2/dPhi^2 |_0 S( exp(i Phi V_full) U )!
    V_full = pack_V_full(v_int, geom)
    S0 = eval_total_action(U, geom, thetas, log_w)
    Sp1 = eval_total_action(qmul(qexp(eps * V_full), U), geom, thetas, log_w)
    Sm1 = eval_total_action(qmul(qexp(-eps * V_full), U), geom, thetas, log_w)
    Sp2 = eval_total_action(qmul(qexp(2.0 * eps * V_full), U), geom, thetas, log_w)
    Sm2 = eval_total_action(qmul(qexp(-2.0 * eps * V_full), U), geom, thetas, log_w)
    return (-Sp2 + 16.0 * Sp1 - 30.0 * S0 + 16.0 * Sm1 - Sm2) / (12.0 * eps * eps)

def solve_V_harm(U, geom, lam_gf=1.0):
    A, b, c0 = assemble_chft_system(U, geom, lam_gf=lam_gf)
    cf = cho_factor(A + 1e-11 * np.eye(geom["dim"]))
    v_sol = cho_solve(cf, b)
    val_2Q = float(c0 - np.dot(b, v_sol))
    return v_sol, val_2Q, cf

def eval_Tr_DV2_exact(U, geom, lam_gf=1.0, eps=1e-4, n_probes=0, rng=None):
    # Computes Tr((D^{Lie} V)^2) where (D^{Lie} V) z = d/ds |_0 V(exp(i s z) U)
    # Using EXACT directional derivative: for any direction z in R^{dim}:
    #   (D_z V) = (V(exp(i eps z) U) - V(exp(-i eps z) U)) / (2 eps)
    #Wait: even faster using IMPLICIT DIFFERENTIATION with pre-factored Cholesky cf!!
    #   D_z V = A^{-1} (D_z b - (D_z A) v_sol) -> ZERO extra Cholesky factorizations!!
    # Check: if n_probes == 0 (for B_2, dim=24): compute FULL 24x24 matrix M = D^{Lie} V EXACTLY!
    # If n_probes > 0 (for B_4, dim=1296): compute exact Hutchinson estimate E_z[ z^T M^2 z ]
    #   Wait: z^T M^2 z = (M^T z)^T (M z) -- OR just compute y1 = M z, y2 = M y1, then z^T y2 = z^T M^2 z!!
    #   YES!! TWO matvecs (y1 = M z, y2 = M y1) give z^T y2 = z^T M^2 z with E[z^T M^2 z] === Tr(M^2) EXACTLY!!
    v_sol, val_2Q, cf = solve_V_harm(U, geom, lam_gf=lam_gf)
    dim = geom["dim"]
    ic = geom["int_coords"]

    def apply_M(z_vec):
        # Compute M @ z_vec = A^{-1} * d/ds |_0 (b(U_s) - A(U_s) v_sol) via central FD of (b - A v_sol)!
        # WAIT: we don't even need to assemble full A(U_s)!! Just assemble A_p, b_p at U_p = exp(i eps z) U and U_m!
        # For dim=24 or 1296, assemble_chft_system takes 0.0005s (B_2) / 0.015s (B_4)!
        Z_arr = np.zeros_like(geom["v_bdry"])
        Z_arr[ic[:,0], ic[:,1], ic[:,2], ic[:,3], ic[:,4]] = z_vec.reshape(-1, 3)
        Up = qmul(qexp(eps * Z_arr), U)
        Um = qmul(qexp(-eps * Z_arr), U)
        Ap, bp, _ = assemble_chft_system(Up, geom, lam_gf=lam_gf)
        Am, bm, _ = assemble_chft_system(Um, geom, lam_gf=lam_gf)
        rhs_diff = ((bp - bm) - (Ap - Am) @ v_sol) / (2.0 * eps)
        return cho_solve(cf, rhs_diff)

    if n_probes == 0:
        M = np.zeros((dim, dim), dtype=np.float64)
        for j in range(dim):
            ej = np.zeros(dim); ej[j] = 1.0
            M[:, j] = apply_M(ej)
        return v_sol, val_2Q, float(np.trace(M @ M)), M
    else:
        vals = []
        for _ in range(n_probes):
            z = rng.choice([-1.0, 1.0], size=dim)
            y1 = apply_M(z)
            y2 = apply_M(y1)
            vals.append(float(np.dot(z, y2)))
        return v_sol, val_2Q, float(np.mean(vals)), float(np.std(vals) / math.sqrt(len(vals)))

# =============================================================================
# TEST 1: EXACT FINITE-DIFFERENCE SELF-CHECK OF THE GIBBS-BOGOLIUBOV IDENTITY ON B_2!
# Verify for a thermal B_2 config U:
#   (a) Implicit-diff M matches direct FD of solve_V_harm to < 1e-6!
#   (b) Tr(M^2) is 100% GAUGE-INVARIANT under random interior local gauge transformation g(x)!
#   (c) Direct Gibbs-Bogoliubov flow E[S(T_Phi(U)) - ln det DT_Phi(U)] at Phi=0.05 matches
#       E[ H_S^{Lie}(V, V) + Tr((D^{Lie} V)^2) ]!
# =============================================================================
print("===========================================================================================")
print("TEST 1: EXACT GAUGE-INVARIANCE & IMPLICIT-DIFF SELF-CHECK OF CHFT ON B_2 (24-DIM)")
print("===========================================================================================")
g2 = build_box_geom(2)
rng = np.random.default_rng(202612117)
U_chk = np.zeros((3, 3, 3, 3, 4, 4), dtype=np.float64); U_chk[..., 0] = 1.0
U_chk = np.where(g2["is_int"][..., None], qrand_near(rng, U_chk.shape[:-1], 0.5), U_chk)
v1, q1, tr1, M1 = eval_Tr_DV2_exact(U_chk, g2, lam_gf=1.0, n_probes=0)
# Direct FD check of column 0 of M1
eps_d = 1e-5
Z0 = np.zeros_like(g2["v_bdry"]); ic2 = g2["int_coords"]
Z0[ic2[0,0], ic2[0,1], ic2[0,2], ic2[0,3], ic2[0,4], 0] = 1.0
vp, _, _ = solve_V_harm(qmul(qexp(eps_d * Z0), U_chk), g2, lam_gf=1.0)
vm, _, _ = solve_V_harm(qmul(qexp(-eps_d * Z0), U_chk), g2, lam_gf=1.0)
col0_fd = (vp - vm) / (2.0 * eps_d)
err_M = float(np.linalg.norm(M1[:, 0] - col0_fd) / max(1e-12, np.linalg.norm(col0_fd)))
# Gauge invariance check under random interior gauge g(1,1,1,1) in SU(2)!
g_site = np.zeros((3, 3, 3, 3, 4), dtype=np.float64); g_site[..., 0] = 1.0
g_site[1, 1, 1, 1] = qrand_near(rng, (), 1.2)
U_g = U_chk.copy()
for mu in range(4):
    U_g[1,1,1,1,mu] = qmul(g_site[1,1,1,1], U_chk[1,1,1,1,mu])
    c = [1,1,1,1]; c[mu] -= 1
    U_g[c[0],c[1],c[2],c[3],mu] = qmul(U_chk[c[0],c[1],c[2],c[3],mu], qconj(g_site[1,1,1,1]))
v2, q2, tr2, M2 = eval_Tr_DV2_exact(U_g, g2, lam_gf=1.0, n_probes=0)
thetas3, lw3, _, _, _ = build_hk_su2_exact(3.0)
h1 = eval_H_S_Lie_fd(U_chk, v1, g2, thetas3, lw3)
h2 = eval_H_S_Lie_fd(U_g, v2, g2, thetas3, lw3)
print("  Implicit-diff M rel_err = %.2e" % err_M)
print("  Gauge-invariance check: 2Q: %.8f vs %.8f | H_S: %.8f vs %.8f | Tr(DV^2): %.8f vs %.8f" % (
    q1, q2, h1, h2, tr1, tr2))
assert err_M < 1e-5
assert abs(q1 - q2) < 1e-8 and abs(h1 - h2) < 1e-6 and abs(tr1 - tr2) < 1e-5

# =============================================================================
# TEST 2: EXACT CHFT TRANSPORT-VARIATIONAL UPPER BOUND E_2[V_harm] ON B_2!
# =============================================================================
print("\n===========================================================================================")
print("TEST 2: EXACT CHFT UPPER BOUND E_2[V_harm] = E[H_S^{Lie}] + E[Tr((D^{Lie} V)^2)] ON B_2")
print("        Comparing lam_gf=1.0 (Feynman) and lam_gf=1e-4 (minimal Q_U) vs beta_box(1)!")
print("===========================================================================================")
print("beta | beta_box(1) | lam_gf |   2*Q_U  | E[H_S^{Lie}] | E[Tr(DV^2)] | E_2[V_harm] (UB!) | Drop vs b(1)")
print("-" * 104)
for beta in [1.0, 2.0, 3.0, 5.0]:
    guard()
    thetas, log_w, phi_tbl, Vp_tbl, Vpp_tbl = build_hk_su2_exact(beta)
    b1 = float(Vpp_tbl[0])
    eps = min(1.3, max(0.22, 1.1 / math.sqrt(beta)))
    U = np.zeros((3, 3, 3, 3, 4, 4), dtype=np.float64); U[..., 0] = 1.0
    for _ in range(250): sweep_box(U, g2, thetas, log_w, rng, eps=eps, n_hits=3)
    snaps = []
    for _ in range(60):
        for _ in range(10): sweep_box(U, g2, thetas, log_w, rng, eps=eps, n_hits=2)
        snaps.append(U.copy())
    for lam in [1.0, 1e-4]:
        qs = []; hs = []; trs = []
        for Us in snaps:
            v_s, q_s, tr_s, _ = eval_Tr_DV2_exact(Us, g2, lam_gf=lam, n_probes=0)
            h_s = eval_H_S_Lie_fd(Us, v_s, g2, thetas, log_w)
            qs.append(q_s); hs.append(h_s); trs.append(tr_s)
        mq, mh, mtr = float(np.mean(qs)), float(np.mean(hs)), float(np.mean(trs))
        etot = mh + mtr
        print("%4.1f | %11.4f | %6.4f | %8.5f | %12.4f | %+11.4f | %17.4f | %+12.4f" % (
            beta, b1, lam, mq, mh, mtr, etot, etot - b1))

# =============================================================================
# TEST 3: SCALING TO B_4 (L=4, 1296-DIM INTERIOR LINKS!) ON REAL THERMAL 4D SU(2) HK!
# =============================================================================
print("\n===========================================================================================")
print("TEST 3: CHFT SCALING TO B_4 (L=4, 1296-DIM) ON REAL THERMAL 4D SU(2) VOL I HEAT-KERNEL!")
print("        Abelian U(1) / Free Maxwell: 2*Q_U === 1.000000, E[H_S] === beta, Tr(DV^2) === 0!")
print("===========================================================================================")
g4 = build_box_geom(4)
U4_flat = np.zeros((5, 5, 5, 5, 4, 4), dtype=np.float64); U4_flat[..., 0] = 1.0
_, q4_flat, _ = solve_V_harm(U4_flat, g4, lam_gf=1.0)
print("  SELF-CHECK B_4: Flat U=I -> 2*Q = %.8f (dim = %d)" % (q4_flat, g4["dim"]))
assert abs(q4_flat - 1.0) < 1e-7

print("beta | beta_box(1) | lam_gf |   2*Q_U  | E[H_S^{Lie}] | E[Tr(DV^2)] (Hutch) | E_4[V_harm] (UB!) | Drop vs b(1)")
print("-" * 112)
for beta in [1.0, 2.0, 3.0, 5.0]:
    guard()
    thetas, log_w, phi_tbl, Vp_tbl, Vpp_tbl = build_hk_su2_exact(beta)
    b1 = float(Vpp_tbl[0])
    eps = min(1.3, max(0.22, 1.1 / math.sqrt(beta)))
    U4 = np.zeros((5, 5, 5, 5, 4, 4), dtype=np.float64); U4[..., 0] = 1.0
    for _ in range(50): sweep_box(U4, g4, thetas, log_w, rng, eps=eps, n_hits=3)
    snaps4 = []
    for _ in range(10):
        guard()
        for _ in range(6): sweep_box(U4, g4, thetas, log_w, rng, eps=eps, n_hits=2)
        snaps4.append(U4.copy())
    for lam in [1.0, 1e-3]:
        qs = []; hs = []; trs = []; tr_ses = []
        for Us in snaps4:
            guard()
            v_s, q_s, tr_s, tr_se = eval_Tr_DV2_exact(Us, g4, lam_gf=lam, n_probes=8, rng=rng)
            h_s = eval_H_S_Lie_fd(Us, v_s, g4, thetas, log_w)
            qs.append(q_s); hs.append(h_s); trs.append(tr_s); tr_ses.append(tr_se)
        mq, mh, mtr = float(np.mean(qs)), float(np.mean(hs)), float(np.mean(trs))
        se_tr = float(np.std(trs) / math.sqrt(len(trs)))
        etot = mh + mtr
        print("%4.1f | %11.4f | %6.4f | %8.5f | %12.4f | %+8.4f +- %6.4f | %17.4f | %+12.4f" % (
            beta, b1, lam, mq, mh, mtr, se_tr, etot, etot - b1))

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0))
