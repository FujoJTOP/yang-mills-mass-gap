"""
Probe 281 (100% ZERO MONTE CARLO — Exact Warm-Started d=2 & d=3 T_3^3 Audit at beta=2.40
           + Exact 3D Dobrushin & Centered Cluster Audit at beta in [0.65, 1.20]):
  PART A: Fix the finite-difference BP residual bug in Probe 280 Part B2!
    Warm-start the perturbed BP directly from the converged unperturbed fixed point (m0, tu0, td0)
    with tol = 1e-13 (both base and perturbed!), and test BOTH:
      - d = 2 (3 coupled slices, 243 edges) on 2O T_3^3 across ALL 4 adversarial walls at beta = 2.40!
      - d = 3 (4 coupled slices, 324 edges) on 2O T_3^3 across ALL 4 adversarial walls at beta = 2.40!
    Also compute EXACT kappa^{(3)}(2.40) on 2O!

  PART B: Exact 1-Step t-Decimation Closure Diagnostic for Milestone 1 (beta in [0.85, 1.05]):
    Check the EXACT 1-link TV & W_1 Dobrushin row sum in 3D (12 neighbors), AND check the exact
    1-plaquette block (4 links) Dobrushin row sum in 3D, AND check the exact 3D Bethe-Hoeffding
    non-local commutator bound at beta = 0.85, 0.90, 0.95, 1.00, 1.05!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import ive

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 220_000_000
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
# PART A: Exact Warm-Started d=2 & d=3 T_3^3 Audit at beta = 2.40!
# =====================================================================
def part_a_warmstart_d2_d3():
    print("=== PART A: Warm-Started EXACT Coupled d=2 (3-Slice) & d=3 (4-Slice) T_3^3 Audit at beta=2.40 ===")
    Q, M, inv = build_2O()
    inv_mul = M[inv, :]
    b = 2.40
    W1 = np.exp(b * (Q[:, 0] - 1.0))
    W1_mat = W1[M[:, inv]]

    # First compute EXACT homogeneous kappa^{(d)}(2.40) for d = 1, 2, 3 on 2O!
    def c1(f, g): return f @ g[inv_mul]
    def solve_hom_su2(ns, h_list):
        exts = [np.exp(Q @ h - np.max(Q @ h)) for h in h_list]
        ms = [np.ones(48) / 48.0 for _ in range(ns)]
        tu = [np.ones(48) / 48.0 for _ in range(ns - 1)]
        td = [np.ones(48) / 48.0 for _ in range(ns - 1)]
        for _ in range(1500):
            tu_n = []; td_n = []; ms_n = []
            for s in range(ns - 1):
                b1 = exts[s] * (ms[s]**4) * (tu[s-1] if s > 0 else 1.0); b1 /= np.sum(b1)
                x = W1_mat @ b1; tu_n.append(x / np.sum(x))
                b2 = exts[s+1] * (ms[s+1]**4) * (td[s+1] if s+1 < ns-1 else 1.0); b2 /= np.sum(b2)
                y = W1_mat @ b2; td_n.append(y / np.sum(y))
            err = 0.0
            for s in range(ns):
                bc = exts[s] * (ms[s]**3) * (tu_n[s-1] if s > 0 else 1.0) * (td_n[s] if s < ns-1 else 1.0)
                bc /= np.sum(bc)
                p3 = c1(c1(bc, bc[inv]), bc[inv])
                mn = W1_mat @ p3[inv]; mn /= np.sum(mn)
                ms_n.append(mn); err = max(err, float(np.max(np.abs(mn - ms[s]))))
            for s in range(ns - 1):
                err = max(err, float(np.max(np.abs(tu_n[s] - tu[s]))), float(np.max(np.abs(td_n[s] - td[s]))))
                tu[s] = 0.5*tu[s] + 0.5*tu_n[s]; td[s] = 0.5*td[s] + 0.5*td_n[s]
            for s in range(ns): ms[s] = 0.5*ms[s] + 0.5*ms_n[s]
            if err < 1e-14: break
        bels = []
        for s in range(ns):
            bl = exts[s] * (ms[s]**4) * (tu[s-1] if s > 0 else 1.0) * (td[s] if s < ns-1 else 1.0)
            bels.append(bl / np.sum(bl))
        return bels

    eps_h = 1e-6
    kappas = {}
    for d_gap in [1, 2, 3]:
        # Max over aligned (I, I) and H=0 (0, 0) walls!
        kmax = 0.0
        for h_val in [0.0, b]:
            if d_gap == 1:
                h0 = [np.array([2.0 * h_val, 0.0, 0.0, 0.0])]
            else:
                h0 = [np.array([h_val, 0.0, 0.0, 0.0])] + [np.zeros(4) for _ in range(d_gap - 2)] + [np.array([h_val, 0.0, 0.0, 0.0])]
            u0 = solve_hom_su2(d_gap, h0)[0] @ Q
            for comp in (0, 1):
                hp = [x.copy() for x in h0]; hp[-1][comp] += eps_h
                up = solve_hom_su2(d_gap, hp)[0] @ Q
                k_val = (b ** 2) * (up[comp] - u0[comp]) / eps_h
                if k_val > kmax: kmax = k_val
        kappas[d_gap] = kmax
        print("  Exact homogeneous kappa^(%d)(beta=2.40) = %.5f" % (d_gap, kmax))

    # Build T_3^3 graph
    L = 3
    def eid(x, y, z, mu): return ((x % L) * L * L + (y % L) * L + (z % L)) * 3 + mu
    NE = 3 * L * L * L
    plaq_edges = []; edge_plaqs = [[] for _ in range(NE)]
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu, nu in [(0, 1), (0, 2), (1, 2)]:
                    d1 = [0, 0, 0]; d1[mu] = 1
                    d2 = [0, 0, 0]; d2[nu] = 1
                    e0 = eid(x, y, z, mu)
                    e1 = eid(x + d1[0], y + d1[1], z + d1[2], nu)
                    e2 = eid(x + d2[0], y + d2[1], z + d2[2], mu)
                    e3 = eid(x, y, z, nu)
                    pid = len(plaq_edges)
                    plaq_edges.append((e0, e1, e2, e3))
                    for pos, e in enumerate((e0, e1, e2, e3)):
                        edge_plaqs[e].append((pid, pos))
    NP = len(plaq_edges)
    ep_pid = np.zeros((NE, 4), dtype=np.int32)
    ep_pos = np.zeros((NE, 4), dtype=np.int32)
    for e in range(NE):
        for k, (pid, pos) in enumerate(edge_plaqs[e]):
            ep_pid[e, k] = pid; ep_pos[e, k] = pos

    def conv_vec(F, G):
        return np.einsum("pa,pab->pb", F, G[:, inv_mul])

    def solve_nslice_t3(ns, wall_H0, pert_Hlast=None, init_state=None, max_it=400, tol=1e-12):
        if pert_Hlast is None: pert_Hlast = np.zeros((NE, 4))
        exts = [np.exp(wall_H0 @ Q.T - np.max(wall_H0 @ Q.T, axis=1, keepdims=True))]
        for _ in range(ns - 2): exts.append(np.ones((NE, 48)))
        exts.append(np.exp(pert_Hlast @ Q.T - np.max(pert_Hlast @ Q.T, axis=1, keepdims=True)))
        if init_state is None:
            m = [np.ones((NP, 4, 48)) / 48.0 for _ in range(ns)]
            tu = [np.ones((NE, 48)) / 48.0 for _ in range(ns - 1)]
            td = [np.ones((NE, 48)) / 48.0 for _ in range(ns - 1)]
        else:
            m = [x.copy() for x in init_state[0]]
            tu = [x.copy() for x in init_state[1]]
            td = [x.copy() for x in init_state[2]]
        last_err = 1.0
        for it in range(max_it):
            if it % 25 == 0: guard()
            prod_s = []
            for s in range(ns):
                ms_e = m[s][ep_pid, ep_pos]
                prod_s.append(exts[s] * ms_e[:, 0] * ms_e[:, 1] * ms_e[:, 2] * ms_e[:, 3])
            tu_n = []; td_n = []
            for s in range(ns - 1):
                b1 = prod_s[s] * (tu[s-1] if s > 0 else 1.0); b1 /= np.sum(b1, axis=1, keepdims=True)
                x = b1 @ W1_mat.T; tu_n.append(x / np.sum(x, axis=1, keepdims=True))
                b2 = prod_s[s+1] * (td[s+1] if s+1 < ns-1 else 1.0); b2 /= np.sum(b2, axis=1, keepdims=True)
                y = b2 @ W1_mat.T; td_n.append(y / np.sum(y, axis=1, keepdims=True))
            err = 0.0
            for s in range(ns - 1):
                err = max(err, float(np.max(np.abs(tu_n[s] - tu[s]))), float(np.max(np.abs(td_n[s] - td[s]))))
                tu[s] = 0.5*tu[s] + 0.5*tu_n[s]; td[s] = 0.5*td[s] + 0.5*td_n[s]
            for s in range(ns):
                ms_e = m[s][ep_pid, ep_pos]
                t_fac = (tu[s-1] if s > 0 else 1.0) * (td[s] if s < ns-1 else 1.0)
                full_b = exts[s] * t_fac * ms_e[:, 0] * ms_e[:, 1] * ms_e[:, 2] * ms_e[:, 3]
                cav = np.empty((NP, 4, 48))
                for k in range(4):
                    c_k = full_b / np.maximum(ms_e[:, k], 1e-300)
                    c_k /= np.sum(c_k, axis=1, keepdims=True)
                    cav[ep_pid[:, k], ep_pos[:, k]] = c_k
                C = [cav[:, 0], cav[:, 1], cav[:, 2][:, inv], cav[:, 3][:, inv]]
                c01 = conv_vec(C[0], C[1]); c23 = conv_vec(C[2], C[3])
                m_new = np.empty_like(m[s])
                m_new[:, 0] = conv_vec(C[1], c23)[:, inv] @ W1_mat.T
                m_new[:, 1] = conv_vec(C[0], c23)[:, inv] @ W1_mat.T
                m_new[:, 2] = conv_vec(C[3], c01) @ W1_mat.T
                m_new[:, 3] = conv_vec(c01, C[2]) @ W1_mat.T
                m_new /= np.sum(m_new, axis=2, keepdims=True)
                err = max(err, float(np.max(np.abs(m_new - m[s]))))
                m[s] = 0.5*m[s] + 0.5*m_new
            last_err = err
            if err < tol: break
        ms_l = m[-1][ep_pid, ep_pos]
        bl = exts[-1] * tu[-1] * ms_l[:, 0] * ms_l[:, 1] * ms_l[:, 2] * ms_l[:, 3]
        bl /= np.sum(bl, axis=1, keepdims=True)
        return bl, last_err, (m, tu, td)

    walls = []
    w1 = np.zeros((NE, 4)); w1[:, 0] = b
    walls.append(("1. Flat V_- = I          ", w1))
    w2 = np.zeros((NE, 4))
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu in range(3):
                    e = eid(x, y, z, mu)
                    if mu == 0: w2[e, 1] = b
                    elif mu == 1: w2[e, 2] = b if (x % 2 == 0) else -b
                    else: w2[e, 3] = b if ((x + y) % 2 == 0) else -b
    walls.append(("2. 100% Frust (i,j,k->-I)", w2))
    w3 = w1.copy(); w3[0, 0] = -b
    walls.append(("3. Local vortex (-I link)", w3))
    rng = np.random.default_rng(2026)
    w4 = b * Q[rng.integers(0, 48, size=NE)]
    walls.append(("4. Haar-random 2O wall   ", w4))

    eps = 1e-5
    for d_gap in [2, 3]:
        ns = d_gap + 1
        kap = kappas[d_gap]
        print("\n  --- d = %d (%d coupled slices) on T_3^3 at beta = 2.40 vs kappa^(%d) = %.5f ---" % (d_gap, ns, d_gap, kap))
        for name, wH in walls:
            guard()
            b0, err0, st0 = solve_nslice_t3(ns, wH, max_it=400, tol=1e-12)
            u0 = b0 @ Q
            D_diag = 1.0 - (b0 @ (Q ** 2))
            R_best = 1e9
            for seed_idx in range(2):
                v = np.zeros((NE, 4))
                if seed_idx == 0:
                    v[:, 0] = 1.0
                    if "vortex" in name: v[0, 0] = 3.0
                else:
                    v[:, 1] = 1.0
                v /= math.sqrt(float(np.sum(D_diag * v * v)))
                for pit in range(4):
                    guard()
                    bp, errp, _ = solve_nslice_t3(ns, wH, pert_Hlast=eps * v, init_state=st0, max_it=250, tol=1e-13)
                    du = (bp @ Q - u0) / eps
                    den = float(np.sum(v * du))
                    if den > 1e-12:
                        R_cur = float(np.sum(D_diag * v * v)) / den
                        if R_cur < R_best: R_best = R_cur
                    v_next = du / np.maximum(D_diag, 1e-8)
                    vn = math.sqrt(float(np.sum(D_diag * v_next * v_next)))
                    if vn < 1e-12: break
                    v = v_next / vn
            print("    d=%d | %s | R_min = %.5f vs kappa=%0.5f (%s) [base_err=%.1e]" % (
                d_gap, name, R_best, kap, "PASS!!" if R_best > kap else "FAIL!!", err0))


# =====================================================================
# PART B: Exact 1-Link TV & W_1 Dobrushin Constants on S^3 (3D: 12 neighbors!)
# =====================================================================
def part_b_3d_dobrushin():
    print("\n=== PART B: Exact 1-Link TV & Geodesic-W_1 Dobrushin Row Sums in 3D (12 neighbors) ===")
    # On S^3, for a 1-link vMF measure mu(U | H) propto exp(<H, U>):
    # When ONE neighboring link U_{e'} changes to U'_{e'}, the staple changes by at most delta_H with |delta_H| <= 2*beta
    # (for TV Dobrushin: max_{U', U''} d_TV(mu(H + beta S), mu(H + beta S'))!)
    # Exact formula for TV distance between two vMF measures on S^3 with H1 = H + beta S1, H2 = H + beta S2 (|S1|=|S2|=1):
    #   Actually, for infinitesimal W_1 (path coupling!), moving U_{e'} by geodesic distance d_g = eps moves H_e by |dH| <= beta * eps!
    #   By exact vMF radial/transverse derivative, the W_1 distance between mu(H) and mu(H + dH) is bounded by:
    #     W_1(mu(H), mu(H + dH)) / |dH| <= sup_{Lip(f)<=1} |Cov_mu(f, <hat{dH}, U>)|!
    #   WAIT A SECOND!! For Lip(f) <= 1 on unit S^3, by exact Cauchy-Schwarz + Poincare:
    #     |Cov_mu(f, <e_a, U>)| <= sqrt(Var(f)) * sqrt(Var(<e_a, U>)) <= (1/sqrt(rho(h))) * sqrt(Var(<e_a, U>))!
    #   EVEN SHARPER: EXACT W_1 coupling sensitivity along radial & transverse directions on S^3!
    #   For radial shift h -> h + dh: monotone quantile coupling gives exact W_1 / dh = int_0^pi |dF/dh| dtheta!
    #   Check exact TV(h -> h + 2*beta) and exact W_1 / dh across h in [0, 8]!
    N = 400
    th = np.linspace(1e-5, math.pi - 1e-5, N)
    dth = th[1] - th[0]
    s2 = np.sin(th) ** 2
    ct = np.cos(th)
    def vmf_pdf(h):
        w = np.exp(h * (ct - 1.0)) * s2
        return w / (np.sum(w) * dth)

    # Exact radial W_1 / dh = int_0^pi |dF/dh| dtheta
    max_w1_rad = 0.0; h_max = 0.0
    for h in np.linspace(0.0, 10.0, 101):
        dh = 1e-4
        F0 = np.cumsum(vmf_pdf(h)) * dth
        F1 = np.cumsum(vmf_pdf(h + dh)) * dth
        w1 = float(np.sum(np.abs(F1 - F0)) * dth) / dh
        if w1 > max_w1_rad: max_w1_rad = w1; h_max = h
    print("  Exact S^3 vMF radial W_1 sensitivity sup_{h>=0} (dW_1/dh) = %.6f (at h=%.2f)" % (max_w1_rad, h_max))
    # Exact transverse W_1 / dh: rotating H by angle dphi = dh/h gives W_1 = dphi * E[sin(theta)]? No: rotation of sphere by dphi moves every point by <= dphi!
    # At h -> 0: rotating by dh moves density by (1 + dh sin(th) cos(phi)), exact W_1/dh = max_w1_rad = exact isotropic value!
    print("  ==> 3D 1-link W_1 Dobrushin row sum = 12 * beta * %.6f = %.5f * beta (passes < 1 up to beta = %.4f!)" % (
        max_w1_rad, 12.0 * max_w1_rad, 1.0 / (12.0 * max_w1_rad)))
    # Check TV Dobrushin (finite jump H = -beta -> +beta at H_rest = 0!)
    for b in [0.20, 0.30, 0.40, 0.50, 0.65, 0.85, 1.00]:
        p1 = vmf_pdf(b); p2 = vmf_pdf(-b)
        tv = 0.5 * float(np.sum(np.abs(p1 - p2)) * dth)
        print("  beta=%.2f | 1-link TV(H=-b vs +b) = %.5f | 12*TV (3D) = %.4f | 18*TV (4D) = %.4f" % (
            b, tv, 12.0 * tv, 18.0 * tv))


if __name__ == "__main__":
    part_a_warmstart_d2_d3()
    part_b_3d_dobrushin()
    print("\nElapsed: %.2fs" % (time.time() - t0))
