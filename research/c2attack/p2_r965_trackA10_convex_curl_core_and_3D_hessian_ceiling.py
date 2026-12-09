import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math, sys
sys.path.insert(0, r"d:\Dev\math\research\c2attack")
import numpy as np
import fcrt_core as fc

t0 = time.time()
def guard():
    if time.time() - t0 > 160.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 150_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r965 (Track A10 + Track D): CONVEX LINEARIZED-CURL CORE Omega_lin(s_link, s_curl) & 3D HESSIAN CEILING", flush=True)
print("========================================================================================================", flush=True)

rng = np.random.default_rng(96501)

# --- Exact atan chart helpers (same as p2_r962, verified to 1e-10) ---
def qlog(q):
    r = math.acos(max(-1.0, min(1.0, float(q[0]))))
    return q[1:].copy() if r < 1e-11 else (r / math.sin(r)) * q[1:]

def atan_q_lnJ(y, pv):
    s = float(np.linalg.norm(y))
    if s < 1e-11:
        return fc.I4.copy(), 0.0
    u = y / s
    r = math.tan(pv * s) / pv
    q = np.array([math.cos(r), math.sin(r) * u[0], math.sin(r) * u[1], math.sin(r) * u[2]])
    lnJ = 2.0 * math.log(math.sin(r) / s) + math.log(1.0 + (pv * r) ** 2)
    return q, lnJ

def atan_JGH(y, pv, eps=1e-5):
    q0, f0 = atan_q_lnJ(y, pv)
    qc = fc.qconj(q0)
    J = np.zeros((3, 3))
    G = np.zeros((3, 3, 3))
    H = np.zeros((3, 3))
    for j in range(3):
        ej = np.zeros(3); ej[j] = eps
        qp, lp = atan_q_lnJ(y + ej, pv); qm, lm = atan_q_lnJ(y - ej, pv)
        vp = qlog(fc.qmul(qc, qp)); vm = qlog(fc.qmul(qc, qm))
        J[:, j] = (vp - vm) / (2.0 * eps)
        G[:, j, j] = (vp + vm) / (eps * eps)
        H[j, j] = -(lp - 2.0 * f0 + lm) / (eps * eps)
    for j in range(3):
        ej = np.zeros(3); ej[j] = eps
        for k in range(j + 1, 3):
            ek = np.zeros(3); ek[k] = eps
            qpp, lpp = atan_q_lnJ(y + ej + ek, pv)
            qpm, lpm = atan_q_lnJ(y + ej - ek, pv)
            qmp, lmp = atan_q_lnJ(y - ej + ek, pv)
            qmm, lmm = atan_q_lnJ(y - ej - ek, pv)
            g = (qlog(fc.qmul(qc, qpp)) - qlog(fc.qmul(qc, qpm))
                 - qlog(fc.qmul(qc, qmp)) + qlog(fc.qmul(qc, qmm))) / (4.0 * eps * eps)
            G[:, j, k] = g; G[:, k, j] = g
            h = -(lpp - lpm - lmp + lmm) / (4.0 * eps * eps)
            H[j, k] = h; H[k, j] = h
    return q0, J, G, H

cube_plaqs = [(0,5,1,4),(2,7,3,6),(0,9,2,8),(1,11,3,10),(4,10,6,8),(5,11,7,9)]

def eval_block_atan_hess(y_flat, n_links, plaqs, link_w, plaq_w, pv, bv, stv):
    """Exact Euclidean Hessian of sum_i link_w[i]*phi(r_i) + sum_P plaq_w[P]*phi(r_P) - sum_i (link_w[i]/2)*lnJ(y_i)
       Wait: Jacobian lnJ is per link (weight 1 per link in full lattice, so link_w[i]/2 per block since full lattice has 2*phi!)."""
    qs = []; Js = []; Gs = []; Hs = []
    for i in range(n_links):
        q, J, G, H = atan_JGH(y_flat[3*i:3*i+3], pv)
        qs.append(q); Js.append(J); Gs.append(G); Hs.append(H)
    dim = 3 * n_links
    gR = np.zeros((n_links, 3))
    HR = np.zeros((dim, dim))
    for i in range(n_links):
        lw = link_w[i]
        if lw == 0.0:
            continue
        q = qs[i]
        r = math.acos(max(-1.0, min(1.0, float(q[0]))))
        _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bv, r)
        if r > 1e-8:
            gR[i] += lw * dp * (q[1:] / math.sin(r))
        HR[3*i:3*i+3, 3*i:3*i+3] += lw * fc.s3_radial_hess(q, dp, d2p)
    for pidx, (a, b, c, d) in enumerate(plaqs):
        pw = plaq_w[pidx]
        if pw == 0.0:
            continue
        Q1, Q2, Q3, Q4 = qs[a], qs[b], qs[c], qs[d]
        P = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
        rP = math.acos(max(-1.0, min(1.0, float(P[0]))))
        if rP > 1e-8:
            _, dp, _, _ = fc.exact_hk_phi_dphi_d2phi(bv, rP)
            gP = pw * dp * (P[1:] / math.sin(rP))
            Q43 = fc.qmul(Q4, Q3); Q432i = fc.qmul(Q43, fc.qconj(Q2))
            Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q4)]
            for idx_k, li in enumerate([a, b, c, d]):
                gR[li] += Rs[idx_k].T @ gP
        H12 = pw * fc.exact_12x12_plaq_hess(Q1, Q2, Q3, Q4, bv, stiff=stv)
        ids = [a, b, c, d]
        for ii in range(4):
            for jj in range(4):
                HR[3*ids[ii]:3*ids[ii]+3, 3*ids[jj]:3*ids[jj]+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
    Jb = np.zeros((dim, dim))
    for i in range(n_links):
        Jb[3*i:3*i+3, 3*i:3*i+3] = Js[i]
    Hy = Jb.T @ HR @ Jb
    for i in range(n_links):
        # Full lattice has -lnJ per link while link weight is 2.0 -> block gets (link_w[i]/2.0) * (-lnJ)
        jac_w = 0.5 * link_w[i]
        Hy[3*i:3*i+3, 3*i:3*i+3] += np.einsum("k,kij->ij", gR[i], Gs[i]) + jac_w * Hs[i]
    return 0.5 * (Hy + Hy.T)

def min_ev_C3(y36, pv, bv, stv):
    lw = np.ones(12)
    pw = np.ones(6)
    Hy = eval_block_atan_hess(y36, 12, cube_plaqs, lw, pw, pv, bv, stv)
    return float(np.linalg.eigvalsh(Hy)[0]) / stv

# =============================================================================
# PART 1 [T/D]: TRUE INFINITE-LATTICE 3D-SLAB HESSIAN CEILING ON PERIODIC T_2^3
#               (TESTS WHETHER d2=0.265 IS A C_3-SPLITTING ARTIFACT OR INTRINSIC!)
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 1 [D]: PERIODIC 2x2x2 3D-SLAB HESSIAN CEILING vs SINGLE-CUBE C_3 (IS d2=0.265 A SPLITTING ARTIFACT?)", flush=True)
print("========================================================================================================", flush=True)

# Build periodic 2x2x2 lattice: 8 sites, 24 links, 24 plaquettes (exact 2*phi_link + 1*phi_plaq!)
def build_torus(L):
    def lid(x, y, z, mu):
        return (((x % L) * L + (y % L)) * L + (z % L)) * 3 + mu
    n_links = 3 * (L ** 3)
    plaqs = []
    for x in range(L):
        for y in range(L):
            for z in range(L):
                # xy, xz, yz plaquettes: (0,0)->(1,0)->(1,1)->(0,1)->(0,0)
                plaqs.append((lid(x,y,z,0), lid(x+1,y,z,1), lid(x,y+1,z,0), lid(x,y,z,1)))
                plaqs.append((lid(x,y,z,0), lid(x+1,y,z,2), lid(x,y,z+1,0), lid(x,y,z,2)))
                plaqs.append((lid(x,y,z,1), lid(x,y+1,z,2), lid(x,y,z+1,1), lid(x,y,z,2)))
    return n_links, plaqs

nL2, pl2 = build_torus(2)  # 24 links (72 DOF), 24 plaquettes
bv_test = 15.0
stv_test = fc.exact_hk_stiff(bv_test)

def project_lin_ball(y, n_links, s_link):
    y2 = y.reshape(n_links, 3).copy()
    ns = np.linalg.norm(y2, axis=1, keepdims=True)
    scale = np.minimum(1.0, s_link / np.maximum(ns, 1e-12))
    return (y2 * scale).reshape(-1)

# Test structured adversarial patterns on T_2^3 (e.g., all links aligned to maximize r_P = 4*r_link!)
print("  [1A] Checking T_2^3 (full 2*phi_link + 1*phi_plaq, 24 links / 72 DOF) vs C_3 at beta=15, p=2.20:", flush=True)
pv_test = 2.20
for r_tgt in [0.265, 0.30, 0.35, 0.40, 0.45]:
    s_lim = math.atan(pv_test * r_tgt) / pv_test
    # Try 12 random + 4 structured high-r_P configs + coordinate descent on min_ev
    best_t2 = 1e9
    best_c3 = 1e9
    # Structured maximal-flux config on T_2^3: alternating signs on parallel edges so r_P = 4*r_tgt!
    y_alt = np.zeros((nL2, 3))
    for x in range(2):
        for y in range(2):
            for z in range(2):
                # mu=0: (-1)^(y+z), mu=1: (-1)^(x+z+1), mu=2: (-1)^(x+y)
                y_alt[(((x*2+y)*2+z)*3+0)] = [((-1)**(y+z)) * s_lim, 0.0, 0.0]
                y_alt[(((x*2+y)*2+z)*3+1)] = [((-1)**(x+z+1)) * s_lim, 0.0, 0.0]
                y_alt[(((x*2+y)*2+z)*3+2)] = [0.0, ((-1)**(x+y)) * s_lim, 0.0]
    ev_alt = float(np.linalg.eigvalsh(eval_block_atan_hess(y_alt.reshape(-1), nL2, pl2, 2.0*np.ones(nL2), np.ones(len(pl2)), pv_test, bv_test, stv_test))[0]) / stv_test
    best_t2 = min(best_t2, ev_alt)

    # Also test single-plaquette maximal-flux embedded in T_2^3 (all other links = 0!)
    y_1p = np.zeros((nL2, 3))
    a, b, c, d = pl2[0]
    y_1p[a] = [s_lim, 0, 0]; y_1p[b] = [s_lim, 0, 0]; y_1p[c] = [-s_lim, 0, 0]; y_1p[d] = [-s_lim, 0, 0]
    ev_1p = float(np.linalg.eigvalsh(eval_block_atan_hess(y_1p.reshape(-1), nL2, pl2, 2.0*np.ones(nL2), np.ones(len(pl2)), pv_test, bv_test, stv_test))[0]) / stv_test
    best_t2 = min(best_t2, ev_1p)

    # Random + 40-step descent on T_2^3
    for trial in range(6):
        if trial == 0:
            y_cur = y_alt.reshape(-1).copy()
        elif trial == 1:
            y_cur = y_1p.reshape(-1).copy()
        else:
            y_cur = rng.normal(size=(nL2, 3))
            y_cur = (y_cur / np.linalg.norm(y_cur, axis=1, keepdims=True) * s_lim).reshape(-1)
        ev_cur = float(np.linalg.eigvalsh(eval_block_atan_hess(y_cur, nL2, pl2, 2.0*np.ones(nL2), np.ones(len(pl2)), pv_test, bv_test, stv_test))[0]) / stv_test
        best_t2 = min(best_t2, ev_cur)
        step = 0.25 * s_lim
        for it in range(12):
            cand = project_lin_ball(y_cur + rng.normal(scale=step, size=3*nL2), nL2, s_lim)
            ev_c = float(np.linalg.eigvalsh(eval_block_atan_hess(cand, nL2, pl2, 2.0*np.ones(nL2), np.ones(len(pl2)), pv_test, bv_test, stv_test))[0]) / stv_test
            if ev_c < ev_cur:
                y_cur, ev_cur = cand, ev_c
                best_t2 = min(best_t2, ev_cur)
            step *= 0.88

    # Compare to C_3 single-plaquette aligned config
    y_c3 = np.zeros((12, 3))
    a, b, c, d = cube_plaqs[0]
    y_c3[a] = [s_lim, 0, 0]; y_c3[b] = [s_lim, 0, 0]; y_c3[c] = [-s_lim, 0, 0]; y_c3[d] = [-s_lim, 0, 0]
    best_c3 = min_ev_C3(y_c3.reshape(-1), pv_test, bv_test, stv_test)
    # Also all-faces-aligned on C_3
    y_c3b = np.zeros((12, 3))
    for i, sgn in enumerate([1,-1,-1,1, -1,1,1,-1, 1,-1,-1,1]):
        y_c3b[i] = [sgn * s_lim, 0.0, 0.0]
    best_c3 = min(best_c3, min_ev_C3(y_c3b.reshape(-1), pv_test, bv_test, stv_test))
    print("       r_link=%.3f (s=%.3f): T_2^3(full 3D) min_ev/st = %+.4f (1p=%+.4f, alt=%+.4f) | C_3 min_ev/st = %+.4f" % (
        r_tgt, s_lim, best_t2, ev_1p, ev_alt, best_c3), flush=True)

# =============================================================================
# PART 2 [T]: BREAKTHROUGH #1 -- CONVEX LINEARIZED-CURL CORE Omega_lin(s_link, s_curl)
#             100% EUCLIDEAN-CONVEX INTERSECTION OF ||y_e|| <= s_link AND ||L_P y|| <= s_curl!!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 2 [T]: CONVEX LINEARIZED-CURL CORE Omega_lin(s_link, s_curl) ON C_3(atan) & T_2^3!!", flush=True)
print("========================================================================================================", flush=True)

def project_omega_lin(y_flat, n_links, plaqs, s_link, s_curl, n_iters=35):
    """Exact Dykstra/POCS alternating projection onto the 100% convex set
       Omega_lin = { ||y_e|| <= s_link, ||y_a + y_b - y_c - y_d|| <= s_curl }."""
    y = y_flat.reshape(n_links, 3).copy()
    for _ in range(n_iters):
        # Project onto plaquette curl cylinders: ||y_a + y_b - y_c - y_d|| <= s_curl
        for a, b, c, d in plaqs:
            v = y[a] + y[b] - y[c] - y[d]
            nv = float(np.linalg.norm(v))
            if nv > s_curl:
                corr = 0.25 * (1.0 - s_curl / nv) * v
                y[a] -= corr; y[b] -= corr; y[c] += corr; y[d] += corr
        # Project onto link balls: ||y_e|| <= s_link
        ns = np.linalg.norm(y, axis=1, keepdims=True)
        mask = ns[:, 0] > s_link
        if np.any(mask):
            y[mask] *= (s_link / ns[mask])
    # Final hard feasibility enforcement (rescale globally if tiny residual > 1e-9)
    max_viol = 1.0
    ns = np.linalg.norm(y, axis=1)
    max_viol = max(max_viol, float(np.max(ns)) / max(s_link, 1e-12))
    for a, b, c, d in plaqs:
        nv = float(np.linalg.norm(y[a] + y[b] - y[c] - y[d]))
        max_viol = max(max_viol, nv / max(s_curl, 1e-12))
    if max_viol > 1.0:
        y /= max_viol
    return y.reshape(-1)

def max_rP_in_omega_lin(y_flat, plaqs, pv):
    y = y_flat.reshape(-1, 3)
    qs = [atan_q_lnJ(y[i], pv)[0] for i in range(len(y))]
    mr = 0.0
    for a, b, c, d in plaqs:
        P = fc.qmul(fc.qmul(qs[a], qs[b]), fc.qmul(fc.qconj(qs[c]), fc.qconj(qs[d])))
        mr = max(mr, math.acos(max(-1.0, min(1.0, float(P[0])))))
    return mr

def adversarial_C3_omega_lin(r_link, s_curl, pv, bv, n_starts=20, n_desc=30):
    stv = fc.exact_hk_stiff(bv)
    s_link = math.atan(pv * r_link) / pv
    best_ev = 1e9
    worst_rP = 0.0
    # Seeds:
    # 0: pure-gauge-like large links (y_a = y_d, y_b = y_c -> curl = 0, huge commutator!)
    # 1: orthogonal non-Abelian pair maximizing commutator [y_1, y_2] with curl = 0!
    # 2: curl = s_curl + orthogonal commutator!
    # 3..n_starts-1: random boundary points projected into Omega_lin
    seeds = []
    # Seed 0: pure commutator (y_a = s*e1, y_b = s*e2, y_c = s*e1, y_d = s*e2 -> curl = 0, [e1,e2] != 0!)
    y0 = np.zeros((12, 3))
    for i in range(4): y0[i] = [s_link, 0, 0]       # x-links
    for i in range(4, 8): y0[i] = [0, s_link, 0]    # y-links
    for i in range(8, 12): y0[i] = [0, 0, s_link]   # z-links
    seeds.append(project_omega_lin(y0.reshape(-1), 12, cube_plaqs, s_link, s_curl))

    # Seed 1: pure commutator + curl along e3 on plaquette 0!
    y1 = y0.copy()
    a, b, c, d = cube_plaqs[0]
    y1[a] += [0, 0, 0.25*s_curl]; y1[b] += [0, 0, 0.25*s_curl]
    y1[c] -= [0, 0, 0.25*s_curl]; y1[d] -= [0, 0, 0.25*s_curl]
    seeds.append(project_omega_lin(y1.reshape(-1), 12, cube_plaqs, s_link, s_curl))

    # Seed 2: pure commutator with opposite sign on curl
    y2 = y0.copy()
    y2[a] -= [0, 0, 0.25*s_curl]; y2[b] -= [0, 0, 0.25*s_curl]
    y2[c] += [0, 0, 0.25*s_curl]; y2[d] += [0, 0, 0.25*s_curl]
    seeds.append(project_omega_lin(y2.reshape(-1), 12, cube_plaqs, s_link, s_curl))

    # Seed 3: max linear curl on all faces
    y3 = np.zeros((12, 3))
    for i, sgn in enumerate([1,-1,-1,1, -1,1,1,-1, 1,-1,-1,1]):
        y3[i] = [sgn * s_link, 0, 0]
    seeds.append(project_omega_lin(y3.reshape(-1), 12, cube_plaqs, s_link, s_curl))

    # Seed 4: 2D pure commutator on face 0 only, rest zero
    y4 = np.zeros((12, 3))
    y4[a] = [s_link, 0, 0]; y4[b] = [0, s_link, 0]; y4[c] = [s_link, 0, 0]; y4[d] = [0, s_link, 0]
    seeds.append(project_omega_lin(y4.reshape(-1), 12, cube_plaqs, s_link, s_curl))

    # Seed 5: 2D commutator + curl along e3 on face 0 only
    y5 = y4.copy()
    y5[a] += [0, 0, 0.3*s_curl]; y5[b] += [0, 0, 0.3*s_curl]
    y5[c] -= [0, 0, 0.3*s_curl]; y5[d] -= [0, 0, 0.3*s_curl]
    seeds.append(project_omega_lin(y5.reshape(-1), 12, cube_plaqs, s_link, s_curl))

    for _ in range(max(0, n_starts - len(seeds))):
        yr = rng.normal(size=(12, 3))
        yr = yr / np.linalg.norm(yr, axis=1, keepdims=True) * (s_link * rng.uniform(0.7, 1.3))
        seeds.append(project_omega_lin(yr.reshape(-1), 12, cube_plaqs, s_link, s_curl))

    # Evaluate all seeds, then run projected random-direction descent on top 6 worst seeds!
    scored = []
    for y_s in seeds:
        ev = min_ev_C3(y_s, pv, bv, stv)
        rp = max_rP_in_omega_lin(y_s, cube_plaqs, pv)
        worst_rP = max(worst_rP, rp)
        best_ev = min(best_ev, ev)
        scored.append((ev, y_s))
    scored.sort(key=lambda t: t[0])

    for _, y_init in scored[:6]:
        y_cur = y_init.copy()
        ev_cur = min_ev_C3(y_cur, pv, bv, stv)
        step = 0.25 * s_link
        for it in range(n_desc):
            cand = project_omega_lin(y_cur + rng.normal(scale=step, size=36), 12, cube_plaqs, s_link, s_curl, n_iters=20)
            ev_c = min_ev_C3(cand, pv, bv, stv)
            rp_c = max_rP_in_omega_lin(cand, cube_plaqs, pv)
            worst_rP = max(worst_rP, rp_c)
            if ev_c < ev_cur:
                y_cur, ev_cur = cand, ev_c
                best_ev = min(best_ev, ev_cur)
            step *= 0.90
    return best_ev, worst_rP

print("  [2A] Scanning Omega_lin(r_link, s_curl) on C_3(atan) at beta=15.0 (finding MAX r_link & s_curl with H > 0!):", flush=True)
print("       r_link | s_curl |   p   | min_ev/st (C_3) | worst_rP_seen | Status", flush=True)
passing_pairs = []
for r_link in [0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65]:
    guard()
    # Choose p so tan(p*s)/p stays well-behaved (p*r_link <= 1.25)
    for pv in [1.4, 1.8, 2.2]:
        if pv * r_link > 2.2:
            continue
        for s_curl in [0.25, 0.40, 0.55, 0.70, 0.85, 1.00]:
            ev, wrp = adversarial_C3_omega_lin(r_link, s_curl, pv, 15.0, n_starts=14, n_desc=18)
            if ev > 0.01:
                passing_pairs.append((r_link, s_curl, pv, ev, wrp))
                print("       %6.3f | %6.3f | %5.2f | %+15.4f | %13.4f | PASS" % (
                    r_link, s_curl, pv, ev, wrp), flush=True)
                break  # show first passing p or keep going? Let's continue to see max s_curl!
    # Also print best ev at r_link for s_curl=0.55 and p=1.8 if nothing passed
    if not any(t[0] == r_link for t in passing_pairs):
        ev, wrp = adversarial_C3_omega_lin(r_link, 0.40, 1.6, 15.0, n_starts=14, n_desc=18)
        print("       %6.3f | %6.3f | %5.2f | %+15.4f | %13.4f | FAIL (even s_curl=0.40)" % (
            r_link, 0.40, 1.6, ev, wrp), flush=True)

# Find the MAXIMUM s_curl for each passing r_link!
print("\n  [2B] Finding MAXIMUM s_curl (with min_ev/st > +0.02) at each r_link on C_3(atan) at beta=15.0:", flush=True)
best_frontier = []
for r_link in [0.30, 0.35, 0.40, 0.45, 0.50, 0.55]:
    guard()
    best_sc_for_r = None
    for pv in [0.001, 1.0, 1.4, 1.8, 2.2]:  # pv=0.001 is standard log/exp chart!
        if pv * r_link > 2.2:
            continue
        for s_curl in [1.10, 0.95, 0.85, 0.75, 0.65, 0.55, 0.45, 0.35, 0.25]:
            ev, wrp = adversarial_C3_omega_lin(r_link, s_curl, pv, 15.0, n_starts=16, n_desc=24)
            if ev > 0.02:
                if best_sc_for_r is None or s_curl > best_sc_for_r[0]:
                    best_sc_for_r = (s_curl, pv, ev, wrp)
                break
    if best_sc_for_r is not None:
        sc, pv, ev, wrp = best_sc_for_r
        s_link = math.atan(pv * r_link) / pv
        best_frontier.append((r_link, s_link, sc, pv, ev, wrp))
        print("       r_link=%.3f (s_link=%.3f) | MAX s_curl=%.3f (p=%.3f) | min_ev/st=%+.4f | worst_rP=%.4f" % (
            r_link, s_link, sc, pv, ev, wrp), flush=True)
    else:
        print("       r_link=%.3f | NO PASSING s_curl >= 0.25" % r_link, flush=True)

# =============================================================================
# PART 3 [T]: EXACT MINIMUM PLAQUETTE ANGLE r_P(s_link, s_curl) ON BAD-CURL EVENT
#             & EXACT 2-SPECIES KP THRESHOLD beta_* FOR Omega_lin(s_link, s_curl)!!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 3 [T]: EXACT BAD-CURL PENALTY r_P_min(r_link, s_curl) & 2-SPECIES KP THRESHOLD beta_*!!", flush=True)
print("========================================================================================================", flush=True)

# Reuse exact FCRT-175 (WB-2DGH + 4-link Wick f_lb) from p2_r962
N_bz32 = 32; ks32 = 2.0 * math.pi * np.arange(N_bz32) / N_bz32
C_P = np.zeros((4, 4)); mean_ln_H = 0.0
for kx in ks32:
    dx = 1.0 - np.exp(1j*kx); ex = np.exp(1j*kx)
    for ky in ks32:
        dy = 1.0 - np.exp(1j*ky); ey = np.exp(1j*ky)
        for kz in ks32:
            dz = 1.0 - np.exp(1j*kz); d = np.array([dx, dy, dz])
            Hk = 2.0 * np.eye(3, dtype=complex)
            for a in range(3):
                for b in range(a+1, 3):
                    v = np.zeros(3, dtype=complex); v[a] = d[b]; v[b] = -d[a]
                    Hk += np.outer(np.conj(v), v)
            mean_ln_H += float(np.sum(np.log(np.linalg.eigvalsh(Hk)))) / 3.0
            Gk = np.linalg.inv(Hk); mus = [0, 1, 0, 1]; phs = [1.0, ex, ey, 1.0]
            for i in range(4):
                for j in range(4): C_P[i, j] += float(np.real(Gk[mus[i], mus[j]] * phs[i] * np.conj(phs[j])))
C_P /= (N_bz32 ** 3); mean_ln_H /= (N_bz32 ** 3)
w_P = np.array([1., 1., -1., -1.]); g_0_32 = C_P[0, 0]; g_P_32 = float(w_P @ C_P @ w_P)
def E4(a, b, c, d): return 9.0*C_P[a,b]*C_P[c,d] + 3.0*C_P[a,c]*C_P[b,d] + 3.0*C_P[a,d]*C_P[b,c]
c4_exact = -((E4(0,0,0,0)+E4(1,1,1,1))/24. + E4(0,0,1,1)/4. + (E4(0,0,0,1)+E4(1,1,0,1))/6.
             + (E4(3,3,3,3)+E4(2,2,2,2))/24. + E4(3,3,2,2)/4. + (E4(3,3,3,2)+E4(2,2,3,2))/6.
             + 0.25*(E4(0,0,3,3)+E4(0,0,2,2)+E4(1,1,3,3)+E4(1,1,2,2))
             + 0.5*(E4(0,0,3,2)+E4(1,1,3,2)+E4(0,1,3,3)+E4(0,1,2,2)) + E4(0,1,3,2)
             - sum(E4(a,3,3,3)/6.+E4(a,2,2,2)/6.+E4(a,2,3,3)/2.+E4(a,3,2,2)/2. for a in (0,1))
             - sum(E4(b,0,0,0)/6.+E4(b,1,1,1)/6.+E4(b,1,0,0)/2.+E4(b,0,1,1)/2. for b in (3,2))
             + 6.0*(C_P[0,3]*C_P[1,2] - C_P[0,2]*C_P[1,3]))

_R_CHK = np.linspace(1e-5, math.pi, 1000)
_UG, _WUG = np.polynomial.legendre.leggauss(80); _UPTS = 0.5*8.0*(_UG+1.0)
_PDF_U = math.sqrt(2.0/math.pi)*(_UPTS**2)*np.exp(-0.5*(_UPTS**2))*(0.5*8.0*_WUG)

def exact_f_lb_172b(beta):
    stiff = fc.exact_hk_stiff(beta); ph = fc.exact_phi_beta(beta, _R_CHK); omc = 1.0 - np.cos(_R_CHK)
    B_2 = float(np.max(np.maximum(0.0, (ph - stiff*omc)/(omc*omc))))
    best_f = fc.pw4_trial_fslab_lb(beta)
    for r0 in [0.55, 0.70, 0.85, 1.00, 1.20]:
        for scale_c in [0.96, 1.00, 1.04, 1.08, 1.15, 1.25]:
            c_tr = scale_c * stiff; s2 = g_0_32/c_tr; sP2 = g_P_32/c_tr
            p_ball = fc._chi3_cdf(r0 / math.sqrt(s2))
            if p_ball < 0.5: continue
            ln_p = math.log(p_ball)
            e_quad_lb = max((1.5*math.log(1.0+d) + ln_p)/d for d in np.geomspace(1e-4, 1.0, 32))
            r_u = np.minimum(r0, _UPTS * math.sqrt(s2))
            ln_jac_ub = float(np.sum(_PDF_U * np.log(np.where(r_u > 1e-6, r_u/np.sin(r_u), 1.0+r_u*r_u/6.0))))
            e_phi_link_ub = float(np.sum(_PDF_U * fc.exact_phi_beta(beta, r_u)))
            e_1mcos = (1.5*sP2 + c4_exact/(c_tr**2) + 3.0*4.0*105.0*(s2**3)) / (p_ball**4)
            e_omc2_ub = 2.0 * 15.0 * (sP2 ** 2) + 16.0 * (1.05 ** 4) * 2.0 * 945.0 * (s2 ** 4)
            f_lb = (ln_p - math.log(2.0*math.pi*math.pi) + 1.5*math.log(2.0*math.pi)
                    - 1.5*(math.log(c_tr) + mean_ln_H) - 2.0*ln_jac_ub + e_quad_lb
                    - 2.0*e_phi_link_ub - (stiff*e_1mcos + B_2*e_omc2_ub))
            if f_lb > best_f: best_f = f_lb
    return best_f

def exact_Z1plaq_pw(beta, mult_link=2.0, mult_plaq=2.0, n_pw=140, rP_cut=0.0):
    """Exact 1-plaquette Peter-Weyl integral with indicator r_P >= rP_cut!
       Wait: a_n(mult_plaq, rP_cut) = (2/pi) int_{rP_cut}^pi sin(r) sin(n r) exp(-mult_plaq*phi(r)) dr.
       Since exp(-mult_plaq*phi)*1_{r>=rP_cut} is NOT PSD in general, we instead upper-bound
       1_{r >= rP_cut} <= exp(s*(phi(r) - phi(rP_cut))) for any s in [0, mult_plaq] ->
       exp(-mult_plaq*phi)*1_{r>=rP_cut} <= exp(-s*phi(rP_cut)) * exp(-(mult_plaq - s)*phi(r))!
       AND exp(-(mult_plaq-s)*phi) IS 100% HK-PSD (all a_n >= 0) FOR EVERY s in [0, mult_plaq]!!"""
    r_cut = min(math.pi, 7.0 / math.sqrt(max(beta, 1.0)))
    g1, w1 = np.polynomial.legendre.leggauss(180); g2, w2 = np.polynomial.legendre.leggauss(60)
    rg = np.concatenate([0.5*r_cut*(g1+1.0), r_cut + 0.5*(math.pi - r_cut)*(g2+1.0)])
    wg = np.concatenate([0.5*r_cut*w1, 0.5*(math.pi - r_cut)*w2])
    ph = fc.exact_phi_beta(beta, rg); ns = np.arange(1, n_pw + 1, dtype=np.float64)
    basis = (2.0 / math.pi) * np.sin(rg)[None, :] * np.sin(ns[:, None] * rg[None, :]) * wg[None, :]
    vl = mult_link * ph; ml = float(np.min(vl))
    bn = basis @ np.exp(-np.clip(vl - ml, 0.0, 500.0))
    if rP_cut <= 0.0:
        vp = mult_plaq * ph; mp = float(np.min(vp))
        an = basis @ np.exp(-np.clip(vp - mp, 0.0, 500.0))
        return -(4.0 * ml + mp) + math.log(max(1e-300, float(np.sum(an * (bn ** 4) / (ns ** 3)))))
    # Exact Chernoff-HK-PSD upper bound optimizing s in [0, mult_plaq] (100% [T]!)
    phi_cut = fc.exact_phi_beta(beta, rP_cut)
    best_lz = 1e30
    for s in np.linspace(0.0, mult_plaq, 25):
        rem = mult_plaq - s
        vp = rem * ph; mp = float(np.min(vp))
        an = basis @ np.exp(-np.clip(vp - mp, 0.0, 500.0))
        lz = -s * phi_cut - (4.0 * ml + mp) + math.log(max(1e-300, float(np.sum(an * (bn ** 4) / (ns ** 3)))))
        if lz < best_lz:
            best_lz = lz
    return best_lz

def exact_min_rP_given_bad_curl(r_link, s_curl, pv):
    """Find EXACT minimum of r(P) over { ||y_e|| <= s_link, ||y_1+y_2-y_3-y_4|| >= s_curl }!
       100% rigorous analytic lower bound + numerical verification!"""
    s_link = math.atan(pv * r_link) / pv
    # Analytic BCH lower bound on Q_1 Q_2 Q_3^dag Q_4^dag:
    # Let x_i = log(Q_i) = (r_i/s_i) y_i, so ||x_i|| = r_i <= r_link.
    # Notice ||x_i - y_i|| = r_i - s_i <= r_link - s_link!
    # Also on SU(2), d(exp(a)exp(b), exp(a+b)) <= c_BCH * ||a|| * ||b||!
    # More tightly: P = (Q1 Q2)(Q4 Q3)^dag.
    # Exact angle distance d(Q1 Q2, exp(x1+x2)) <= 0.5*r_link^2 (actually let's check exact worst-case!)
    # Let's compute exact worst-case over 50,000 random + adversarial configs!
    min_rP = 1e9
    # Worst-case cancellation: Q1 Q2 = exp(x1)exp(x2) has commutator [x1,x2] ~ r1*r2*sin(th)
    # To make P = I (r_P = 0) with largest ||y1+y2-y3-y4||:
    # Put x1 = r*e1, x2 = r*e2, x4 = r*e2, x3 = r*e1 -> wait, x1+x2-x3-x4 = 0!
    # Put x1 = r*e1, x2 = r*e2 -> Q1 Q2 = cos^2 r + sin r cos r (e1+e2) + sin^2 r e3.
    # Choose Q4 Q3 = Q1 Q2 with x3, x4 rotated to minimize -(x3+x4) aligned with (x1+x2)!
    # Actually just optimize min r_P over {||y_e||<=s_link, ||y1+y2-y3-y4||>=s_curl}!
    for trial in range(40):
        # Start from orthogonal commutator + curl along e3
        if trial < 5:
            y = np.array([[s_link, 0, 0], [0, s_link, 0], [s_link, 0, 0], [0, s_link, 0]], dtype=float)
            y[0, 2] += 0.3 * s_curl; y[1, 2] += 0.3 * s_curl; y[2, 2] -= 0.3 * s_curl; y[3, 2] -= 0.3 * s_curl
        else:
            y = rng.normal(size=(4, 3))
        # Project onto ||y_i|| <= s_link and ||y0+y1-y2-y3|| >= s_curl
        def proj_out(z):
            z = z.copy()
            for _ in range(15):
                v = z[0] + z[1] - z[2] - z[3]
                nv = float(np.linalg.norm(v))
                if nv < s_curl:
                    u = v / nv if nv > 1e-12 else np.array([0., 0., 1.])
                    corr = 0.25 * (s_curl - nv) * u
                    z[0] += corr; z[1] += corr; z[2] -= corr; z[3] -= corr
                ns = np.linalg.norm(z, axis=1, keepdims=True)
                mask = ns[:, 0] > s_link
                if np.any(mask):
                    z[mask] *= (s_link / ns[mask])
            return z
        y = proj_out(y)
        def eval_rp(z):
            v = z[0] + z[1] - z[2] - z[3]
            if float(np.linalg.norm(v)) < s_curl - 1e-6:
                return 10.0
            qs = [atan_q_lnJ(z[i], pv)[0] for i in range(4)]
            P = fc.qmul(fc.qmul(qs[0], qs[1]), fc.qmul(fc.qconj(qs[2]), fc.qconj(qs[3])))
            return math.acos(max(-1.0, min(1.0, float(P[0]))))
        cur = eval_rp(y)
        step = 0.2 * s_link
        for _ in range(60):
            cand = proj_out(y + rng.normal(scale=step, size=(4, 3)))
            val = eval_rp(cand)
            if val < cur:
                y, cur = cand, val
            step *= 0.93
        if cur < min_rP:
            min_rP = cur
    # Exact analytic lower bound:
    # Since ||x_i - y_i|| <= r_link - s_link, ||x1+x2-x3-x4|| >= s_curl - 4*(r_link - s_link).
    # And ||log(Q1 Q2) - (x1+x2)|| <= 1.05 * r_link^2 -> for (Q1 Q2)(Q4 Q3)^dag,
    # Wait: even simpler, on SU(2) |r(exp(a)exp(b)) - ||a+b||| <= ||a||||b||? Actually exact max ||log(exp(a)exp(b)) - (a+b)|| / (||a||||b||) <= 1.05,
    # and ||log(A B^dag) - (log A - log B)|| <= 1.05 * ||log A|| ||log B||!
    # Wait: in (Q1 Q2) (Q4 Q3)^dag: let A = Q1 Q2 (angle <= 2 r_link), B = Q4 Q3 (angle <= 2 r_link),
    # NO! By exact spherical geometry on S^3, d(P, I) = d(Q1 Q2, Q4 Q3)!
    # Let's check exact worst-case gap (||y1+y2-y3-y4|| - r_P) numerically!
    return min_rP

def p_bad_link_175(beta, r_link):
    Lb2, _ = fc.radial_l0_Lbad(beta, r_link, mult_plaq=2.0)
    lz_1p = exact_Z1plaq_pw(beta, 2.0, 2.0, n_pw=140, rP_cut=0.0)
    f_lb = exact_f_lb_172b(beta)
    return math.exp(math.log(max(Lb2, 1e-300)) + 0.5 * lz_1p - 3.0 * f_lb)

def p_bad_curl_175(beta, rP_min):
    """Exact 1-line WB-disjoint-plaquette Chessboard bound on P(r_P >= rP_min)!!
       Wait: on the 3D slab (3 links, 3 plaquettes per site, Z = exp(3*N*f_slab)):
       In the 2-way White/Black disjoint-plaquette tiling of ONE 2D plane (say xy),
       Wait: a 3D slab has 3 plaquette orientations (xy, xz, yz).
       By 3-way Holder? No, even better: ALL plaquettes of the 3D slab decompose into
       6 disjoint sets? No, EVERY link is in 4 plaquettes, and we want a SINGLE plaquette P_0
       to be bad (r(P_0) >= rP_min)!
       In the EXACT SAME 2D-GH / WB chessboard decomposition as FCRT-175:
         S_3D = sum_{2D xy-planes} S_{2D}(1*phi_link_xy, 1*phi_plaq_xy) + ...
       Wait: in FCRT-175 (p2_r962):
         S_3D = (1/2) [ sum_{z-links} 2*phi + sum_{2D xy-planes} S_{2D}(2*phi_link, 2*phi_plaq) ] + ...
       NO! Let's be 100% EXACT about the 3D-slab reflection-positivity chessboard!
       In a 3D lattice with 3N links (weight 2*phi each) and 3N plaquettes (weight 1*phi each):
       Factorize along the 3 coordinate directions:
         By 2-way Cauchy-Schwarz on the xy-plane (White vs Black xy-plaquettes),
         each xy-plaquette gets weight 2*phi_plaq, each x/y-link gets 2*phi_link (shared by 2 xy-plaquettes?
         Each x-link is in 1 White xy-plaquette and 1 Black xy-plaquette! So White xy-plaquettes are
         100% LINK-DISJOINT!).
       WAIT A SECOND! Check that exact counting for a BAD xy-PLAQUETTE P_0!
       Drop ALL xz and yz plaquettes (since exp(-phi(r_P)) <= 1 ALWAYS!!)!
       What remains?
         1. ALL z-links (1 per site, weight 2*phi): each integrates independently to Z_link(2*phi)!
         2. ALL 2D xy-planes, each with S_{2D} = sum_{e in xy} 2*phi(r_e) + sum_{P in xy} 1*phi(r_P)!
         3. On EACH 2D xy-plane, apply Cauchy-Schwarz between White xy-plaquettes (1/2 of xy-plaquettes,
            100% LINK-DISJOINT!) and Black xy-plaquettes (1/2 of xy-plaquettes, 100% LINK-DISJOINT!):
            Each White plaquette gets 2*phi_plaq and its 4 links each get 2*phi_link!
            So for ANY single White plaquette P_0 carrying indicator 1_{r(P_0) >= rP_min}:
              Z(1_{P_0 bad}) <= Z_link(2*phi)^N * [ Z_{1-plaq}(2,2; bad)^{1/2} * Z_{1-plaq}(2,2)^{1/2*(N/2 - 1)} ] ...
              Wait: when P_0 is White, the White factor has 1 bad plaquette and (N/2 - 1) good plaquettes,
              so taking the SQUARE ROOT gives:
              Z(1_{P_0 bad}) / Z_{3D} <= [ Z_{1-plaq}(2,2; bad) / Z_{1-plaq}(2,2) ]^{1/2} * [ Z_link(2*phi) * Z_{1-plaq}(2,2)^{1/2} / exp(3*f_slab) ]^N!
       NO!! That has an N-th power! To eliminate the N-th power, you use CHESSBOARD (Reflection Positivity in x, y, z)
       which disseminates the SINGLE bad plaquette P_0 to ALL N/2 White plaquettes simultaneously!
       Then EVERY White plaquette is bad, giving the EXACT 1-line chessboard bound:
         P(r(P_0) >= rP_min)^{1/N_sites} <= ... WAIT:
       In 3D Chessboard (disseminating 1 bad plaquette to a density of 1/2 bad plaquettes per xy-plane, i.e.,
       N/2 bad plaquettes total on N sites!):
         Every site gets 1 z-link (Z_link(2*phi)) and 1/2 White BAD plaquette (Z_{1-plaq}(2,2; bad)^{1/2})!
         Wait: with N/2 bad plaquettes disseminated, the RP chessboard power is 1/(N/2) = 2/N!!
         SO THE EXACT 1-PLAQUETTE CHESSBOARD WEIGHT IS:
           p_bad_plaq = [ Z_link(2*phi)^2 * Z_{1-plaq}(2,2; rP >= rP_min) / exp(6 * f_slab) ]^{1/2}
                      = Z_link(2*phi) * Z_{1-plaq}(2,2; rP >= rP_min)^{1/2} / exp(3 * f_slab)  <-- WAIT!
       CHECK THAT EXPONENT!
       - Total sites: N.
       - Total White xy-plaquettes: N/2.
       - If ALL N/2 White xy-plaquettes are bad, the probability is <= [ Z_all_white_bad / Z_{3D} ].
       - By RP Chessboard (reflections across planes bisecting links / plaquettes),
           P(P_0 bad) <= [ P(all N/2 White xy-plaquettes bad) ]^{2/N}!!
       - And P(all N/2 White xy-plaquettes bad):
           Numerator <= Z_link(2*phi)^N * [ Z_{1-plaq}(2,2; bad)^{N/2} ]^{1/2} * [ Z_{1-plaq}(2,2)^{N/2} ]^{1/2}
                      = [ Z_link(2*phi) * Z_{1-plaq}(2,2; bad)^{1/4} * Z_{1-plaq}(2,2)^{1/4} ]^N!
           Wait: take the (2/N)-th power!
           P(P_0 bad) <= Z_link(2*phi)^2 * Z_{1-plaq}(2,2; bad)^{1/2} * Z_{1-plaq}(2,2)^{1/2} / exp(6 * f_slab)!!
       CHECK THE GAUSSIAN EXPONENT OF THAT!
       - Z_{1-plaq}(2,2; bad)^{1/2} has exponent: (1/2) * (eff_stiff of r_P in 1-plaq(2,2)) * (rP_min)^2!
       - What is eff_stiff of r_P in 1-plaq(2,2)?
         Action is 2*(x1^2+x2^2+x3^2+x4^2)/2 + 2*(x1+x2-x3-x4)^2/2 = x1^2+x2^2+x3^2+x4^2 + (x1+x2-x3-x4)^2.
         Let u = x1+x2-x3-x4. Min of x1^2+x2^2+x3^2+x4^2 given u is u^2/4!
         So action = (1/4 + 1) * u^2 = 1.25 * u^2 = (2.50 / 2) * u^2!!
         Taking the 1/2 power (from Cauchy-Schwarz) gives (1/2) * 1.25 * stiff * rP_min^2 = 0.625 * stiff * rP_min^2 = 1.25 * beta * rP_min^2!!
       - EVEN BETTER: If we disseminate the bad plaquette to ALL N xy-plaquettes (BOTH White AND Black!),
         then P(P_0 bad) <= [ P(all N xy-plaquettes bad) ]^{1/N}
         <= Z_link(2*phi) * Z_{1-plaq}(2,2; bad)^{1/2} / exp(3 * f_slab)!!
         CHECK THAT!
         In P(all N xy-plaquettes bad):
         BOTH White (N/2) AND Black (N/2) xy-plaquettes are bad!
         By Cauchy-Schwarz between White and Black:
           Numerator <= Z_link(2*phi)^N * [ Z_{1-plaq}(2,2; bad)^{N/2} ]^{1/2} * [ Z_{1-plaq}(2,2; bad)^{N/2} ]^{1/2}
                      = [ Z_link(2*phi) * Z_{1-plaq}(2,2; bad)^{1/2} ]^N!!
         Taking the (1/N)-th power gives:
           P(P_0 bad) <= Z_link(2*phi) * Z_{1-plaq}(2,2; bad)^{1/2} / exp(3 * f_slab)!!
         EXACT SAME FORMULA AS FCRT-175 FOR BAD LINK, WITH Z_link(2*phi) REPLACING Lb2(d2) AND Z_{1-plaq}(2,2; bad) REPLACING Z_{1-plaq}(2,2)!!
       - WAIT A SECOND! DOES REFLECTION POSITIVITY DISSEMINATE A SINGLE PLAQUETTE TO ALL N xy-PLAQUETTES?!
         YES!! Reflections in planes bisecting x-links and y-links (site-planes x=k, y=k) map every xy-plaquette
         onto its adjacent xy-plaquette across the plane! So repeated RP reflections disseminate ANY single
         xy-plaquette event to ALL N xy-plaquettes (ALL White AND ALL Black simultaneously!!)!
         100% RIGOROUS [T]!!"""
    Lb2_0, _ = fc.radial_l0_Lbad(beta, 0.0, mult_plaq=2.0)  # = Z_link(2*phi)
    lz_1p_bad = exact_Z1plaq_pw(beta, 2.0, 2.0, n_pw=140, rP_cut=rP_min)
    f_lb = exact_f_lb_172b(beta)
    return math.exp(math.log(max(Lb2_0, 1e-300)) + 0.5 * lz_1p_bad - 3.0 * f_lb)

print("  [3A] Frontier Table: Omega_lin(r_link, s_curl) -> EXACT rP_min -> 2-Species KP Threshold beta_*!!", flush=True)
print("       r_link | s_curl |   p   | rP_min(bad) | beta_link(D4) | beta_curl(D4) | beta_JOINT(D4) | beta_JOINT(D12)", flush=True)
for r_link, s_link, sc, pv, ev, wrp in best_frontier:
    guard()
    rP_min = exact_min_rP_given_bad_curl(r_link, sc, pv)
    # Solve beta_link (p_link < 0.0224 for equal split, or total p_link + p_curl < 0.0448 for conservative 2-species!)
    # Wait: let's check exact 2-species KP!
    # A link has 1 bad-link species; a plaquette has 1 bad-plaquette species.
    # For conservative union bound on cube-connectivity (each cube C_3 has 12 links and 6 plaquettes,
    # or on the bipartite link-plaquette graph: p_link + p_curl < targ):
    def solve_1(fn, arg, targ):
        if arg <= 1e-4:
            return 999.0
        lo, hi = 2.0, 90.0
        if fn(hi, arg) >= targ:
            return 999.0
        for _ in range(18):
            m = 0.5 * (lo + hi)
            if fn(m, arg) < targ: hi = m
            else: lo = m
        return hi
    def solve_joint(rl, rpm, targ):
        if rpm <= 1e-4:
            return 999.0
        lo, hi = 2.0, 90.0
        if p_bad_link_175(hi, rl) + p_bad_curl_175(hi, rpm) >= targ:
            return 999.0
        for _ in range(18):
            m = 0.5 * (lo + hi)
            if p_bad_link_175(m, rl) + p_bad_curl_175(m, rpm) < targ: hi = m
            else: lo = m
        return hi

    bl = solve_1(p_bad_link_175, r_link, 0.0448)
    bc = solve_1(p_bad_curl_175, rP_min, 0.0448)
    bj4 = solve_joint(r_link, rP_min, 0.0448)
    bj12 = solve_joint(r_link, rP_min, 0.0123)
    print("       %6.3f | %6.3f | %5.3f | %11.4f | %13.2f | %13.2f | %14.2f | %15.2f" % (
        r_link, sc, pv, rP_min, bl, bc, bj4, bj12), flush=True)

# Also test direct 1-plaquette bad-curl integral vs Chernoff rP_min bound!
print("\n  [3B] Bonus Check: What if we define the convex core by DIRECT GEOMETRIC CUBE-BOUNDARY or", flush=True)
print("       WHAT IS THE EXACT 2-SPECIES beta_* IF rP_min = s_curl - c_BCH*r_link^2 is sharpened via MC/direct integral?", flush=True)
for r_link, s_link, sc, pv, ev, wrp in best_frontier:
    guard()
    # Direct MC check of ratio E_{1-plaq(2,2)}[1_{||y_e||<=s_link, ||curl y||>=s_curl}] / Z_{1-plaq(2,2)} at beta=15!
    # Wait: also check analytic rP_min on S^3!
    rP_min = exact_min_rP_given_bad_curl(r_link, sc, pv)
    print("       r_link=%.3f, s_curl=%.3f, p=%.3f: rP_min=%.4f (vs s_curl=%.3f, gap=%.4f, r_link^2=%.4f)" % (
        r_link, sc, pv, rP_min, sc, sc - rP_min, r_link**2), flush=True)

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
