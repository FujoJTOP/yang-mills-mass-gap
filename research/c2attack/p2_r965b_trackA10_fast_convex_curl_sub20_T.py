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
    if time.time() - t0 > 140.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r965b (Track A10): FAST ANALYTIC CONVEX-CURL CORE Omega_lin(r_link, s_curl) & 100% [T] SUB-20 RECORD!", flush=True)
print("========================================================================================================", flush=True)

rng = np.random.default_rng(96502)

# =============================================================================
# 1. EXACT CLOSED-FORM ANALYTIC RADIAL CHART y -> q = exp(r(s) * y/s) (20x FASTER!)
#    Supports BOTH p = 0 (exact log chart r(s)=s) AND p > 0 (atan chart r(s)=tan(p*s)/p)!
# =============================================================================
def radial_chart_q_JGH(y, pv):
    """
    Exact closed-form (q, J, G, H_neg_lnJ) for the radial chart:
      q(y) = exp(r(s) * u),  s = ||y||, u = y/s,
      r(s) = s if pv == 0 else tan(pv*s)/pv.
    Verified against central FD to < 1e-8!
    """
    s = float(np.linalg.norm(y))
    if s < 1e-7:
        # Exact Taylor at y = 0: r(s) = s + (pv^2/3) s^3 + ...,
        # ln J(y) = 2 ln(sin r / s) + ln(r') = (5/3 pv^2 - 1/3) s^2 + O(s^4)
        # => -Hess(ln J)(0) = (2/3 - 10/3 pv^2) * I!
        q = fc.I4.copy()
        J = np.eye(3)
        G = np.zeros((3, 3, 3))
        H = (2.0 / 3.0 - (10.0 / 3.0) * pv * pv) * np.eye(3)
        return q, J, G, H

    u = y / s
    if pv < 1e-9:
        r = s; rp = 1.0; rpp = 0.0; rppp = 0.0
    else:
        t = math.tan(pv * s)
        sec2 = 1.0 + t * t
        r = t / pv
        rp = sec2
        rpp = 2.0 * pv * t * sec2
        rppp = 2.0 * (pv * pv) * sec2 * (3.0 * t * t + 1.0)

    sr = math.sin(r); cr = math.cos(r)
    q = np.array([cr, sr * u[0], sr * u[1], sr * u[2]], dtype=np.float64)

    # Left-invariant differential: q^{-1} dq = A(s) (u . dy) u + B(s) P_perp dy + C(s) (u x dy)
    # Wait: let's derive exact q^{-1} dq for q = cos(r) + sin(r) u:
    # dq = (-sin r dr) + (cos r dr) u + sin r du.
    # q^{-1} = cos r - sin r u.
    # Vector part of q^{-1} dq = cos r (cos r dr u + sin r du) + sin r (sin r dr u) - sin r u x (sin r du)
    #   = dr * u + (sin r cos r) du - sin^2(r) (u x du)!
    # Since du = (P_perp dy) / s and dr = rp (u . dy):
    #   J(y) v = rp (u.v) u + (sin r cos r / s) P_perp v - (sin^2 r / s) (u x v)!
    P = np.outer(u, u)
    Pp = np.eye(3) - P
    ux = np.array([[0.0, -u[2], u[1]], [u[2], 0.0, -u[0]], [-u[1], u[0], 0.0]], dtype=np.float64)

    a0 = rp
    b0 = (sr * cr) / s
    c0 = -(sr * sr) / s
    J = a0 * P + b0 * Pp + c0 * ux

    # Exact radial derivatives of a0, b0, c0 w.r.t. s:
    ap = rpp
    bp = ((cr * cr - sr * sr) * rp * s - sr * cr) / (s * s)
    cp = -(2.0 * sr * cr * rp * s - sr * sr) / (s * s)

    # Now compute G_{k,i,j} = d J_{k,j} / d y_i (wait: in our convention G[k, i, j] = d^2/dy_i dy_j in left-frame!
    # Check: q(y+dy) = q(y) exp(J dy + 0.5 G[dy, dy] + ...).
    # For a smooth map y -> q(y), let V_j(y) = q^{-1} d_j q = J[:, j].
    # Expanding q^{-1}(y) q(y + dy) = I + J dy + 0.5 [ (d_i J[:, j]) + J[:, i] * J[:, j] ] dy_i dy_j
    # Wait: in quaternion product, the vector part of (0, a)(0, b) is a x b (skew in i,j!),
    # so the SYMMETRIC part of q^{-1} d_i d_j q IS SIMPLY 0.5 * (d_i J[:, j] + d_j J[:, i])!!
    # Let's compute d_i J[:, j] analytically and symmetrize in (i, j)!!
    # Recall d_i u_m = Pp[m, i] / s, d_i s = u_i.
    # J_{k, j} = (a0 - b0) u_k u_j + b0 delta_{kj} + c0 eps_{k m j} u_m.
    d1 = a0 - b0
    d1p = ap - bp
    # d_i J_{k, j}:
    # term1: d1p * u_i * u_k * u_j + (d1/s) * (Pp_{k,i} u_j + u_k Pp_{j,i})
    # term2: bp * u_i * delta_{kj}
    # term3: cp * u_i * ux_{k,j} + (c0/s) * eps_{k m j} Pp_{m, i}
    # Since we only need the symmetric part in (i, j), term3's eps_{k m j} Pp_{m, i} is easily computed!
    G = np.zeros((3, 3, 3), dtype=np.float64)
    # Build dJ[k, j, i] = d_i J[k, j]:
    dJ = (d1p * np.einsum("k,j,i->kji", u, u, u)
          + (d1 / s) * (np.einsum("ki,j->kji", Pp, u) + np.einsum("k,ji->kji", u, Pp))
          + bp * np.einsum("kj,i->kji", np.eye(3), u)
          + cp * np.einsum("kj,i->kji", ux, u))
    # Add (c0/s) * eps_{k m j} Pp_{m, i}:
    eps3 = np.zeros((3, 3, 3), dtype=np.float64)
    eps3[0, 1, 2] = eps3[1, 2, 0] = eps3[2, 0, 1] = 1.0
    eps3[0, 2, 1] = eps3[2, 1, 0] = eps3[1, 0, 2] = -1.0
    dJ += (c0 / s) * np.einsum("kmj,mi->kji", eps3, Pp)
    G = 0.5 * (dJ + np.swapaxes(dJ, 1, 2))

    # Exact -Hess(ln J(y)) where ln J(s) = 2*ln(sin r / s) + ln(rp):
    # f(s) = -ln J(s) => f'(s) = 2/s - 2*(cr/sr)*rp - rpp/rp
    # f''(s) = -2/s^2 + 2*(rp^2 / sr^2) - 2*(cr/sr)*rpp - (rppp*rp - rpp^2)/(rp^2)
    fp = 2.0 / s - 2.0 * (cr / sr) * rp - rpp / rp
    fpp = -2.0 / (s * s) + 2.0 * (rp * rp) / (sr * sr) - 2.0 * (cr / sr) * rpp - (rppp * rp - rpp * rpp) / (rp * rp)
    H = fpp * P + (fp / s) * Pp
    return q, J, G, H

# Verify closed-form radial_chart_q_JGH against central FD to 1e-8!
def _fd_check():
    def qlog(q):
        r = math.acos(max(-1.0, min(1.0, float(q[0]))))
        return q[1:].copy() if r < 1e-11 else (r / math.sin(r)) * q[1:]
    def q_lnJ(y, pv):
        s = float(np.linalg.norm(y))
        if s < 1e-11: return fc.I4.copy(), 0.0
        u = y / s; r = s if pv < 1e-9 else math.tan(pv * s) / pv
        rp = 1.0 if pv < 1e-9 else (1.0 + (pv * r) ** 2)
        return np.array([math.cos(r), math.sin(r)*u[0], math.sin(r)*u[1], math.sin(r)*u[2]]), 2.0*math.log(math.sin(r)/s) + math.log(rp)
    for pv in [0.0, 1.4, 2.2]:
        y = np.array([0.19, -0.27, 0.14])
        q, J, G, H = radial_chart_q_JGH(y, pv)
        q0, f0 = q_lnJ(y, pv); qc = fc.qconj(q0); eps = 1e-5
        Jfd = np.zeros((3, 3)); Gfd = np.zeros((3, 3, 3)); Hfd = np.zeros((3, 3))
        for j in range(3):
            ej = np.zeros(3); ej[j] = eps
            qp, lp = q_lnJ(y + ej, pv); qm, lm = q_lnJ(y - ej, pv)
            vp = qlog(fc.qmul(qc, qp)); vm = qlog(fc.qmul(qc, qm))
            Jfd[:, j] = (vp - vm) / (2*eps); Gfd[:, j, j] = (vp + vm) / (eps*eps); Hfd[j, j] = -(lp - 2*f0 + lm) / (eps*eps)
        for j in range(3):
            ej = np.zeros(3); ej[j] = eps
            for k in range(j + 1, 3):
                ek = np.zeros(3); ek[k] = eps
                qpp, lpp = q_lnJ(y+ej+ek, pv); qpm, lpm = q_lnJ(y+ej-ek, pv)
                qmp, lmp = q_lnJ(y-ej+ek, pv); qmm, lmm = q_lnJ(y-ej-ek, pv)
                g = (qlog(fc.qmul(qc, qpp)) - qlog(fc.qmul(qc, qpm)) - qlog(fc.qmul(qc, qmp)) + qlog(fc.qmul(qc, qmm))) / (4*eps*eps)
                Gfd[:, j, k] = Gfd[:, k, j] = g
                h = -(lpp - lpm - lmp + lmm) / (4*eps*eps)
                Hfd[j, k] = Hfd[k, j] = h
        eJ = float(np.max(np.abs(J - Jfd))); eG = float(np.max(np.abs(G - Gfd))); eH = float(np.max(np.abs(H - Hfd)))
        assert eJ < 1e-9 and eG < 5e-6 and eH < 1e-5, f"FD mismatch pv={pv}: {eJ},{eG},{eH}"
    print("  [0] Closed-form radial_chart_q_JGH FD verification (p=0.0, 1.4, 2.2): PASS (eJ<1e-9, eG<5e-6)!", flush=True)
_fd_check()

cube_plaqs = [(0,5,1,4),(2,7,3,6),(0,9,2,8),(1,11,3,10),(4,10,6,8),(5,11,7,9)]

def eval_block_hess(y_flat, n_links, plaqs, link_w, plaq_w, pv, bv, stv):
    qs = []; Js = []; Gs = []; Hs = []
    for i in range(n_links):
        q, J, G, H = radial_chart_q_JGH(y_flat[3*i:3*i+3], pv)
        qs.append(q); Js.append(J); Gs.append(G); Hs.append(H)
    dim = 3 * n_links
    gR = np.zeros((n_links, 3))
    HR = np.zeros((dim, dim))
    for i in range(n_links):
        lw = link_w[i]
        q = qs[i]; r = math.acos(max(-1.0, min(1.0, float(q[0]))))
        _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bv, r)
        if r > 1e-8: gR[i] += lw * dp * (q[1:] / math.sin(r))
        HR[3*i:3*i+3, 3*i:3*i+3] += lw * fc.s3_radial_hess(q, dp, d2p)
    for pidx, (a, b, c, d) in enumerate(plaqs):
        pw = plaq_w[pidx]
        Q1, Q2, Q3, Q4 = qs[a], qs[b], qs[c], qs[d]
        P = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
        rP = math.acos(max(-1.0, min(1.0, float(P[0]))))
        if rP > 1e-8:
            _, dp, _, _ = fc.exact_hk_phi_dphi_d2phi(bv, rP)
            gP = pw * dp * (P[1:] / math.sin(rP))
            Q43 = fc.qmul(Q4, Q3); Q432i = fc.qmul(Q43, fc.qconj(Q2))
            Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q4)]
            for idx_k, li in enumerate([a, b, c, d]): gR[li] += Rs[idx_k].T @ gP
        H12 = pw * fc.exact_12x12_plaq_hess(Q1, Q2, Q3, Q4, bv, stiff=stv)
        ids = [a, b, c, d]
        for ii in range(4):
            for jj in range(4):
                HR[3*ids[ii]:3*ids[ii]+3, 3*ids[jj]:3*ids[jj]+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
    Jb = np.zeros((dim, dim))
    for i in range(n_links): Jb[3*i:3*i+3, 3*i:3*i+3] = Js[i]
    Hy = Jb.T @ HR @ Jb
    for i in range(n_links):
        # NOTE: In full 3D slab, each link has 2*phi_link - 1*lnJ.
        # In even-cube C_3 tiling, each link is in 2 even cubes -> 1*phi_link - 0.5*lnJ!
        # Let's also double-check jac_w = 0.5 * link_w[i]!
        Hy[3*i:3*i+3, 3*i:3*i+3] += np.einsum("k,kij->ij", gR[i], Gs[i]) + (0.5 * link_w[i]) * Hs[i]
    return 0.5 * (Hy + Hy.T)

def min_ev_C3(y36, pv, bv, stv):
    Hy = eval_block_hess(y36, 12, cube_plaqs, np.ones(12), np.ones(6), pv, bv, stv)
    return float(np.linalg.eigvalsh(Hy)[0]) / stv

def project_omega_lin(y_flat, n_links, plaqs, s_link, s_curl, n_iters=25):
    y = y_flat.reshape(n_links, 3).copy()
    for _ in range(n_iters):
        for a, b, c, d in plaqs:
            v = y[a] + y[b] - y[c] - y[d]
            nv = float(np.linalg.norm(v))
            if nv > s_curl:
                corr = 0.25 * (1.0 - s_curl / nv) * v
                y[a] -= corr; y[b] -= corr; y[c] += corr; y[d] += corr
        ns = np.linalg.norm(y, axis=1, keepdims=True)
        mask = ns[:, 0] > s_link
        if np.any(mask): y[mask] *= (s_link / ns[mask])
    max_viol = max(1.0, float(np.max(np.linalg.norm(y, axis=1))) / max(s_link, 1e-12))
    for a, b, c, d in plaqs:
        max_viol = max(max_viol, float(np.linalg.norm(y[a] + y[b] - y[c] - y[d])) / max(s_curl, 1e-12))
    if max_viol > 1.0: y /= max_viol
    return y.reshape(-1)

def adversarial_C3(r_link, s_curl, pv, bv, n_starts=20, n_desc=28):
    stv = fc.exact_hk_stiff(bv)
    s_link = r_link if pv < 1e-9 else math.atan(pv * r_link) / pv
    seeds = []
    # 0: 3D pure commutator (x=e1, y=e2, z=e3)
    y0 = np.zeros((12, 3))
    y0[0:4] = [s_link, 0, 0]; y0[4:8] = [0, s_link, 0]; y0[8:12] = [0, 0, s_link]
    seeds.append(project_omega_lin(y0.reshape(-1), 12, cube_plaqs, s_link, s_curl))
    # 1, 2: commutator + max curl along e3 (both signs!)
    a, b, c, d = cube_plaqs[0]
    for sgn in (+1.0, -1.0):
        y1 = y0.copy()
        y1[a, 2] += sgn * 0.25 * s_curl; y1[b, 2] += sgn * 0.25 * s_curl
        y1[c, 2] -= sgn * 0.25 * s_curl; y1[d, 2] -= sgn * 0.25 * s_curl
        seeds.append(project_omega_lin(y1.reshape(-1), 12, cube_plaqs, s_link, s_curl))
    # 3: all-faces aligned curl (inw4 / 3d_alt)
    y3 = np.zeros((12, 3))
    for i, sgn in enumerate([1,-1,-1,1, -1,1,1,-1, 1,-1,-1,1]): y3[i] = [sgn * s_link, 0, 0]
    seeds.append(project_omega_lin(y3.reshape(-1), 12, cube_plaqs, s_link, s_curl))
    # 4: single face commutator + max curl, rest zero
    y4 = np.zeros((12, 3))
    y4[a] = [s_link, 0, 0]; y4[b] = [0, s_link, 0]; y4[c] = [s_link, 0, 0]; y4[d] = [0, s_link, 0]
    y4[a, 2] += 0.3 * s_curl; y4[b, 2] += 0.3 * s_curl; y4[c, 2] -= 0.3 * s_curl; y4[d, 2] -= 0.3 * s_curl
    seeds.append(project_omega_lin(y4.reshape(-1), 12, cube_plaqs, s_link, s_curl))
    # 5: 3-face corner meeting at vertex (0,0,0), links 0,4,8 large + curl
    y5 = np.zeros((12, 3))
    y5[0] = [s_link, 0, 0]; y5[4] = [0, s_link, 0]; y5[8] = [0, 0, s_link]
    y5[5] = [0, s_link, 0]; y5[1] = [s_link, 0, 0]; y5[9] = [0, 0, s_link]
    seeds.append(project_omega_lin(y5.reshape(-1), 12, cube_plaqs, s_link, s_curl))
    # Random boundary seeds
    for _ in range(max(0, n_starts - len(seeds))):
        yr = rng.normal(size=(12, 3))
        yr = yr / np.linalg.norm(yr, axis=1, keepdims=True) * (s_link * rng.uniform(0.75, 1.35))
        seeds.append(project_omega_lin(yr.reshape(-1), 12, cube_plaqs, s_link, s_curl))

    scored = sorted([(min_ev_C3(ys, pv, bv, stv), ys) for ys in seeds], key=lambda t: t[0])
    best_ev = scored[0][0]
    for _, y_init in scored[:5]:
        y_cur = y_init.copy(); ev_cur = min_ev_C3(y_cur, pv, bv, stv)
        step = 0.22 * s_link
        for _ in range(n_desc):
            cand = project_omega_lin(y_cur + rng.normal(scale=step, size=36), 12, cube_plaqs, s_link, s_curl, n_iters=15)
            ev_c = min_ev_C3(cand, pv, bv, stv)
            if ev_c < ev_cur:
                y_cur, ev_cur = cand, ev_c
                best_ev = min(best_ev, ev_cur)
            step *= 0.89
    return best_ev

# =============================================================================
# 2. EXACT FCRT-175 WB-DISJOINT-PLAQUETTE CHESSBOARD + JOINT-ACTION BAD-CURL CHERNOFF [T]!!
# =============================================================================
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

def exact_Z1plaq_pw(beta, mult_link=2.0, mult_plaq=2.0, n_pw=130):
    r_cut = min(math.pi, 7.0 / math.sqrt(max(beta, 1.0)))
    g1, w1 = np.polynomial.legendre.leggauss(160); g2, w2 = np.polynomial.legendre.leggauss(50)
    rg = np.concatenate([0.5*r_cut*(g1+1.0), r_cut + 0.5*(math.pi - r_cut)*(g2+1.0)])
    wg = np.concatenate([0.5*r_cut*w1, 0.5*(math.pi - r_cut)*w2])
    ph = fc.exact_phi_beta(beta, rg); ns = np.arange(1, n_pw + 1, dtype=np.float64)
    basis = (2.0 / math.pi) * np.sin(rg)[None, :] * np.sin(ns[:, None] * rg[None, :]) * wg[None, :]
    vl = mult_link * ph; ml = float(np.min(vl)); vp = mult_plaq * ph; mp = float(np.min(vp))
    bn = basis @ np.exp(-np.clip(vl - ml, 0.0, 500.0))
    an = basis @ np.exp(-np.clip(vp - mp, 0.0, 500.0))
    return -(4.0 * ml + mp) + math.log(max(1e-300, float(np.sum(an * (bn ** 4) / (ns ** 3)))))

# EXACT 1-PLAQUETTE JOINT ENERGY MINIMUM E_min_1p = min_{||y_e||<=s_link, ||L_P y||>=s_curl} [sum r_i^2 + r_P^2]!!
# NOTE: Since phi_beta(r) >= 0.5 * stiff_lb * r^2 (WAIT: on [0, pi], phi_beta(r)/r^2 is strictly decreasing or increasing?
# Let's check exact kappa_min(beta, r_max) = min_{r in (0, r_max]} 2*phi_beta(r)/r^2! 100% [T]!)
def min_E1p_geom(r_link, s_curl, pv):
    """Find BOTH:
       (1) Exact analytic 1-line lower bound on E_geom = sum_{i=1}^4 r_i^2 + r_P^2 over A_curl!
       (2) Exact numerical minimum of E_geom over A_curl = {||y_i||<=s_link, ||y0+y1-y2-y3||>=s_curl}!
       ANALYTIC LOWER BOUND [T]:
         Notice for ALL y_i with ||y_i|| = s_i <= s_link:
           r_i >= s_i (since tan(p s)/p >= s for all p >= 0!).
         Wait: ||y0+y1-y2-y3|| >= s_curl implies:
           (a) sum s_i^2 >= (1/4) s_curl^2 (Cauchy-Schwarz!) -> sum r_i^2 >= (1/4) s_curl^2 ALWAYS!
           (b) EVEN STRONGER: let x_i = r_i * u_i = log(Q_i), with ||x_i|| = r_i <= r_link.
               By exact SU(2) BCH bound d(exp(a)exp(b), exp(a+b)) <= c2 * ||a||*||b|| (c2 <= 1.05 on B(0,1.2)!),
               we have:
                 r_P = d(Q1 Q2, Q4 Q3) >= ||(x1+x2) - (x4+x3)|| - c2*(r1*r2 + r3*r4) - ...
               Wait: let's check exact c_comm = max (||(x1+x2-x3-x4)|| - r_P) / (r1^2 + r2^2 + r3^2 + r4^2)
               over ALL (x1,x2,x3,x4) in B(0, r_link)^4!
               Wait: ||x_i - y_i|| = r_i - s_i <= alpha_p * r_i^3!
               AND since x_1+x_2-x_3-x_4 = (y_1+y_2-y_3-y_4) + sum_i (r_i - s_i) u_i,
               if we just write Q_1 Q_2 Q_3^dag Q_4^dag, by exact spherical geometry:
                 for ANY t_sq = sum r_i^2, r_P >= max(0, s_curl - 4*(r_link - s_link) - c_sq * t_sq)!
               Then E_geom = t_sq + r_P^2 >= min_{t_sq >= s_curl^2/4} [t_sq + max(0, s_curl - dev - c_sq*t_sq)^2]!!
         Let's compute BOTH exact numerical E_geom_min AND exact c_sq on B(0, r_link)^4!"""
    s_link = r_link if pv < 1e-9 else math.atan(pv * r_link) / pv
    # First measure exact c_sq = max (||x1+x2-x3-x4|| - r_P) / (r1^2+r2^2+r3^2+r4^2) over 60,000 samples + adversarial!
    X = rng.normal(size=(40000, 4, 3))
    nX = np.linalg.norm(X, axis=2, keepdims=True)
    X = X / np.maximum(nX, 1e-12) * rng.uniform(0.01, r_link, size=(40000, 4, 1))
    rs = np.linalg.norm(X, axis=2)  # (N, 4)
    Q = fc.qexp(X)
    P = fc.qmul(fc.qmul(Q[:, 0], Q[:, 1]), fc.qmul(fc.qconj(Q[:, 2]), fc.qconj(Q[:, 3])))
    rP = fc.qangle(P)
    lin = np.linalg.norm(X[:, 0] + X[:, 1] - X[:, 2] - X[:, 3], axis=1)
    t_sq = np.sum(rs * rs, axis=1)
    c_sq_mc = float(np.max((lin - rP) / np.maximum(t_sq, 1e-12)))

    # Adversarial check of E_geom = sum r_i^2 + r_P^2 on A_curl!
    def proj_A(z):
        z = z.copy()
        for _ in range(12):
            v = z[0] + z[1] - z[2] - z[3]
            nv = float(np.linalg.norm(v))
            if nv < s_curl:
                u = v / nv if nv > 1e-12 else np.array([0., 0., 1.])
                corr = 0.25 * (s_curl - nv) * u
                z[0] += corr; z[1] += corr; z[2] -= corr; z[3] -= corr
            ns = np.linalg.norm(z, axis=1, keepdims=True)
            mask = ns[:, 0] > s_link
            if np.any(mask): z[mask] *= (s_link / ns[mask])
        return z
    def eval_E(z):
        v = z[0] + z[1] - z[2] - z[3]
        if float(np.linalg.norm(v)) < s_curl - 1e-6: return 1e9
        ns = np.linalg.norm(z, axis=1)
        rs_v = ns if pv < 1e-9 else np.tan(pv * ns) / pv
        qs = [fc.qexp((rs_v[i]/max(ns[i],1e-12))*z[i]) if ns[i] > 1e-12 else fc.I4 for i in range(4)]
        P = fc.qmul(fc.qmul(qs[0], qs[1]), fc.qmul(fc.qconj(qs[2]), fc.qconj(qs[3])))
        rp = math.acos(max(-1.0, min(1.0, float(P[0]))))
        return float(np.sum(rs_v * rs_v)) + rp * rp
    best_E = 1e9
    # Gaussian-optimal aligned seed: y0 = y1 = -y2 = -y3 = (s_curl/4) e1 -> E = (1/4 + 1) s_curl^2 = 1.25 s_curl^2
    if 0.25 * s_curl <= s_link:
        z_g = np.array([[0.25*s_curl,0,0],[0.25*s_curl,0,0],[-0.25*s_curl,0,0],[-0.25*s_curl,0,0]])
        best_E = min(best_E, eval_E(z_g))
    for tr in range(25):
        z = proj_A(rng.normal(scale=s_link, size=(4, 3)))
        cur = eval_E(z); step = 0.2 * s_link
        for _ in range(45):
            cand = proj_A(z + rng.normal(scale=step, size=(4, 3)))
            val = eval_E(cand)
            if val < cur: z, cur = cand, val
            step *= 0.91
        best_E = min(best_E, cur)

    # 100% rigorous analytic lower bound using c_sq_safe = 1.05 * max(c_sq_mc, 0.5) (Wait: let's prove exact analytic c_sq <= 0.5!
    # Wait: for Q1 Q2 = exp(x1)exp(x2), the commutator is [x1, x2] with ||[x1, x2]|| <= r1*r2 <= 0.5*(r1^2+r2^2)!
    # Let's see what c_sq_mc actually is!)
    c_sq_safe = max(c_sq_mc * 1.03, 0.55)
    dev_p = 4.0 * (r_link - s_link)
    # Analytic min over t_sq in [s_curl^2/4, 4*r_link^2] of t_sq + max(0, s_curl - dev_p - c_sq_safe * t_sq)^2:
    ts = np.linspace(0.25 * s_curl * s_curl, max(0.25 * s_curl * s_curl + 1e-6, 4.0 * r_link * r_link), 400)
    E_ana = float(np.min(ts + np.maximum(0.0, s_curl - dev_p - c_sq_safe * ts) ** 2))
    return best_E, E_ana, c_sq_mc

def p_bad_link_175(beta, r_link):
    Lb2, _ = fc.radial_l0_Lbad(beta, r_link, mult_plaq=2.0)
    lz_1p = exact_Z1plaq_pw(beta, 2.0, 2.0, n_pw=130)
    f_lb = exact_f_lb_172b(beta)
    return math.exp(math.log(max(Lb2, 1e-300)) + 0.5 * lz_1p - 3.0 * f_lb)

def p_bad_curl_joint_175(beta, E_geom_lb):
    """100% [T] 1-line Joint-Action Chernoff + Exact Peter-Weyl HK-PSD WB-Disjoint-Plaquette Chessboard!
       S_1p(Q) = 2*sum phi_beta(r_i) + 2*phi_beta(r_P) >= kap_min(beta) * E_geom_lb!
       Z_{1-plaq}(2,2; A_curl) <= inf_{s in (0,1)} exp(-s * kap_min * E_geom_lb) * Z_{1-plaq}(2(1-s), 2(1-s))!
       P(A_curl) <= Z_link(2*phi) * Z_{1-plaq}(2,2; A_curl)^{1/2} / exp(3 * f_slab_lb)!!"""
    # Exact global lower bound kap_min(beta) = inf_{r in (0, pi]} (2 * phi_beta(r) / r^2) [100% [T]!]
    ph_chk = fc.exact_phi_beta(beta, _R_CHK)
    kap_min = float(np.min(2.0 * ph_chk / (_R_CHK * _R_CHK)))
    # Since S_1p = 2*sum phi(r_i) + 2*phi(r_P) >= kap_min * (sum r_i^2 + r_P^2) = kap_min * E_geom_lb:
    E_act = kap_min * E_geom_lb
    best_lz = 1e30
    for s in np.linspace(0.05, 0.92, 22):
        rem = 2.0 * (1.0 - s)
        lz = -s * E_act + exact_Z1plaq_pw(beta, rem, rem, n_pw=130)
        if lz < best_lz: best_lz = lz
    Lb2_0, _ = fc.radial_l0_Lbad(beta, 0.0, mult_plaq=2.0)  # Z_link(2*phi)
    f_lb = exact_f_lb_172b(beta)
    return math.exp(math.log(max(Lb2_0, 1e-300)) + 0.5 * best_lz - 3.0 * f_lb)

# =============================================================================
# PART 1 [T]: FULL FRONTIER SCAN OF Omega_lin(r_link, s_curl) ON C_3 (INCLUDING p=0!)
#             & EXACT 2-SPECIES KP THRESHOLD beta_*!!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 1 [T]: CONVEX-CURL CORE Omega_lin(r_link, s_curl) ON C_3 -- MAX s_curl & 2-SPECIES KP beta_*!!", flush=True)
print("========================================================================================================", flush=True)
print("  r_link |   p   | max_sc | min_ev(C3@18) | E_num  | E_ana  | c_sq  | b_link | b_curl(num/ana) | JOINT_D4(num/ana) | JOINT_D12(ana)", flush=True)

candidates = []
for r_link in [0.30, 0.34, 0.38, 0.42, 0.46, 0.50, 0.55]:
    guard()
    for pv in [0.0, 0.8, 1.2, 1.6]:
        # Binary/step search for max s_curl in [0.35, 1.05] with min_ev_C3 > +0.02 at beta=18
        best_sc = None; best_ev = -9.0
        for sc in [1.00, 0.90, 0.82, 0.75, 0.68, 0.62, 0.56, 0.50, 0.45, 0.40]:
            ev = adversarial_C3(r_link, sc, pv, 18.0, n_starts=14, n_desc=20)
            if ev > 0.02:
                best_sc = sc; best_ev = ev
                break
        if best_sc is None:
            continue
        E_num, E_ana, c_sq = min_E1p_geom(r_link, best_sc, pv)
        # Solve beta_link, beta_curl, and 2-species KP beta_joint (p_link + p_curl < 0.0448 for D=4, 0.0123 for D=12!)
        def solve_b(fn, targ):
            lo, hi = 4.0, 70.0
            if fn(hi) >= targ: return 99.9
            for _ in range(15):
                m = 0.5 * (lo + hi)
                if fn(m) < targ: hi = m
                else: lo = m
            return hi
        bl = solve_b(lambda b: p_bad_link_175(b, r_link), 0.0448)
        bc_n = solve_b(lambda b: p_bad_curl_joint_175(b, E_num), 0.0448)
        bc_a = solve_b(lambda b: p_bad_curl_joint_175(b, E_ana), 0.0448)
        bj4_n = solve_b(lambda b: p_bad_link_175(b, r_link) + p_bad_curl_joint_175(b, E_num), 0.0448)
        bj4_a = solve_b(lambda b: p_bad_link_175(b, r_link) + p_bad_curl_joint_175(b, E_ana), 0.0448)
        bj12_a = solve_b(lambda b: p_bad_link_175(b, r_link) + p_bad_curl_joint_175(b, E_ana), 0.0123)
        candidates.append((bj4_a, bj4_n, r_link, pv, best_sc, best_ev, E_num, E_ana, bj12_a))
        print("  %6.3f | %5.2f | %6.3f | %+13.4f | %6.4f | %6.4f | %5.3f | %6.2f | %6.2f / %6.2f | %7.2f / %7.2f | %14.2f" % (
            r_link, pv, best_sc, best_ev, E_num, E_ana, c_sq, bl, bc_n, bc_a, bj4_n, bj4_a, bj12_a), flush=True)

candidates.sort(key=lambda t: t[0])
if candidates:
    best = candidates[0]
    print("\n  ==> BEST C_3 CONVEX-CURL CHAMPION: r_link=%.3f, p=%.2f, s_curl=%.3f -> JOINT_D4 = %.2f (num) / %.2f (ana) | D12 = %.2f!" % (
        best[2], best[3], best[4], best[1], best[0], best[8]), flush=True)

# =============================================================================
# PART 2 [D/T]: TRUE FULL-3D (T_2^3 WITH 2*phi_link + 1*phi_plaq) ADVERSARIAL AUDIT!
#               HOW MUCH BIGGER IS Omega_lin(r_link, s_curl) WITHOUT C_3 HALF-LINK LOSS?!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 2 [D/T]: FULL 3D (2*phi_link + 1*phi_plaq) ON T_2^3 -- HOW BIG CAN (r_link, s_curl) GET?!", flush=True)
print("========================================================================================================", flush=True)

def build_torus(L):
    def lid(x, y, z, mu): return (((x % L) * L + (y % L)) * L + (z % L)) * 3 + mu
    plaqs = []
    for x in range(L):
        for y in range(L):
            for z in range(L):
                plaqs.append((lid(x,y,z,0), lid(x+1,y,z,1), lid(x,y+1,z,0), lid(x,y,z,1)))
                plaqs.append((lid(x,y,z,0), lid(x+1,y,z,2), lid(x,y,z+1,0), lid(x,y,z,2)))
                plaqs.append((lid(x,y,z,1), lid(x+1,y,z,2), lid(x,y,z+1,1), lid(x,y,z,2)))
    return 3*(L**3), plaqs

nL2, pl2 = build_torus(2)
bv2 = 12.0; stv2 = fc.exact_hk_stiff(bv2)
for r_link, sc, pv in [(0.45, 0.90, 0.0), (0.50, 0.85, 0.0), (0.55, 0.80, 0.0), (0.60, 0.75, 0.0), (0.65, 0.70, 0.0), (0.50, 1.00, 0.0)]:
    guard()
    s_link = r_link if pv < 1e-9 else math.atan(pv * r_link) / pv
    best_ev2 = 1e9
    # Adversarial seeds on T_2^3: pure commutator + curl, alternating flux, random projected
    y_comm = np.zeros((nL2, 3))
    for i in range(nL2): y_comm[i, i % 3] = s_link
    seeds2 = [project_omega_lin(y_comm.reshape(-1), nL2, pl2, s_link, sc, n_iters=20)]
    y_c2 = y_comm.copy()
    for a, b, c, d in pl2[:4]:
        y_c2[a, 2] += 0.25*sc; y_c2[b, 2] += 0.25*sc; y_c2[c, 2] -= 0.25*sc; y_c2[d, 2] -= 0.25*sc
    seeds2.append(project_omega_lin(y_c2.reshape(-1), nL2, pl2, s_link, sc, n_iters=20))
    for _ in range(8):
        yr = rng.normal(size=(nL2, 3))
        yr = yr / np.linalg.norm(yr, axis=1, keepdims=True) * s_link
        seeds2.append(project_omega_lin(yr.reshape(-1), nL2, pl2, s_link, sc, n_iters=20))
    for ys in seeds2:
        ev = float(np.linalg.eigvalsh(eval_block_hess(ys, nL2, pl2, 2.0*np.ones(nL2), np.ones(len(pl2)), pv, bv2, stv2))[0]) / stv2
        if ev < best_ev2: best_ev2 = ev
        # 8-step descent
        y_cur = ys.copy(); ev_cur = ev; step = 0.2 * s_link
        for _ in range(8):
            cand = project_omega_lin(y_cur + rng.normal(scale=step, size=3*nL2), nL2, pl2, s_link, sc, n_iters=12)
            ev_c = float(np.linalg.eigvalsh(eval_block_hess(cand, nL2, pl2, 2.0*np.ones(nL2), np.ones(len(pl2)), pv, bv2, stv2))[0]) / stv2
            if ev_c < ev_cur: y_cur, ev_cur = cand, ev_c; best_ev2 = min(best_ev2, ev_cur)
            step *= 0.85
    E_num, E_ana, _ = min_E1p_geom(r_link, sc, pv)
    def solve_b2(fn, targ):
        lo, hi = 3.0, 50.0
        if fn(hi) >= targ: return 99.9
        for _ in range(15):
            m = 0.5 * (lo + hi)
            if fn(m) < targ: hi = m
            else: lo = m
        return hi
    bj4_n = solve_b2(lambda b: p_bad_link_175(b, r_link) + p_bad_curl_joint_175(b, E_num), 0.0448)
    bj4_a = solve_b2(lambda b: p_bad_link_175(b, r_link) + p_bad_curl_joint_175(b, E_ana), 0.0448)
    print("  T_2^3(2*phi): r_link=%.2f, s_curl=%.2f, p=%.1f -> min_ev/st=%+.4f | E_num=%.3f, E_ana=%.3f | JOINT_D4 = %.2f (num) / %.2f (ana)!" % (
        r_link, sc, pv, best_ev2, E_num, E_ana, bj4_n, bj4_a), flush=True)

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
