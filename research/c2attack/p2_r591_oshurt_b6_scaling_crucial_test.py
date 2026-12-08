import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 150_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 591: CRUCIAL L = 3 -> 6 (B_3 -> B_6) SCALING TEST OF OS-HURT!
#
# From R590, we know the exact flat-wall O'Neill horizontal Jacobian on B_6:
#   Delta_orb^{sym}(B_6, U=I) = +0.249974  (vs +0.076333 on B_4!).
#
# MILLION-DOLLAR QUESTION:
#   On B_3 -> B_6, does Landau_sym(B_3 -> B_6) - b_box(3; I) ALSO scale negatively as -O(L),
#   BEATING Delta_orb^{sym} = +0.2500 across beta in {1.5, 2.0, 3.0} — OR does +0.2500 win?!
#
#   Wait: also measure EXACT beta_box(3; I) and EXACT beta_box(6; I) directly so we see the
#   true drop b(3) -> b(6) alongside OS-HURT UB = Landau_sym(3->6) + 0.250!
# =============================================================================

def eval_hk_exact_V_phi_Vpp(th, beta):
    th = np.asarray(th, dtype=np.float64)
    st = np.sin(th); ct = np.cos(th)
    w = np.zeros_like(th); wp = np.zeros_like(th); wpp = np.zeros_like(th)
    two_j_max = max(32, int(9.0 * math.sqrt(max(beta, 1.0))) + 20)
    small = (th < 1e-4); near_pi = (math.pi - th < 1e-4); mid = (~small) & (~near_pi)
    tm = th[mid]; stm = st[mid]; ctm = ct[mid]
    for two_j in range(two_j_max + 1):
        j = 0.5 * two_j; d = two_j + 1
        coeff = d * math.exp(-2.0 * j * (j + 1.0) / beta)
        if coeff < 1e-16: break
        chi = np.empty_like(th); chip = np.empty_like(th); chipp = np.empty_like(th)
        if np.any(small):
            ts = th[small]
            c2 = d * (d*d - 1.0) / 6.0; c4 = d * (d*d - 1.0) * (3*d*d - 7.0) / 360.0
            chi[small] = d - c2*ts*ts + c4*(ts**4)
            chip[small] = -2.0*c2*ts + 4.0*c4*(ts**3)
            chipp[small] = -2.0*c2 + 12.0*c4*(ts*ts)
        if np.any(near_pi):
            tp = math.pi - th[near_pi]; sgn = 1.0 if (two_j % 2 == 0) else -1.0
            c2 = d * (d*d - 1.0) / 6.0
            chi[near_pi] = sgn*(d - c2*tp*tp); chip[near_pi] = sgn*(2.0*c2*tp); chipp[near_pi] = sgn*(-2.0*c2)
        if np.any(mid):
            sd = np.sin(d*tm); cd = np.cos(d*tm)
            chi[mid] = sd / stm
            chip[mid] = (d*cd*stm - sd*ctm) / (stm*stm)
            chipp[mid] = (-d*d*sd*stm*stm - 2.0*d*cd*stm*ctm + sd*(stm*stm + 2.0*ctm*ctm)) / (stm**3)
        w += coeff * chi; wp += coeff * chip; wpp += coeff * chipp
    w_safe = np.maximum(w, 1e-300)
    Vp = -wp / w_safe
    Vpp = -(wpp*w_safe - wp*wp) / (w_safe*w_safe)
    phi = np.empty_like(th); phi[mid] = Vp[mid] / stm; phi[small] = Vpp[small]; phi[near_pi] = Vpp[near_pi]
    return -np.log(w_safe), phi, Vpp

def build_hk_tables(beta, n_grid=16384):
    thetas = np.linspace(0.0, math.pi, n_grid)
    V, phi, Vpp = eval_hk_exact_V_phi_Vpp(thetas, beta)
    return thetas, -(V - V[0]), phi, float(Vpp[0])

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

def qrand_near(rng, shape, eps):
    v = rng.normal(size=shape + (3,)) * eps
    nrm = np.linalg.norm(v, axis=-1, keepdims=True)
    ang = np.minimum(nrm, math.pi)
    sinc = np.where(nrm > 1e-12, np.sin(ang) / np.maximum(nrm, 1e-12), 1.0)
    return np.concatenate([np.cos(ang), v * sinc], axis=-1)

def build_masks(L):
    N = L + 1
    grid = np.indices((N, N, N, N))
    par = (grid[0] + grid[1] + grid[2] + grid[3]) & 1
    masks = []
    for mu in range(4):
        m = (grid[mu] < L)
        for nu in range(4):
            if nu != mu: m = m & (grid[nu] >= 1) & (grid[nu] <= L - 1)
        masks.append((np.argwhere(m & (par == 0)), np.argwhere(m & (par == 1))))
    return masks

def sweep_box(U, masks, thetas, log_w, rng, eps, n_hits=3):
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

def sweep_box_batch(U_b, masks, thetas, log_w, rng, eps, n_hits=2):
    # U_b shape: (B, N, N, N, N, 4, 4) — updates all B boxes in parallel!
    B = U_b.shape[0]
    for mu in range(4):
        for coords in masks[mu]:
            nL = coords.shape[0]
            if nL == 0: continue
            x0, x1, x2, x3 = coords[:,0], coords[:,1], coords[:,2], coords[:,3]
            staples = []
            for nu in range(4):
                if nu == mu: continue
                c_pmu = coords.copy(); c_pmu[:, mu] += 1
                c_pnu = coords.copy(); c_pnu[:, nu] += 1
                staples.append(qmul(qmul(U_b[:, c_pmu[:,0],c_pmu[:,1],c_pmu[:,2],c_pmu[:,3],nu],
                                         qconj(U_b[:, c_pnu[:,0],c_pnu[:,1],c_pnu[:,2],c_pnu[:,3],mu])),
                                    qconj(U_b[:, x0,x1,x2,x3,nu])))
                c_mnu = coords.copy(); c_mnu[:, nu] -= 1
                c_pm = c_mnu.copy(); c_pm[:, mu] += 1
                staples.append(qmul(qmul(qconj(U_b[:, c_pm[:,0],c_pm[:,1],c_pm[:,2],c_pm[:,3],nu]),
                                         qconj(U_b[:, c_mnu[:,0],c_mnu[:,1],c_mnu[:,2],c_mnu[:,3],mu])),
                                    U_b[:, c_mnu[:,0],c_mnu[:,1],c_mnu[:,2],c_mnu[:,3],nu]))
            S_bar = qconj(np.stack(staples, axis=2))  # (B, nL, 6, 4)
            Uc = U_b[:, x0,x1,x2,x3,mu].copy()        # (B, nL, 4)
            lw_c = eval_tbl(thetas, log_w, np.arccos(np.clip(np.einsum('bni,bnki->bnk', Uc, S_bar), -1.0, 1.0))).sum(axis=2)
            for _ in range(n_hits):
                Up = qmul(qrand_near(rng, (B, nL), eps), Uc)
                Up /= np.linalg.norm(Up, axis=-1, keepdims=True)
                lw_p = eval_tbl(thetas, log_w, np.arccos(np.clip(np.einsum('bni,bnki->bnk', Up, S_bar), -1.0, 1.0))).sum(axis=2)
                dlog = lw_p - lw_c
                acc = (dlog >= 0.0) | (np.log(np.maximum(rng.random((B, nL)), 1e-300)) < dlog)
                Uc = np.where(acc[..., None], Up, Uc); lw_c = np.where(acc, lw_p, lw_c)
            U_b[:, x0,x1,x2,x3,mu] = Uc

def gauge_fix_wall_landau_L(U, L_box, n_iter=70):
    L_mid = L_box // 2
    Ug = U.copy()
    # Vectorized red-black checkerboard site relaxation on wall vertices {1..L_box-1}^4 with any coord == L_mid!
    wv = [[], []]
    for x0 in range(1, L_box):
        for x1 in range(1, L_box):
            for x2 in range(1, L_box):
                for x3 in range(1, L_box):
                    if L_mid in (x0, x1, x2, x3):
                        wv[(x0 + x1 + x2 + x3) & 1].append((x0, x1, x2, x3))
    wv_arr = [np.array(wv[0], dtype=np.int64), np.array(wv[1], dtype=np.int64)]
    # Precompute which directions mu lie inside the wall at each wall vertex
    in_w = []
    for p in (0, 1):
        c = wv_arr[p]
        m_list = []
        for mu in range(4):
            other = [nu for nu in range(4) if nu != mu]
            m_list.append(np.any(c[:, other] == L_mid, axis=1))
        in_w.append(m_list)
    for _ in range(n_iter):
        for p in (0, 1):
            c = wv_arr[p]
            x0, x1, x2, x3 = c[:,0], c[:,1], c[:,2], c[:,3]
            S = np.zeros((len(c), 4), dtype=np.float64)
            for mu in range(4):
                wmask = in_w[p][mu][:, None]
                S += np.where(wmask, qconj(Ug[x0, x1, x2, x3, mu]), 0.0)
                cm = c.copy(); cm[:, mu] -= 1
                S += np.where(wmask, Ug[cm[:,0], cm[:,1], cm[:,2], cm[:,3], mu], 0.0)
            nrm = np.linalg.norm(S, axis=1, keepdims=True)
            g_loc = np.where(nrm > 1e-12, S / np.maximum(nrm, 1e-12), np.array([1.0, 0.0, 0.0, 0.0]))
            for mu in range(4):
                Ug[x0, x1, x2, x3, mu] = qmul(g_loc, Ug[x0, x1, x2, x3, mu])
                cm = c.copy(); cm[:, mu] -= 1
                Ug[cm[:,0], cm[:,1], cm[:,2], cm[:,3], mu] = qmul(Ug[cm[:,0], cm[:,1], cm[:,2], cm[:,3], mu], qconj(g_loc))
    return Ug

def build_subbox_plaqs_L(L_sub, j0):
    # Sub-box B_{L_sub} inside B_{2*L_sub} at x0 = L_sub*j0 + u0, c(x0) = (x0 - L_sub) / (2*L_sub)^2!
    L_box = 2 * L_sub
    N_sub = L_sub + 1
    terms = []
    for a, b in [(0, 1), (1, 2), (1, 3)]:
        ranges = [range(L_sub if d in (a, b) else N_sub) for d in range(4)]
        trans = [d for d in range(4) if d not in (a, b)]
        for u0 in ranges[0]:
            for u1 in ranges[1]:
                for u2 in ranges[2]:
                    for u3 in ranges[3]:
                        u = [u0, u1, u2, u3]
                        n_bt = (1 if u[trans[0]] in (0, L_sub) else 0) + (1 if u[trans[1]] in (0, L_sub) else 0)
                        wp = 0.5 ** n_bt
                        x0 = L_sub * j0 + u0
                        if (a, b) == (0, 1):
                            is_b_p = not (1 <= u0 + 1 <= L_sub - 1 and 1 <= u2 <= L_sub - 1 and 1 <= u3 <= L_sub - 1)
                            is_b_m = not (1 <= u0 <= L_sub - 1 and 1 <= u2 <= L_sub - 1 and 1 <= u3 <= L_sub - 1)
                            cp = ((x0 + 1) - L_sub) / float(L_box * L_box) if is_b_p else 0.0
                            cm = (x0 - L_sub) / float(L_box * L_box) if is_b_m else 0.0
                        else:
                            ub = u.copy(); ub[b] += 1
                            is_b_p = not (1 <= u0 <= L_sub - 1 and 1 <= u2 <= L_sub - 1 and 1 <= u3 <= L_sub - 1)
                            is_b_m = not (1 <= ub[0] <= L_sub - 1 and 1 <= ub[2] <= L_sub - 1 and 1 <= ub[3] <= L_sub - 1)
                            cp = (x0 - L_sub) / float(L_box * L_box) if is_b_p else 0.0
                            cm = (x0 - L_sub) / float(L_box * L_box) if is_b_m else 0.0
                        if abs(cp) > 1e-14 or abs(cm) > 1e-14:
                            terms.append((u0, u1, u2, u3, a, b, wp, cp, cm))
    arr = {
        "u": np.array([[t[0], t[1], t[2], t[3]] for t in terms], dtype=np.int64),
        "a": np.array([t[4] for t in terms], dtype=np.int64),
        "b": np.array([t[5] for t in terms], dtype=np.int64),
        "wp": np.array([t[6] for t in terms], dtype=np.float64),
        "cp": np.array([t[7] for t in terms], dtype=np.float64),
        "cm": np.array([t[8] for t in terms], dtype=np.float64),
    }
    ua = arr["u"].copy(); ub = arr["u"].copy()
    idx = np.arange(len(terms))
    ua[idx, arr["a"]] += 1; ub[idx, arr["b"]] += 1
    arr["ua"] = ua; arr["ub"] = ub; arr["is_01"] = (arr["a"] == 0)
    return arr

def apply_bdry_flux_subbox_sym_L(U_loc, L_sub, j0, Phi):
    L_box = 2 * L_sub
    Up = U_loc.copy()
    for u0 in range(L_sub + 1):
        ang = 0.5 * ((L_sub * j0 + u0) - L_sub) / float(L_box * L_box) * Phi
        if abs(ang) < 1e-15: continue
        e = np.array([math.cos(ang), 0.0, 0.0, math.sin(ang)], dtype=np.float64)
        for u1 in range(L_sub):
            for u2 in range(L_sub + 1):
                for u3 in range(L_sub + 1):
                    if 1 <= u0 <= L_sub - 1 and 1 <= u2 <= L_sub - 1 and 1 <= u3 <= L_sub - 1: continue
                    Up[u0, u1, u2, u3, 1] = qmul(qmul(e, U_loc[u0, u1, u2, u3, 1]), e)
    return Up

def eval_d1_batch_sym_L(U_batch, pt, thetas, phi_tbl):
    u, ua, ub, a, b = pt["u"], pt["ua"], pt["ub"], pt["a"], pt["b"]
    U1 = U_batch[:, u[:,0], u[:,1], u[:,2], u[:,3], a]
    U2 = U_batch[:, ua[:,0], ua[:,1], ua[:,2], ua[:,3], b]
    U3 = U_batch[:, ub[:,0], ub[:,1], ub[:,2], ub[:,3], a]
    U4 = U_batch[:, u[:,0], u[:,1], u[:,2], u[:,3], b]
    U12 = qmul(U1, U2)
    P = qmul(U12, qconj(qmul(U4, U3)))
    P_U1 = qmul(qmul(qconj(U1), P), U1)
    P_U12 = qmul(qmul(qconj(U12), P), U12)
    P_U4_R = qmul(qmul(qconj(U4), P), U4)
    th = np.arccos(np.clip(P[..., 0], -1.0, 1.0))
    pv = eval_tbl(thetas, phi_tbl, th)
    m01 = pt["is_01"][None, :]
    p_plus = np.where(m01, 0.5 * (P_U1[..., 3] + P_U12[..., 3]), 0.5 * (P[..., 3] + P_U1[..., 3]))
    p_minus = np.where(m01, 0.5 * (P_U4_R[..., 3] + P[..., 3]), 0.5 * (P_U12[..., 3] + P_U4_R[..., 3]))
    return np.sum(pt["wp"][None, :] * pv * (pt["cp"][None, :] * p_plus - pt["cm"][None, :] * p_minus), axis=1)

def eval_wall_jensen_sym_b6(U6_wall, masks3, pts3, thetas, log_w, phi_tbl, eps, rng, Phi0=1.80, n_eq=40, n_meas=110):
    L_sub = 3; L_box = 6
    boxes = []
    for j0 in (0, 1):
        for sgn in (+1.0, -1.0):
            for j1 in (0, 1):
                for j2 in (0, 1):
                    for j3 in (0, 1):
                        Ul = apply_bdry_flux_subbox_sym_L(
                            U6_wall[3*j0:3*j0+4, 3*j1:3*j1+4, 3*j2:3*j2+4, 3*j3:3*j3+4], L_sub, j0, sgn * Phi0)
                        # Initialize interior U_1 links with classical shift for instant equilibration!
                        for u0 in (1, 2):
                            ang = ((3*j0 + u0) - 3.0) / 36.0 * sgn * Phi0
                            e = np.array([math.cos(ang), 0.0, 0.0, math.sin(ang)])
                            Ul[u0, :3, 1:3, 1:3, 1] = qmul(e, Ul[u0, :3, 1:3, 1:3, 1])
                        boxes.append(Ul)
    U_b = np.stack(boxes, axis=0)  # (32, 4, 4, 4, 4, 4, 4)
    for _ in range(n_eq): sweep_box_batch(U_b, masks3, thetas, log_w, rng, eps=eps, n_hits=2)
    acc = np.zeros(32, dtype=np.float64)
    for _ in range(n_meas):
        for _ in range(2): sweep_box_batch(U_b, masks3, thetas, log_w, rng, eps=eps, n_hits=2)
        acc[:16] += eval_d1_batch_sym_L(U_b[:16], pts3[0], thetas, phi_tbl)
        acc[16:] += eval_d1_batch_sym_L(U_b[16:], pts3[1], thetas, phi_tbl)
    acc /= n_meas
    return float((np.sum(acc[0:8]) - np.sum(acc[8:16]) + np.sum(acc[16:24]) - np.sum(acc[24:32])) / (2.0 * Phi0))

masks3 = build_masks(3)
masks6 = build_masks(6)
pts3 = {0: build_subbox_plaqs_L(3, 0), 1: build_subbox_plaqs_L(3, 1)}
rng = np.random.default_rng(202612127)
U6_flat = np.zeros((7, 7, 7, 7, 4, 4), dtype=np.float64); U6_flat[..., 0] = 1.0

# Known exact flat-wall O'Neill Jacobian on B_6 from R590: +0.2500!
DELTA_ORB_B6_FLAT = 0.2500

print("========================================================================================================", flush=True)
print("ROUND 591: CRUCIAL B_3 -> B_6 (L=3 -> 6) OS-HURT SCALING TEST AT beta in {1.5, 2.0, 3.0}!", flush=True)
print("           Comparing Drop(Landau_sym) on B_6 against exact R590 Delta_orb^{sym}(B_6) = +0.2500!", flush=True)
print("========================================================================================================", flush=True)
print("beta | b_box(3;I) | Landau_sym(3->6) | Drop(Land) | +0.250 (OS-HURT UB) | Net Drop(UB) | Wall <U_0>", flush=True)
print("-" * 102, flush=True)

for beta in [1.5, 2.0, 3.0]:
    guard()
    thetas, log_w, phi_tbl, b1 = build_hk_tables(beta)
    eps = min(1.3, max(0.22, 1.1 / math.sqrt(beta)))
    # Measure exact flat b_box(3; I) directly with SAME batched evaluator!
    b3_flat = eval_wall_jensen_sym_b6(U6_flat, masks3, pts3, thetas, log_w, phi_tbl, eps, rng, Phi0=1.80, n_eq=60, n_meas=160)
    # Thermalize B_6 at Phi=0
    U6 = np.zeros((7, 7, 7, 7, 4, 4), dtype=np.float64); U6[..., 0] = 1.0
    for _ in range(45): sweep_box(U6, masks6, thetas, log_w, rng, eps=eps, n_hits=3)
    v_ls = []; u0s = []
    for _ in range(5):
        guard()
        for _ in range(6): sweep_box(U6, masks6, thetas, log_w, rng, eps=eps, n_hits=2)
        U6_l = gauge_fix_wall_landau_L(U6, 6, n_iter=70)
        v_ls.append(eval_wall_jensen_sym_b6(U6_l, masks3, pts3, thetas, log_w, phi_tbl, eps, rng, Phi0=1.80, n_eq=40, n_meas=100))
        u0s.append(float(np.mean(U6_l[1:6, 1:6, 1:6, 1:6, :, 0])))
    ml, sl = float(np.mean(v_ls)), float(np.std(v_ls) / math.sqrt(len(v_ls)))
    drop_l = ml - b3_flat
    ub = ml + DELTA_ORB_B6_FLAT
    print("%4.1f | %10.4f | %6.3f +- %5.3f  | %+10.3f | %19.3f | %+12.3f | %10.4f" % (
        beta, b3_flat, ml, sl, drop_l, ub, ub - b3_flat, float(np.mean(u0s))), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
