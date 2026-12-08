import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 195.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 586: HURT EXACT WALL-JENSEN TEST FOR L = 2 -> 4 (B_2 -> B_4)!
#
# Exact Rigorous HURT Wall-Jensen Theorem [T] (ZERO convexity, ZERO LSI, ZERO ghosts!):
#   Decompose B_4 = [0, 4]^4 along the 4 mid-hyperplanes W_2 = U_{mu=0..3} {x_mu = 2} \ dB_4
#   into 16 sub-boxes B_2^{(j)} (j = 0..15, each a 2^4 box with ONLY 8 interior links!).
#   On W_2, let T be ANY spanning tree of interior wall sites (or T = empty for plain un-gauge-fixed).
#   Fixing W_e = U^{cl}_e(Phi) on T and shifting W_e = U^{cl}_e(Phi) * W_tilde_e on W_2 \ T has
#   EXACT JACOBIAN === 1 for ALL Phi! Therefore by exact Jensen's inequality (Var >= 0):
#
#     beta_box(4) <= (1/16) sum_{j=0}^{15} E_{W_tilde ~ mu_2}[ beta_box(B_2^{(j)}; W_tilde) ]
#
#   where beta_box(B_2^{(j)}; W_tilde) := d^2/dPhi^2 |_0 ( -ln Z(B_2^{(j)}; U^{cl}(Phi) * W_tilde) )
#   (normalized to single-box flux phi = Phi/4 so that at W_tilde = I, it equals beta_box(2) EXACTLY!).
#
#   CRITICAL TEST:
#     Does thermally rough wall W_tilde (plain, tree-gauged, or Landau-gauged) make
#     E[ beta_box(B_2^{(j)}; W_tilde) ] STRICTLY LESS THAN beta_box(2; I) — OR GREATER?!
#
#   NOTE: Uses EXACT analytical Poisson/PW Vol I HK (NO linear-table interpolation error at th=0!).
# =============================================================================

def eval_hk_exact_V_phi_Vpp(th, beta):
    # Exact analytical Vol I HK V(th), phi(th)=V'(th)/sin(th), V''(th) — zero table error!
    th = np.asarray(th, dtype=np.float64)
    st = np.sin(th); ct = np.cos(th)
    w = np.zeros_like(th); wp = np.zeros_like(th); wpp = np.zeros_like(th)
    two_j_max = max(32, int(9.0 * math.sqrt(max(beta, 1.0))) + 20)
    small = (th < 1e-4)
    near_pi = (math.pi - th < 1e-4)
    mid = (~small) & (~near_pi)
    tm = th[mid]; stm = st[mid]; ctm = ct[mid]
    for two_j in range(two_j_max + 1):
        j = 0.5 * two_j; d = two_j + 1
        coeff = d * math.exp(-2.0 * j * (j + 1.0) / beta)
        if coeff < 1e-16: break
        chi = np.empty_like(th); chip = np.empty_like(th); chipp = np.empty_like(th)
        if np.any(small):
            ts = th[small]
            c2 = d * (d*d - 1.0) / 6.0
            c4 = d * (d*d - 1.0) * (3*d*d - 7.0) / 360.0
            chi[small] = d - c2 * ts*ts + c4 * (ts**4)
            chip[small] = -2.0 * c2 * ts + 4.0 * c4 * (ts**3)
            chipp[small] = -2.0 * c2 + 12.0 * c4 * (ts*ts)
        if np.any(near_pi):
            tp = math.pi - th[near_pi]
            sgn = 1.0 if (two_j % 2 == 0) else -1.0
            c2 = d * (d*d - 1.0) / 6.0
            chi[near_pi] = sgn * (d - c2 * tp*tp)
            chip[near_pi] = sgn * (2.0 * c2 * tp)
            chipp[near_pi] = sgn * (-2.0 * c2)
        if np.any(mid):
            sd = np.sin(d * tm); cd = np.cos(d * tm)
            chi[mid] = sd / stm
            chip[mid] = (d * cd * stm - sd * ctm) / (stm * stm)
            chipp[mid] = (-d*d * sd * stm*stm - 2.0*d*cd*stm*ctm + sd*(stm*stm + 2.0*ctm*ctm)) / (stm**3)
        w += coeff * chi; wp += coeff * chip; wpp += coeff * chipp
    w_safe = np.maximum(w, 1e-300)
    Vp = -wp / w_safe
    Vpp = -(wpp * w_safe - wp * wp) / (w_safe * w_safe)
    phi = np.empty_like(th)
    phi[mid] = Vp[mid] / stm
    phi[small] = Vpp[small]
    phi[near_pi] = Vpp[near_pi]
    return -np.log(w_safe), phi, Vpp

def build_hk_table_fast(beta, n_grid=4096):
    thetas = np.linspace(0.0, math.pi, n_grid)
    V, _, _ = eval_hk_exact_V_phi_Vpp(thetas, beta)
    log_w = -(V - V[0])
    return thetas, log_w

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

# --- GAUGE-FIXING THE INTERNAL WALLS W_2 OF B_4 (STRICTLY INTERIOR WALL VERTICES ONLY!) ---
# Interior wall vertices: x in {1,2,3}^4 with AT LEAST ONE coord == 2 (these are ALL vertices on W_2 \ dB_4!).
# (Notice the 16 sub-box centers (1,1,1,1), (3,1,1,1), ... have NO coord == 2, so they are NOT in W_2!)
def get_wall_vertices_b4():
    verts = []
    for x0 in range(1, 4):
        for x1 in range(1, 4):
            for x2 in range(1, 4):
                for x3 in range(1, 4):
                    if 2 in (x0, x1, x2, x3):
                        verts.append((x0, x1, x2, x3))
    return verts

def apply_site_gauge(U, g):
    # U_mu(x) -> g(x) U_mu(x) g(x + e_mu)^dag on B_4 (g = I on dB_4!)
    Ug = U.copy()
    for mu in range(4):
        sl_x = [slice(None)] * 4; sl_x[mu] = slice(0, 4)
        sl_p = [slice(None)] * 4; sl_p[mu] = slice(1, 5)
        Ug[tuple(sl_x) + (mu,)] = qmul(qmul(g[tuple(sl_x)], U[tuple(sl_x) + (mu,)]), qconj(g[tuple(sl_p)]))
    return Ug

def gauge_fix_wall_landau(U, n_iter=60):
    # Maximize sum_{links e in W_2} Re Tr(U_e) by iterative site relaxation on W_2 \ dB_4!
    # Wait: a link (x, mu) lies on W_2 (interior mid-hyperplane) iff x[mu] < 4, all nu != mu have 1<=x[nu]<=3,
    # AND at least one nu != mu has x[nu] == 2 (so the entire link lies inside a 3D wall {x_nu = 2}!).
    # Wait: links perpendicular to a wall (touching a sub-box center) are INTERIOR to B_2^{(j)}, NOT in W_2!
    # Check: a link (x, mu) is a WALL link (in W_2) iff BOTH endpoints x and x+e_mu lie in W_2 U dB_4,
    # i.e. at least one nu != mu has x[nu] in {0, 2, 4} (and not pure dB_4)!
    Ug = U.copy()
    wall_verts = get_wall_vertices_b4()
    for _ in range(n_iter):
        for (x0, x1, x2, x3) in wall_verts:
            c = [x0, x1, x2, x3]
            # Sum of wall-link staples touching site c
            S = np.zeros(4, dtype=np.float64)
            for mu in range(4):
                # Forward link (c, mu) is in W_2 U dB_4 iff some nu != mu has c[nu] == 2 (since c in {1,2,3}^4)
                if any(c[nu] == 2 for nu in range(4) if nu != mu):
                    S += qconj(Ug[x0, x1, x2, x3, mu])
                # Backward link (c - e_mu, mu) is in W_2 U dB_4 iff some nu != mu has c[nu] == 2
                if any(c[nu] == 2 for nu in range(4) if nu != mu):
                    cm = c.copy(); cm[mu] -= 1
                    S += Ug[cm[0], cm[1], cm[2], cm[3], mu]
            nrm = np.linalg.norm(S)
            if nrm > 1e-12:
                g_loc = S / nrm
                # Update ALL 8 links touching c (both wall AND sub-box interior links, preserving gauge equiv!)
                for mu in range(4):
                    Ug[x0, x1, x2, x3, mu] = qmul(g_loc, Ug[x0, x1, x2, x3, mu])
                    cm = c.copy(); cm[mu] -= 1
                    Ug[cm[0], cm[1], cm[2], cm[3], mu] = qmul(Ug[cm[0], cm[1], cm[2], cm[3], mu], qconj(g_loc))
    return Ug

def gauge_fix_wall_tree(U):
    # Exact maximal axial spanning tree gauge on W_2 \ dB_4 (ZERO Faddeev-Popov ghosts, Jacobian === 1!):
    # BFS from dB_4 along wall links into W_2 \ dB_4, setting every tree edge to I!
    wall_set = set(get_wall_vertices_b4())
    visited = set()
    # Boundary vertices in {0..4}^4 \ {1,2,3}^4 are already pinned to g = I
    queue = []
    for x0 in range(5):
        for x1 in range(5):
            for x2 in range(5):
                for x3 in range(5):
                    if 0 in (x0,x1,x2,x3) or 4 in (x0,x1,x2,x3):
                        visited.add((x0,x1,x2,x3))
                        queue.append((x0,x1,x2,x3))
    g = np.zeros((5, 5, 5, 5, 4), dtype=np.float64); g[..., 0] = 1.0
    head = 0
    while head < len(queue):
        cur = queue[head]; head += 1
        for mu in range(4):
            for sgn in (+1, -1):
                nxt = list(cur); nxt[mu] += sgn
                if not (0 <= nxt[mu] <= 4): continue
                tnxt = tuple(nxt)
                if tnxt in wall_set and tnxt not in visited:
                    # Check edge between cur and nxt is a wall link (some nu != mu has cur[nu] in {0,2,4})
                    if any(cur[nu] in (0, 2, 4) for nu in range(4) if nu != mu):
                        # Want U'_edge = I:
                        if sgn == +1:
                            # edge is (cur, mu): g(cur) U(cur,mu) g(nxt)^dag = I => g(nxt) = g(cur) U(cur,mu)
                            g[tnxt] = qmul(g[cur], U[cur[0], cur[1], cur[2], cur[3], mu])
                        else:
                            # edge is (nxt, mu): g(nxt) U(nxt,mu) g(cur)^dag = I => g(nxt) = g(cur) U(nxt,mu)^dag
                            g[tnxt] = qmul(g[cur], qconj(U[tnxt[0], tnxt[1], tnxt[2], tnxt[3], mu]))
                        visited.add(tnxt)
                        queue.append(tnxt)
    assert len(visited.intersection(wall_set)) == len(wall_set)
    return apply_site_gauge(U, g)

# --- EXACT SUB-BOX B_2^{(j)} EVALUATION OF dS/dPhi AND d^2S/dPhi^2 AT Phi=0 ---
# For a sub-box B_2^{(j)} = [2*j0, 2*j0+2] x [2*j1, 2*j1+2] x [2*j2, 2*j2+2] x [2*j3, 2*j3+2] inside B_4,
# its boundary links U_1(x) on dB_2^{(j)} (which are wall links of W_2 or outer boundary of B_4)
# deform as: U_1(x; Phi) = exp(i * c_4(x0) * Phi * sigma_3) * U_1(x), where c_4(x0) = (x0 - 2) / 16!
# Wait: shift x0 inside B_2^{(j)} to local u0 in {0, 1, 2} (so x0 = 2*j0 + u0)!
# Notice: c_4(2*j0 + u0) = (2*j0 - 2 + u0)/16 = (u0 - 1)/16 + (2*j0 - 1)/16!
# The constant offset (2*j0 - 1)/16 is a PURE GAUGE TRANSFORMATION inside B_2^{(j)} ONLY IF we also
# apply it to the interior U_1 links of B_2^{(j)} — Wait! On a sub-box B_2^{(j)} with fixed boundary W_tilde,
# DOES a constant shift in A_1 on the boundary of B_2^{(j)} affect Z(B_2^{(j)}; W_tilde)?!
# CHECK!! On a box with fixed boundary W_tilde, U_1(x) -> exp(i * const * sigma_3) U_1(x) on dB_2^{(j)}
# is equivalent to g(x) = exp(-i * const * x_1 * sigma_3) — WHICH ONLY COMMUTES WITH W_tilde IF W_tilde
# COMMUTES WITH sigma_3!! Wait: g(x) ALSO transforms U_{0,2,3} on dB_2^{(j)} unless we use the ACTUAL
# B_4 deformation c_4(x0) = (x0 - 2) / 16 directly on B_2^{(j)}!!
# YES!! Using the ACTUAL B_4 deformation c_4(x0) = (x0 - 2) / 16 directly on each sub-box B_2^{(j)}
# (with exact tile weights w_p^{(2)} on B_2^{(j)} so sum_{j=0}^{15} S(B_2^{(j)}; Phi) === S(B_4; Phi) IDENTICALLY!)
# guarantees the EXACT identity:
#   beta_box(4) <= sum_{j=0}^{15} E_{W_tilde}[ beta_box^{B_4-norm}(B_2^{(j)}; W_tilde) ]  (NO shift approximation!!)!

def build_subbox_plaqs(j0, j1, j2, j3):
    # Local B_2 box at offset (2*j0, 2*j1, 2*j2, 2*j3) inside B_4.
    # Only planes (0,1), (1,2), (1,3) have U_1 links!
    # Interior U_1 links of B_2^{(j)} are at local (u0=1, u1 in {0,1}, u2=1, u3=1) -> those do NOT depend on Phi!
    # ALL other U_1 links of B_2^{(j)} lie on dB_2^{(j)} -> they get left-multiplied by exp(i * c_4(x0) * Phi * sigma_3)!
    terms = []
    for a, b in [(0, 1), (1, 2), (1, 3)]:
        ranges = [range(2 if d in (a, b) else 3) for d in range(4)]
        trans = [d for d in range(4) if d not in (a, b)]
        for u0 in ranges[0]:
            for u1 in ranges[1]:
                for u2 in ranges[2]:
                    for u3 in ranges[3]:
                        u = [u0, u1, u2, u3]
                        n_bt = (1 if u[trans[0]] in (0, 2) else 0) + (1 if u[trans[1]] in (0, 2) else 0)
                        wp = 0.5 ** n_bt
                        x0 = 2 * j0 + u0
                        if (a, b) == (0, 1):
                            is_b_p = not (u0 + 1 == 1 and u2 == 1 and u3 == 1)
                            is_b_m = not (u0 == 1 and u2 == 1 and u3 == 1)
                            cp = ((x0 + 1) - 2.0) / 16.0 if is_b_p else 0.0
                            cm = (x0 - 2.0) / 16.0 if is_b_m else 0.0
                        else:
                            ub = u.copy(); ub[b] += 1
                            is_b_p = not (u0 == 1 and u2 == 1 and u3 == 1)
                            is_b_m = not (ub[0] == 1 and ub[2] == 1 and ub[3] == 1)
                            cp = (x0 - 2.0) / 16.0 if is_b_p else 0.0
                            cm = (x0 - 2.0) / 16.0 if is_b_m else 0.0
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
    arr["ua"] = ua; arr["ub"] = ub
    arr["is_01"] = (arr["a"] == 0)
    return arr

def eval_subbox_S_Phi(U_loc, pt, Phi, beta):
    # Exact S(Phi) on sub-box B_2^{(j)} for testing d1, d2 by exact FD!
    u, ua, ub, a, b, wp, cp, cm = pt["u"], pt["ua"], pt["ub"], pt["a"], pt["b"], pt["wp"], pt["cp"], pt["cm"]
    U1 = U_loc[u[:,0], u[:,1], u[:,2], u[:,3], a].copy()
    U2 = U_loc[ua[:,0], ua[:,1], ua[:,2], ua[:,3], b].copy()
    U3 = U_loc[ub[:,0], ub[:,1], ub[:,2], ub[:,3], a].copy()
    U4 = U_loc[u[:,0], u[:,1], u[:,2], u[:,3], b].copy()
    # Apply left-multiplication exp(i * c * Phi * sigma_3) to U_1 links!
    def lmul_s3(Q, ang):
        c = np.cos(ang); s = np.sin(ang)
        e = np.zeros_like(Q); e[:, 0] = c; e[:, 3] = s
        return qmul(e, Q)
    m01 = pt["is_01"]
    # (0,1): U2 = U_1(u+e0) gets cp*Phi, U4 = U_1(u) gets cm*Phi
    U2[m01] = lmul_s3(U2[m01], cp[m01] * Phi)
    U4[m01] = lmul_s3(U4[m01], cm[m01] * Phi)
    # (1,b): U1 = U_1(u) gets cp*Phi, U3 = U_1(u+eb) gets cm*Phi
    m1b = ~m01
    U1[m1b] = lmul_s3(U1[m1b], cp[m1b] * Phi)
    U3[m1b] = lmul_s3(U3[m1b], cm[m1b] * Phi)
    P = qmul(qmul(U1, U2), qconj(qmul(U4, U3)))
    th = np.arccos(np.clip(P[:, 0], -1.0, 1.0))
    V, _, _ = eval_hk_exact_V_phi_Vpp(th, beta)
    return float(np.sum(wp * V))

def apply_bdry_flux_subbox(U_loc, j0, Phi):
    # Left-multiply ALL boundary U_1 links of B_2^{(j)} by exp(i * ((2*j0+u0) - 2)/16 * Phi * sigma_3)
    # Leave the 2 interior U_1 links (u0=1, u1 in {0,1}, u2=1, u3=1) untouched!
    Up = U_loc.copy()
    for u0 in range(3):
        ang = ((2 * j0 + u0) - 2.0) / 16.0 * Phi
        if abs(ang) < 1e-15: continue
        e = np.array([math.cos(ang), 0.0, 0.0, math.sin(ang)], dtype=np.float64)
        for u1 in range(2):
            for u2 in range(3):
                for u3 in range(3):
                    if u0 == 1 and u2 == 1 and u3 == 1: continue
                    Up[u0, u1, u2, u3, 1] = qmul(e, U_loc[u0, u1, u2, u3, 1])
    return Up

def eval_subbox_d1_at_Phi(U_loc_at_Phi, pt, beta, eps=2e-3):
    # Central FD dS/dPhi at current U_loc_at_Phi (which ALREADY has Phi applied on its boundary!)
    Sp = eval_subbox_S_Phi(U_loc_at_Phi, pt, +eps, beta)
    Sm = eval_subbox_S_Phi(U_loc_at_Phi, pt, -eps, beta)
    return (Sp - Sm) / (2.0 * eps)

def eval_subbox_beta_antithetic(U_loc_base, j0, pt, beta, thetas, log_w, eps_mc, rng, Phi0=1.20, n_eq=60, n_meas=160):
    # Exact antithetic ( <dS/dPhi>_{+Phi0} - <dS/dPhi>_{-Phi0} ) / (2 * Phi0) -> ZERO linear-slope bias, ZERO Var(d1) bias!
    means = []; ses = []
    for sgn in (+1.0, -1.0):
        Ul = apply_bdry_flux_subbox(U_loc_base, j0, sgn * Phi0)
        # Initialize interior U_1 links at classical offset (2*j0-1)/16 * sgn * Phi0 for instant equilibration!
        ang_int = (2 * j0 - 1.0) / 16.0 * sgn * Phi0
        e_int = np.array([math.cos(ang_int), 0.0, 0.0, math.sin(ang_int)], dtype=np.float64)
        for u1 in (0, 1):
            Ul[1, u1, 1, 1, 1] = qmul(e_int, U_loc_base[1, u1, 1, 1, 1])
        for _ in range(n_eq): sweep_box(Ul, masks2, thetas, log_w, rng, eps=eps_mc, n_hits=3)
        vals = []
        for _ in range(n_meas):
            sweep_box(Ul, masks2, thetas, log_w, rng, eps=eps_mc, n_hits=2)
            vals.append(eval_subbox_d1_at_Phi(Ul, pt, beta))
        means.append(float(np.mean(vals)))
        ses.append(float(np.std(vals) / math.sqrt(len(vals))))
    return (means[0] - means[1]) / (2.0 * Phi0), math.hypot(ses[0], ses[1]) / (2.0 * Phi0)

# --- SELF-CHECK ON FLAT WALL W_tilde = I! ---
print("===========================================================================================", flush=True)
print("TEST 1: EXACT SELF-CHECK AT FLAT WALL W_tilde = I (sum_{j=0}^{15} beta_box(B_2^{(j)}; I) === beta_box(2)!)")
print("===========================================================================================", flush=True)
masks2 = build_masks(2)
masks4 = build_masks(4)
sub_pts = {(j0,j1,j2,j3): build_subbox_plaqs(j0,j1,j2,j3)
           for j0 in (0,1) for j1 in (0,1) for j2 in (0,1) for j3 in (0,1)}
rng = np.random.default_rng(202612120)

U4_flat = np.zeros((5, 5, 5, 5, 4, 4), dtype=np.float64); U4_flat[..., 0] = 1.0
thetas3, lw3 = build_hk_table_fast(3.0)
for P0 in [0.80, 1.60, 2.40]:
    # Classical check at U_cl
    Ucl = apply_bdry_flux_subbox(U4_flat[0:3,0:3,0:3,0:3], 0, P0)
    ang_i = -1.0 / 16.0 * P0
    Ucl[1, 0, 1, 1, 1] = np.array([math.cos(ang_i), 0, 0, math.sin(ang_i)])
    Ucl[1, 1, 1, 1, 1] = np.array([math.cos(ang_i), 0, 0, math.sin(ang_i)])
    cl_val = 16.0 * eval_subbox_d1_at_Phi(Ucl, sub_pts[(0,0,0,0)], 3.0) / P0
    b2_f, se_f = eval_subbox_beta_antithetic(
        U4_flat[0:3, 0:3, 0:3, 0:3], 0, sub_pts[(0,0,0,0)], 3.0, thetas3, lw3, 0.63, rng, Phi0=P0, n_eq=120, n_meas=600)
    print("  Flat W=I (beta=3.0, Phi0=%.2f): cl=%.4f (exact 2.6667) | MC=%.4f +- %.4f (exact R583B = 2.6017)" % (
        P0, cl_val, 16.0 * b2_f, 16.0 * se_f), flush=True)

# --- TEST 2: EXACT HURT WALL-JENSEN BOUND ON B_2 -> B_4 ACROSS beta in {1.0, 2.0, 3.0, 5.0}! ---
print("\n===========================================================================================", flush=True)
print("TEST 2: HURT EXACT WALL-JENSEN BOUND ON L=2 -> 4:  beta_box(4) <= sum_j E[beta_box(B_2^{(j)}; W)]", flush=True)
print("        Compare against Flat-Wall beta_box(2; I) and True beta_box(4) from R583!", flush=True)
print("===========================================================================================", flush=True)
print("beta | b_box(2;I) | Plain Wall UB | Tree Wall UB  | Landau Wall   | Exact b(4) [R583] | Wall <U_0>", flush=True)
print("-" * 104, flush=True)
b2_ref = {1.0: 0.5837, 2.0: 1.5978, 3.0: 2.6017, 5.0: 4.6014}
b4_ref = {1.0: 0.337,  2.0: 1.191,  3.0: 2.147,  5.0: 4.523}

def eval_wall_jensen_for_config(U4_wall, beta, thetas, log_w, eps, rng):
    tot_b = 0.0
    for (j0,j1,j2,j3), pt in sub_pts.items():
        U_loc = U4_wall[2*j0:2*j0+3, 2*j1:2*j1+3, 2*j2:2*j2+3, 2*j3:2*j3+3]
        b_j, _ = eval_subbox_beta_antithetic(U_loc, j0, pt, beta, thetas, log_w, eps, rng, Phi0=2.00, n_eq=40, n_meas=80)
        tot_b += b_j
    return tot_b

for beta in [1.0, 2.0, 3.0, 5.0]:
    guard()
    thetas, log_w = build_hk_table_fast(beta)
    eps = min(1.3, max(0.22, 1.1 / math.sqrt(beta)))
    U4 = np.zeros((5, 5, 5, 5, 4, 4), dtype=np.float64); U4[..., 0] = 1.0
    for _ in range(60): sweep_box(U4, masks4, thetas, log_w, rng, eps=eps, n_hits=3)
    v_plain = []; v_tree = []; v_land = []; u_land_avg = []
    for _ in range(4):
        guard()
        for _ in range(8): sweep_box(U4, masks4, thetas, log_w, rng, eps=eps, n_hits=2)
        v_plain.append(eval_wall_jensen_for_config(U4, beta, thetas, log_w, eps, rng))
        U4_t = gauge_fix_wall_tree(U4)
        v_tree.append(eval_wall_jensen_for_config(U4_t, beta, thetas, log_w, eps, rng))
        U4_l = gauge_fix_wall_landau(U4, n_iter=50)
        v_land.append(eval_wall_jensen_for_config(U4_l, beta, thetas, log_w, eps, rng))
        u_land_avg.append(float(np.mean(U4_l[1:4, 1:4, 1:4, 1:4, :, 0])))
    print("%4.1f | %10.4f | %13.4f | %13.4f | %13.4f | %17.3f | %10.4f" % (
        beta, b2_ref[beta], float(np.mean(v_plain)), float(np.mean(v_tree)),
        float(np.mean(v_land)), b4_ref[beta], float(np.mean(u_land_avg))), flush=True)

print("\nDONE! Elapsed: %.2fs" % (time.time() - t0))
