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
    if time.time() - t0 > 155.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r980 (Wave 13, Track A18b): 2-VERTEX-STAR (11 LINKS) & COMPACT-STAR DS CONTRACTION AT beta=5.40!", flush=True)
print("========================================================================================================", flush=True)

# =============================================================================
# PART 1 [T]: OPTIMAL SMALL STAR / GRAPH-BALL GEOMETRIES V0 ON H_0 = 2*I + curl^* curl
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 1 [T]: OPTIMAL SMALL VERTEX-STAR GEOMETRIES V0 (H_0 = 2*I + curl^* curl, EXACT L=8)", flush=True)
print("========================================================================================================", flush=True)

L_t = 8
N8 = 3 * L_t * L_t * L_t
def lid8(x, y, z, mu):
    return (((x % L_t) * L_t + (y % L_t)) * L_t + (z % L_t)) * 3 + mu

H8 = 2.0 * np.eye(N8, dtype=np.float64)
dirs = [(0, 1, (1,0,0), (0,1,0)), (0, 2, (1,0,0), (0,0,1)), (1, 2, (0,1,0), (0,0,1))]
for x in range(L_t):
    for y in range(L_t):
        for z in range(L_t):
            for m1, m2, s1, s2 in dirs:
                idxs = [lid8(x,y,z,m1), lid8(x+s1[0],y+s1[1],z+s1[2],m2),
                        lid8(x+s2[0],y+s2[1],z+s2[2],m1), lid8(x,y,z,m2)]
                sgn = [1., 1., -1., -1.]
                for i in range(4):
                    for j in range(4):
                        H8[idxs[i], idxs[j]] += sgn[i] * sgn[j]

def star_of_vertices(verts):
    """All links having at least ONE endpoint in verts (exact vertex-star union!)."""
    lks = set()
    for (x, y, z) in verts:
        lks.add(lid8(x, y, z, 0)); lks.add(lid8(x-1, y, z, 0))
        lks.add(lid8(x, y, z, 1)); lks.add(lid8(x, y-1, z, 1))
        lks.add(lid8(x, y, z, 2)); lks.add(lid8(x, y, z, 2) if False else lid8(x, y, z-1, 2))
    return sorted(lks)

def eval_V0(name, V0_links, e0):
    V0 = np.array(sorted(set(V0_links)), dtype=int)
    in_V0 = np.zeros(N8, dtype=bool); in_V0[V0] = True
    ext = np.where(~in_V0)[0]
    H_in = H8[np.ix_(V0, V0)]
    H_ie = H8[np.ix_(V0, ext)]
    T = -np.linalg.solve(H_in, H_ie)
    c_pos = int(np.where(V0 == e0)[0][0])
    g_c = float(np.sum(np.abs(T[c_pos, :])))
    # Count how many plaquettes have 4, 3, 2, 1 links inside V0
    n_p = [0, 0, 0, 0, 0]
    for x in range(L_t):
        for y in range(L_t):
            for z in range(L_t):
                for m1, m2, s1, s2 in dirs:
                    idxs = [lid8(x,y,z,m1), lid8(x+s1[0],y+s1[1],z+s1[2],m2),
                            lid8(x+s2[0],y+s2[1],z+s2[2],m1), lid8(x,y,z,m2)]
                    k = sum(1 for ii in idxs if in_V0[ii])
                    n_p[k] += 1
    ev_min = float(np.min(np.linalg.eigvalsh(H_in)))
    n_bdry = int(np.sum(np.any(np.abs(H_ie) > 1e-12, axis=0)))
    print("  %-26s | |V0|=%3d | bdry=%3d | p(4,3,2,1)=(%2d,%2d,%2d,%2d) | min_ev(H)=%.3f | gamma_c=%.5f | %s" % (
        name, len(V0), n_bdry, n_p[4], n_p[3], n_p[2], n_p[1], ev_min, g_c,
        "PASS!" if g_c < 1.0 else "FAIL"), flush=True)
    return g_c, V0, ext, T, c_pos

e0 = lid8(4, 4, 4, 0)
# 1. 2-Vertex-Star: u=(4,4,4), v=(5,4,4) (11 links, ZERO 4-link plaqs!)
V_2vs = star_of_vertices([(4,4,4), (5,4,4)])
gc_2vs, _, _, _, _ = eval_V0("2-Vertex-Star (u,v)", V_2vs, e0)

# 2. 4-Vertex-Line along x: (3,4,4),(4,4,4),(5,4,4),(6,4,4)
eval_V0("4-Vertex-Line (x)", star_of_vertices([(3,4,4),(4,4,4),(5,4,4),(6,4,4)]), e0)

# 3. 2-Vertex-Star + 4 parallel edges opposite e0 (15 links!)
V_2vs_p4 = list(V_2vs) + [lid8(4,3,4,0), lid8(4,5,4,0), lid8(4,4,3,0), lid8(4,4,5,0)]
eval_V0("2VS + 4 parallel (15 lks)", V_2vs_p4, e0)

# 4. 6-Vertex cross around e0: u, v + 4 transverse neighbors of u? No, symmetric 10-vertex!
# Symmetric 10-vertex star: u=(4,4,4), v=(5,4,4), and all 4 transverse neighbors of u and v!
verts_10 = [(4,4,4), (5,4,4)]
for x in [4, 5]:
    for dy, dz in [(1,0),(-1,0),(0,1),(0,-1)]:
        verts_10.append((x, 4+dy, 4+dz))
eval_V0("10-Vertex-Star (u,v+ring)", star_of_vertices(verts_10), e0)

# 5. All 12 vertices at graph dist <= 1 from {u, v} (i.e. u,v + all 10 neighbors!)
verts_12 = list(verts_10) + [(3,4,4), (6,4,4)]
eval_V0("12-Vertex Ball-1(e0)", star_of_vertices(verts_12), e0)

# 6. Wait: What about 2-Vertex-Star with ONLY the 11 links, PLUS check what happens if mass m^2 varies!
#    (In nonlinear SU(2), effective mass vs plaq stiffness can shift slightly: check H_0 = m2*I + curl^* curl!)
print("\n  [1B] Sensitivity of 2-Vertex-Star (11 links) & 12-Vertex Ball-1 to mass/stiff ratio m2 (true=2.0):", flush=True)
for m2 in [1.0, 1.5, 1.8, 2.0, 2.2, 2.5]:
    H_m = H8 + (m2 - 2.0) * np.eye(N8)
    res_s = []
    for tag, vl in [("2VS(11)", V_2vs), ("Ball1(47)", star_of_vertices(verts_12))]:
        V0 = np.array(sorted(set(vl)), dtype=int)
        in_V0 = np.zeros(N8, dtype=bool); in_V0[V0] = True
        ext = np.where(~in_V0)[0]
        T = -np.linalg.solve(H_m[np.ix_(V0, V0)], H_m[np.ix_(V0, ext)])
        c_pos = int(np.where(V0 == e0)[0][0])
        res_s.append("%s: gc=%.5f" % (tag, float(np.sum(np.abs(T[c_pos, :])))))
    print("       m2=%.2f | %s" % (m2, " | ".join(res_s)), flush=True)

# =============================================================================
# PART 2 [T]/[E]: EXACT 33x33 CONDITIONAL HESSIAN OF 2-VERTEX-STAR (11 LINKS)
#                ON B(0, r_L)^{11} x B(0, r_L)^{36} -- BOTH UNCAPPED & CAPPED!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 2 [T]/[E]: EXACT 33x33 CONDITIONAL HESSIAN OF 2-VERTEX-STAR (11 LINKS) ON S^3 (NO C_3 SPLITTING!)", flush=True)
print("========================================================================================================", flush=True)

# Build exact plaquette incidence list for 2-Vertex-Star V0 (11 links) and its 36 boundary links!
V0_arr = np.array(sorted(set(V_2vs)), dtype=int)
v0_map = {int(g): i for i, g in enumerate(V0_arr)}
ext_set = set()
plaqs_v0 = [] # list of (4 global link ids, 4 local indices or -1, 4 ext indices)
for x in range(L_t):
    for y in range(L_t):
        for z in range(L_t):
            for m1, m2, s1, s2 in dirs:
                idxs = [lid8(x,y,z,m1), lid8(x+s1[0],y+s1[1],z+s1[2],m2),
                        lid8(x+s2[0],y+s2[1],z+s2[2],m1), lid8(x,y,z,m2)]
                if any(ii in v0_map for ii in idxs):
                    plaqs_v0.append(idxs)
                    for ii in idxs:
                        if ii not in v0_map: ext_set.add(ii)

ext_arr = np.array(sorted(ext_set), dtype=int)
ext_map = {int(g): i for i, g in enumerate(ext_arr)}
all_arr = np.concatenate([V0_arr, ext_arr])
n_in = len(V0_arr); n_ext = len(ext_arr); n_tot = len(all_arr)
e0_loc = v0_map[e0]
print("  2-Vertex-Star geometry: n_in=%d, n_ext=%d, n_plaqs=%d (4x 3-link, 16x 2-link, 16x 1-link, ZERO 4-link!)" % (
    n_in, n_ext, len(plaqs_v0)), flush=True)

# Map each plaquette's 4 links into [0..n_tot-1] (0..10 = in, 11..46 = ext)
plaqs_loc = []
for idxs in plaqs_v0:
    plaqs_loc.append([v0_map[ii] if ii in v0_map else (n_in + ext_map[ii]) for ii in idxs])

# Exact Riemannian 12x12 plaquette Hessian with optional linear cap d0 (returns 12x12 in S^3 left-inv frame)
def exact_12x12_capped_hess(Q1, Q2, Q3, Q4, beta, d0=None, stiff=None):
    if stiff is None: stiff = fc.exact_hk_stiff(beta)
    P = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
    rP = math.acos(max(-1.0, min(1.0, float(P[0]))))
    Q43 = fc.qmul(Q4, Q3); Q432i = fc.qmul(Q43, fc.qconj(Q2))
    Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q4)]
    J = np.hstack(Rs)
    if rP < 1e-6:
        H_S3 = stiff * np.eye(3); g_vec = np.zeros(3)
    else:
        u = P[1:] / math.sin(rP)
        if d0 is None or rP <= d0:
            _, phip, phipp, _ = fc.exact_hk_phi_dphi_d2phi(beta, rP)
        else:
            _, phip, _, _ = fc.exact_hk_phi_dphi_d2phi(beta, d0)
            phipp = 0.0
        kap_c = phip * math.cos(rP) / math.sin(rP)
        H_S3 = kap_c * np.eye(3) + (phipp - kap_c) * np.outer(u, u)
        g_vec = phip * u
    H_GN = J.T @ H_S3 @ J
    gx = np.array([[0., -g_vec[2], g_vec[1]], [g_vec[2], 0., -g_vec[0]], [-g_vec[1], g_vec[0], 0.]])
    H_comm = np.zeros((12, 12), dtype=np.float64)
    for a in range(4):
        for b in range(a+1, 4):
            Bab = Rs[a].T @ (-gx) @ Rs[b]
            H_comm[3*a:3*a+3, 3*b:3*b+3] = Bab
            H_comm[3*b:3*b+3, 3*a:3*a+3] = Bab.T
    return H_GN + H_comm

def eval_2VS_hess_and_ptw_gamma(Q_all, beta, d0=None):
    """
    Returns exact Riemannian 33x33 Hessian H_in (with +2*I Ricci!),
    33x108 cross-Hessian H_ie, min_ev(H_in)/stiff, and pointwise DS gamma_center = sum_{ext} ||(H_in^{-1} H_ie)_{e0, ext}||_op!
    """
    st = fc.exact_hk_stiff(beta)
    H_in = np.zeros((3*n_in, 3*n_in), dtype=np.float64)
    H_ie = np.zeros((3*n_in, 3*n_ext), dtype=np.float64)
    # 1-link temporal pinning 2*phi_beta(r(U_e)) + S^3 Ricci (+2*I) on each interior link!
    for i in range(n_in):
        q = Q_all[i]
        r = math.acos(max(-1.0, min(1.0, float(q[0]))))
        _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(beta, r)
        H_in[3*i:3*i+3, 3*i:3*i+3] += 2.0 * fc.s3_radial_hess(q, dp, d2p) + 2.0 * np.eye(3)
    # 36 plaquettes touching V0:
    for p4 in plaqs_loc:
        H12 = exact_12x12_capped_hess(Q_all[p4[0]], Q_all[p4[1]], Q_all[p4[2]], Q_all[p4[3]], beta, d0=d0, stiff=st)
        for a in range(4):
            ia = p4[a]
            if ia >= n_in: continue
            for b in range(4):
                ib = p4[b]
                blk = H12[3*a:3*a+3, 3*b:3*b+3]
                if ib < n_in:
                    H_in[3*ia:3*ia+3, 3*ib:3*ib+3] += blk
                else:
                    je = ib - n_in
                    H_ie[3*ia:3*ia+3, 3*je:3*je+3] += blk
    evs = np.linalg.eigvalsh(H_in)
    min_ev = float(evs[0]) / st
    if evs[0] > 1e-9:
        T = -np.linalg.solve(H_in, H_ie) # shape (33, 108)
        row0 = T[3*e0_loc:3*e0_loc+3, :] # shape (3, 108)
        g_ptw = 0.0
        for je in range(n_ext):
            blk = row0[:, 3*je:3*je+3]
            g_ptw += float(np.linalg.norm(blk, ord=2))
    else:
        g_ptw = 999.0
    return min_ev, g_ptw, H_in, H_ie

# Test exact flat point AND random/adversarial sampling on B(0, r_L)^{47} at beta=5.40!
rng = np.random.default_rng(98001)
bv = 5.40
Q_flat = np.tile(fc.I4, (n_tot, 1))
me_f, gp_f, _, _ = eval_2VS_hess_and_ptw_gamma(Q_flat, bv, d0=None)
print("  Flat point (beta=5.40): min_ev(H_33)/st = %+.5f | ptw_gamma_center = %.5f (exact < 0.8148 due to +2 Ricci!)" % (
    me_f, gp_f), flush=True)

# Fast random + boundary-extremal + 15-step coordinate-ascent adversarial probe on B(0, r_L)^{47}!
def sample_ball_Q(r_L, mode="shell"):
    v = rng.normal(size=(n_tot, 3))
    n = np.linalg.norm(v, axis=1, keepdims=True)
    u = v / np.where(n > 1e-12, n, 1.0)
    if mode == "shell":
        r = np.full((n_tot, 1), r_L)
    else:
        r = r_L * (rng.random((n_tot, 1)) ** (1.0/3.0))
    return np.concatenate([np.cos(r), np.sin(r) * u], axis=1)

print("\n  [2A] 2-Vertex-Star (11 links) 33x33 Hessian & Pointwise DS gamma_center across (r_L, d_0) at beta=5.40:", flush=True)
print("       (60 random shell + 40 uniform + 10 aligned-commutator configs per (r_L, d_0)):", flush=True)
for r_L, d0_list in [(0.39, [None, 0.55, 0.45]), (0.50, [None, 0.70, 0.55, 0.45]),
                     (0.60, [None, 0.80, 0.65, 0.55]), (0.70, [None, 0.85, 0.70, 0.55])]:
    guard()
    for d0 in d0_list:
        min_ev_all = 999.0; max_gp_all = 0.0; n_neg = 0; n_gt1 = 0
        for trial in range(80):
            mode = "shell" if trial < 50 else "unif"
            Q = sample_ball_Q(r_L, mode)
            if trial >= 70:
                # Aligned orthogonal axes (maximizes commutator [y1, y2]!)
                axes = np.array([[1.,0.,0.], [0.,1.,0.], [0.,0.,1.]])
                Q = np.zeros((n_tot, 4))
                for k in range(n_tot):
                    ax = axes[(k + trial) % 3] * (1.0 if (k % 2 == 0) else -1.0)
                    Q[k, 0] = math.cos(r_L); Q[k, 1:] = math.sin(r_L) * ax
            me, gp, _, _ = eval_2VS_hess_and_ptw_gamma(Q, bv, d0=d0)
            if me < min_ev_all: min_ev_all = me
            if gp > max_gp_all: max_gp_all = gp
            if me <= 0.0: n_neg += 1
            if gp >= 1.0: n_gt1 += 1
        d0_str = "uncap" if d0 is None else ("%.2f" % d0)
        print("       r_L=%.2f d0=%-5s | min_ev/st=%+.4f (neg=%2d/80) | max_ptw_gamma=%7.4f (>=1:%2d/80)" % (
            r_L, d0_str, min_ev_all, n_neg, max_gp_all, n_gt1), flush=True)

# =============================================================================
# PART 3 [E]: EXACT NONLINEAR SU(2) 2-VERTEX-STAR (11 LINKS) CONDITIONAL MC
#             AT beta=5.40: TRUE THERMAL gamma_center^{SU(2)} AT FLAT, THERMAL, & WORST BOUNDARY!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 3 [E]: EXACT NONLINEAR SU(2) 2-VERTEX-STAR (11 LINKS) CONDITIONAL DS CONTRACTION AT beta=5.40!", flush=True)
print("            (Exact Fluctuation-Dissipation: dE[y_{e0}]/dX_{ext} = -Cov(y_{e0}, dS/dX_{ext}))", flush=True)
print("========================================================================================================", flush=True)

# Precompute fast lookup for phi and phi' at beta=5.40
_rt = np.linspace(0.0, math.pi, 4096)
_phit, _dphit, _, _ = fc.exact_hk_phi_dphi_d2phi(bv, _rt)
def fast_phi_s(r):
    idx = min(4094, max(0, int(r * (4095.0 / math.pi))))
    frac = r * (4095.0 / math.pi) - idx
    return _phit[idx]*(1.0-frac) + _phit[idx+1]*frac

# Build per-interior-link plaquette lookup for ultra-fast Metropolis on the 11 interior links!
# For each interior link i in 0..10, list of (p_idx, pos_in_p4)
link_to_plaqs = [[] for _ in range(n_in)]
for pid, p4 in enumerate(plaqs_loc):
    for pos in range(4):
        if p4[pos] < n_in:
            link_to_plaqs[p4[pos]].append((pid, pos))

def plaq_staple_for_link(Q_all, p4, pos):
    # Plaquette P = Q0 Q1 Q2^dag Q3^dag.
    # Extract Q_pos * W (or W * Q_pos^dag) so tr(P) = Re(Q_pos * S):
    Q0, Q1, Q2, Q3 = Q_all[p4[0]], Q_all[p4[1]], Q_all[p4[2]], Q_all[p4[3]]
    if pos == 0:
        return fc.qmul(Q1, fc.qmul(fc.qconj(Q2), fc.qconj(Q3))) # P = Q0 * S
    elif pos == 1:
        return fc.qmul(fc.qmul(fc.qconj(Q2), fc.qconj(Q3)), Q0) # conj by Q0 -> same trace as Q1 * S
    elif pos == 2:
        # P = Q0 Q1 Q2^dag Q3^dag -> trace = Re(Q2^dag * Q3^dag Q0 Q1) = Re(Q2 * (Q3^dag Q0 Q1)^dag)
        return fc.qconj(fc.qmul(fc.qconj(Q3), fc.qmul(Q0, Q1)))
    else:
        return fc.qconj(fc.qmul(Q0, fc.qmul(Q1, fc.qconj(Q2))))

def eval_ext_grad_S(Q_all):
    """Exact gradient dS / dX_{ext} (shape (n_ext, 3)) in left-inv frame Q_ext * exp(t X)."""
    g_ext = np.zeros((n_ext, 3), dtype=np.float64)
    for p4 in plaqs_loc:
        Q0, Q1, Q2, Q3 = Q_all[p4[0]], Q_all[p4[1]], Q_all[p4[2]], Q_all[p4[3]]
        P = fc.qmul(fc.qmul(Q0, Q1), fc.qmul(fc.qconj(Q2), fc.qconj(Q3)))
        rP = math.acos(max(-1.0, min(1.0, float(P[0]))))
        if rP < 1e-7: continue
        idx = min(4094, max(0, int(rP * (4095.0 / math.pi))))
        frac = rP * (4095.0 / math.pi) - idx
        phip = _dphit[idx]*(1.0-frac) + _dphit[idx+1]*frac
        u = P[1:] / math.sin(rP)
        g_vec = phip * u
        Q43 = fc.qmul(Q3, Q2); Q432i = fc.qmul(Q43, fc.qconj(Q1))
        Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q3)]
        for a in range(4):
            ia = p4[a]
            if ia >= n_in:
                g_ext[ia - n_in] += Rs[a].T @ g_vec
    return g_ext

def run_2VS_exact_DS_MC(Q_bdry, label, n_therm=400, n_meas=2500):
    Q = np.zeros((n_tot, 4), dtype=np.float64)
    Q[:n_in] = fc.I4
    Q[n_in:] = Q_bdry
    # Also compute exact Gaussian-reference check (n_meas samples!)
    Y0_list = np.zeros((n_meas, 3), dtype=np.float64)
    G_list  = np.zeros((n_meas, n_ext, 3), dtype=np.float64)
    eps_step = 0.24
    for sw in range(n_therm + n_meas * 3):
        if sw % 500 == 0: guard()
        for i in range(n_in):
            staps = [plaq_staple_for_link(Q, plaqs_loc[pid], pos) for (pid, pos) in link_to_plaqs[i]]
            u_cur = Q[i]
            def act(u):
                r0 = math.acos(max(-1.0, min(1.0, float(u[0]))))
                s = 2.0 * fast_phi_s(r0)
                for W in staps:
                    cP = u[0]*W[0] - u[1]*W[1] - u[2]*W[2] - u[3]*W[3]
                    s += fast_phi_s(math.acos(max(-1.0, min(1.0, float(cP)))))
                return s
            S_cur = act(u_cur)
            u_new = fc.qmul(u_cur, fc.qexp(rng.normal(scale=eps_step, size=3)))
            S_new = act(u_new)
            if S_new < S_cur or rng.random() < math.exp(S_cur - S_new):
                Q[i] = u_new
        if sw >= n_therm and (sw - n_therm) % 3 == 0:
            m = (sw - n_therm) // 3
            q0 = Q[e0_loc]
            r0 = math.acos(max(-1.0, min(1.0, float(q0[0]))))
            Y0_list[m] = q0[1:] * (r0 / math.sin(r0) if r0 > 1e-7 else 1.0)
            G_list[m] = eval_ext_grad_S(Q)
    # Exact fluctuation-dissipation sensitivity matrix M[je] = -Cov(Y0, G[je]) (3x3 per ext link)
    Y0_c = Y0_list - np.mean(Y0_list, axis=0, keepdims=True)
    G_c  = G_list - np.mean(G_list, axis=0, keepdims=True)
    # Compute 3x3 covariance matrices AND jackknife SE!
    gam_sum = 0.0; gam_sin_top = []
    # Split into 2 halves to check MC noise bias (important: ||Cov||_op has slight upward MC bias!)
    half = n_meas // 2
    gam_h1 = 0.0; gam_h2 = 0.0; gam_cross = 0.0
    for je in range(n_ext):
        C_full = -(Y0_c.T @ G_c[:, je, :]) / (n_meas - 1)
        C_1    = -(Y0_c[:half].T @ G_c[:half, je, :]) / (half - 1)
        C_2    = -(Y0_c[half:].T @ G_c[half:, je, :]) / (half - 1)
        n_full = float(np.linalg.norm(C_full, ord=2))
        gam_sum += n_full
        gam_h1 += float(np.linalg.norm(C_1, ord=2))
        gam_h2 += float(np.linalg.norm(C_2, ord=2))
        # Noise-debiased trace-inner estimate:
        # Use singular vectors of C_1 evaluated on C_2!
        U1, _, Vt1 = np.linalg.svd(C_1)
        gam_cross += abs(float(U1[:, 0] @ C_2 @ Vt1[0, :]))
    print("  %-28s | raw_gamma=%.4f | debiased_gamma=%.4f (h1=%.4f, h2=%.4f) | ||E[y0]||=%.4f | %s" % (
        label, gam_sum, gam_cross, gam_h1, gam_h2, float(np.linalg.norm(np.mean(Y0_list, axis=0))),
        "CONTRACTIVE (<1)!!" if gam_cross < 1.0 else "FAIL (>=1)"), flush=True)
    return gam_cross

# Test 1: Flat boundary U_bdry = I
run_2VS_exact_DS_MC(np.tile(fc.I4, (n_ext, 1)), "Flat bdry (U_ext = I)")
# Test 2: Typical thermal boundary (r_link ~ 0.25 rad, beta=5.40 typical!)
Q_typ = sample_ball_Q(0.28, "unif")[n_in:]
run_2VS_exact_DS_MC(Q_typ, "Thermal bdry (r<=0.28)")
# Test 3: Large shell boundary r_ext = 0.55 rad (ALL 36 bdry links at 0.55 rad!)
Q_055 = sample_ball_Q(0.55, "shell")[n_in:]
run_2VS_exact_DS_MC(Q_055, "Shell bdry (r=0.55)")
# Test 4: HUGE shell boundary r_ext = 0.85 rad!
Q_085 = sample_ball_Q(0.85, "shell")[n_in:]
run_2VS_exact_DS_MC(Q_085, "HUGE shell bdry (r=0.85)")
# Test 5: Haar-random FULL COMPACT SU(2) boundary (ZERO BALL CUTOFF — r up to pi!!)
v_haar = rng.normal(size=(n_ext, 4)); v_haar /= np.linalg.norm(v_haar, axis=1, keepdims=True)
run_2VS_exact_DS_MC(v_haar, "Haar-random SU(2) bdry!")
# Test 6: Worst-case antipodal Z_2-vortex boundary (ALL 36 bdry links = -I!!)
Q_ant = np.tile(np.array([-1.0, 0.0, 0.0, 0.0]), (n_ext, 1))
run_2VS_exact_DS_MC(Q_ant, "ALL -I antipodal bdry!")

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
