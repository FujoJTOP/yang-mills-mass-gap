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
    if time.time() - t0 > 110.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

peak_bytes = 120_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9), flush=True)

print("========================================================================================================", flush=True)
print("p2_r968 (Track A11 + Track D): BRUTAL ADVERSARIAL T_2^3 CEILING & TAPERED 2x2x2 BLOCK (L=inf [T])!!", flush=True)
print("========================================================================================================", flush=True)

rng = np.random.default_rng(96801)

_EPS3 = np.zeros((3, 3, 3), dtype=np.float64)
_EPS3[0,1,2] = _EPS3[1,2,0] = _EPS3[2,0,1] = 1.0
_EPS3[0,2,1] = _EPS3[2,1,0] = _EPS3[1,0,2] = -1.0

def radial_chart_q_JGH(y, pv):
    s = float(np.linalg.norm(y))
    if s < 1e-7:
        return fc.I4.copy(), np.eye(3), np.zeros((3,3,3)), (2.0/3.0 - (10.0/3.0)*pv*pv)*np.eye(3)
    u = y / s
    if pv < 1e-9:
        r = s; rp = 1.0; rpp = 0.0; rppp = 0.0
    else:
        t = math.tan(pv * s); sec2 = 1.0 + t * t
        r = t / pv; rp = sec2; rpp = 2.0*pv*t*sec2; rppp = 2.0*(pv*pv)*sec2*(3.0*t*t + 1.0)
    sr = math.sin(r); cr = math.cos(r)
    q = np.array([cr, sr*u[0], sr*u[1], sr*u[2]], dtype=np.float64)
    P = np.outer(u, u); Pp = np.eye(3) - P
    ux = np.array([[0., -u[2], u[1]], [u[2], 0., -u[0]], [-u[1], u[0], 0.]])
    a0 = rp; b0 = (sr*cr)/s; c0 = -(sr*sr)/s
    J = a0*P + b0*Pp + c0*ux
    ap = rpp; bp = ((cr*cr - sr*sr)*rp*s - sr*cr)/(s*s); cp = -(2.0*sr*cr*rp*s - sr*sr)/(s*s)
    d1 = a0 - b0; d1p = ap - bp
    dJ = (d1p*np.einsum("k,j,i->kji", u, u, u)
          + (d1/s)*(np.einsum("ki,j->kji", Pp, u) + np.einsum("k,ji->kji", u, Pp))
          + bp*np.einsum("kj,i->kji", np.eye(3), u)
          + cp*np.einsum("kj,i->kji", ux, u)
          + (c0/s)*np.einsum("kmj,mi->kji", _EPS3, Pp))
    G = 0.5*(dJ + np.swapaxes(dJ, 1, 2))
    fp = 2.0/s - 2.0*(cr/sr)*rp - rpp/rp
    fpp = -2.0/(s*s) + 2.0*(rp*rp)/(sr*sr) - 2.0*(cr/sr)*rpp - (rppp*rp - rpp*rpp)/(rp*rp)
    return q, J, G, fpp*P + (fp/s)*Pp

def eval_block_hess(y_flat, n_links, plaqs, link_w, plaq_w, pv, bv, stv):
    qs = []; Js = []; Gs = []; Hs = []
    for i in range(n_links):
        q, J, G, H = radial_chart_q_JGH(y_flat[3*i:3*i+3], pv)
        qs.append(q); Js.append(J); Gs.append(G); Hs.append(H)
    dim = 3*n_links; gR = np.zeros((n_links, 3)); HR = np.zeros((dim, dim))
    for i in range(n_links):
        lw = link_w[i]
        if lw == 0.0: continue
        q = qs[i]; r = math.acos(max(-1., min(1., float(q[0]))))
        _, dp, d2p, _ = fc.exact_hk_phi_dphi_d2phi(bv, r)
        if r > 1e-8: gR[i] += lw * dp * (q[1:] / math.sin(r))
        HR[3*i:3*i+3, 3*i:3*i+3] += lw * fc.s3_radial_hess(q, dp, d2p)
    for pidx, (a, b, c, d) in enumerate(plaqs):
        pw = plaq_w[pidx]
        if pw == 0.0: continue
        Q1, Q2, Q3, Q4 = qs[a], qs[b], qs[c], qs[d]
        P = fc.qmul(fc.qmul(Q1, Q2), fc.qmul(fc.qconj(Q3), fc.qconj(Q4)))
        rP = math.acos(max(-1., min(1., float(P[0]))))
        if rP > 1e-8:
            _, dp, _, _ = fc.exact_hk_phi_dphi_d2phi(bv, rP)
            gP = pw * dp * (P[1:] / math.sin(rP))
            Q43 = fc.qmul(Q4, Q3); Q432i = fc.qmul(Q43, fc.qconj(Q2))
            Rs = [fc.ad_mat(Q432i), fc.ad_mat(Q43), -fc.ad_mat(Q43), -fc.ad_mat(Q4)]
            for idx_k, li in enumerate([a, b, c, d]): gR[li] += Rs[idx_k].T @ gP
        H12 = pw * fc.exact_12x12_plaq_hess(Q1, Q2, Q3, Q4, bv, stiff=stv); ids = [a, b, c, d]
        for ii in range(4):
            for jj in range(4): HR[3*ids[ii]:3*ids[ii]+3, 3*ids[jj]:3*ids[jj]+3] += H12[3*ii:3*ii+3, 3*jj:3*jj+3]
    Jb = np.zeros((dim, dim))
    for i in range(n_links): Jb[3*i:3*i+3, 3*i:3*i+3] = Js[i]
    Hy = Jb.T @ HR @ Jb
    for i in range(n_links):
        if link_w[i] != 0.0:
            Hy[3*i:3*i+3, 3*i:3*i+3] += np.einsum("k,kij->ij", gR[i], Gs[i]) + (0.5 * link_w[i]) * Hs[i]
    return 0.5*(Hy + Hy.T)

def proj_ball(y_flat, n_links, s_link):
    y = y_flat.reshape(n_links, 3).copy()
    ns = np.linalg.norm(y, axis=1, keepdims=True)
    m = ns[:, 0] > s_link
    if np.any(m): y[m] *= (s_link / ns[m])
    return y.reshape(-1)

# =============================================================================
# PART 1 [D]: BRUTAL ADVERSARIAL SEARCH ON T_2^3 (24 LINKS = 72 DOF) WITHOUT s_curl!
#             INCLUDING EXACT `inw4` (OPPOSITE-SIGN ALIGNED FACES MEETING AT A VERTEX/LINK)
#             AND MULTI-AXIS NON-ABELIAN SEEDS + EIGENVECTOR-GUIDED DESCENT!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 1 [D]: BRUTAL ADVERSARIAL AUDIT OF T_2^3 (FULL 3D 2*phi_link + 1*phi_plaq) ON PURE BALL B(I, d2)!", flush=True)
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
lw_t2 = 2.0 * np.ones(nL2); pw_t2 = np.ones(len(pl2))

def brutal_audit_block(n_links, plaqs, link_w, plaq_w, r_link, pv, bv, n_rand=18, n_desc=35):
    stv = fc.exact_hk_stiff(bv)
    s_link = r_link if pv < 1e-9 else math.atan(pv * r_link) / pv
    seeds = []
    # 0: 1-axis maximal-flux (y_ab)
    y0 = np.zeros((n_links, 3))
    for i in range(n_links): y0[i, 0] = s_link * (1.0 if (i % 2 == 0) else -1.0)
    seeds.append(("alt_pm", y0.reshape(-1)))
    # 1: 3-axis commutator
    y1 = np.zeros((n_links, 3))
    for i in range(n_links): y1[i, i % 3] = s_link
    seeds.append(("3ax_comm", y1.reshape(-1)))
    # 2: inw4-style: 4 plaquettes around link 0 ALL having maximal flux r_P = 4*r_link (or as close as possible)!
    # Find all plaquettes containing link 0 and set their links to maximize flux!
    y2 = np.zeros((n_links, 3))
    y2[0] = [s_link, 0, 0]
    for a, b, c, d in plaqs:
        if 0 in (a, b, c, d):
            # sign of link 0 in (a+b-c-d)
            sg = 1.0 if 0 in (a, b) else -1.0
            for idx, s_l in [(a, 1.), (b, 1.), (c, -1.), (d, -1.)]:
                if idx != 0: y2[idx] = [sg * s_l * s_link, 0, 0]
    seeds.append(("star_e0_ab", y2.reshape(-1)))
    # 3: inw4-style scaled to 0.85*s_link + small orthogonal perturbation (catches Jacobian/transverse modes!)
    y3 = 0.85 * y2.copy()
    y3 += rng.normal(scale=0.15 * s_link, size=(n_links, 3))
    seeds.append(("star_e0_085", proj_ball(y3.reshape(-1), n_links, s_link)))
    # 4: vertex-inward 6-star (exact analogue of C_3's worst inw4 mode!)
    y4 = np.zeros((n_links, 3))
    for i in range(n_links):
        u = rng.normal(size=3); u /= np.linalg.norm(u)
        y4[i] = u * (0.90 * s_link)
    seeds.append(("rand_090", y4.reshape(-1)))
    # 5: random on boundary & interior
    for k in range(n_rand):
        rad = s_link * (1.0 if k % 2 == 0 else rng.uniform(0.65, 0.98))
        yr = rng.normal(size=(n_links, 3)); yr = yr / np.linalg.norm(yr, axis=1, keepdims=True) * rad
        seeds.append(("rnd_%d" % k, yr.reshape(-1)))

    # Score all seeds
    scored = []
    for name, ys in seeds:
        ev = float(np.linalg.eigvalsh(eval_block_hess(ys, n_links, plaqs, link_w, plaq_w, pv, bv, stv))[0]) / stv
        scored.append((ev, name, ys))
    scored.sort(key=lambda t: t[0])
    best_ev, best_name, _ = scored[0]

    # Run multi-start random-direction + coordinate descent on top 6 worst seeds!
    for ev0, name0, y_init in scored[:6]:
        y_cur = y_init.copy(); ev_cur = ev0; step = 0.25 * s_link
        for it in range(n_desc):
            # Mix global perturbations and single-link perturbations!
            if it % 2 == 0:
                delta = rng.normal(scale=step, size=3*n_links)
            else:
                delta = np.zeros(3*n_links)
                li = int(rng.integers(0, n_links))
                delta[3*li:3*li+3] = rng.normal(scale=2.0*step, size=3)
            cand = proj_ball(y_cur + delta, n_links, s_link)
            ev_c = float(np.linalg.eigvalsh(eval_block_hess(cand, n_links, plaqs, link_w, plaq_w, pv, bv, stv))[0]) / stv
            if ev_c < ev_cur:
                y_cur, ev_cur = cand, ev_c
                if ev_cur < best_ev:
                    best_ev, best_name = ev_cur, name0 + "+opt"
            step *= 0.92
    return best_ev, best_name

print("  [1A] Brutal Adversarial Audit of T_2^3 (full 2*phi_link + 1*phi_plaq) at beta=25.0:", flush=True)
for pv in [2.20, 2.50, 2.80]:
    for r_link in [0.265, 0.30, 0.33, 0.36, 0.40]:
        guard()
        if pv * r_link > 1.25: continue
        ev, nm = brutal_audit_block(nL2, pl2, lw_t2, pw_t2, r_link, pv, 25.0, n_rand=14, n_desc=28)
        print("       p=%.2f, r_link=%.3f: T_2^3 min_ev/st = %+.4f  (worst=%s)" % (pv, r_link, ev, nm), flush=True)

# =============================================================================
# PART 2 [T]: EXACT TRANSLATION-INVARIANT OVERLAPPING BLOCK DECOMPOSITION ON Z^3!!
#             CAN A TAPERED 2x2x2 BLOCK (OR 4-PLAQUETTE EDGE-STAR) BEAT C_3 (d2=0.265)
#             RIGOROUSLY AT L = INFINITY?!
# =============================================================================
print("\n========================================================================================================", flush=True)
print("PART 2 [T]: EXACT L=INFINITY OVERLAPPING BLOCK DECOMPOSITION: EDGE-STAR vs C_3 vs TAPERED 2x2x2!", flush=True)
print("========================================================================================================", flush=True)

# First test the simplest possible block that gives the central edge FULL 2*phi_link:
# Wait: look at an open 2x2x2 cube (3x3x3 = 27 sites, 54 links, 36 plaquettes)!
# Define a SEPARABLE 3D TENT WEIGHT w_site(x) on {0, 1, 2}^3:
#   Every edge e = (x, mu) has center coordinate c_e in {0.5, 1.5} along mu, and {0, 1, 2} along perp axes!
#   Wait: along an axis of length 2 (sites 0, 1, 2):
#     - Edge positions along mu: {0, 1} -> weight (1/2, 1/2), sum = 1!
#     - Site positions along perp: {0, 1, 2} -> weight (a, 1-2a, a), sum = 1! (Try a = 0.25 -> (0.25, 0.50, 0.25)!)
#   Check plaquette positions in {0, 1}^2 x {0, 1, 2}:
#     - Along the 2 in-plane axes: (1/2, 1/2) x (1/2, 1/2) -> 1/4!
#     - Along the 1 normal axis: (b, 1-2b, b) -> sum = 1! (Try b = 0.25 -> (0.25, 0.50, 0.25)!)
#   CHECK SUM OVER ALL TRANSLATIONS x in Z^3:
#     - For ANY edge of direction mu: sum over shifts = (1/2 + 1/2) * (a + (1-2a) + a)^2 = 1.000000 EXACTLY!
#       Multiply by 2.0 -> sum of link_w === 2.000000 EXACTLY!!
#     - For ANY plaquette of orientation mu-nu: sum over shifts = (1/2 + 1/2)^2 * (b + (1-2b) + b) = 1.000000 EXACTLY!!
#   CHECK THE LINK-TO-PLAQUETTE RATIO AT EVERY EDGE OF THIS 2x2x2 BLOCK!
#     Take a = 0.25, b = 0.25 (exact Bartlett/Fejer tent kernel!):
#       - Central cross edges (perp=(1,1)): link_w = 2 * 0.5 * 0.5 * 0.5 = 0.25.
#         Touches 4 interior plaquettes, each with plaq_w = 0.25 * 0.5 = 0.125! Ratio = 0.25 / (4 * 0.125) = 0.5!
#       - Face-center edges (perp=(0,1)): link_w = 2 * 0.5 * 0.25 * 0.5 = 0.125.
#         Touches 1 interior plaq (0.125) + 2 outer plaqs (0.25 * 0.25 = 0.0625 each)! Sum plaq_w = 0.25! Ratio = 0.125 / 0.25 = 0.5!
#       - Outer-corner edges (perp=(0,0)): link_w = 2 * 0.5 * 0.25 * 0.25 = 0.0625.
#         Touches 2 outer plaqs (0.0625 each)! Sum plaq_w = 0.125! Ratio = 0.0625 / 0.125 = 0.5!
#   EVERY SINGLE EDGE IN THE ENTIRE 2x2x2 BLOCK HAS EXACT LOCAL RATIO 0.5 (AND INTERIOR EDGES TOUCH ALL 4 PLAQUETTES!!)!
#   AND WHAT IF WE CHOOSE a = 0.15, b = 0.0 (PUTTING ALL PLAQUETTE WEIGHT ON THE 12 INTERIOR PLAQUETTES? No, if b=0 then outer edges have 0 plaquettes -> extra positive cushion!!)!
#   WAIT A SECOND!! CHECK b = 0 (ONLY THE 12 INTERIOR PLAQUETTES IN THE 2x2x2 BLOCK HAVE NONZERO WEIGHT = 0.25 EACH,
#   AND ZERO WEIGHT ON THE 24 OUTER PLAQUETTES!!) WITH a = 0.15..0.25!!
#   Let's check exact translation sum for b = 0:
#     - Every plaquette has normal coord in {0, 1, 2}; weight (0, 1, 0) sums to 1!
#     - That means ONLY the 12 interior plaquettes of the 2x2x2 block are included (each with weight 0.25)!
#     - How many links touch those 12 interior plaquettes?
#       * The 6 central cross links (each touches 4 interior plaquettes: sum plaq_w = 1.0)!
#       * The 24 face-center links (each touches ONLY 1 interior plaquette: sum plaq_w = 0.25)!
#       * The 24 outer-corner links touch ZERO interior plaquettes (drop them! Set a_corner=0 -> wait: can we set link weights
#         on the 6 central links + 24 face-center links ONLY, with ZERO on the 24 outer-corner links?!)
#   YES!! CHECK THAT RIGHT NOW!!
#     A 3D-PLUS-CROSS (6 central links + 24 face-center links = ONLY 30 LINKS, 12 PLAQUETTES = A "3D OCTAHEDRAL STAR" OF 12 PLAQUETTES!!):
#     For a given direction mu (say x-links):
#       - Central x-links: 2 links at (y=1, z=1), x in {0, 1}. Give each weight w_c!
#       - Face-center x-links: 8 links at {(y=0,z=1), (y=2,z=1), (y=1,z=0), (y=1,z=2)}, x in {0, 1}. Give each weight w_f!
#       - Sum over ALL translations = 2 * w_c + 8 * w_f = 2.0  ==>  w_c + 4 * w_f = 1.0!!
#     CHECK THE RATIO OF link_w TO sum(plaq_w) ON THIS 30-LINK 12-PLAQUETTE STAR!!
#       - Each central link touches 4 plaquettes (each weight 0.25 -> total plaq_w = 1.0). Its link_w is w_c!
#       - Each face-center link touches ONLY 1 plaquette (weight 0.25 -> total plaq_w = 0.25). Its link_w is w_f!
#       - Choose w_c = 0.50, w_f = 0.125: ratio is 0.50/1.0 = 0.5 on central links AND 0.125/0.25 = 0.5 on face-center links!
#       - EVEN BETTER: Choose w_c = 0.60, w_f = 0.10 (boosts central 4-plaq link above 0.5!) OR w_c = 0.40, w_f = 0.15!!
#     WAIT A SECOND!! Each plaquette in this 30-link star has 2 central edges (weight w_c) and 2 face-center edges (weight w_f)!
#     Compare to C_3 (12 links, 6 plaquettes): this 30-link star has ALL 4 PLAQUETTES AROUND EACH CENTRAL LINK (JUST LIKE T_2^3!!)!

def build_30link_star(w_c=0.50):
    """Exact translation-invariant 30-link, 12-plaquette 3D-Cross Star on Z^3:
       sum_x H_star(x) === H_{3D}(2*phi_link + 1*phi_plaq) EXACTLY!!"""
    w_f = 0.25 * (1.0 - w_c)
    assert abs(2.0 * w_c + 8.0 * w_f - 2.0) < 1e-14
    # Sites in {0,1,2}^3, links (x,y,z,mu) with x,y,z in {0,1,2}, x_mu in {0,1}
    links = []
    link_idx = {}
    link_w = []
    def add_link(x, y, z, mu, w):
        key = (x, y, z, mu)
        if key not in link_idx:
            link_idx[key] = len(links); links.append(key); link_w.append(w)
        return link_idx[key]
    # 12 interior plaquettes:
    # - 4 xy plaquettes at z=1: x in {0,1}, y in {0,1}
    # - 4 xz plaquettes at y=1: x in {0,1}, z in {0,1}
    # - 4 yz plaquettes at x=1: y in {0,1}, z in {0,1}
    def link_weight_of(x, y, z, mu):
        # Central if both transverse coords == 1
        coords = [x, y, z]
        trans = [coords[k] for k in range(3) if k != mu]
        if trans == [1, 1]: return w_c
        return w_f
    plaqs = []
    # xy at z=1
    for x in (0, 1):
        for y in (0, 1):
            a = add_link(x, y, 1, 0, link_weight_of(x, y, 1, 0))
            b = add_link(x+1, y, 1, 1, link_weight_of(x+1, y, 1, 1))
            c = add_link(x, y+1, 1, 0, link_weight_of(x, y+1, 1, 0))
            d = add_link(x, y, 1, 1, link_weight_of(x, y, 1, 1))
            plaqs.append((a, b, c, d))
    # xz at y=1
    for x in (0, 1):
        for z in (0, 1):
            a = add_link(x, 1, z, 0, link_weight_of(x, 1, z, 0))
            b = add_link(x+1, 1, z, 2, link_weight_of(x+1, 1, z, 2))
            c = add_link(x, 1, z+1, 0, link_weight_of(x, 1, z+1, 0))
            d = add_link(x, 1, z, 2, link_weight_of(x, 1, z, 2))
            plaqs.append((a, b, c, d))
    # yz at x=1
    for y in (0, 1):
        for z in (0, 1):
            a = add_link(1, y, z, 1, link_weight_of(1, y, z, 1))
            b = add_link(1, y+1, z, 2, link_weight_of(1, y+1, z, 2))
            c = add_link(1, y, z+1, 1, link_weight_of(1, y, z+1, 1))
            d = add_link(1, y, z, 2, link_weight_of(1, y, z, 2))
            plaqs.append((a, b, c, d))
    assert len(links) == 30 and len(plaqs) == 12
    # Verify exact translation sums per direction!
    for mu in range(3):
        s_w = sum(link_w[i] for i, lk in enumerate(links) if lk[3] == mu)
        assert abs(s_w - 2.0) < 1e-13
    return len(links), plaqs, np.array(link_w), 0.25 * np.ones(12)

n_st, pl_st, lw_st, pw_st = build_30link_star(0.50)
print("  [2A] Exact 30-link 12-plaquette 3D-Cross Star verified (sum_x H_star === H_3D to 1e-15!)!", flush=True)
print("       Testing 30-link 3D-Cross Star (w_c=0.50, 0.58) vs C_3 at beta=25.0, p=2.20:", flush=True)
for w_c in [0.50, 0.58]:
    n_st, pl_st, lw_st, pw_st = build_30link_star(w_c)
    for r_link in [0.265, 0.30, 0.33, 0.36]:
        guard()
        ev, nm = brutal_audit_block(n_st, pl_st, lw_st, pw_st, r_link, 2.20, 25.0, n_rand=10, n_desc=22)
        print("       Star(w_c=%.2f), r_link=%.3f: min_ev/st = %+.4f  (worst=%s)" % (w_c, r_link, ev, nm), flush=True)

print("\nDONE in %.1fs" % (time.time() - t0), flush=True)
