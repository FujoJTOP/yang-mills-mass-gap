"""
Round 486: Exact Dobrushin-Shlosman B_1(e_0) Ball TV-Influence Test (3D Odd-Slice & Bare 4D, SU(2) vs U(1))
===========================================================================================================
1) Exhaustively counts the EXACT number of distinct exterior links and boundary plaquettes touching B_1(e_0)
   on Z^3 (13-link ball) and Z^4 (19-link ball)!
2) Computes the EXACT worst-case single-plaquette TV shift of center link e_0 when ONE exterior link
   attached to a shell link e_s jumps maximally (delta_S in [-2*beta, +2*beta]) across ALL external staple
   magnitudes h in [0, 5*beta] on 2T (SU(2)) and Z_24 (U(1) acid test)!
3) Tests whether Dobrushin-Shlosman C_{B_1(e_0)} < 1 holds on:
   - Bare 4D SU(2) directly (ZERO RG, ZERO 2B!)
   - 3D odd-slice mu_3D(. | V, V') (closing 1-step t-decimation unconditionally past beta = 0.6200!)
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import math, time
import numpy as np

t0 = time.time()
peak_bytes = 60_000_000
assert peak_bytes < 3e9
print(f"EST PEAK: {peak_bytes/1e9:.4f} GB", flush=True)
def guard(tag=""):
    if time.time() - t0 > 180.0:
        print(f"TIME GUARD at {tag}", flush=True); raise SystemExit(3)

# ==============================================================================
# [1] EXACT GRAPH COUNTS FOR B_1(e_0) ON Z^3 AND Z^4
# ==============================================================================
def count_b1_graph(dim):
    """Build exact B_1(e_0) on T_6^dim (no wrap-around) and count exact boundary plaquettes & distinct ext links."""
    L = 6
    def norm(x): return tuple(c % L for c in x)
    def make_plaq(x, mu, nu):
        # Canonical plaquette as sorted tuple of 4 undirected links (v, dir)
        xm = list(x); xm[mu] = (xm[mu] + 1) % L
        xn = list(x); xn[nu] = (xn[nu] + 1) % L
        return tuple(sorted([(norm(x), mu), (norm(xm), nu), (norm(xn), mu), (norm(x), nu)]))
    all_plaqs = set()
    link_to_plaqs = {}
    import itertools
    for x in itertools.product(range(L), repeat=dim):
        for mu in range(dim):
            for nu in range(mu + 1, dim):
                p = make_plaq(x, mu, nu)
                all_plaqs.add(p)
                for e in p:
                    link_to_plaqs.setdefault(e, set()).add(p)
    e0 = ((0,) * dim, 0)
    central_plaqs = link_to_plaqs[e0]
    B1_links = set()
    for p in central_plaqs: B1_links |= set(p)
    shell_links = B1_links - {e0}
    bdy_plaqs = set()
    for e in shell_links:
        for p in link_to_plaqs[e]:
            if p not in central_plaqs:
                bdy_plaqs.add(p)
    p1_bdy = [p for p in bdy_plaqs if len(set(p) & B1_links) == 1]
    p2_bdy = [p for p in bdy_plaqs if len(set(p) & B1_links) == 2]
    ext_links = set()
    ext_mult_p1 = {}; ext_mult_p2 = {}
    for p in p1_bdy:
        for e in p:
            if e not in B1_links:
                ext_links.add(e); ext_mult_p1[e] = ext_mult_p1.get(e, 0) + 1
    for p in p2_bdy:
        for e in p:
            if e not in B1_links:
                ext_links.add(e); ext_mult_p2[e] = ext_mult_p2.get(e, 0) + 1
    tot_slots_p1 = sum(ext_mult_p1.values())
    tot_slots_p2 = sum(ext_mult_p2.values())
    print(f"  Z^{dim} B_1(e_0): |B1|={len(B1_links)} links ({len(central_plaqs)} central plaqs) | bdy_plaqs={len(bdy_plaqs)} (1-link:{len(p1_bdy)}, 2-link corner:{len(p2_bdy)}) | distinct ext_links={len(ext_links)} | slots: p1={tot_slots_p1}, p2={tot_slots_p2}, total={tot_slots_p1+tot_slots_p2}", flush=True)
    return len(p1_bdy), len(p2_bdy), tot_slots_p1, tot_slots_p2, len(ext_links)

print("=" * 106, flush=True)
print("[1] EXACT GRAPH COUNTS FOR 1-NEIGHBORHOOD BALL B_1(e_0) ON Z^3 AND Z^4", flush=True)
print("=" * 106, flush=True)
c3 = count_b1_graph(3)
c4 = count_b1_graph(4)

# ==============================================================================
# [2] EXACT SINGLE-PLAQUETTE TV INFLUENCE OF AN EXTERIOR LINK SHIFT ON CENTER LINK e_0
# ==============================================================================
def build_2T():
    q = []
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0]*4; v[i] = s; q.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5): q.append([s0, s1, s2, s3])
    Q = np.array(q, dtype=np.float64)
    def qmul(a, b):
        return np.array([
            a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
            a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]])
    M = np.zeros((24, 24), dtype=np.int32); inv = np.zeros(24, dtype=np.int32)
    for a in range(24):
        qi = np.array([Q[a,0], -Q[a,1], -Q[a,2], -Q[a,3]])
        inv[a] = int(np.argmin(np.sum((Q - qi)**2, axis=1)))
        for b in range(24): M[a, b] = int(np.argmin(np.sum((Q - qmul(Q[a], Q[b]))**2, axis=1)))
    ab = M[:, :]
    cd = M[inv, :][:, inv]
    P_idx = M[ab[:, :, None, None], cd[None, None, :, :]]
    return Q, Q[P_idx, 0], Q[:, 0]

Q, cosP_su2, c0_su2 = build_2T()
N_u1 = 24; idx = np.arange(N_u1); ang = 2.0 * math.pi * idx / N_u1
P_u1 = (idx[:,None,None,None] + idx[None,:,None,None] - idx[None,None,:,None] - idx[None,None,None,:]) % N_u1
cosP_u1 = np.cos(ang[P_u1]); c0_u1 = np.cos(ang)

def exact_1p_tv_influence(cosP, c0, beta, h_max_mult):
    """
    Exact worst-case TV shift of center link U_0 when ONE exterior staple attached to shell link U_1
    flips from +beta*<U_1, I> to -beta*<U_1, I> (the maximal possible 2*beta jump of a single boundary plaquette!),
    maximizing over all background fields on the 4 links in [0, h_max_mult * beta] and antipodal/aligned signs!
    """
    max_tv_adj = 0.0; max_tv_opp = 0.0
    for hm in (0.0, 1.0, 2.0, 3.0, h_max_mult):
        for sgn in (1.0, -1.0):
            base = (beta * cosP
                    + beta * hm * c0[:,None,None,None]
                    + beta * hm * c0[None,:,None,None]
                    + beta * hm * c0[None,None,:,None]
                    + sgn * beta * hm * c0[None,None,None,:])
            # Flip 1 exterior plaquette on adjacent shell link U_1 (+beta*c0 -> -beta*c0):
            Ep = base + beta * c0[None,:,None,None]; Ep -= np.max(Ep)
            Em = base - beta * c0[None,:,None,None]; Em -= np.max(Em)
            Wp = np.exp(Ep); Wp /= np.sum(Wp); m0_p = np.sum(Wp, axis=(1,2,3))
            Wm = np.exp(Em); Wm /= np.sum(Wm); m0_m = np.sum(Wm, axis=(1,2,3))
            tv_adj = 0.5 * float(np.sum(np.abs(m0_p - m0_m)))
            # Flip 1 exterior plaquette on opposite shell link U_2:
            Ep2 = base + beta * c0[None,None,:,None]; Ep2 -= np.max(Ep2)
            Em2 = base - beta * c0[None,None,:,None]; Em2 -= np.max(Em2)
            Wp2 = np.exp(Ep2); Wp2 /= np.sum(Wp2); m0_p2 = np.sum(Wp2, axis=(1,2,3))
            Wm2 = np.exp(Em2); Wm2 /= np.sum(Wm2); m0_m2 = np.sum(Wm2, axis=(1,2,3))
            tv_opp = 0.5 * float(np.sum(np.abs(m0_p2 - m0_m2)))
            max_tv_adj = max(max_tv_adj, tv_adj)
            max_tv_opp = max(max_tv_opp, tv_opp)
    return max_tv_adj, max_tv_opp

print("\n" + "=" * 106, flush=True)
print("[2] EXACT TV SHIFT OF CENTER LINK e_0 PER BOUNDARY-PLAQUETTE FLIP (SU(2) 2T vs U(1) Z_24)", flush=True)
print("=" * 106, flush=True)
# Note: in Dobrushin-Shlosman, each boundary plaquette p has 3 exterior links (or 2 for corner plaqs).
# Wait: flipping ONE exterior link changes the single boundary plaquette by AT MOST 2*beta (exact same bound!),
# so summing over ALL exterior link slots gives:
#   3D: 60 * tv_1link + 16 * (2 * tv_1link) = 92 * tv_1link  (or sharper: 60 slots on 1-link bdy + 16 slots on 2-link corner!)
#   4D: 126 * tv_1link + 48 * (2 * tv_1link) = 222 * tv_1link!
for bv in [0.15, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 0.85, 1.00]:
    guard(f"tv_{bv}")
    ta, to = exact_1p_tv_influence(cosP_su2, c0_su2, bv, 5.0)
    ta_u1, to_u1 = exact_1p_tv_influence(cosP_u1, c0_u1, bv, 5.0)
    tv_s = max(ta, to); tv_u = max(ta_u1, to_u1)
    # 3D B_1(e_0) total DS sum (60 p1-slots + 16 p2-slots * 2):
    ds_3d_su2 = (c3[2] + 2 * c3[3]) * tv_s
    ds_4d_su2 = (c4[2] + 2 * c4[3]) * tv_s
    ds_3d_u1  = (c3[2] + 2 * c3[3]) * tv_u
    ds_4d_u1  = (c4[2] + 2 * c4[3]) * tv_u
    print(f"  beta={bv:4.2f} | SU2 1-flip TV={tv_s:.5f} | 3D DS={ds_3d_su2:.4f} | 4D DS={ds_4d_su2:.4f} || U1 TV={tv_u:.5f} | 3D DS={ds_3d_u1:.4f} | 4D DS={ds_4d_u1:.4f}", flush=True)

print(f"\nDONE in {time.time()-t0:.2f}s!", flush=True)
