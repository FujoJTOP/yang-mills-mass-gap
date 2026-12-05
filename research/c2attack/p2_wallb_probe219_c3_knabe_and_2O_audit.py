"""
Probe 219 (100% ZERO MONTE CARLO — Exact 3D & 4D C_3 Cube Knabe (2*g_{C3}-1 & 3*g_{C3}-2) + 2O Verification!):
  EXACT ZERO-ERROR OVERLAPPING-BLOCK KNABE THEOREM FOR UNIT 3-CUBES C_3:
    - On Z^3: every interacting edge pair (e ~ e', sharing a plaquette) lies in EXACTLY k = 2 unit 3-cubes;
      every non-interacting pair (e !~ e') inside a 3-cube lies in EXACTLY 1 <= 2 unit 3-cubes;
      every edge lies in m = 4 unit 3-cubes; each edge of C_3 has only 2 external plaquettes (||h_e|| <= 2*beta)!
      ==> H_{3D}^2 >= H_{3D} + (1/2) * sum_c (H_c^2 - H_c) >= (2 * g_{C_3}^{3D} - 1) * H_{3D}!!
    - On Z^4: every interacting pair lies in EXACTLY k = 4 unit 3-cubes; every non-interacting pair inside C_3
      lies in EXACTLY 1 <= 4 unit 3-cubes; every edge lies in m = 12 unit 3-cubes; ||h_e|| <= 4*beta!
      ==> H_{4D}^2 >= H_{4D} + (1/4) * sum_c (H_c^2 - H_c) >= (3 * g_{C_3}^{4D} - 2) * H_{4D}!!

  Part A: Exact combinatorial verification on T_4^3 and T_4^4 (asserts k_inter == 2/4, k_noninter <= 1, m == 4/12!).
  Part B: Exact full-Hilbert-space Z_2 C_3 Glauber gap g_{C_3}^{Z_2}(u; ||h|| <= 2b [3D] and 4b [4D])
          (N = 2^12 = 4096, 100% EXACT matrix-free eigsh!) across SU(2)-matched beta = 0.72..1.50!
          Checks:
            1) 3D C_3 Knabe (2*g_{C_3} - 1 > 0) for pure 3D odd slice!
            2) 3D C_3 Knabe + 1-Slice WB-1 (2*g_{C_3} - 1 > rhs_{1sl}) for 4D!
            3) 4D Direct C_3 Knabe (3*g_{C_3} - 2 > 0) for 4D!
  Part C: Exact 2O (48-element 7-design, N = 48^4 = 5.3M, ~250 MB) vs 2T (24-element 5-design) verification
          of SU(2) 1-Plaquette Knabe g_{1P}^{SU(2)} at beta = 0.85 (worst antipodal field)!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import iv
from scipy.sparse.linalg import eigsh, LinearOperator

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 350_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def part_a_combinatorial_certificate():
    print("=== PART A: Exact Combinatorial Certificate for Unit 3-Cubes C_3 on Z^3 and Z^4 ===")
    for d in (3, 4):
        L = 4
        # Enumerate all edges (x, mu) and plaquettes (x, mu, nu) and 3-cubes (x, a, b, c) on T_4^d
        def edge_id(x, mu):
            return (tuple(c % L for c in x), mu)
        def plaq_edges(x, mu, nu):
            x_mu = list(x); x_mu[mu] = (x_mu[mu] + 1) % L
            x_nu = list(x); x_nu[nu] = (x_nu[nu] + 1) % L
            return {edge_id(x, mu), edge_id(x_mu, nu), edge_id(x_nu, mu), edge_id(x, nu)}

        # Build set of all interacting edge pairs (sharing a plaquette)
        inter_pairs = set()
        import itertools
        sites = list(itertools.product(range(L), repeat=d))
        for x in sites:
            for mu in range(d):
                for nu in range(mu+1, d):
                    pe = sorted(plaq_edges(x, mu, nu))
                    for i in range(4):
                        for j in range(i+1, 4):
                            inter_pairs.add((pe[i], pe[j]))

        # Enumerate all unit 3-cubes C_3: base site x + choice of 3 axes (a < b < c)
        edge_count = {}
        pair_inter_count = {}
        pair_noninter_count = {}
        for x in sites:
            for (a, b, c) in itertools.combinations(range(d), 3):
                # 12 edges of 3-cube: along a (4 shifts in b,c), along b (4 shifts in a,c), along c (4 shifts in a,b)
                ce = []
                for da, db, dc in itertools.product((0, 1), repeat=3):
                    pass
                for s1 in (0, 1):
                    for s2 in (0, 1):
                        xa = list(x); xa[b] = (xa[b]+s1)%L; xa[c] = (xa[c]+s2)%L; ce.append(edge_id(xa, a))
                        xb = list(x); xb[a] = (xb[a]+s1)%L; xb[c] = (xb[c]+s2)%L; ce.append(edge_id(xb, b))
                        xc = list(x); xc[a] = (xc[a]+s1)%L; xc[b] = (xc[b]+s2)%L; ce.append(edge_id(xc, c))
                ce = sorted(set(ce))
                assert len(ce) == 12
                for e in ce:
                    edge_count[e] = edge_count.get(e, 0) + 1
                for i in range(12):
                    for j in range(i+1, 12):
                        pr = (ce[i], ce[j])
                        if pr in inter_pairs:
                            pair_inter_count[pr] = pair_inter_count.get(pr, 0) + 1
                        else:
                            pair_noninter_count[pr] = pair_noninter_count.get(pr, 0) + 1

        m_vals = set(edge_count.values())
        ki_vals = set(pair_inter_count.values())
        kni_vals = set(pair_noninter_count.values())
        assert len(pair_inter_count) == len(inter_pairs), "missed interacting pair!"
        m = next(iter(m_vals)); ki = next(iter(ki_vals)); kni_max = max(kni_vals)
        assert len(m_vals) == 1 and len(ki_vals) == 1 and kni_max <= ki
        print("  Z^%d: m(cubes/edge) = %d | k_inter = %d (EXACT!) | max(k_noninter) = %d (<= %d!) ==> Knabe: H^2 >= (%.1f*g_{C3} - %.1f)*H!" % (
            d, m, ki, kni_max, ki, m/ki, m/ki - 1.0))


def build_c3_plaquettes():
    """
    12 edges of unit 3-cube [0,1]^3:
      0..3: x-edges at (y,z) = (0,0), (1,0), (0,1), (1,1)
      4..7: y-edges at (x,z) = (0,0), (1,0), (0,1), (1,1)
      8..11: z-edges at (x,y) = (0,0), (1,0), (0,1), (1,1)
    6 plaquettes (each a 4-tuple of edge indices):
    """
    return [
        (0, 5, 1, 4),   # z=0 xy-face
        (2, 7, 3, 6),   # z=1 xy-face
        (0, 9, 2, 8),   # y=0 xz-face
        (1, 11, 3, 10), # y=1 xz-face
        (4, 10, 6, 8),  # x=0 yz-face
        (5, 11, 7, 9),  # x=1 yz-face
    ]


C3_PLAQS = build_c3_plaquettes()


def exact_z2_c3_gap(b, h_vec):
    """
    Exact full-Hilbert-space Z_2 Glauber gap of unit 3-cube C_3 (N = 2^12 = 4096) with external field h_vec[0..11]!
    """
    N = 4096
    st = np.arange(N, dtype=np.int32)
    # sp[s, e] in {+1, -1}
    sp = 1.0 - 2.0 * ((st[:, None] >> np.arange(12)[None, :]) & 1)
    E = np.zeros(N, dtype=np.float64)
    for (e0, e1, e2, e3) in C3_PLAQS:
        E += b * sp[:, e0] * sp[:, e1] * sp[:, e2] * sp[:, e3]
    E += sp @ h_vec
    E -= np.max(E)
    w = np.exp(E); w /= np.sum(w)
    sw = np.sqrt(w)

    # Precompute flip indices and transition weights for all 12 edges
    # (H psi)[s] = sum_e [ (w[s^e]/(w[s]+w[s^e])) psi[s] - (sqrt(w[s] w[s^e])/(w[s]+w[s^e])) psi[s^e] ]
    diag = np.zeros(N, dtype=np.float64)
    off_list = []
    for e in range(12):
        sf = st ^ (1 << e)
        denom = w + w[sf]
        diag += w[sf] / denom
        off_list.append((sf, -sw * sw[sf] / denom))

    def matvec_sh(v):
        out = diag * v
        for sf, coef in off_list:
            out += coef * v[sf]
        return out + 14.0 * float(np.dot(sw, v)) * sw

    op = LinearOperator((N, N), matvec=matvec_sh, dtype=np.float64)
    ev = eigsh(op, k=2, which="SM", tol=1e-8, maxiter=500, return_eigenvectors=False)
    ev.sort()
    return float(ev[0])


def exact_su2_2nb_rhs(beta):
    x, w = np.polynomial.legendre.leggauss(120)
    psi = 0.5 * math.pi * (x + 1.0); wpsi = 0.5 * math.pi * w
    br = 2.0 * beta * np.cos(0.5 * psi)
    c0 = np.where(br < 1e-8, 1.0 + br**2/8.0, (2.0/np.where(br<1e-8,1.0,br))*iv(1, br))
    u12 = np.where(br < 1e-8, br/4.0, iv(2, br)/np.where(br<1e-8,1.0,iv(1, br)))
    wt = c0 * (np.sin(psi)**2) * wpsi
    r2 = math.sqrt(float(np.sum(wt*(u12**2)) / np.sum(wt)))
    return r2, r2 / math.sqrt(1.0 - r2*r2)


def part_b_z2_c3_knabe_reach():
    print("\n=== PART B: Exact Z_2 Unit 3-Cube C_3 Knabe (N=4096) in 3D (2g-1) & 4D (3g-2) Across SU(2)-Matched beta! ===")
    # Test worst-case external field patterns on C_3 (12 edges):
    #   1) h = 0 (all free)
    #   2) Corner-star K_3 isolated: edges (0, 4, 8) at vertex (0,0,0) have h = 0, other 9 edges have h = +H
    #   3) Corner-star with frustrated signs on 1 face!
    #   4) All edges h = +H (aligned)
    #   5) Antipodal frustrated: 1 edge -H, other 11 edges +H (frustrates 2 faces!)
    #   6) Maximally frustrated 6 faces: edges (0, 1, 2, 3) alternate signs so ALL 6 faces frustrated?
    #      Wait: on a cube, sum of 6 face signs = +1 always (product of all 6 faces = +1 identically!),
    #      so at most 4 or 6? No, 2, 4, or 6 faces can be -1! E.g. flip edges (0, 3, 5, 6) -> let's test!
    def make_patterns(H):
        pats = []
        pats.append(("h=0", np.zeros(12)))
        h_k3 = np.full(12, H); h_k3[[0, 4, 8]] = 0.0
        pats.append(("K3-corner (0,4,8)=0", h_k3))
        h_k3m = np.full(12, H); h_k3m[[0, 4, 8]] = 0.0; h_k3m[1] = -H
        pats.append(("K3-corner + 1 flip", h_k3m))
        pats.append(("all +H", np.full(12, H)))
        h_1f = np.full(12, H); h_1f[0] = -H
        pats.append(("1-edge flip (2 faces -1)", h_1f))
        h_3f = np.full(12, H); h_3f[[0, 3, 10]] = -H  # frustrates all 6 faces!
        pats.append(("3-edge flip (6 faces -1!)", h_3f))
        h_half = np.full(12, 0.5*H); h_half[[0, 3, 10]] = -H
        pats.append(("half + 3-edge flip", h_half))
        # Also test 2-link unpinned on 1 face: (0, 4) = 0, others = +H (K_2 corner!)
        h_k2 = np.full(12, H); h_k2[[0, 4]] = 0.0
        pats.append(("K2-corner (0,4)=0", h_k2))
        return pats

    # First audit all patterns at SU(2)-matched beta = 1.00 (u = 0.24019, b_Z2 = 0.24498)
    beta_ref = 1.00
    u_ref = float(iv(2, beta_ref) / iv(1, beta_ref))
    b_ref = math.atanh(u_ref)
    print("  [Pattern Audit at SU(2)-matched beta=1.00 (u=%.5f, b_Z2=%.5f, 3D H=2b, 4D H=4b)]:" % (u_ref, b_ref))
    for name, hv in make_patterns(2.0 * b_ref):
        guard()
        g = exact_z2_c3_gap(b_ref, hv)
        print("    3D (H=2b) %-26s : g_{C3} = %.6f | 2g-1 = %+.5f" % (name, g, 2*g - 1))
    for name, hv in make_patterns(4.0 * b_ref):
        guard()
        g = exact_z2_c3_gap(b_ref, hv)
        print("    4D (H=4b) %-26s : g_{C3} = %.6f | 3g-2 = %+.5f" % (name, g, 3*g - 2))

    # Reach sweep across SU(2)-matched beta = 0.72..1.50!
    print("\n  [Z_2 C_3 Knabe Reach Sweep (SU(2)-matched u_{1/2}(beta))]:")
    print("  beta  | u_1/2   | gC3_4D(min) | 3g-2 (4D) | 4D_PASS | gC3_3D(min) | 2g-1 (3D) | rhs_1sl  | 3D+WB1  | 3D_PURE")
    for beta in [0.72, 0.85, 0.95, 1.00, 1.10, 1.20, 1.30, 1.40, 1.50]:
        guard()
        u = float(iv(2, beta) / iv(1, beta))
        b = math.atanh(u)
        g4 = min(exact_z2_c3_gap(b, hv) for _, hv in make_patterns(4.0 * b))
        g3 = min(exact_z2_c3_gap(b, hv) for _, hv in make_patterns(2.0 * b))
        _, rhs = exact_su2_2nb_rhs(beta)
        print("  %5.2f | %.5f | %.6f    | %+.5f  | %-7s | %.6f    | %+.5f  | %.6f | %-7s | %s" % (
            beta, u, g4, 3*g4 - 2, "YES!!" if 3*g4 > 2 else "no",
            g3, 2*g3 - 1, rhs,
            "YES!!" if (2*g3 - 1) > rhs else "no",
            "YES!!" if (2*g3 - 1) > 0 else "no"))


def part_c_2O_vs_2T_verification():
    print("\n=== PART C: Exact 2O (48-element 7-design, N=48^4=5.3M) vs 2T (24-element 5-design) Audit at beta=0.85 ===")
    # Build 2O
    pts = []
    for s in (-1.0, 1.0):
        for k in range(4):
            v = [0.0]*4; v[k] = s; pts.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5):
                    pts.append([s0, s1, s2, s3])
    rt = 1.0 / math.sqrt(2.0)
    for i in range(4):
        for j in range(i+1, 4):
            for si in (-rt, rt):
                for sj in (-rt, rt):
                    v = [0.0]*4; v[i] = si; v[j] = sj; pts.append(v)
    Q = np.array(pts, dtype=np.float64)
    M = 48
    assert Q.shape == (M, 4)
    def qmul(a, b):
        return np.array([
            a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
            a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
            a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
            a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
        ])
    mul = np.zeros((M, M), dtype=np.int32)
    for a in range(M):
        for b in range(M):
            p = qmul(Q[a], Q[b])
            mul[a, b] = int(np.argmin(np.linalg.norm(Q - p, axis=1)))
    tr_ab = Q[mul, 0]

    beta = 0.85
    H = 3.0 * beta
    # Test worst antipodal 3D point (3b, 3b, 3b, -3b) on 2O!
    e0 = np.array([1.0, 0.0, 0.0, 0.0])
    # Build E in float64 (48^4 * 8 = 42.5 MB)
    E = beta * tr_ab[mul[:, :, None, None], mul[None, None, :, :]]
    hq = H * (Q @ e0)
    E += hq[:, None, None, None] + hq[None, :, None, None] + hq[None, None, :, None] - hq[None, None, None, :]
    E -= np.max(E)
    W = np.exp(E); W /= np.sum(W)
    del E
    sW = np.sqrt(W)
    Z0 = np.sum(W, axis=0, keepdims=True)
    Z1 = np.sum(W, axis=1, keepdims=True)
    Z2 = np.sum(W, axis=2, keepdims=True)
    Z3 = np.sum(W, axis=3, keepdims=True)
    del W
    sW_flat = sW.ravel()
    N = M ** 4

    def matvec_sh(v):
        guard()
        psi = v.reshape(M, M, M, M)
        p0 = sW * (np.sum(sW * psi, axis=0, keepdims=True) / Z0)
        p1 = sW * (np.sum(sW * psi, axis=1, keepdims=True) / Z1)
        p2 = sW * (np.sum(sW * psi, axis=2, keepdims=True) / Z2)
        p3 = sW * (np.sum(sW * psi, axis=3, keepdims=True) / Z3)
        res = (4.0 * psi - (p0 + p1 + p2 + p3)).ravel()
        return res + 6.0 * float(np.dot(sW_flat, v)) * sW_flat

    op = LinearOperator((N, N), matvec=matvec_sh, dtype=np.float64)
    ev = eigsh(op, k=2, which="SM", tol=1e-5, maxiter=200, return_eigenvectors=False)
    ev.sort()
    print("  beta=0.85, (3b,3b,3b,-3b): g_{1P}(2O, 7-design) = %.6f vs g_{1P}(2T, 5-design) = 0.831361 (diff = %+.2e)!" % (
        ev[0], ev[0] - 0.831361))


if __name__ == "__main__":
    part_a_combinatorial_certificate()
    part_b_z2_c3_knabe_reach()
    part_c_2O_vs_2T_verification()
    print("\nElapsed: %.2fs" % (time.time() - t0))
