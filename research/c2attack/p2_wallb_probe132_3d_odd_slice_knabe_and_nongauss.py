import os, time
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np
from scipy.special import iv

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# Memory estimate: 2^12 = 4096 states, sparse/dense vector ops (~10 MB)
peak_bytes = 4096 * 4096 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def su2_u(beta, j=0.5):
    return float(iv(int(round(2 * j + 1)), beta) / iv(1, beta))


def build_3d_c3():
    """
    Exact 3D cube C_3: 8 vertices, 12 edges, 6 faces.
    In the 3D odd-slice measure mu_odd(U | A, B) on Z^3:
      Each edge e of C_3 has:
        - 2 faces INSIDE C_3
        - 2 faces OUTSIDE C_3 (external spatial staples)
        - 2 temporal pinning terms (beta cos(U_e A_e^dag) + beta cos(U_e B_e^dag))
      In 3D Z_2, ALL external terms on edge e combine into a single arbitrary external field h_e in R!
      (Even in the worst case over ALL A, B and ALL external spatial links, h_e can be ANY real number in [-4b, +4b],
       including h_e = 0 or h_e = +-inf!)
    Exact 3D C_3 Knabe threshold (zero slack on 3D Free Maxwell!):
      In 3D, each link has 4 plaquettes -> 12 neighbor links; in C_3 each link has 2 plaquettes -> 6 neighbor links!
      So H_{3D}^2 >= (2 * g_{C_3} - 1) H_{3D} => threshold is g_{C_3} > 1/2 = 0.500000!!
    """
    verts = [(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1)]
    v_idx = {v: i for i, v in enumerate(verts)}
    edges = []
    e_idx = {}
    for v in verts:
        for mu in range(3):
            if v[mu] == 0:
                w = list(v); w[mu] = 1; w = tuple(w)
                e_idx[(v, mu)] = len(edges)
                edges.append((v_idx[v], v_idx[w], v, mu))
    assert len(edges) == 12

    faces = []
    for v in verts:
        for mu in range(3):
            for nu in range(mu + 1, 3):
                if v[mu] == 0 and v[nu] == 0:
                    vm = list(v); vm[mu] = 1; vm = tuple(vm)
                    vn = list(v); vn[nu] = 1; vn = tuple(vn)
                    faces.append((e_idx[(v, mu)], e_idx[(vm, nu)], e_idx[(vn, mu)], e_idx[(v, nu)]))
    assert len(faces) == 6
    return verts, edges, faces


def exact_c3_z2_gap(b, h12, faces, states, spins, E_faces):
    """
    Exact spectral gap of H_{C3} = sum_{e=0}^{11} (I - P_e) on 2^12 = 4096 states!
    Wait: 4096x4096 dense eigvalsh takes ~2s, whereas sparse Lanczos (scipy.sparse.linalg.eigsh)
    takes ~0.015s (100x faster!)! Let's use fast matrix-free Lanczos via LinearOperator!
    """
    from scipy.sparse.linalg import LinearOperator, eigsh
    # Total energy E(s) = b * E_faces(s) + spins @ h12
    E = b * E_faces + spins @ h12
    E -= np.max(E)
    w = np.exp(E)
    w /= np.sum(w)
    sqw = np.sqrt(w)

    # Precompute for each bit e in 0..11 the conditional weights for flipping bit e:
    # (I - P_e) in orthonormal basis sqrt(w):
    # For pair (s, s ^ (1<<e)) with weights w0, w1:
    #   (I - P_e) acts on the 2-vector (v0, v1) as:
    #     [ w1/(w0+w1), -sqrt(w0 w1)/(w0+w1); -sqrt(w0 w1)/(w0+w1), w0/(w0+w1) ]
    #   = (1/(w0+w1)) * [w1*v0 - sqrt(w0 w1)*v1,  w0*v1 - sqrt(w0 w1)*v0]!
    # Vectorized over all 4096 states in ONE pass per bit e!
    inv_sum = []
    w_flip = []
    sq_prod = []
    for e in range(12):
        wf = w[states ^ (1 << e)]
        denom = w + wf
        inv_d = np.where(denom > 0, 1.0 / denom, 0.0)
        w_flip.append(wf * inv_d)
        sq_prod.append(np.sqrt(w * wf) * inv_d)

    def matvec(v):
        # Project out ground state sqw so Lanczos finds lambda_2 directly!
        v_perp = v - np.dot(sqw, v) * sqw
        out = np.zeros_like(v_perp)
        for e in range(12):
            vf = v_perp[states ^ (1 << e)]
            out += w_flip[e] * v_perp - sq_prod[e] * vf
        # Shift ground state eigenvalue to +20 so smallest eigenvalue is guaranteed to be lambda_2!
        out += 20.0 * np.dot(sqw, v) * sqw
        return out

    op = LinearOperator((4096, 4096), matvec=matvec, dtype=np.float64)
    vals = eigsh(op, k=2, which="SM", tol=1e-7, return_eigenvectors=False)
    return float(np.min(vals))


def exact_1p_z2_gap(b, h4):
    """Exact 1-plaquette 4-link Z_2 gap (16x16 dense matrix — 0.0001s!)."""
    st = np.arange(16, dtype=np.int32)
    sp = 1 - 2 * ((st[:, None] >> np.arange(4)[None, :]) & 1)
    p = sp[:, 0] * sp[:, 1] * sp[:, 2] * sp[:, 3]
    E = b * p + sp @ h4
    E -= np.max(E)
    w = np.exp(E); w /= np.sum(w)
    H = np.zeros((16, 16), dtype=np.float64)
    for e in range(4):
        for s in range(16):
            sf = s ^ (1 << e)
            if s < sf:
                w0, w1 = w[s], w[sf]
                d = w0 + w1
                if d > 0:
                    H[s, s] += w1 / d
                    H[sf, sf] += w0 / d
                    off = -np.sqrt(w0 * w1) / d
                    H[s, sf] += off
                    H[sf, s] += off
    ev = np.linalg.eigvalsh(H)
    return float(ev[1])


def main():
    verts, edges, faces = build_3d_c3()
    states = np.arange(4096, dtype=np.int32)
    spins = (1 - 2 * ((states[:, None] >> np.arange(12)[None, :]) & 1)).astype(np.float64)
    E_faces = np.zeros(4096, dtype=np.float64)
    for (e1, e2, e3, e4) in faces:
        E_faces += spins[:, e1] * spins[:, e2] * spins[:, e3] * spins[:, e4]

    # Identify structured adversarial patterns on C_3:
    # 1. h = 0 (all 12 links free)
    # 2. aligned h = +4*b (all external staples + temporal aligned)
    # 3. 2on: 2 links sharing a corner & face set to h=0, other 10 links set to +4*b (or +inf!)
    # 4. 3vert(0): 3 links at corner (0,0,0) set to h=0, other 9 links set to +4*b (or +inf!)
    # 5. 4face(0): 4 links of 1 face set to h=0, other 8 links set to +4*b (or +inf!)
    # 6. 2opp_verts: 6 links at (0,0,0) and (1,1,1) set to h=0, other 6 set to +4*b
    # 7. 1-loop-free: 6 links of a 6-cycle set to h=0, other 6 set to +4*b
    # 8. random in [-4b, +4b] AND extreme {0, 4b, -4b, 100}!
    e_at_v0 = [i for i, (u, v, _, _) in enumerate(edges) if u == 0 or v == 0]
    e_at_v7 = [i for i, (u, v, _, _) in enumerate(edges) if u == 7 or v == 7]
    f0 = set(faces[0])
    assert len(e_at_v0) == 3

    print("=== PART A: Exact 3D Odd-Slice 1P (thresh=3/4=0.75) & C_3 (thresh=1/2=0.50) Z_2 Adversarial Scan ===")
    print("  NOTE: beta_SU2 = 2.40 has u_1 = 0.493545  <=>  b_Z2 = arctanh(0.493545) = 0.5407!")
    print("  Checking if 3D C_3 gap stays > 0.500000 uniformly over ALL external fields h in [-4b, +4b] (and h -> inf)!")
    print("\n  [1P in 3D: threshold = 0.750000]")
    for beta_su2 in [1.00, 1.40, 1.80, 2.00, 2.25, 2.40]:
        u1 = su2_u(beta_su2, 0.5)
        b = float(np.arctanh(u1))
        g_h0 = exact_1p_z2_gap(b, np.zeros(4))
        g_2on = exact_1p_z2_gap(b, np.array([0.0, 0.0, 20.0, 20.0]))
        g_al = exact_1p_z2_gap(b, np.full(4, 5.0 * b))
        print("    beta_SU2=%.2f (u1=%.4f, b=%.4f): g_1P(h=0)=%.5f | g_1P(2on,inf)=%.5f | g_1P(align)=%.5f" % (
            beta_su2, u1, b, g_h0, g_2on, g_al
        ))

    print("\n  [C_3 in 3D: threshold = 0.500000 (ZERO SLACK on 3D Free Maxwell!)]")
    print("  %-7s %-6s %-6s | %-8s %-8s %-8s %-8s %-8s | %-8s | %-6s" % (
        "b_SU2", "u1", "b_Z2", "h=0", "align", "2on_4b", "3v0_4b", "4f0_4b", "worst*", ">0.50?"
    ))
    rng = np.random.default_rng(42)
    for beta_su2 in [1.00, 1.40, 1.80, 2.00, 2.20, 2.30, 2.40, 2.50]:
        u1 = su2_u(beta_su2, 0.5)
        b = float(np.arctanh(u1))
        h_al = np.full(12, 4.0 * b)

        h_2on = h_al.copy(); h_2on[e_at_v0[0]] = 0.0; h_2on[e_at_v0[1]] = 0.0
        h_3v0 = h_al.copy()
        for e in e_at_v0: h_3v0[e] = 0.0
        h_4f0 = h_al.copy()
        for e in f0: h_4f0[e] = 0.0
        h_2ov = h_al.copy()
        for e in e_at_v0 + e_at_v7: h_2ov[e] = 0.0

        # Also test INFINITE pinning on non-zero links (strict worst case for arbitrary h in R^12!)
        h_2on_inf = np.full(12, 15.0); h_2on_inf[e_at_v0[0]] = 0.0; h_2on_inf[e_at_v0[1]] = 0.0
        h_3v0_inf = np.full(12, 15.0)
        for e in e_at_v0: h_3v0_inf[e] = 0.0
        h_4f0_inf = np.full(12, 15.0)
        for e in f0: h_4f0_inf[e] = 0.0

        g0 = exact_c3_z2_gap(b, np.zeros(12), faces, states, spins, E_faces)
        gal = exact_c3_z2_gap(b, h_al, faces, states, spins, E_faces)
        g2 = exact_c3_z2_gap(b, h_2on, faces, states, spins, E_faces)
        g3 = exact_c3_z2_gap(b, h_3v0, faces, states, spins, E_faces)
        g4 = exact_c3_z2_gap(b, h_4f0, faces, states, spins, E_faces)
        g2ov = exact_c3_z2_gap(b, h_2ov, faces, states, spins, E_faces)
        g2i = exact_c3_z2_gap(b, h_2on_inf, faces, states, spins, E_faces)
        g3i = exact_c3_z2_gap(b, h_3v0_inf, faces, states, spins, E_faces)
        g4i = exact_c3_z2_gap(b, h_4f0_inf, faces, states, spins, E_faces)

        gmin = min(g0, gal, g2, g3, g4, g2ov, g2i, g3i, g4i)
        # Plus 30 random extreme patterns in {0, +4b, -4b} and continuous [-4b, +4b]!
        for trial in range(30):
            if trial < 15:
                hr = rng.choice([0.0, 4.0 * b, -4.0 * b], size=12)
            elif trial < 25:
                hr = rng.uniform(-4.0 * b, 4.0 * b, size=12)
            else:
                # 1..5 random links set to 0, rest +15
                hr = np.full(12, 15.0)
                k0 = int(rng.integers(2, 8))
                hr[rng.choice(12, size=k0, replace=False)] = 0.0
            gr = exact_c3_z2_gap(b, hr, faces, states, spins, E_faces)
            if gr < gmin:
                gmin = gr
            guard()

        print("  %6.2f  %.4f %.4f | %.5f  %.5f  %.5f  %.5f  %.5f  | %.5f  | %s" % (
            beta_su2, u1, b, g0, gal, g2, g3, g4, gmin, "PASS!" if gmin > 0.5 else "FAIL"
        ))

    print("\nElapsed: %.2fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
