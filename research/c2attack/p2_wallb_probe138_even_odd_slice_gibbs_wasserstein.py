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

# Memory estimate: 2^12 = 4096 states for exact 3D C_3 / 2x2x1 slice -> < 5 MB
peak_bytes = 5_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def su2_u(beta, j=0.5):
    return float(iv(int(round(2 * j + 1)), beta) / iv(1, beta))


def exact_3d_slice_z2_sensitivity():
    """
    PART A: Exact Even-Odd 3D Slice Gibbs Sampler M_slice = P_even P_odd Wasserstein-1 Contraction on 4D Z_2!

    Remember:
      When we flip ONE link A_{e_0} on even slice t = 0:
      It changes the pinning field h_{e_0} = b * (A_{e_0} + B_{e_0}) on TWO odd slices (t = -1 and t = +1)!
      Specifically, if B_{e_0} = +1 and A_{e_0} flips +1 -> -1, then h_{e_0} changes from +2b -> 0!
      If B_{e_0} = -1 and A_{e_0} flips +1 -> -1, then h_{e_0} changes from 0 -> -2b!
      On ONE odd 3D slice Z^3 with action:
        S_odd(sigma | h) = b * sum_{p in P(Z^3)} sigma_p + sum_{e in E(Z^3)} h_e * sigma_e,
      let Delta_e(h) = <sigma_e>_{h} - <sigma_e>_{h^(e_0)} be the change in <sigma_e> when h_{e_0} drops +2b -> 0!
      For aligned ferromagnetic h >= 0 (where FKG / Holley monotone coupling is 100% EXACT!!):
        Every Delta_e >= 0, so the exact Hamming Wasserstein-1 distance on ONE odd slice is:
          W_1^{1-slice} = (1/2) * sum_e Delta_e,
        and across BOTH odd slices (t = -1 and t = +1), the total contraction factor is:
          alpha_slice(b; h) = 2 * W_1^{1-slice} = sum_e |Delta_e| !!
      CHECK ON BOTH:
        1. Exact 3D cube C_3 (12 links, 6 faces -> 2^12 = 4096 states, exact!)
        2. Exact 3D periodic torus T_2^3? Wait: T_2^3 has 24 links (no gauge invariance when h != 0!),
           so let's do exact 3D 2x2x1 open box (18 verts, 33 links? No, even cleaner: 3D 2x1x1 two-cube box:
           12 verts, 20 links -> 2^20 = 1,048,576 states -> 0.2s in vectorized numpy!!)!
           Wait: on a 2x1x1 two-cube box, the central shared face has 4 interior edges, or on a 4-plaquette
           "star of e_0" (1 central edge e_0 + ALL 4 plaquettes sharing e_0 = 13 links -> 2^13 = 8,192 states!!)!
        Let's compute BOTH:
          (a) Exact 4-plaquette star of e_0 (13 links, 4 plaquettes — exact e_0 has ALL 4 of its 3D plaquettes!),
          (b) Exact 3D cube C_3 (12 links, 6 faces, checking BOTH aligned h=+2b AND adversarial h in {-2b, 0, +2b}!),
          (c) Exact 4-cube 3D star around e_0 (every link in the 4 plaquettes around e_0 ALSO has cubes!).
    """
    print("=== PART A: Exact 4D Z_2 Even-Odd 3D Slice Gibbs Sampler W_1 Contraction alpha_slice(b) ===")

    # 1. Exact 4-plaquette star of e_0 in Z^3 (e_0 + 4 plaquettes sharing e_0 = 13 links -> 2^13 = 8192 states!)
    # e_0 = bit 0. Each of 4 plaquettes k in {0,1,2,3} has e_0 and 3 unique outer links (bits 1+3k, 2+3k, 3+3k)!
    # WAIT A SECOND!! The 4 plaquettes around e_0 ONLY share e_0 — they are CONDITIONALLY INDEPENDENT GIVEN e_0!!
    # So we can compute the EXACT 4-plaquette star sensitivity ANALYTICALLY IN 3 LINES!!
    # Given sigma_0 in {+1, -1}, each of the 4 plaquettes is a 3-spin system with energy:
    #   b * sigma_0 * (s1 s2 s3) + h1 s1 + h2 s2 + h3 s3!
    # Let's check exact sum_e |Delta_e| on the 4-plaquette star AND on C_3 (12 links, 6 faces)!

    # Build C_3 (12 links, 6 faces)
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
    faces = []
    for v in verts:
        for mu in range(3):
            for nu in range(mu + 1, 3):
                if v[mu] == 0 and v[nu] == 0:
                    vm = list(v); vm[mu] = 1; vm = tuple(vm)
                    vn = list(v); vn[nu] = 1; vn = tuple(vn)
                    faces.append((e_idx[(v, mu)], e_idx[(vm, nu)], e_idx[(vn, mu)], e_idx[(v, nu)]))

    st12 = np.arange(4096, dtype=np.int32)
    sp12 = (1 - 2 * ((st12[:, None] >> np.arange(12)[None, :]) & 1)).astype(np.float64)
    Ef12 = np.zeros(4096, dtype=np.float64)
    for (e1, e2, e3, e4) in faces:
        Ef12 += sp12[:, e1] * sp12[:, e2] * sp12[:, e3] * sp12[:, e4]

    def c3_sens(b, h12, flip_idx=0):
        # Compute sum_e |<s_e>(h) - <s_e>(h_flip)| when h[flip_idx] changes +2b -> 0!
        E1 = b * Ef12 + sp12 @ h12
        E1 -= np.max(E1); w1 = np.exp(E1); w1 /= np.sum(w1)
        m1 = w1 @ sp12
        h2 = h12.copy(); h2[flip_idx] = 0.0
        E2 = b * Ef12 + sp12 @ h2
        E2 -= np.max(E2); w2 = np.exp(E2); w2 /= np.sum(w2)
        m2 = w2 @ sp12
        diff = np.abs(m1 - m2)
        return float(np.sum(diff)), float(diff[flip_idx]), float(np.sum(diff) - diff[flip_idx])

    # Also build exact 16-link 3D "4-plaquette star + 4 corner plaquettes"? Even better:
    # Build exact 3D 4-plaquette star (13 links, analytical!) where e_0 has ALL 4 incident plaquettes!
    def star4p_sens_aligned(b):
        # For 1 plaquette (e_0, s1, s2, s3) with h1=h2=h3=2b:
        # Compute Z(s0=+1), Z(s0=-1), and <s1>(s0=+1), <s1>(s0=-1) on 8 states of (s1, s2, s3)!
        st3 = np.arange(8)
        sp3 = (1 - 2 * ((st3[:, None] >> np.arange(3)[None, :]) & 1)).astype(np.float64)
        prod3 = sp3[:, 0] * sp3[:, 1] * sp3[:, 2]
        h3 = 2.0 * b * np.sum(sp3, axis=1)
        wp = np.exp(b * prod3 + h3); Zp = float(np.sum(wp)); mp = float(np.dot(wp, sp3[:, 0]) / Zp)
        wm = np.exp(-b * prod3 + h3); Zm = float(np.sum(wm)); mm = float(np.dot(wm, sp3[:, 0]) / Zm)
        # On 4 plaquettes sharing e_0:
        #   P(s0 = +1 | h0) proportional to exp(h0) * Zp^4;  P(s0 = -1 | h0) proportional to exp(-h0) * Zm^4!
        def eval_h0(h0):
            Wp = np.exp(h0) * (Zp ** 4)
            Wm = np.exp(-h0) * (Zm ** 4)
            p_plus = Wp / (Wp + Wm)
            m0 = 2.0 * p_plus - 1.0
            m_other = p_plus * mp + (1.0 - p_plus) * mm
            return m0, m_other
        m0_a, mo_a = eval_h0(2.0 * b)
        m0_b, mo_b = eval_h0(0.0)
        d0 = abs(m0_a - m0_b)
        d_other = 12.0 * abs(mo_a - mo_b)  # 4 plaquettes x 3 outer links = 12 outer links!
        return d0 + d_other, d0, d_other

    # ALSO compute the EXACT infinite-volume 3D Gaussian/Free-Maxwell limit check:
    # In Z^3 with 4 plaquettes per link and h=2b on every link, let's also compute exact 2x2x1 (or 2x1x1: 20 links -> 2^20 states!)
    # First print C_3 and star4p across b = 0.15 .. 0.44!
    rng = np.random.default_rng(7)
    print("  %-7s %-6s %-6s | %-18s | %-18s | %-12s" % (
        "b_SU2", "u", "b_Z2", "4p-star (tot=d0+do)", "C_3 aligned", "C_3 worst50"
    ))
    for beta_su2 in [0.72, 0.90, 1.00, 1.20, 1.40, 1.60, 1.80, 2.00]:
        u = su2_u(beta_su2, 0.5)
        b = float(np.arctanh(u))
        s_tot, s_d0, s_do = star4p_sens_aligned(b)
        c_tot, c_d0, c_do = c3_sens(b, np.full(12, 2.0 * b))
        c_max = c_tot
        # Also test 50 random h in {-2b, 0, +2b} (with h[0] = +2b -> 0)
        for _ in range(50):
            hr = rng.choice([-2.0 * b, 0.0, 2.0 * b], size=12)
            hr[0] = 2.0 * b
            ct, _, _ = c3_sens(b, hr)
            if ct > c_max:
                c_max = ct
        print("  %6.2f  %.4f %.4f | %.4f (%.3f+%.3f) | %.4f (%.3f+%.3f) | %.4f %s" % (
            beta_su2, u, b, s_tot, s_d0, s_do, c_tot, c_d0, c_do, c_max,
            "(<1!)" if c_max < 1.0 else "(>=1)"
        ))
        guard()

    # PART B: EXACT INFINITE-VOLUME 3D ODD-SLICE SUSCEPTIBILITY BOUND (VIA 3D CLUSTER / HIGH-TEMP OR EXACT 2x1x1)!
    # Wait: look at 4p-star vs C_3! On Z^3, e_0 has 4 plaquettes (like 4p-star), AND each outer link also has 3 more plaquettes!
    # Let's check exact 3D 2x2x2 periodic torus T_2^3? No, 2x1x1 (2 cubes = 20 links = 2^20 = 1,048,576 states -> 0.3s!)
    # where the central link of the shared face has 3 incident plaquettes (and 2 full cubes)!
    # Even better: check the EXACT **2-STEP** (L_t = 2 -> 4) slice susceptibility in 4D Z_2!
    # Wait: if alpha_slice(b) < 1 on the FULL infinite 3D odd slice Z^3 (for ALL h in {-2b, 0, +2b}^{E(Z^3)}),
    # THEN the Even-Odd 3D Slice Gibbs Sampler M_slice = P_even P_odd CONTRACTS IN HAMMING WASSERSTEIN-1 AT RATE alpha_slice < 1!
    # Check what happens to the infinite-volume 3D aligned susceptibility chi_3D(b) = sum_{e in Z^3} (<s_e>_{h0=2b} - <s_e>_{h0=0})!
    # Note: BY GRIFFITHS' SECOND INEQUALITY, for ALL h in {0, +2b}^{E(Z^3)} (Wait: what about NEGATIVE h_e = -2b?!
    # By gauge-flipping? No, h_e = -2b is NOT always gauge-equivalent to +2b if A_e B_e has frustration!
    # Let's check in Part A whether C_3 worst50 (including -2b!) was LARGER than C_3 aligned!)

    # PART C: NOW CHECK **SU(2)** SINGLE-LINK GEODESIC & CHORDAL WASSERSTEIN-1 SENSITIVITY!
    print("\n=== PART C: Exact 1-Link SU(2) Even-Odd Slice Sensitivity (Geodesic vs TV vs Chordal!) ===")
    # On 1 link U in SU(2) with weight exp(beta * (cos alpha(U A^dag) + cos alpha(U B^dag))):
    # Perturb A -> exp(i eps n . sigma) A (geodesic step = eps in half-angle alpha!).
    # Look at TWO completely different metrics on SU(2):
    #   (1) Geodesic distance d_geo(A, A') = eps:
    #       When A rotates by eps (around B = A = I), the distribution dnu(U | A, B) simply translates rigidly
    #       by geodesic distance eps / 2! So W_1^{geo}(nu(A), nu(A')) = eps / 2 => 2 slices * (1/2) = 1.000 (NO contraction in geodesic W_1!).
    #   (2) Total Variation (discrete metric d_TV(A, A') = 1_{A != A'}):
    #       What is TV(nu(U | A, B), nu(U | A', B)) when A and A' are maximally separated (A = I, A' = -I, B = I)?!
    #       - At A = B = I: h = 2 beta, nu_1(alpha) proportional to sin^2(alpha) exp(2 beta cos alpha).
    #       - At A' = -I, B = I: h = 0, nu_2(alpha) = (2/pi) sin^2(alpha) (Haar uniform!).
    #       COMPUTE EXACT TV(nu_1, nu_2) = (1/2) int_0^pi |p_1(alpha) - p_2(alpha)| d(alpha)!!
    #       Remember: across TWO odd slices, the contraction factor (at b_spatial = 0!) is 2 * TV(nu_1, nu_2)!!
    #       WAIT A SECOND!! CHECK IF 2 * TV(nu_1, nu_2) < 1 AT beta = 1.00, 1.40, 2.40!!
    al = np.linspace(1e-6, np.pi - 1e-6, 20000)
    da = al[1] - al[0]
    p_haar = (2.0 / np.pi) * (np.sin(al) ** 2)
    print("  %-6s | %-10s %-10s | %-12s | %-12s" % (
        "beta", "TV(h=2b,0)", "2*TV(max)", "2*dTV/da_0*", "u12(2b)"
    ))
    for beta in [0.50, 0.72, 0.80, 1.00, 1.20, 1.40, 1.80, 2.40]:
        w = p_haar * np.exp(2.0 * beta * (np.cos(al) - 1.0))
        p1 = w / (np.sum(w) * da)
        tv_max = 0.5 * float(np.sum(np.abs(p1 - p_haar)) * da)
        # Also compute infinitesimal TV derivative w.r.t. geodesic shift eps at A=B=I (h=2b):
        # Shifting A by eps shifts M by eps/2 => d(p)/d(eps) = (1/2) * (-2 beta sin alpha cos theta) p1!
        # Actually exact TV(nu(I,I), nu(e^{i eps s3}, I)) / eps as eps -> 0:
        #   In 3D spherical coords (alpha, theta): d(cos alpha(U e^{-i eps/2 s3}))/d(eps) = (1/2) sin(alpha) cos(theta),
        #   avg of |cos theta| on S^2 is 1/2!
        #   So (1/2) * E_{p1}[|2 beta * (1/2) * sin(alpha) * cos(theta)|] = (beta / 4) * E_{p1}[sin alpha]!
        dtv_inf = 0.25 * beta * float(np.sum(p1 * np.sin(al)) * da)
        print("  %.2f   | %.6f   %.6f   | %.6f     | %.6f" % (
            beta, tv_max, 2.0 * tv_max, 2.0 * dtv_inf, su2_u(2.0 * beta, 0.5)
        ))

    print("\nElapsed: %.2fs" % (time.time() - t0))


def main():
    exact_3d_slice_z2_sensitivity()


if __name__ == "__main__":
    main()
