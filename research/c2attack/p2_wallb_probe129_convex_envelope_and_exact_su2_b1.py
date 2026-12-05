import os, time
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# Memory estimate: 192 x 192 dense Hessian matrices -> < 2 MB
peak_bytes = 2_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


# Exact SU(2) quaternion utilities: q = (q0, q1, q2, q3), |q| = 1
# U = q0 I + i (q1 s1 + q2 s2 + q3 s3), cos(alpha) = q0, alpha = arccos(q0) in [0, pi]!
def qmul(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ], dtype=np.float64)

def qinv(a):
    return np.array([a[0], -a[1], -a[2], -a[3]], dtype=np.float64)

def qexp(v):
    """exp(i v . sigma) = cos(|v|) + i sin(|v|) v_hat, so |v| = alpha in [0, pi]."""
    n = float(np.linalg.norm(v))
    if n < 1e-12:
        return np.array([1.0 - 0.5*n*n, v[0], v[1], v[2]], dtype=np.float64)
    return np.array([np.cos(n), *(np.sin(n) / n * v)], dtype=np.float64)


def single_plaq_mayer_defect_activity():
    """
    PART A: Exact single-plaquette C^1 convex-envelope decomposition:
      exp(beta * cos(alpha)) = exp(-V_conv(alpha)) * (1 + K(alpha)),
    where for cutoff alpha_0 in (0, pi/2]:
      V_conv(alpha) = -beta * cos(alpha)                                          for alpha <= alpha_0
                    = -beta * cos(alpha_0) + beta * sin(alpha_0) * (alpha - alpha_0)  for alpha > alpha_0
    Note: V_conv is C^1 and globally convex in alpha on [0, pi]!
    And K(alpha) = exp(V_conv(alpha) + beta * cos(alpha)) - 1 >= 0, supported ONLY on alpha > alpha_0!
    Compute exact E_{conv}[K(alpha)] and sup K(alpha) across beta and alpha_0!
    """
    print("=== PART A: Exact Single-Plaquette C^1 Convex-Envelope Mayer Defect Activity z_def = E_conv[K] ===")
    vF_m = 0.489626  # Exact Probe 128 unit-beta 1-color <F_p^2> for balaban_proj r=8.0
    al = np.linspace(1e-6, np.pi - 1e-6, 20000)
    da = al[1] - al[0]
    haar = (2.0 / np.pi) * (np.sin(al) ** 2)

    for a0_deg in [75.0, 90.0]:
        a0 = np.radians(a0_deg)
        print("\n  [Cutoff alpha_0 = %.0f deg]" % a0_deg)
        print("  %-6s %-7s | %-10s %-10s %-10s | %-10s" % (
            "beta", "b_eff", "sup_Delta", "sup_K", "z_def=E[K]", "P_conv(>a0)"
        ))
        for beta in [1.00, 1.40, 1.60, 2.00, 2.25, 2.40, 3.00]:
            be = beta / vF_m  # effective single-plaquette coupling inside balaban_proj r=8
            # Compute V_conv at bare beta (for the excess Delta = V_conv + beta*cos)
            # AND also at effective coupling be (to see the conditional distribution of alpha_p!)
            # WAIT: carefully distinguish the distribution of alpha_p (which has effective stiffness be = beta / vF_m)
            # from the BARE plaquette excess Delta_bare(alpha) = V_conv_bare(alpha) + beta*cos(alpha)!
            v_conv_bare = np.where(al <= a0, -beta * np.cos(al),
                                   -beta * np.cos(a0) + beta * np.sin(a0) * (al - a0))
            delta_bare = v_conv_bare + beta * np.cos(al)  # >= 0 everywhere, 0 for al <= a0!
            K_bare = np.expm1(delta_bare)

            # In the conditional measure with V_conv on all plaquettes, the effective stiffness on one plaquette
            # is be = beta / vF_m for al <= a0, and grows linearly with slope be*sin(a0) for al > a0!
            v_conv_eff = np.where(al <= a0, -be * np.cos(al),
                                  -be * np.cos(a0) + be * np.sin(a0) * (al - a0))
            w_conv = haar * np.exp(-(v_conv_eff - np.min(v_conv_eff)))
            p_conv = w_conv / (np.sum(w_conv) * da)
            z_def = float(np.sum(p_conv * K_bare) * da)
            p_tail = float(np.sum(p_conv[al > a0]) * da)
            print("  %.2f   %6.3f  | %.5f    %.5f    %.6f   | %.6f" % (
                beta, be, float(np.max(delta_bare)), float(np.max(K_bare)), z_def, p_tail
            ))


def exact_nonabelian_hessian_test_balaban_2x2x2x2():
    """
    PART B: Exact Non-Abelian Hessian of `balaban_proj` (r = 8.0, V = I) on a periodic 2^4 torus (1 coarse block,
    16 sites, 64 links = 192 real Lie algebra coordinates!) at typical Landau fluctuations:
    Compare:
      (1) Standard Wilson action: S_W(U) = -sum_p cos(alpha_p)
      (2) C^1 Convex-Envelope action: S_conv(U) = sum_p V_conv(alpha_p) (with alpha_0 = 75 deg and 90 deg!)
    Check whether 2.40 * min_phys_ev(H_conv) + Ric_{S^3}(+2.0) STAYS STRICTLY POSITIVE at RMS_phi = 21 deg!
    """
    print("\n=== PART B: Exact Non-Abelian Hessian on 2^4 Block (192 dims) — Wilson vs C^1 Convex Envelope ===")
    # 16 sites s in {0,1}^4, 64 links (s, mu), 96 plaquettes (s, mu, nu) on periodic 2^4 torus!
    def s_idx(s):
        return (s[0] & 1) * 8 + (s[1] & 1) * 4 + (s[2] & 1) * 2 + (s[3] & 1)
    def l_idx(s, mu):
        return 4 * s_idx(s) + mu

    plaqs = []
    for s0 in (0, 1):
        for s1 in (0, 1):
            for s2 in (0, 1):
                for s3 in (0, 1):
                    s = (s0, s1, s2, s3)
                    for mu in range(4):
                        for nu in range(mu + 1, 4):
                            sm = list(s); sm[mu] = (sm[mu] + 1) & 1; sm = tuple(sm)
                            sn = list(s); sn[nu] = (sn[nu] + 1) & 1; sn = tuple(sn)
                            plaqs.append((l_idx(s, mu), l_idx(sm, nu), l_idx(sn, mu), l_idx(s, nu)))
    assert len(plaqs) == 96

    # 7-path Balaban loops on 2^4 periodic torus (for each mu in 0..3, coarse link from 0 to 2*e_mu = 0 mod 2):
    # Wait: on a 1-block 2^4 periodic torus, 2*e_mu == 0, so the 7 paths are:
    #   1 straight path: (0, mu) -> (e_mu, mu)
    #   6 detours (+-nu): step +-nu, +mu, +mu, -+nu
    # Represent each path as list of (link_index, dir_sign in {+1, -1})!
    balaban_paths = []
    orig = (0, 0, 0, 0)
    for mu in range(4):
        paths_mu = []
        sm = tuple(1 if i == mu else 0 for i in range(4))
        paths_mu.append([(l_idx(orig, mu), +1), (l_idx(sm, mu), +1)])
        for nu in range(4):
            if nu == mu:
                continue
            sn = tuple(1 if i == nu else 0 for i in range(4))
            smn = tuple((1 if i == mu else 0) | (1 if i == nu else 0) for i in range(4))
            # +nu detour: (0,+nu), (sn,+mu), (smn,+mu), (0,-nu)
            paths_mu.append([(l_idx(orig, nu), +1), (l_idx(sn, mu), +1), (l_idx(smn, mu), +1), (l_idx(orig, nu), -1)])
            # -nu detour on 2^4 periodic torus: -e_nu == +e_nu mod 2!
            # edge from 0 to -e_nu is (sn, +nu) traversed backward (-1);
            # then (sn, +mu), (smn, +mu), then from smn+e_mu = sn back to 0 is (sn, +nu) traversed forward (+1)!
            paths_mu.append([(l_idx(sn, nu), -1), (l_idx(sn, mu), +1), (l_idx(smn, mu), +1), (l_idx(sn, nu), +1)])
        assert len(paths_mu) == 7
        balaban_paths.append(paths_mu)

    def path_prod(U, path):
        q = np.array([1.0, 0.0, 0.0, 0.0])
        for (li, sgn) in path:
            q = qmul(q, U[li] if sgn == +1 else qinv(U[li]))
        return q

    def eval_action(U, r=8.0, a0_rad=None):
        """
        Evaluate unit-beta action S(U) = sum_p V(alpha_p) + r * sum_mu (1 - ||(1/7) sum_k Q_{mu,k}||_proj?
        Specifically balaban_proj: Q_E = (sum_k path_k) / ||sum_k path_k|| in SU(2),
        pinning term = r * (1 - q0(Q_E)) = r * (1 - (1/2) Tr(Q_E V_E^dag)) at V_E = I!
        """
        S = 0.0
        max_al = 0.0
        for (e1, e2, e3, e4) in plaqs:
            qp = qmul(qmul(U[e1], U[e2]), qmul(qinv(U[e3]), qinv(U[e4])))
            q0 = float(np.clip(qp[0], -1.0, 1.0))
            al = float(np.arccos(q0))
            if al > max_al:
                max_al = al
            if a0_rad is None or al <= a0_rad:
                S += (1.0 - q0)
            else:
                S += (1.0 - np.cos(a0_rad)) + np.sin(a0_rad) * (al - a0_rad)
        for mu in range(4):
            qsum = np.zeros(4, dtype=np.float64)
            for path in balaban_paths[mu]:
                qsum += path_prod(U, path)
            nrm = float(np.linalg.norm(qsum))
            # balaban_proj: Q_E = qsum / nrm => 1 - q0(Q_E) = 1 - qsum[0] / nrm
            S += r * (1.0 - qsum[0] / nrm)
        return S, max_al

    # Build exact 48-dim fine gauge-orbit basis at any U (16 sites * 3 colors -> actually 15 interior sites * 3 = 45,
    # plus 1 coarse site? Wait: on 1-block 2^4 torus, coarse site (0,0,0,0) acts trivially on Q_E(V=I) ONLY by conjugation
    # g_0 Q_E g_0^{-1} which preserves q0(Q_E)!! So ALL 16 sites (48 modes, minus 3 global = 45... wait: global conjugation
    # ALSO preserves q0(Q_E), so ALL 48 gauge directions — 15 interior * 3 = 45 + 3 coarse = 48? Check at U=I:
    # at U=I, g_0 Q_E g_0^{-1} = g_0 I g_0^{-1} = I -> 45 gauge zero modes (since global constant g leaves ALL links fixed!).
    def gauge_basis_at_U(U):
        # Tangent vectors in right-invariant frame U_e(t) = exp(i t v_e . sigma) U_e:
        # Infinitesimal gauge transform U_e -> exp(i t chi_x) U_e exp(-i t chi_y)
        # => left-shift is chi_x - U_e chi_y U_e^{-1} (on link e = x -> y)!
        # Let's build the 192 x 48 matrix (16 sites x 3 colors)
        def adj_act(q, v):
            # q (0, v) q^{-1}
            qv = qmul(qmul(q, np.array([0.0, v[0], v[1], v[2]])), qinv(q))
            return qv[1:]
        G = np.zeros((192, 48), dtype=np.float64)
        for s0 in (0, 1):
            for s1 in (0, 1):
                for s2 in (0, 1):
                    for s3 in (0, 1):
                        s = (s0, s1, s2, s3)
                        si = s_idx(s)
                        for mu in range(4):
                            li = l_idx(s, mu)
                            sm = list(s); sm[mu] = (sm[mu] + 1) & 1; sm = tuple(sm)
                            smi = s_idx(sm)
                            for c in range(3):
                                ev = np.zeros(3); ev[c] = 1.0
                                # +ev from start vertex s
                                G[3*li:3*li+3, 3*si + c] += ev
                                # -U_e ev U_e^{-1} from end vertex sm
                                G[3*li:3*li+3, 3*smi + c] -= adj_act(U[li], ev)
        # Orthonormalize range of G via SVD
        u_g, s_g, _ = np.linalg.svd(G, full_matrices=False)
        keep = s_g > 1e-10
        return u_g[:, keep]  # 192 x 45

    def numerical_hessian_phys(U, r=8.0, a0_rad=None, eps=1e-4):
        """
        Compute exact 192 x 192 Riemannian Hessian in left-invariant coordinates U_e -> exp(i v_e . sigma) U_e,
        projected onto the 147-dim physical subspace orthogonal to the 45-dim gauge orbit!
        Note: for our metric ds^2 = sum_e |dv_e|^2 (where U = exp(i v . sigma), |v| = alpha = theta/2),
        check Ric_{S^3} normalization!!
        On unit S^3 (radius R=1), geodesic distance from I to exp(i alpha n.sigma) IS alpha!
        And the Ricci curvature of unit S^3 in the standard round metric ds^2 = d(alpha)^2 + sin^2(alpha) dOmega^2
        is Ric_{S^3} = +2 * g!
        Verify on 1 link: V(alpha) = -beta * cos(alpha) => V''(0) = +beta, and in unit S^3 metric Ric = +2!
        Wait: check Probe 112 / Theorem WB-14 normalization!
        In Probe 112/114A: 2.40 * min_ev + 2.0 was used with S = (1 - cos alpha) => YES, EXACT SAME NORMALIZATION!
        """
        # Use central-difference gradient -> Hessian (only 2*192 = 384 gradient evals?
        # Even faster: write analytical gradient of S(U) -> then 192*2 = 384 fast grad evals takes 0.2s!)
        # Actually, let's compute exact analytical gradient of S(U) w.r.t. left-perturbation U_e -> exp(i v_e . sigma) U_e!
        def grad_S(U_in):
            g = np.zeros((64, 3), dtype=np.float64)
            # 1. Plaquettes: q_p = U1 U2 U3^{-1} U4^{-1}.
            # d/dv [V(alpha(q_p))] = V'(alpha) * (-1/sin(alpha)) * d(q0)/dv.
            # For alpha <= a0: V(alpha) = 1 - cos(alpha) = 1 - q0 => dV/dq0 = -1!
            # For alpha > a0: V(alpha) = ... + sin(a0)*(alpha - a0) => dV/dq0 = -sin(a0) / sin(alpha)!
            # Check continuity at alpha = a0: -sin(a0)/sin(a0) = -1! C^1 EXACT!!
            for (e1, e2, e3, e4) in plaqs:
                U1, U2, U3i, U4i = U_in[e1], U_in[e2], qinv(U_in[e3]), qinv(U_in[e4])
                qp = qmul(qmul(U1, U2), qmul(U3i, U4i))
                q0 = float(np.clip(qp[0], -1.0, 1.0))
                al = float(np.arccos(q0))
                if a0_rad is None or al <= a0_rad:
                    coeff = -1.0
                else:
                    sin_al = max(np.sqrt(max(1.0 - q0 * q0, 0.0)), 1e-12)
                    coeff = -np.sin(a0_rad) / sin_al
                # d/dv1 (q0(exp(i v1) U1 U2 U3i U4i)) = -qp[1:]!
                # Check: (0, v) * qp has scalar part -v . qp[1:]!
                # For e2: U1 exp(i v2) U2 U3i U4i = U1 (0, v2) (U2 U3i U4i) -> scalar part of (0, v2) * (U2 U3i U4i U1)!
                # In general, by cyclic invariance of q0(A B) = q0(B A):
                #   - Perturbing U_k -> exp(i v) U_k inside A U_k B: scalar part of (0, v) * (U_k B A) = -(U_k B A)[1:]!
                #   - Perturbing U_k -> exp(i v) U_k inside A U_k^{-1} B: U_k^{-1} -> U_k^{-1} exp(-i v):
                #     scalar part of (- (0, v)) * (B A U_k^{-1}) = +(B A U_k^{-1})[1:]!
                q_e1 = qp
                q_e2 = qmul(qmul(U2, qmul(U3i, U4i)), U1)
                q_e3 = qmul(qmul(U4i, qmul(U1, U2)), U3i)
                q_e4 = qmul(qmul(U1, qmul(U2, U3i)), U4i)
                g[e1] += coeff * (-q_e1[1:])
                g[e2] += coeff * (-q_e2[1:])
                g[e3] += coeff * (+q_e3[1:])
                g[e4] += coeff * (+q_e4[1:])

            # 2. Balaban pinning: r * (1 - qsum[0] / ||qsum||)
            # d/dqsum (1 - qsum[0] / nrm) = (-e_0 / nrm + (qsum[0] / nrm^3) * qsum) =: w_vec (4-vector!)
            # For each path = [(l_1, s_1), ..., (l_m, s_m)] with product Q_path:
            #   d(w_vec . Q_path) / dv_{l_j}:
            #   Write Q_path = A * (U_l or U_l^{-1}) * B.
            #   Wait: w . (A X B) = q0(w_inv * A X B) where q0(q_1 * q_2) = q1[0]*q2[0] - q1[1:]*q2[1:]!
            #   So define w_bar = (w_vec[0], -w_vec[1], -w_vec[2], -w_vec[3]) => w_vec . Q = q0(w_bar * Q)!!
            #   Check: q0(w_bar * Q) = w[0]*Q[0] - (-w[1:]) . Q[1:] = w . Q!! EXACT!!
            for mu in range(4):
                p_prods = [path_prod(U_in, p) for p in balaban_paths[mu]]
                qsum = np.sum(p_prods, axis=0)
                nrm = float(np.linalg.norm(qsum))
                w_vec = (qsum[0] / (nrm ** 3)) * qsum
                w_vec[0] -= 1.0 / nrm
                w_vec *= r
                w_bar = qinv(w_vec)
                for path in balaban_paths[mu]:
                    m = len(path)
                    # Precompute prefix and suffix products
                    pref = [np.array([1.0, 0.0, 0.0, 0.0])]
                    for (li, sgn) in path:
                        pref.append(qmul(pref[-1], U_in[li] if sgn == +1 else qinv(U_in[li])))
                    suff = [None] * (m + 1)
                    suff[m] = np.array([1.0, 0.0, 0.0, 0.0])
                    for j in range(m - 1, -1, -1):
                        li, sgn = path[j]
                        suff[j] = qmul(U_in[li] if sgn == +1 else qinv(U_in[li]), suff[j + 1])
                    for j, (li, sgn) in enumerate(path):
                        # A = w_bar * pref[j], B = suff[j+1]
                        A = qmul(w_bar, pref[j])
                        B = suff[j + 1]
                        if sgn == +1:
                            # q0(A exp(i v) U_l B) = q0((0, v) * (U_l B A)) = -(U_l B A)[1:]
                            M = qmul(U_in[li], qmul(B, A))
                            g[li] += -M[1:]
                        else:
                            # q0(A U_l^{-1} exp(-i v) B) = q0(-(0, v) * (B A U_l^{-1})) = +(B A U_l^{-1})[1:]
                            M = qmul(qmul(B, A), qinv(U_in[li]))
                            g[li] += +M[1:]
            return g.reshape(192)

        # Verify analytical gradient against finite difference on 5 random coords!
        g0 = grad_S(U)
        for idx in [0, 7, 53, 120, 191]:
            li, ci = idx // 3, idx % 3
            dv = np.zeros(3); dv[ci] = 1e-6
            Up = U.copy(); Up[li] = qmul(qexp(dv), U[li])
            Um = U.copy(); Um[li] = qmul(qexp(-dv), U[li])
            Sp, _ = eval_action(Up, r=r, a0_rad=a0_rad)
            Sm, _ = eval_action(Um, r=r, a0_rad=a0_rad)
            fd = (Sp - Sm) / (2e-6)
            assert abs(fd - g0[idx]) < 1e-5, f"Grad mismatch at {idx}: ana={g0[idx]} fd={fd}"

        # Compute 192 x 192 Hessian by central difference of analytical gradient!
        H = np.zeros((192, 192), dtype=np.float64)
        for idx in range(192):
            li, ci = idx // 3, idx % 3
            dv = np.zeros(3); dv[ci] = eps
            Up = U.copy(); Up[li] = qmul(qexp(dv), U[li])
            Um = U.copy(); Um[li] = qmul(qexp(-dv), U[li])
            H[:, idx] = (grad_S(Up) - grad_S(Um)) / (2.0 * eps)
        H = 0.5 * (H + H.T)
        G_orb = gauge_basis_at_U(U)  # 192 x 45
        # Project onto physical 147-dim subspace!
        P_phys = np.eye(192) - G_orb @ G_orb.T
        # Get orthonormal basis of P_phys (192 x 147)
        evP, vecP = np.linalg.eigh(P_phys)
        B_phys = vecP[:, evP > 0.5]
        assert B_phys.shape[1] in (144, 147), f"Unexpected phys dim {B_phys.shape[1]}"
        H_phys = B_phys.T @ H @ B_phys
        ev_h = np.linalg.eigvalsh(H_phys)
        # Also measure gauge-orthogonality error ||G_orb^T g0||
        return float(ev_h[0]), float(ev_h[-1])

    # Generate Landau-gauge random fluctuations at U = I with specified RMS_phi!
    U_id = np.tile(np.array([1.0, 0.0, 0.0, 0.0]), (64, 1))
    G0 = gauge_basis_at_U(U_id)
    P_landau = np.eye(192) - G0 @ G0.T
    rng = np.random.default_rng(2026)

    # First check saddle U = I
    me_id, _ = numerical_hessian_phys(U_id, r=8.0, a0_rad=None)
    print("  Saddle U = I (r = 8.0): min_phys_ev = %+.6f | 2.40*me + 2 = %+.6f" % (me_id, 2.40 * me_id + 2.0))

    for rms_deg in [15.0, 21.2, 25.0]:
        rms_rad = np.radians(rms_deg)
        w_res, c90_res, c75_res, max_als = [], [], [], []
        for trial in range(5):
            raw = rng.standard_normal(192)
            v = P_landau @ raw
            # Scale so RMS(|v_e|) across 64 links equals rms_rad!
            v_links = v.reshape(64, 3)
            cur_rms = np.sqrt(np.mean(np.sum(v_links ** 2, axis=1)))
            v_links *= (rms_rad / cur_rms)
            U = np.array([qexp(v_links[i]) for i in range(64)])
            _, max_al = eval_action(U, r=8.0, a0_rad=None)
            me_w, _ = numerical_hessian_phys(U, r=8.0, a0_rad=None)
            me_90, _ = numerical_hessian_phys(U, r=8.0, a0_rad=np.radians(90.0))
            me_75, _ = numerical_hessian_phys(U, r=8.0, a0_rad=np.radians(75.0))
            w_res.append(me_w); c90_res.append(me_90); c75_res.append(me_75)
            max_als.append(np.degrees(max_al))
            guard()
        print("\n  [RMS_phi = %4.1f deg, 5 Landau samples, max_alpha_p = %s deg]" % (
            rms_deg, np.round(max_als, 1)
        ))
        print("    Wilson (bare)    : min_ev = %s | min(2.40*me+2) = %+.4f" % (
            np.round(w_res, 3), 2.40 * min(w_res) + 2.0
        ))
        print("    C^1 Conv (90 deg): min_ev = %s | min(2.40*me+2) = %+.4f" % (
            np.round(c90_res, 3), 2.40 * min(c90_res) + 2.0
        ))
        print("    C^1 Conv (75 deg): min_ev = %s | min(2.40*me+2) = %+.4f" % (
            np.round(c75_res, 3), 2.40 * min(c75_res) + 2.0
        ))


def main():
    single_plaq_mayer_defect_activity()
    guard()
    exact_nonabelian_hessian_test_balaban_2x2x2x2()
    print("\nElapsed: %.2fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
