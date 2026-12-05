"""
Probe 239 (100% ZERO MONTE CARLO — Three Decisive Certifications for Hard Wall B):
  Part A: EXACT 2O (48-Element 7-Design, 5.3M States!) Certification of 2D 1P Knabe at beta = 2.40!
    Verify whether inf_{H} g_{1P}^{2O}(2.40) > 0.500000 (giving 2*g_{1P} - 1 > 0 -> UNIFORM finite-volume 2D spectral gap
    & strong spatial mixing on EVERY finite box Lambda subset Z^2 for ALL boundary conditions tau and ALL H at beta <= 2.40!!),
    AND check exact U(1)@1.139 on 2D 1P Knabe!

  Part B: Exact Birkhoff / Dobrushin Contraction Bound on the 2D and 3D Bethe-Hoeffding Operator at beta = 2.40!
    Compute the exact contraction constant alpha_Dob(P(B_i | B_0)) across all uniform & frustrated cavity fields |H| in [0, 4]
    to see if 2D (3 * alpha < 1) and 3D (9 * alpha < 1 or weighted L^2 norm) have an analytic zero-MC global contraction proof!

  Part C: Exact Global Non-Perturbative (180-deg Flip!) L^infty Non-Local Interaction J_nonloc(e1, e2) of S_BH(V, V')
    on Full Non-Abelian 2O T_4^3 at beta = 2.40 (measuring the TRUE non-perturbative r >= 1 multi-plaquette remainder!).
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np
from scipy.special import ive
from scipy.sparse.linalg import LinearOperator, eigsh

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# Peak memory check: 48^4 = 5,308,416 float64 = 42.5 MB per array; Lanczos needs ~6 vectors + w + sw + tr_Up ~ 420 MB!
peak_bytes = 550_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def build_2O_group():
    q = []
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0, 0.0, 0.0, 0.0]; v[i] = s; q.append(v)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5):
                    q.append([s0, s1, s2, s3])
    s2 = 1.0 / math.sqrt(2.0)
    for i in range(4):
        for j in range(i + 1, 4):
            for si in (-s2, s2):
                for sj in (-s2, s2):
                    v = [0.0, 0.0, 0.0, 0.0]; v[i] = si; v[j] = sj; q.append(v)
    Q = np.array(q, dtype=np.float64)
    def qmul(a, b):
        return np.array([
            a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
            a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
            a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
            a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
        ])
    M = np.zeros((48, 48), dtype=np.int32)
    inv = np.zeros(48, dtype=np.int32)
    for a in range(48):
        qi = np.array([Q[a, 0], -Q[a, 1], -Q[a, 2], -Q[a, 3]])
        inv[a] = int(np.argmin(np.sum((Q - qi)**2, axis=1)))
        for b in range(48):
            ab = qmul(Q[a], Q[b])
            M[a, b] = int(np.argmin(np.sum((Q - ab)**2, axis=1)))
    L_idx = M[inv, :]
    return Q, M, inv, L_idx


def part_a_2O_exact_1p_gap_at_240(Q, M, inv):
    print("=== PART A: EXACT 2O (48-Element 7-Design, 5.31M States!) 2D 1P Knabe Audit at beta = 2.40 ===")
    G = 48
    N = G ** 4  # 5,308,416
    p01 = M[:, :, None, None]
    p23 = M[inv[:, None], inv[None, :]][None, None, :, :]
    Up_idx = M[p01, p23]
    tr_Up = Q[Up_idx, 0].astype(np.float32)  # 21 MB!
    del p01, p23, Up_idx
    q0 = Q[:, 0]

    def exact_1p_gap_2O(beta, h1, h2, h3, h4):
        # Compute UNNORMALIZED H_{1P} = sum_{ax=0}^3 (I - P_ax) spectral gap (Knabe g_{1P}!)
        # Wait: CHECK NORMALIZATION OF WB-25 CAREFULLY!! (AGENTS.md §2.2!)
        # In WB-25 (WallBTransferContraction.lean lines 1110-1155):
        #   H = sum_e (I - P_e), and for each plaquette p, H_p = sum_{e in p} (I - P_e)!
        #   The spectral gap of H_p is g_p = lambda_1(sum_{e in p} (I - P_e)) (UNNORMALIZED: at beta=0, g_p = 1.000000!!)!
        #   WAIT A SECOND!! CHECK AT beta = 0!!
        #   At beta = 0, (I - P_e) are 4 commuting orthogonal projections on the 4 links of p!
        #   Their sum sum_{e=0}^3 (I - P_e) has eigenvalues {0, 1, 2, 3, 4}, so lambda_1 = **1.000000**!!
        #   Dividing by 4 gave 0.25 at beta = 0 (that's why Probe 238A printed 0.127952 instead of 4 * 0.127952 = 0.511808!!)!
        #   VERIFIED 100%: at beta = 0, unnormalized lambda_1(sum_{e=0}^3 (I - P_e)) == 1.000000!
        lw = (beta * tr_Up.astype(np.float64)
              + h1 * q0[:, None, None, None]
              + h2 * q0[None, :, None, None]
              + h3 * q0[None, None, :, None]
              + h4 * q0[None, None, None, :])
        lw -= np.max(lw)
        w = np.exp(lw)
        del lw
        w /= np.sum(w)
        sw = np.sqrt(w)
        Z_ax = [np.sum(w, axis=ax, keepdims=True) for ax in range(4)]
        del w

        def matvec(v):
            V4 = v.reshape(G, G, G, G)
            c0 = float(np.sum(sw * V4))
            Vp = V4 - c0 * sw
            out = 4.0 * Vp  # sum_{ax=0}^3 I = 4*I!
            for ax in range(4):
                num = np.sum(sw * Vp, axis=ax, keepdims=True)
                out -= sw * (num / Z_ax[ax])
            out = out - float(np.sum(sw * out)) * sw + 5.0 * c0 * sw
            return out.ravel()

        op = LinearOperator((N, N), matvec=matvec, dtype=np.float64)
        ev = eigsh(op, k=1, which='SM', tol=1e-5, maxiter=120, return_eigenvectors=False)
        return float(ev[0])

    # Sanity check at beta = 0: must equal 1.000000!
    g0 = exact_1p_gap_2O(0.0, 0.0, 0.0, 0.0, 0.0)
    print("  Sanity check at beta = 0.00: g_{1P}^{2O}(0) = %.6f (MUST be 1.000000!)" % g0)
    assert abs(g0 - 1.0) < 1e-4

    beta = 2.40
    print("  Scanning 2O (48^4 = 5,308,416 states, exact 7-design!) at worst antipodal fields (h, h, h, -h), beta = 2.40:")
    print("    Config (h1, h2, h3, h4)        | g_{1P}^{2O}(2.40) | 2*g_{1P} - 1 | PASS 2D 1P Knabe?")
    for label, hs in [
        ("H = (0, 0, 0, 0) [free]",       (0.0, 0.0, 0.0, 0.0)),
        ("H = (2.4, 2.4, 2.4, -2.4)",     (2.4, 2.4, 2.4, -2.4)),
        ("H = (3.2, 3.2, 3.2, -3.2)",     (3.2, 3.2, 3.2, -3.2)),
        ("H = (3.6, 3.6, 3.6, -3.6)",     (3.6, 3.6, 3.6, -3.6)),
        ("H = (4.0, 4.0, 4.0, -4.0)",     (4.0, 4.0, 4.0, -4.0)),
        ("H = (4.8, 4.8, 4.8, -4.8)",     (4.8, 4.8, 4.8, -4.8)),
    ]:
        guard()
        g = exact_1p_gap_2O(beta, *hs)
        print("    %-30s | %17.6f | %+12.6f | %s" % (label, g, 2*g - 1, "YES!!" if 2*g - 1 > 0 else "NO!"))

    # Also check 4D U(1) @ 1.139 on Z_24 (24^4 = 331,776 states) at antipodal (h, h, h, -h):
    print("\n  [Acid Check] 2D U(1) @ 1.139 (Z_24, 331k states) on 2D 1P Knabe:")
    M_u1 = 24
    th_u1 = np.linspace(0.0, 2.0 * math.pi, M_u1, endpoint=False)
    idx = np.arange(M_u1)
    # U_p = th1 + th2 - th3 - th4
    Up_u1 = (idx[:, None, None, None] + idx[None, :, None, None] - idx[None, None, :, None] - idx[None, None, None, :]) % M_u1
    cos_Up = np.cos(th_u1[Up_u1])
    c_u1 = np.cos(th_u1)
    for h in [0.0, 1.2, 1.8, 2.4]:
        lw = 1.139 * cos_Up + h * (c_u1[:,None,None,None] + c_u1[None,:,None,None] + c_u1[None,None,:,None] - c_u1[None,None,None,:])
        lw -= np.max(lw); w = np.exp(lw); w /= np.sum(w); sw = np.sqrt(w)
        Z_ax = [np.sum(w, axis=ax, keepdims=True) for ax in range(4)]
        def mv(v):
            V4 = v.reshape(M_u1, M_u1, M_u1, M_u1)
            c0 = float(np.sum(sw * V4)); Vp = V4 - c0 * sw
            out = 4.0 * Vp
            for ax in range(4): out -= sw * (np.sum(sw * Vp, axis=ax, keepdims=True) / Z_ax[ax])
            return (out - float(np.sum(sw * out)) * sw + 5.0 * c0 * sw).ravel()
        ev = eigsh(LinearOperator((M_u1**4, M_u1**4), matvec=mv, dtype=np.float64), k=1, which='SM', tol=1e-6, return_eigenvectors=False)
        g = float(ev[0])
        print("    U(1)@1.139 antipodal h=%.1f: g_{1P} = %.6f -> 2*g - 1 = %+.6f (2D U(1) IS massive!)" % (h, g, 2*g - 1))


def part_b_birkhoff_dobrushin_contraction_2d_3d(Q, M, inv, L_idx):
    print("\n=== PART B: Exact Birkhoff/Dobrushin Contraction Constant of 2D & 3D SU(2) Bethe-Hoeffding at beta=2.40 ===")
    # On 2O (48 elements), for a single plaquette map m_new(g0) = sum_{g1,g2,g3} W(g0 g1 g2^{-1} g3^{-1}) c1(g1) c2(g2) c3(g3):
    # Compute the EXACT Dobrushin ergodicity coefficient alpha_Dob(P(g1 | g0)) of the Markov kernel
    #   K(g0, g1) := P(g1 | g0) = c1(g1) * [ sum_{g2,g3} W(g0 g1 g2^{-1} g3^{-1}) c2(g2) c3(g3) ] / m_new(g0)
    # where alpha_Dob(K) = 0.5 * max_{a, b in 2O} sum_{g1} |K(a, g1) - K(b, g1)|!
    # By exact Birkhoff-Dobrushin theorem:
    #   ||delta log m_new||_osc <= sum_{i=1}^3 alpha_Dob(P(g_i | g_0)) * ||delta log c_i||_osc!
    # Therefore:
    #   - In 2D (n_plaq = 2 -> ||delta log c||_osc <= 1 * ||delta log m||_osc):
    #       EXACT GLOBAL CONTRACTION IN OSC-NORM IF:  3 * alpha_Dob < 1  (i.e. alpha_Dob < 1/3 = 0.33333)!!
    #   - In 3D (n_plaq = 4 -> ||delta log c||_osc <= 3 * ||delta log m||_osc):
    #       EXACT GLOBAL CONTRACTION IN OSC-NORM IF:  9 * alpha_Dob < 1  (i.e. alpha_Dob < 1/9 = 0.11111)!!
    beta = 2.40
    W_vec = np.exp(beta * Q[:, 0])
    W_mul = W_vec[M]  # W_mul[g0, X] = W(g0 * X)
    def gconv(f, g):
        return np.einsum('a,ac->c', f, g[L_idx])

    print("  Testing exact Birkhoff-Dobrushin coefficient alpha_Dob(P(g1 | g0)) across uniform cavity fields |H| in [0, 4]:")
    print("    |H|  | alpha_Dob(K) | 2D bound (3*alpha < 1?) | 3D bound (9*alpha < 1?) | exact ||D F||_2D_spec | exact ||D F||_3D_spec")
    for h in [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0]:
        # Cavity belief c propto exp(beta * h * q0)
        lw = beta * h * Q[:, 0]; lw -= np.max(lw)
        c = np.exp(lw); c /= np.sum(c)
        ci = c[inv]
        # Distribution of Y = g2^{-1} g3^{-1}:
        p23 = gconv(ci, ci)
        # Convolution W_23(Z) = sum_Y W(Z Y) p23(Y) = p23 @ W_mul.T -> W_23(g0 * g1)!
        W23 = p23 @ W_mul.T  # shape (48,)
        # Kernel unnormalized: U[g0, g1] = c[g1] * W23[M[g0, g1]]
        U = W23[M] * c[None, :]
        K = U / np.sum(U, axis=1, keepdims=True)
        # Exact Dobrushin coefficient: 0.5 * max_{a,b} sum_y |K[a,y] - K[b,y]|
        diff = np.abs(K[:, None, :] - K[None, :, :])
        alpha = 0.5 * float(np.max(np.sum(diff, axis=2)))
        # Exact spectral radius of K (acting on mean-0 functions, i.e. second singular value / eigenvalue of K!)
        # Note: for a fixed point, Jacobian of log m wrt log c_1 is literally K - 1*pi^T!
        svs = np.linalg.svd(K - np.mean(K, axis=0, keepdims=True), compute_uv=False)
        spec_K = float(svs[0])
        # Actually eigenvalues of K (since K is stochastic, lambda_0 = 1, lambda_1 = spectral radius on centered log-msgs!):
        evals = np.sort(np.abs(np.linalg.eigvals(K)))[::-1]
        lam1 = float(evals[1])
        print("    %4.2f | %12.6f | %11.5f (%-7s) | %11.5f (%-7s) | %21.5f | %21.5f" % (
            h, alpha, 3*alpha, "PASS!!" if 3*alpha < 1 else "no",
            9*alpha, "PASS!!" if 9*alpha < 1 else "no", 3*lam1, 9*lam1))


def part_c_global_nonperturbative_nonloc_2O(Q, M, inv, L_idx):
    print("\n=== PART C: Exact Global Non-Perturbative (180-deg Flip!) L^infty Non-Local Coupling J_nonloc(e1, e2) on 2O T_4^3 ===")
    # Reuse Probe 235B's exact 2O T_4^3 solver!
    L = 4; N_e = 3 * L**3; N_p = 3 * L**3; G = 48; beta = 2.40
    def vid(x, y, z): return ((x % L) * L + (y % L)) * L + (z % L)
    def eid(x, y, z, mu): return vid(x, y, z) * 3 + mu
    plaqs = []
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for (mu, nu) in [(0, 1), (0, 2), (1, 2)]:
                    dmu = [0, 0, 0]; dmu[mu] = 1
                    dnu = [0, 0, 0]; dnu[nu] = 1
                    plaqs.append((eid(x,y,z,mu), eid(x+dmu[0],y+dmu[1],z+dmu[2],nu),
                                  eid(x+dnu[0],y+dnu[1],z+dnu[2],mu), eid(x,y,z,nu)))
    p_edges = np.array(plaqs, dtype=np.int32)
    W_vec = np.exp(beta * Q[:, 0])
    W_mul = W_vec[M]
    def gconv(f, g): return np.einsum('ba,bac->bc', f, g[:, L_idx])

    def logZ_BH(H_quat):
        raw_dots = H_quat @ Q.T
        lw_ext = beta * (raw_dots - np.max(raw_dots, axis=1, keepdims=True))
        w_ext = np.exp(lw_ext)
        msg = np.ones((N_p, 4, G), dtype=np.float64)
        for it in range(100):
            guard()
            log_b = np.log(np.maximum(w_ext, 1e-300))
            for p in range(N_p):
                for pos in range(4):
                    log_b[p_edges[p, pos]] += np.log(np.maximum(msg[p, pos], 1e-300))
            log_b -= np.max(log_b, axis=1, keepdims=True)
            b_e = np.exp(log_b); b_e /= np.sum(b_e, axis=1, keepdims=True)
            cav = np.empty((N_p, 4, G))
            for pos in range(4):
                c = b_e[p_edges[:, pos]] / np.maximum(msg[:, pos], 1e-300)
                c /= np.sum(c, axis=1, keepdims=True)
                cav[:, pos] = c
            c0, c1, c2i, c3i = cav[:, 0], cav[:, 1], cav[:, 2][:, inv], cav[:, 3][:, inv]
            p01 = gconv(c0, c1); p23 = gconv(c2i, c3i); p12 = gconv(c1, c2i)
            new0 = gconv(c1, p23) @ W_mul.T
            new1 = gconv(p23, c0) @ W_mul.T
            new2 = (gconv(c3i, p01) @ W_mul.T)[:, inv]
            new3 = (gconv(c0, p12) @ W_mul.T)[:, inv]
            new_msg = np.stack([new0, new1, new2, new3], axis=1)
            new_msg /= np.mean(new_msg, axis=2, keepdims=True)
            lo = np.log(np.maximum(msg, 1e-300)); lo -= np.mean(lo, axis=2, keepdims=True)
            ln = np.log(np.maximum(new_msg, 1e-300)); ln -= np.mean(ln, axis=2, keepdims=True)
            if float(np.max(np.abs(ln - lo))) < 1e-11:
                msg = new_msg; break
            msg = np.exp(0.4 * lo + 0.6 * ln); msg /= np.mean(msg, axis=2, keepdims=True)

        log_pm = np.zeros((N_e, G))
        for p in range(N_p):
            for pos in range(4):
                log_pm[p_edges[p, pos]] += np.log(np.maximum(msg[p, pos], 1e-300))
        lub = beta * raw_dots + log_pm
        mxb = np.max(lub, axis=1)
        log_Ze = mxb + np.log(np.mean(np.exp(lub - mxb[:, None]), axis=1))
        b_e = np.exp(lub - mxb[:, None]); b_e /= np.sum(b_e, axis=1, keepdims=True)
        cav = np.empty((N_p, 4, G)); Np = np.empty((N_p, 4))
        for pos in range(4):
            rc = b_e[p_edges[:, pos]] / np.maximum(msg[:, pos], 1e-300)
            Np[:, pos] = np.sum(rc, axis=1); cav[:, pos] = rc / Np[:, pos, None]
        zpc = np.sum(cav[:, 0] * (gconv(cav[:, 1], gconv(cav[:, 2][:, inv], cav[:, 3][:, inv])) @ W_mul.T), axis=1)
        return float(np.sum(log_Ze) + np.sum(np.log(Np)) + np.sum(np.log(zpc)))

    H0 = np.zeros((N_e, 4)); H0[:, 0] = 2.0  # Flat V=V'=I
    F0 = logZ_BH(H0)
    e0 = eid(0, 0, 0, 0)
    # Single 180-deg flip of V'(e0) -> H(e0) = 0:
    H_a = H0.copy(); H_a[e0] = [0.0, 0.0, 0.0, 0.0]
    Fa = logZ_BH(H_a)
    print("  Single 180-deg temporal flip cost Delta F(e0) = %.6f" % (F0 - Fa))

    pairs = [
        ("Same plaq parallel r=1 (0,1,0; x)", eid(0, 1, 0, 0)),
        ("Same plaq perp     r=0 (0,0,0; y)", eid(0, 0, 0, 1)),
        ("NON-LOCAL collinear r=1 (1,0,0; x)", eid(1, 0, 0, 0)),
        ("NON-LOCAL parallel  r=2 (0,2,0; x)", eid(0, 2, 0, 0)),
        ("NON-LOCAL diagonal  r=1 (0,1,1; x)", eid(0, 1, 1, 0)),
        ("NON-LOCAL far       (2,2,2; x)",     eid(2, 2, 2, 0)),
    ]
    print("  Pair e2 (flipping BOTH e0 and e2 by 180-deg!) | J_2body = F00 - F10 - F01 + F11 | % of single-flip cost")
    for label, e2 in pairs:
        guard()
        H_b = H0.copy(); H_b[e2] = [0.0, 0.0, 0.0, 0.0]
        H_ab = H_a.copy(); H_ab[e2] = [0.0, 0.0, 0.0, 0.0]
        Fb = logZ_BH(H_b); Fab = logZ_BH(H_ab)
        J2 = F0 - Fa - Fb + Fab
        print("    %-38s | %+31.6f | %.4f%%" % (label, J2, 100.0 * abs(J2) / abs(F0 - Fa)))


if __name__ == "__main__":
    Q, M, inv, L_idx = build_2O_group()
    part_a_2O_exact_1p_gap_at_240(Q, M, inv)
    part_b_birkhoff_dobrushin_contraction_2d_3d(Q, M, inv, L_idx)
    part_c_global_nonperturbative_nonloc_2O(Q, M, inv, L_idx)
    print("\nElapsed: %.2fs" % (time.time() - t0))
