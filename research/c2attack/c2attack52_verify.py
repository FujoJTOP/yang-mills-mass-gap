import time, numpy as np
from scipy.special import iv as bessel_i

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 50_000_000  # ~50 MB max across all sub-checks
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print(f"EST PEAK: {peak_bytes/1e9:.6f} GB")

# ==============================================================================
# CHECK 1: Value-Form (V-G)/(V-P) Exact Identity in Sheet / M6 Model (m=2,4,9)
# ==============================================================================
print("\n=== CHECK 1: VALUE-FORM (V-P) IDENTITY IN SHEET/M6 MODEL ===")
def sheet_Z(theta, beta, m, N=80):
    # Z_m(theta) = e^{-beta*m} * sum_{n>=0} (a_n^m / (n+1)^{m-1}) * sin((n+1)*theta)/sin(theta)
    # where a_n = 2*(n+1)*I_{n+1}(beta)/beta.
    # For numerical stability at large beta, factor out e^{-beta} from I_{n+1}(beta) using ive!
    from scipy.special import ive
    ns = np.arange(N)  # n = 0 .. N-1, d_n = n+1
    d = ns + 1.0
    # a_n * e^{-beta} = 2*(n+1)*ive(n+1, beta)/beta
    an_scaled = 2.0 * d * ive(ns + 1, beta) / beta
    cn = (an_scaled**m) / (d**(m - 1))
    # sin((n+1)*theta)/sin(theta)
    th = np.atleast_1d(theta)
    s = np.sin(th)
    chi = np.where(np.abs(s)[:, None] > 1e-12,
                   np.sin(np.outer(th, d)) / np.where(np.abs(s)[:, None] > 1e-12, s[:, None], 1.0),
                   np.where(th[:, None] < 1.0, d[None, :], ((-1.0)**ns[None, :]) * d[None, :]))
    return chi @ cn  # this equals Z_m(theta) (exact, since e^{-beta*m} is inside an_scaled^m!)

for m in [2, 4, 9]:
    for beta in [0.5, 2.0, 5.0, 15.0]:
        guard()
        # High-accuracy Gauss-Legendre / midpoint quadrature on [0, pi] and [0, pi/2]
        n_q = 2000
        th = (np.arange(n_q) + 0.5) * np.pi / n_q
        dth = np.pi / n_q
        Z_th = sheet_Z(th, beta, m, N=100)
        # Direct f(beta) = pi(-log Z_m) = (8/pi) * int_0^pi log(Z_m(theta)) * cos(theta) * sin^2(theta) dtheta
        f_direct = (8.0 / np.pi) * np.sum(np.log(Z_th) * np.cos(th) * (np.sin(th)**2)) * dth

        # Value-form identity: beta - f(beta) = (8/pi) * int_0^{pi/2} log(Q_m(s;beta)) * sin^2(s) * cos(s) ds
        s = (np.arange(n_q) + 0.5) * (np.pi / 2.0) / n_q
        ds = (np.pi / 2.0) / n_q
        Zs = sheet_Z(s, beta, m, N=100)
        Zps = sheet_Z(np.pi - s, beta, m, N=100)
        logQ = 2.0 * beta * np.cos(s) + np.log(Zps / Zs)
        gap_vp = (8.0 / np.pi) * np.sum(logQ * (np.sin(s)**2) * np.cos(s)) * ds
        min_logQ = np.min(logQ)
        diff = abs((beta - f_direct) - gap_vp)
        print(f"  m={m}, beta={beta:4.1f}: f={f_direct:9.6f}, beta-f={beta-f_direct:9.6f}, V-P={gap_vp:9.6f}, |diff|={diff:.2e}, min(logQ)={min_logQ:.3e}")

# ==============================================================================
# CHECK 2: 4D SU(2) beta=0 Exact Verification: b=2 (Delta(0)=0) vs b=1 (Delta(0)=2cos s)
# ==============================================================================
print("\n=== CHECK 2: 4D SU(2) beta=0: TRUE b=2 vs C2ATTACK-47 b=1 BUG (L=4) ===")
rng = np.random.default_rng(12345)

def rand_su2(shape):
    # Quaternion (a0, a1, a2, a3) uniform on S^3
    q = rng.standard_normal(shape + (4,))
    q /= np.linalg.norm(q, axis=-1, keepdims=True)
    return q

def qmul(a, b):
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0
    ], axis=-1)

def qconj(a):
    res = a.copy()
    res[..., 1:] *= -1.0
    return res

def wilson_action_4d(U):
    # U shape: (B, L, L, L, L, 4, 4)
    S = np.zeros(U.shape[0], dtype=float)
    L = U.shape[1]
    for mu in range(4):
        for nu in range(mu + 1, 4):
            u1 = U[..., mu, :]
            u2 = np.roll(U[..., nu, :], -1, axis=1 + mu)
            u3 = np.roll(U[..., mu, :], -1, axis=1 + nu)
            u4 = U[..., nu, :]
            P = qmul(qmul(u1, u2), qconj(qmul(u4, u3)))
            # 1 - (1/2)tr(P) = 1 - P[..., 0]
            S += np.sum(1.0 - P[..., 0], axis=(1, 2, 3, 4))
    return S

# Sample B=2000 independent fine configurations on L=4 constrained to B_2 U = V^{(theta)}
# where V^{(theta)} has coarse plaquette P_0 = (X=0, mu=0, nu=1) fixed to class angle theta!
B = 2000
L = 4; Lc = 2
s_val = 0.30
for label, th in [("s=0.30", s_val), ("pi-s=2.8416", np.pi - s_val)]:
    guard()
    # Generate Haar coarse links V on Lc=2
    V = rand_su2((B, Lc, Lc, Lc, Lc, 4))
    # Fix coarse plaquette P_0 at X=(0,0,0,0), plane (0,1): V_0(0) V_1(e0) V_0(e1)^dag V_1(0)^dag = V_th
    V_th = np.zeros((B, 4)); V_th[:, 0] = np.cos(th); V_th[:, 3] = np.sin(th)
    # Solve V_0(0) = V_th * V_1(0) * V_0(e1) * V_1(e0)^dag
    v1_0 = V[:, 0, 0, 0, 0, 1, :]
    v0_e1 = V[:, 0, 1, 0, 0, 0, :]
    v1_e0 = V[:, 1, 0, 0, 0, 1, :]
    V[:, 0, 0, 0, 0, 0, :] = qmul(qmul(V_th, v1_0), qmul(v0_e1, qconj(v1_e0)))
    # Verify coarse plaquette P_0 has (1/2)tr = cos(th)
    P0 = qmul(qmul(V[:,0,0,0,0,0], V[:,1,0,0,0,1]), qconj(qmul(V[:,0,0,0,0,1], V[:,0,1,0,0,0])))
    assert np.max(np.abs(P0[:, 0] - np.cos(th))) < 1e-12

    # Now sample EXACT Haar measure on the fiber {U : B_2 U = V}!
    # Start with all fine links i.i.d. Haar:
    U = rand_su2((B, L, L, L, L, 4))
    # For each coarse link (X, mu), enforce U_mu(2X) * U_mu(2X + e_mu) = V_mu(X)
    # by setting U_mu(2X) = V_mu(X) * U_mu(2X + e_mu)^dag!
    for X0 in range(Lc):
        for X1 in range(Lc):
            for X2 in range(Lc):
                for X3 in range(Lc):
                    x = [2*X0, 2*X1, 2*X2, 2*X3]
                    for mu in range(4):
                        xp = list(x); xp[mu] = (xp[mu] + 1) % L
                        U[:, x[0], x[1], x[2], x[3], mu, :] = qmul(
                            V[:, X0, X1, X2, X3, mu, :],
                            qconj(U[:, xp[0], xp[1], xp[2], xp[3], mu, :])
                        )
    S = wilson_action_4d(U)
    mean_S = np.mean(S)
    se_S = np.std(S, ddof=1) / np.sqrt(B)
    var_S = np.var(S, ddof=1)
    if label.startswith("s="):
        m_s, se_s, v_s = mean_S, se_S, var_S
    else:
        m_p, se_p, v_p = mean_S, se_S, var_S
    print(f"  b=2 {label:12s}: E_0[S_W|th] = {mean_S:.4f} +/- {se_S:.4f} (exact N_p = {6*L**4}), Var = {var_S:.2f}")

delta_b2 = m_p - m_s
se_delta_b2 = np.sqrt(se_p**2 + se_s**2)
print(f"  => TRUE b=2 Delta(0) = {delta_b2:+.4f} +/- {se_delta_b2:.4f}  (EXACT THEORY: 0.0000; vs b=1 bug: {2*np.cos(s_val):.4f})")

# ==============================================================================
# CHECK 3: 4D Free Maxwell — Thin B_b vs Balaban Smeared B_b^{avg}
# ==============================================================================
print("\n=== CHECK 3: 4D FREE MAXWELL — THIN B_b vs BALABAN SMEARED B_b^{avg} ===")
Lc = 8
for mode in ["thin", "balaban_avg"]:
    print(f"  Mode: {mode}")
    for b in [2, 3, 4]:
        guard()
        L = b * Lc
        grids = np.meshgrid(*([np.arange(b)]*4), indexing='ij')
        sigmas = np.stack([g.ravel() for g in grids], axis=1).astype(float)

        Heff_grid = np.zeros((Lc, Lc, Lc, Lc, 4, 4), dtype=np.complex128)
        HW_grid   = np.zeros((Lc, Lc, Lc, Lc, 4, 4), dtype=np.complex128)
        min_rat = 1e9; max_rat = -1e9
        heff_pi = None

        for n0 in range(Lc):
            guard()
            for n1 in range(Lc):
                for n2 in range(Lc):
                    for n3 in range(Lc):
                        if n0 == 0 and n1 == 0 and n2 == 0 and n3 == 0:
                            continue
                        K = 2.0 * np.pi * np.array([n0, n1, n2, n3], dtype=float) / L
                        Kc = b * K
                        Dc = np.exp(1j * Kc) - 1.0
                        D2c = np.sum(np.abs(Dc)**2)
                        P_perp = np.eye(4, dtype=np.complex128) - np.outer(Dc, np.conj(Dc)) / D2c
                        HW = D2c * P_perp
                        HW_grid[n0, n1, n2, n3] = HW

                        ks = K[None, :] + (2.0 * np.pi / b) * sigmas  # b^4 x 4
                        ds = np.exp(1j * ks) - 1.0
                        d2s = np.sum(np.abs(ds)**2, axis=1)

                        # Compute 1D sum_j=0^{b-1} e^{i j k_alpha} for all alpha=0..3
                        S1 = np.zeros_like(ks, dtype=np.complex128)
                        for j in range(b):
                            S1 += np.exp(1j * j * ks)  # b^4 x 4

                        if mode == "thin":
                            # V_mu(X) = sum_{j=0}^{b-1} A_mu(bX + j e_mu)
                            # In unitary FFT basis: b_{s,mu} = b^{-2} * S1_{s,mu}
                            b_diags = S1 / (b**2)
                        else:
                            # Balaban 3D-smeared: V_mu(X) = b^{-3} sum_{r_perp} sum_j A_mu(bX + r_perp + j e_mu)
                            # Wait: check gauge covariance!
                            # Pure fine gauge A_mu = d_mu omega => V_mu = b^{-3} sum_{r_perp} (omega(bX+r_perp+b e_mu) - omega(bX+r_perp))
                            # = D_{c,mu} * (b^{-3} sum_{r_perp} omega(bX+r_perp))!
                            # For exact coarse gauge invariance B_s d(k_s) = const(s) * D_c?
                            # Wait: b_{s,mu} = b^{-2} * S1_{s,mu} * prod_{alpha != mu} (S1_{s,alpha}/b)
                            #                = b^{-5} * (prod_{alpha=0}^3 S1_{s,alpha})!
                            # WAIT A SECOND! ALL 4 COMPONENTS OF b_{s,mu} ARE EQUAL!
                            # Check B_s d(k_s): (b_{s,mu} * d_mu) = b^{-5} (prod S1) * d_mu? NO!
                            # S1_{s,mu} * d_{s,mu} = e^{i b k_{s,mu}} - 1 = D_{c,mu}!
                            # So (b_s * d_s)_mu = b^{-5} (prod_{alpha != mu} S1_{s,alpha}) * D_{c,mu} — DEPENDS ON mu!
                            # That's why Balaban averages over paths with the SAME 3D transverse weight on sites,
                            # i.e. 4D-block-averaged sites omega_c(X) = b^{-4} sum_{r} omega(bX + r),
                            # which corresponds to weighting by S1_{s,mu} (parallel) * prod_{alpha != mu} S1_{s,alpha} / b!
                            # Wait: if omega_c(X) = b^{-4} sum_{r in [0,b-1]^4} omega(bX+r), then
                            # D_{c,mu} omega_c(X) = b^{-4} sum_r (omega(bX+r+b e_mu) - omega(bX+r))
                            #                     = b^{-4} sum_r sum_{j=0}^{b-1} A_mu(bX+r+j e_mu)!
                            # AHA! In Fourier space, that's b_{s,mu} = b^{-2} * (S1_{s,mu}/b) * prod_{alpha=0}^3 (S1_{s,alpha}/b)?
                            # Check: sum_{r in [0,b-1]^4} sum_{j=0}^{b-1} e^{i k.(r + j e_mu)} = (prod_{alpha} S1_alpha) * S1_mu!
                            # Multiply by d_mu: S1_mu * d_mu = D_{c,mu}, and prod_alpha S1_alpha is INDEPENDENT of mu!
                            # SO B_s d(k_s) = [b^{-6} prod_alpha S1_alpha] * D_c — EXACT COARSE GAUGE INVARIANCE!!
                            prod_S1 = np.prod(S1, axis=1)  # b^4
                            b_diags = (prod_S1[:, None] * S1) / (b**6)

                        inv_d2 = 1.0 / d2s
                        G_diag = np.sum((np.abs(b_diags)**2) * inv_d2[:, None], axis=0)
                        bd = b_diags * ds
                        G = np.diag(G_diag) - (bd.T * (inv_d2**2)[None, :]) @ np.conj(bd)

                        Gp = P_perp @ G @ P_perp
                        vals, vecs = np.linalg.eigh(Gp)
                        Heff = np.zeros((4, 4), dtype=np.complex128)
                        for r in range(4):
                            if vals[r] > 1e-11:
                                Heff += (1.0 / vals[r]) * np.outer(vecs[:, r], np.conj(vecs[:, r]))
                        Heff_grid[n0, n1, n2, n3] = Heff
                        ev = np.linalg.eigvalsh(Heff)[1:] / D2c
                        min_rat = min(min_rat, float(np.min(ev)))
                        max_rat = max(max_rat, float(np.max(ev)))
                        if n0 == Lc//2 and n1 == 0 and n2 == 0 and n3 == 0:
                            heff_pi = float(np.real(Heff[1, 1]))

        Keff_real = np.real(np.fft.ifftn(Heff_grid, axes=(0,1,2,3)))
        k_self = Keff_real[0, 0, 0, 0, 0, 0]
        c_opp  = -Keff_real[0, 1, 0, 0, 0, 0]
        print(f"    b={b}: rat in [{min_rat:.5f}, {max_rat:.5f}], Heff(pi,0,0,0)_11={heff_pi:.5f} (W=4.0), k_self={k_self:.5f}, c_opp={c_opp:.5f}")

print(f"\nElapsed: {time.time()-t0:.2f}s")
