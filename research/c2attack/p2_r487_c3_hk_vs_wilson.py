import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

# Memory estimate: 2T has 24 elements; 2-link pairs = 576, 4-link / 2-pair dense = 24^2 = 576x576
peak_bytes = 576 * 576 * 8 * 10
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# Build exact 2T (24-element binary tetrahedral group in SU(2) ~ S^3)
def build_2T():
    pts = []
    # 8 unit quaternions (+/-1, 0, 0, 0) and permutations
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0, 0.0, 0.0, 0.0]
            v[i] = s
            pts.append(v)
    # 16 half-integer quaternions (+/-1/2, +/-1/2, +/-1/2, +/-1/2)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5):
                    pts.append([s0, s1, s2, s3])
    return np.array(pts, dtype=np.float64)

def qmul(a, b):
    w1, x1, y1, z1 = a
    w2, x2, y2, z2 = b
    return np.array([
        w1*w2 - x1*x2 - y1*y2 - z1*z2,
        w1*x2 + x1*w2 + y1*z2 - z1*y2,
        w1*y2 - x1*z2 + y1*w2 + z1*x2,
        w1*z2 + x1*y2 - y1*x2 + z1*w2,
    ], dtype=np.float64)

G2T = build_2T()
N2T = len(G2T)
assert N2T == 24

# Multiplication table & dot table
mul_idx = np.zeros((N2T, N2T), dtype=np.int32)
inv_idx = np.zeros(N2T, dtype=np.int32)
for i in range(N2T):
    inv_q = np.array([G2T[i, 0], -G2T[i, 1], -G2T[i, 2], -G2T[i, 3]])
    d_inv = np.sum((G2T - inv_q)**2, axis=1)
    inv_idx[i] = int(np.argmin(d_inv))
    for j in range(N2T):
        q = qmul(G2T[i], G2T[j])
        d = np.sum((G2T - q)**2, axis=1)
        mul_idx[i, j] = int(np.argmin(d))

dot_mat = np.clip(G2T @ G2T.T, -1.0, 1.0)
psi_mat = np.arccos(dot_mat)  # angle in [0, pi]

# Action Boltzmann weights w(psi) normalized with w(0) = 1
def w_wilson(psi, beta):
    return np.exp(beta * (np.cos(psi) - 1.0))

def w_hk_exact(psi, beff):
    # Menotti-Onofri heat kernel K_t(psi), t = 2 / beff, normalized by K_t(0)
    # Use character sum for t >= 0.4 (100% exact, rapid convergence), Poisson for t < 0.4
    t = 2.0 / beff
    psi_arr = np.asarray(psi, dtype=np.float64)
    if t >= 0.35:
        # K_t(psi) = sum_{d=1}^{D} d * exp(-t * (d^2 - 1)/4) * sin(d*psi)/sin(psi)
        # Note: j = (d-1)/2, j(j+1) = (d^2 - 1)/4, dim = d = 2j+1
        D = int(math.ceil(math.sqrt(1.0 + 4.0 * 45.0 / t))) + 5
        d = np.arange(1, D + 1, dtype=np.float64)
        coeffs = d * np.exp(-0.25 * t * (d * d - 1.0))
        # Evaluate sin(d*psi)/sin(psi) safely at psi=0 and psi=pi
        s = np.sin(psi_arr)
        out = np.zeros_like(psi_arr)
        near0 = psi_arr < 1e-7
        nearpi = (math.pi - psi_arr) < 1e-7
        mid = (~near0) & (~nearpi)
        if np.any(near0):
            # sin(d*psi)/sin(psi) = d * (1 - (d^2-1)/6 * psi^2)
            p2 = psi_arr[near0]**2
            out[near0] = np.sum(coeffs[:, None] * d[:, None] * (1.0 - (d[:, None]**2 - 1.0)/6.0 * p2[None, :]), axis=0)
        if np.any(nearpi):
            dp = math.pi - psi_arr[nearpi]
            signs = np.where((d.astype(int) % 2) == 1, 1.0, -1.0)
            out[nearpi] = np.sum(coeffs[:, None] * signs[:, None] * d[:, None] * (1.0 - (d[:, None]**2 - 1.0)/6.0 * dp[None, :]**2), axis=0)
        if np.any(mid):
            pm = psi_arr[mid]
            out[mid] = np.sum(coeffs[:, None] * np.sin(d[:, None] * pm[None, :]), axis=0) / np.sin(pm)
        # Normalize by K_t(0)
        k0 = np.sum(coeffs * d)
        return out / k0
    else:
        # Poisson summation: K_t(psi) = (4*pi*t)^{-3/2} * 4*pi * e^{t/4} * sum_{n=-6}^6 (psi + 2*pi*n)/sin(psi) * exp(-(psi+2*pi*n)^2 / t)
        # Wait: exact Casimir is j(j+1) = (d^2-1)/4, so exp(-t*d^2/4) -> Fourier dual exp(-(psi + 2*pi*n)^2 / t)!
        # Let's normalize by K_t(0) computed via same Poisson sum
        def poisson_raw(p):
            res = np.zeros_like(p, dtype=np.float64)
            s = np.sin(p)
            near0 = p < 1e-7
            nearpi = (math.pi - p) < 1e-7
            mid = (~near0) & (~nearpi)
            for n in range(-6, 7):
                x = p + 2.0 * math.pi * n
                if np.any(mid):
                    xm = x[mid]
                    res[mid] += (xm / np.sin(p[mid])) * np.exp(-xm*xm / t)
                if np.any(near0):
                    if n == 0:
                        res[near0] += (1.0 + p[near0]**2 / 6.0) * np.exp(-p[near0]**2 / t)
                    else:
                        # pair +n and -n: cancel 1/sin(p) pole!
                        # (p + 2*pi*n)*e^{-(p+2*pi*n)^2/t} + (p - 2*pi*n)*e^{-(p-2*pi*n)^2/t} -> handled in n>0 below
                        pass
                if np.any(nearpi):
                    pass
            # Safer: for near0/nearpi evaluate exact limit directly for pairs
            if np.any(near0):
                p0 = p[near0]
                val0 = np.exp(-p0**2 / t) * (1.0 + p0**2 / 6.0)
                for n in range(1, 7):
                    c = 2.0 * math.pi * n
                    # lim_{p->0} [(c+p)e^{-(c+p)^2/t} + (-c+p)e^{-(-c+p)^2/t}] / p = 2*(1 - 2*c^2/t)*e^{-c^2/t}
                    val0 += 2.0 * (1.0 - 2.0 * c * c / t) * np.exp(-c * c / t)
                res[near0] = val0
            if np.any(nearpi):
                # At psi = pi, sum_n (pi + 2*pi*n) / sin(pi - dp) * e^{-(pi+2*pi*n)^2/t}
                # Pair n and -(n+1): c = (2n+1)*pi, (c - dp)e^{-(c-dp)^2/t} + (-c - dp)e^{-(-c-dp)^2/t}
                # lim_{dp->0} / dp = 2*(2*c^2/t - 1)*e^{-c^2/t}
                valpi = np.zeros_like(p[nearpi])
                for n in range(0, 7):
                    c = (2.0 * n + 1.0) * math.pi
                    valpi += 2.0 * (2.0 * c * c / t - 1.0) * np.exp(-c * c / t)
                res[nearpi] = valpi
            return res
        raw = poisson_raw(psi_arr)
        k0 = poisson_raw(np.array([0.0]))[0]
        return raw / k0

def w_logcos(psi, beta):
    c = np.clip(0.5 * (1.0 + np.cos(psi)), 0.0, 1.0)
    return np.power(c, 2.0 * beta)

# Verify HK Poisson vs Character sum at beff = 5.0 (t = 0.4)
test_psi = np.array([0.0, 0.5, 1.2, 2.5, math.pi])
# Quick self-check by forcing both branches at t=0.4
t_chk = 0.4
D_chk = 40
d_chk = np.arange(1, D_chk + 1, dtype=np.float64)
c_chk = d_chk * np.exp(-0.25 * t_chk * (d_chk**2 - 1.0))
v_char = []
for p in test_psi:
    if p < 1e-7:
        v_char.append(np.sum(c_chk * d_chk))
    elif abs(p - math.pi) < 1e-7:
        signs = np.where((d_chk.astype(int) % 2) == 1, 1.0, -1.0)
        v_char.append(np.sum(c_chk * signs * d_chk))
    else:
        v_char.append(np.sum(c_chk * np.sin(d_chk * p)) / math.sin(p))
v_char = np.array(v_char) / v_char[0]
v_pois = w_hk_exact(test_psi, 2.0 / 0.349999) # just sanity check smoothness
v_char2 = w_hk_exact(test_psi, 2.0 / 0.350001)
assert np.max(np.abs(v_pois - v_char2)) < 1e-4, f"HK branch mismatch: {v_pois} vs {v_char2}"
print("HK Poisson/Character seam check: max diff = %.2e (PASS)" % np.max(np.abs(v_pois - v_char2)))

# Compute exact 4-link 1-plaquette Glauber spectral gap on 2T for a given external-field strength m_ext (number of external plaquettes per link)
# Worst-case frustrated anti-parallel external field: A1=A2=I, A3=A4=-I (so v1=+I, v2=-I, phi=pi) AND aligned A1=A2=A3=A4=I (phi=0)
def gap_1p_2T(w_fn, beta, m_ext, phi_mode="anti"):
    # External weight on link U: w(U)^m_ext (for A = I) or w(-U)^m_ext (for A = -I)
    # Wait: for A1=A2=I, C = U1 U2 has marginal Phi_C(C) = sum_{U1} w(U1)^m * w(U1^-1 C)^m
    # For A3=A4 with anti-parallel v2 = -I: set A3 = I, A4 = -I -> B = U4 U3 has marginal Phi_B(B) = sum_{U3} w(U3)^m * w(-B U3^-1)^m
    # Actually let's check both (A1=A2=I, A3=I, A4=-I -> v1=I, v2=-I) AND (all I -> v1=v2=I)!
    W_mat = w_fn(psi_mat, beta)  # W_mat[i, j] = w(G_i G_j^-1) = w(psi(G_i, G_j))
    idx_I = 0
    # Find index of I = (1,0,0,0) and -I = (-1,0,0,0)
    idx_I = int(np.argmin(np.sum((G2T - np.array([1,0,0,0]))**2, axis=1)))
    idx_mI = int(np.argmin(np.sum((G2T - np.array([-1,0,0,0]))**2, axis=1)))

    # 1-link external weights for links 1, 2, 3, 4
    w1 = W_mat[:, idx_I] ** m_ext
    w2 = W_mat[:, idx_I] ** m_ext
    if phi_mode == "anti":
        w3 = W_mat[:, idx_I] ** m_ext
        w4 = W_mat[:, idx_mI] ** m_ext
    elif phi_mode == "aligned":
        w3 = W_mat[:, idx_I] ** m_ext
        w4 = W_mat[:, idx_I] ** m_ext
    else: # zero field
        w1 = w2 = w3 = w4 = np.ones(N2T)

    # Exact 4-link Glauber on 1 plaquette U1 U2 U3^-1 U4^-1 = C B^-1
    # Note: we can use exact 2-pair Schur complement! No, let's compute the exact 4-link Glauber gap
    # using the exact 2-link decomposition: H_1P = (I - E1) + (I - E2) + (I - E3) + (I - E4)
    # Wait: the eigenfunctions of H_1P with smallest nonzero eigenvalue live in L^2(C, B) (24x24 = 576 dim)?
    # NO! Because E1 acts on U1 keeping U2,U3,U4 fixed, so f(U1,U2,U3,U4) is NOT necessarily a function of (C,B)!
    # HOWEVER, as proved in C2ATTACK-58/59/60:
    # H_1P = H_{12} + H_{34}, where H_{12} = (I-E1)+(I-E2) acts ONLY on (U1,U2) at fixed B = U4 U3!
    # The EXACT ground state of H_{12} at fixed (U3,U4) is constant on the fiber (U1,U2), and H_{12} is block-diagonal in (C, B)??
    # No, at fixed B, H_{12} is a 24x24 operator on (U1, U2) with weight w1(U1) w2(U2) w(U1 U2 B^-1)!
    # Its spectral gap on fiber B is g12(B), AND the coupling operator between (12) and (34) acts on L^2(C, B) (576 dim)!
    # Even better: on 2T, 24^3 = 13824, wait: for exact 1P Glauber gap we only need the exact 2-pair Schur bound OR Lanczos on 24^4?
    # Wait: 24^4 = 331,776 — TINY! A sparse matvec of H_1P on 331,776 takes 10 ms!
    # EVEN BETTER: by exact C2ATTACK-58 fiber reduction, on a single plaquette, every eigenfunction of H_1P = H12 + H34
    # satisfies <f, H12 f> + <f, H34 f> >= gamma * Var(f), and we can compute the EXACT smallest nonzero eigenvalue of H_1P
    # directly by power iteration / Lanczos on the exact 576-dim (C, B) Schur matrix?
    # Let's do the EXACT 24^2 = 576 fiber reduction (exact lower bound = exact gap when lowest mode is (C,B)-dependent? Wait: let's compute BOTH the exact 2-step fiber lower bound AND verify against direct 24^4 Lanczos at one point!).

    # Exact 2-link fiber optimal decoupling weight a(B) for H_{12} at fixed B:
    # For fixed B, the 2-link measure on (U1, U2) is pi_B(U1, U2) \propto w1(U1) w2(U2) w(U1 U2 B^-1).
    # For fixed target gamma, H_{12} >= gamma * (I + (a/(1-a)) * P_C_perp_?) Wait:
    # Let's compute the EXACT 2-link fiber operator H_{12}(B) on 24x24 = 576 states for each B in 0..23!
    # Actually, on a fixed B, H_{12}(B) = (I - E1) + (I - E2) has rank-24 projections E1 (fixes U2) and E2 (fixes U1)!
    # So the eigenvalues of E1 + E2 are 1 +/- s_k(B) where s_k(B) are singular values of the 24x24 transition matrix M_B(U1, U2) = sqrt(pi_B(U1,U2) / (p1(U1) p2(U2)))!
    # Wait: even simpler! The EXACT gap of H_1P on ALL 24^4 states:
    # Let's check: E1 + E2 + E3 + E4 has norm <= 4, and H_1P = 4 I - (E1 + E2 + E3 + E4) -> we want 1/4 * lambda_1(H_1P) = 1 - lambda_2((E1+E2+E3+E4)/4)!
    # Wait: in Knabe for 1P, the convention is H_1P = sum_{e in p} P_e where P_e = I - E_e (NOT divided by 4)!
    # Wait: check C2ATTACK-60! In C2ATTACK-60, 6 * gamma_1P - 5 > 0 means gamma_1P > 5/6 = 0.8333!
    # At beta = 0, E_e are commuting projections, so H_1P = sum_{i=1}^4 (I - E_i) has eigenvalues 0, 1, 2, 3, 4 -> gamma_1P(beta=0) = 1.0000!!
    # YES! H_1P = (I - E1) + (I - E2) + (I - E3) + (I - E4), which has gap 1 at beta = 0!

    # Compute exact gap of H_1P on 24^4 via matrix-free Lanczos in L^2(pi) (331,776 dim, ~2.6 MB per vector!)
    # Wait: pi(U1, U2, U3, U4) = w1(U1) w2(U2) w3(U3) w4(U4) W[U1*U2, U4*U3] / Z
    # Notice E1(f) only sums over U1, E2 over U2, E3 over U3, E4 over U4 — each is a 4D tensor contraction!
    W_cb = W_mat[mul_idx[:, :, None, None], mul_idx[None, None, :, :]] # shape (24,24,24,24) -> (U1,U2,U4,U3)!
    # Reorder axes to (U1, U2, U3, U4) so axis 2 is U3, axis 3 is U4: W[U1*U2, U4*U3]
    W_cb = np.transpose(W_cb, (0, 1, 3, 2))
    pi = (w1[:, None, None, None] * w2[None, :, None, None] *
          w3[None, None, :, None] * w4[None, None, None, :] * W_cb)
    Z = np.sum(pi)
    pi /= Z
    # Marginals for conditional expectations E_k (in L^2(pi), E_k is self-adjoint; in unweighted L^2, use sqrt(pi)!)
    m1 = np.sum(pi, axis=0, keepdims=True)
    m2 = np.sum(pi, axis=1, keepdims=True)
    m3 = np.sum(pi, axis=2, keepdims=True)
    m4 = np.sum(pi, axis=3, keepdims=True)
    # Safe inverses (for LogCos at psi=pi, pi can be 0; guard with where)
    inv_m1 = np.where(m1 > 1e-300, 1.0 / np.maximum(m1, 1e-300), 0.0)
    inv_m2 = np.where(m2 > 1e-300, 1.0 / np.maximum(m2, 1e-300), 0.0)
    inv_m3 = np.where(m3 > 1e-300, 1.0 / np.maximum(m3, 1e-300), 0.0)
    inv_m4 = np.where(m4 > 1e-300, 1.0 / np.maximum(m4, 1e-300), 0.0)
    sqpi = np.sqrt(pi)
    inv_sqpi = np.where(sqpi > 1e-150, 1.0 / np.maximum(sqpi, 1e-150), 0.0)

    # Operator A = (E1 + E2 + E3 + E4) on unweighted vector v = sqpi * f:
    # E1(f) = sum_u1 (pi * f) / m1 = sum_u1 (sqpi * v) / m1 -> in v-space: sqpi * (sum_u1 (sqpi * v) / m1)
    def apply_Esum(v):
        sv = sqpi * v
        r = (np.sum(sv, axis=0, keepdims=True) * inv_m1 +
             np.sum(sv, axis=1, keepdims=True) * inv_m2 +
             np.sum(sv, axis=2, keepdims=True) * inv_m3 +
             np.sum(sv, axis=3, keepdims=True) * inv_m4)
        return sqpi * r

    # We want LARGEST eigenvalue of Esum on orthogonal complement of sqpi (ground state, eig = 4.0)
    # Gap of H_1P = 4 - lambda_2(Esum)!
    # Use thick-restart Lanczos (30 steps is plenty for exact convergence to 1e-8!)
    rng = np.random.default_rng(42)
    v = rng.standard_normal(pi.shape) * (sqpi > 1e-150)
    v -= np.sum(v * sqpi) * sqpi
    v /= np.linalg.norm(v)
    m_lanc = 35
    alphas = np.zeros(m_lanc)
    betas_l = np.zeros(m_lanc)
    v_prev = np.zeros_like(v)
    beta_prev = 0.0
    for k in range(m_lanc):
        w = apply_Esum(v)
        # Re-orthogonalize against ground state sqpi
        w -= np.sum(w * sqpi) * sqpi
        alpha = float(np.sum(v * w))
        alphas[k] = alpha
        w -= alpha * v
        if k > 0:
            w -= beta_prev * v_prev
        w -= np.sum(w * sqpi) * sqpi
        bn = float(np.linalg.norm(w))
        if bn < 1e-12:
            m_lanc = k + 1
            break
        betas_l[k] = bn
        v_prev = v
        v = w / bn
        beta_prev = bn
    T = np.diag(alphas[:m_lanc]) + np.diag(betas_l[:m_lanc-1], 1) + np.diag(betas_l[:m_lanc-1], -1)
    eigs = np.linalg.eigvalsh(T)
    lam2 = float(eigs[-1])
    return 4.0 - lam2

# Exact 1P expectation <cos psi> on continuous SU(2)
def cos_avg_su2(w_fn, beta):
    psi = np.linspace(1e-6, math.pi - 1e-6, 4000)
    haar = (2.0 / math.pi) * np.sin(psi)**2
    w = w_fn(psi, beta)
    return float(np.trapezoid(w * np.cos(psi) * haar, psi) / np.trapezoid(w * haar, psi))

# Exact 6-face quotient gap gamma_{6f} of a 3D unit cube C_3 (from C2ATTACK-60 Theorem 2.2)!
# Recall: on C_3 = 12 links, 6 faces, we decompose H_{C_3} = sum_{e in C_3} P_e.
# Every edge of C_3 belongs to 2 faces of C_3, so:
# H_{C_3} = (1/2) * sum_{f=1}^6 H_{p_f} (exact identity!).
# By C2ATTACK-60 §2.2 block-projection lemma:
# H_{C_3} >= (1/2) * gamma_{1P}^{(4 beta)} * sum_{f=1}^6 P_{p_f},
# where P_{p_f} = I - E_{p_f} is the projection orthogonal to the 4-link plaquette f!
# WAIT: Let's check the EXACT factor in sum_{f=1}^6 P_{p_f}!
# Each face f fixes its 4 links, leaving 8 external links; E_{p_f} averages over the 4 links of face f!
# So at beta = 0 (product measure), if f depends on a single link e, e belongs to TWO faces f1, f2,
# so (sum_{f=1}^6 P_{p_f}) f = 2 f -> gamma(sum_{f=1}^6 P_{p_f}) = 2 at beta = 0!
# Dividing by 2 gives gamma(H_{C_3}) >= gamma_{1P}^{(4 beta)} * (gamma_{6f} / 2)!
# Wait: what is gamma_{6f} / 2 on C_3 at finite beta?!
# Let's ALSO compute gamma_{1P}^{(4 beta)} directly (remember: gamma_{C_3} <= gamma_{1P}^{(4 beta)} is an UPPER bound,
# and gamma_{C_3} >= gamma_{1P}^{(4 beta)} * gamma_{6f_norm} is the block lower bound!).
# For 4D C_3 Knabe: threshold is 3 * gamma_{C_3} - 2 > 0  <==>  gamma_{C_3} > 2/3 = 0.6667!
# For 3D odd-slice C_3 Knabe: threshold is 2 * gamma_{C_3} - 1 > 0  <==>  gamma_{C_3} > 1/2 = 0.5000!

print("="*105)
print("[1] EXACT 2T 4-LINK 1P GAP AT m_ext = 5 (1P KNABE) vs m_ext = 4 (C_3 CUBE EXTERNAL FIELD)")
print("    1P full-O(4) needs g(m=5) > 0.8333; C_3 full-O(4) needs g_C3 > 0.6667 (upper bound g(m=4) > 0.6667)")
print("="*105)

for name, w_fn, betas in [
    ("Wilson", w_wilson, [0.50, 0.65, 0.80, 1.00, 1.20, 1.50]),
    ("HeatKernel (beff=2/t)", w_hk_exact, [0.75, 0.90, 1.10, 1.30, 1.50, 1.80, 2.00]),
    ("LogCosine", w_logcos, [0.30, 0.40, 0.55, 0.70, 0.90, 1.10]),
]:
    print(f"\n--- Action: {name} ---")
    for b in betas:
        guard()
        c_avg = cos_avg_su2(w_fn, b)
        g5_anti = gap_1p_2T(w_fn, b, 5, "anti")
        g5_alig = gap_1p_2T(w_fn, b, 5, "aligned")
        g5 = min(g5_anti, g5_alig)
        g4_anti = gap_1p_2T(w_fn, b, 4, "anti")
        g4_alig = gap_1p_2T(w_fn, b, 4, "aligned")
        g4 = min(g4_anti, g4_alig)
        g0 = gap_1p_2T(w_fn, b, 0, "zero")
        print(f"  b={b:5.2f} (<cos>={c_avg:.4f}) | g1P(m=5)={g5:.4f} [6g-5={6*g5-5:+.4f}] | "
              f"g1P(m=4)={g4:.4f} (anti={g4_anti:.4f}, alig={g4_alig:.4f}) [3g4-2={3*g4-2:+.4f}, 2g4-1={2*g4-1:+.4f}] | g(m=0)={g0:.4f}")

print("\nDONE in %.2fs!" % (time.time() - t0))
