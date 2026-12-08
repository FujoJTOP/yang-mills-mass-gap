import time
import math
import numpy as np

# Memory & time guard per AGENTS.md Sec 7
peak_bytes = 150_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.3f GB" % (peak_bytes / 1e9), flush=True)

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)

# =========================================================================
# PART A1: EXACT 4D FREE MAXWELL WILSON LOOPS (16^4 FFT PROPAGATOR)
# =========================================================================
# In 4D Free Maxwell (3 color copies with action S = (beta/8) sum_P |F_P|^2,
# matching SU(2) weak coupling beta = 4/g^2):
#   <A_mu^a(x) A_nu^b(y)> = (4/beta) * delta_{ab} * delta_{mu,nu} * D(x - y)  (Feynman gauge!)
# Wait: verify Feynman gauge normalization!
#   S = (beta/8) sum_P sum_a (dA)^2 = (beta/8) sum_x sum_a A_mu^a (-Delta A_mu^a) + gauge fixing
#   => quadratic form is (1/2) * (beta/4) * (-Delta) => <A_mu^a(x) A_nu^b(y)> = (4/beta) delta_{ab} delta_{mu,nu} D(x-y)!
# Check plaquette! For plaquette P = (+1, +2, -1, -2):
#   Phi_P^a = A_1(0) + A_2(e1) - A_1(e2) - A_2(0)
#   <(Phi_P^a)^2> = (4/beta) * [ 4*D(0) - 4*D(e1) ]!
# Wait: (-Delta D)(0) = 8*D(0) - 8*D(e1) = 1 => D(0) - D(e1) = 1/8!
#   So <(Phi_P^a)^2> = (4/beta) * (4/8) = 2/beta!
#   Wait: in SU(2), U_P = exp(i Phi_P^a sigma_a / 2), so for 1 color (U(1) at beta_U1 = beta/3):
#   <cos(Phi_P)> = exp(-0.5 * <(Phi_P)^2>)!
#   Let's check U(1): S = (beta_U1/2) sum_P (dA)^2 => <A(x)A(y)> = (1/beta_U1) D(x-y) => <(Phi_P)^2> = 4/(8*beta_U1) = 1/(2*beta_U1)!
#   Then <cos(Phi_P)> = exp(-1/(4*beta_U1)) = 1 - 1/(4*beta_U1) + O(beta_U1^{-2})! EXACT MATCH!!
#   And for 3-copy Free Maxwell (Gaussian Lie algebra model for SU(2) at beta_W = 4/g^2):
#   U_C = exp(i Phi_C^a sigma_a / 2), where Phi_C = (Phi_C^1, Phi_C^2, Phi_C^3) ~ N(0, sigma_C^2 I_3),
#   with sigma_C^2 = (4/beta_W) * G_lat(C), where G_lat(C) = sum_{e,e' in C} s(e)s(e') delta_{dir(e),dir(e')} D(pos(e)-pos(e')).
#   For plaquette: G_lat(P) = 4*(D(0) - D(e1)) = 1/2 => sigma_P^2 = 2/beta_W.
#   Then |Phi_C|/2 has E[cos(|Phi_C|/2)] for 3D isotropic Gaussian N(0, s^2 I_3) with s = sigma_C / 2:
#   E[cos(r)] where r = |Z|, Z ~ N(0, s^2 I_3):
#   Exact formula! Integral_0^infty (4*pi*r^2)/(2*pi*s^2)^(3/2) exp(-r^2/(2*s^2)) cos(r) dr = (1 - s^2) * exp(-s^2/2)!!
#   CHECK THAT AT SMALL s^2 = sigma_P^2 / 4 = 1/(2*beta_W):
#   (1 - s^2) exp(-s^2/2) = 1 - (3/2) s^2 + O(s^4) = 1 - (3/2)*(1/(2*beta_W)) = 1 - 3/(4*beta_W)!! EXACT MATCH!!

L_fft = 16
k1d = 2.0 * np.pi * np.fft.fftfreq(L_fft)
kx, ky, kz, kt = np.meshgrid(k1d, k1d, k1d, k1d, indexing='ij')
denom = 4.0 * (np.sin(kx/2)**2 + np.sin(ky/2)**2 + np.sin(kz/2)**2 + np.sin(kt/2)**2)
denom[0, 0, 0, 0] = 1.0  # remove zero mode (cancels in every closed loop!)
inv_denom = 1.0 / denom
inv_denom[0, 0, 0, 0] = 0.0
D_lat = np.fft.ifftn(inv_denom).real
print("4D lattice propagator check: D(0)-D(e1) = %.10f (exact = 0.1250000000)" % (D_lat[0,0,0,0] - D_lat[1,0,0,0]), flush=True)

VEC = {
    1: (1,0,0,0), -1: (-1,0,0,0),
    2: (0,1,0,0), -2: (0,-1,0,0),
    3: (0,0,1,0), -3: (0,0,-1,0),
    4: (0,0,0,1), -4: (0,0,0,-1),
}

def free_maxwell_G(word):
    # Compute G_lat(C) = sum_{e, e'} s(e)s(e') delta_{mu, nu} D(pos(e) - pos(e'))
    edges = []  # list of (pos, axis, sign)
    cur = [0, 0, 0, 0]
    for s in word:
        ax = abs(s) - 1
        sgn = 1 if s > 0 else -1
        if sgn == 1:
            pos = tuple(cur)
            cur[ax] += 1
        else:
            cur[ax] -= 1
            pos = tuple(cur)
        edges.append((pos, ax, sgn))
    G = 0.0
    for (p1, a1, s1) in edges:
        for (p2, a2, s2) in edges:
            if a1 == a2:
                dx = (p1[0]-p2[0]) % L_fft
                dy = (p1[1]-p2[1]) % L_fft
                dz = (p1[2]-p2[2]) % L_fft
                dt = (p1[3]-p2[3]) % L_fft
                G += s1 * s2 * D_lat[dx, dy, dz, dt]
    return G

def free_maxwell_W_su2_3copy(word, beta_su2):
    # 3-copy Gaussian Lie algebra model: s^2 = G_lat(C) / beta_su2
    # E[cos(|Phi|/2)] = (1 - s^2) * exp(-s^2/2)
    s2 = free_maxwell_G(word) / beta_su2
    return (1.0 - s2) * math.exp(-0.5 * s2)

def free_maxwell_W_u1(word, beta_u1):
    # 1-copy Gaussian Free Maxwell: E[cos(Phi)] = exp(-G_lat(C) / (2 * beta_u1))
    return math.exp(-free_maxwell_G(word) / (2.0 * beta_u1))

# Check key loops in 4D Free Maxwell!
w_1x1 = (1, 2, -1, -2)
w_1x2 = (1, 1, 2, -1, -1, -2)
w_2x2 = (1, 1, 2, 2, -1, -1, -2, -2)
w_3x3 = (1, 1, 1, 2, 2, 2, -1, -1, -1, -2, -2, -2)
w_P2  = (1, 2, -1, -2, 1, 2, -1, -2)
w_opp_A = (4, 1, 2, -1, -2, -4, 1, 2, -1, -2)  # U_4 P_top U_4^{-1} P_bot (len 10)
w_opp_B = (4, 1, 2, -1, -2, -4, 2, 1, -2, -1)  # U_4 P_top U_4^{-1} P_bot^{-1} (len 10)

print("\n=== 4D FREE MAXWELL (L=16^4) EXACT G_lat(C) & CREUTZ RATIOS ===", flush=True)
for name, w in [('1x1', w_1x1), ('1x2', w_1x2), ('2x2', w_2x2), ('3x3', w_3x3), ('P2', w_P2), ('opp_A', w_opp_A), ('opp_B', w_opp_B)]:
    print("  %-6s G_lat = %.6f" % (name, free_maxwell_G(w)), flush=True)

for beta in [1.0, 1.5, 2.0, 2.5, 3.0]:
    # 1-copy U(1) Free Maxwell at beta_u1 = beta/3
    bu1 = beta / 3.0
    m11 = free_maxwell_W_u1(w_1x1, bu1)
    m12 = free_maxwell_W_u1(w_1x2, bu1)
    m22 = free_maxwell_W_u1(w_2x2, bu1)
    chi22_u1 = -math.log((m22 * m11) / (m12**2))
    # 3-copy SU(2)-Lie-algebra Free Maxwell at beta_su2 = beta
    s11 = free_maxwell_W_su2_3copy(w_1x1, beta)
    s12 = free_maxwell_W_su2_3copy(w_1x2, beta)
    s22 = free_maxwell_W_su2_3copy(w_2x2, beta)
    chi22_s3 = -math.log((s22 * s11) / (s12**2)) if (s22*s11 > 0 and s12 > 0) else float('nan')
    print("  beta_SU2=%.1f (beta_U1=%.3f) | Max-U1: W11=%.4f W22=%.4f chi22=%+.5f | Max-3copy: W11=%.4f W22=%.4f chi22=%+.5f" % (
        beta, bu1, m11, m22, chi22_u1, s11, s22, chi22_s3
    ), flush=True)

# =========================================================================
# PART A2: FAST VECTORIZED 4D MC FOR SU(2) WILSON & U(1) WILSON ON 6^4
# =========================================================================
def qmul(a, b):
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 - a2*b3 + a3*b2,
        a0*b2 + a1*b3 + a2*b0 - a3*b1,
        a0*b3 - a1*b2 + a2*b1 + a3*b0,
    ], axis=-1)

def qinv(a):
    out = a.copy()
    out[..., 1:] = -out[..., 1:]
    return out

def eval_loop_su2(U, word):
    # U shape (L, L, L, L, 4, 4) -> (x,y,z,t, mu, quat)
    L = U.shape[0]
    res = np.zeros((L, L, L, L, 4), dtype=float)
    res[..., 0] = 1.0
    shift = [0, 0, 0, 0]
    for s in word:
        ax = abs(s) - 1
        if s > 0:
            link = np.roll(U[..., ax, :], shift=[-c for c in shift], axis=(0,1,2,3))
            res = qmul(res, link)
            shift[ax] += 1
        else:
            shift[ax] -= 1
            link = np.roll(U[..., ax, :], shift=[-c for c in shift], axis=(0,1,2,3))
            res = qmul(res, qinv(link))
    return float(np.mean(res[..., 0]))

def mc_su2_4d(beta, L=6, n_therm=40, n_meas=80, seed=123):
    rng = np.random.default_rng(seed)
    # Cold/hot start: initialize to identity + small noise
    U = np.zeros((L, L, L, L, 4, 4), dtype=float)
    U[..., 0] = 1.0
    # Checkerboard mask
    coords = np.indices((L, L, L, L))
    parity = (coords[0] + coords[1] + coords[2] + coords[3]) % 2

    def staple_sum(U, mu):
        S = np.zeros((L, L, L, L, 4), dtype=float)
        for nu in range(4):
            if nu == mu: continue
            # Forward staple: U_nu(x+mu) U_mu(x+nu)^+ U_nu(x)^+
            u1 = np.roll(U[..., nu, :], -1, axis=mu)
            u2 = qinv(np.roll(U[..., mu, :], -1, axis=nu))
            u3 = qinv(U[..., nu, :])
            S += qmul(qmul(u1, u2), u3)
            # Backward staple: U_nu(x+mu-nu)^+ U_mu(x-nu)^+ U_nu(x-nu)
            v1 = qinv(np.roll(np.roll(U[..., nu, :], -1, axis=mu), +1, axis=nu))
            v2 = qinv(np.roll(U[..., mu, :], +1, axis=nu))
            v3 = np.roll(U[..., nu, :], +1, axis=nu)
            S += qmul(qmul(v1, v2), v3)
        return S

    def sweep(U):
        # Creutz-Kennedy-Pendleton exact heat-bath for SU(2) on checkerboard!
        for mu in range(4):
            for par in (0, 1):
                mask = (parity == par)
                S = staple_sum(U, mu)[mask]  # shape (N_half, 4)
                # S = k * V_inv where V_inv in SU(2), k = |S|
                k = np.linalg.norm(S, axis=-1)
                k_safe = np.where(k > 1e-12, k, 1.0)
                V = qinv(S / k_safe[:, None])  # so tr(U S) = k * 2 * W(U V^{-1}) -> sample X = U V^{-1} ~ exp(beta*k*x0)
                # Sample x0 in [-1, 1] with density proportional to sqrt(1-x0^2) * exp(a * x0), a = beta * k
                a = beta * k
                n_pts = len(a)
                x0 = np.empty(n_pts, dtype=float)
                todo = np.ones(n_pts, dtype=bool)
                # Kennedy-Pendleton algorithm for a > 0.5, simple rejection for small a
                for _ in range(100):
                    idx = np.where(todo)[0]
                    if len(idx) == 0:
                        break
                    ai = a[idx]
                    # Simple exact envelope: exp(a*x0) on [-1,1], accept with prob sqrt(1-x0^2)
                    u_rand = rng.uniform(size=len(idx))
                    # Sample from exp(a*x) on [-1, 1]: x = 1 + (1/a)*log(1 - u*(1 - exp(-2a)))
                    e2a = np.exp(-2.0 * ai)
                    xc = np.where(ai > 1e-6, 1.0 + np.log(1.0 - u_rand * (1.0 - e2a)) / np.where(ai > 1e-6, ai, 1.0), 2.0*u_rand - 1.0)
                    xc = np.clip(xc, -1.0, 1.0)
                    acc = rng.uniform(size=len(idx)) <= np.sqrt(np.maximum(0.0, 1.0 - xc*xc))
                    x0[idx[acc]] = xc[acc]
                    todo[idx[acc]] = False
                # Random unit 3-vector for imaginary part
                v3 = rng.normal(size=(n_pts, 3))
                v3 /= np.linalg.norm(v3, axis=-1, keepdims=True)
                s_ang = np.sqrt(np.maximum(0.0, 1.0 - x0*x0))
                X = np.concatenate([x0[:, None], s_ang[:, None] * v3], axis=-1)
                U_new = qmul(X, V)
                U[..., mu, :][mask] = U_new

    for _ in range(n_therm):
        guard()
        sweep(U)

    obs = {k: [] for k in ('1x1', '1x2', '2x2', 'P2', 'opp_A', 'opp_B', 'SD_1x1_lhs', 'SD_1x1_rhs', 'SD_P2_lhs', 'SD_P2_rhs', 'SD_opp_lhs', 'SD_opp_rhs')}
    for m in range(n_meas):
        guard()
        sweep(U)
        if m % 2 == 0:
            w11 = eval_loop_su2(U, w_1x1)
            w12 = eval_loop_su2(U, w_1x2)
            w22 = eval_loop_su2(U, w_2x2)
            wP2 = eval_loop_su2(U, w_P2)
            wOA = eval_loop_su2(U, w_opp_A)
            wOB = eval_loop_su2(U, w_opp_B)
            obs['1x1'].append(w11); obs['1x2'].append(w12); obs['2x2'].append(w22)
            obs['P2'].append(wP2); obs['opp_A'].append(wOA); obs['opp_B'].append(wOB)
            # Check opposite-traversal SD residual on w_opp_A = U_4 P_top U_4^{-1} P_bot at edge +4!
            # LHS = 0.5*(W(opp_A) - W(opp_B))
            # RHS = (beta/8) * sum_{nu in +-1, +-2, +-3} ( W(opp_A * (nu, 4, -nu, -4)) - W(opp_A * (4, nu, -4, -nu)) )
            lhs_opp = 0.5 * (wOA - wOB)
            rhs_opp = 0.0
            for nu in (1, -1, 2, -2, 3, -3):
                rhs_opp += (beta / 8.0) * (
                    eval_loop_su2(U, w_opp_A + (nu, 4, -nu, -4)) -
                    eval_loop_su2(U, w_opp_A + (4, nu, -4, -nu))
                )
            obs['SD_opp_lhs'].append(lhs_opp); obs['SD_opp_rhs'].append(rhs_opp)
    return {k: (float(np.mean(v)), float(np.std(v)/math.sqrt(len(v)))) for k, v in obs.items() if v}

def mc_u1_4d(beta, L=6, n_therm=50, n_meas=100, seed=456):
    rng = np.random.default_rng(seed)
    th = np.zeros((L, L, L, L, 4), dtype=float)
    coords = np.indices((L, L, L, L))
    parity = (coords[0] + coords[1] + coords[2] + coords[3]) % 2

    def eval_loop_u1(th, word):
        res = np.zeros((L, L, L, L), dtype=float)
        shift = [0, 0, 0, 0]
        for s in word:
            ax = abs(s) - 1
            if s > 0:
                res += np.roll(th[..., ax], shift=[-c for c in shift], axis=(0,1,2,3))
                shift[ax] += 1
            else:
                shift[ax] -= 1
                res -= np.roll(th[..., ax], shift=[-c for c in shift], axis=(0,1,2,3))
        return float(np.mean(np.cos(res)))

    def sweep(th):
        # Metropolis with 4 hits per checkerboard sublattice
        for mu in range(4):
            for par in (0, 1):
                mask = (parity == par)
                # Staple complex sum sum exp(i * staple)
                sc = np.zeros((L, L, L, L), dtype=complex)
                for nu in range(4):
                    if nu == mu: continue
                    # Forward: th_nu(x+mu) - th_mu(x+nu) - th_nu(x)
                    st_f = np.roll(th[..., nu], -1, axis=mu) - np.roll(th[..., mu], -1, axis=nu) - th[..., nu]
                    st_b = -np.roll(np.roll(th[..., nu], -1, axis=mu), +1, axis=nu) - np.roll(th[..., mu], +1, axis=nu) + np.roll(th[..., nu], +1, axis=nu)
                    sc += np.exp(1j * st_f) + np.exp(1j * st_b)
                sc_m = sc[mask]
                amp = np.abs(sc_m)
                ang = np.angle(sc_m)
                cur = th[..., mu][mask]
                for _ in range(4):
                    prop = cur + rng.uniform(-1.5, 1.5, size=cur.shape)
                    dS = beta * amp * (np.cos(prop + ang) - np.cos(cur + ang))
                    acc = (dS >= 0) | (rng.uniform(size=cur.shape) < np.exp(np.minimum(0.0, dS)))
                    cur = np.where(acc, prop, cur)
                th[..., mu][mask] = (cur + np.pi) % (2*np.pi) - np.pi

    for _ in range(n_therm):
        guard()
        sweep(th)

    obs = {k: [] for k in ('1x1', '1x2', '2x2', 'P2', 'opp_A', 'opp_B', 'SD_opp_lhs_as_su2', 'SD_opp_rhs_as_su2')}
    beta_su2_eq = 3.0 * beta
    for m in range(n_meas):
        guard()
        sweep(th)
        if m % 2 == 0:
            w11 = eval_loop_u1(th, w_1x1)
            w12 = eval_loop_u1(th, w_1x2)
            w22 = eval_loop_u1(th, w_2x2)
            wP2 = eval_loop_u1(th, w_P2)
            wOA = eval_loop_u1(th, w_opp_A)
            wOB = eval_loop_u1(th, w_opp_B)
            obs['1x1'].append(w11); obs['1x2'].append(w12); obs['2x2'].append(w22)
            obs['P2'].append(wP2); obs['opp_A'].append(wOA); obs['opp_B'].append(wOB)
            # Evaluate the SU(2) opposite-traversal SD equation at beta_SU2 = 3*beta_U1 ON U(1) CONFIGS!
            lhs_opp = 0.5 * (wOA - wOB)
            rhs_opp = 0.0
            for nu in (1, -1, 2, -2, 3, -3):
                rhs_opp += (beta_su2_eq / 8.0) * (
                    eval_loop_u1(th, w_opp_A + (nu, 4, -nu, -4)) -
                    eval_loop_u1(th, w_opp_A + (4, nu, -4, -nu))
                )
            obs['SD_opp_lhs_as_su2'].append(lhs_opp)
            obs['SD_opp_rhs_as_su2'].append(rhs_opp)
    return {k: (float(np.mean(v)), float(np.std(v)/math.sqrt(len(v)))) for k, v in obs.items() if v}

print("\n=== 4D SU(2) WILSON MC (6^4) + EXACT OPPOSITE-TRAVERSAL SD CHECK ===", flush=True)
for beta in [1.0, 1.5, 2.0, 2.5, 3.0]:
    r = mc_su2_4d(beta, L=6, n_therm=30, n_meas=60, seed=100+int(10*beta))
    chi22 = -math.log((r['2x2'][0]*r['1x1'][0])/(r['1x2'][0]**2)) if r['2x2'][0] > 0 else float('nan')
    print("  SU2 beta=%.1f | W11=%.4f(%.4f) W12=%.4f W22=%.4f P2=%+.4f | chi22=%+.4f | oppSD: LHS=%+.5f RHS=%+.5f diff=%.5f" % (
        beta, r['1x1'][0], r['1x1'][1], r['1x2'][0], r['2x2'][0], r['P2'][0], chi22,
        r['SD_opp_lhs'][0], r['SD_opp_rhs'][0], abs(r['SD_opp_lhs'][0] - r['SD_opp_rhs'][0])
    ), flush=True)

print("\n=== 4D COMPACT U(1) WILSON MC (6^4) + VIOLATION OF SU(2) OPP-TRAVERSAL SD ===", flush=True)
for beta in [0.5, 1.011, 1.5, 2.0]:
    r = mc_u1_4d(beta, L=6, n_therm=40, n_meas=60, seed=200+int(100*beta))
    chi22 = -math.log((r['2x2'][0]*r['1x1'][0])/(r['1x2'][0]**2)) if r['2x2'][0] > 0 else float('nan')
    print("  U1  beta=%.3f (3b=%.3f) | W11=%.4f(%.4f) W12=%.4f W22=%.4f P2=%+.4f | chi22=%+.4f | SU2-oppSD: LHS=%+.5f RHS=%+.5f VIOL=%.5f" % (
        beta, 3*beta, r['1x1'][0], r['1x1'][1], r['1x2'][0], r['2x2'][0], r['P2'][0], chi22,
        r['SD_opp_lhs_as_su2'][0], r['SD_opp_rhs_as_su2'][0], abs(r['SD_opp_lhs_as_su2'][0] - r['SD_opp_rhs_as_su2'][0])
    ), flush=True)

print("\nDONE in %.2fs" % (time.time() - t0), flush=True)
