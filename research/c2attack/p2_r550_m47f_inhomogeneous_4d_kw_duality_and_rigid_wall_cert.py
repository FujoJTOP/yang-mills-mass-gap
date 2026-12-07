import math
import time
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 30_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2f GB" % (peak_bytes / 1e9))

print("=== R550 M4-7f: EXACT INHOMOGENEOUS KRAMERS-WANNIER DUALITY + WILSON<->DISORDER + VOL I HK RIGID-WALL ===")
violations = 0
rng = np.random.default_rng(55001)

# ---------------------------------------------------------------------------
# PART 1: Exact Inhomogeneous Kramers-Wannier Duality Verification!
#   General exact chain-complex duality:
#   Primal: (E, P, bdry), Z_primal(K) = sum_{sigma : E -> {+-1}} exp(sum_p K_p sigma_{bdry p})
#           = 2^{|E|} (prod cosh K_p) sum_{S : d2 S = 0} prod_{p in S} tanh K_p.
#   Dual:   (V*, P, cobdry*), where d* : (V* -> Bool) -> Finset P maps dual spin tau to
#           S(tau) = {p in P : tau_{cobdry* p} = -1}, with im(d*) = {S : d2 S = 0} and constant fiber size |ker d*|!
#           Then with K_p^* = -(1/2) ln(tanh K_p) > 0 (so exp(-2 K_p^*) = tanh K_p):
#           Z_dual(K^*) = sum_tau exp(sum_p K_p^* tau_{cobdry* p})
#                       = (prod exp(K_p^*)) * |ker d*| * sum_{S : d2 S = 0} prod_{p in S} tanh K_p!
#           Hence EXACTLY:
#             Z_primal(K) = (2^{|E|} / |ker d*|) * (prod cosh K_p / exp(K_p^*)) * Z_dual(K^*)
#           AND for ANY Wilson loop A = d2(S_A) (spanning surface S_A subset P):
#             <sigma_A>_K = Z_dual^{tw(S_A)}(K^*) / Z_dual(K^*) = exp(-F_tw^{dual}(S_A; K^*))!
#           where Z_dual^{tw(S_A)}(K^*) flips K_p^* -> -K_p^* on p in S_A!
# ---------------------------------------------------------------------------
print("\n[PART 1] Exact Inhomogeneous Kramers-Wannier Duality & Wilson <-> 't Hooft Disorder Identity:")

# (1a) Single 3D cube (|E|=12, |P|=6):
# Dual has 2 vertices (inside & outside of cube, V* = {0, 1}), connected by all 6 dual bonds p=0..5!
# Wait: for tau : {0, 1} -> {+-1}, tau_{cobdry* p} = tau_0 * tau_1 (same for all 6 faces):
#   - tau_0 == tau_1 (2 configs): S(tau) = empty (0 faces)
#   - tau_0 != tau_1 (2 configs): S(tau) = all 6 faces (cube!)
#   => |ker d*| = 2, im(d*) = {empty, full cube} = EXACTLY {S : d2 S = 0}!!
# Check on 500 random inhomogeneous couplings K in [0.05, 1.5]^6:
verts = [(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1)]
v_idx = {v: i for i, v in enumerate(verts)}
edges_cube, e_idx = [], {}
for x in (0, 1):
    for y in (0, 1):
        for z in (0, 1):
            for dx, dy, dz in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]:
                if x + dx <= 1 and y + dy <= 1 and z + dz <= 1:
                    u, v = v_idx[(x, y, z)], v_idx[(x + dx, y + dy, z + dz)]
                    e_idx[(u, v)] = len(edges_cube)
                    edges_cube.append((u, v))
def e_id(a, b):
    u, v = v_idx[a], v_idx[b]
    return e_idx[(min(u, v), max(u, v))]
faces_cube = [
    [e_id((0,0,0),(1,0,0)), e_id((1,0,0),(1,1,0)), e_id((0,1,0),(1,1,0)), e_id((0,0,0),(0,1,0))],
    [e_id((0,0,1),(1,0,1)), e_id((1,0,1),(1,1,1)), e_id((0,1,1),(1,1,1)), e_id((0,0,1),(0,1,1))],
    [e_id((0,0,0),(1,0,0)), e_id((1,0,0),(1,0,1)), e_id((0,0,1),(1,0,1)), e_id((0,0,0),(0,0,1))],
    [e_id((0,1,0),(1,1,0)), e_id((1,1,0),(1,1,1)), e_id((0,1,1),(1,1,1)), e_id((0,1,0),(0,1,1))],
    [e_id((0,0,0),(0,1,0)), e_id((0,1,0),(0,1,1)), e_id((0,0,1),(0,1,1)), e_id((0,0,0),(0,0,1))],
    [e_id((1,0,0),(1,1,0)), e_id((1,1,0),(1,1,1)), e_id((1,0,1),(1,1,1)), e_id((1,0,0),(1,0,1))],
]
M_cube = np.zeros((6, 12), dtype=np.int64)
for p, f in enumerate(faces_cube):
    for e in f:
        M_cube[p, e] = 1
bits12 = ((np.arange(4096)[:, None] >> np.arange(12)[None, :]) & 1)
sp_cube = 1.0 - 2.0 * ((bits12 @ M_cube.T) % 2)  # (4096, 6)

# Dual 2-vertex system (4 states): cobdry* p = {0, 1} for all p = 0..5
tau2 = np.array([[1, 1], [1, -1], [-1, 1], [-1, -1]], dtype=np.float64)
dual_bonds_1 = (tau2[:, 0:1] * tau2[:, 1:2]) * np.ones((1, 6))  # (4, 6)

max_err_Z_1a = 0.0
max_err_W_1a = 0.0
for trial in range(500):
    guard()
    K = rng.uniform(0.05, 1.5, size=6)
    K_star = -0.5 * np.log(np.tanh(K))
    w_p = np.exp(sp_cube @ K)
    Z_p = float(np.sum(w_p))
    # Dual Z:
    Z_d = float(np.sum(np.exp(dual_bonds_1 @ K_star)))
    Z_p_from_d = (2.0 ** 12 / 2.0) * float(np.prod(np.cosh(K) / np.exp(K_star))) * Z_d
    max_err_Z_1a = max(max_err_Z_1a, abs(Z_p - Z_p_from_d) / Z_p)
    # Test Wilson loops spanning S_A = {0} (1 face) and S_A = {0, 2} (2 faces):
    for S_A in ([0], [0, 2], [0, 2, 4]):
        obs_A = np.prod(sp_cube[:, S_A], axis=1)
        ev_p = float(np.sum(obs_A * w_p) / Z_p)
        K_star_tw = K_star.copy()
        K_star_tw[S_A] = -K_star_tw[S_A]
        Z_d_tw = float(np.sum(np.exp(dual_bonds_1 @ K_star_tw)))
        ev_d = Z_d_tw / Z_d
        max_err_W_1a = max(max_err_W_1a, abs(ev_p - ev_d))

print("  (1a) 500 random inhomogeneous 3D cubes (|E|=12, |P|=6, |ker d*|=2):")
print("       Z_primal <-> Z_dual rel_err = %.3e | <W_A> <-> Z_dual^tw / Z_dual err = %.3e" %
      (max_err_Z_1a, max_err_W_1a))
if max_err_Z_1a > 1e-13 or max_err_W_1a > 1e-13:
    violations += 1

# (1b) 2-cube lattice (|E|=20, |P|=11):
# Dual has 3 vertices: v0 = outside, v1 = inside cube1, v2 = inside cube2 (8 dual spin configs, |ker d*|=2)!
# Face 0..4: boundary of cube1 with outside -> dual bond (v0, v1)  [5 faces]
# Face 5:    shared face between cube1 & cube2 -> dual bond (v1, v2) [1 face]
# Face 6..10: boundary of cube2 with outside -> dual bond (v0, v2) [5 faces]
bits3 = ((np.arange(8)[:, None] >> np.arange(3)[None, :]) & 1)
tau3 = 1.0 - 2.0 * bits3  # (8, 3)
dual_bonds_2 = np.zeros((8, 11), dtype=np.float64)
for p in range(5):
    dual_bonds_2[:, p] = tau3[:, 0] * tau3[:, 1]
dual_bonds_2[:, 5] = tau3[:, 1] * tau3[:, 2]
for p in range(6, 11):
    dual_bonds_2[:, p] = tau3[:, 0] * tau3[:, 2]

# Primal 2-cube: 11 plaquettes with 2 constraints (prod 0..5 = 1, prod 5..10 = 1) -> 9 free bits (512 states, deg = 2^{20}/512 = 2^11)!
bits9 = ((np.arange(512)[:, None] >> np.arange(9)[None, :]) & 1)
s9 = 1.0 - 2.0 * bits9
# Free plaquettes: 0..4 (cube1 outer), 5 (shared), 6..9 (cube2 outer); constrained: face 4? No:
# Let free = faces 0,1,2,3 (4 of cube1), 5 (shared), 6,7,8,9 (4 of cube2);
# then face 4 = prod(0..3, 5), face 10 = prod(5, 6..9)!
sp2 = np.zeros((512, 11), dtype=np.float64)
sp2[:, 0:4] = s9[:, 0:4]
sp2[:, 5] = s9[:, 4]
sp2[:, 4] = np.prod(s9[:, 0:5], axis=1)
sp2[:, 6:10] = s9[:, 5:9]
sp2[:, 10] = s9[:, 4] * np.prod(s9[:, 5:9], axis=1)

max_err_Z_1b = 0.0
max_err_W_1b = 0.0
max_mono_dual_viol = 0.0
for trial in range(300):
    guard()
    K = rng.uniform(0.05, 1.3, size=11)
    K_star = -0.5 * np.log(np.tanh(K))
    w_p = np.exp(sp2 @ K)
    Z_p = (2.0 ** 11) * float(np.sum(w_p))  # exact 2^{20} spin sum = 2^11 * 512-state sum!
    Z_d = float(np.sum(np.exp(dual_bonds_2 @ K_star)))
    Z_p_from_d = (2.0 ** 20 / 2.0) * float(np.prod(np.cosh(K) / np.exp(K_star))) * Z_d
    max_err_Z_1b = max(max_err_Z_1b, abs(Z_p - Z_p_from_d) / Z_p)
    for S_A in ([0], [5], [0, 6], [0, 5, 6]):
        obs_A = np.prod(sp2[:, S_A], axis=1)
        ev_p = float(np.sum(obs_A * w_p) / np.sum(w_p))
        K_star_tw = K_star.copy()
        K_star_tw[S_A] = -K_star_tw[S_A]
        ev_d = float(np.sum(np.exp(dual_bonds_2 @ K_star_tw)) / Z_d)
        max_err_W_1b = max(max_err_W_1b, abs(ev_p - ev_d))
    # Verify exact dual monotonicity: increasing K_star -> K_star + dK_star (dK_star >= 0) INCREASES F_tw^{dual}!
    K_star_hi = K_star + rng.uniform(0.0, 0.5, size=11)
    S_A = [0, 6]
    Z_d_hi = float(np.sum(np.exp(dual_bonds_2 @ K_star_hi)))
    K_tw_lo = K_star.copy(); K_tw_lo[S_A] = -K_tw_lo[S_A]
    K_tw_hi = K_star_hi.copy(); K_tw_hi[S_A] = -K_tw_hi[S_A]
    F_lo = -math.log(float(np.sum(np.exp(dual_bonds_2 @ K_tw_lo)) / Z_d))
    F_hi = -math.log(float(np.sum(np.exp(dual_bonds_2 @ K_tw_hi)) / Z_d_hi))
    if F_lo - F_hi > max_mono_dual_viol:
        max_mono_dual_viol = F_lo - F_hi

print("  (1b) 300 random inhomogeneous 2-cubes (|E|=20, |P|=11, |V*|=3, |ker d*|=2):")
print("       Z_primal <-> Z_dual rel_err = %.3e | <W_A> <-> Z_dual^tw/Z_dual err = %.3e | dual F_tw mono viol = %+.3e" %
      (max_err_Z_1b, max_err_W_1b, max_mono_dual_viol))
if max_err_Z_1b > 1e-13 or max_err_W_1b > 1e-13 or max_mono_dual_viol > 1e-13:
    violations += 1

# ---------------------------------------------------------------------------
# PART 2: Vol I Unified Heat-Kernel Rigid-Wall Statistics under K_beta^+
#         K_P^*(theta) = -(1/2) ln |r_beta(theta)| -> +inf as theta -> pi/2!
# ---------------------------------------------------------------------------
print("\n[PART 2] Vol I HK dual rigid-wall statistics K_P^*(theta) = -(1/2) ln |r_beta(theta)| under K_beta^+:")
J_c = 0.5 * math.log(1.0 + math.sqrt(2.0))
th = np.linspace(1e-6, math.pi / 2 - 1e-6, 5000)
dth = th[1] - th[0]
sin_th = np.sin(th)
print("  beta   | P(K* > J_c) | P(K* > 2 J_c) | E_{K+}[|r_beta|] | E_{K+}[K*] | E_{K+}[K*] / J_c")
for beta in [0.6678, 0.7218, 0.8000, 0.8595, 1.0085, 1.1300, 1.5000, 2.0000]:
    guard()
    kp = np.ones_like(th)
    km = np.zeros_like(th)
    for d in range(2, 22):
        ud = math.exp(-(d * d - 1.0) / (2.0 * beta))
        if ud < 1e-16:
            break
        chi = np.sin(d * th) / sin_th
        if d % 2 == 1:
            kp += d * ud * chi
        else:
            km += d * ud * chi
    r = np.clip(np.abs(km / kp), 1e-15, 1.0 - 1e-15)
    w = (4.0 / math.pi) * (sin_th ** 2) * kp * dth
    w /= np.sum(w)
    Ks = -0.5 * np.log(r)
    p1 = float(np.sum(w[Ks > J_c]))
    p2 = float(np.sum(w[Ks > 2.0 * J_c]))
    er = float(np.sum(w * r))
    eks = float(np.sum(w * Ks))
    print("  %.4f | %.6f    | %.6f      | %.6f         | %.6f   | %.4f" %
          (beta, p1, p2, er, eks, eks / J_c))

print("\nSUMMARY: VIOLATIONS=%d, ELAPSED=%.2fs" % (violations, time.time() - t0))
if violations > 0:
    raise SystemExit(1)
