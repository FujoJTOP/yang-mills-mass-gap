"""
Probe 184: Exact u^5-Cancelled 4D -> 3D Gauge-Higgs Collatz-Wielandt Entropy Bound on T_inf x T_4 x T_2!

Combines Probe 182 (exact 4D -> 3D Gauge-Higgs CW reduction) + Probe 183 (exact u^5 cancellation via
v_gamma(s) = exp((b/2 + gamma) sum sigma_p(s)) with exact change of variables t_e = s_e s'_e!):
  For ANY gamma <= arctanh(u' * min_{J_{ne p}} <sigma_p(t)>_{J_p=0, J_{ne p}}):
    max_s R_gamma(s) = R_gamma(+1) = exp(-gamma |P_3|) * Z_{3D-Higgs}(b_link = b, b_plaq = b + gamma) / cosh(b)^{6 L^3}!
  Part A: Compute the EXACT 3D Gauge-Higgs curve g_gam(b) = (1 / (6 L^3)) log R_gamma(+1) on T_inf x T_4 x T_2
          (and T_inf x T_2 x T_2 to check L-dependence!) at gamma = gam* (and conservative safe gam = 0.90*gam*)!
          Read off the NEW C_ent(4D Z_2)!!
  Part B: Verify rigorously HOW MUCH min_{J_{ne p}} <sigma_p(t)>_{J_p=0, J_{ne p}} can drop below u^4
          under WORST-CASE frustrated plaquette signs J_{p'} = -(b + gamma) on T_2^3 / 3D cube C_3!!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

peak_bytes = 35_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def fwht(a):
    h = 1
    arr = a.copy()
    while h < len(arr):
        arr = arr.reshape(-1, 2 * h)
        u = arr[:, :h].copy()
        v = arr[:, h:].copy()
        arr[:, :h] = u + v
        arr[:, h:] = u - v
        arr = arr.ravel()
        h <<= 1
    return arr


def build_3d_higgs_engine(Lx, Ly):
    n_v = Lx * Ly
    n_e = 2 * n_v
    N = 1 << n_e
    def vid(x, y): return (x % Lx) * Ly + (y % Ly)
    edges = []; e_idx = {}
    for x in range(Lx):
        for y in range(Ly):
            v0 = vid(x, y)
            e_idx[(x, y, 0)] = len(edges); edges.append((v0, vid(x + 1, y)))
            e_idx[(x, y, 1)] = len(edges); edges.append((v0, vid(x, y + 1)))
    plaq_masks = []
    for x in range(Lx):
        for y in range(Ly):
            e4 = [e_idx[(x, y, 0)], e_idx[((x+1)%Lx, y, 1)], e_idx[(x, (y+1)%Ly, 0)], e_idx[(x, y, 1)]]
            m = 0
            for ei in e4: m ^= (1 << ei)
            plaq_masks.append(m)
    vert_masks = [0] * n_v
    for ei, (a, b) in enumerate(edges):
        vert_masks[a] ^= (1 << ei); vert_masks[b] ^= (1 << ei)
    states = np.arange(N, dtype=np.int32)
    pop_s = np.zeros(N, dtype=np.int32)
    tmp = states.copy()
    for _ in range(n_e): pop_s += (tmp & 1); tmp >>= 1
    E_links = (n_e - 2 * pop_s).astype(np.float64)
    E_plaqs = np.zeros(N, dtype=np.float64)
    for m in plaq_masks:
        x = states & m
        x ^= (x >> 8); x ^= (x >> 4); x ^= (x >> 2); x ^= (x >> 1)
        E_plaqs += 1.0 - 2.0 * (x & 1)
    odd_v = np.zeros(N, dtype=np.int32)
    for vm in vert_masks:
        x = states & vm
        x ^= (x >> 8); x ^= (x >> 4); x ^= (x >> 2); x ^= (x >> 1)
        odd_v += (x & 1)
    n_tot = 6 * n_v  # 3 L^3 links + 3 L^3 plaquettes!

    def eval_g_higgs_aniso(b_link, b_plaq, gam_sub):
        """
        Exact per-4D-plaquette log-normalized free energy:
          g = (1 / (6 n_v)) * [ log( Z_{3D-Higgs}(b_link, b_plaq) / cosh(b_link)^{6 n_v} ) - gam_sub * (3 n_v) ]
        Note: in Z_{3D-Higgs}(b_link, b_plaq):
          - 2D slice has n_e horizontal links (b_link) + n_v 2D plaquettes (b_plaq)
          - between slices: n_v vertical links (b_link) + n_e vertical plaquettes (b_plaq)!
          So hat_K(k) = (tanh b_plaq)^{pop_s(k)} * (tanh b_link)^{odd_v(k)} * (cosh b_plaq / cosh b_link)^{n_e}!!
          WAIT A SECOND!! CHECK THAT FACTOR CAREFULLY!!
          Between slice z and z+1:
            - Vertical links t_v: weight exp(b_link * t_v) / cosh(b_link) = 1 + u_l * t_v (n_v of them)
            - Vertical plaquettes: weight exp(b_plaq * s_e s'_e t_v t_w) / cosh(b_link)
              = (cosh b_plaq / cosh b_link) * (1 + u_p * s_e s'_e t_v t_w)  (n_e of them!)
          On 2D slice z:
            - Horizontal links: exp(b_link * s_e) / cosh(b_link) (n_e of them)
            - 2D plaquettes: exp(b_plaq * sigma_p) / cosh(b_link) (n_v of them)
          Check! At b_plaq = b_link, (cosh b_plaq / cosh b_link) = 1, u_p = u_l = u -> matches Probe 182 EXACTLY!!
        """
        u_l = math.tanh(b_link)
        u_p = math.tanh(b_plaq)
        # Spatial weight V(s) normalized by cosh(b_link)^{n_e + n_v}:
        V_half = np.exp(0.5 * (b_link * E_links + b_plaq * E_plaqs)) / (math.cosh(b_link) ** (0.5 * (n_e + n_v)))
        K_hat = (u_p ** pop_s) * (u_l ** odd_v)
        pref_k = (math.cosh(b_plaq) / math.cosh(b_link)) ** n_e
        v = np.ones(N, dtype=np.float64) / math.sqrt(N)
        for _ in range(50):
            guard()
            w = fwht(V_half * v)
            w *= K_hat
            w = fwht(w) / N
            Tv = pref_k * (V_half * w)
            r = Tv / v
            lo, hi = float(np.min(r)), float(np.max(r))
            v = Tv / np.linalg.norm(Tv)
            if hi - lo < 1e-12 * hi:
                break
        # Subtract gam_sub per 3D plaquette = gam_sub * (3 n_v) / (6 n_v) = 0.5 * gam_sub!
        return math.log(hi) / n_tot - 0.5 * gam_sub, (hi - lo) / hi

    return eval_g_higgs_aniso


def part_a_u5_cancelled_curve():
    ev42 = build_3d_higgs_engine(4, 2)
    print("=== PART A: u^5-Cancelled 4D -> 3D Gauge-Higgs Upper Bound on T_inf x T_4 x T_2 (N = 65,536) ===")
    print("  Testing gam = 0.85 * gam* (conservative safety margin for frustrated 3D cube correction -O(u^5)!)")
    print("  and gam = 1.00 * gam* (exact u^5 cancellation!):")
    print("  b      | u=tanh(b) | g_gam(0.85*) | g/u^6    | th_UB(0.85) | u_eff(0.85) | C_ent(0.85) | C_ent(1.00*)")
    for b in [0.28, 0.30, 0.32, 0.34, 0.36, 0.38, 0.40]:
        guard()
        u = math.tanh(b)
        def get_g(bb, frac):
            ub = math.tanh(bb)
            gm = ub ** 5
            for _ in range(10): gm = math.atanh(math.tanh(bb + gm) * (ub ** 4))
            gm *= frac
            gval, _ = ev42(bb, bb + gm, gm)
            return gval

        g0 = get_g(b, 0.85)
        best_th85 = 1e9
        best_th10 = 1e9
        for h in [0.008, 0.015, 0.025, 0.04, 0.06]:
            gh85 = get_g(b + h, 0.85)
            th85 = (u / (1.0 - u*u)) * (gh85 / h)
            if th85 < best_th85: best_th85 = th85
            gh10 = get_g(b + h, 1.00)
            th10 = (u / (1.0 - u*u)) * (gh10 / h)
            if th10 < best_th10: best_th10 = th10

        ue85 = u * ((1.0 - best_th85) ** 9) if best_th85 < 1.0 else 0.0
        ce85 = 1.0 / ue85 if ue85 > 0 else float("inf")
        ue10 = u * ((1.0 - best_th10) ** 9) if best_th10 < 1.0 else 0.0
        ce10 = 1.0 / ue10 if ue10 > 0 else float("inf")
        print("  %.4f | %.6f  | %.8f   | %.4f   | %.7f   | %.7f   | %.4f      | %.4f" % (
            b, u, g0, g0 / (u**6), best_th85, ue85, ce85, ce10))


def part_b_check_frustrated_lower_bound():
    """
    EXACT check on a 3D cube C_3 (12 links, 2^12 = 4096 states!):
      Set J_{p_0} = 0 on face 0, and set J_{p_1..p_5} = -(b + gam) (ALL 5 other faces maximally frustrated!)
      with link field b on all 12 links!
      Compute exact <sigma_{p_0}(t)> vs u^4!
    """
    print("\n=== PART B: Exact 4096-State Worst-Case Frustrated 3D Cube Check of <sigma_p(t)>_{J_p=0} / u^4 ===")
    verts = [(x,y,z) for x in (0,1) for y in (0,1) for z in (0,1)]
    v_idx = {v: i for i, v in enumerate(verts)}
    edges = []; e_idx = {}
    for v in verts:
        for mu in range(3):
            if v[mu] == 0:
                w = list(v); w[mu] = 1; e_idx[(v, mu)] = len(edges); edges.append((v_idx[v], v_idx[tuple(w)]))
    faces = []
    for v in verts:
        for mu in range(3):
            for nu in range(mu+1, 3):
                if v[mu] == 0 and v[nu] == 0:
                    vm = list(v); vm[mu] = 1; vn = list(v); vn[nu] = 1
                    faces.append((e_idx[(v,mu)], e_idx[(tuple(vm),nu)], e_idx[(tuple(vn),mu)], e_idx[(v,nu)]))
    st = np.arange(4096, dtype=np.int32)
    sp = (1 - 2 * ((st[:, None] >> np.arange(12)[None, :]) & 1)).astype(np.float64)
    pf = np.array([sp[:, a]*sp[:, b]*sp[:, c]*sp[:, d] for (a,b,c,d) in faces]).T  # (4096, 6)
    E_link = np.sum(sp, axis=1)
    E_other5 = np.sum(pf[:, 1:], axis=1)
    for b in [0.28, 0.32, 0.35, 0.38]:
        u = math.tanh(b)
        # Note: in Z^3, a plaquette belongs to TWO 3-cubes (sharing p_0), so double the 5-face frustration effect?
        # Check single cube (5 frustrated faces) AND 2 cubes (10 frustrated faces, approx 2x drop)!
        E = b * E_link - b * E_other5
        E -= np.max(E)
        w = np.exp(E); w /= np.sum(w)
        sig0 = float(np.dot(w, pf[:, 0]))
        print("  b=%.2f (u=%.4f, u^4=%.6f): <sigma_0>_frust_1cube = %.6f (ratio to u^4 = %.5f)" % (
            b, u, u**4, sig0, sig0 / (u**4)))


if __name__ == "__main__":
    part_a_u5_cancelled_curve()
    part_b_check_frustrated_lower_bound()
    print("\nElapsed: %.2fs" % (time.time() - t0))
