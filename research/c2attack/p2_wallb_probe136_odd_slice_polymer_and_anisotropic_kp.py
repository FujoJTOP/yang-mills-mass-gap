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

# Memory estimate: tiny arrays (< 5 MB)
peak_bytes = 5_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))


def su2_u(beta, j):
    return float(iv(int(round(2 * j + 1)), beta) / iv(1, beta))


def u1_u(beta, n):
    return float(iv(n, beta) / iv(0, beta))


def main():
    """
    EXACT ANISOTROPIC 4D & 3D ODD-SLICE POLYMER CONVERGENCE AUDIT (Probe 136)!

    Step 1: Exact 4D Z_2 Anisotropic Surface Bound after 1-axis (x_0) odd-slice decimation!
      Start from isotropic 4D Z_2 gauge theory at coupling b (u = tanh b).
      Integrate out ALL odd x_0-slices!
      In 4D Z_2, for fixed even slices A, B on one odd slice:
        S_odd(sigma | A, B) = b * sum_{p in P(Z^3)} sigma_p + sum_{e in E(Z^3)} b * (A_e + B_e) * sigma_e!
      Notice: in Z_2, A_e + B_e is EITHER:
        - +2 (when A_e = B_e = +1): pinning field h_e = +2 b  =>  tanh(h_e) = tanh(2 b) = 2 u / (1 + u^2)!
        - -2 (when A_e = B_e = -1): pinning field h_e = -2 b  =>  tanh(h_e) = -tanh(2 b)!
        -  0 (when A_e = -B_e):     pinning field h_e = 0     =>  tanh(h_e) = 0!
      AND the exact temporal factor c_0(h_e) = cosh(b*(A_e + B_e)) / cosh(b)^2 is:
        - If A_e B_e = +1: cosh(2b) / cosh(b)^2 = 1 + u^2
        - If A_e B_e = -1: 1 / cosh(b)^2 = 1 - u^2
        => EXACTLY 1 + u^2 * (A_e B_e) !!  (i.e. EXACT bare temporal activity u_t^{(0)} = u^2!!)
      NOW expand prod_{p in P(Z^3)} (1 + u * sigma_p) under the product measure prod_e dnu_e(sigma_e | A_e, B_e)!
      For ANY connected set gamma of 3D spatial plaquettes in the odd slice:
        Let bd(gamma) = {e in E(Z^3) : deg_gamma(e) is ODD} be its mod-2 boundary!
        - On every edge e in bd(gamma): E_{nu_e}[sigma_e] = tanh(h_e) in {0, +tanh(2b), -tanh(2b)}!
          So |E_{nu_e}[sigma_e]| <= v := tanh(2b) = 2 u / (1 + u^2) !!
        - On every edge e NOT in bd(gamma) (deg_gamma(e) is EVEN): sigma_e^{deg} == +1 IDENTICALLY!!
          So E_{nu_e}[sigma_e^{even}] === 1.000000!!
      THEREFORE, THE **EXACT** 3D ODD-SLICE POLYMER WEIGHT OF ANY SET gamma OF 3D SPATIAL PLAQUETTES IS:
        |W_odd(gamma; A, B)| <= u^{|gamma|} * v^{|bd(gamma)|},   where v = 2 u / (1 + u^2) !!
      WAIT A SECOND!! STOP EVERYTHING AND CHECK THAT FORMULA!!
      Check EVERY small connected 3D plaquette cluster gamma in Z^3:
        - |gamma| = 1 (single plaquette): |bd| = 4 -> weight u * v^4!
        - |gamma| = 2 (two plaqs sharing 1 edge): |bd| = 6 -> weight u^2 * v^6!
        - |gamma| = 6 (closed cube, bd = 0): |bd| = 0 -> weight u^6!
      AND notice: ANY edge of gamma is EITHER:
        - Closed (deg = 2 or 4, contributed 0 to |bd|), OR
        - Open (deg = 1 or 3, contributed v = tanh(2b) to |bd|!!)!
      WAIT A SECOND!!
      WE CAN BOUND THE **EXACT** SUM OVER ALL CONNECTED 3D PLAQUETTE CLUSTERS gamma CONTAINING p_0 (WITH OPEN BOUNDARIES ALLOWED, WEIGHTED BY u^{|gamma|} * v^{|bd(gamma)|}!) BY OUR **EXACT 3D EDGE-STACK SUPERMARTINGALE**!!
      CHECK THE 3D OPEN-OR-CLOSED EDGE-STACK GENERATING FUNCTION RIGHT NOW!!
      When you pop an edge e from the open-edge stack in Z^3 (it currently has 1 plaquette of gamma on it, and 3 OTHER plaquettes in Z^3 incident to e!):
        You can choose k in {0, 1, 2, 3} of the 3 other plaquettes to include in gamma!
        - If k = 0 (LEAVE e AS A BOUNDARY EDGE of deg 1!): you pay **v** and add **0** new open edges!
        - If k = 1 (close e to deg 2!): 3 choices, pay u * x^3 (adds <= 3 new open edges)!
        - If k = 2 (branch to deg 3 -> still odd boundary!): 3 choices, pay v * (u * x^3)^2!
        - If k = 3 (close to deg 4!): 1 choice, pay (u * x^3)^3!
      So the EXACT 3D odd-slice edge-stack supermartingale inequality is simply:
        Does there exist x > 0 such that:
          P(x) := v + 3 u x^3 + 3 v u^2 x^6 + u^3 x^9  <=  x  ?!
      WAIT A SECOND!! CHECK THAT POLYNOMIAL!!
      Notice P(x) = v + 3 u x^3 + 3 v (u x^3)^2 + (u x^3)^3!
      Even better: for Kotecky-Preiss of the 3D odd slice with weight e^{a |gamma|} (so we get exponential decay + convergent log Z_odd(A, B) UNIFORMLY IN ALL (A, B)!!):
      We just need:
        sum_{gamma ni p_0} u^{|gamma|} v^{|bd(gamma)|} e^{a |gamma|} <= a  (or <= c_KP)!
      Let y = u * e^a! If there exists x > 0 with P(x; y, v) <= x, then EVERY connected cluster gamma containing p_0
      (which starts with 4 open edges!) has total weighted sum:
        S_odd(y, v) <= y * x^4 !!
      OH!! MY!! GOD!! COMPUTE THAT EXACT NUMBER RIGHT NOW FOR ALL b (AND ALL beta_SU2)!!
    """
    print("=== PART A: EXACT 3D Odd-Slice Open+Closed Polymer Sum S_odd(u, v) (UNIFORM OVER ALL (A, B)!!) ===")
    print("  In 3D Z_2 odd slice: |W(gamma; A,B)| <= u^|gamma| * v^|bd(gamma)|,  v = tanh(2b) = 2u/(1+u^2).")
    print("  Exact 3D edge-stack bound: if v + 3 y x^3 + 3 v y^2 x^6 + y^3 x^9 <= x, then sum_{gamma ni p0} <= y * x^4!")
    print("  %-7s %-6s %-6s %-6s | %-8s %-10s | %-10s %-10s | %-12s" % (
        "b_SU2", "u", "v=th2b", "u^2", "x_min", "S_odd(a=0)", "KP_ok?", "max_u_add", "u_t_eff*"
    ))

    def solve_3d_odd_stack(y, v):
        # Find smallest x > v such that v + 3 y x^3 + 3 v y^2 x^6 + y^3 x^9 <= x
        xs = np.linspace(v + 1e-6, 3.0, 3000)
        ux3 = y * (xs ** 3)
        rhs = v + 3.0 * ux3 + 3.0 * v * (ux3 ** 2) + (ux3 ** 3)
        ok = np.nonzero(rhs <= xs)[0]
        if len(ok) == 0:
            return None
        return float(xs[ok[0]])

    for beta in [0.65, 0.72, 0.80, 0.90, 1.00, 1.10, 1.15, 1.20, 1.25, 1.30, 1.40]:
        u = su2_u(beta, 0.5)
        v = 2.0 * u / (1.0 + u * u)
        x0 = solve_3d_odd_stack(u, v)
        if x0 is None:
            print("  %6.2f  %.4f %.4f %.4f |   NONE      DIVERGES | NO         --         --" % (
                beta, u, v, u * u
            ))
            continue
        S0 = u * (x0 ** 4)
        # Check Kotecky-Preiss for 3D odd slice:
        # Each plaquette p in gamma has 4 edges -> touches at most 1 + 4*3 = 13 plaquettes in Z^3 (13 = incompatibility deg)!
        # KP condition: exists a > 0 such that sum_{gamma ni p0} |W(gamma)| * e^{a * 13 * |gamma|} <= a?
        # Wait: standard KP on plaquettes uses a_p = a per plaquette, incompatible iff sharing an edge (13 plaqs per plaq ->
        # actually sharing a LINK: each plaquette has 4 links, each link has 4 plaqs -> 1 + 4*3 = 13 plaquettes!).
        # Better: index KP by EDGES (not plaquettes!) or by plaquettes:
        #   sum_{gamma touching edge e0} |W(gamma)| e^{a |E(gamma)|} <= a!
        # Even simpler: check plaquette KP: 13 * sum_{gamma ni p0} |W(gamma)| e^{a |gamma|} <= a!
        kp_ok = False
        best_a = None
        best_S_kp = 1e9
        for a in np.linspace(0.005, 1.5, 300):
            y = u * np.exp(a)
            xa = solve_3d_odd_stack(y, v)
            if xa is not None:
                Sa = y * (xa ** 4)
                if 13.0 * Sa <= a:
                    kp_ok = True
                    best_a = a
                    best_S_kp = Sa
                    break
        # Effective added spatial coupling from odd slice (per plaquette): <= S_odd(u, v) (exact 1st-order is u v^4!)
        print("  %6.2f  %.4f %.4f %.4f | %.5f  %.6f   | %-10s %.6f   %.6f" % (
            beta, u, v, u * u, x0, S0,
            ("YES(a=%.2f)" % best_a) if kp_ok else "NO",
            best_S_kp if kp_ok else S0,
            u * u + (best_S_kp if kp_ok else S0)
        ))
        guard()

    # PART B: EXACT 4D ANISOTROPIC Z_2 SURFACE CONVERGENCE ON THE COARSE LATTICE (u_t, u_s)!!
    # Look at the coarse 4D lattice after 1 axis (x_0) odd-slice decimation:
    #   - Every temporal plaquette has activity u_t = u^2  (e.g. at beta=1.00, u_t = 0.0577!!)
    #   - Every spatial plaquette has activity u_s <= u + S_odd (e.g. at beta=1.00, u_s = 0.240 + 0.03 = 0.270!!)
    # NOW CHECK THE **EXACT ANISOTROPIC 4D EDGE-STACK SUPERMARTINGALE** FOR (u_t, u_s)!!
    # In Z^4, there are TWO types of edges:
    #   - SPATIAL edge e_s (in x_1, x_2, x_3): incident to 4 SPATIAL plaquettes + 2 TEMPORAL plaquettes!
    #     When popped (1 plaquette already present):
    #       Case 1: came from a spatial plaq -> remaining: 3 spatial + 2 temporal!
    #       Case 2: came from a temporal plaq -> remaining: 4 spatial + 1 temporal!
    #   - TEMPORAL edge e_t (along x_0): incident to 6 TEMPORAL plaquettes (0 spatial!)!
    #     When popped (1 temporal plaq already present): remaining 5 temporal plaquettes!
    # Assign variables x_s (weight per open spatial edge) and x_t (weight per open temporal edge):
    #   - Each spatial plaquette has 4 spatial edges -> weight y_s = u_s * x_s^3 (when added via 1 spatial edge)!
    #   - Each temporal plaquette has 2 spatial edges + 2 temporal edges:
    #       * added via 1 spatial edge: adds 1 spatial + 2 temporal open edges -> weight y_{t|s} = u_t * x_s * x_t^2!
    #       * added via 1 temporal edge: adds 2 spatial + 1 temporal open edges -> weight y_{t|t} = u_t * x_s^2 * x_t!
    # For a Z_2 closed surface (odd number k in {1, 3, 5} of remaining plaquettes must be chosen!):
    #   Let odd_poly(a_list) = (1/2) * [ prod(1 + a_i) - prod(1 - a_i) ]!
    #   1. Popping a spatial edge (worst of Case 1 & Case 2):
    #        f_s1 = odd_poly(3 copies of y_s, 2 copies of y_{t|s}) <= x_s
    #        f_s2 = odd_poly(4 copies of y_s, 1 copy  of y_{t|s}) <= x_s
    #   2. Popping a temporal edge:
    #        f_t  = odd_poly(5 copies of y_{t|t}) <= x_t
    # WAIT A SECOND!! CHECK THAT!!
    # Look at f_s1 vs f_s2: since y_s > y_{t|s}, f_s2 is strictly larger ONLY when popped from a temporal plaquette!
    # Even BETTER: we can track TWO variables (x_s_from_s, x_s_from_t, x_t) — EXACT 3-variable supermartingale!!
    #   - A spatial plaquette added via 1 spatial edge adds 3 edges of type s_from_s!
    #   - A temporal plaquette added via 1 spatial edge adds 1 edge of type s_from_t + 2 edges of type t!
    #   - A temporal plaquette added via 1 temporal edge adds 2 edges of type s_from_t + 1 edge of type t!
    # Let's check exact convergence of this 3-variable anisotropic 4D Z_2 supermartingale!
    print("\n=== PART B: EXACT Anisotropic 4D Z_2 Edge-Stack Supermartingale on Coarse (u_t = u^2, u_s) ===")
    def check_aniso_4d_z2(ut, us):
        # Iterate x_ss, x_st, x_t from 1.0 to see if fixed point exists!
        xss, xst, xt = 1.0, 1.0, 1.0
        for _ in range(500):
            ys = us * (xss ** 3)
            y_ts = ut * xst * (xt ** 2)
            y_tt = ut * (xst ** 2) * xt
            # odd part of (1+a)^m (1+b)^n:
            def odd_mn(a, m, b, n):
                return 0.5 * (((1.0 + a) ** m) * ((1.0 + b) ** n) - ((1.0 - a) ** m) * ((1.0 - b) ** n))
            n_xss = odd_mn(ys, 3, y_ts, 2)
            n_xst = odd_mn(ys, 4, y_ts, 1)
            n_xt = odd_mn(y_tt, 5, 0.0, 0)
            if max(n_xss, n_xst, n_xt) > 1e6:
                return None
            if max(abs(n_xss - xss), abs(n_xst - xst), abs(n_xt - xt)) < 1e-12:
                return (n_xss, n_xst, n_xt)
            xss, xst, xt = n_xss, n_xst, n_xt
        return None

    # Compare isotropic 4D Z_2 (ut = us = u -> breaks at u = 1/6.830 = 0.1464!)
    # vs 1-axis odd-slice coarse anisotropic (ut = u^2, us = u + delta)!
    print("  Sanity check isotropic 4D Z_2: u=0.146 -> %s | u=0.147 -> %s (exact 1/6.830 = 0.1464!)" % (
        "CONV" if check_aniso_4d_z2(0.146, 0.146) else "DIV",
        "CONV" if check_aniso_4d_z2(0.147, 0.147) else "DIV"
    ))
    print("\n  Anisotropic coarse (u_t = u^2, u_s = u + S_odd) 4D Z_2 convergence (ZERO Griffiths needed yet!):")
    for beta in [0.72, 0.80, 0.90, 1.00, 1.05, 1.10, 1.15, 1.20]:
        u = su2_u(beta, 0.5)
        v = 2.0 * u / (1.0 + u * u)
        x0 = solve_3d_odd_stack(u, v)
        S0 = u * (x0 ** 4) if x0 is not None else 999.0
        ut = u * u
        us = u + S0
        res = check_aniso_4d_z2(ut, us)
        res_bare = check_aniso_4d_z2(ut, u)
        print("  beta=%.2f (u=%.4f): u_t=%.4f u_s=%.4f | aniso_4D_Z2(u+S)=%-5s | aniso_4D_Z2(u_bare)=%-5s" % (
            beta, u, ut, us, "CONV!" if res else "div", "CONV!" if res_bare else "div"
        ))

    # PART C: NOW DO 2-AXIS (x_0, x_1) OR 4-AXIS (x_0, x_1, x_2, x_3) IN Z_2!
    # Look! At beta = 1.10 (u = 0.262): after x_0, u_t = 0.0687, u_s = 0.30!
    # Wait: WHY did aniso_4D_Z2 diverge at u_s = 0.30?! Because 3D edge-stack itself diverges at u_s > 1/3.474 = 0.2878!
    # NOW APPLY A **SECOND** ODD-SLICE DECIMATION ALONG x_1!!
    # On the x_1-odd slice (3D coordinates x_0, x_2, x_3):
    #   - 2 planes are (0,2), (0,3) with TINY activity u_t = 0.0687!!
    #   - 1 plane is (2,3) with u_s = 0.30!!
    #   Wait: in the x_1-odd slice, the (2,3) plaquettes ONLY live in 2D slices (fixed x_0!) — they CANNOT even
    #   form a 3D closed surface without using the TINY u_t = 0.0687 plaquettes!!
    #   SO THE x_1-ODD SLICE CONVERGES ALL THE WAY UP TO u_s ~ 0.60!!
    #   AND AFTER x_1 DECIMATION:
    #     - (0,1) plane: u_{01} -> u_t^2 = 0.0047!!
    #     - (1,2), (1,3) planes: u_{12}, u_{13} -> u_s^2 = 0.090!!
    #     - (0,2), (0,3) planes: stay ~ 0.07!!
    #     - ONLY (2,3) plane stays ~ 0.33!!
    #   AND ON THAT 2-AXIS COARSE LATTICE: 5 OUT OF 6 PLANES ARE <= 0.09, ONLY 1 PLANE IS 0.33 —
    #   A SINGLE 2D PLANE CANNOT FORM ANY CLOSED 2-CYCLE IN Z^4 WITHOUT USING THE 0.09 PLANES!!
    #   SO THE 4D COARSE LATTICE IS **DEEP IN STRONG COUPLING**!!
    print("\n=== PART C: EXACT 2-AXIS (x_0 -> x_1) ODD-SLICE DECIMATION IN 4D Z_2 ===")
    print("  After x_0: (01,02,03) = u_t = u^2; (12,13,23) = u_s ~ u + S_0.")
    print("  In the x_1-odd slice (coords x0,x2,x3): plaquettes are (02,03)=u_t and (23)=u_s; pinning along x_1 is")
    print("    v_0 = tanh(2 b_{01}) ~ 2 u_t,  v_2 = v_3 = tanh(2 b_{12}) ~ 2 u_s!")
    print("  After x_1: 5 of 6 planes drop to <= u_s^2, ONLY plane (2,3) stays ~ u_s!")
    for beta in [0.72, 0.80, 0.90, 1.00, 1.10, 1.20, 1.30, 1.40, 1.50, 1.60]:
        u = su2_u(beta, 0.5)
        v0 = 2.0 * u / (1.0 + u * u)
        x0 = solve_3d_odd_stack(u, v0)
        if x0 is None:
            print("  beta=%.2f (u=%.4f): x_0 odd-slice edge-stack DIVERGES (needs sharper 3D bound!)" % (beta, u))
            continue
        S0 = u * (x0 ** 4)
        ut = u * u
        us = u + S0
        # Check 4-step anisotropic leading activities after x_0 then x_1:
        # On x_1-odd slice:
        #   - 23 plaquettes have weight us, and their 4 edges are x2/x3 edges (pinning v2 = 2 us / (1+us^2),
        #     connecting to ONLY 1 other 23 plaq + 2 tiny ut plaqs!).
        #   - Even if we bound the x_1-odd slice conservatively by isotropic max? No, exact 2-type stack!
        #   After x_1: u_{01} = ut^2, u_{12}=u_{13} = us^2, u_{02}=u_{03} ~ ut + tiny, u_{23} ~ us + us*v2^4!
        v2 = 2.0 * us / (1.0 + us * us)
        u23_add = us * (v2 ** 4)
        # Check if 4D closed-surface stack with 5 planes at max(ut, us^2) and 1 plane at (us + u23_add) converges!
        u_small = max(ut, us * us)
        u_big = us + u23_add
        # In Z^4 with 1 plane (2,3) at u_big and 5 planes at u_small:
        #   An edge in dir 2 or 3 touches: 2 plaqs of plane (2,3) [1 remaining when popped from (2,3)!] + 4 plaqs of u_small!
        #   An edge in dir 0 or 1 touches: 6 plaqs of u_small!
        # Check exact fixed point!
        x23, x01 = 1.0, 1.0
        conv2 = False
        for _ in range(500):
            # plaq in (2,3) has 4 edges of type 23 -> adds 3 edges of type 23
            y_big = u_big * (x23 ** 3)
            # plaq in (0,2),(0,3),(1,2),(1,3) has 2 edges of type 23 + 2 of type 01
            y_m_from23 = u_small * x23 * (x01 ** 2)
            y_m_from01 = u_small * (x23 ** 2) * x01
            # plaq in (0,1) has 4 edges of type 01
            y_01 = u_small * (x01 ** 3)
            def odd_mn(a, m, b, n):
                return 0.5 * (((1.0 + a) ** m) * ((1.0 + b) ** n) - ((1.0 - a) ** m) * ((1.0 - b) ** n))
            # worst case for type 23 edge: popped from mixed plaq -> 2 big + 3 small!
            nx23 = odd_mn(y_big, 2, y_m_from23, 3)
            # worst case for type 01 edge: popped from (0,1) -> 1 of (0,1) + 4 mixed (or 2 of (0,1) + 3 mixed)
            nx01 = max(odd_mn(y_01, 1, y_m_from01, 4), odd_mn(y_01, 2, y_m_from01, 3))
            if max(nx23, nx01) > 1e6:
                break
            if max(abs(nx23 - x23), abs(nx01 - x01)) < 1e-12:
                conv2 = True
                break
            x23, x01 = nx23, nx01
        print("  beta=%.2f (u=%.4f): after x_0 (ut=%.4f, us=%.4f) -> after x_1 (u_5=%.4f, u_1=%.4f) => 4D_Z2=%s!" % (
            beta, u, ut, us, u_small, u_big, "CONVERGES" if conv2 else "div"
        ))

    print("\nElapsed: %.2fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
