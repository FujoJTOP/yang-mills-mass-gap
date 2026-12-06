import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
from scipy.special import ive

t0 = time.time()
def guard():
    if time.time() - t0 > 120:
        print("TIME GUARD"); raise SystemExit(3)

peak_bytes = 60 * 1024 * 1024
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# ==============================================================================
# EXACT L = infinity 4D SCALAR FEYNMAN-GAUGE GREEN'S FUNCTION G(n0,n1,n2,n3)
# G(n) = int_0^inf exp(-m2 * t) * prod_{mu=0}^3 [e^{-2t} I_{|n_mu|}(2t)] dt
# Compute EXACT det(H_ref^Feyn) / det(H_Neu^Feyn) for isolated k=1 spatial (4 links, 20 ext plaqs)
# AND isolated k=1 temporal (2 links, 10 ext plaqs) at L = infinity (b = 7 and b = 10)!
# ==============================================================================
t1 = np.linspace(0.0, 6.0, 3001)
t2 = np.linspace(6.0, 120.0, 6001)

def make_G_cache(m2):
    cache = {}
    def G_inf(dx):
        key = tuple(sorted(abs(int(v)) for v in dx))
        if key not in cache:
            p1 = np.exp(-m2 * t1) * ive(key[0], 2*t1) * ive(key[1], 2*t1) * ive(key[2], 2*t1) * ive(key[3], 2*t1)
            p2 = np.exp(-m2 * t2) * ive(key[0], 2*t2) * ive(key[1], 2*t2) * ive(key[2], 2*t2) * ive(key[3], 2*t2)
            cache[key] = float(np.trapezoid(p1, t1) + np.trapezoid(p2, t2))
        return cache[key]
    return G_inf

def plaq_edges_4d(x, mu, nu):
    # Full 4D plaquette (mu, nu) at site x (Feynman gauge: all 4 dirs {0,1,2,3} present;
    # in temporal gauge, dir 0 links have A_0 = 0, so we ONLY include spatial links dir in {1,2,3}!)
    # WAIT: check! In Feynman gauge H_ref = (-Delta_4D + m2) I_4 on ALL 4 link dirs {0,1,2,3},
    # OR on the 3 spatial link dirs {1,2,3} with A_0 = 0!
    # Wait: if A_0 = 0 (temporal gauge) AND we replace H_ref by (-Delta_4D + m2) I_3 (which UPPER-bounds
    # the temporal-gauge Hessian H_TG = d_3^* d_3 + d_0^* d_0 + m2 <= (-Delta_4D + m2) I_3!!),
    # let's compute BOTH: (a) 4-component Feynman gauge (all 4 links of temporal plaquette), AND
    # (b) 3-component scalar upper bound H_ref = (-Delta_4D + m2) I_3 (matching UVM-10/11/12/13!).
    # Wait: in (b), a temporal plaquette (0, mu) has 2 spatial edges: +e(x, mu) - e(x + e_0, mu) (dir 0 dropped)!
    res = []
    xp_mu = list(x); xp_mu[mu] += 1
    xp_nu = list(x); xp_nu[nu] += 1
    if mu > 0: res.append((tuple(x), mu - 1, +1.0))
    if nu > 0: res.append((tuple(xp_mu), nu - 1, +1.0))
    if mu > 0: res.append((tuple(xp_nu), mu - 1, -1.0))
    if nu > 0: res.append((tuple(x), nu - 1, -1.0))
    return res

def exact_k1_neumann_feynman_inf(b_blk, kind="spatial"):
    m2 = math.sin(math.pi / (2.0 * b_blk)) ** 2
    G_inf = make_G_cache(m2)
    def G_link(e1, e2):
        (s1, d1), (s2, d2) = e1, e2
        if d1 != d2: return 0.0
        return G_inf(tuple(s1[i] - s2[i] for i in range(4)))

    if kind == "spatial":
        # Bad spatial plaquette p at (0,0,0,0) in (1,2) plane
        lf_links = [((0,0,0,0), 0), ((0,1,0,0), 1), ((0,0,1,0), 0), ((0,0,0,0), 1)]
    else:
        # Bad temporal plaquette p at (0,0,0,0) in (0,1) plane (2 spatial links!)
        lf_links = [((0,0,0,0), 0), ((1,0,0,0), 0)]
    lf_set = set(lf_links)
    n_lf = len(lf_links)

    # Enumerate ALL plaquettes on Z^4 (within [-2, 2]^4) touching lf_set:
    ext_plaqs = []
    n_bad = 0
    for t_ in range(-2, 3):
        for x1 in range(-2, 3):
            for x2 in range(-2, 3):
                for x3 in range(-2, 3):
                    for mu in range(4):
                        for nu in range(mu + 1, 4):
                            pe = plaq_edges_4d((t_, x1, x2, x3), mu, nu)
                            in_lf = sum(1 for s, d, _ in pe if (s, d) in lf_set)
                            if in_lf == 0: continue
                            if in_lf == n_lf:
                                n_bad += 1; continue
                            assert in_lf == 1
                            ext_plaqs.append([(s, d, sg) for s, d, sg in pe if (s, d) not in lf_set])
    assert n_bad == 1
    assert len(ext_plaqs) == 5 * n_lf

    G_lf = np.array([[G_link(e1, e2) for e2 in lf_links] for e1 in lf_links])
    det_S_lf = 1.0 / np.linalg.det(G_lf)
    G_lf_inv = np.linalg.inv(G_lf)
    def Hdir_inv(e1, e2):
        v1 = np.array([G_link(e1, el) for el in lf_links])
        v2 = np.array([G_link(el, e2) for el in lf_links])
        return G_link(e1, e2) - float(v1 @ G_lf_inv @ v2)

    n_ext = len(ext_plaqs)
    M = np.zeros((n_ext, n_ext))
    for i, wi in enumerate(ext_plaqs):
        for j, wj in enumerate(ext_plaqs):
            val = 0.0
            for s1, d1, sg1 in wi:
                for s2, d2, sg2 in wj:
                    val += sg1 * sg2 * Hdir_inv((s1, d1), (s2, d2))
            M[i, j] = val
    eigs = np.linalg.eigvalsh(np.eye(n_ext) - M)
    assert eigs[0] > 0.05, f"Not PD! min_eig={eigs[0]}"
    det_dir_over_neu = 1.0 / float(np.prod(eigs))
    det_tot = det_S_lf * det_dir_over_neu
    c_det_3col = det_tot ** 1.5
    # With 5-factor Holder on all 5 external plaquettes per link (alpha = 0, ZERO Bianchi!):
    # factor = c_det_3col * (Z_1(5*b) / gref)^{n_lf} ~ c_det_3col * 5^{-1.5 * n_lf}!
    eff_no_bianchi = c_det_3col * (5.0 ** (-1.5 * n_lf))
    return det_S_lf, det_dir_over_neu, float(eigs[0]), c_det_3col, eff_no_bianchi

print("=== EXACT L = infinity FEYNMAN-GAUGE (-Delta_4D + m2) k=1 NEUMANN DETERMINANT RATIO ===")
for b_blk in [10, 7]:
    m2 = math.sin(math.pi / (2.0 * b_blk)) ** 2
    uvm12_sp = ((8.0 + m2) ** 6.0) * ((1.2 ** 7.5) ** 4) * ((1.2 ** 1.5) ** 4)
    uvm13_tp = ((8.0 + m2) ** 3.0) * (3.0 ** 3.0)
    ds_s, dn_s, me_s, cd_s, eff_s = exact_k1_neumann_feynman_inf(b_blk, "spatial")
    ds_t, dn_t, me_t, cd_t, eff_t = exact_k1_neumann_feynman_inf(b_blk, "temporal")
    print(f"  b={b_blk:2d} SPATIAL (4 links, 20 ext): min_eig(I-M20)={me_s:.5f} | detS={ds_s:.2f}, det(dir/neu)={dn_s:.2f}, tot^1.5={cd_s:.3e} | "
          f"eff(5^-6)={eff_s:.1f} vs UVM-12={uvm12_sp:.3e} (GAIN = {uvm12_sp/eff_s:.1f}x!!)")
    print(f"  b={b_blk:2d} TEMPORAL(2 links, 10 ext): min_eig(I-M10)={me_t:.5f} | detS={ds_t:.2f}, det(dir/neu)={dn_t:.2f}, tot^1.5={cd_t:.3e} | "
          f"eff(5^-3)={eff_t:.1f} vs UVM-13={uvm13_tp:.3e} (GAIN = {uvm13_tp/eff_t:.1f}x!!)")

print("DONE in %.2fs" % (time.time() - t0))
