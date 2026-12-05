import os, sys, time, math
os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"; os.environ["MKL_NUM_THREADS"]="1"
print("EST PEAK: 0.23 GB", flush=True)
sys.path.insert(0, "research/c2attack")
import c2attack61_core as c61
import c2attack61_verify as v61
t0 = time.time()
bL, bR, g_tgt, g_fit, zspecs, label = v61.SLABS["tg1p_1"]
km = 5.0 * bR; kap_max = c61.kap_of_k(km, km)
zones = []
for zi, (fL, fR, c0v, ex_sh) in enumerate(zspecs):
    psL, psR, d_ps = c61.build_lin_M_zone(bR, km, fL, fR, g_fit, deg=5, tau_hi=0.58, reg_M=0.001, extra_shift=ex_sh)
    kL, kR = fL * kap_max, fR * kap_max
    bnds = c61.compute_M4_lin_rel_bounds_certified(psL, d_ps, kR - kL)
    zones.append((kL, kR, c0v, psL, d_ps, bnds))
c0s = sorted({(zones[i][2], zones[j][2]) for i in range(3) for j in range(i,3)})
cb_tiers = c61.make_cb_j1_tiers(c0s)
z_certs = {zi: c61.certify_cb4dj1_zone_side(bR, km, zones[zi][0], zones[zi][1], zones[zi][3], zones[zi][4], zones[zi][2], zones[zi][5][0]) for zi in range(3)}
for (i,j) in [(0,1),(1,1),(2,2)]:
    eng = c61.ExactCB4DJ1LinKap(km, zones[i], zones[j], bR, cb_tiers, cert_C=z_certs[i], cert_B=z_certs[j])
    uL, uR = zones[i][0], zones[i][1]; vL, vR = zones[j][0], zones[j][1]
    for phi in [2.60, 2.75, 2.90, 3.05, 3.14]:
        for (uf, vf) in [(0.1,0.1),(0.5,0.5),(0.95,0.95)]:
            u = uL + uf*(uR-uL); v = vL + vf*(vR-vL)
            # test point check at b=0.6460 and b=0.6405
            ok3_hi = eng.check_box_tier(eng.t3, eng.eq_3, 0.6460, 0.6460, u, u, v, v, phi, phi, lambda: None)
            ok4_hi = eng.check_box_tier(eng.t4, eng.eq_4, 0.6460, 0.6460, u, u, v, v, phi, phi, lambda: None)
            if not ok3_hi:
                print(f"pair({i},{j}) phi={phi:.2f} uv=({uf},{vf}) b=0.646: t3={ok3_hi} t4={ok4_hi}", flush=True)
print(f"done in {time.time()-t0:.2f}s", flush=True)
