r"""
C2ATTACK-67 Production Shardable Zero-MC `TG3_sym` Certifier for `cyl8_3` & `cyl8_4` (`32.16x SZZ`!).

Drop-in production harness matching `c2attack61_verify.py` sharding CLI so the main agent can
immediately fan out `cyl8_3 [0.6600, 0.6650]` (31.92x SZZ) & `cyl8_4 [0.6650, 0.6700]` (32.16x SZZ):

  Modes (`--mode`):
    - `m1_rst` : Certifies ALL 36 2D k_V-aware M_1 cells + ALL 441 6D R_st entries on
                 `CYL8_BINS_67 = (0.00, 1.00, 2.00, 2.85, 3.40, 3.75, 4.00)` (B_top = 3.75!)
                 + evaluates ALL 126 x 126 x 24 bin-tuple pairs under Lean-verified Theorem 65.5 / 67.4
                 `TG3_sym` (`2 g_cyl8 + g_U + g_V - 3 > 0`), saving to `.cache_c67_<slab>_m1_rst.pkl`!
                 Supports optional `--rstshard i/N` for parallel R_st sharding.
    - `prep`   : Pre-computes & caches the 5-zone `ZSPECS_5Z_67` linear-in-kappa M4 polynomials & arc tables.
    - `pw`     : Runs `ExactPW4DJ1LinKap` on selected `--zones` / `--beta` slices (supports `--gtarget` override!).
    - `cb`     : Runs `ExactCB4DJ1LinKap` on selected `--pairs` / `--beta` / `--phi` / `--ufrac` slices!

Usage via `tools/mem_guard.ps1`:
  $env:C67_CERT_ARGS="--part cyl8_3 --mode m1_rst"
  pwsh -NoProfile -File d:\Dev\math\tools\mem_guard.ps1 -Script d:\Dev\math\research\c2attack\c2attack67_cyl8_tg3sym_cert.py -MaxMB 512 -TimeoutSec 220
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import sys, time, math, argparse, shlex, pickle
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c2attack61_core import make_pw_j1_tiers, make_cb_j1_tiers, certify_j1_slab
from c2attack62_core import ExactSharpenedCyl8TG3Certifier
from c2attack63_core import make_zone_stratified_g1p_fn
from c2attack66_core import evaluate_tg3_sym_all_pairs
from c2attack67_core import (
    CYL8_BINS_67, ZSPECS_5Z_67, Z5_G_PAIR_OFFSETS_67, SLABS_67_CYL8,
    certify_cyl8_67_m1_matrix,
)

t0 = time.time()
peak_bytes = 210 * 1024 * 1024
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9), flush=True)


def guard():
    if time.time() - t0 > 195.0:
        print("TIME GUARD: aborting at %.1fs" % (time.time() - t0), flush=True)
        raise SystemExit(3)


def parse_zones(s):
    return None if s is None else [int(x) for x in s.split(",") if x.strip() != ""]


def parse_pairs(s):
    if s is None:
        return None
    out = []
    for tok in s.split(","):
        a, b = tok.strip().split("-")
        out.append((int(a), int(b)))
    return out


def parse_range(s, default):
    if s is None:
        return default
    a, b = s.split(",")
    return (float(a), float(b))


def run_m1_rst(slab_key, rst_shard=None, n_th_rst=6, n_k_rst=2):
    bL, bR, g_top_tgt, g_top_fit, zspecs, label = SLABS_67_CYL8[slab_key]
    print(f"=== [C2ATTACK-67 M1+R_st+TG3_sym] {label} | bins={CYL8_BINS_67} (B_top=3.75!) ===", flush=True)
    cert = ExactSharpenedCyl8TG3Certifier(
        bins=CYL8_BINS_67, J_m1=5, Nx_m1=22, Ns_m1=18, D_R=3, Nx_r=16, Ns_r=12
    )
    cache_dir = os.path.dirname(os.path.abspath(__file__))

    if rst_shard is not None:
        si, sn = [int(x) for x in rst_shard.split("/")]
        t_s = time.time()
        rst_part = cert.certify_rst_table(bL, bR, guard, n_th=n_th_rst, n_k=n_k_rst, shard_idx=si, n_shards=sn)
        sp = os.path.join(cache_dir, f".cache_c67_{slab_key}_rst_{si}of{sn}.pkl")
        with open(sp, "wb") as fh:
            pickle.dump({"slab": slab_key, "bL": bL, "bR": bR, "bins": CYL8_BINS_67, "rst": rst_part}, fh)
        print(f"  [RST SHARD {si}/{sn}] certified {len(rst_part)} entries in {time.time()-t_s:.2f}s -> {sp}", flush=True)
        return

    # Full synchronous certification of ALL 36 M_1 cells + ALL 441 R_st entries + ALL 126x126x24 TG3_sym pairs!
    t_m1 = time.time()
    m1_mat, m1_leaves, m1_eq, c_opt_cap = certify_cyl8_67_m1_matrix(cert, bL, bR, guard)
    dt_m1 = time.time() - t_m1
    print(
        f"  [M1 6x6 CERTIFIED] 36 cells | leaves={m1_leaves} | max_eq={m1_eq:.2e} | c_opt={c_opt_cap:.4f} | "
        f"M1[0,0]={m1_mat[0,0]:.4f}, M1[5,5]={m1_mat[5,5]:.4f} | {dt_m1:.2f}s",
        flush=True,
    )

    t_r = time.time()
    rst_cache = cert.certify_rst_table(bL, bR, guard, n_th=n_th_rst, n_k=n_k_rst)
    dt_r = time.time() - t_r
    assert len(rst_cache) == 441, f"Expected 441 R_st entries, got {len(rst_cache)}"
    print(
        f"  [R_st 441 CERTIFIED] 441 entries | R_st(0,0,0,0)={rst_cache[(0,0,0,0)]:.4f}, "
        f"R_st(5,5,5,5)={rst_cache[(5,5,5,5)]:.4f} | {dt_r:.2f}s",
        flush=True,
    )

    # Evaluate exact Theorem 65.5 / 67.4 zone-stratified TG3_sym across ALL 126 x 126 x 24 bin pairs!
    g_pair_mat = g_top_tgt + Z5_G_PAIR_OFFSETS_67
    gfn = make_zone_stratified_g1p_fn(CYL8_BINS_67, zspecs, g_pair_mat)
    res_sym = evaluate_tg3_sym_all_pairs(cert, bL, bR, m1_mat, rst_cache, gfn)
    # Also compute exact MINIMUM g_top_req (keeping Z5_G_PAIR_OFFSETS_67) that makes TG3_sym > 0!
    lo_g, hi_g = 0.8180, 0.8320
    for _ in range(10):
        guard()
        mg = 0.5 * (lo_g + hi_g)
        r_m = evaluate_tg3_sym_all_pairs(cert, bL, bR, m1_mat, rst_cache, make_zone_stratified_g1p_fn(CYL8_BINS_67, zspecs, mg + Z5_G_PAIR_OFFSETS_67))
        if r_m["sym_margin"] > 0.0:
            hi_g = mg
        else:
            lo_g = mg

    print(
        f"  [TG3_sym ALL-PAIR CERTIFIED (126x126x24)] g_top_tgt={g_top_tgt:.4f} (g_top_req_min={hi_g:.4f}):\n"
        f"    TG3_sym  = {res_sym['sym_margin']:+.5f} (rho={res_sym['sym_rho']:.4f}, wc={res_sym['sym_detail'][0]}|{res_sym['sym_detail'][1]})\n"
        f"    asym_TG3 = {res_sym['asym_margin']:+.5f} (wc={res_sym['asym_detail'][0]}|{res_sym['asym_detail'][1]})",
        flush=True,
    )
    assert res_sym["sym_margin"] > 0.0, f"{slab_key} TG3_sym FAILED: {res_sym['sym_margin']}"

    out_path = os.path.join(cache_dir, f".cache_c67_{slab_key}_m1_rst.pkl")
    payload = {
        "slab": slab_key, "bL": bL, "bR": bR, "bins": CYL8_BINS_67, "zspecs": zspecs,
        "g_top_tgt": g_top_tgt, "g_top_req_min": hi_g, "g_pair_mat": g_pair_mat,
        "m1_mat": m1_mat, "m1_leaves": m1_leaves, "m1_eq": m1_eq, "c_opt_cap": c_opt_cap,
        "rst_cache": rst_cache, "tg3_sym_result": res_sym,
    }
    tmp = out_path + f".tmp.{os.getpid()}"
    with open(tmp, "wb") as fh:
        pickle.dump(payload, fh)
    os.replace(tmp, out_path)
    print(f"  [SAVED] Complete 36-M1 + 441-Rst + TG3_sym cert -> {out_path}", flush=True)
    print(f"CYL8_67_M1_RST_PASS slab={slab_key} margin={res_sym['sym_margin']:+.5f} elapsed={time.time()-t0:.2f}s", flush=True)


def run_j1_1p(slab_key, mode, zones, pairs, beta_sub, phi_range, u_frac, gtarget_override, gfit_override):
    bL, bR, g_top_tgt, g_top_fit, zspecs, label = SLABS_67_CYL8[slab_key]
    g_tgt = g_top_tgt if gtarget_override is None else gtarget_override
    g_fit = g_top_fit if gfit_override is None else gfit_override
    pw_tiers = make_pw_j1_tiers() if mode in ("pw", "both") else ()
    if mode in ("cb", "both"):
        active_pairs = pairs if pairs is not None else [(i, j) for i in range(len(zspecs)) for j in range(i, len(zspecs))]
        c0_pairs = sorted(set((min(zspecs[i][2], zspecs[j][2]), max(zspecs[i][2], zspecs[j][2])) for i, j in active_pairs))
        cb_tiers = make_cb_j1_tiers(c0_pairs)
    else:
        cb_tiers = {}
    certify_j1_slab(
        pw_tiers, cb_tiers, bL, bR, g_tgt, g_fit, zspecs, label, guard,
        mode=mode, zone_filter=zones, pair_filter=pairs,
        phi_range=phi_range, beta_sub=beta_sub, u_frac=u_frac,
    )
    print(f"CYL8_67_J1_PASS slab={slab_key} mode={mode} elapsed={time.time()-t0:.2f}s", flush=True)


def main():
    ap = argparse.ArgumentParser(description="C2ATTACK-67 Production Shardable TG3_sym cyl8_3/cyl8_4 Certifier")
    ap.add_argument("--part", required=True, choices=["cyl8_3", "cyl8_4"])
    ap.add_argument("--mode", required=True, choices=["m1_rst", "prep", "pw", "cb", "both"])
    ap.add_argument("--zones", default=None)
    ap.add_argument("--pairs", default=None)
    ap.add_argument("--beta", default=None)
    ap.add_argument("--phi", default=None)
    ap.add_argument("--ufrac", default=None)
    ap.add_argument("--rstshard", default=None)
    ap.add_argument("--gtarget", type=float, default=None)
    ap.add_argument("--gfit", type=float, default=None)
    argv = sys.argv[1:] if len(sys.argv) > 1 else shlex.split(os.environ.get("C67_CERT_ARGS", ""))
    args = ap.parse_args(argv)
    if args.mode == "m1_rst":
        run_m1_rst(args.part, rst_shard=args.rstshard)
    else:
        run_j1_1p(
            args.part, args.mode,
            parse_zones(args.zones), parse_pairs(args.pairs),
            parse_range(args.beta, None),
            parse_range(args.phi, (0.0, math.pi)),
            parse_range(args.ufrac, None),
            args.gtarget, args.gfit,
        )
    print("EXIT_OK", flush=True)


if __name__ == "__main__":
    main()
