"""Dimensional gate for lattice-gauge transfer-matrix scripts.

RULE (goal section 0, user instruction 2026-11-29):
    Before any computation, check that the model is FOUR-dimensional.

The model used here is the standard (3+1)-dimensional Wilson transfer matrix
    T = M_f K M_f
acting on configurations of the 3D SPATIAL lattice.  Hence

    NL_space        = d_s * L**d_s          spatial links
    len(plaq)       = C(d_s,2) * L**d_s     SPATIAL plaquettes only
    len(tp)         = NL_space              one entry per spatial link
    Hilbert dim     = 2**NL_space

A full 4D SPACETIME lattice (all d*L^d links, C(d,2)*L^d plaquettes) is NOT
what is exponentiated: that would put time plaquettes inside M_f and destroy
the transfer-matrix structure.
"""
from math import comb


def dimcheck(L, plaq, tp, d_s=3, spacetime_d=None, strict=True):
    if spacetime_d is None:
        spacetime_d = d_s + 1
    n2 = 1
    for x in L:
        n2 *= x
    exp_NL = d_s * n2
    exp_plaq = comb(d_s, 2) * n2
    bad = []
    print("[dimcheck] L=%s  d_space=%d  d_spacetime=%d" % (tuple(L), d_s, spacetime_d))
    print("[dimcheck]   Hilbert dim N = 2^%d = %.6e" % (exp_NL, 2.0 ** exp_NL))
    print("[dimcheck]   NL_space = d_s*L^d_s                = %d" % exp_NL)
    for name, expected, got in (
        ("len(plaq) = C(d_s,2)*L^d_s (SPATIAL only)", exp_plaq, len(plaq)),
        ("len(tp)   = NL_space (one per spatial link)", exp_NL, len(tp)),
    ):
        ok = (got == expected)
        print("[dimcheck]   %-44s = %d  %s" % (name, got, "OK" if ok else "MISMATCH (expected %d)" % expected))
        if not ok:
            bad.append(name)
    print("[dimcheck]   spacetime links d*L^d (NOT exponentiated) = %d" % (spacetime_d * n2))
    if bad and strict:
        raise ValueError("DIMCHECK FAILED: " + ", ".join(bad))
    return True
