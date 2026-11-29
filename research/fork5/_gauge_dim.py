import numpy as np, io, sys
from math import comb
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
print("EST PEAK: 0.05 GB")


def catalan(m):
    return comb(2 * m, m) // (m + 1)


def singlet_mult(n):
    """number of singlets in (1/2)^{tensor n}"""
    if n % 2:
        return 0
    return catalan(n // 2)


def count(L):
    if len(L) == 2:
        L = (L[0], L[1], 1)
    Lx, Ly, Lz = L
    n2 = Lx * Ly * Lz

    def sid(x, y, z):
        return (x * Ly + y) * Lz + z

    links = []
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for dd in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
                    a = sid(x, y, z)
                    b = sid((x + dd[0]) % Lx, (y + dd[1]) % Ly, (z + dd[2]) % Lz)
                    links.append((a, b))
    E = len(links)
    V = n2
    inc = [[] for _ in range(V)]
    for i, (a, b) in enumerate(links):
        inc[a].append(i)
        inc[b].append(i)  # a self-loop contributes twice to the same site
    total = 0
    for mask in range(1 << E):
        prod = 1
        for v in range(V):
            n = sum(1 for i in inc[v] if (mask >> i) & 1)
            m = singlet_mult(n)
            if m == 0:
                prod = 0
                break
            prod *= m
        total += prod
    return E, V, total


print("=" * 78)
print("verify gauge-invariant dimensions (independent count)")
print("=" * 78)
print()
for L in [(2, 2), (2, 3)]:
    E, V, t = count(L)
    print("  spatial %s (2D): E=%d V=%d  dim(j<=1/2, gauge-invariant) = %d"
          % (str(L), E, V, t))
for L in [(2, 1, 1), (2, 2, 1), (2, 2, 2)]:
    E, V, t = count(L)
    print("  spatial %s (3D): E=%2d V=%d  dim(j<=1/2, gauge-invariant) = %d"
          % (str(L), E, V, t))
