import time
import numpy as np
from collections import deque

peak_bytes = 100_000_000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.3f GB" % (peak_bytes / 1e9))

t0 = time.time()
def guard():
    if time.time() - t0 > 180:
        print("TIME GUARD: aborting")
        raise SystemExit(3)

# Directions: 1, -1, 2, -2, 3, -3, 4, -4
DIRS = (1, -1, 2, -2, 3, -3, 4, -4)
VEC = {
    1: (1,0,0,0), -1: (-1,0,0,0),
    2: (0,1,0,0), -2: (0,-1,0,0),
    3: (0,0,1,0), -3: (0,0,-1,0),
    4: (0,0,0,1), -4: (0,0,0,-1),
}

def reduce_open(word):
    st = []
    for s in word:
        if st and st[-1] == -s:
            st.pop()
        else:
            st.append(s)
    return tuple(st)

def reduce_cyclic(word):
    st = list(reduce_open(word))
    i, j = 0, len(st) - 1
    while i < j and st[i] == -st[j]:
        i += 1
        j -= 1
    return tuple(st[i:j+1])

def canonical_relabel(word):
    # Relabel axes by first appearance in word:
    # First axis seen -> +1, next new axis -> +2, etc.
    # This gives canonical representative under full H_4 (signed permutations of axes)!
    mp = {}
    nxt = 1
    out = []
    for s in word:
        a = abs(s)
        if a not in mp:
            mp[a] = (nxt if s > 0 else -nxt)
            nxt += 1
        v = mp[a]
        out.append(v if s > 0 else -v)
    return tuple(out)

def canonical_loop(word):
    w = reduce_cyclic(word)
    n = len(w)
    if n == 0:
        return ()
    best = None
    # Try all cyclic shifts and both orientations
    for rev in (False, True):
        seq = w if not rev else tuple(-x for x in reversed(w))
        for k in range(n):
            rot = seq[k:] + seq[:k]
            cand = canonical_relabel(rot)
            if best is None or cand < best:
                best = cand
    return best

# Enumerate all closed cyclically-reduced loops up to length L_max by BFS/DFS with symmetry breaking
# To avoid enumerating 384x duplicates: fix first step = +1, and relabel axes lazily as we go!
def enumerate_orbits(L_max):
    orbits = {0: {()}}
    for L in range(2, L_max + 1, 2):
        orbits[L] = set()

    # DFS with canonical-axis pruning:
    # Step 1 is always +1. Whenever a new axis is introduced, it must be the smallest unused axis with + sign.
    def dfs(pos, path, max_axis, rem):
        guard()
        d = abs(pos[0]) + abs(pos[1]) + abs(pos[2]) + abs(pos[3])
        if d > rem:
            return
        if rem == 0:
            # Check cyclic reduction: last step cannot be -first_step (-1)
            if path[-1] != -1:
                c = canonical_loop(path)
                orbits[len(c)].add(c)
            return
        last = path[-1]
        # Allowed directions: axes 1..max_axis with +/- signs, plus +(max_axis+1) if max_axis < 4
        cands = []
        for a in range(1, max_axis + 1):
            cands.append(a)
            cands.append(-a)
        if max_axis < 4:
            cands.append(max_axis + 1)
        for s in cands:
            if s == -last:
                continue
            v = VEC[s]
            npos = (pos[0]+v[0], pos[1]+v[1], pos[2]+v[2], pos[3]+v[3])
            # Distance bound
            if abs(npos[0]) + abs(npos[1]) + abs(npos[2]) + abs(npos[3]) > rem - 1:
                continue
            nmax = max_axis + 1 if abs(s) > max_axis else max_axis
            path.append(s)
            dfs(npos, path, nmax, rem - 1)
            path.pop()

    for L in range(4, L_max + 1, 2):
        dfs((1,0,0,0), [1], 1, L - 1)
        print("L=%2d: %d H4-orbits (elapsed %.2fs)" % (L, len(orbits[L]), time.time() - t0))
    return orbits

orbits = enumerate_orbits(10)
print("\nL=6 orbits:")
for o in sorted(orbits[6]):
    print(" ", o)
print("\nSample L=8 orbits (first 15):")
for o in sorted(orbits[8])[:15]:
    print(" ", o)
print("Total orbits L<=8: %d, L<=10: %d" % (
    sum(len(orbits[L]) for L in range(0, 9, 2)),
    sum(len(orbits[L]) for L in range(0, 11, 2)),
))
