#!/usr/bin/env python3
"""Exact test of capped-tube fullerene families for the nut property.

A fullerene is a nut graph when its adjacency matrix A has a one-dimensional kernel whose vectors have no
zero entry. For each cap c, the face spiral c + 6^L + reversed(c) is wound up into a fullerene, and:
  1. the nullity is computed modulo a 61-bit prime (never smaller than the true nullity);
  2. if it is 1, a rational kernel vector is reconstructed and A x = 0 is checked in exact integers.
So every size reported as a nut is certified, not a floating-point guess.

Usage: python nut_tubes.py CAP MAX_ATOMS        e.g.  python nut_tubes.py 5555665665 200
"""
import sys
from collections import deque
from math import lcm

P = (1 << 61) - 1


def windup(spiral):
    """Dual triangulation (list of neighbour sets) from a face spiral, or None if it does not close."""
    F = len(spiral)
    adj = [set() for _ in range(F)]
    left = list(spiral)

    def join(u, v):
        adj[u].add(v); adj[v].add(u)
        left[u] -= 1; left[v] -= 1

    join(0, 1)
    ring = deque([0, 1])               # open boundary, oldest at the left, newest at the right
    for k in range(2, F - 1):
        join(k, ring[-1])
        join(k, ring[0])
        while left[ring[0]] == 0:      # close saturated faces at the old end
            ring.popleft()
            if not ring or ring[0] in adj[k]:
                return None
            join(k, ring[0])
        while left[ring[-1]] == 0:     # and at the new end
            ring.pop()
            if not ring or ring[-1] in adj[k]:
                return None
            join(k, ring[-1])
        if left[k] < 1:
            return None
        ring.append(k)
    k = F - 1
    if len(ring) != spiral[k] or any(left[r] != 1 for r in ring):
        return None
    for r in ring:
        join(k, r)
    return adj if all(x == 0 for x in left) else None


def cubic(dual):
    """Atoms are triangles of the dual; bonded when they share an edge."""
    tri = [(a, b, c) for a in range(len(dual)) for b in dual[a] if b > a for c in dual[a] & dual[b] if c > b]
    if len(tri) != 2 * len(dual) - 4:
        return None                    # a separating triangle: not a plain fullerene dual
    by = {}
    for i, t in enumerate(tri):
        for e in ((t[0], t[1]), (t[0], t[2]), (t[1], t[2])):
            by.setdefault(e, []).append(i)
    nb = [[] for _ in tri]
    for x in by.values():
        if len(x) != 2:
            return None
        nb[x[0]].append(x[1]); nb[x[1]].append(x[0])
    return nb if all(len(set(s)) == 3 for s in nb) else None


def kernel_mod(nb):
    """Sparse elimination modulo P. Returns (nullity, kernel vector mod P when the nullity is 1)."""
    n = len(nb)
    pivots, order = {}, []
    for r in range(n):
        row = {c: 1 for c in nb[r]}
        while row:
            hit = next((c for c in order if c in row), None)
            if hit is None:
                break
            f = row[hit]
            for c, v in pivots[hit].items():
                w = (row.get(c, 0) - f * v) % P
                if w:
                    row[c] = w
                else:
                    row.pop(c, None)
        if row:
            c = min(row)
            inv = pow(row[c], P - 2, P)
            pivots[c] = {k: v * inv % P for k, v in row.items()}
            order.append(c)
    free = [c for c in range(n) if c not in pivots]
    if len(free) != 1:
        return len(free), None
    x = [0] * n
    x[free[0]] = 1
    for c in reversed(order):
        x[c] = -sum(v * x[k] for k, v in pivots[c].items() if k != c) % P
    return 1, x


def rational(a):
    """Small fraction p/q congruent to a modulo P."""
    r0, r1, s0, s1 = P, a % P, 0, 1
    while r1 * r1 * 2 > P:
        q = r0 // r1
        r0, r1, s0, s1 = r1, r0 - q * r1, s1, s0 - q * s1
    return (r1, s1) if s1 > 0 else (-r1, -s1)


def classify(nb):
    nullity, x = kernel_mod(nb)
    if nullity != 1:
        return f"nullity<= {nullity}" if nullity else "nonsingular", None
    fr = [rational(v) for v in x]
    d = 1
    for _, q in fr:
        d = lcm(d, q)
        if d > 10 ** 15:
            return "one-dimensional mod p, not reconstructed", None
    z = [p * (d // q) for p, q in fr]
    if any(sum(z[j] for j in nb[i]) for i in range(len(nb))):
        return "one-dimensional mod p, not reconstructed", None
    return ("NUT" if all(z) else "singular, kernel has zeros"), z


if __name__ == "__main__":
    cap, top = [int(c) for c in sys.argv[1]], int(sys.argv[2])
    nuts, other, built, sizes = [], {}, 0, set()
    L = 0
    while 2 * (2 * len(cap) + L) - 4 <= top:
        dual = windup(cap + [6] * L + cap[::-1])
        nb = cubic(dual) if dual else None
        if nb:
            built += 1
            kind, z = classify(nb)
            if kind == "NUT":
                nuts.append(len(nb)); sizes.add(max(map(abs, z)))
            else:
                other[kind] = other.get(kind, 0) + 1
        L += 1
    print(f"cap {sys.argv[1]}: {built} fullerenes up to {top} atoms; certified nuts at {nuts}")
    print(f"   largest kernel entry {max(sizes) if sizes else '-'}; the rest: {other}")
