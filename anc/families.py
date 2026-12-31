#!/usr/bin/env python3
"""Two checks built on nut_tubes.py.
  python families.py periodic CAP        is the exact kernel vector periodic along the tube?
  python families.py search I N SECS     share I of N of a search over caps, with frustration (float screen,
                                         then exact certification); prints one line per new (frustration, cap)
"""
import itertools
import random
import sys
import time

import numpy as np

import nut_tubes as nt


def triangles(dual):
    return [(a, b, c) for a in range(len(dual)) for b in dual[a] if b > a for c in dual[a] & dual[b] if c > b]


def periodic(cap):
    c = [int(x) for x in cap]
    for L in range(24, 90):
        dual = nt.windup(c + [6] * L + c[::-1])
        nb = nt.cubic(dual) if dual else None
        if not nb:
            continue
        kind, z = nt.classify(nb)
        if kind != "NUT":
            continue
        val = dict(zip(triangles(dual), z))
        lo, hi = len(c), len(c) + L - 1
        tube = [t for t in val if t[0] >= lo and t[2] <= hi]
        span = max(t[2] - t[0] for t in tube)
        for p in range(1, L):
            pairs = [(t, tuple(x + p for x in t)) for t in tube if t[2] + p <= hi]
            if not pairs or hi - lo - p < 2 * span + 2:
                break
            if all(q in val for _, q in pairs):
                for s in (1, -1):
                    if all(val[q] == s * val[t] for t, q in pairs):
                        print(f"cap {cap}: {len(nb)} atoms, kernel repeats every {p} faces ({2*p} atoms), "
                              f"sign {s:+d}, checked on {len(pairs)} atom pairs, overlap {hi-lo-p} faces, span {span}")
                        return
    print(f"cap {cap}: no periodic kernel found in range")


def frustration(spiral, dual):
    """Fewest bonds to delete to make the cage bipartite: cheapest pairing of the 12 pentagons in the dual."""
    pent = [i for i, s in enumerate(spiral) if s == 5]
    D = []
    for p in pent:
        d = {p: 0}; q = [p]
        for u in q:
            for v in dual[u]:
                if v not in d:
                    d[v] = d[u] + 1; q.append(v)
        D.append([d[x] for x in pent])
    best = {0: 0}
    for mask in range(1, 1 << 12):
        if bin(mask).count("1") % 2:
            continue
        i = (mask & -mask).bit_length() - 1
        best[mask] = min(D[i][j] + best[mask ^ (1 << i) ^ (1 << j)] for j in range(i + 1, 12) if mask >> j & 1)
    return best[(1 << 12) - 1]


def search(i, n, secs):
    rng, t0, tried, found = random.Random(1000 + i), time.time(), 0, {}
    while time.time() - t0 < secs:
        m = rng.randint(9, 22)
        c = [6] * m
        for j in rng.sample(range(m), 6):
            c[j] = 5
        hits = []
        for L in range(0, 40):
            sp = c + [6] * L + c[::-1]
            if 2 * len(sp) - 4 > 150:
                break
            dual = nt.windup(sp)
            nb = nt.cubic(dual) if dual else None
            if not nb:
                continue
            tried += 1
            A = np.zeros((len(nb),) * 2)
            for a, r in enumerate(nb):
                A[a, r] = 1
            w, v = np.linalg.eigh(A)
            z = np.flatnonzero(abs(w) < 1e-9)
            if len(z) == 1 and abs(v[:, z[0]]).min() > 1e-7 and nt.classify(nb)[0] == "NUT":
                hits.append((len(nb), frustration(sp, dual)))
        if hits:
            k = hits[-1][1]
            if len(hits) > len(found.get(k, ("", []))[1]):
                found[k] = ("".join(map(str, c)), hits)
    for k in sorted(found):
        print(f"frustration {k}: cap {found[k][0]} (atoms, frustration) {found[k][1]}")
    print(f"share {i}: {tried} cages tested")


if __name__ == "__main__":
    if sys.argv[1] == "periodic":
        periodic(sys.argv[2])
    else:
        search(int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]))
