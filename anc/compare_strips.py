#!/usr/bin/env python3
"""The computations of Section 7 of "Infinite families of uniform nut fullerenes". Not part of the proof of Theorem 1.

S(t,b,q) is rebuilt from its definition in Qwert-ly's Lean file. Python 3 standard library; uses verify.py. Takes about a minute.
"""
import sys

from verify import Fullerene, need

PRIME = (1 << 61) - 1


def strip(t, b, q):
    """Neighbour lists of S(t,b,q). An atom is (row j, 0 or 1, column i)."""
    Q = 2 * q
    marked = lambda i: i <= 2 or q <= i <= q + 2
    upper = lambda i: b <= i <= b + 2 or q + b <= i <= q + b + 2
    inc, dec = lambda i: (i + 1) % Q, lambda i: (i - 1) % Q
    mirror = lambda c, i: (c - i) % Q

    def nbr(j, a, i):
        if a == 0:
            return [(0, 0, mirror(2, i)) if j == 0 else (j - 1, 1, i),
                    (j, 0, inc(i)) if j == t and upper(i) else (j, 1, i),
                    (j, 0, dec(i)) if j == t and upper(dec(i)) else (j, 1, dec(i))]
        return [(j, 1, mirror(2 * b + 2, i)) if j == t else (j + 1, 0, i),
                (j, 1, dec(i)) if j == 0 and marked(i) else (j, 0, i),
                (j, 1, inc(i)) if j == 0 and marked(inc(i)) else (j, 0, inc(i))]

    G = {(j, a, i): nbr(j, a, i) for j in range(t + 1) for a in (0, 1) for i in range(Q)
         if not (j == 0 and a == 0 and marked(i)) and not (j == t and a == 1 and upper(i))}
    need(all(w in G and v in G[w] and len(set(G[v])) == 3 and v not in G[v] for v in G for w in G[v]))
    need(len(G) == 4 * q * (t + 1) - 12)
    return G


def nullity_is_one(G, q):
    """Nullity at most one modulo a prime, and the explicit vector with entries 1 and -2 is in the kernel."""
    x = {v: -2 if (v[2] + 2 * (v[0] + v[1])) % 3 == 1 else 1 for v in G}
    need(all(sum(x[w] for w in G[v]) == 0 for v in G))
    order = {v: i for i, v in enumerate(sorted(G, key=lambda v: (min(v[2], 2 * q - 1 - v[2]), v)))}
    pivots = {}
    for v in sorted(G, key=order.get):
        row = {order[w]: 1 for w in G[v]}
        while row:
            c = max(row)
            if c not in pivots:
                inv = pow(row[c], -1, PRIME)
                pivots[c] = {k: y * inv % PRIME for k, y in row.items()}
                break
            f = row[c]
            for k, y in pivots[c].items():
                y = (row.get(k, 0) - f * y) % PRIME
                if y:
                    row[k] = y
                else:
                    row.pop(k, None)
    return len(G) - len(pivots) == 1


def matrix_order_is(t, b, N, primes, p=13):
    """Order over F_13 of the map `step` of the Lean file."""
    m = t + 1 + b
    M = [[0] * (2 * m) for _ in range(2 * m)]
    for l in (0, 1):
        for j in range(m):
            if j <= t:
                M[l * m + j][l * m + j] = M[l * m + j][l * m + j + 1] = p - 1
            elif j + 1 < m:
                M[l * m + j][l * m + j + 1] = 1
            else:
                M[l * m + j][(1 - l) * m] = 1
    n = 2 * m
    mul = lambda A, C: [[sum(A[i][k] * C[k][j] for k in range(n)) % p for j in range(n)] for i in range(n)]
    one = [[int(i == j) for j in range(n)] for i in range(n)]

    def power(e):
        R, S = one, M
        while e:
            if e & 1:
                R = mul(R, S)
            S, e = mul(S, S), e >> 1
        return R
    x = N
    for r in primes:
        need(x % r == 0)
        while x % r == 0:
            x //= r
    return x == 1 and power(N) == one and all(power(N // r) != one for r in primes)


def isomorphic(G, H):
    """Search for an isomorphism of two connected cubic graphs."""
    def profile(A, v):
        d, layer, out = {v}, [v], []
        while layer:
            layer = list({w for u in layer for w in A[u]} - d)
            d.update(layer); out.append((len(layer), sum(1 for u in layer for w in A[u] if w in layer)))
        return tuple(out)
    if len(G) != len(H):
        return False
    pg, ph = {v: profile(G, v) for v in G}, {v: profile(H, v) for v in H}
    if sorted(pg.values()) != sorted(ph.values()):
        return False
    count = {}
    for v in G:
        count[pg[v]] = count.get(pg[v], 0) + 1
    v0 = min(G, key=lambda v: count[pg[v]])
    order, seen = [(v0, None)], {v0}
    for v, _ in order:
        for w in G[v]:
            if w not in seen:
                seen.add(w); order.append((w, v))
    pos = {v: i for i, (v, _) in enumerate(order)}
    back = [[w for w in G[v] if pos[w] < pos[v]] for v, _ in order]

    def extend(i, f, used):
        stack = [iter([w for w in H if ph[w] == pg[v0]])]
        while stack:
            w = next(stack[-1], None)
            i = len(stack) - 1
            if i < len(f):
                used.discard(f.pop())
            if w is None:
                stack.pop()
                continue
            v = order[i][0]
            if w in used or ph[w] != pg[v] or any(f[pos[u]] not in H[w] for u in back[i]):
                continue
            f.append(w); used.add(w)
            if len(f) == len(order):
                return True
            stack.append(iter(H[f[pos[order[i + 1][1]]]]))
        return False
    return extend(0, [], set())


if __name__ == "__main__":
    for (t, b), N, primes in (((1, 2), 168, (2, 3, 7)), ((3, 1), 11324406, (2, 3, 61, 30941)), ((2, 3), 1092, (2, 3, 7, 13))):
        need(matrix_order_is(t, b, N, primes))
        print(f"(t,b)=({t},{b}): the order is {N}; atoms {4 * 6 * (t + 1) - 12} + {4 * (t + 1) * N} j", flush=True)
    B3 = lambda r: Fullerene("55656656656665" + "6" * (18 + 24 * r) + "566556656565").nbr
    D = lambda r: Fullerene("666555665666666655" + "6" * (32 + 30 * r) + "556666666566555666").nbr
    need(isomorphic(B3(1), strip(1, 2, 18)) and isomorphic(B3(3), strip(1, 2, 30)))
    print("S(1,2,18) and S(1,2,30) are the members of row B3 with 132 and 228 atoms", flush=True)
    need(not isomorphic(D(3), strip(2, 3, 27)))
    print("S(2,3,27) is not the member of row D with 312 atoms", flush=True)
    for k in range(6, 19, 2):
        b = {0: 2, 2: 1, 4: 3}[k % 6]
        t = k // 2 - b
        for q in range(6, 46, 3):
            need(nullity_is_one(strip(t, b, q), q))
        print(f"k={k}: S({t},{b},q) has nullity one for q = 6, 9, ..., 45", flush=True)
    print("DONE")
