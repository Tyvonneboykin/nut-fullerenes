#!/usr/bin/env python3
"""Exact check of every computer step in the proof of Theorem 1 of "Infinite families of uniform nut fullerenes".

Python 3 standard library only; all arithmetic is in integers and fractions.
Usage:  python3 verify.py            (a few seconds; prints ALL CHECKS PASSED at the end)
Input:  certificates.json. For each row of Table 1: cap c, end_cap c', L_first (L for r = 0), m, P, a, layers_after_b (Table 2),
        phi, and the integer matrix H. Coordinates of H: the bonds of a cut sorted by their pair of face numbers relative to
        e_j = m + jP; first the values at the inner ends in this order, then the values at the outer ends in this order.

Faces of a spiral are numbered 1, 2, 3, ...; an atom is the triple of its three faces; a bond is the pair of faces it separates.
"""
import json
import os
import sys
from collections import deque
from fractions import Fraction
from itertools import combinations


def need(condition, what="a check failed"):
    if not condition:
        raise SystemExit("FAILED: " + what)


# ---------- fullerenes from face spirals ----------
def wind(sizes):
    """Wind up a spiral. Returns (neighbour sets of the faces, boundary after each face), or raises ValueError."""
    F = len(sizes)
    adj = {f: set() for f in range(1, F + 1)}
    free = {f: sizes[f - 1] for f in adj}

    def join(a, b):
        if b in adj[a] or a == b:
            raise ValueError("two faces meet twice")
        adj[a].add(b); adj[b].add(a)
        free[a] -= 1; free[b] -= 1
        if free[a] < 0 or free[b] < 0:
            raise ValueError("too many neighbours")

    join(1, 2)
    ring, boundary = deque([1, 2]), {}
    for f in range(3, F):
        join(f, ring[-1])
        join(f, ring[0])
        while free[ring[-1]] == 0:
            ring.pop(); join(f, ring[-1])
        while free[ring[0]] == 0:
            ring.popleft(); join(f, ring[0])
        ring.append(f)
        boundary[f] = tuple((f - g, free[g]) for g in ring)     # who is open, how far back, with how many free sides
    if len(ring) != sizes[-1] or any(free[g] != 1 for g in ring):
        raise ValueError("does not close")
    for g in list(ring):
        join(F, g)
    if any(free.values()):
        raise ValueError("does not close")
    return adj, boundary


class Fullerene:
    def __init__(self, spiral):
        self.sizes = [int(c) for c in spiral]
        self.F = len(self.sizes)
        need(self.sizes.count(5) == 12 and self.sizes.count(6) == self.F - 12)
        self.adj, self.boundary = wind(self.sizes)
        A = self.adj
        self.atoms = sorted({tuple(sorted((a, b, c))) for a in A for b in A[a] for c in A[a] & A[b]}, key=lambda v: v[::-1])
        self.n = len(self.atoms)
        need(self.n == 2 * self.F - 4)                          # every 3-cycle of the dual is an atom
        self.bond = {}
        for v in self.atoms:
            for e in combinations(v, 2):
                self.bond.setdefault(e, []).append(v)
        need(all(len(x) == 2 for x in self.bond.values()) and len(self.bond) == 3 * self.n // 2)
        self.nbr = {v: [] for v in self.atoms}
        for u, v in self.bond.values():
            self.nbr[u].append(v); self.nbr[v].append(u)
        need(all(len(set(x)) == 3 for x in self.nbr.values()))
        seen, todo = {self.atoms[0]}, [self.atoms[0]]
        while todo:
            for w in self.nbr[todo.pop()]:
                if w not in seen:
                    seen.add(w); todo.append(w)
        need(len(seen) == self.n)

    def cut(self, e):
        """Bonds crossing the cut after face e: [(faces of the bond relative to e, inner atom, outer atom)], sorted."""
        out = []
        for f, (u, v) in self.bond.items():
            if (u[2] <= e) != (v[2] <= e):
                if v[2] <= e:
                    u, v = v, u
                out.append(((f[0] - e, f[1] - e), u, v))
        return sorted(out)

    def pentagon_distances(self):
        pent = [f for f in self.adj if self.sizes[f - 1] == 5]
        D = []
        for p in pent:
            d, todo = {p: 0}, deque([p])
            while todo:
                x = todo.popleft()
                for y in self.adj[x]:
                    if y not in d:
                        d[y] = d[x] + 1; todo.append(y)
            D.append([d[q] for q in pent])
        return D

    def frustration(self):
        """Least cost of a perfect matching of the 12 pentagons, cost = distance in the dual."""
        D, best = self.pentagon_distances(), {0: 0}
        for s in range(1, 1 << 12):
            if bin(s).count("1") % 2 == 0:
                i = s.bit_length() - 1
                best[s] = min(best[s ^ (1 << i) ^ (1 << j)] + D[i][j] for j in range(i) if s >> j & 1)
        return best[(1 << 12) - 1]


# ---------- exact linear algebra ----------
def solutions(G, atoms):
    """Basis of the assignments to `atoms` and their neighbours that satisfy the equation at each of `atoms`."""
    support = set(atoms)
    for v in atoms:
        support.update(G.nbr[v])
    order = {v: i for i, v in enumerate(sorted(support, key=lambda v: v[::-1]))}
    pivots = {}                                                  # pivot column -> reduced row {col: value}, pivot = largest column
    for v in atoms:
        row = {order[w]: Fraction(1) for w in G.nbr[v]}
        while row:
            c = max(row)
            if c not in pivots:
                a = row[c]
                pivots[c] = {k: x / a for k, x in row.items()}
                break
            a = row[c]
            for k, x in pivots[c].items():
                y = row.get(k, 0) - a * x
                if y:
                    row[k] = y
                else:
                    row.pop(k, None)
    names = {i: v for v, i in order.items()}
    basis = []
    for free in (i for i in range(len(order)) if i not in pivots):
        x = [Fraction(0)] * len(order)
        x[free] = Fraction(1)
        for c in sorted(pivots):                                 # a pivot row only involves smaller columns besides its pivot
            if c > free:
                x[c] = -sum(a * x[k] for k, a in pivots[c].items() if k != c)
        basis.append({names[i]: x[i] for i in range(len(order))})
    return basis


def state(x, cut):
    return [x[u] for _, u, _ in cut] + [x[v] for _, _, v in cut]


def rank(rows):
    rows, r = [list(x) for x in rows], 0
    for c in range(len(rows[0]) if rows else 0):
        p = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        for i in range(r + 1, len(rows)):
            if rows[i][c]:
                a = rows[i][c] / rows[r][c]
                rows[i] = [x - a * y for x, y in zip(rows[i], rows[r])]
        r += 1
    return r


def gram(H, S):
    """Matrix of the quadratic form H on the vectors S."""
    HS = [[sum(h * x for h, x in zip(row, s) if h and x) for row in H] for s in S]
    return [[sum(x * y for x, y in zip(s, hs) if x and y) for hs in HS] for s in S]


def semidefinite(M):
    """If the symmetric matrix M is positive semidefinite return a basis of its radical, otherwise None. Congruence steps, exact."""
    n = len(M)
    M = [list(map(Fraction, r)) for r in M]
    C = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]      # rows: the current basis
    live = set(range(n))
    while True:
        if any(M[i][i] < 0 for i in live):
            return None
        p = next((i for i in sorted(live) if M[i][i] > 0), None)
        if p is None:
            return [C[i] for i in sorted(live)] if all(M[i][j] == 0 for i in live for j in live) else None
        live.remove(p)
        for i in live:
            a = M[i][p] / M[p][p]
            if a:
                for j in live:
                    M[i][j] -= a * M[p][j]
                C[i] = [x - a * y for x, y in zip(C[i], C[p])]
        for i in live:
            M[i][p] = Fraction(0)


def combine(coefficients, vectors):
    return [sum(c * v[k] for c, v in zip(coefficients, vectors) if c) for k in range(len(vectors[0]))]


# ---------- one family ----------
def check(name, c, say):
    left, right, L0, m, P, a, after, H = (c[k] for k in ("cap", "end_cap", "L_first", "m", "P", "a", "layers_after_b", "H"))
    spiral = lambda r: left + "6" * (L0 + 3 * P * r) + right
    need(m >= len(left) and all(H[i][j] == H[j][i] and isinstance(H[i][j], int) for i in range(len(H)) for j in range(len(H))))
    # a member long enough to show everything
    R = next(r for r in range(20) if len(left) + L0 + 3 * P * r - m >= (a + after + 9) * P)
    G = Fullerene(spiral(R))
    end = len(left) + L0 + 3 * P * R                             # number of the last hexagon before the right cap
    t = (end - m) // P                                           # cuts 0..t after faces m + jP
    b = t - after                                                # left part ends at cut a, right part starts at cut b
    need(b >= a and (b - a) % 3 == 0)
    need(G.boundary[m] == G.boundary[m + P])
    cuts = [G.cut(m + j * P) for j in range(t + 1)]
    B = len(cuts[0])
    need(all([x[0] for x in q] == [x[0] for x in cuts[0]] for q in cuts))          # the crossing bonds correspond
    need(all(len({x[1] for x in q}) == B == len({x[2] for x in q}) for q in cuts) and len(H) == 2 * B)
    block = lambda i, j: [v for v in G.atoms if m + i * P < v[2] <= m + j * P]
    # (1) three layers
    results = []
    for j in (a, a + 3):
        sol = solutions(G, block(j, j + 3))
        first, second = [state(x, cuts[j]) for x in sol], [state(x, cuts[j + 3]) for x in sol]
        D1, D2 = gram(H, first), gram(H, second)
        rad = semidefinite([[y - x for x, y in zip(p, q)] for p, q in zip(D1, D2)])
        need(rad is not None and rank([combine(v, first) for v in rad]) == len(rad))
        results.append((len(sol), len(rad)))
    need(results[0] == results[1])
    # (2) left part
    sol = solutions(G, [v for v in G.atoms if v[2] <= m + a * P])
    U = [state(x, cuts[a]) for x in sol]
    radU = semidefinite(gram(H, U))
    need(radU is not None and len(radU) == 1)
    # (3) right part
    sol = solutions(G, [v for v in G.atoms if v[2] > m + b * P])
    W = [state(x, cuts[b]) for x in sol]
    need(semidefinite([[-x for x in row] for row in gram(H, W)]) is not None and rank(W) == len(W))
    first_r = R - (b - a) // 3                                   # smallest member covered by (1)-(3)
    need(len(sol) == B == len(U) and results[0] == (2 * B, 4))
    # the kernel vector of this member: zero-free, uniform, equal states three layers apart
    ker = solutions(G, G.atoms)
    need(len(ker) == 1)
    z = uniform(G, ker[0])
    need(state(z, cuts[a]) == state(z, cuts[a + 3]))
    # smaller members, and the first covered ones again, directly
    small = []
    for r in range(0, R):
        g = Fullerene(spiral(r))
        ker = solutions(g, g.atoms)
        need(len(ker) == 1)
        uniform(g, ker[0])
        small.append(g.n)
    # frustration
    k = c["phi"]
    sigma = max(abs(x - y) for x in G.adj for y in G.adj[x])
    need(sigma < 3 * P)                                          # so no bond crosses two cuts three layers apart
    for r in range(0, 60):
        L = L0 + 3 * P * r
        g = Fullerene(spiral(r))
        need(g.frustration() == k and max(abs(x - y) for x in g.adj for y in g.adj[x]) <= sigma)
        if L >= 2 * sigma + P and 2 * -(-(L + 1) // sigma) > k:
            break
    else:
        need(False, "tube too short for the frustration lemma")
    D = g.pentagon_distances()
    need(max(max(D[i][j] for i in range(6) for j in range(6)), max(D[i][j] for i in range(6, 12) for j in range(6, 12))) <= 4)
    n0 = small[0] if small else G.n
    say(f"{name}: k={k}, {n0}+{6 * P}r atoms. m={m} P={P} bonds per cut={B} layer solutions={results[0][0]} (radical {results[0][1]}), "
        f"left part {len(U)}, right part {len(W)}, max|H|={max(abs(x) for row in H for x in row)}, a={a}, b=t-{after}; Proposition 3 covers "
        f"n>={2 * (len(spiral(max(first_r, 0)))) - 4}; direct: {small}; sigma={sigma}, frustration constant from L={L} on")


def uniform(G, x):
    """Scale x to entries +-1, +-2 and check that every atom has neighbours s, s, -2s."""
    q = min(abs(v) for v in x.values())
    need(q > 0)
    z = {v: y / q for v, y in x.items()}
    for v in G.atoms:
        p = sorted(z[w] for w in G.nbr[v])
        need(p in ([-2, 1, 1], [-1, -1, 2]))
    return z


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "certificates.json")) as f:
        data = json.load(f)
    for name in data:
        check(name, data[name], lambda s: print(s, flush=True))
    print("ALL CHECKS PASSED")
