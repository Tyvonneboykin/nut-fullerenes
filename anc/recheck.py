#!/usr/bin/env python3
"""Independent check of the nut-fullerene tube families (written from the definitions).

Claims: the fullerene with face spiral  c + 6^L + reverse(c)  is a nut graph for
  A  c = 556656566655        atoms = 180 +    960 r    frustration  6
  B  c = 55665666555         atoms = 156 +   9600 r    frustration  8
  C  c = 666555665666666655  atoms = 192 + 188760 r    frustration 10
for every r >= 0.

Usage:  python recheck.py [A|B|C ...] [--big]
  --big also builds the r = 1 member of each family (1140, 9756, 188952 atoms) from its own
  spiral, checks the spliced integer kernel vector on it and computes its nullity mod p.

Everything is plain Python integers; numpy is used only for the banded elimination of --big.

Conventions.  A fullerene on n faces is held as its dual triangulation: faces 0..n-1 in
spiral order, atoms = oriented triangles.  An atom is named by its sorted triple of faces, and
"born at m" when m is its largest face.  The cut at s separates the atoms born before s from
the rest.  The bonds crossing it are exactly the edges of the boundary cycle of the patch
formed by faces 0..s-1.  The state space of the cut is the set S(s) of DISTINCT end atoms of
these bonds, K = |S(s)|.
"""
import sys, time
from fractions import Fraction
from collections import deque

CLAIMS = {
    'A': dict(c='556656566655', p=5, N=60, n0=180, step=960, k=6,
              listed=[84, 132, 180, 228, 1140]),
    'B': dict(c='55665666555', p=7, N=600, n0=156, step=9600, k=8,
              listed=[60, 108, 156, 204, 492, 828]),
    'C': dict(c='666555665666666655', p=3, N=9438, n0=192, step=188760, k=10,
              listed=[132, 192, 252, 312, 372, 432, 492]),
}
BIGP = (1 << 61) - 1


def need(cond, msg):
    if not cond:
        raise SystemExit('FAILED: ' + msg)


# ---------------------------------------------------------------- spiral -> dual triangulation
class Winder:
    """Fowler-Manolopoulos winding.  boundary b_0 -> b_1 -> ... -> b_{m-1} -> b_0 (oldest
    first); a new face is glued on the edge b_{m-1} b_0, then saturated faces are closed off."""

    def __init__(self):
        self.B = deque()      # [face, free valence, True if only two of its bonds are used]
        self.tri = []         # oriented triangles in order of creation
        self.k = 0

    def state(self):
        """Everything the future sees.  The third entry matters: a boundary face with only two
        neighbours so far lies in a single triangle, whose atom is then the inner end of TWO
        boundary bonds.  A pentagon with 3 free places has it, a hexagon with 3 free places has
        not, so the free valences alone do not determine the cut."""
        return tuple((f - self.k, o, two) for f, o, two in self.B)

    def add(self, deg):
        k, B = self.k, self.B
        if k < 2:
            B.append([k, deg, True])
            if k == 1:
                B[0][1] -= 1
                B[1][1] -= 1
        else:
            free = deg - 2
            a, b = B[-1], B[0]
            need(a is not b, 'boundary too short')
            self.tri.append((a[0], b[0], k))
            a[1] -= 1
            b[1] -= 1
            a[2] = b[2] = k == 2
            while B[0][1] == 0:
                x = B.popleft()
                need(len(B) >= 2, 'spiral jams')
                y = B[0]
                self.tri.append((k, x[0], y[0]))
                y[1] -= 1
                y[2] = False
                free -= 1
            while B[-1][1] == 0:
                x = B.pop()
                need(len(B) >= 2, 'spiral jams')
                z = B[-1]
                self.tri.append((z[0], x[0], k))
                z[1] -= 1
                z[2] = False
                free -= 1
            need(free > 0, 'spiral jams')
            need(B[0][1] >= 0 and B[-1][1] >= 0, 'over-saturated face')
            B.append([k, free, free == deg - 2])
        self.k += 1

    def close(self, deg):
        B = list(self.B)
        need(len(B) == deg and all(o == 1 for _, o, _ in B), 'spiral does not close')
        for i in range(deg):
            self.tri.append((B[i - 1][0], B[i][0], self.k))
        self.k += 1


def closes(spiral):
    try:
        wind(spiral)
        return True
    except SystemExit:
        return False


def wind(spiral):
    w = Winder()
    for ch in spiral[:-1]:
        w.add(int(ch))
    w.close(int(spiral[-1]))
    return w.tri


class Fullerene:
    """Built from the spiral and then verified from scratch as a triangulation of the sphere."""

    def __init__(self, spiral):
        self.spiral = spiral
        n = self.nf = len(spiral)
        tri = wind(spiral)
        nxt = {}
        side = {}
        for t in tri:
            for i in range(3):
                u, v, w = t[i], t[(i + 1) % 3], t[(i + 2) % 3]
                need(u != v and (u, v) not in side, 'directed face edge used twice')
                side[u, v] = tuple(sorted(t))
                nxt[u, v] = w        # around u, after v comes w
        self.fadj = [None] * n
        start = {}
        for u, v in nxt:
            start.setdefault(u, v)
            need((v, u) in side, 'face edge with one side only')
        for u in range(n):
            ring = [start[u]]
            while True:
                w = nxt[u, ring[-1]]
                if w == ring[0]:
                    break
                ring.append(w)
                need(len(ring) <= 6, 'bad face')
            need(len(ring) == int(spiral[u]) and len(set(ring)) == len(ring), 'bad face ring')
            self.fadj[u] = ring
        need(len(side) == sum(map(int, spiral)), 'a face ring is not a single cycle')
        need(spiral.count('5') == 12 and set(spiral) <= {'5', '6'}, 'not 12 pentagons')
        self.atoms = sorted((tuple(sorted(t)) for t in tri), key=lambda a: (a[2], a[1], a[0]))
        need(len(set(self.atoms)) == len(tri) == 2 * n - 4, 'atom count')
        self.nbr = {a: [] for a in self.atoms}
        for t in tri:
            a = tuple(sorted(t))
            for i in range(3):
                u, v = t[i], t[(i + 1) % 3]
                self.nbr[a].append(side[v, u])
        for a, ns in self.nbr.items():
            need(len(set(ns)) == 3 and a not in ns, 'not a simple cubic graph')
            need(all(a in self.nbr[b] for b in ns), 'adjacency not symmetric')
        # Euler: V - E + F = 2 together with connectedness gives the sphere
        need(n - len(side) // 2 + len(tri) == 2, 'Euler')
        need(len(self.face_dist(0)) == n, 'not connected')

    def face_dist(self, s, limit=None):
        d = {s: 0}
        q = deque([s])
        while q:
            u = q.popleft()
            if limit is not None and d[u] >= limit:
                continue
            for v in self.fadj[u]:
                if v not in d:
                    d[v] = d[u] + 1
                    q.append(v)
        return d


# ---------------------------------------------------------------- frustration
def frustration(G):
    """(min weight perfect matching of the pentagons, within-cap maximum, cross-cap minimum,
    cheapest matching that uses a cross pair, cheapest matching that does not)."""
    P = [i for i, ch in enumerate(G.spiral) if ch == '5']
    D = [[0] * 12 for _ in P]
    for i, u in enumerate(P):
        d = G.face_dist(u)
        for j, v in enumerate(P):
            D[i][j] = d[v]
    INF = 10 ** 9
    best = [[INF, INF] for _ in range(1 << 12)]
    best[0] = [0, INF]
    for m in range(1 << 12):
        if min(best[m]) >= INF:
            continue
        i = 0
        while m >> i & 1:
            i += 1
        if i == 12:
            continue
        for j in range(i + 1, 12):
            if not m >> j & 1:
                M = m | 1 << i | 1 << j
                for c in (0, 1):
                    c2 = c | (i < 6 <= j)
                    best[M][c2] = min(best[M][c2], best[m][c] + D[i][j])
    same = max(max(D[i][j] for i in r for j in r) for r in (range(6), range(6, 12)))
    cross = min(D[i][j] for i in range(6) for j in range(6, 12))
    return min(best[-1]), same, cross, best[-1][1], best[-1][0]


def frustration_direct(G):
    """From the definition, without the dual: least number of bonds with equally coloured ends
    over all 2-colourings of the atoms.  Atoms are coloured in order of birth; only the colours
    of atoms that still have an uncoloured neighbour are remembered."""
    left = {a: 3 for a in G.atoms}
    front, table = [], {(): 0}
    for a in G.atoms:
        old = [i for i, b in enumerate(front) if b in G.nbr[a]]
        for i in old:
            left[front[i]] -= 1
            left[a] -= 1
        keep = [i for i, b in enumerate(front) if left[b]]
        new = {}
        for col, cost in table.items():
            for x in (0, 1):
                v = cost + sum(col[i] == x for i in old)
                key = tuple(col[i] for i in keep) + ((x,) if left[a] else ())
                if v < new.get(key, 10 ** 9):
                    new[key] = v
        front = [front[i] for i in keep] + ([a] if left[a] else [])
        table = new
    need(not front, 'all atoms coloured')
    return table[()]


# ---------------------------------------------------------------- linear algebra, sparse rows
def echelon(rows, p):
    """rows: iterable of {col: val}.  Pivot = LARGEST column of each row; fully forward only."""
    piv = {}
    for r in rows:
        r = {c: v % p for c, v in r.items() if v % p}
        while r:
            c = max(r)
            q = piv.get(c)
            if q is None:
                inv = pow(r[c], -1, p)
                piv[c] = {x: v * inv % p for x, v in r.items()}
                break
            f = r[c]
            for x, v in q.items():
                y = (r.get(x, 0) - f * v) % p
                if y:
                    r[x] = y
                else:
                    r.pop(x, None)
    return piv


def nullspace(rows, cols, p):
    """basis of {x : row.x = 0 mod p for all rows}, as dicts col -> value (all cols present)"""
    piv = echelon(rows, p)
    cols = sorted(cols)
    free = [c for c in cols if c not in piv]
    basis = []
    for f in free:
        x = {c: 0 for c in cols}
        x[f] = 1
        for c in cols:                     # a pivot row involves only smaller columns
            if c in piv:
                x[c] = -sum(v * x[d] for d, v in piv[c].items() if d != c) % p
        basis.append(x)
    return basis


def graph_kernel(G, p):
    idx = {a: i for i, a in enumerate(G.atoms)}
    rows = [{idx[b]: 1 for b in G.nbr[a]} for a in G.atoms]
    basis = nullspace(rows, range(len(rows)), p)
    return [{a: x[idx[a]] for a in G.atoms} for x in basis]


def graph_nullity_Q(G):
    """Exact elimination over the rationals (a second method; no modulus at all)."""
    idx = {a: i for i, a in enumerate(G.atoms)}
    piv = {}
    for a in reversed(G.atoms):
        r = {idx[b]: Fraction(1) for b in G.nbr[a]}
        while r:
            c = min(r)
            q = piv.get(c)
            if q is None:
                f = r[c]
                piv[c] = {x: v / f for x, v in r.items()}
                break
            f = r[c]
            for x, v in q.items():
                y = r.get(x, 0) - f * v
                if y:
                    r[x] = y
                else:
                    r.pop(x, None)
    return len(G.atoms) - len(piv)


def ratrec(a, p):
    """a = num/den mod p with small num, den"""
    r0, r1, s0, s1 = p, a % p, 0, 1
    bound = 1 << 30
    while r1 > bound:
        q = r0 // r1
        r0, r1, s0, s1 = r1, r0 - q * r1, s1, s0 - q * s1
    return Fraction(r1, s1)


def exact_nut(G):
    """nullity(Q) <= nullity mod BIGP; if that is 1 and an exact integer kernel vector exists the
    rational nullity is exactly 1.  Returns (nullity mod BIGP, integer vector or None)."""
    ker = graph_kernel(G, BIGP)
    if len(ker) != 1:
        return len(ker), None
    x = {a: ratrec(v, BIGP) for a, v in ker[0].items()}
    from math import lcm, gcd
    den = lcm(*(v.denominator for v in x.values()))
    x = {a: int(v * den) for a, v in x.items()}
    g = gcd(*x.values())
    x = {a: v // g for a, v in x.items()}
    need(all(sum(x[b] for b in G.nbr[a]) == 0 for a in G.atoms), 'integer kernel vector')
    return 1, x


# ---------------------------------------------------------------- matrices mod p
def mmul(A, B, p):
    Bt = list(zip(*B))
    return [[sum(map(int.__mul__, r, c)) % p for c in Bt] for r in A]


def ident(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def mpow(A, e, p):
    R = ident(len(A))
    while e:
        if e & 1:
            R = mmul(R, A, p)
        A = mmul(A, A, p)
        e >>= 1
    return R


def minv(A, p):
    n = len(A)
    M = [list(r) + e for r, e in zip(A, ident(n))]
    for c in range(n):
        s = next((i for i in range(c, n) if M[i][c] % p), None)
        if s is None:
            return None
        M[c], M[s] = M[s], M[c]
        inv = pow(M[c][c], -1, p)
        M[c] = [v * inv % p for v in M[c]]
        for i in range(n):
            if i != c and M[i][c]:
                f = M[i][c]
                M[i] = [(v - f * w) % p for v, w in zip(M[i], M[c])]
    return [r[n:] for r in M]


def mrank(A, p):
    return len(echelon([dict(enumerate(r)) for r in A], p))


# ---------------------------------------------------------------- the tube
def periodic_part(c):
    """Wind c followed by hexagons.  Returns (k0, P, states): the smallest k0 >= len(c) and P > 0
    such that the winding state before face k0 + P is the shift by P of the state before k0.
    The winding is deterministic and reads only hexagons from k0 on, so then state(k + P) is the
    shift of state(k) for EVERY k >= k0, however long the tube."""
    w = Winder()
    for ch in c:
        w.add(int(ch))
    seen = {}
    while True:
        s = w.state()
        if s in seen:
            return seen[s], w.k - seen[s], w
        seen[s] = w.k
        w.add(6)
        need(w.k < 5000, 'no period found')


def shift(a, d):
    return tuple(x + d for x in a)


def bond_name(a, b):
    """a bond of the fullerene is named by the pair of faces on its two sides"""
    return tuple(sorted(set(a) & set(b)))


def cut(G, s):
    """{bond name: (left end, right end)} for the bonds between atoms born before s and others"""
    return {bond_name(a, b): (a, b)
            for a in G.atoms if a[2] < s for b in G.nbr[a] if b[2] >= s}


def ends(C):
    return {a for a, _ in C.values()}, {b for _, b in C.values()}


def order(C):
    """distinct end atoms in an order that depends only on the bonds up to a shift"""
    out = []
    for i in (0, 1):
        for e in sorted(C):
            if C[e][i] not in out:
                out.append(C[e][i])
    return out


def match(C, C2, d):
    """The identification of the end atoms of two cuts whose bonds differ by the shift d.  Checks
    that it is well defined and one to one (the same bonds share an end atom in both cuts).
    Left ends are matched through the bonds: next to the cap a left end may contain a cap face,
    and then it is NOT the shift of the left end it corresponds to."""
    need({shift(e, d) for e in C} == set(C2), 'cut bonds correspond under the shift')
    m = {}
    for e, (a, b) in C.items():
        a2, b2 = C2[shift(e, d)]
        need(m.setdefault(a, a2) == a2 and m.setdefault(b, b2) == b2, 'end atoms well defined')
        need(b2 == shift(b, d), 'right ends are shifted')
    need(len(set(m.values())) == len(m), 'end atoms one to one')
    return m


def translations(G, lo, hi, maxd):
    """Independent look for tube translations: every orientation preserving map of the dual
    triangulation that is defined by sending the flag (f, first neighbour) to another flag and
    extends consistently over all faces lo..hi.  Returns the list of (map on one block of
    faces) label differences that are the same for every face, i.e. pure label shifts, and the
    smallest number of faces per primitive translation."""
    f0 = (lo + hi) // 2
    out = []
    for g0 in range(f0 - maxd, f0 + maxd + 1):
        for g1 in G.fadj[g0]:
            m = {f0: g0}
            q = deque([(f0, G.fadj[f0][0], g0, g1)])
            ok = True
            done = set()
            while q and ok:
                f, h, g, i = q.popleft()
                if f in done:
                    continue
                done.add(f)
                a, b = G.fadj[f], G.fadj[g]
                if len(a) != len(b):
                    ok = False
                    break
                x, y = a.index(h), b.index(i)
                for t in range(len(a)):
                    u, v = a[(x + t) % 6], b[(y + t) % 6]
                    if m.setdefault(u, v) != v:
                        ok = False
                        break
                    if lo <= u <= hi and u not in done:
                        q.append((u, f, v, g))
            if ok:
                out.append((g0 - f0, m))
    return f0, out


def check(name, big):
    cl = CLAIMS[name]
    c, p, N, k = cl['c'], cl['p'], cl['N'], cl['k']
    t_start = time.time()

    def say(*a):
        print(f'[{name} {time.time() - t_start:6.1f}s]', *a, flush=True)

    def G_of(atoms):
        L = (atoms + 4) // 2 - 2 * len(c)
        need(L >= 0 and atoms % 2 == 0, 'size')
        return Fullerene(c + '6' * L + c[::-1])

    say(f'cap {c}, |c| = {len(c)}, pentagons {c.count("5")}')
    need(c.count('5') == 6, 'cap has six pentagons')

    # ---- periodicity of the winding
    k0, P, w = periodic_part(c)
    say(f'winding state is periodic from face k0 = {k0} with period P = {P} faces '
        f'(= {2 * P} atoms); boundary length {len(w.B)}; state at k0: {w.state()}')
    L0 = (cl['n0'] + 4) // 2 - 2 * len(c)
    good = [L for L in range(0, 6 * P + 30) if closes(c + '6' * L + c[::-1])]
    say(f'L for which the spiral closes (L < {6 * P + 30}): residues mod P = '
        f'{sorted(set(L % P for L in good))}, all L >= {min(L for L in good)}: '
        f'{good == [L for L in range(min(good), 6 * P + 30) if L % P in set(g % P for g in good)]}')
    need(cl['step'] % (2 * P) == 0, 'step is a whole number of layers')
    say(f'claimed step {cl["step"]} atoms = {cl["step"] // (2 * P)} layers, N = {N}')
    from math import lcm
    need(cl['step'] // (2 * P) == lcm(3, N), 'step = lcm(3, N) layers')

    for e in range(1, k0 - len(c) + 1):
        ww = Winder()
        for ch in c + '6' * (k0 - e - len(c)):
            ww.add(int(ch))
        a = ww.state()
        for _ in range(P):
            ww.add(6)
        b = ww.state()
        say(f'cut at {k0 - e} is not yet periodic: free valences equal '
            f'{[x[:2] for x in a] == [x[:2] for x in b]}, shared ends '
            f'{[x[0] for x in a if x[2]]} versus {[x[0] for x in b if x[2]]}')

    # ---- G0 and its layers
    G0 = G_of(cl['n0'])
    nf = G0.nf
    end = nf - len(c)          # first face of the reversed cap
    say(f'G0: {len(G0.atoms)} atoms, {nf} faces, L0 = {L0}: genuine fullerene')
    t_max = (end - k0) // P
    say(f'cuts at s_j = {k0} + {P} j, j = 0..{t_max}: {t_max} complete layers of hexagons '
        f'between the caps in G0 (first face of the far cap is {end})')

    # explicit comparison of G0 with the tubes one and two layers longer, by the map on atoms
    for j in (1, 2, 5):
        H = Fullerene(c + '6' * (L0 + j * P) + c[::-1])
        for s in range(k0, end + 1):   # cut anywhere in the periodic part: x<s fixed, x>=s moved
            C, H1, H2 = cut(G0, s), cut(H, s), cut(H, s + j * P)
            match(C, H2, j * P)
            need({e: a for e, (a, b) in C.items()} == {e: a for e, (a, b) in H1.items()},
                 'near cut has the same bonds and left ends')
            left = [a for a in G0.atoms if a[2] < s]
            right = [a for a in G0.atoms if a[2] >= s]
            need(left == [a for a in H.atoms if a[2] < s], 'left atoms')
            need(sorted(shift(a, j * P) for a in right) ==
                 sorted(a for a in H.atoms if a[2] >= s + j * P), 'right atoms')
            for a in left:
                need({b for b in G0.nbr[a] if b[2] < s} == {b for b in H.nbr[a] if b[2] < s},
                     'left bonds')
            for a in right:
                need({shift(b, j * P) for b in G0.nbr[a] if b[2] >= s} ==
                     {b for b in H.nbr[shift(a, j * P)] if b[2] >= s + j * P}, 'right bonds')
    say('explicit map: for every s in [k0, first far-cap face], atoms born before s keep their '
        'label, the others move by jP, all bonds match in the longer tube (j = 1, 2, 5)')

    # every residue of the cut position: size of the state
    sizes = []
    for s in range(k0, k0 + P):
        C = cut(G0, s)
        sizes.append((s, len(C), *map(len, ends(C))))
    say('cut position s: (bonds, distinct left ends, distinct right ends) =',
        ', '.join(f'{s}:{x, y, z}' for s, x, y, z in sizes))

    # primitive translations of the infinite tube, found without using the spiral order
    H = Fullerene(c + '6' * (L0 + 12 * P) + c[::-1])
    lo, hi = k0 + 3 * P, k0 + 9 * P
    f0, maps = translations(H, lo, hi, 2 * P)
    pure = sorted(d for d, m in maps if all(m[f] - f == d for f in m) and d > 0)
    say(f'orientation preserving symmetries of the bare tube sending face {f0} to within {2 * P}'
        f' labels: {len(maps)}; pure label shifts among them: {pure[:4]}')
    need(P in pure and pure[0] == P, 'layer is the smallest pure label shift')

    # ---- transfer relation of one layer
    def layer(G, s, q):
        """solutions of the equations at the atoms born in [s, s+qP) mod p, restricted to cuts"""
        C1, C2 = cut(G, s), cut(G, s + q * P)
        (L1, R1), (L2, R2) = ends(C1), ends(C2)
        D = [a for a in G.atoms if s <= a[2] < s + q * P]
        U = sorted(set(L1) | set(D) | set(R2), key=lambda a: (a[2], a[1], a[0]))
        need(not (L1 & set(D)) and not (R2 & set(D)), 'cut ends')
        need(L1 | R1 <= set(U) and L2 | R2 <= set(U), 'cut ends inside the layer system')
        idx = {a: i for i, a in enumerate(U)}
        for a in D:
            need(all(b in idx for b in G.nbr[a]), 'layer equations are closed')
        rows = [{idx[b]: 1 for b in G.nbr[a]} for a in D]
        W = nullspace(rows, range(len(U)), p)
        m = match(C1, C2, q * P)
        S1 = order(C1)
        S2 = [m[a] for a in S1]
        need(S2 == order(C2), 'same order of the state at both cuts')
        thin = len((L1 | R1) & (L2 | R2))
        X = [[w[idx[a]] for a in S1] for w in W]
        Y = [[w[idx[a]] for a in S2] for w in W]
        return S1, X, Y, len(W), thin

    S1, X, Y, dW, thin = layer(G0, k0, 1)
    K = len(S1)
    rx, ry = mrank(X, p), mrank(Y, p)
    say(f'p = {p}: K = {K}, layer solutions dim W = {dW}, rank at near cut {rx}, at far cut '
        f'{ry}; atoms shared by the two cuts: {thin}')
    need(dW == rx == ry == K, 'one layer is the graph of an invertible linear map')
    T = mmul(minv(X, p), Y, p)       # row vectors: state(s+P) = state(s) T
    need(minv(T, p) is not None, 'T invertible')
    # the choice of the cut position matters: report (K, dim W, near rank, far rank) for all
    others = []
    for s in range(k0, k0 + P):
        Sx, X2, Y2, d2, _ = layer(G0, s, 1)
        others.append((s, (len(Sx), d2, mrank(X2, p), mrank(Y2, p))))
    say('by cut position, (K, dim W, near rank, far rank):',
        ', '.join(f'{s}:{v}{"" if len(set(v)) == 1 else " NOT a bijection"}' for s, v in others))
    # the same matrix from another layer of the same tube and from a longer tube
    for G, s in ((G0, k0 + (t_max - 1) * P), (H, k0 + 5 * P)):
        _, X2, Y2, d2, _ = layer(G, s, 1)
        need(d2 == K and mmul(minv(X2, p), Y2, p) == T, 'same T in every layer')
    say('T exists, is invertible, and is the same matrix for another layer and another tube')

    TN = mpow(T, N, p)
    need(TN == ident(K), 'T^N = I')
    primes = [q for q in range(2, N + 1) if N % q == 0 and all(q % r for r in range(2, q))]
    exact = all(mpow(T, N // q, p) != ident(K) for q in primes)
    say(f'T^{N} = I; exact order: {exact} (tested N/q for q = {primes})')
    # brute force confirmation of the order: walk the powers
    M, e = T, 1
    if N <= 1000:
        while M != ident(K):
            M = mmul(M, T, p)
            e += 1
        need(e == N, 'brute force order')
        say(f'brute force order of T: {e}')

    # ---- nullity mod p of G0, and of every tube length, from the two half problems
    ker = graph_kernel(G0, p)
    say(f'nullity of G0 mod {p}: {len(ker)}')
    need(len(ker) == 1, 'nullity 1 mod p')

    def half(G, s, left):
        """states at cut s of the vectors satisfying the equations on one side of the cut;
        also the number of solutions supported off the cut (lost kernel)"""
        C = cut(G, s)
        A, B = ends(C)
        D = [a for a in G.atoms if (a[2] < s) == left]
        U = sorted(set(D) | (B if left else A), key=lambda a: (a[2], a[1], a[0]))
        idx = {a: i for i, a in enumerate(U)}
        W = nullspace([{idx[b]: 1 for b in G.nbr[a]} for a in D], range(len(U)), p)
        S = order(C)
        V = [[w[idx[a]] for a in S] for w in W]
        return V, len(W) - mrank(V, p)

    s1 = k0
    s2 = k0 + t_max * P
    U1, lost1 = half(G0, s1, True)
    U2, lost2 = half(G0, s2, False)
    say(f'cap solution spaces mod {p}: near {len(U1)} (invisible at the cut: {lost1}), '
        f'far {len(U2)} (invisible: {lost2})')

    def nullity_t(M):
        """dim{(u, v): u T^t = v} with u in near space, v in far space, + invisible parts"""
        A = mmul(U1, M, p)
        return len(U1) + len(U2) - mrank(A + U2, p)
    need(nullity_t(mpow(T, t_max, p)) == 1, 'transfer count for G0')
    # compare the transfer count with direct elimination on other lengths
    M = ident(K)
    direct_ok = []
    for t in range(0, 2 * t_max + 3):
        G = Fullerene(c + '6' * (L0 + (t - t_max) * P) + c[::-1])
        direct_ok.append(nullity_t(M) == len(graph_kernel(G, p)))
        M = mmul(M, T, p)
    say(f'transfer formula for the nullity mod {p} agrees with direct elimination for tubes of '
        f'0..{2 * t_max + 2} layers: {all(direct_ok)}')
    need(all(direct_ok), 'transfer formula')
    if N <= 1000 or big:
        good_t, M = [], ident(K)
        for t in range(N):
            if t % 3 == t_max % 3 and nullity_t(M) == 1:
                good_t.append(t)
            M = mmul(M, T, p)
        need(t_max % N in good_t, 'G0 residue')
        say(f'residues t mod {N} with t = t0 mod 3 and nullity 1 mod {p}: {len(good_t)} of '
            f'{N // 3 if N % 3 == 0 else N}')

    # ---- integer kernel vector and equal states three layers apart
    nl, x0 = exact_nut(G0)
    need(nl == 1 and x0 is not None and all(x0.values()), 'integer kernel vector of G0')
    say(f'G0: integer kernel vector, A x = 0 exactly, no zero entry; entries '
        f'{min(x0.values())}..{max(x0.values())}, |x| values {sorted(set(map(abs, x0.values())))[:12]}')
    pairs = []
    for q in range(1, t_max + 1):
        for s in range(k0, end - q * P + 1):
            m = match(cut(G0, s), cut(G0, s + q * P), q * P)
            if all(x0[a] == x0[b] for a, b in m.items()):
                pairs.append((s, q))
    say(f'cuts (s, s + qP) with equal integer states, as (s, q): {pairs}')
    need(any(q == 3 for _, q in pairs), 'equal states 3 layers apart')
    s3 = next(s for s, q in pairs if q == 3)

    def splice(G, copies):
        """vector on the tube with 3*copies more layers, from x0 by repeating faces s3..s3+3P-1"""
        per = 3 * P
        y = {}
        for a in G.atoms:
            m = a[2]
            if m < s3:
                d = 0
            elif m < s3 + per * (copies + 1):
                d = (m - s3) // per * per
            else:
                d = copies * per
            y[a] = x0[shift(a, -d)]
        return y

    for r in (1, 2, 7):
        G = Fullerene(c + '6' * (L0 + 3 * P * r) + c[::-1])
        y = splice(G, r)
        need(all(sum(y[b] for b in G.nbr[a]) == 0 for a in G.atoms) and all(y.values()),
             'spliced vector')
    say('spliced vectors are exact kernel vectors without zero on the tubes 3, 6, 21 layers longer')

    # ---- frustration
    f = frustration(G0)
    say(f'G0 frustration {f[0]}; largest distance inside a cap {f[1]}, smallest across {f[2]}, '
        f'cheapest pairing with a crossing pair {f[3]}, without {f[4]}')
    need(f[0] == k, 'frustration of G0')
    j = 0
    vals = []
    while True:
        G = Fullerene(c + '6' * (L0 + j * P) + c[::-1])
        g = frustration(G)
        vals.append(g[0])
        if g[2] > max(k, g[1]) + 1:
            break
        j += 1
    say(f'frustration for 0..{j} further layers: {vals}; in the last one caps are {g[2]} apart')
    need(set(vals) == {k}, 'frustration constant until the caps are far apart')
    # balls of radius ceil(max/2) round the pentagons see no difference
    far = max(max(G0.face_dist(u, (f[1] + 1) // 2)) for u in range(len(c)) if c[u] == '5')
    say(f'faces within {(f[1] + 1) // 2} of a near pentagon in G0 have label <= {far} '
        f'(far cap starts at {end})')
    need(far < end - 1, 'cap distances do not feel the tube length')
    rev = {i: nf - 1 - i for i in range(nf)}
    mirror = all({rev[v] for v in G0.fadj[u]} == set(G0.fadj[rev[u]]) for u in range(nf))
    near = min(min(G0.face_dist(u, (f[1] + 1) // 2)) for u in range(end, nf)
               if G0.spiral[u] == '5')
    say(f'reading the labels backwards is an automorphism of G0: {mirror}; faces within '
        f'{(f[1] + 1) // 2} of a far pentagon have label >= {near}')
    need(near > k0, 'far cap distances do not feel the tube length')
    # Adjacent labels differ by at most Delta, for every tube length (periodicity), so a path
    # between the caps has at least (L + 1) / Delta steps and two of them cost more than k.
    Dl = max(abs(u - v) for X in (G0, H) for u in range(X.nf) for v in X.fadj[u])
    say(f'adjacent face labels differ by at most {Dl}: a crossing pair costs at least '
        f'{-(-(L0 + 1) // Dl)} for every L >= L0, two cost {2 * -(-(L0 + 1) // Dl)} > {k}')
    need(2 * -(-(L0 + 1) // Dl) > k, 'crossing pairings are too expensive for every L >= L0')
    say(f'frustration of G0 straight from the definition (2-colourings): {frustration_direct(G0)}')
    need(frustration_direct(G0) == k, 'frustration from the definition')

    # ---- listed sizes, exactly
    for n in cl['listed']:
        G = G_of(n)
        nl, x = exact_nut(G)
        fr = frustration(G)[0]
        extra = ''
        if n <= 500:
            extra = f', nullity over Q by exact fractions {graph_nullity_Q(G)}'
        ok = nl == 1 and all(x.values())
        say(f'listed {n}: layers t = t0 {(n - cl["n0"]) // (2 * P):+d}, nullity {nl}{extra}, '
            f'nut {ok}, frustration {fr}')
        need(ok and (not extra or extra.endswith(' 1')), f'listed size {n} is a nut')

    if big:
        n1 = cl['n0'] + cl['step']
        G = G_of(n1)
        say(f'r = 1 member: {len(G.atoms)} atoms, genuine fullerene')
        y = splice(G, cl['step'] // (2 * P) // 3)
        need(all(sum(y[b] for b in G.nbr[a]) == 0 for a in G.atoms) and all(y.values()),
             'spliced vector on the r = 1 member')
        say('spliced integer vector: A x = 0 exactly, no zero entry')
        nb = banded_nullity(G, p)
        say(f'nullity mod {p} by banded elimination of the whole matrix: {nb}; '
            f'frustration {frustration(G)[0]}')
        need(nb == 1, 'r = 1 nullity')
    say(f'ALL CHECKS PASSED for {name}')


def banded_nullity(G, p):
    import numpy as np
    idx = {a: i for i, a in enumerate(G.atoms)}
    n = len(idx)
    bw = max(abs(idx[a] - idx[b]) for a in G.atoms for b in G.nbr[a])
    W = 2 * bw + 1
    piv = {}
    rank = 0
    for i, a in enumerate(G.atoms):
        r = np.zeros(W, dtype=np.int64)      # columns i-bw .. i+bw
        for b in G.nbr[a]:
            r[idx[b] - i + bw] = 1
        base = i - bw
        for o in range(W):
            if r[o]:
                q = piv.get(base + o)
                if q is None:
                    piv[base + o] = r[o:] * pow(int(r[o]), -1, p) % p
                    rank += 1
                    break
                m = min(len(q), W - o)
                r[o:o + m] = (r[o:o + m] - r[o] * q[:m]) % p
        piv.pop(base - 1, None)
    return n - rank


if __name__ == '__main__':
    names = [a for a in sys.argv[1:] if a in CLAIMS] or list('ABC')
    for nm in names:
        check(nm, '--big' in sys.argv)
