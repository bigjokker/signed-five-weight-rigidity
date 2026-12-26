"""Literal lower examples for the least local cutoff in ranks two, three and four (standard library only).

    python -I -B ranks.py
    python -I -B ranks.py --case 4 41

For every allowed (r, D) and rank n in {2, 3, 4} the program builds the lower example named in the appendix and
checks exactly: integral and positive definite of rank n; vectors A and B with Q(A) = 16, Q(B) = rD, B pairing into
DZ, both primitive at two; the counts agree with the binary model K through T_n - 1; and no vector of norm 16 that
is primitive at two is perpendicular to B. This proves T_n >= the printed value. The upper bounds are proofs in the
appendix and are not tested here. It does not import the other programs of this folder. Ends with PASS.
"""
import argparse
from fractions import Fraction
from math import isqrt
import sys


def table(r, D):
    """Theorem 5 (rank five)."""
    c = (D + 8) // 16
    d = abs(D - 16 * c)
    t = r * D + 16 * c * c - 2 * c * D
    if r == 16:
        return 220 if D == 15 else (0 if D == 255 else t)
    if D in (1, 3):
        return {1: 9, 3: 14}[D]
    if D <= 39:
        return t - max(0, d - 4)
    return 61 if D == 41 else t


def rank_table(n, r, D):
    """The appendix: least cutoff for rivals of rank n."""
    eta = 1 if r == 16 else 2
    c = (D + 8) // 16
    t = r * D + 16 * c * c - 2 * c * D
    if n >= 4:
        return table(r, D)
    if n == 3:
        return {(4, 1): 8, (4, 3): 12, (4, 41): 59, (4, 43): 57}.get((r, D), table(r, D))
    if n == 2:
        return {(16, 1): 8, (16, 3): 10, (16, 255): 0, (4, 1): 5}.get((r, D), min(D + eta * eta, t))
    raise ValueError(n)


def pad(G, extra):
    n = len(G)
    out = [row + [0] * len(extra) for row in G]
    for k, e in enumerate(extra):
        out.append([0] * n + [e if j == k else 0 for j in range(len(extra))])
    return out


def example(n, r, D):
    """(Gram, A, B) of the lower example of rank n, or None when the cutoff is zero."""
    T = rank_table(n, r, D)
    if T == 0:
        return None
    eta = 1 if r == 16 else 2
    M = max(T, 16) + 1
    if n == 2:
        if (r, D) == (16, 1):
            return [[2, 0], [0, 16]], (0, 1), (0, 1)
        if (r, D) == (16, 3):
            return [[4, 1], [1, 10]], (1, 1), (1, 2)
        return [[16, D], [D, r * D]], (1, 0), (0, 1)
    if n == 3 and r == 4 and D in (1, 3, 41, 43, 45):
        if D == 1:
            return [[4, 0, 0], [0, 5, 1], [0, 1, 5]], (1, 1, 1), (1, 0, 0)
        if D == 3:
            return [[7, 1, 3], [1, 7, 0], [3, 0, 12]], (1, 1, 0), (0, 0, 1)
        return [[16, 8, D], [8, D + 4, 0], [D, 0, 4 * D]], (1, 0, 0), (0, 0, 1)
    first = (r == 16 and D <= 253) or (r == 4 and 5 <= D <= 39)
    if first:
        p = 1 if (r, D) == (16, 15) else 0
        G = [[16, 4 * eta, D], [4 * eta, D + eta * eta, p * D], [D, p * D, r * D]]
        G = pad(G, [M] * (n - 3))
        return G, (1, 0, 0) + (0,) * (n - 3), (0, 0, 1) + (0,) * (n - 3)
    # r = 4 and D in {1, 3, 41, 43, 45} (rank four) or D >= 47 (ranks three and four)
    f = D + 4 if D in (1, 3, 41, 43, 45) else M
    G = pad([[16, D], [D, 4 * D]], ([f, f] if n == 4 else [M])[: n - 2])
    return G, (1, 0) + (0,) * (n - 2), (0, 1) + (0,) * (n - 2)


def ldl(G):
    n = len(G)
    L = [[Fraction(0)] * n for _ in range(n)]
    d = [Fraction(0)] * n
    for i in range(n):
        for j in range(i):
            L[i][j] = (G[i][j] - sum(L[i][k] * L[j][k] * d[k] for k in range(j))) / d[j]
        d[i] = G[i][i] - sum(L[i][k] ** 2 * d[k] for k in range(i))
        if d[i] <= 0:
            raise ValueError('not positive definite')
    return L, d


def vectors(G, N):
    """All nonzero integer vectors x with x G x^t <= N (exact)."""
    n = len(G)
    L, d = ldl(G)
    out = []
    x = [0] * n

    def rec(i, rem):
        if i < 0:
            if any(x):
                out.append(tuple(x))
            return
        c = -sum(L[k][i] * x[k] for k in range(i + 1, n))
        span = isqrt(int(rem / d[i])) + 2 if rem > 0 else 1
        base = int(c)
        for a in range(base - span, base + span + 1):
            q = d[i] * (a - c) ** 2
            if q <= rem:
                x[i] = a
                rec(i - 1, rem - q)
        x[i] = 0
    rec(n - 1, Fraction(N))
    return out


def ip(G, a, b):
    return sum(G[i][j] * a[i] * b[j] for i in range(len(G)) for j in range(len(G)))


def kcounts(r, D, N):
    eta = 1 if r == 16 else 2
    out = {}
    lim = int(N ** 0.5) + 1
    for x in range(-lim, lim + 1):
        for y in range(-lim, lim + 1):
            q = x * x + D * y * y
            if 0 < q <= N and (x - eta * y) % 4 == 0:
                out[q] = out.get(q, 0) + 1
    return out


def check(n, r, D):
    T = rank_table(n, r, D)
    ex = example(n, r, D)
    if ex is None:
        return dict(n=n, r=r, D=D, T=T, example=None)
    G, A, B = ex
    dim = len(G)
    assert dim == n and all(G[i][j] == G[j][i] for i in range(n) for j in range(n)), (n, r, D)
    ldl(G)
    e = [tuple(1 if k == i else 0 for k in range(n)) for i in range(n)]
    ok = ip(G, A, A) == 16 and ip(G, B, B) == r * D and all(ip(G, B, v) % D == 0 for v in e)
    ok = ok and any(a % 2 for a in A) and any(b % 2 for b in B)
    N = max(T - 1, 16)
    vs = vectors(G, N)
    cy = {}
    for v in vs:
        q = ip(G, v, v)
        cy[q] = cy.get(q, 0) + 1
    ck = kcounts(r, D, N)
    agree = all(cy.get(q, 0) == ck.get(q, 0) for q in range(1, T))
    perp = [v for v in vs if ip(G, v, v) == 16 and any(a % 2 for a in v) and ip(G, v, B) == 0]
    res = dict(n=n, r=r, D=D, T=T, rank5=table(r, D), hypotheses=ok, agree_below_T=agree,
               primitive_perpendicular_16=len(perp))
    res['ok'] = ok and agree and not perp
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--case', nargs=2, type=int, metavar=('r', 'D'))
    a = ap.parse_args()
    cases = [(16, D) for D in range(1, 256, 2)] + [(4, D) for D in range(1, 64, 2)]
    if a.case:
        if tuple(a.case) not in cases:
            ap.error('r must be 16 or 4 and D odd with 1 <= D < 16r')
        cases = [tuple(a.case)]
    bad, changed = [], {2: 0, 3: 0}
    for r, D in cases:
        for n in (2, 3, 4):
            z = check(n, r, D)
            if a.case:
                print(z)
            if z.get('example') is None and 'ok' not in z:
                continue
            if not z['ok']:
                bad.append(z)
            if n < 4 and z['T'] != z['rank5']:
                changed[n] += 1
    if a.case:
        print('PASS' if not bad else 'FAILED')
        sys.exit(1 if bad else 0)
    print('cases', len(cases), 'ranks 2, 3, 4; entries below the rank-five value: rank 2',
          changed[2], 'rank 3', changed[3])
    print('rank three exceptions', [(r, D, rank_table(3, r, D), table(r, D)) for r, D in cases
                                    if rank_table(3, r, D) != table(r, D)])
    print('rank two exceptions', [(r, D, rank_table(2, r, D)) for r, D in [(16, 1), (16, 3), (16, 255), (4, 1)]])
    if bad:
        print('FAILED', bad[:5])
        sys.exit(1)
    print('PASS')


if __name__ == '__main__':
    main()
