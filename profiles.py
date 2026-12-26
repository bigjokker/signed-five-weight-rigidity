"""Exact first profiles of the difference of two theta series.

The free coordinates of a term may move along their own lists of absolute
values. The others are fixed. A head is the current tuple before any move.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from heapq import heappop, heappush
from itertools import combinations, product
from math import gcd, isqrt
from pathlib import Path
import sys

if __name__ == "__main__" or sys.flags.isolated:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
from bases import PERIOD, RANGE, require


def dot(a, b):
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2] + a[3]*b[3] + a[4]*b[4]


def model_points():
    for x in range(16):
        for y, z, w in product(range(x % 4, 16, 4), repeat=3):
            for s in range(x % 2, 4, 2):
                if (x-y+z-w-4*(x-s)) % 16 == 0:
                    yield (x, y, z, w, s)


def points(H):
    # The period basis itself is triangular in this Hermite basis.
    rows = tuple(zip(*H))
    ranges = [range(PERIOD[j]//H[j][j]) for j in RANGE]
    for u in product(*ranges):
        yield tuple(dot(u, col) % p for col, p in zip(rows, PERIOD))


def folded(items):
    found = set(items)
    require(len(found) == 512, "residue count")
    result = Counter()
    for x in found:
        a = tuple(min(v, p-v) for v, p in zip(x, PERIOD))
        result[a] += 1 << sum(2*v == p for v, p in zip(a, PERIOD))
    return result


def difference(H, reference):
    signed = reference.copy()
    signed.subtract(folded(points(H)))
    return tuple(sorted((x, c) for x, c in signed.items() if c))


def ratios(rays):
    """Horizontal pairs whose positive weight ratio is fixed on the cone."""
    for i, j in combinations(range(4), 2):
        w = next(r for r in rays if r[i])
        if not w[j]:
            continue
        d = gcd(w[i], w[j])
        a, b = w[i]//d, w[j]//d
        if a*b in (3, 7, 15) and all(v[i]*b == v[j]*a for v in rays):
            yield i, j, a, b


def pair_cancels(scores, a, b):
    """Is the signed mass exhausted by odd-to-even norm-preserving moves?"""
    d = 2 if a*b == 3 else 4
    h = isqrt(d*d - a*b)
    require(a*b + h*h == d*d and h, "bad reflection")

    def mass(x, y):
        u, v = abs((x+8) % 16 - 8), abs((y+8) % 16 - 8)
        return scores.get((u, v), 0) * (1 + (u == 0)) * (1 + (v == 0))

    def certify(f):
        # Work in divided coordinates. A d * (16 / f) translation fixes
        # both masses, integrality, and parity before and after the map.
        modulus = d * (16//f)
        for x, y in product(range(modulus), repeat=2):
            value = mass(f*x, f*y)
            if x % 2:
                if value:
                    moves = sum((t*x+b*y) % (2*d) == 0 and (a*x-t*y) % d == 0
                                for t in (-h, h))
                    if moves != 1:
                        return False
            else:
                # Read the same involution backwards to recover each source.
                for t in (-h, h):
                    u, v = t*x + b*y, a*x - t*y
                    if u % (2*d) == d and v % d == 0:
                        value += mass(f*(u//d), f*(v//d))
                if value:
                    return False
        return True

    for f in (1, 2, 4):
        if all(x % f == y % f == 0 for x, y in scores) and certify(f):
            return True
    return False


def cancel(terms, ratio):
    """Partition by the three untouched coordinates. Test each part."""
    i, j, a, b = ratio

    def fixed(x):
        return tuple(x[k] for k in RANGE if k not in (i, j))

    blocks = defaultdict(dict)
    for x, c in terms:
        blocks[fixed(x)][x[i], x[j]] = c
    remove = {key for key, table in blocks.items() if pair_cancels(table, a, b)}
    if not remove:
        return terms
    return tuple((x, c) for x, c in terms if fixed(x) not in remove)


@lru_cache(maxsize=2048)
def advance(x, period):
    delta = (-2*x) % period
    return x + (delta or period)


def dominated(cost, earlier, rays):
    """Strict for every positive weight, even on the boundary?"""
    if not all(x <= y for x, y in zip(earlier, cost)):
        return False
    # The equalities alone must be unable to cover all five coordinates.
    tied = [r for r, a, b in zip(rays, earlier, cost) if a == b]
    return any(all(not v[i] for v in tied) for i in RANGE)


def frontier(terms, rays, *, limit=15000):
    """A necessary list of first profiles, grouped with signed counts."""
    equal = [(i, j) for i, j in combinations(range(4), 2)
             if all(r[i] == r[j] for r in rays)]
    heap, piles, keep = [], {}, []

    def add(x, free, count):
        # Any permutation within a block of equal horizontal weights preserves
        # the entire product if the free/fixed labels move as well.
        if equal:
            x = list(x)
            for i, j in equal:
                a, b = (free >> i) & 1, (free >> j) & 1
                if (x[i], a) > (x[j], b):
                    x[i], x[j] = x[j], x[i]
                    if a != b:
                        free ^= (1 << i) | (1 << j)
            x = tuple(x)
        square = tuple(v*v for v in x)
        p = tuple(dot(r, square) for r in rays)
        if p not in piles:
            piles[p] = Counter()
            heappush(heap, (sum(p), p))
        piles[p][x, free] += count

    for x, c in terms:
        add(x, 31, c)
    expansions = 0
    while heap:
        _, p = heappop(heap)
        pile = piles.pop(p)
        if any(dominated(p, q, rays) for q, _, _ in keep):
            continue
        total = sum(pile.values())
        if total:
            x = next(iter(pile))[0]
            keep.append((p, total, tuple(v*v for v in x)))
            if len(rays) == 1:
                break
            continue
        live = [(x, mask, c) for (x, mask), c in pile.items() if c]
        if not live:
            continue
        expansions += 1
        require(expansions <= limit, "unfinished expansion", rays)
        common = 0
        for i in RANGE:
            if all((mask >> i) & 1 and x[i] == live[0][0][i] for x, mask, c in live):
                common |= 1 << i
        # All terms advancing only common entries cancel. The remainder
        # is partitioned by the greatest other index that advances.
        for x, free, c in live:
            for i in reversed(RANGE):
                if (free & ~common) & (1 << i):
                    step = advance(x[i], PERIOD[i])
                    y = x[:i] + (step,) + x[i+1:]
                    add(y, free, 2*c if x[i] == 0 else c)
                    free ^= 1 << i
    require(keep, "no nonzero profile and no isometry", rays)
    return keep, expansions
