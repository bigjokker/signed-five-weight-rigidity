"""Finite data for the five-axis argument. Uses integer arithmetic only.

An upper triangular row Hermite basis has positive diagonal entries. Above
each pivot the entries in that column belong to [0, pivot). The five
coordinate weights in this file are (m0, m1, m2, m3, 4*m4), in units 16Q.
"""
from collections import defaultdict
from itertools import combinations_with_replacement, product
from pathlib import Path

RANGE = range(5)
PERIOD = (16, 16, 16, 16, 4)
SIGNS = tuple(t + (1,) for t in product((1, -1), repeat=4))
UNIT = tuple(tuple(int(i == j) for i in RANGE) for j in RANGE)
MODEL = ((1, 1, 1, 1, 1),
         (0, 4, 4, 0, 0),
         (0, 0, 4, 4, 0),
         (0, 0, 8, 0, -2),
         (0, 0, 0, 0, 4))


def require(ok, *issue):
    if not ok:
        raise ArithmeticError(*issue)


def labels():
    # Normalise the first entry. Exhaust all 16 possibilities before
    # taking a transversal for the simultaneous exchange (01)(23).
    raw = set()
    for a, b, c in product(range(1, 16, 2), repeat=3):
        if (a+1) % 8 == 0 and b % 4 == 1 and c % 4 == 3:
            h = (-1-a-b-c) % 16
            if h in (4, 12):
                raw.add((1, a, b, c, h))
    require(len(raw) == 16, "label count")
    for w in sorted(raw):
        z = tuple(w[i] * pow(w[1], -1, 16) % 16 for i in (1, 0, 3, 2, 4))
        require(z in raw and (w[2]-z[2]) % 8 == 4, "label symmetry", w)
        if w[2] % 8 == 1:
            yield w


def contains(basis, v):
    """Membership in a row lattice on the final len(basis) coordinates."""
    x = list(v)
    for i, row in enumerate(basis, 5-len(basis)):
        q, rem = divmod(x[i], row[i])
        if rem:
            return False
        for j in range(i, 5):
            x[j] -= q*row[j]
    return not any(x)


def sign_form(H, signs):
    """Reduce signed columns to row Hermite form using only row operations."""
    result = []
    for i in reversed(RANGE):
        x = [c * s * signs[i] for c, s in zip(H[i], signs)]
        for j, row in enumerate(result, i+1):
            q = x[j] // row[j]
            for k in range(j, 5):
                x[k] -= q*row[k]
        result.insert(0, tuple(x))
    return tuple(result)


def entry(x, y, w):
    return sum(i*j*k for i, j, k in zip(x, y, w))


def extensions(w):
    """Generate from the last row up, without quotienting by signs."""
    def extend(lower, budget):
        i = 4-len(lower)
        if i < 0:
            require(budget == 0, "wrong index")
            yield lower
            return
        tails = [range(v[j]) for j, v in enumerate(lower, i+1)]
        period = tuple(PERIOD[i]*t for t in UNIT[i])
        # Earlier coordinates each supply at most four powers of two.
        for e in range(max(0, budget-4*i), min(budget, 4 if i < 4 else 2)+1):
            for tail in product(*tails):
                x = (0,)*i + (2**e,) + tail
                if entry(x, x, w) % 16 or any(entry(x, y, w) % 16 for y in lower):
                    continue
                sub = (x,) + lower
                if contains(sub, period):
                    yield from extend(sub, budget-e)

    yield from extend((), 9)


def inventory():
    """Do not use any data file to choose the lattices to test."""
    result = defaultdict(list)
    for w in labels():
        orientations = set(extensions(w))
        require(len(orientations) == 723, "oriented count", w)
        left = set(orientations)
        count = 0
        while left:
            rep = min(left)
            orbit = {sign_form(rep, s) for s in SIGNS}
            require(orbit <= left and rep in orbit, "sign orbit", rep)
            left.difference_update(orbit)
            result[rep].append(w)
            count += 1
        require(count == 103, "orbit count", w)
    require(len(result) == 225 and sum(map(len, result.values())) == 824,
            "total lattice or label count")
    return {H: tuple(result[H]) for H in sorted(result)}


def determinant(B):
    """Integer expansion in the sparsest row. Dimension at most five."""
    if not B:
        return 1
    i = max(range(len(B)), key=lambda j: B[j].count(0))
    rest = B[:i] + B[i+1:]
    return sum((-1)**(i+j) * v * determinant(tuple(x[:j]+x[j+1:] for x in rest))
               for j, v in enumerate(B[i]) if v)


def map_equations(H, B):
    """B is a proposed image of the five model rows, in physical coordinates."""
    require(all(contains(H, x) for x in B), "proposed row outside H", H, B)
    require(abs(determinant(B)) == 512, "rows do not form a basis", B)
    equations = set()
    for i, j in combinations_with_replacement(RANGE, 2):
        row = tuple(B[i][k]*B[j][k]-MODEL[i][k]*MODEL[j][k] for k in RANGE)
        if any(row):
            equations.add(row)
    return tuple(sorted(equations))


def read_maps(family, path=None):
    """Each map gives a list of equations for the weight vector."""
    if path is None:
        path = Path(__file__).with_name("maps.txt")
    bank = {H: [] for H in family}
    visited = set()
    for line in path.read_text(encoding="ascii").splitlines():
        if not line or line.startswith("#"):
            continue
        a, b = line.split("|")
        x, y = tuple(map(int, a.split())), tuple(map(int, b.split()))
        require(len(x) == 15 and len(y) == 25, "matrix dimensions")
        it = iter(x)
        H = tuple((0,)*i + tuple(next(it) for _ in range(5-i)) for i in RANGE)
        B = tuple(y[5*i:5*i+5] for i in RANGE)
        require(H in family and (H, B) not in visited, "key or duplicate", H, B)
        visited.add((H, B))
        bank[H].append(map_equations(H, B))
    require(len(visited) == 414, "basis count")
    return bank


if __name__ == "__main__":
    lattices = inventory()
    hints = read_maps(lattices)
    print("Eight labels, 723 oriented lattices and 103 sign orbits per label")
    print("Distinct lattices", len(lattices))
    print("Proposed bases checked", sum(map(len, hints.values())))
    print("PASS")
