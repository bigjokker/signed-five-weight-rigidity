"""Independent small calculations for the signed model, using coordinates.

python -I -B examples.py

No use of the lists of Hermite forms, suggested maps or cone procedures.
"""
from itertools import combinations, permutations, product
from math import prod, isqrt
from collections import Counter


def need(test, *label):
    if not test:
        raise ArithmeticError(label)


def parameters(m):
    v = m[:4]
    if sum(t % 4 == 1 for t in v) != 2 or sum(v) % 8 != 4:
        return None
    eps = (sum(v) + 4*m[4])//8 % 2
    return tuple((1 if (x-v[0]) % 4 == 0 else -1) for x in v), eps


def model_rows(sign, eps):
    z, a, b, c = sign
    need(z == 1 and sum(sign) == 0)
    return [(1, 1, 1, 1+4*c*eps, 1), (0, 4, 0, -4*c*a, 0),
            (0, 0, 4, -4*c*b, 0), (0, 0, 0, -8*c, 2), (0, 0, 0, 16, 0)]


def inside(x, sign, eps):
    t = sum(v*s for v, s in zip(x, sign))
    return (all((v-x[0]) % 4 == 0 for v in x[:4])
            and (x[4]-x[0]) % 2 == 0
            and (t-4*((1+eps)*x[0]-x[4])) % 16 == 0)


def determinant(R):
    return sum((-1)**sum(i > j for i, j in combinations(p, 2))
               * prod(row[j] for row, j in zip(R, p))
               for p in permutations(range(len(R))))


def gram16(rows, m):
    w = (*m[:4], 4*m[4])
    return [[sum(a*b*c for a,b,c in zip(u,v,w)) for v in rows] for u in rows]


def check_residues():
    odds = range(1, 16, 2)
    models = set()
    labels = set()
    n = 0
    for m in product(odds, repeat=5):
        spec = parameters(m)
        if spec is None:
            continue
        n += 1
        models.add(spec)
        rows = model_rows(*spec)
        need(all(t % 16 == 0 for v in gram16(rows, m) for t in v), "inner product", m)
        sign, eps = spec
        for u in odds:
            reversed_weights = tuple(u*pow(t, -1, 16) % 16 for t in m)
            need(parameters(reversed_weights) == (sign, 1-eps), "full reversal", m)
        if not eps:
            choices = [(i,j,k,l) for i,j,k,l in permutations(range(4))
                       if sign[i] == sign[k] and (m[i] + m[j]) % 8 == 0]
            need(choices, "order", m)
            for order in choices:
                scale = pow(m[order[0]], -1, 16)
                labels.add(tuple(m[i]*scale % 16 for i in order)+(4*m[4]*scale % 16,))

    nt = 0
    for sign, eps in models:
        rows = model_rows(sign, eps)
        need(abs(determinant(rows)) == 512 and all(inside(x, sign, eps) for x in rows))
        for i, period in enumerate((16, 16, 16, 16, 4)):
            x = [0]*5
            for k in range(1, period+1):
                x[i] = k
                need(inside(x, sign, eps) == (k == period), "period")
        for order in permutations(range(4)):
            flip = sign[order[0]]
            new_sign = tuple(flip*sign[i] for i in order)
            for x in rows:
                new_x = tuple(x[i] for i in order) + ((flip if eps else 1)*x[4],)
                need(inside(new_x, new_sign, eps), "horizontal order")
        for a in product(range(4), repeat=4):
            # The fifth multiplier can be replaced by 1 mod 4.
            nu = (eps + sum(a)) % 2
            adjust = (eps + sum(s*t for s, t in zip(sign, a)) - nu) % 4
            need(adjust in (0, 2))
            for x in rows:
                y = tuple(x[i]*(1+4*a[i]) for i in range(4)) + ((1-adjust)*x[4],)
                need(inside(y, sign, nu), "vertical sign")
            nt += 1

    need((n, len(labels), len(models), nt) == (6144, 16, 6, 1536))
    print("Admissible residues", n, "labels", len(labels), "unit changes", nt)


def count(m, H=None, cutoff=35):
    """Two independent membership rules inside the same finite ellipse."""
    sign, eps = parameters(m)
    weights = (*m[:4], 4*m[-1])
    result = Counter()
    x = [0]*5
    def advance(i, budget):
        if i == 5:
            if H is None and not inside(x, sign, eps):
                return
            value, rem = divmod(16*cutoff-budget, 16)
            need(not rem, "integrality", x)
            result[value] += 1
            return
        # H is upper triangular. The current row coefficient is fixed by x_i.
        d = isqrt(budget//weights[i])
        if H is not None:
            mod = H[i][i]
            residue = sum(z[j]*H[j][i] for j in range(i))
            lo = -d + (residue+d) % mod
        elif i:
            mod = 4 if i < 4 else 2
            lo = -d+(x[0]+d) % mod
        else:
            lo, mod = -d, 1
        for t in range(lo, d+1, mod):
            x[i] = t
            if H is not None:
                z[i] = (t-residue)//mod
            advance(i+1, budget-t*t*weights[i])
    z = [0]*5
    advance(0, 16*cutoff)
    return result


def check_examples():
    H = [(1,1,1,1,1), (0,4,3,7,3), (0,0,4,4,0), (0,0,0,8,2), (0,0,0,0,4)]
    U = [(1,1,1,1,1), (0,4,4,0,0), (0,0,4,4,0), (0,0,8,0,-2), (0,0,0,0,4)]
    B = [(-1,-1,-1,-1,-1), (-7,-3,-4,0,0), (0,0,-4,-4,0), (0,0,-8,0,2), (0,0,0,0,-4)]
    need(all(abs(determinant(R)) == 512 for R in (H,U,B)))
    for x in B:
        y = list(x)
        for i, v in enumerate(H):
            q, r = divmod(y[i], v[i])
            need(not r, "basis containment")
            y = [a-q*b for a,b in zip(y,v)]
    for i in range(5):
        # Testing a basis for the weight hyperplane proves the linear identities.
        if i == 1:
            continue
        m = [0]*5
        m[i] = 1
        m[1] = 7*m[0]
        need(gram16(B, m) == gram16(U, m), "basis map")
    first, second = (1,7,9,11,1), (1,23,9,11,1)
    for m in (first,second):
        need(all(inside(x, *parameters(m)) for x in U))
        need(all(v % 16 == 0 for row in gram16(H,m) for v in row))
    need(count(first) == count(first, H), "matched example")
    a, b = count(second), count(second,H)
    e = min(t for t in a.keys() | b.keys() if a[t] != b[t])
    need((e,a[e],b[e]) == (5,6,2), "different example")
    print("First difference after changing 7 to 23", e, a[e], b[e])

    m = (7,21,3,13,21)
    rows = [(1,1,1,1,1),(4,0,-4,0,0),(2,-2,2,-2,0),(0,0,4,4,0),(2,2,6,-2,0)]
    need(abs(determinant(rows)) == 512 and all(inside(x,*parameters(m)) for x in rows))
    M = [[16,2,-6,8,6],
         [2,20,4,-6,-2],
         [-6,4,22,-10,4],
         [8,-6,-10,32,-4],
         [6,-2,4,-4,34]]
    need(gram16(rows,m) == [[8*t for t in row] for row in M])
    values = count(m)
    pairs = sorted(t for t in values if t for _ in range(values[t]//2))[:36]
    target = [8, 10, 11, 13] + [16]*3 + [17]*4 + [18, 19] + [20]*3 + [22]
    target += [23]*3 + [24] + [25]*5 + [27, 28] + [29]*6 + [30, 31]
    need(pairs == target, "lengths")
    print("Five-weight example, first 36 pairs", pairs)
    print("PASS")


if __name__ == "__main__":
    check_residues()
    check_examples()
