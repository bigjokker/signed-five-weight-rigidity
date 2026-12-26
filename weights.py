"""Build an integral Gram and test the sufficient conditions of the manuscript.

    python -I -B weights.py 1 7 257 771 263
    python -I -B weights.py 7 21 3 13 21 --json
    python -I -B weights.py 1 1 255 1083 19 --audit

Slots are numbered from zero. A failed test is inconclusive. Conclusions concern integral rivals, that is
lattices with B(X,X) in Z and the full ordinary theta series of the model.
"""
import argparse
from itertools import combinations, permutations, product
from functools import lru_cache
import json
from math import gcd, lcm, prod
from pathlib import Path
import sys

if __package__:
    from . import examples
    from .threshold import threshold
else:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import examples
    from threshold import threshold

R = (16, 16, 16, 16, 4)
SLOTS = range(5)
UNITS = ("n, T and the first outside norm are squared norms in the model transformed at slot i "
         "(weights divided by their common divisor, then reversed at m_i); the Gram matrix uses the input weights")


def distances(m):
    return tuple(tuple(a*b//gcd(a,b)**2 for a in m) for b in m)


@lru_cache(maxsize=None)
def residues(sign, eps):
    """One minimum in each coset modulo the five axial periods."""
    ans = []
    for q in range(4):
        for offsets in product(range(4), repeat=4):
            h = tuple(q+4*t for t in offsets)
            last = ((1+eps)*q-sum(a*b for a,b in zip(h,sign))//4)%4
            v = h+(last,)
            if last%2 != q%2:
                continue
            examples.need(examples.inside(v,sign,eps),"residue",v)
            ans.append(tuple(min(x,k-x) for x,k in zip(v,R)))
    examples.need(len(ans)==512, "wrong residue count")
    return tuple(ans)


def gap(n, i, j):
    """G: the least squared norm off the section on slots i and j of the model with weights n."""
    other = [l for l in SLOTS if l not in (i,j)]
    best = min(R[l]*n[l] for l in other)
    a,b,c,d,e = n
    for v in residues(*examples.parameters(n)):
        if any(v[l] for l in other):
            x,y,z,t,u = v
            q,r = divmod(a*x*x+b*y*y+c*z*z+d*t*t+4*e*u*u, 16)
            examples.need(r==0, "nonintegral norm")
            best = min(best, q)
    return best


def plane(n, i, j):
    """The order (i, j) in the model transformed at slot i (n[i] == 1). None unless allowed (G > T, strict)."""
    if i == 4:
        return None
    d = n[j]
    t = threshold(R[j], d)
    g = gap(n,i,j)
    if g <= t:
        return None
    # Forced-angle rule (Section 18): every choice of the two primitive divided axes is perpendicular.
    fixed = d not in (1,3,7,15,255) if j<4 else (d>=5 or g>16)
    return dict(i=i,j=j,D=d,n=n,eta=2 if j==4 else 1,T=t,gap=g,
                rule="forced" if fixed else "replace")


def pair_tests(d, slots):
    """Corollary 6: each of the six pairs passes one test; the order of the slots is constructed, not searched."""
    pairs = []
    for a,b in combinations(slots,2):
        D = d[a][b]
        if D > R[a]*R[b]:
            pairs.append(dict(pair=(a,b),D=D,test="separated"))
            continue
        if a<4 and b<4 and D == 255:
            pairs.append(dict(pair=(a,b),D=D,test="255"))
            continue
        options = [plane(d[i],i,j) for i,j in [(a,b),(b,a)] if i<4]
        options = [t for t in options if t]
        if not options:
            return None
        fixed = [t for t in options if t["rule"]=="forced"]
        pairs.append(dict(pair=(a,b),D=D,test="forced" if fixed else "replace",
                          plane=(fixed or options)[0]))
    arrow = {}
    for p in pairs:
        if p["test"] == "replace":
            i, j = p["plane"]["i"], p["plane"]["j"]
            examples.need(i not in arrow, "two outgoing arrows at slot", i)
            arrow[i] = j
    for i, j in arrow.items():
        if j < 4:
            others = [p for p in pairs if p["test"]=="replace" and i in p["pair"] and j not in p["pair"]]
            examples.need(not others, "a tail with a horizontal head has a second remaining pair", i)
    order, left = [], set(slots)
    while left:
        sinks = sorted(s for s in left if arrow.get(s) not in left)
        examples.need(sinks, "directed cycle")
        order.append(sinks[0])
        left.discard(sinks[0])
    steps = []
    for k, i in enumerate(order):
        earlier = order[:k]
        rep = [j for j in earlier if any(p["test"]=="255" and set(p["pair"])=={i,j} for p in pairs)]
        steps.append(dict(slot=i, replace_against=arrow.get(i), repair_255_against=rep))
    planes = [p["plane"] for p in pairs if "plane" in p]
    return dict(selected=slots, order=order, pairs=pairs, steps=steps, planes=planes)


def by_permutation(d, slots, set_aside_255):
    """Audit: the search of version 0.2.0 over all orders (set_aside_255=False reproduces 0.2.0 exactly)."""
    forced, needs = [], []
    for a,b in combinations(slots,2):
        if d[a][b] > R[a]*R[b]:
            continue
        if set_aside_255 and a<4 and b<4 and d[a][b] == 255:
            continue
        options = [plane(d[i],i,j) for i,j in [(a,b),(b,a)] if i<4]
        options = {t["i"]:t for t in options if t}
        if not options:
            return None
        fixed = next((t for t in options.values() if t["rule"]=="forced"), None)
        if fixed:
            forced.append(fixed)
        else:
            needs.append((a,b,options))
    for order in permutations(slots):
        pending = {}
        for a,b,choices in needs:
            i = a if order.index(a) > order.index(b) else b
            if i in pending or i not in choices:
                break
            pending[i] = choices[i]
        else:
            return dict(selected=slots,order=order,
                        planes=forced+[pending[i] for i in order if i in pending])
    return None


def reduced(m):
    m = tuple(m)
    if len(m) != 5 or any(type(a) is not int or a <= 0 or a % 2 != 1 for a in m):
        raise ValueError("supply five positive odd integers")
    spec = examples.parameters(m)
    if spec is None:
        raise ValueError("the first four must have two of each odd residue "
                         "modulo four and sum to four modulo eight")
    common = gcd(*m)
    w = tuple(a//common for a in m)
    L = lcm(*w)
    E = [i for i, a in enumerate(w) if gcd(a,L//a) == 1]
    return spec, common, w, E, distances(w)


def analyse(m):
    m = tuple(m)
    spec, common, w, E, d = reduced(m)
    rows = examples.model_rows(*spec)
    G = examples.gram16(rows, m)
    examples.need(all(t % 16 == 0 for row in G for t in row), "nonintegral matrix")
    G = [[t//16 for t in row] for row in G]
    det = examples.determinant(G)
    examples.need(det == prod(m) and all(examples.inside(x, *spec) for x in rows),
                  "model basis")
    best = None
    for slots in combinations(E, 4):
        cert = pair_tests(d, slots)
        if cert and (best is None or not cert["planes"] and not any(p["test"]=="255" for p in cert["pairs"])):
            best = cert
    if best is None:
        status = 'inconclusive'
    elif all(p["test"]=="separated" for p in best["pairs"]):
        status = 'separation'
    else:
        status = 'pairs'
    return dict(m=m, signs=spec[0], epsilon=spec[1], rows=rows, gram=G,
                determinant=det, common=common, weights=w, extreme=E, distances=d,
                status=status, certificate=best, units=UNITS)


def audit(m):
    """Compare the pair tests with the direct permutation search (D = 255 pairs set aside) and with 0.2.0."""
    spec, common, w, E, d = reduced(m)
    sel = list(combinations(E, 4))
    new = [s for s in sel if pair_tests(d, s)]
    perm = [s for s in sel if by_permutation(d, s, True)]
    old = [s for s in sel if by_permutation(d, s, False)]
    examples.need(new == perm, "pair tests and permutation search disagree", m, new, perm)
    examples.need(set(old) <= set(new), "a 0.2.0 certificate is not certified now", m)
    return dict(m=tuple(m), selections=len(sel), pair_tests=new, permutation=perm, version_020=old)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('m', metavar='m', type=int, nargs=5)
    p.add_argument('--json', action='store_true')
    p.add_argument('--audit', action='store_true',
                   help='also run the direct permutation search and the 0.2.0 rule on every selection')
    args = p.parse_args()
    try:
        z = analyse(args.m)
        a = audit(args.m) if args.audit else None
    except ValueError as e:
        p.error(str(e))
    if a is not None:
        z["audit"] = a
    if args.json:
        print(json.dumps(z, indent=2))
        return
    print("Gram matrix for the input weights")
    for row in z['gram']:
        print('  ', *row)
    print("Determinant", z['determinant'])
    print("Common divisor", z['common'], "reduced weights", list(z['weights']), "extreme slots", z['extreme'])
    if a is not None:
        print("Audit: %d selections; certified by the pair tests %d and by the direct search %d (they agree); "
              "by version 0.2.0 %d" % (a["selections"], len(a["pair_tests"]), len(a["permutation"]),
                                        len(a["version_020"])))
    if z['status'] == 'inconclusive':
        print("INCONCLUSIVE. No set of four extreme slots passed the tests.")
        return
    cert = z['certificate']
    print("Selected slots", list(cert['selected']))
    print("Units:", UNITS)
    for q in cert['pairs']:
        if q["test"] == "separated":
            print("Pair", q["pair"], "D =", q["D"], "separated")
        elif q["test"] == "255":
            print("Pair", q["pair"], "D = 255 horizontal: set aside, repaired last at the later slot if needed")
        else:
            t = q["plane"]
            print("Pair", q["pair"], "order", (t['i'], t['j']), "D =", t['D'], "n =", list(t['n']),
                  "T =", t["T"], "first outside =", t["gap"], t["rule"])
    print("Axes become final in the order", cert['order'])
    for s in cert['steps']:
        parts = []
        if s['replace_against'] is not None:
            parts.append("replace its axis keeping slot %d" % s['replace_against'])
        if s['repair_255_against']:
            parts.append("test the earlier D = 255 partners %s last (at most one needs a repair)"
                         % s['repair_255_against'])
        if parts:
            print("  slot %d: %s" % (s['slot'], "; then ".join(parts)))
    print("Unique among integral lattices (integral pairings) by", z['status'])


if __name__ == "__main__":
    main()
