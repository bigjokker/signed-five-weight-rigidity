"""Optimal threshold for retaining one specified partner. Integer arithmetic only.

Length = squared norm. Both signs are counted. The proof of sufficiency
uses the binary recovery lemma in the paper. The lower examples are
literal integral Gram matrices of rank five.
"""
from collections import Counter
from itertools import product
from math import isqrt
import argparse
import json


def check(ok, *info):
    if not ok:
        raise ArithmeticError(info)


def threshold(r, d):
    if r not in (4, 16) or d % 2 != 1 or not 1 <= d < 16*r:
        raise ValueError("expected r in {4,16} and positive odd D below 16r")
    k = (d+8)//16
    t = r*d + 16*k*k - 2*k*d
    if r == 16:
        return {15: 220, 255: 0}.get(d, t)
    if d in (1, 3, 41):
        return {1: 9, 3: 14, 41: 61}[d]
    return t - (max(0, abs(d-16*k)-4) if d <= 39 else 0)


def kvals(r, d, t):
    eta = 4//isqrt(r)
    ytop, xtop = isqrt(t//d), isqrt(t)
    return [(x, y) for y in range(-ytop, ytop+1)
            for x in range(-xtop, xtop+1) if (x-eta*y) % 4 == 0 and x*x+d*y*y <= t]


def gram(r, d):
    """Return Gram, position of B. A is always column 0."""
    m = max(17, threshold(r, d)+1)
    if r == 16 or 5 <= d <= 39:
        eta = 4//isqrt(r)
        e = d if r == 16 and d == 15 else 0
        return [[16,4*eta,d,0,0], [4*eta,d+eta*eta,e,0,0], [d,e,r*d,0,0],
                [0,0,0,m,0], [0,0,0,0,m]], 2
    f = d+4 if d in {1,3,41,43,45} else m
    return [[16,d,0,0,0], [d,r*d,0,0,0], [0,0,f,0,0], [0,0,0,f,0], [0,0,0,0,m]], 1


def dot(a, b):
    return sum(i*j for i,j in zip(a, b))


def delete(g, i):
    return [row[:i]+row[i+1:] for row in g[:i]+g[i+1:]]


def det(g):
    if not g:
        return 1
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in g[1:]])
               for j,x in enumerate(g[0]) if x)


def ellipsoid(g, t):
    """The squared i-th coordinate is <= t times inverse diagonal i."""
    z = det(g)
    check(all(det([row[:i] for row in g[:i]]) > 0 for i in range(1,6)))
    box = [isqrt(t*det(delete(g, i))//z) for i in range(5)]
    for v in product(*(range(-h,h+1) for h in box)):
        q = sum(a*dot(row,v) for a,row in zip(v,g) if a)
        if q <= t:
            yield v, q


def lower(r, d, t):
    if t == 0:
        return None
    g,j = gram(r, d)
    check(g[j][j] == r*d and g[0][0] == 16 and all(x % d == 0 for x in g[j]))
    s = max(t,16)
    yy = Counter()
    for v,q in ellipsoid(g,s):
        yy[q] += 1
        if q == 16 and any(i%2 for i in v):
            check(dot(g[j],v) != 0, r,d,v)
    kk = Counter(x*x+d*y*y for x,y in kvals(r,d,s))
    first = min((q for q in set(yy)|set(kk) if yy[q] != kk[q]),default=None)
    check(first == t, r,d,t,first,yy,kk)
    return {"gram":g, "partner_column":j, "determinant":det(g), "counts_at_cut":[yy[t],kk[t]]}


def inside(r, d, t):
    """Inspect every possible saved partner in the recovered plane."""
    eta = 4//isqrt(r)
    def primitive(x,y):
        return y%2 != 0 or (x-eta*y)%8 != 0
    pts = kvals(r,d,max(t,16,r*d))
    axes = [(x,y) for x,y in pts if x*x+d*y*y==16 and primitive(x,y)]
    partners = [(x,y) for x,y in pts if x*x+d*y*y==r*d and primitive(x,y) and x%d==0]
    check(len(axes)>=2 and len(partners)>=2,r,d,axes,partners)
    for u,v in partners:
        check(any(x*u+d*y*v==0 for x,y in axes),r,d,u,v)
    if r==16:
        check((len(partners)>2)==(d in (1,3,7,15)))
        if d in (1,3,7,15):
            check(len(partners)==4 and len(axes)==4)
            check(not any(all(x*u+d*y*v==0 for u,v in partners) for x,y in axes))
            check(any(x*u+d*y*v==0 for u,v in partners for x,y in partners)==(d==1))
    return axes,partners


def upper(r,d,t):
    """Finite arithmetic support to the upper half of the proof."""
    if (r,d)==(16,255):
        check(16*16*16+r*d-32*d==16 and 16*d==r*d)
        return "direct"
    eta = 4//isqrt(r)
    if (r==16 and d>=239) or (r==4 and d>=43):
        check(4*d>16*r and 16*r>d)
        c=(d+8)//16
        check(t==r*d+16*c*c-2*c*d)
        # Equality would have to add two nonaxial vectors at t.
        check(all(y==0 for x,y in kvals(r,d,t) if x*x+d*y*y==t),r,d,t)
        return "single length"
    pts = kvals(r,d,t)
    check(any(x*v!=y*u and x*x+d*y*y+u*u+d*v*v<=t
              for x,y in pts for u,v in pts),r,d,t)
    if r*d <= t:
        return "in the plane"
    check(t>=16,r,d)
    # A bad partner must pair nontrivially with every primitive norm-16
    # vector in the plane. Test both basis pairings and every Cauchy bound.
    for m in range(1, isqrt(16*r//d)+1):
        h = isqrt((d+eta*eta)*r//d)
        for j in range(-h,h+1):
            if d*m*m+(4*j-eta*m)**2>16*r:
                continue
            if d==15 and r==16 and j==0:
                continue  # second basis vector is an axis
            best = min(r*d+(4*i+eta*y)**2+d*y*y+2*d*(i*m+y*j)
                       for i in range(-18,19) for y in [-1,0,1])
            check(best<=t,r,d,t,m,j,best)
    return "translate"


def test(r,d):
    t = threshold(r,d)
    axes,partners = inside(r,d,t)
    method = upper(r,d,t)
    counterexample = lower(r,d,t)
    return dict(r=r,D=d,T=t,axes=axes,partners=partners,method=method,lower=counterexample)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case",nargs=2,type=int,metavar=("r","D"))
    args = parser.parse_args()
    if args.case:
        try:
            print(json.dumps(test(*args.case), indent=2))
        except ValueError as exc:
            parser.error(str(exc))
        return
    rows = [test(r,d) for r in [16,4] for d in range(1,16*r,2)]
    changed = sum(q["T"] < max(q["D"]+16+16//q["r"],
             q["r"]*q["D"] + 16*((q["D"]+8)//16)**2-2*q["D"]*((q["D"]+8)//16)) for q in rows)
    check(len(rows) == 160 and changed == 35)
    check(sum(a["lower"] is not None for a in rows) == 159)
    print("Cases", len(rows), "lower examples",sum(a["lower"] is not None for a in rows))
    print("Cutoffs decreased", changed)
    print("Methods", dict(sorted(Counter(q["method"] for q in rows).items())))
    print("PASS")


if __name__ == "__main__":
    main()
