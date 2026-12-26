"""Exact controls for the two sufficient parameter tests.

Run python -I -B sections.py.  This file uses no isometry data.
"""
from collections import Counter
from itertools import permutations
from math import isqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from weights import analyse
from examples import count, parameters, need


def binary(D, eta, T):
    for y in range(-isqrt(T//D), isqrt(T//D)+1):
        a = isqrt(T-D*y*y)
        for x in range(-a+(a+eta*y) % 4, a+1, 4):
            yield (x, y, x*x+D*y*y)


def half(x, y, eta):
    return x % 2 == y % 2 == 0 and (x-eta*y) % 8 == 0


def local():
    parameters_checked = 0
    axes = 0
    extras = []
    for eta in (1,2):
        r = 16//(eta*eta)
        for D in range(1,16*r,2):
            parameters_checked += 1
            c = (D+8)//16
            best = min(r*D+16*a*a-2*D*a for a in range(r+1))
            need(best == r*D+16*c*c-2*D*c, "cutoff", r, D)
            # Directly test divisibility by pairing against both generators.
            # This enumerates every possible B in the recovered lattice,
            # with no reliance on the formula for its first component.
            for x,y,Q in binary(D,eta,r*D):
                if Q != r*D or half(x,y,eta):
                    continue
                if (4*x) % D or (eta*x+D*y) % D:
                    continue
                axes += 1
                if eta == 1:
                    need(x % D == 0)
                    a, b = -y, x//D
                else:
                    need(x == 0 and abs(y) == 2)
                    a, b = 4,0
                if x*y:
                    extras.append(D)
                need((a-eta*b) % 4 == 0, "congruence", r, D, x, y)
                need(a*x+D*b*y == 0 and a*a+D*b*b == 16, "norm or angle")
                need(not half(a,b,eta), "half")
    need(set(extras) == {3,7,15}, "noncoordinate solutions")
    print("Binary tests", parameters_checked, "axis vectors", axes,
          "mixed horizontal parameters", sorted(set(extras)))


def lifted():
    base = (1,7,257,771,263)
    tail = (1,7,263**2,3*263**2,263)
    vertical = (1,263**2,523,263,3)
    separated = (1,263**3,257,523,263)
    sharp = (1,361,263,19,3)
    seen = set()
    for w in (base,tail,vertical,separated,sharp):
        for perm in permutations(w[:4]):
            for scale in (1,3):
                m = tuple(scale*t for t in (*perm,w[-1]))
                z = analyse(m)
                status = 'separation' if w == separated else 'pairs'
                need(z['status']==status, m, z['status'])
                cert = z['certificate']
                if w == tail:
                    need(len(z['extreme']) == 4 and len(cert['planes']) == 2)
                order = cert['order']
                need(sorted(order)==list(cert['selected']))
                changed = set()
                if w == sharp:
                    need(len(z['extreme']) == 4 and len(cert['planes']) == 1)
                for t in cert['planes']:
                    n, i, j, T = t['n'], t['i'], t['j'], t['T']
                    need(n[i]==1 and n[j]==t['D'] and parameters(n))
                    seen.add((n[i],n[j],t['eta'],T))
                    if t['rule'] == 'replace':
                        need(i not in changed and order.index(j)<order.index(i))
                        changed.add(i)
                    else:
                        need(t['rule']=='forced')
                    if w == sharp:
                        need(j==4 and T==14 and t['gap']==20 and t['rule']=='forced')
                        model = Counter(q for _,_,q in binary(3,2,20))
                        whole = count(n, cutoff=20)
                        need(all(model[q]==whole[q] for q in range(20)))
                        need(whole[20]>model[20])
                    h = Counter(q for _,_,q in binary(n[j],t['eta'],T))
                    need(h==count(n,cutoff=T), "section counts", m)
    need(seen == {(1,7,1,112),(1,3,1,48),(1,3,2,14)}, sorted(seen))
    need(analyse((7,21,3,13,21))['status']=='inconclusive')
    for bad in ((1,1,1,1,1),(1,7,257,771,2),(1,7,-1,3,9),(1,7,True,3,9),(1,7,1,7,1)):
        try:
            analyse(bad)
        except ValueError:
            continue
        raise ArithmeticError(("accepted invalid data",bad))
    print("Five families, 24 orders and two scales each. Cutoffs",
          sorted(t[-1] for t in seen))


if __name__ == '__main__':
    local()
    lifted()
    print("PASS")
