"""Replay the frame theorem from the eight residue labels and maps.txt.

python -I -B frame.py --sample
python -I -B frame.py
python -I -B frame.py --details

A bounded run failing to expose the next profile is an error.
"""
import argparse
from collections import Counter
import json
from math import gcd
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bases import UNIT, inventory, read_maps, require
from profiles import cancel, difference, dot, folded, frontier, model_points, ratios


def primitive(row):
    d = gcd(*row)
    require(d != 0, "zero vector")
    return row if d == 1 else tuple(x//d for x in row)


def annihilators(rays):
    """Integral equations on the real span. No need to prove sufficiency."""
    rows = list(UNIT)
    for ray in rays:
        a = [dot(row, ray) for row in rows]
        if not any(a):
            continue
        # Use a pivot with minimal power of two to keep the equations sharp.
        j = min((j for j, x in enumerate(a) if x), key=lambda j: a[j] & -a[j])
        p, b = a.pop(j), rows.pop(j)
        for i, q in enumerate(a):
            if q:
                rows[i] = primitive(tuple(p*x-q*y for x, y in zip(rows[i], b)))
        if not rows:
            break
    return rows


def cut(cone, row, *, equation=False):
    """Intersect with row >= 0 (or row = 0). Return the labelled rays.

    The low five mask bits record positive coordinates. Each later bit
    records strictness in one additional defining inequality. Equalities
    need no such bit. No ray without positive coordinates is added.
    """
    pos, zero, neg = [], [], []
    used = 0
    for v, mask in cone:
        d = dot(v, row)
        used |= mask
        if d > 0:
            pos.append((v, mask, d))
        elif d < 0:
            neg.append((v, mask, d))
        else:
            zero.append((v, mask))
    if not neg and not equation:
        return cone
    for x, a, p in pos:
        for y, b, q in neg:
            union = a | b
            # An edge has no third extreme ray in the smallest common face.
            if any(m & ~union == 0 and z != x and z != y for z, m in cone):
                continue
            new = primitive(tuple(p*t-q*s for s, t in zip(x, y)))
            zero.append((new, union))
    if not equation:
        bit = 1 << used.bit_length()
        zero.extend((v, mask | bit) for v, mask, _ in pos)
    cover = 0
    for v, mask in zero:
        cover |= mask
    if cover & 31 != 31:
        return ()
    return tuple(sorted(zero))


def children(cone, heads):
    """One negative minimum and every positive head that can tie it."""
    for _, value, x in heads:
        if value >= 0:
            continue
        region = cone
        for _, _, y in heads:
            if x == y:
                continue
            region = cut(region, tuple(b-a for a, b in zip(x, y)))
            if not region:
                break
        if region:
            for _, other, y in heads:
                if other > 0:
                    equal = cut(region, tuple(b-a for a, b in zip(x, y)), equation=True)
                    if equal:
                        yield equal


def one(classes, terms, hints):
    """Recompute profile data at every new cone, including tied faces."""
    count = Counter()
    seen = set()
    maps_used = set()
    reductions = {}
    largest = 0
    last = 0

    def visit(cone, previous=0):
        nonlocal largest, last
        rays = tuple(v for v, mask in cone)
        if rays in seen:
            return
        seen.add(rays)
        equations = annihilators(rays)
        require(len(equations) >= previous, "child did not drop dimension")
        if not any(all(dot(e, w) % 16 == 0 for e in equations) for w in classes):
            count["residue"] += 1
            return
        possible = [i for i, rows in enumerate(hints)
                    if all(dot(e, ray) == 0 for e in rows for ray in rays)]
        if possible:
            count["map"] += 1
            maps_used.update(possible)
            return
        remaining = terms
        for pair in ratios(rays):
            if pair not in reductions:
                reductions[pair] = cancel(terms, pair)
            if reductions[pair] != terms:
                remaining = reductions[pair]
                count["binary"] += 1
                break
        heads, steps = frontier(remaining, rays)
        largest = max(largest, steps)
        last = max(last, len(heads))
        if min(v for _, v, _ in heads) > 0 or max(v for _, v, _ in heads) < 0:
            count["gap"] += 1
        else:
            count["split"] += 1
            for child in children(cone, heads):
                visit(child, len(equations)+1)

    visit(tuple(sorted((row, 1 << i) for i, row in enumerate(UNIT))))
    require(len(seen) == sum(count[k] for k in ("residue", "map", "gap", "split")),
            "undecided cone")
    count["cones"] = len(seen)
    count["active_maps"] = len(maps_used)
    return count, largest, last


def replay(sample=False, details=False):
    family = inventory()
    hints = read_maps(family)
    base = folded(model_points())
    all_counts = Counter()
    worst = widest = 0
    logs = []
    for i, (H, labels) in enumerate(family.items()):
        if sample and i not in (0, 26, 63, 101, 157, 224):
            continue
        counts, peak, size = one(labels, difference(H, base), hints[H])
        all_counts.update(counts)
        logs.append(dict(index=i, labels=labels, counts=counts, H=H,
                         cancellations=peak, width=size))
        worst = max(worst, peak)
        widest = max(widest, size)
        if not details and not sample and len(logs) % 25 == 0:
            print("Lattices finished", len(logs), flush=True)
    result = dict(totals=all_counts, lattices=len(logs), largest_expansion=worst,
                  widest_list=widest, mode="sample" if sample else "all")
    expected = ((5251, 2704, 1729, 641, 177, 31, 24) if sample else
                (89482, 47216, 29450, 10603, 2213, 690, 414))
    kinds = ("cones", "residue", "split", "gap", "map", "binary", "active_maps")
    require(len(logs) == (6 if sample else 225) and
            (worst, widest) == (11, 35) and
            all_counts == Counter(dict(zip(kinds, expected, strict=True))),
            "unexpected aggregate", result)
    if not details:
        print(json.dumps(result, sort_keys=True))
        print("SAMPLE ONLY" if sample else "PASS")
    else:
        result["runs"] = logs
        print(json.dumps(result, sort_keys=True, indent=2))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Verify the five-axis implication.")
    parser.add_argument("--sample", action="store_true", help="only six row lattices")
    parser.add_argument("--details", action="store_true", help="per-lattice JSON")
    args = parser.parse_args()
    replay(args.sample, args.details)
