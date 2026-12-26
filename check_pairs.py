"""Controls for the pair tests of Corollary 6 and the documented weight examples (standard library only).

    python -I -B check_pairs.py

Checks malformed input, the strict gap T < G, both vertical exceptions, the D = 255 repair, a choice that fails
because a slot is not extreme, the documented examples, and a direct comparison of the pair tests with the search
over all orders of version 0.2.0 (with and without setting aside D = 255 pairs). Ends with PASS.
"""
from itertools import product
from pathlib import Path
import random
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import weights as W  # noqa: E402

FAILS = []


def need(cond, *msg):
    if not cond:
        FAILS.append(' '.join(map(str, msg)))
        print('FAIL', *msg)


def order(m, i, j):
    """Plane test of the order (i, j) for the weights m (after division by the common divisor)."""
    spec, common, w, E, d = W.reduced(m)
    n = d[i]
    return n, W.threshold(W.R[j], n[j]), W.gap(n, i, j), W.plane(n, i, j)


def malformed():
    cases = [['1', '7', '257', '771'], ['1', '7', '257', '771', '264'], ['1', '7', '257', '771', '0'],
             ['1', '7', '257', '771', '-263'], ['1', '7', '257', '771', '263.0'], ['1', '1', '3', '3', '1'],
             ['1', '5', '9', '13', '1'], ['1', '7', '257', '771', 'x']]
    for args in cases:
        r = subprocess.run([sys.executable, '-I', '-B', str(HERE / 'weights.py')] + args,
                           capture_output=True, text=True)
        need(r.returncode == 2 and 'error' in r.stderr and not r.stdout, 'malformed input accepted', args)
    print('malformed inputs rejected:', len(cases))


def strict_gap():
    # G == T: the order is not allowed (cutoffs include the endpoint, so G > T is required)
    for m, i, j, D, T in [((573, 5, 395, 79, 247), 2, 3, 5, 80), ((1, 3, 7, 9, 7), 3, 4, 63, 4),
                          ((173, 143, 189, 3, 135), 2, 4, 35, 64)]:
        n, t, g, p = order(m, i, j)
        need(n[j] == D and t == T and g == T and p is None, 'equal gap', m, i, j, n[j], t, g, p)
    # G == T + 1: allowed
    n, t, g, p = order((1, 7, 9, 11, 9), 2, 4)
    need(t == 9 and g == 10 and p and p['rule'] == 'replace', 'gap T+1', t, g, p)
    print('strict gap: three equalities refused, one gap T+1 allowed')


def vertical():
    rows = [((1, 7, 9, 11, 9), 2, 1, 10, 'replace'), ((1, 7, 9, 11, 11), 3, 1, 12, 'replace'),
            ((7, 9, 9, 11, 11), 3, 1, 18, 'forced'), ((231, 99, 165, 141, 33), 1, 3, 16, 'replace'),
            ((555, 1, 411, 69, 3), 1, 3, 66, 'forced'), ((1, 361, 263, 19, 3), 0, 3, 20, 'forced')]
    for m, i, D, G, rule in rows:
        n, t, g, p = order(m, i, 4)
        need(n[4] == D and g == G and p and p['rule'] == rule and t == (9 if D == 1 else 14),
             'vertical exception', m, i, n[4], t, g, p and p['rule'])
    print('vertical D = 1 and 3: replace at G <= 16 (including G = 16), forced at G > 16')


def d255():
    z = W.analyse((1, 1, 255, 1083, 19))
    c = z['certificate']
    need(z['status'] == 'pairs' and c and any(p['test'] == '255' for p in c['pairs']), '255 triangle', z['status'])
    need(any(s['repair_255_against'] for s in c['steps']), '255 repair step missing')
    a = W.audit((1, 1, 255, 1083, 19))
    need(a['pair_tests'] and a['permutation'] == a['pair_tests'] and not a['version_020'], '255 audit', a)
    for m, E in [((1, 1, 255, 1083, 475), [0, 1, 3]), ((1, 1, 255, 1083, 171), [0, 1])]:
        z = W.analyse(m)
        need(z['status'] == 'inconclusive' and z['extreme'] == E, 'non-extreme slot', m, z['status'], z['extreme'])
    print('D = 255: (1,1,255,1083,19) certified with a final repair, not by 0.2.0;',
          'two triangles with only three or two extreme slots stay inconclusive')


def documented():
    rows = [((1, 18191447, 257, 523, 263), 'separation', []), ((1, 7, 257, 771, 263), 'pairs', [112, 48]),
            ((1, 7, 69169, 207507, 263), 'pairs', [112, 48]), ((1, 69169, 523, 263, 3), 'pairs', [14]),
            ((1, 361, 263, 19, 3), 'pairs', [14]), ((7, 21, 3, 13, 21), 'inconclusive', None),
            ((3, 1083, 789, 57, 9), 'pairs', [14])]
    for m, status, cut in rows:
        z = W.analyse(m)
        got = None if z['certificate'] is None else [t['T'] for t in z['certificate']['planes']]
        need(z['status'] == status and got == cut, 'documented example', m, z['status'], got)
    print('documented examples:', len(rows))


def sweep(maxw, nrand, seed):
    vals = range(1, maxw + 1, 2)
    ms = [m for m in product(vals, repeat=5)
          if sum(1 for a in m[:4] if a % 4 == 1) == 2 and sum(m[:4]) % 8 == 4]
    rng = random.Random(seed)
    extra = 0
    while extra < nrand:
        m = tuple(rng.randrange(1, 600, 2) for _ in range(5))
        if sum(1 for a in m[:4] if a % 4 == 1) == 2 and sum(m[:4]) % 8 == 4:
            ms.append(m)
            extra += 1
    new = old = 0
    for m in ms:
        a = W.audit(m)
        new += bool(a['pair_tests'])
        old += bool(a['version_020'])
    print('direct comparison on', len(ms), 'weight vectors: pair tests = permutation search on every selection;',
          'certified', new, 'of which', old, 'by 0.2.0')


def main():
    try:
        malformed()
        strict_gap()
        vertical()
        d255()
        documented()
        sweep(9, 500, 252)
    except Exception as e:  # a failed internal check of weights.py raises ValueError
        need(False, 'exception', type(e).__name__, e)
    if FAILS:
        print('FAILED', len(FAILS))
        sys.exit(1)
    print('PASS')


if __name__ == '__main__':
    main()
