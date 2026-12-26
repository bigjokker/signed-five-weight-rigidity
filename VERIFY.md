# Checking the five-axis test

[Paper](paper.pdf) · [Inputs](SOURCES.md) · [Summary](README.md) · [Changes](CHANGES.md)

Unpack the archive, open a terminal in the folder containing `paper.pdf`, and use Python 3.11 or later. No network, algebra system or external data are needed. The programs print to standard output. The `-I` flag isolates Python from user packages and `-B` avoids cached bytecode. Programs stop on a failed check.

**Quick test** (under a minute on a recent desktop): sections 1 and 2 below, then `python -I -B check_pairs.py` and `python -I -B frame.py --sample`. A quick test shows that the files are intact and the programs behave as described. It is not the proof.

**Full proof run** (a few minutes): every command in sections 1 to 4. The finite part of Theorem 1 rests on a complete run of `frame.py`; there is no conclusion from a partial run.

## 1. Identify the files and the convention

```text
python -I -B audit.py
python -I -B examples.py
```

The first command prints `PASS 22 file hashes`. This detects changes relative to the included [manifest](SHA256SUMS). It ignores unrelated files. Authenticating an archive also needs its digest from a trusted source.

The second command verifies the signed congruence on a basis, all 6,144 admissible residue tuples modulo 16, 1,536 changes of units at two and both examples involving small matrices. It prints the 36 shortest pairs in the final example. The first 12 are printed on [page 21](paper.pdf#page=21), where a pair of opposite vectors is counted once. A squared norm is measured using the Gram of the inner product. In the last example the matrix in the paper is **twice** that Gram. The expected difference line from the wall example is

```text
First difference after changing 7 to 23 5 6 2
```

This means that the first different squared norm is 5 and that the two lattices have 6 and 2 vectors there. The calculation in the example does not stand in for the all-length basis identity.

## 2. Try your own weights

```text
python -I -B weights.py 1 18191447 257 523 263
python -I -B weights.py 1 7 257 771 263
python -I -B weights.py 1 7 69169 207507 263
python -I -B weights.py 1 69169 523 263 3
python -I -B weights.py 7 21 3 13 21 --json
python -I -B weights.py 1 1 255 1083 19
python -I -B sections.py
```

Give five positive odd integers satisfying [page 1](paper.pdf#page=1). The first four are horizontal. The program writes a Gram matrix for the **original** weights. It divides by the common divisor before the tests, and it says so in its output. The values `n`, `T` and `first outside` (the gap G of [page 18](paper.pdf#page=18)) are squared norms in the model transformed at slot i of the pair, after that division; for example `weights.py 3 21 771 2313 789` has common divisor 3 and prints the same tests as `weights.py 1 7 257 771 263`. The JSON option also gives basis rows in the physical coordinates, the five reduced weights and all distances. The term “extreme” refers to the valuations of one reduced weight at all odd primes. No factorization is needed.

| Input in order | Expected conclusion |
|---|---|
| 1 | `separation`: all six pairs of the selection {0,1,2,3} are separated |
| 2 | `pairs`: binary sections on {0,1} and {2,3}, cutoffs 112 and 48, two replacements one after the other |
| 3 | The same two sections, with exactly four extreme slots |
| 4 | `pairs`: one horizontal and one vertical slot, cutoff 14, angle forced |
| 5 | `"status": "inconclusive"` |
| 6 | `pairs`: two horizontal pairs at D = 255 are set aside and tested last at slot 2; version 0.2.0 was inconclusive here |

For each of the six pairs of the selected slots the program prints the test it passes: `separated`; `D = 255 horizontal` (set aside and repaired last); or an allowed order (i, j) with G > T, labelled `forced` when the angle holds for every choice of the two axes and `replace` when the axis of slot i may have to be replaced while slot j is kept. It then prints the order in which the axes become final and, for each slot, its replacement and the earlier D = 255 partners tested last. The order constrains only the `replace` entries; `forced` and `separated` pairs hold for every choice. In JSON these are `pairs`, `order` and `steps`.

A sufficient test certifies uniqueness **among integral lattices**, that is lattices with B(X,X) ⊆ ℤ, given equality of the entire ordinary theta series, by the proofs in the manuscript. Integer norms alone are not enough ([page 22](paper.pdf#page=22)). A failed test does not show that a second class exists. The matrices returned by the tool may have different bases from those printed.

To compare the pair tests with the search over all orders of version 0.2.0, add `--audit`:

```text
python -I -B weights.py 1 1 255 1083 19 --audit
```

It reruns every selection of four extreme slots by the direct search (once with the D = 255 pairs set aside, which must agree with the pair tests, and once exactly as in version 0.2.0, which may certify fewer selections) and stops if the first comparison fails.

The `sections.py` command exhausts 160 choices of the odd number D and the type of the second axis. It finds 328 possible signed second axes inside the binary sections. Mixed horizontal axes occur only at D = 3, 7 and 15. It then compares direct enumeration of the full five-coordinate model through the relevant cutoffs against binary enumeration, testing all horizontal permutations of five examples and two choices of scale. In the fifth example it checks that the first extra vectors appear exactly at 20. These are controls on the proof.

### Check the local threshold

```text
python -I -B weights.py 1 361 263 19 3
python -I -B threshold.py --case 16 5
python -I -B threshold.py
```

The first command should report cutoff 14, first outside norm 20 and a forced angle.

The second command prints a rank-five example. The first basis vector is A. The zero-based partner column gives B. The counts at the cutoff are for the rival first and the binary lattice second. For this example those counts are 4 and 2. The two extra axes have norm 81. Using axes of norm 80 would add four more vectors at the cutoff.

The third command checks all 160 parameter choices. It constructs the 159 lower examples for positive cutoffs, enumerates the whole ellipsoid through the larger of 16 and the cutoff, verifies the first count discrepancy, and checks every primitive-at-two vector of norm 16. The inverse diagonal of the Gram bounds each squared coordinate after multiplication by the cutoff. It also checks the arithmetic used for sufficiency. See [Theorem 5 and its proof](paper.pdf#page=14) for the logical steps. In the 35 cases with smaller cutoffs the comparison is with the maximum of 16 + D + η² (the sum of the squared norms of the basis vectors u and v) and t in that theorem.

### Check the pair tests

```text
python -I -B check_pairs.py
```

It prints one line per group and ends in `PASS`: eight malformed inputs are rejected with exit code 2; three orders with G = T exactly are refused and one with G = T + 1 is allowed; vertical pairs at D = 1 and 3 are `replace` for G ≤ 16 (including G = 16) and `forced` for G > 16; (1, 1, 255, 1083, 19) is certified with a final D = 255 repair and not by version 0.2.0, while two members of that family with only three or two extreme slots stay inconclusive; the documented examples give their documented conclusions; and on 1,040 weight vectors (all admissible weights up to 9 and 500 seeded random ones) the pair tests agree with the direct search on every selection.

### Check the rank appendix

```text
python -I -B ranks.py
python -I -B ranks.py --case 4 41
```

For each of the 160 choices of (r, D) and each rank n = 2, 3, 4 the program builds the lower example of the [appendix](paper.pdf#page=24) and checks exactly that it is integral and positive definite of rank n, that A and B satisfy the hypotheses (norms 16 and rD, B pairing into Dℤ, both primitive at two), that its counts agree with the binary lattice K below the printed cutoff, and that no vector of norm 16 primitive at two is perpendicular to B. It ends in `PASS` and reports 143 entries below the rank-five value in rank two and 4 in rank three: (4, 1), (4, 3), (4, 41) and (4, 43) with 8, 12, 59 and 57. This proves that the printed cutoffs cannot be lowered. That they suffice is proved in the appendix and is not tested by the program. It imports no other program of the folder.

## 3. Reconstruct the frame calculation

```text
python -I -B bases.py
python -I -B frame.py --sample
python -I -B frame.py
```

The first program generates all the triangular lattices from the periods and pairing congruences. For each of eight residue representatives it finds 723 oriented lattices, then 103 sign orbits. Across all labels there are 225 distinct row lattices. The program checks all 414 suggested bases. The sample visits six of the 225 lattices and prints `SAMPLE ONLY`. Only the last command does the full verification, in about one to two minutes on a recent desktop.

The output keys below refer to cones in weight space. Counts for different row lattices are added.

| Key | Meaning | Sample | Full |
|---|---|---:|---:|
| `residue` | No admissible label on the span | 2704 | 47216 |
| `map` | A checked isometry on the span | 177 | 2213 |
| `gap` | A first difference of one sign | 641 | 10603 |
| `split` | All possible opposite ties passed to the subdivision | 1729 | 29450 |
| `cones` | Sum of these four counts | 5251 | 89482 |
| `binary` | At least one binary sum removed | 31 | 690 |
| `active_maps` | Distinct suggested bases applied | 24 | 414 |

A full run ends in `PASS`. The largest numbers of nontrivial expansions and of retained profiles are 11 and 35. For a machine-readable record use `python -I -B frame.py --details`. This repeats the full computation and emits one JSON object with a row lattice, compatible labels and coverage totals for each index. It omits the progress messages and the final text line. Cone generation terminates by dimension descent. If the separate procedure for finding the first contributions exceeds its limit, verification fails.

## 4. Inspect or challenge a certificate

Each noncomment line of [maps.txt](maps.txt) describes one proposed basis with integers separated by spaces. On the left of `|` read 15 upper-triangular entries of the original row lattice H, in order by rows. On the right read 25 entries of a proposed image basis B. [bases.py](bases.py) checks membership in H and absolute determinant 512. It extracts the linear equations equating the 15 Gram entries of B to those for the fixed model basis. [frame.py](frame.py) requires all of those equations on every generating ray each time it uses the map. The search for these certificates need not be replayed.

One way to test the first line is to replace its first image row by zeros in a **copy**. The five numbers immediately after the bar specify this row. Running `bases.py` should reject the determinant. Duplicating the whole first data line should trigger the duplicate check. Restore a clean copy afterwards. [profiles.py](profiles.py) contains the independent logic for the product expansions and binary cancellations on [pages 8–10](paper.pdf#page=8).

## 5. Rebuild the paper

Run `tectonic paper.tex` using [the source](paper.tex). The author build used Tectonic 0.17.0, UTC and `SOURCE_DATE_EPOCH=1798243200`. A first-time TeX installation may fetch fonts or packages. The mathematical verification is independent of TeX. A different engine or font cache may change PDF bytes.
