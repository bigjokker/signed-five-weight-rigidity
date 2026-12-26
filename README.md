# A five-axis test for ordinary theta rigidity

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25652990.svg)](https://doi.org/10.5281/zenodo.25652990)

**bigjokker · Version 1.0.0 · 26 December 2026**

[Paper](paper.pdf) · [TeX](paper.tex) · [Reproduction guide](VERIFY.md) · [Basis data](maps.txt) · [Changes](CHANGES.md) · [Sources](SOURCES.md) · [Citation](CITATION.cff) · [Licenses](LICENSE.md)

Suppose a lattice gives the same number of vectors of each length as the five-weight model on [page 1](paper.pdf#page=1). How much geometric information suffices to recover the lattice?

For a competitor with **integral inner products** (integral pairings, B(X,X) ⊆ ℤ), five suitable perpendicular vectors suffice. Four suffice if each is primitive at two. Integrality cannot be dropped: for every choice of weights the two other sign patterns of the model give lattices with integer norms, a pairing in ½ + ℤ, the same counts and the same five vectors ([Proposition 7, page 22](paper.pdf#page=22)). Two tests use the weights alone. The first forces perpendicularity. The second recovers a plane from the early counts, so a poorly chosen axis can be replaced, and it is checked pair by pair with no search over orders. Both give families with unbounded determinant. For the local question of keeping one specified vector, we give the smallest integer cutoff in every case, and an appendix gives the least cutoffs for rivals of every rank.

## Try the example first

Use Python 3.11 or later in the extracted directory. All computations use the standard library and run offline.

```text
python -I -B examples.py
```

One example changes a single weight from 7 to 23 without changing its residue modulo 16. A proposed basis map works at the first value. At the second value the two vector counts first differ at squared length 5, with six vectors against two. The example explains why lower-dimensional sets of weights need their own checks.

For an application with no supplied vectors, take

```text
m = (1, 263³, 257, 523, 263u)
```

where u is odd, positive and coprime to 263 × 257 × 523. The highest power of each prime dividing any chosen horizontal weight is its full power in the least common multiple. The six separation inequalities on [page 5](paper.pdf#page=5) follow. For every such u the ordinary theta series determines a unique isometry class among integral lattices.

The test using planes applies even when two different pairs fail the separation bound. Try the following commands.

```text
python -I -B weights.py 1 7 257 771 263
python -I -B weights.py 1 7 69169 207507 263
python -I -B weights.py 1 1 255 1083 19
python -I -B sections.py
```

In the second example the vertical weight 263 is intermediate at its prime, so all four horizontal slots are needed. The two pairs are recovered by comparing through squared lengths 112 and 48 in their respective units, one after the other. The third example has two horizontal pairs at D = 255; they are set aside and repaired last, which version 0.2.0 could not do. A message of `INCONCLUSIVE` leaves the question open.

## How much information is needed?

Let an integral rival have two specified vectors, of squared norms 16 and rD, both primitive at two. The second pairs to multiples of D with the whole lattice. How many early counts from a binary section guarantee a replacement of the first vector perpendicular to the second?

For r = 16 and D = 5, counts through 79 can fail. Counts through 80 suffice. For r = 4 and D = 3 the corresponding numbers are 13 and 14. [Pages 13–17](paper.pdf#page=13) give sharp thresholds for all 160 choices, for rivals of rank five. These are sharp for the stated **local** question. Full theta equality is a stronger hypothesis.

```text
python -I -B threshold.py --case 16 5
python -I -B threshold.py
python -I -B weights.py 1 361 263 19 3
```

The last test uses the cutoff 14. Vectors from outside the plane first occur at 20, so the angle is forced. The check would have failed with the simple cutoff 23.

## Verify the finite part

```text
python -I -B bases.py
python -I -B frame.py --sample
python -I -B frame.py
```

The first command reconstructs the 225 coordinate lattices and verifies the 414 proposed image bases. The second checks six lattices. The third reruns the entire finite proof and ends in `PASS`. It processes 89,482 cones, including ties on lower-dimensional faces. This is a subdivision of the weight space. The weights have no upper bound.

```text
python -I -B check_pairs.py
```

This checks the pair tests: malformed input, the strict inequality G > T, both vertical exceptions, the repair at D = 255, a choice that fails because a slot is not extreme, and a direct comparison with the search over all orders of version 0.2.0.

```text
python -I -B ranks.py
```

This builds the literal lower examples of the appendix for ranks two, three and four and checks them exactly. The upper bounds are proofs in the appendix.

| Question | Where to read |
|---|---|
| Why must the pairings be integral? | [Page 1](paper.pdf#page=1) and [page 22](paper.pdf#page=22) |
| How do ordinary counts reveal information at odd primes? | [Pages 3–4](paper.pdf#page=3) |
| Why are four vectors enough? | [Page 5](paper.pdf#page=5) |
| What remains once the vectors are in place? | [Pages 6–7](paper.pdf#page=6) and [bases.py](bases.py) |
| Why can an infinite part of a comparison be removed? | [Pages 8–10](paper.pdf#page=8) and [profiles.py](profiles.py) |
| How are all positive weights covered? | [Pages 11–12](paper.pdf#page=11) and [frame.py](frame.py) |
| Can we replace a single axis without losing its partner? | [Pages 13–17](paper.pdf#page=13), [threshold.py](threshold.py) and [sections.py](sections.py) |
| When is an angle forced, and how are the tests combined? | [Pages 18–19](paper.pdf#page=18), [weights.py](weights.py) and [check_pairs.py](check_pairs.py) |
| Which conclusions require an additional hypothesis? | [Pages 20–21](paper.pdf#page=20) |
| How does the least cutoff depend on the rank of the rival? | [Appendix, page 24](paper.pdf#page=24) and [ranks.py](ranks.py) |

An integer value of every squared length does not by itself imply integral inner products, and Proposition 7 shows that the distinction is real. The frame theorem does not assume an isometry preserves a marked axis. It also does not prove that four required axes exist for every possible set of weights.

AI systems assisted with the research, proofs, software and writing; the contributions are listed at the end of the paper. Review has been internal and AI-assisted. There has been no independent human referee report.
