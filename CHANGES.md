# Changes from working paper 0.2.0 to version 1.0.0

Version 0.2.0 is the 20-file archive with SHA-256 `0800075543a21578cafbcc9643ca6491589543ca2e2bf2b52016303070912ba3`. Theorem 1, Corollary 3, Lemma 4 and Theorem 5 are unchanged in content. All review was internal and AI-assisted; the reviewers are named at the end of the paper.

## Required corrections

1. **Integral pairings cannot be dropped** (Fable522; checked by Opus). New Section 21 with Proposition 7: for every admissible m the two other sign patterns of (1) give lattices L_s with integer norms, a pairing in ½ + ℤ, the theta series of the model and the same five pairwise perpendicular divided axes, primitive at two. The proof gives an explicit norm-preserving involution φ of ℤ⁵ and an explicit half-integral pair. No claim is made about whether the two L_s are isometric to each other. The abstract and page 1 now state what the series gives for an arbitrary real rival and that Theorem 1 and both tests concern integral pairings; page 21 says that the word integral cannot be removed from Theorem 1 or from Corollaries 3 and 6 (Opus).
2. **The forced-angle rule is stated in full** (L-Fable; checked by Fable522 and Opus). Section 18: an allowed order (G > T, strict) forces the angle for horizontal j when D ∉ {1, 3, 7, 15, 255}, and for vertical j when D ≥ 5, or D ∈ {1, 3} and G > 16. The text gives the in-plane partners and two explicit rank-five lattices showing that the list cannot be shortened.

## Additions reviewed in this round

3. **Corollary 6 checks the six pairs separately** (author's argument; accepted by Opus). Each pair of the selected slots must be separated, horizontal at D = 255, or have an allowed order. The proof constructs the order of the slots, so no search over orders is needed. Horizontal pairs at D = 255 are repaired last at the later slot by 16A ∓ B, in the lattice transformed at the slot that changes, after any ordinary replacement (repair found by L-Fable). This certifies some weights that version 0.2.0 left open, for example (1, 1, 255, 1083, 19) and (1, 255, 1, 19, 263), and it certifies everything that version 0.2.0 certified.
4. **Appendix: the least cutoff in every rank** (author's proofs; accepted by Opus; lower examples checked by `ranks.py`). In rank at least four the table of Theorem 5 is least. In rank three it is least except at r = 4, D = 1, 3, 41, 43, with 8, 12, 59, 57. In rank two the least cutoff is min(D + η², t) except at (16, 1), (16, 3), (16, 255), (4, 1), with 8, 10, 0, 5. In rank one only (16, 1) is possible. The five-axis statements are not extended to other ranks.

## Clarifications

- Theorem 5 states that "least" refers to rivals of rank five (L-Fable).
- Section 4: the reversal is an operation on lattices; a second reversal need not be an instance of (2), as m = (3, 15, 9, 9, 3) with f = 9 shows (Fable522).
- Section 5: extreme slots are taken after dividing by the common divisor (Neon); primitivity at two of the four given axes is used only when the missing slot is vertical (Fable522).
- Section 12: what is proved for all weights and what a complete run supplies; the programs of the folder are named (Fable522, Neon).
- Section 15: the half test for primitivity at two is stated exactly, with the role of saturation; primitivity of B is necessary, as (6, −2) = 2(3, −1) at r = 16, D = 3 shows (L-Fable).
- Section 14: why 61 is least at r = 4, D = 41 (Neon).
- Section 19: the two replacements are sequential; the selection {0, 1, 3, 4} needs only one (L-Fable).
- Lemma 2: the normalizing sum and the two partial-dual series are named (Neon).
- Page 21 notes that its list counts a pair of opposite vectors once (Neon).
- New section on contributions and AI disclosure.

## Software and guides

- `weights.py` implements the pair tests of Corollary 6, prints the test passed by each pair, the order in which the axes become final and the D = 255 partners tested last, states the units of n, T and the first outside norm, and keeps the search over all orders of version 0.2.0 behind `--audit`. The status for plane tests is now `pairs`.
- New `check_pairs.py`: malformed input, strict gap, both vertical exceptions, the D = 255 repair, non-extreme slots, documented examples and a direct comparison with the search over all orders.
- New `ranks.py`: the literal lower examples of the appendix in ranks two, three and four, checked exactly without importing the other programs.
- `audit.py` lists the new files. README, VERIFY, SOURCES and CITATION are updated; README links to the right pages.
- `sections.py` expects the status `pairs` (one line).
- Unchanged programs and data: `bases.py`, `frame.py`, `profiles.py`, `examples.py`, `threshold.py`, `maps.txt`, the licenses.
