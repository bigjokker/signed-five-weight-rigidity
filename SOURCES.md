# Inputs and scope

The source of the theta series is the signed congruence (1) with the positive odd parameters on [page 1](paper.pdf#page=1). The word *signed* describes the coefficients in a congruence. Every lattice vector is counted with weight one. The comparison concerns the ordinary theta series, with both signs of a nonzero vector included.

## What comes from the calculations

The four- and five-vector hypotheses in Theorem 1 are sufficient conditions, for rivals with integral pairings. Integrality cannot be dropped: [Proposition 7](paper.pdf#page=22) gives, for every choice of weights, two lattices with integer norms and a half-integral pairing that have the same series and the same five vectors. The passage from counts alone to four vectors in the separated family is a consequence of the odd-prime argument and the strict inequalities on [page 5](paper.pdf#page=5). The second application uses binary sections, the forced-angle rule and the replacement argument on [pages 13–19](paper.pdf#page=13). Both sets of sufficient conditions are checked by [weights.py](weights.py), and [check_pairs.py](check_pairs.py) compares the pair tests of Corollary 6 with the search over all orders of version 0.2.0.

The [414 bases](maps.txt) were found in earlier computations on this model. They are included as proposed witnesses. The verification reconstructs the 225 coordinate lattices. It checks containment and absolute determinant 512 before using a basis. Each use checks the full metric identity on the generating rays. The proof does not assume an exhaustive list of possible isometries.

The example with weights (7, 21, 3, 13, 21) is the L3 member in the [earlier five-dimensional quartet](https://doi.org/10.5281/zenodo.25618718), with the squared lengths divided by 16. In the notation of (1) its signs are (+, −, +, −) and the parity bit is zero. It is included to check scale. Its theta series alone does not convey a preferred ordering of the slots.

The replacement is for **one** specified vector at a time. A simultaneous claim without qualification would fail already at r = 16, D = 1. In the binary section take (4,0) and (0,4) as the two vectors to retain. They are perpendicular and primitive at two. Append three orthogonal axes of squared norm greater than 16. The counts still match through 16, but a common perpendicular of squared norm 16 cannot exist. The proof of Corollary 6 on [page 19](paper.pdf#page=19) never asks for this, because a changed slot has exactly one remaining earlier partner; pairs at distance 255 are repaired last, in the lattice transformed at the slot that changes.

The sharp lower family on [page 16](paper.pdf#page=16) builds on an AI-assisted internal challenge. The paper gives proofs for every case and [threshold.py](threshold.py) checks the numerical claims independently of the frame program. The appendix on other ranks builds on an internal audit by L-Fable and on the author's proofs; [ranks.py](ranks.py) checks its literal lower examples.

## Reading

For the operation of taking a partial dual, see Quebbemann and Rains, [*On the involutions fixing the class of a lattice*](https://arxiv.org/abs/math/0301308). The manuscript gives the argument needed for the specific series and weights. All input data for the finite verification are included. The programs do not access a network.

## Authorship and review

This is work by bigjokker with AI assistance; the contributions of the AI reviewers are listed at the end of the paper. The equality of the three theta series in Proposition 7 had been recorded earlier in the author's computations; the map φ, the pairing formula and the remark on the axes were found in internal review. Review has been internal and AI-assisted. No independent human referee has checked this manuscript.
