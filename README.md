# Completing finite point sets without adding directions

Saar Shai · Working preprint · 19 December 2026

[Read the paper](paper/completion.pdf) · [LaTeX source](paper/completion.tex) · [Reproduce the finite checks](verify/README.md)

How much can a finite set of points grow without creating a new direction?

Start with a noncollinear set in an affine space over any field. For each direction joining two points, look at every line in that direction that meets the set. If each such line contains at least three points of the set, the largest extension preserving its directions is its affine span over a finite subfield.

For example, remove the five points of a parabola from a plane of order five embedded in a plane of order 25. Some lines retain three points and others four. The completion recovers the whole smaller plane even though those line sizes have no common divisor greater than one.

## What the paper proves

- Theorem 1.1 separates uniqueness, which also follows from earlier work, from the subfield conclusion. The latter requires no assumption of additivity.
- Section 6 strengthens Conjecture 21 of [Fancsali, Sziklai and Takáts](https://doi.org/10.1007/s10801-012-0357-1). A separate construction refutes Conjecture 20.
- Section 7 gives a larger field of representation for linear sets without points of weight one and determines the interval of representing ranks. The original subspace may be smaller than the larger-field span.

## Companion paper

[Counting linear sets of high minimum weight on a projective line](https://github.com/SaarShai/linear-set-counts) uses Proposition 7.1 to prove completeness of two binary catalogues with 23 and 43 projective semilinear classes. Its rank-four count is independent of the completion theorem.

## Reproduction and status

Run `bash verify/run.sh` from the repository root with a C++20 compiler and Python 3. Compare with [recorded output](verify/all.log). Run `shasum -a 256 -c SHA256` to check file integrity. Build the paper with `cd paper && tectonic -X compile completion.tex`.

The computations check examples and small cases. The general proofs are independent of them. AI tools assisted with research, writing and review as described in the paper. No human peer review has taken place. Corrections are welcome through GitHub issues.

The paper, explanatory text and recorded results use [CC BY 4.0](LICENSE-CC-BY-4.0). The code uses the [MIT license](LICENSE).

[More mathematics by Saar Shai](https://github.com/SaarShai/mathematics)
