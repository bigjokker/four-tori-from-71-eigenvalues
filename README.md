# Four flat tori from 71 eigenvalues

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25652793.svg)](https://doi.org/10.5281/zenodo.25652793)

**bigjokker · Version 1.0.0 · 26 December 2026**

[Paper](paper.pdf) · [TeX](paper.tex) · [Link supplement](all-links.pdf) · [Verification](VERIFY.md) · [Length lists](lists.txt) · [Matrices](examples.json) · [Sources](SOURCES.md) · [Citation](CITATION.cff) · [Licenses](LICENSE.md)

How many eigenvalues determine a flat torus? Take the four flat five-dimensional tori in [the earlier construction](https://doi.org/10.5281/zenodo.25618718). **Six** isometry classes of flat five-tori agree on their first **70** positive Laplace eigenvalues. Exactly **four** remain at **71**, and those four have the same entire spectrum. The inverse argument allows real lattices of arbitrary shape and volume.

Eigenvalues here are for functions, in increasing order with repetitions, omitting zero. We divide by 4π² to work with squared lengths in the frequency lattice. To use the integers in this paper, divide the earlier construction’s squared lengths by another factor of 16. Every pair of opposite vectors accounts for two entries.

With the volume known, **55** eigenvalues suffice, and 54 do not. Without the volume, even the first **56** leave a continuous family. The 57th cuts the possibilities to sixteen. [Section 13](paper.pdf#page=22) gives the exact counts up to 71.

## Recover the answer before looking at the matrices

With Python 3.10 or newer, run this command in the extracted directory. It needs only [inverse.py](inverse.py), [arithmetic.py](arithmetic.py) and [lists.txt](lists.txt). It never loads the proposed representatives.

```text
python -I -B inverse.py P
```

The calculation usually takes a few seconds. Its output is

```text
P  16 bases  6 classes  pairs at 30 = [1, 1, 1, 1, 2, 5]
```

Each of the six classes has 34 pairs through squared length 29. All have a pair at 30, so positions 69 and 70 also agree. The 71st value is 31 for the first four and 30 for the last two. For the six matrices and a diagram, see [page 2](paper.pdf#page=2).

## What else is determined?

The same inverse calculation gives eight further spectra, each with exactly four classes, and eighteen spectra that each determine a single class. Two of those singletons agree through **430** positive eigenvalues. The two have the same volume. Table 1 gives the exact cutoffs for all 27 spectra.

Across the entire positive family of the opening example, five pairs of labels can always be matched orbit by orbit using a finite group of isometries. The sixth can be matched at exactly the six parameters where some labels become isometric. [Table 2](paper.pdf#page=18) and the [companion proof](all-links.pdf) give the full result on these four labels.

The agreement can last arbitrarily long. Section 12 varies the two singleton examples together and computes the exact first disagreement for every nonnegative parameter. Both full spectra continue to determine a unique torus, even though no fixed number of eigenvalues works across this family.

| Question | Where to start |
|---|---|
| How are real competitors exhausted? | [Sections 3–5, pp. 3–7](paper.pdf#page=3) |
| Why do the four members agree at all lengths? | [Sections 6–7, pp. 8–11](paper.pdf#page=8) |
| Which pairs have a matching by a finite group? | [Sections 8–9, pp. 12–14](paper.pdf#page=12) |
| Which quartets vary with the metric? | [Sections 10–11, pp. 15–18](paper.pdf#page=15) |
| How long can two equal-volume singletons agree? | [Section 12, pp. 19–21](paper.pdf#page=19) |
| What changes at 55 and 57? | [Section 13, pp. 22–23](paper.pdf#page=22) · [Separate check](transition.py) |
| Where are the inputs and the second proof? | [Appendices A–C, pp. 24–26](paper.pdf#page=24) |

The [verification guide](VERIFY.md) separates quick checks of the examples from the full inverse calculation and a second check of the 71-value result. The main checks use the Python standard library. Only the full computation for the companion proof requires [python-flint](https://pypi.org/project/python-flint/). The all-length identities and the passage from real competitors to finite tests have written proofs in the paper.

These results concern particular spectra. The maximum possible number of classes in dimension five and the full size of the earlier six-dimensional example remain open here.

AI systems assisted with the research, writing, proofs and programs. Review has been internal and AI-assisted; there has been no independent human peer review. No claim of priority is made.
