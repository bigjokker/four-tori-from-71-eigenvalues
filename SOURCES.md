# Sources, examples and scope

## Earlier work

The four lattices P are from bigjokker, [*Four isospectral flat tori in dimension five and eight in dimension six*, version 1.0.0](https://doi.org/10.5281/zenodo.25618718). The names L2, L3, L4 and F, coordinate bases and congruences are retained. The earlier squared length is divided by 16. In the row convention of this [data file](examples.json), H is the earlier Gram matrix divided by eight. The bases, now under `P.ambient` inside `spectra`, are unchanged. The earlier paper proved a lower bound of four classes. The present paper proves the complete count and the sharp cutoff for that example. Section 6 includes the matching argument in the current notation to make the paper self-contained.

The earlier article and its data remain the work of bigjokker under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). This package includes the rescaled five-dimensional data. It makes no determination of the six-dimensional example’s full fibre.

## Inputs that can be checked from the paper

- [lists.txt](lists.txt) expands the nine printed lists, with each squared length repeated once for each antipodal pair. It is sufficient for the inverse calculation.
- [examples.json](examples.json) gives all 54 proposed classes, including the eighteen alternatives found during reconstruction. The eight further quartets use the two constructions in Section 7. Their defining parameters are printed there. The file supplies integral bases and isometries so that the identification at the shared member C can be checked by multiplication. No census data or external library is needed.
- Each list in `spectra` gives `H` for the quartet and `rivals` for the alternatives. For S1–S8, `weights`, `k` and `triangle` describe the construction modulo three. The four-space metric, line weight, binary covector, two labels, common-space map and bases appear in `flag`. The paper uses the printed word order for the ternary coordinates. The first binary coordinate is the least significant bit.
- [delay.py](delay.py) reconstructs the two forms of Section 12 in the order x, y, z, s, r. For the minus form it reflects y and z. The full check carries both matrices back to the paper’s basis. This calculation also works with just [arithmetic.py](arithmetic.py).
- [transition.py](transition.py) uses the list for P without [examples.json](examples.json). A separate internal reading suggested studying the interval at 28. The subsequent endpoint, determinant and incomplete-shell arguments are given in Section 13.
- [symmetry.py](symmetry.py), [link_shells.py](link_shells.py) and [links.py](links.py) use the four original bases. The isometry calculation gives a direct check of the six parameters previously identified in an internal count. The proof of the complete finite group graph is in [the supplement](all-links.pdf).

## Reading the arguments

[Nilsson, Rowlett and Rydell](https://doi.org/10.1090/bull/1770) explain the correspondence between flat tori and Euclidean lattices. The saturation argument uses the identity in [Martinet, Proposition 2.1](https://arxiv.org/abs/1403.1457), proved again on page 3. The invariant quartic argument is related to the moment method described in [Nebe’s survey of Venkov’s theory](https://www.math.rwth-aachen.de/~Gabriele.Nebe/papers/venklat.pdf). The paper includes its own five-dimensional proof. The cited works are background or acknowledged sources. The programs make no network requests.

An isometry, a matching using a finite group, and equality of length lists are different conditions. In particular, a missing edge in a link graph concerns matching under one finite group, allowing arbitrary placements. It does not exclude a composition of matchings. Theorem 10 in Section 11 allows a locally finite set of rational parameters in the claim about *all* competitors. Theorem 11 concerns the four given labels for *every* parameter. The coefficient bound for this stronger graph calculation uses the classical discriminant, as in [Zagier, Section 2.4, formula (22) and Proposition 7](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf#page=20). The supplement derives the necessary transformation law and index bound. The optional dependency [python-flint](https://pypi.org/project/python-flint/0.9.0/) provides exact rational and finite-field matrix arithmetic. Section 12 is a different family and covers every real nonnegative parameter.

This work is AI-assisted. Its internal checks are described in the [verification guide](VERIFY.md). Neither a formal proof assistant nor an independent human referee has certified it.
