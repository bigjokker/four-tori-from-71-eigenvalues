# Reproducing the finite calculations

Run the commands from the directory containing [paper.pdf](paper.pdf) and [check.py](check.py). Use Python 3.10 or newer on Windows or Linux. The tests in Parts 1–6 need only the standard library. Part 7 identifies one optional dependency for the companion proof. All tests run offline on one core and write results to standard output. A failed check raises an exception or returns a nonzero exit. Keep the terminal output if reporting a problem.

## 1. Check the files and the supplied examples

```text
python -I -B check.py --files
python -I -B check.py --quick
```

The first prints `PASS 25 file hashes`. It compares the 25 payloads to [SHA256SUMS](SHA256SUMS), ignoring extra local files. To check a downloaded archive against a trusted copy, compare its external digest as well.

The second finishes with `PASS input checks`. It checks the example Gram matrices, the listed congruences and isometries, the common prefixes, the first differing counts and the automorphism groups of the quartet members. A dash in the Classes column means that competitors have yet to be enumerated. The quick run compares only the supplied examples.

## 2. Recover the classes from the lengths

```text
python -I -B inverse.py P
python -I -B inverse.py S3 --json
python -I -B inverse.py all
```

Each line of [lists.txt](lists.txt) gives a name, an inclusive bound L, then the complete list of squared lengths through L with one entry per antipodal pair. Repetitions matter. For P the 34 entries are those on [page 2](paper.pdf#page=2). The other eight lists are in [Appendix A](paper.pdf#page=24). Copy just [arithmetic.py](arithmetic.py), [inverse.py](inverse.py) and [lists.txt](lists.txt) together to test independence from the model data.

The last command takes about a minute on one recent desktop. The optional `--json` form gives a representative H and the count of accepted bases in each class. The choice of basis and the order of the classes can differ from the paper. In all files, a row x has squared length x H xᵀ / 2.

| List | Through L | Pairs | Accepted bases | Classes | First decisive index for the quartet |
|---|---:|---:|---:|---:|---:|
| P | 29 | 34 | 16 | 6 | 71 |
| S1 | 78 | 37 | 22 | 6 | 75 |
| S2 | 78 | 36 | 7 | 5 | 73 |
| S3 | 89 | 32 | 18 | 6 | 73 |
| S4 | 63 | 41 | 5 | 5 | 95 |
| S5 | 147 | 37 | 5 | 5 | 75 |
| S6 | 90 | 30 | 19 | 10 | 65 |
| S7 | 45 | 32 | 8 | 5 | 65 |
| S8 | 38 | 35 | 15 | 6 | 71 |

The last column uses the next counts and the all-length identities. It is proved by the argument on [page 7](paper.pdf#page=7). One check on the convention is S3. The other two classes give three and four pairs at 90. The second of them agrees with the quartet for 72 positive eigenvalues.

## 3. Check the full result and the basis changes

```text
python -I -B check.py
python -I -B check.py --example P --json
```

The first command takes about a minute on the same machine and ends with `PASS`. It repeats the inverse search and compares the survivors with [examples.json](examples.json), including separation by integral isometry. It also checks the ranks of the shell matrices. The second command reports the complete P calculation in JSON. Omit `--example P` to obtain all nine JSON records.

- The **Classes** column counts all classes giving the exact list through L. **Before** counts the classes still matching the quartet one positive eigenvalue before its sharp index. **Singletons** gives the individual sharp indices of the other classes in the order of the paper.
- Each item in `survivors` has a matrix, model and basis change U. It satisfies `matrix = U H_model Uᵀ` with determinant of U equal to 1 or −1. Counts in `inverse.counts` use zero for missing keys. The keys `rank3`, `rank4`, `boxes4`, `points5` and `boxes5` give the first five numerical columns on page 6.
- Entries of `comparison.differences` are the first differing positive index, the squared length causing it and the two multiplicities in antipodal pairs. For S1 the two extra classes have the record `[431, 160, 2, 1]`. In each row T denotes the common spectrum of the quartet.
- The data in `ranks` supply the degree-two and degree-four tests on pages 13–17. [moments.py](moments.py) uses reduction modulo 10007 for lower bounds. For the two cases needing the quartic upper bound 68 it also eliminates over the rationals.

## 4. A different proof of the principal cutoff

```text
python -I -B check71.py
```

[check71.py](check71.py) imports none of the first implementation. It uses the 35 pairs through 30 printed in Section 2, the four reference matrices and one lower-bound witness in [examples.json](examples.json). It repeats the finite part of [Appendix C](paper.pdf#page=26) using coordinate bounds and a binary projection. It takes about 15 seconds on the same computer. Expect counts 27, 751 and 2081, then 2, 2, 6 and 2 for L2, L3, L4 and F. Both proofs use the saturation argument on page 3. They are two algorithms by the same author.

## 5. Check the pair with a delayed disagreement

```text
python -I -B delay.py
python -I -B delay.py --at 1/3
```

The two extra classes in S1 have the same volume. [Section 12](paper.pdf#page=19) adds the same term to both norms. [delay.py](delay.py) checks the two short lists and four possible last columns, and it redoes the 81 half-step cases in that proof. Eight bases survive at 80 of the parameters, and sixteen at the remaining one. Each time there are two isometry classes. The full `check.py` includes these tests and verifies that the starting matrices are exactly S1’s two extra classes.

The optional argument takes a nonnegative rational number. For 1/3 the first different squared length is 484/3, with two pairs against one. The first differing positive index is 439. This extra calculation compares the two actual ellipsoids. Its cost grows with the parameter. The proof for all real parameters uses the layer argument on pages 19–21.

## 6. Find the exact changes at 55 and 57

```text
python -I -B transition.py
```

[Section 13](paper.pdf#page=22) asks how many tori have a given prefix if the final observed length could have further copies. Use [transition.py](transition.py) separately from the main `check.py` run. It takes the P line of [lists.txt](lists.txt), [arithmetic.py](arithmetic.py) and [inverse.py](inverse.py). It can be run without the example matrices. Allow about a minute on one recent desktop. Expect

```text
Length 29 fixed presentations 37 classes 16 open boxes 0
Length 28 fixed presentations 159 classes 67 open boxes 6
PASS
```

The four entries before 16 already exclude a larger lattice by the averaging argument on page 22. The program also applies its half-sum test before using missing multiplicities to discard a box.

The open boxes parametrise a single interval. The two endpoints are also among the 67 classes. The calculation tests the two determinant polynomials and matches both ends of each interval by the same basis change. It checks the moving lengths by the two endpoint ellipsoids. The conclusions for all real parameters use linearity of each squared length and the quadratic determinant in [the proof](paper.pdf#page=23).

The optional `--details` form prints the isometry representatives, counts and the endpoint matrices as JSON. The row labels are cutoffs in squared length. At 29 the histogram tells how many of the sixteen classes have each positive number of pairs of that length. The six with exactly six such pairs each have at least one pair at 30. Requiring just the first pair at 29 or at 28 counts a tie correctly even when only the first sign of the pair has been heard.

## 7. Test finite group links on the whole family

The [companion proof](all-links.pdf) treats the six pairwise comparisons among the four named members. Its two short checks use only standard Python and can be run separately.

```text
python -I -B symmetry.py
python -I -B link_shells.py
```

[The first](symmetry.py) finds all six merger parameters and the automorphism orders in [Table 2](paper.pdf#page=18). It constructs all possible images of each vector of an independent frame, including both signs. [The second](link_shells.py) tests the gluing conditions over complete periods, verifies the pure lattice bases, their levels and the shift bound, and checks all 108 nonzero joint profiles in the small rectangle A ≤ 224, B ≤ 288 directly on the two full lattices.

To reproduce the entire graph calculation, use an environment with [python-flint 0.9.0](https://pypi.org/project/python-flint/0.9.0/) installed. A Python 3.11 or 3.12 virtual environment containing the package works with the isolated mode flag. The commands run offline once the dependency is available. Allow a few minutes and about 500 MiB. The first command is a short subset of the second. It prints the six `direct rank` lines of the output below and ends with `DIRECT ONLY`. The full run ends with `PASS`.

```text
python -I -B links.py --direct
python -I -B links.py
```

The full [reader](links.py) recomputes the geometry and shell sums, including the origin tests for both harmonic decompositions. For the free cost, include A through 768 or B through 8960. The ranks over the rationals and modulo 10007 must agree at every prefix in [Section 6](all-links.pdf#page=8). Look for the following output.

```text
462 retained rows and 8526 collision parameters
1997 ties with loss and 624 longer checks
Last fractions 1/9 1/3 1/2 3/5 1 13/9 3 13/3 9 13 39 117
1/2 direct rank 137
3/5 direct rank 137
1/9 direct rank 128 choices 127 largest list 3133
13/9 direct rank 128 choices 33 largest list 64
9 direct rank 134 choices 17 largest list 9
117 direct rank 134 choices 15 largest list 18
PASS
```

The direct check starts from the printed set of six parameters outside the merger set. It does not prove those are the only six left to test. In the final four rows a match of individual values can impose constraints even on the three universal forms. For these six parameters the reader uses exact rational arithmetic. Its basis for the kernel of the shell sums begins with the three universal forms. A system of choices is settled only if every coordinate after the first three must vanish. A kernel of dimension three can still contain directions outside their span. See [pp. 11–12](all-links.pdf#page=11) for the reason this resolves the remaining cases.

## What the programs establish

[arithmetic.py](arithmetic.py) implements square completion, ellipsoids and integral basis changes. [inverse.py](inverse.py) branches on forced entries and covers all remaining real intervals by the corner argument. If a required positivity check, a lower-rank deficit or a terminal assignment remains unresolved, it stops. Its hypotheses were chosen for these nine inputs. The programs do not claim to solve arbitrary inverse problems.

[matching.py](matching.py) verifies the finite data for the congruence constructions. A finite comparison alone cannot prove equality at every length. Read Sections 6–7 for the maps, Sections 8–9 for the link obstruction, and Sections 10–11 for the deformation and specialization proofs.

## Rebuild both PDFs

The two manuscripts use Tectonic 0.17.0. Put [paper.tex](paper.tex) and [all-links.tex](all-links.tex) in a fresh directory. Run `tectonic paper.tex` and `tectonic all-links.tex`. The author build used UTC and `SOURCE_DATE_EPOCH=1798243200`. The engine may need to obtain TeX files the first time. The mathematical checks do not require TeX. Differences in fonts, engine and build settings can change PDF bytes.
