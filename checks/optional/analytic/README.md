# The maximum mixed-unitary rank at fixed Choi rank

Optional checks for revision v05b by Jérôme Nicolas.

## Relation to the analytic proofs

This directory concerns the proof for all ranks at least 22 using five starting ranks and groups of five new phases. The main text, appendices and mathematical supplement supply that proof. These checks are optional. The different construction with groups of three phases has its own certificates, described in the top-level README. This directory also preserves alternative calculations for the earlier constructions at 27–29. Those are independent examples, not the limiting sets obtained from 22–24. At 22 and 23 the program uses the previous parametrization of the heights. It checks those branches, without claiming agreement to every order with a different choice of auxiliary parameters. At rank 24 the five original profiles are used, since their subdivision for the extension leaves the set of contacts unchanged. These checks do not cover the subdivision, the extension by groups of five or a bound on the final perturbation. A separate diagnostic in the sibling directory ../extensions/ tests two limiting sets starting at rank 22.

The 22 test uses five adjusted height differences through four additional orders (modulo δ^22 at precision 18) and the remaining difference F modulo δ^18. The negative control changes degrees 16 and 17 separately. In the 25–29 calculation the reduced heights in base/jets.py are also compared through four further orders. A separate count of the 27 discarded profiles is required. In rank23/mineur.json the word indices start at zero. The order of profiles is (1,0), (2,0), (3,0), (4,0), (4,1), (1,1), (2,1), (3,1). Within each profile take lexicographically ordered subsets of ordinary positions 0,1,2,4,5,6 carrying A, with position 3 fixed by the second count. The first seven shifts are taken modulo three on D and zero on A. The final bit exchanges the reference phases when distinct.

The existence of real critical points, the branch with the correct signs, and exclusion of all other global maxima require the mathematical arguments in the paper. Neither exact matrix rank nor equality of formal coefficients proves these facts.

## Reproduction

The reference environment is 64-bit Linux with CPython 3.12.16, NumPy 2.3.5, SymPy 1.14.0 and python-flint 0.9.0. Use a fresh Python environment and leave assertions enabled. From the directory containing this file, run

    python -m pip install -r requirements.txt
    python run.py --strict

After installation all checks run offline. The runner starts each program in its own directory and compares its output byte for byte with the corresponding reference. A full run compares 20 outputs, comprising 16 main calculations, a check of the rank certificates by multiplication, two supplementary checks and a separate calculation of the exponent 38. The largest matrix eliminations may take several minutes. Programs run sequentially.

To start with the word counts, the five-phase calculation, the rank certificates by multiplication and the supplementary checks, run

    python run.py --only counts five products supplement --strict

To run the other groups, use

    python run.py --only base rank22 rank23 rank24 --strict

On a different platform, omitting `--strict` still requires all assertions to pass. If a reference differs, the runner prints the new output so that formatting and line endings can be inspected. Input file hashes can also be checked on Linux with

    sha256sum -c SHA256SUMS

## What the outputs establish

There are two distinct questions. Does a row represent a stationary contact at the stated height? Do the resulting rows span a space of the required dimension? A correct rank alone cannot answer the first question.

The files named `verifier.py` reconstruct the phases and check the original constraints, stationarity in every phase and the common height. A word specifies the letters before the internal symmetries act. One representative per word suffices for these equations, since the symmetries preserve the objective and constraint. There are 906 words in the eight checks below. Each row gives the precision for testing the original equations, with all products taken modulo the indicated power. The direct computation may need fewer coefficients.

| Choi rank | Words | Prime | Truncation | Evaluation rank |
| ---: | ---: | ---: | --- | ---: |
| 22 | 101 | 1777 | δ^18 | 461 |
| 23 | 112 | 1009 | t^18 | 505 |
| 24 | 113 | 1153 | t^28 | 551 |
| 25 | 116 | 1297 | δ^16 | 599 |
| 26 | 116 | 1297 | δ^40 | 649 |
| 27 | 116 | 1297 | δ^16 | 701 |
| 28 | 116 | 1297 | δ^40 | 755 |
| 29 | 116 | 1297 | δ^16 | 811 |

For the rank tests, the files named `direct.py` evaluate the ordered products on a selection of contacts, whereas the verifiers separate the rows using symmetries. Both tests use the same local branches. A lower bound from any selected rows also holds for the full matrix. Failure on a subset does not imply a rank defect on the full set.

### Guide to the main checks

* `counts.py` enumerates words and their symmetry images independently of the series code, including the two orders of the reference pair at rank 23.
* `five/verify.py` checks the identities, derivatives and finite matrices of the five-phase appendix. The small determinants and the four-dimensional calculation in the proof are checked in addition to the ranks of the larger matrices.
* `base/examples.py` checks the fourth-order height expansion, pentagon corrections, factorization on the grids, signs, a norm modulo 37 and the three-by-three determinant formed from four words. The first four coefficients of the latter are 0, 188, 679 and 86 modulo 1297.
* `base/hauteurs.py` solves the interpolation problem by determinants and checks the 27 excluded profiles. The files with the same name at ranks 22 and 23 verify their respective comparisons.
* `base/verifier.py` tests all 116 words in each of the five chains. The invariant and one-position sectors use the full lists of words. The two-position test in this program takes at most four eligible words from each profile. The separate supplementary test uses all eligible words. In the projection tests the indices 0, 1 and 3 label profiles. In lines beginning with `Position` the positions are indexed from zero, counting the optional asterisk.
* `rank23/mineur.py` reconstructs a square minor in the row and column order recorded in `rank23/mineur.json`. Its last line gives (448, 191), the valuation and leading coefficient of its determinant modulo 1009. These two numbers play a different role from the sufficient Taylor degrees in the rank tests.
* The modules `jets.py`, `orbits.py` and `sem8.py` generate the branch data. Conjugate expressions are formed before specializing the coefficients. The closure loops in the three copies of `jets.py` explicitly reject exhaustion of the iteration budget. The corresponding iteration in `sem8.py` returns only after its convergence tests pass.

### Checking 45 blocks by multiplication

For a shorter route to the rank calculation at 25–29, run

    python run.py --only products --strict

The program `base/products.py` calls the ordinary verifier to rebuild the entries and check the phase equations. It bypasses the verifier’s rank eliminations. For each of the five chains the program checks one invariant block and eight one-position blocks. In the names `pos1`, `pos2`, and so on, positions are counted from one. The asterisk counts as a position but has no one-position block.

The array file `base/products.npz` contains selected row indices and coefficient matrices for each block. Let A be the matrix of the selected rows, r its row count and C the given matrix polynomial. For each coefficient through degree h the program multiplies out

    A C = δ^h I_r  modulo δ^(h+1).

The product after division by δ^h has invertible constant term. Thus A has row rank r over the Laurent series field. This only uses the certified coefficients through degree h, even when a determinant of size r has much higher valuation. For the invariant blocks h is 12, 38, 12, 38 and 12 in increasing order of rank. The other exponents are at most 14. The program checks the integer accumulation bound before using signed 64-bit matrix multiplication.

For readers interested in finding such matrices, `base/make_products.py` writes `base/generated.npz` alongside the supplied data. The generator is optional and is never called by the verifier. These 45 products cover the invariant and one-position blocks. The two-position blocks and profile differences are treated analytically.

### Supplementary checks of the hand arguments

The pair and projection calculations check the conclusions of the hand arguments for the original chains. Neither argument requires these calculations.

In `base/pairs.py`, the positions are indexed from one, counting the asterisk. It is never an endpoint. Each list gives the cumulative pivot counts starting with Taylor degree zero and stopping as soon as the full dimension is reached. The program checks all 28 pairs in each of the five chains, including the two triangle pairs separated only by an asterisk.

| Pair | Number | Cumulative pivot counts |
| --- | ---: | --- |
| Neighboring triangles after removing the asterisk | 27 | 4, 4, 4, 4, 6, 8 |
| Other triangle pairs | 86 | 4, 8 |
| Triangle and pentagon | 26 | 16 |
| Two pentagons | 1 | 32 |

The program `base/negative.py` first checks the equations modulo δ^8 with the prescribed sign. For each of the five chains it then reverses the area term in the angular gradient alone and requires detection of a stationarity error. A second test forces the closure loop to stop after one pass and checks that the guard rejects the result. A third test removes the only rank-25 contact of profile 8. The invariant pivot count drops from 87 to 86. The upper bound after this deletion follows from the profile interpolation argument. Finally, the test changes a single coefficient of the rank-25 invariant witness in memory. The product test must reject the change at degree 12.

### Why degree 38 occurs at the singleton

Run the following command to repeat the optional calculation about the coefficient of degree 38 at rank 26.

    python run.py --only coupling --strict

The computation uses only the included modules in base/. It considers the chain at 26 and, as a cross-check, the earlier chain at 28. The latter is a separate example and is not required for the proof. All the following orders refer to the indicated reduction modulo 1297, with precision modulo the 39th power of δ.

The 107 invariant columns are ordered as in verifier.py. R denotes the conjugate of L and Q denotes a squared modulus in the program. Replace 11 columns by functions of the profile as explained in Part I of the mathematical supplement. Within each profile split the words by their bit at position 5. Take differences within each group relative to its first word, followed by differences between those representatives whenever both groups exist. Order the eight remaining local columns last, as in Part I, using the two orientations of each product. The resulting block matrix has upper row (B,0), lower row (C,D), where D is printed as L. The upper block has 99 rows and B has 88 columns. In a separate test the entire sector is checked after deletion of L9,R9 using the two physical relations.

The algorithm constructs a column transformation V for B and a row transformation U for D, with unit determinants in the power series ring. After removal of the prescribed powers from each transformed column of BV and each row of UD, the leading columns and rows have full rank. This is checked by explicit multiplication. Once these columns and rows have been completed to bases, the only block that can increase the largest inverse pole is UCV. An entry of order v in that block contributes α+β−v, where α and β are the corresponding row and column exponents. At 26 only the triples (28,15,9) and (28,21,11) exceed 32. The latter gives 38 and has leading coefficient 351. The full test also gives 38. Entries zero through degree 38 cannot change the maximum since 28+21−39=10.

This calculation concerns a diagnostic in the optional check. The real rank proof eliminates the two diagonal blocks separately. No exponent from this computation is used to prove an analytic assertion.

## Scope

All inputs are included. Reference outputs use the extension `.txt`, except for the `.out` files at rank 24. Exact checks of truncated equations and finite matrices complement the analytic arguments in the paper. The existence of real branches, global exclusion of other maxima and the exclusion of shorter decompositions use those arguments. No numerical perturbation parameter for an extremal channel is asserted. Appendix C of the paper gives a self-contained proof of the upper bound from the earlier preprint [Quadratic growth of the mixed-unitary rank of quantum channels](https://doi.org/10.13140/RG.2.2.20559.52648).
