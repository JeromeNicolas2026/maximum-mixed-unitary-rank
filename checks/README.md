# The maximum mixed-unitary rank at fixed Choi rank

Computational material for revision v05b by Jérôme Nicolas. This directory contains the Python sources, finite data, expected outputs and two optional sets of further tests. It is self-contained after installation of the dependencies. All paths below are relative to the directory containing this file.

## What to run

The default command executes eight calculations. These cover the exact calculation supporting the lower bound at rank five, the certificate at rank seven, the three starting ranks 8, 9 and 10, and the extension by triangles for each of those three ranks. The paper proves the result at rank six by hand. The separate proof for every rank at least 22 uses the paper and its mathematical supplement alone. None of the programs below is a prerequisite for that second proof.

Use a fresh virtual environment with assertions enabled. The reference platform is 64-bit Linux with CPython 3.12.16 and python-flint 0.9.0. The optional suites also use NumPy 2.3.5 and SymPy 1.14.0. Install everything and run the main calculations with

    python -m pip install -r requirements.txt
    python -B run.py

Only python-flint is needed for the eight default and five secondary calculations. In a separate environment for just these calculations the installation command can therefore be shortened to

    python -m pip install python-flint==0.9.0

The runner verifies all the files listed in `SHA256SUMS` before launching a separate Python process for each calculation. It requires successful exit and byte-for-byte agreement of standard output with the supplied reference. Assertions are essential. Do not run Python with `-O`, `-OO` or `PYTHONOPTIMIZE` enabled. No network access is needed for any calculation.

| Command | Scope |
| --- | --- |
| `python -B run.py --hashes` | Check file digests only |
| `python -B run.py` | Eight main computations |
| `python -B run.py --secondary` | Five supplementary computations only |
| `python -B run.py --all` | All thirteen main and secondary computations |
| `python -B run.py --all --jobs 3` | Same thirteen, up to three concurrent processes |
| `python -B optional/analytic/run.py --strict` | Separate set of twenty optional checks of the analytic proof and related examples |
| `python -B optional/extensions/b2_extension.py 22 50 3 1,2` | Separate numerical experiment on the limiting sets in ranks 27 and 32, requiring GCC |

The last two directories have their own instructions. They are outside the thirteen computations in `--all`. The top-level hash verification also covers these directories.

## Reading the eight main computations

For an individual test change into the indicated directory and prefix the command with `python -B`. Keep the helper modules alongside the indicated files, as several starting ranks have local modules of the same name. The extension takes the corresponding starting directory as a command-line argument.

| Working directory | Command | Expected output | Quantity checked |
| --- | --- | --- | --- |
| `rank5` | `verify.py` | `expected.txt` | Initial evaluation rank 15, compatibility of the deformations, projected mixed derivative with integer determinant 840 |
| `rank7` | `verifier.py` | `sortie.txt` | Signs of the eight height variations, invertibility checks and final block rank 241 |
| `bases/rank8` | `verifier.py` | `verif.txt` | Height selection and normalized minor of order 55 |
| `bases/rank9` | `verifier.py` | `sortie.txt` | Two deformations, including the opposite diagonals, giving 38 + 33 = 71 |
| `bases/rank10` | `verifier.py` | `verif.txt` | Pentagon bounds, height selection and normalized minor of order 89 |
| `extension` | `etendre.py 8 ../bases/rank8` | `ext8.txt` | Common tests for one and two triangles and the 12 additional columns |
| `extension` | `etendre.py 9 ../bases/rank9` | `ext9.txt` | Same tests and 18 additional columns |
| `extension` | `etendre.py 10 ../bases/rank10` | `ext10.txt` | Same tests and 24 additional columns |

### Choi ranks five and seven

The rank-five program uses rational matrices to implement arithmetic in two quadratic fields. It reconstructs the bordered systems and the projection described in the paper. These calculations are for an example of length 18. They give no upper bound for channels on other rank-five supports.

For rank seven, the signs of the height variations are computed in real balls with the specified positive square roots. The ranks are bounded below by modular computations. In particular, the rank of the block matrix at truncation order six is 241, which exceeds 6 × 40. The part of the proof explaining why this forces rank 41 uses the analytic family of stationary points and the power series argument in the paper. Modular reduction by itself does not decide the signs of real expressions.

### Starting ranks eight through ten

For each starting rank `base.py` and `boules.py` define the reduced equations and the inclusion tests. Ordered pivot choices are recorded in `pivots.py`. Rank nine also uses `p1.py`, `curv.py` and `lift.py`, and rank ten uses `audit.py` for the pentagon estimates. The programs use rigorous ball operations. A nonzero determinant is certified by an enclosure excluding zero. An enclosure containing zero in a stationarity test is a consistency check. The exact identities come from the reduction in the paper together with the root inclusion and uniqueness arguments.

### Adding any number of triangles

The file `extension/data6.py` records the finite choices used by `etendre.py`. Each of the three runs checks the fields, the height conditions and the tests on one triangle and on two triangles, including the normalized minors of orders 42 and 18. The last determinant tests the remaining columns for the reference group. The passage to any number of triangles follows by the difference argument in the text. No loop over large ranks is required. The construction leaves the final perturbation parameters existential.

## Secondary computations

| Working directory | Command | Expected output | Role |
| --- | --- | --- | --- |
| `rank7` | `controle.py` | `controle.txt` | A second prime and a test of angular derivatives by quarter turns |
| `bases/rank8` | `extension.py` | `extension.txt` | A separate implementation specialized to the first starting rank |
| `bases/rank8` | `contre_epreuve.py` | `contre_epreuve.txt` | Quarter turns for the starting rank and its triangle extension |
| `bases/rank9` | `controle.py` | `controle.txt` | The 33 responses and their derivatives via the full bordered system |
| `bases/rank10` | `contre_epreuve.py` | `contre_epreuve.txt` | Quarter turns for the angular derivatives |

Some of these tests call modules used in the main calculation. Agreement does not supply independent proofs. In the specialized check for rank eight, the intervals for differences of velocities are required to contain zero and to have absolute value below \(10^{-60}\). This threshold is used only for the comparison of two formulas. All necessary determinant tests still use enclosures excluding zero.

## Interpreting a discrepancy

The reference files retain the original output labels, some in French. In these files `mineur` is a minor, `hauteur` a height and `perte` a decrease in height. `Rang final` denotes the final rank. The notation `[x +/- y]` denotes a ball with midpoint x and radius y.

A checksum failure identifies a changed or missing file. A process failure gives the program output and any traceback. A mismatch after successful exit gives a difference against the reference. Check the Python and dependency versions, display of ball radii, text encoding and line endings before interpreting such a mismatch. A matching log establishes reproducibility of the stated calculation. The mathematical arguments relating that calculation to channel length, including the classification of maxima and the use of small positive parameters, are in the paper.
