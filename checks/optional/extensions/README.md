# A direct test of the limiting sets in ranks 27 and 32

This is a supplementary numerical experiment for the extension by groups of five phases. It uses the limiting set of contacts in the paper. It does not evaluate the final channel at a prescribed positive perturbation, and no theorem in the paper relies on it. The programs use the indexing of the five starting examples.

## Run the experiment

Use the Python dependencies in the top-level `requirements.txt`. This experiment also requires a working GCC installation with the C math library and a temporary directory in which an executable may be run. From the present directory use

    python -B b2_extension.py 22 50 3 1,2

The first argument selects the old rank 22, the second is the denominator of its parameter 1/50, and the third chooses 10^(-3) in the local five-phase calculation. The last argument requests both one and two additional groups. The direct calculation uses a default precision of 640 bits. The program compiles `recherche_tore5.c` with `gcc -O2` and `-lm` in a temporary directory and runs the resulting program automatically.

Compare with `reference.txt`. Ignore only the elapsed times after `listes`, `blocs`, the two direct tests and the final summary. The recorded run took 527 seconds and a repeat on another machine took 412 seconds. Both gave the same other output lines. Expect substantial variation in time and memory use with the platform. This program is excluded from the byte-for-byte comparison in the top-level runner.

## What is being tested

The program reconstructs the old contact data and the three distinguished lists of lengths 20, 14 and 10. It tests interactions involving one added group and two added groups, then forms two large evaluation matrices directly. The pseudorandom choices use NumPy's default generator with seed 1. In the two direct tests the original columns are the constant and the real and imaginary parts of the ordered upper triangular products.

| Added groups b | Choi rank | Sampled points | Original columns | Order of compressed square matrix |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 27 | 1,201 | 703 | 701 |
| 2 | 32 | 1,641 | 993 | 991 |

The output calls the square test a minor. The program actually takes integer combinations of the columns and rows. If the resulting square matrix G admits an approximate left inverse Y with a certified bound on the norm of I − YG below one, the rank of the uncompressed matrix is at least the displayed order. This test is performed in ball arithmetic. The software also checks a dimension identity at finitely many integers. The argument for all b is the algebraic one in the paper.

## Scope of the numerical checks

The Python modules use Arb for root enclosures and matrix tests, with NumPy used for exploratory steps and sample selection. The C program checks a cover of the five-dimensional torus by subdividing boxes, comparing heights and gradients and testing concavity. It uses ordinary double-precision floating point, standard trigonometric functions and a safety margin of 10^(-9). It does not enclose all rounding errors by interval arithmetic. The printed global counts should therefore be read as diagnostics. The analytic proofs of exhaustiveness and of the passage to small positive perturbations are independent of this experiment.

For additional experiments the interface accepts the starting ranks 23, 24, 25 and 26 with respective arguments `23 100 3 1,2`, `24 30 12 1,2`, `25 50 3 1,2` and `26 50 3 1,2 700`. The last case raises the precision of the direct test. Only the calculation starting at 22 has a reference output supplied and compared for this release.
