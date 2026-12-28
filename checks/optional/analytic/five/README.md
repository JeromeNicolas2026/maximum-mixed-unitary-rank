# Five phases and three fields

Run the following command with Python and SymPy from this directory.

    python verify.py

The deformation and all rank tests use rational arithmetic with the basis 1, i sqrt(3) for complex entries. The elementary moment checks also use sqrt(5) symbolically. It requires no input files. Compare the output with expected.txt. The code checks the icosahedral moment identities, the angular Hessians, the radial derivatives, the maximizing indices of the linear perturbations, the reflection orbits, both systems for equal critical values, the three first-order rank tests and the two-coordinate test for the last two independent variations. The last 2 by 2 determinant is −5p₃/3. The 5 by 5 cross-check is expressed with the two imaginary directions divided by √3. Analytic continuation, the global bound and the choice of rotations are proved in the text.

The small certificates for the first-order rank tests are verified by assertions in the block immediately before `two_lists`. They include the four-by-four determinant −40960/81. The output also records the larger rank tests for comparison.
