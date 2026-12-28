# The maximum mixed-unitary rank at fixed Choi rank

**Jérôme Nicolas** · [ORCID](https://orcid.org/0009-0000-8574-8103) · Manuscript v05b · 29 December 2026

[Paper and mathematical supplement (PDF)](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Computational certificates](checks/README.md)

A quantum channel of Choi rank $r$ can be written with $r$ Kraus operators. If it is a mixture of unitary conjugations, how many terms can the shortest such mixture require? Write $M(r)$ for the largest possible answer over all matrix sizes.

## Main result

Theorem 1.1 establishes

$$
M(r)=r^2-r-1 \qquad (r\ge 6).
$$

For every such $r$, each integer from $r$ to $M(r)$ occurs as the mixed-unitary rank of a Schur multiplier in every matrix size $n\ge r+1$. Among Schur multipliers, $r+1$ is the smallest size at which the maximum is attained.

| Choi rank $r$ | $M(r)$ | Status |
| --- | --- | --- |
| 1, 2, 3 | 1, 2, 5 respectively | Previously known |
| 4 | 10 or 11 | Open |
| 5 | 18 or 19 | Section 17 raises the lower bound from 17 to 18 |
| 6, 7 | 29, 41 respectively | Sections 9 and 10 |
| 8 and above | $r^2-r-1$ | Sections 11–16 |

The two unresolved ranks illustrate a difficulty with the lower bound. At rank five, the construction starts with eighteen isolated minima, yet their matrices span only fifteen dimensions. Moving the subspace that contains the phase vectors raises the dimension to eighteen. Section 17 also proves that the same subspace cannot give nineteen terms.

## Reading the paper

Section 2 converts a question about the shortest decomposition into a question about the span of matrices at a common maximum. Appendix C proves the upper bound for arbitrary mixed-unitary channels. Section 18 gives a claim-by-claim guide to the computations.

| Goal | Where to read | Computations used in the proof |
| --- | --- | --- |
| Exact result for every $r\ge22$ | Sections 2–8, Appendices A–C and the mathematical supplement | None required |
| Exact result for $r=6$ | Sections 2 and 9, Appendix C | None required |
| Exact result for $r=7$ | Section 10 | [Real signs and modular ranks](checks/rank7/verifier.py) |
| Exact result for every $r\ge8$ | Sections 11–16 | [Three starting examples](checks/bases) and [the extension by triangles](checks/extension) |
| Lower bound at $r=5$ | Section 17 | [Exact rational calculations](checks/rank5/verify.py) |

The two proofs overlap for $r\ge22$. The construction beginning at ranks 8, 9 and 10 adds any number of triangles at once. The proof beginning at ranks 22 through 26 adds groups of five phases. The final small perturbations are chosen by existence arguments. The programs certify the finite calculations used in those arguments.

## Reproducing the certificates

Run the following commands from the repository root in a fresh Python environment. The reference environment is 64-bit Linux with CPython 3.12.16. Keep Python assertions enabled.

~~~sh
python -m pip install -r checks/requirements.txt
python -B checks/run.py --hashes
python -B checks/run.py
~~~

The last command checks the eight main calculations. The runner compares each output byte for byte with the supplied reference. For the main and secondary computations alone, the only external dependency is python-flint 0.9.0.

~~~sh
python -B checks/run.py --all
python -B checks/optional/analytic/run.py --strict
~~~

The first command runs all thirteen main and secondary calculations. The second runs twenty optional checks of the analytic construction and related examples. A separate [numerical experiment at ranks 27 and 32](checks/optional/extensions/README.md) requires GCC and is outside both suites. No theorem relies on that experiment. See the [reproduction guide](checks/README.md) for individual commands, interpretation of the results and details of the additional checks.

## Compiling the paper

The article, bibliography, figures and mathematical supplement are in one source file. Run pdfLaTeX three times for the cross-references and contents, or open [main.tex](paper/main.tex) in an empty Overleaf project and select pdfLaTeX.

~~~sh
cd paper
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
~~~

## Citation and related work

Please cite this manuscript as Jérôme Nicolas, *The maximum mixed-unitary rank at fixed Choi rank*, version v05b. To identify a specific copy, include its Git commit or release link.

[Quadratic growth of the mixed-unitary rank of quantum channels](https://doi.org/10.13140/RG.2.2.20559.52648) proves the upper bound for $r\ge3$ and the earlier quadratic lower bounds.
