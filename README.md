# Infinitely many quadratic twists of rank exactly two for every elliptic curve over ℚ

任意有理数域上的椭圆曲线是否都有无穷多个秩恰为二的二次扭曲？

**[Read the manuscript (PDF)](output/pdf/Exact_Rank_Two_Twists.pdf)** · [LaTeX source](output/pdf/Exact_Rank_Two_Twists.tex) · [Verification script](checks/verify.py)

## Status

This research draft proposes a conditional proof. The argument assumes the rank parity statements (P) and the Riemann hypothesis for Dedekind zeta functions (H), as specified in Section 1. The new arguments await independent review.

## Main idea

For a fixed elliptic curve $E/\mathbb{Q}$, the target is to find infinitely many distinct signed squarefree integers $d$ such that

$$\operatorname{rank} E^d(\mathbb{Q})=2.$$

The construction gives a rational point of infinite order on twists of even rank. The proposed two-descent bound then excludes rank four and above.

| Section | Argument |
| --- | --- |
| 1–2 | The analytic rank bound and the local descent criterion |
| 3–4 | Irreducible two-division cubic, including the cyclic and symmetric Galois groups |
| 5–6 | Curves with three or one nonzero rational points of order two |
| 7 | Counting distinct squareclasses using canonical heights |
| Appendix A | Two prime coordinates and a prime quadratic norm |

Two steps deserve particular scrutiny. Proposition 4.1 estimates the distribution of auxiliary Selmer dimensions. Lemma A.1 extends the prime-value argument to the real quadratic case with prescribed congruences.

## Reproduce the finite checks

From the repository root, run the following command with Python 3.10 or later. The script uses only the standard library.

```sh
python checks/verify.py
```

The script checks numerical inequalities with rational arithmetic, enumerates 32 local graph configurations, tests transition probabilities through dimension eight and checks the Poisson phase identity on a finite grid. The asymptotic estimates and the global proof remain outside the scope of these tests.

## Build the manuscript

Run pdfLaTeX twice from the repository root to resolve cross-references.

```sh
pdflatex -no-shell-escape -halt-on-error -output-directory=output/pdf output/pdf/Exact_Rank_Two_Twists.tex
pdflatex -no-shell-escape -halt-on-error -output-directory=output/pdf output/pdf/Exact_Rank_Two_Twists.tex
```
