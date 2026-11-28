# The third moment distinguishes two five-dimensional quantum measurement triples

[中文说明](README.zh-CN.md) · [Letter](paper/letter.pdf) · [Supplemental Material](paper/supplement.pdf)

Use the same Haar-random pure state for three mutually unbiased projective measurements. Let S be the sum of their Shannon entropies with natural logarithms. For the two inequivalent classes in dimension five the means and variances agree. We prove that the third central moment of S for ABC exceeds that for ABE by approximately **0.0080858888596141 nats³**, using the basis labels of Serino et al. This identifies the first distinguishing moment of the distributions studied in their Fig. 2. [Experimental and numerical study](https://doi.org/10.1103/v24q-sl6n)

A transform of the Rényi entropy sum distinguishes the two distributions for orders 1/2 and 2. At order 2 this transform is the success probability of a six-copy collision test. Six copies are minimal for a common classical rule with independently relabeled outcomes, single-copy basis measurements, and one unknown Haar state per block. Bounds on the minimum entropy are a separate question.

## Reproduce

From this directory, run the deterministic Python 3 checks.

```sh
python scripts/check_shannon.py
python scripts/check_moments.py
python scripts/certify_shannon.py
```

The first evaluates a bounded, nonnegative integral on the unit cube with three Gauss–Legendre rules. The order-96 discretization bound before floating-point roundoff is below 3.6 × 10⁻¹⁵ nats³. The second checks the six-copy calculation separately. The third integrates a power series with rational weights, a tail bound, and directed decimal rounding; it encloses the Shannon gap between 0.0080858888596141015350 and 0.0080858888596141015597 nats³. [Series certificate](scripts/certify_shannon.py) · [Shannon quadrature](scripts/check_shannon.py) · [Collision-moment check](scripts/check_moments.py)

The [Letter](paper/letter.tex) and [supplement](paper/supplement.tex) have REVTeX 4.2 sources. To compile with TeX Live and latexmk, run `latexmk -pdf -halt-on-error letter.tex` and `latexmk -pdf -halt-on-error supplement.tex` inside `paper/`. The bundled PDFs are locally rendered reading copies. [GitHub Actions checks](.github/workflows/check.yml)

## Formal check

Lean checks the sign of a difference of reciprocal factors and the polynomial factorization used in the positive integral. The Haar reduction, Bargmann multiplicities, infinite integrals and physical moment statements have analytic proofs. Use Lean 4.36.0 and run `lean lean/PaperKernel.lean` from the repository root. [Lean source](lean/PaperKernel.lean)

This is an unsubmitted AI-assisted research manuscript, released for independent scrutiny.
