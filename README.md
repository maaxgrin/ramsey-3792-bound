# Ramsey 3.792 bound

This repository contains a proof note and verifier for an improved upper bound
on the exponential growth constant of diagonal Ramsey numbers.  The
corresponding entry on the optimization problems page is

https://teorth.github.io/optimizationproblems/constants/17a.html

Writing `R(k)=R(k,k)`, the certificate proves

```text
limsup_{k -> infinity} R(k)^(1/k) <= 3.791993699438612 < 3.792.
```

The proof applies Theorem 13 and Lemma 14 of Gupta--Ndiaye--Norin--Wei,
*Optimizing the CGMS upper bound on Ramsey numbers*
([arXiv:2407.19026](https://arxiv.org/abs/2407.19026)).  The new computation
uses an explicit degree-14 perturbation and verifies the resulting inequalities
on the full interval `(0,1]`.

## Files

- `ramsey_3792_bound.pdf`: proof note.
- `ramsey_3792_bound.tex`: LaTeX source for the proof note.
- `verify_ramsey_3792.py`: standalone interval verifier.
- `ramsey_3792_certificate.json`: coefficient and subdivision data.

## Verification

Install the Python dependency and run the verifier:

```bash
python -m pip install -r requirements.txt
python verify_ramsey_3792.py ramsey_3792_certificate.json
```

The expected output begins with

```text
PASS
```

and ends with

```text
conclusion: limsup R(k,k)^(1/k) < 3.792
```

The verifier combines an analytic estimate on `(0,10^-3]` with interval checks
on `[10^-3,1]`.  For the included certificate it reports

```text
minimum interval slack > 2.32986945779763307476658e-8
```

The GitHub Actions workflow runs this verifier on push and pull requests.

The proof and verifier were prepared with assistance from GPT-5.5 Pro.

## References

- Gupta, P.; Ndiaye, N.; Norin, S.; Wei, L. *Optimizing the CGMS upper bound on
  Ramsey numbers.* arXiv:2407.19026, 2024.
- Grinsztajn, M. *A new upper bound for diagonal Ramsey numbers.*
  Proof note and certificate in this repository, 2026.
