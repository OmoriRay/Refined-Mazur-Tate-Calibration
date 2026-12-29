# Cyclotomic Calibration, Integral Obstructions, and Tame Contact Normalization for Refined Mazur--Tate Elements

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25701587.svg)](https://doi.org/10.5281/zenodo.25701587)

Preprint v3.1.0, December 29, 2026. [GitHub repository](https://github.com/OmoriRay/Refined-Mazur-Tate-Calibration)

**Sole responsible human author** omoriray

[Preprint](paper/main.pdf) | [Source](paper/main.tex) |
[TLMS edition](paper/tlms-submission.pdf) | [TLMS source](paper/tlms-submission.tex) |
[Citation](CITATION.cff)

We give integral character coordinates and sharp detection bounds for cyclic prime-power group rings. We prove finite-field rigidity one degree beyond a symmetric determinant with two sharp exceptions. Under explicit arithmetic hypotheses we unify ordinary and supersingular calibration and obtain restricted determinants for anomalous quotients of dimension one or two in the stated ranks. Independently of calibration we determine the ordinary cyclotomic characteristic ideals at three for 65a1 and 389a1 and compute both leading units modulo nine.

## Six main theorems

| Theorem | Result | Arithmetic inputs |
| --- | --- | --- |
| A | Weighted filtration, integral gluing, divided values and sharp layer bounds | Unconditional algebra. Isogeny application uses BSD, CT and EQ. |
| B | Determinant rigidity, one-direction transfer and both degree-(d+1) exceptions | Unconditional finite-field algebra |
| C | Raw mixed calibration at good non-anomalous primes and ordinary stabilization | BSD, CT and EQ |
| D | Anomalous norm defect, localization, restricted determinants and projected recovery | Unconditional local norm. Arithmetic interpretation uses Section 2.1. |
| E | Ordinary Iwasawa criterion, integral ideal equality and signed rank-one comparison | Kato for the rank bound. Integral divisibility for equality. Calibration inputs for the contact criterion and Colmez for rank one at primes at least five. |
| F | Ranks, full 3-adic images, analytic invariants and integral characteristic ideals for 65a1 and 389a1 | Unconditional, independent of calibration |

For coefficients below degree r >= 2 modulo ell^m the sharp layer
is m + floor(log_ell(r-1)). Theorem A credits Mahatab and Sampath
for the elementary divisors of the full character map. Rigidity one degree
above the determinant fails in size one and in size two
over F_3. For a surjective anomalous localization, Theorem D covers
dimension one in all positive ranks. In dimension two it covers
rank two, ranks at least five, and rank four for ell >= 5.

At three the two curves in Theorem F have (mu, lambda) = (0, 1)
and (0, 2), respectively. Both leading units are 8 modulo 9.
Their wild scalar 2 and tame scalar 1 have a separate conditional
interpretation. The rank-one comparison uses the published Colmez
formulation. The original Perrin-Riou conventions have not been
independently audited in full.

## Certificate coverage

- Eight curves, six global interval checks, 331 original scaled
  half-vector entries and four original cyclotomic tests.
- Four algebraic towers with both evaluation matrices checked,
  1548 precision cases below and through the specified degree, and
  five arithmetic second layers with cyclic groups of orders 9, 25 and 289.
- Three pure supersingular tests including 389a1 at 107, 289 mixed
  evaluations at 17, the parity limits through layer three, four
  anomalous levels with 36 evaluations at 3, and 38 mutation classes.
- 23 pairs of raw and stabilized projection factors at 3, 5 and 7,
  including the four zero raw factors at 3.
- All 6561 candidates on symmetric two-by-two matrices over F_3,
  with 18 functions having exactly the singular zero set. Two are
  determinant multiples and 16 are nonproportional.
- Conductor 9 and 27 calculations for both ordinary curves at three.
  The 37a1 check uses the split twist d = -11 and gives derivative
  and Euler-adjusted height both 30 modulo 125.

## Reproduce locally

Use Python 3.13 (standard library), Node.js 24 and Tectonic 0.17.0
with its TeX bundle available. From the repository root run

```sh
python -B scripts/verify_certificates.py
node .github/check.mjs
```

The first command emits JSON lines. Integral gluing counts `image` and
`units` are decimal strings to preserve integer precision. A null calibration
quotient records a singular contact. The intentionally rejected cases
are regression tests. Appendix B specifies the data conventions. The second command
also runs the certificates, checks metadata and edition equality, builds
each edition twice and validates logs and decoded PDF streams. After
intentional source changes run `node .github/check.mjs --refresh` to
regenerate the ASCII-encoded PDFs. The two TeX sources are byte-identical.
The current PDFs have 37 pages each.

Appendix A uses one-based lines in the December 25, 2026 EQ TeX
source. The SHA-256 digest for that source is
`889a1afc9872aa783b6d3a0b364709e44f27f34dfe6f414ed85879bacedcd347`.

## Responsibility and release

OpenAI Codex assisted with mathematical development, drafting and
checking arguments, reference searches, programming and typesetting.
Section 1.1 discloses this use. The checks do not verify the cited
preprints or replace human mathematical review.

- Concept DOI [10.5281/zenodo.25701587](https://doi.org/10.5281/zenodo.25701587) (all versions)
- v1.0.0 DOI [10.5281/zenodo.25701588](https://doi.org/10.5281/zenodo.25701588)

Zenodo will assign the v3.1.0 version DOI upon release.

See [LICENSE](LICENSE) for rights and [Zenodo metadata](.zenodo.json)
for the deposit description.
