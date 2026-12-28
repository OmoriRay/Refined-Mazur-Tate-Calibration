# Cyclotomic Calibration, Integral Obstructions, and Tame Contact Normalization for Refined Mazur--Tate Elements

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25701587.svg)](https://doi.org/10.5281/zenodo.25701587)

Preprint v2.0.0, December 28, 2026. [GitHub repository](https://github.com/OmoriRay/Refined-Mazur-Tate-Calibration)

**Sole responsible human author** omoriray

[Preprint](paper/main.pdf) | [Source](paper/main.tex) |
[TLMS edition](paper/tlms-submission.pdf) | [TLMS source](paper/tlms-submission.tex) |
[Citation](CITATION.cff)

We give integral gluing criteria for cyclic prime-power group rings and sharp bounds for detecting vanishing to finite precision. Under explicit arithmetic inputs we compare tame calibration with raw supersingular residues and describe the norm defect, projected recovery and restricted determinant at anomalous primes. Exact calculations on eight curves include rank-one and rank-two examples in which the anomalous wild and tame scalars differ.

## What the results assume

**Tier-0.** Theorems G and H give recursive integral gluing before and
after division by augmentation powers, elementary divisors and the
minimum layer for detecting all coefficients below degree r modulo
ell^m. For r >= 2 it is m + floor(log_ell(r-1)). No finite layer
detects exact integral vanishing in general. The local norm and
first-order frame calculations are also unconditional.

**Tier-1.** Theorems A-F retain their original hypotheses. Theorems I-K
use (BSD), (Art), (CT) and (EQ) as specified in Section 1. Theorem I
recovers the tame scalar at supersingular primes with nonsingular
contact. The Tier-0 parity decomposition gives compatible
integral limits for integral symbols at trace zero. Theorem J gives
exact precision costs for projected anomalous
recovery. Theorem K describes the wild zero set and gives a scalar
formula when localization is onto a one-dimensional quotient. At 3,
65a1 and 389a1 give wild scalar 2 and tame scalar 1. Theorem E does
not require (V) or (GZ). Corollaries E.1 and E.2 state their separate
roles. The sign comparison isolates the remaining pairing conventions.

## Certificate coverage

- Eight curves, six global interval checks, 331 original scaled
  half-vector entries and four original cyclotomic tests.
- Four algebraic towers with both evaluation matrices checked,
  1548 precision cases below and through the specified degree, and
  five arithmetic second layers with cyclic groups of orders 9, 25 and 289.
- Three pure supersingular tests including 389a1 at 107, 289 mixed
  evaluations at 17, the parity limits through layer three, four
  anomalous levels with 36 evaluations at 3, and 29 mutation classes.
- 23 pairs of raw and stabilized projection factors at 3, 5 and 7,
  including the four zero raw factors at 3.

## Reproduce locally

Use Python 3.13 (standard library), Node.js 24 and Tectonic 0.17.0
with its TeX bundle available. From the repository root run

```sh
python -B scripts/verify_certificates.py
node .github/check.mjs
```

The first command emits JSON lines. Integral gluing counts `image` and
`units` are decimal strings to preserve integer precision. A null calibration quotient records a singular contact. The intentionally rejected cases are regression
tests. Appendix B specifies the data conventions. The second command
also runs the certificates, checks metadata and edition equality, builds
each edition twice and validates logs and decoded PDF streams. After
intentional source changes run `node .github/check.mjs --refresh` to
regenerate the ASCII-encoded PDFs. The two TeX sources are byte-identical.
The current PDFs have 32 pages each.

## Responsibility and release

OpenAI Codex assisted with mathematical development, drafting and
checking arguments, reference searches, programming and typesetting.
Section 1.1 discloses this use. The checks do not verify the cited
preprints or replace human mathematical review.

- Concept DOI [10.5281/zenodo.25701587](https://doi.org/10.5281/zenodo.25701587) (all versions)
- v1.0.0 DOI [10.5281/zenodo.25701588](https://doi.org/10.5281/zenodo.25701588)

No version-specific DOI has been assigned here for v2.0.0.

See [LICENSE](LICENSE) for rights and [Zenodo metadata](.zenodo.json)
for the deposit description.
