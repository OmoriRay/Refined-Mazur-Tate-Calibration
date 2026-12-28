# Cyclotomic Calibration, Integral Obstructions, and Tame Contact Normalization for Refined Mazur--Tate Elements

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25701587.svg)](https://doi.org/10.5281/zenodo.25701587)

Preprint v1.0.0, December 28, 2026. [GitHub repository](https://github.com/OmoriRay/Refined-Mazur-Tate-Calibration)

**Sole responsible human author** omoriray

[Preprint](paper/main.pdf) | [Source](paper/main.tex) |
[TLMS edition](paper/tlms-submission.pdf) | [TLMS source](paper/tlms-submission.tex) |
[Citation](CITATION.cff)

We compare tame contact determinants with a stabilized first cyclotomic layer in every positive rank under explicit arithmetic inputs. We give an integral gluing criterion, prove a finite-field transfer theorem and report reproducible calculations on eight elliptic curves. Infinite-layer vanishing and a signed Gross-Zagier comparison are separate hypotheses.

## What the results assume

Theorems A through C distinguish the normalization conventions, the
augmentation filtration and the integral unit comparison. The algebra
in Theorem D uses only finite fields. The arithmetic applications assume
the exact statements from EQ and its BSD source listed in Section 1 and
Appendix A. Theorem E needs neither (V) nor (GZ). Corollaries E.1 and E.2
state where those extra assumptions enter. Theorem F separates finite
checks from the use of exact BSD for global arithmetic. The examples do
not establish a universal arithmetic formula for the calibration unit.

## Reproduce locally

Use Python 3.13 (standard library), Node.js 24 and Tectonic 0.17.0
with its TeX bundle available. From the repository root run

```sh
python -B scripts/verify_certificates.py
node .github/check.mjs
```

The first command emits JSON lines. Integral gluing counts `image` and
`units` are decimal strings to preserve integer precision. Null quotients mean the contact
determinant vanishes. The intentionally rejected cases are regression
tests. Appendix B specifies the data conventions. The second command
also runs the certificates, checks metadata and edition equality, builds
each edition twice and validates logs and decoded PDF streams. After
intentional source changes run `node .github/check.mjs --refresh` to
regenerate the ASCII-encoded PDFs. The TLMS source differs only by
commented contact fields. Complete these before submission.

## Responsibility and release

OpenAI Codex assisted with mathematical development, drafting and
checking arguments, reference searches, programming and typesetting.
Section 1.1 discloses this use. The checks do not verify the cited
preprints or replace human mathematical review.

- Concept DOI [10.5281/zenodo.25701587](https://doi.org/10.5281/zenodo.25701587) (always resolves to the latest version)
- v1.0.0 DOI [10.5281/zenodo.25701588](https://doi.org/10.5281/zenodo.25701588)

See [LICENSE](LICENSE) for rights and [Zenodo metadata](.zenodo.json)
for the deposit description.
