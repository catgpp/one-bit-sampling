# The price of one bit in unbiased sum-quota sampling

Research draft v2.2, 25 December 2026. The claims concern the designated two-event sampling family defined in Section 2. All examples are synthetic. This package has no dependence on private observations, prior project directories or external accounts.

## Read and build

The rendered paper is [output/pdf/paper.pdf](output/pdf/paper.pdf). The main source is [manuscript/paper.tex](manuscript/paper.tex). This version was built with pdfLaTeX (TeX Live 2026). In a working copy, change into the directory containing `paper.tex` and run this command three times to settle all cross-references.

```sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error paper.tex
```

The resulting `paper.pdf` appears next to `paper.tex`. The bibliography is embedded in `references.tex`. Fonts, PDF timestamps and bytes may vary across installations.

The TeX-only archive contains the eleven manuscript files. The full package also contains the code and data for the checks below. The packaged file digests refer to the original distributed files.

## Reproduce

Run from the package root using Python 3.10 or later. The check uses only the standard library, runs child scripts with optimization enabled and compares their output with the included JSON files.

```text
python -B -O -X utf8 reproduction/verify.py
```

- `check_design.py` enumerates the original stopping experiment for two small population sizes. It checks identities and candidate risks, including the 25 possible groupings in the four-unit example.
- `check_reduction.py` derives the free coordinates and the per-population variance polynomials from the design, independently of `check_design.py`. It processes every permutation at r = 2, 3 and uses the uniform last label at r = 6. The latter reduction is exact because the first r draws never exceed the quota. The final comparison uses the printed table and checks the eight-unit unrestricted baseline. On both small designs it also runs through one representative of every joint pair of equality patterns on the axes with a distinguished zero, at each of the two endpoints for z. These tests cover finite instances.
- `short_proof.py` checks the finite inequalities in Appendix B without a partition search.
- `pair_certificate.py` computes the full and relaxed optima for the specified instances by comparing sorted intervals with unrestricted set partitions. The large instances use exact multiplicities. Individual copies are never materialized. `gap` is an unnormalized difference, `ratio` divides by the complete relaxed risk, and `percent` multiplies the latter by 100. Each row of the certificate stores (label, multiplicity, a, b, m, n, ν/2). The label B denotes row B prime in Table 2.

For the cover example the first two units are designated and the other two cost 3 and 4. The threshold is strict. The loss of one bit in the main theorem compares the optimal two-symbol and four-symbol risks. The eight-unit pairing example holds the budget at five symbols throughout and normalizes the difference by the full baseline plus the relaxed excess.

The analytic proofs do not depend on computer enumeration. The general statements rely on the proofs. No claim of publication priority is made. The fixed-proportion argument in Appendix C and the direct numerical proof in Appendix B are included for scrutiny. All files needed for the numerical checks are in this package.
