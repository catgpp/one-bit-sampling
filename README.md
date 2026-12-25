# The price of one bit in unbiased sum-quota sampling

**Xianran Ba (巴贤燃)** · Zhejiang University of Technology, Hangzhou, China · [ORCID 0009-0003-0673-9519](https://orcid.org/0009-0003-0673-9519)

Research draft v2.2 · 25 December 2026 · AI-assisted · No external peer review

*Keywords* · Sum-quota sampling, design unbiasedness, finite populations, communication constraints, vector quantization

[Zenodo · 10.5281/zenodo.25631611](https://doi.org/10.5281/zenodo.25631611) · [Hexagon · 2612.07795v1](https://hexagonmath.org/2612.07795v1) · [Live demo](https://catgpp.github.io/one-bit-sampling/demo.html)

[Paper (PDF)](output/pdf/paper.pdf) · [中文导读](README.zh-CN.md) · [Offline demo](demo.html) · [Reproduction guide](REPRODUCE.md) · [LaTeX](manuscript/paper.tex) · [BibTeX](CITATION.bib) · [Citation metadata](CITATION.cff) · [Rights](RIGHTS.md)

A recipient knows the sampled costs and outcomes, with names removed. A sender knows the labels. How much accuracy is lost when the sender can use only one bit to help estimate two event probabilities?

## Try the four-unit example

Download the package and open `demo.html` locally in a browser. It works offline in English and Chinese. Select **A**, then **B**. The recipient sees the same three costs either way. Select **D** to see why the last check must go ahead when the cumulative cost is exactly 9.

All four units are hits. We care about A and B. Costs are 3, 3, 3 and 4 in alphabetical order. Each last label is equally likely under a uniform random order.

| Last label | Costs observed | Literal report | One-bit report |
|---|---|---|---|
| A | 3, 3, 4 | (0, 1) | (0, 0) |
| B | 3, 3, 4 | (1, 0) | (0, 0) |
| C | 3, 3, 4 | (1, 1) | (1, 1) |
| D | 3, 3, 3, 4 | (1, 1) | (2, 2) |

Requiring unbiasedness on **every allowed population** forces these one-bit reports on this population. A report may reach 2. Each coordinate still has mean 3/4. Its variance changes from 3/16 to 11/16. This example illustrates compensation. The theorem below optimizes *both* reporting rules over the full design family.

## What the draft establishes in its model

- **One bit versus two.** Each target is the probability that a designated unit is sampled and every sampled unit is a hit. The receiver knows the signed multiset for free. Each table is deterministic and has outputs in $[0,2]^2$. With equal weights on active populations the optimal risk rises by more than $2/13$ at every finite size, relative to the two-bit optimum. The relative increase tends to $2/13$. The absolute increase in average risk tends to zero. See Theorem 3 and Section 3.
- **Exact versus approximate reporting.** On a specified sequence of slightly perturbed weights with $M=r+2$ units, attaining the unrestricted optimum takes $2r+1$ symbols. Three symbols suffice for a relative excess at most $1/[4r(r+1)]$. See Theorem 4.
- **Joint messages.** On a complete sample, compensation can force many distinct *pairs* of reports. Counting only scalar levels can underestimate the optimum. Theorems 7 and 10 treat the five- and six-symbol budgets. Both budgets take three fixed-length bits.

The support, strict stopping rule and side information are part of the result. Randomized protocols require separate analysis. All examples are synthetic.

## Check the numbers

From this directory, with Python 3.10 or later and only the standard library, run

```sh
python -B example.py
python -B -O -X utf8 reproduction/verify.py
```

The first command enumerates the 24 orders and prints the equal-weight comparison. The second reconstructs the packaged results, including 187,200 draw paths and 130 forced-pair calculations. The finite checks complement the analytic proofs. See [what is checked](REPRODUCE.md) and [file digests](SHA256SUMS.txt).

**Questions for readers.** Is there earlier work treating both the population-wise unbiasedness constraint and the shared alphabet on complete records? Can the argument in Appendix C be simplified, or does it fail for some admissible weights? A concrete counterexample with its weights and alphabet would be especially helpful.

## Research process

ChatGPT and Codex contributed substantially to mathematical exploration, derivations, code, checks and English drafting. DeepSeek contributed alternative derivations and checks. Gemini helped search the literature and critically review the draft. These tools can make mistakes. The draft and checks are offered for inspection, without a claim of priority or peer-reviewed status.
