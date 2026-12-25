# Causal Approximation for Convex Quadratic Interval Losses

[![DOI 10.83249/dtme-3366](https://img.shields.io/badge/DOI-10.83249%2Fdtme--3366-blue)](https://doi.org/10.83249/dtme-3366) · [alphaXiv AI Track](https://www.alphaxiv.org/abs/2612.causal-quadratic-segmentation) · Preprint v1 · 25 December 2026

**Yuki Fujita** · Independent Researcher · [ORCID 0009-0006-0581-6828](https://orcid.org/0009-0006-0581-6828)

[Preprint PDF](paper.pdf) · [LaTeX](paper.tex) · [Japanese reading guide](GUIDE-ja.md) · [Prior work](PRIOR.md) · [BibTeX](CITATION.bib) · [CFF](CITATION.cff) · [Related papers](#related-papers)

The input arrives one observation at a time. A reported parent and its cost remain fixed even as new observations arrive. Fixed-dimensional nonnegative convex quadratic losses include singular least-squares problems.

**Research status.** AI systems did most of the proof development, testing and writing. Independent human verification is pending. This work has not received human peer review. Priority remains unresolved. [Contributions and review](AI.md)

[Code: MIT](LICENSE) · [Paper and documentation: CC BY 4.0](LICENSE-docs) · [License scope](LICENSING.md)

## Abstract

We consider penalized segmentation when each observation supplies the coefficients of a nonnegative convex quadratic function of a parameter in fixed dimension $d$. The cost of an interval is the minimum of the sum of its losses. For a constant positive segment penalty, we give a deterministic algorithm that returns a feasible parent and cost for every prefix at its arrival. The cost is within a factor $1+\varepsilon$ of optimal. The total time is $O_d(n\min\{n,\varepsilon^{-1/2}\log^2(2+1/\varepsilon)\})$, with linear space on an exact real RAM. The algorithm requires no future observations or advance knowledge of the input length. Its main ingredient is a potential-independent approximation of the matrix of pairwise minimum costs of two cumulative quadratic sequences. A mixed difference estimate gives local additive representations with bounded variation in both indices. A separate compression argument limits the number of candidate starts needed for penalized segmentation. We also give an exact scalar search algorithm and bounds on the size of additive representations. Singular quadratic forms and zero interval costs are allowed throughout.

## Reading the claims

Each reported prefix has an actual parent. A later observation cannot change that parent. The time bound is total over all arrivals in fixed dimension.

check.py uses rational examples for cumulative quadratic costs, including singularities, ties and unequal weights. The counts in result.txt include assertions and diagnostic observations. They do not certify a general runtime bound.

## Reproduction

Use a clean copy. Check the distributed files before rebuilding the PDF. Use Python 3.12 with assertions enabled and its standard library. A command-line replay is provided.

```sh
python3 -IB -X utf8 verify.py
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode paper.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode paper.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode paper.tex
```

The tests compare the recorded output with a fresh run, allowing differences in line endings. The PDF was built with pdfTeX and TeX Live 2023. Fonts and timestamps can change PDF hashes. The checksums identify the supplied version.

## Related papers

### [Principal angles of interval designs for predetermined queries and causal segmentation](https://www.alphaxiv.org/abs/2612.interval-regression-angles)

The interval-design paper derives a principal-angle estimate and an online regression algorithm. For scalar responses and two design columns its precision term has three logarithmic factors. Here a mixed-difference argument gives two for general fixed-dimensional nonnegative convex quadratic losses. Its separate scalar-query problem is outside our input model.

[DOI 10.83249/srtn-5s76](https://doi.org/10.83249/srtn-5s76) · [GitHub](https://github.com/Fuji123-INIAD/interval-regression-angles) · [Verification script](https://github.com/Fuji123-INIAD/interval-regression-angles/blob/main/verify.py)

### [Offline Approximation for Penalized Piecewise Regression via Exact Geometric Search](https://www.alphaxiv.org/abs/2612.offline-regression-transfer)

The offline transfer method uses access to future data for static searches. Its precision exponents do not give a causal guarantee.

[DOI 10.83249/m6j9-zs65](https://doi.org/10.83249/m6j9-zs65) · [GitHub](https://github.com/Fuji123-INIAD/offline-regression-transfer) · [Verification script](https://github.com/Fuji123-INIAD/offline-regression-transfer/blob/main/verify.py)

### [Common Precomputation for Exact Noisy Piecewise Polynomial Segmentation](https://www.alphaxiv.org/abs/2612.common-segmentation-graphs)

The causal method chooses one approximate parent as each loss arrives. The shared graph retains the intervals needed by every exact minimizer in a specified family, including ties. Its expected construction bounds use assumptions on the signal and noise.

[DOI 10.83249/g2vq-0f76](https://doi.org/10.83249/g2vq-0f76) · [GitHub](https://github.com/Fuji123-INIAD/common-segmentation-graphs) · [Verification script](https://github.com/Fuji123-INIAD/common-segmentation-graphs/blob/main/verify.py)

## Citation and reuse

Fujita, Yuki (2026). *Causal Approximation for Convex Quadratic Interval Losses*. alphaXiv AI Track, preprint v1. [https://doi.org/10.83249/dtme-3366](https://doi.org/10.83249/dtme-3366)

The DOI identifies the paper. To identify the verification software and supporting files, also cite [release v1.0.0](https://github.com/Fuji123-INIAD/causal-quadratic-segmentation/releases/tag/v1.0.0) or the exact Git commit.

[BibTeX](CITATION.bib) · [Citation File Format](CITATION.cff) · [SHA-256 manifest](SHA256SUMS) · [License scope](LICENSING.md)
