# Cartesian powers of convex bodies and product interaction energies

**janahesse580 · v1.0.0 · 2026-12-27 · Research preprint collection · Not peer reviewed**

[中文说明](README.zh-CN.md) · [Versioned release](https://github.com/janahesse580-star/cartesian-packings-and-energies/releases/tag/v1.0.0) · [Citation](CITATION.cff)

Version DOI [10.5281/zenodo.25693508](https://doi.org/10.5281/zenodo.25693508)

The two papers study products with arbitrary correlations across coordinates. Both include all period images and self interactions when evaluating a soft potential. The first asks how much is lost by insisting on separate blocks in high dimension. The second identifies an exact minimizing grid in a family where the optimum factors in every dimension. The statements use different normalizations, specified in each paper.

* [Translative packings of Cartesian powers and joint energies of products of balls](paper/products.pdf)
* [Crystallization for products of truncated powers on the line](paper/crystal.pdf)

## Papers

### Translative packings of Cartesian powers and joint energies of products of balls

**[Read the paper](paper/products.pdf)** (22 pages) · [LaTeX](paper/products.tex) · [Literature comparison](docs/products-comparison.md)

#### Results

* **Theorem 1.1**. If the convex body $A$ is not a polytope, the translative packing density of $A^k$ tends to zero. This includes bodies with infinitely many facets. No assertion for all non-tiling polytopes is made.
* **Theorem 1.2**. For a Cartesian product of balls in dimensions $n_i\ge2$ and arbitrary nonnegative weights of sum at most one, the negative natural logarithm of translative density is at least $\sum_i n_i w_i^{2/(n_i+1)}/256$. In the equal-block case the paper gives an additional estimate with asymptotic coefficient $1/8$, uniform in the number of blocks. Decay exponential in the number of blocks at fixed dimension remains open here.
* **Theorems 1.3 and 6.1**. For the product of normalized powers $(1-|x|^2)_+^b$ the optimum relative to the uniform trial has vanishing logarithmic gain per dimension when $\liminf b/n\ge\lambda_*$ and $\log k=o(n)$, with $\lambda_*\in(0.2489732836,0.2489732837)$. The proof uses a spherical kernel of Zubrilina. There are explicit sufficient exponential rates above this threshold. A separate elementary construction covers any prescribed finite exponential rate sufficiently near $b/n=1/2$.
* **Theorem 7.3**. The same spherical input gives an upper bound $\sqrt{e/(2\pi)}$ on the limiting upper density root per dimension for $\log k=o(n)$. The contribution is the passage to arbitrary joint inputs with growing block count. The single-ball asymptotic is prior work.
* **Theorem 11.1, Proposition 11.2 and Theorem 12.1**. A summable majorant of the extra packing gain at a single multiplicity in each dimension suffices for convergence. There is also an averaged criterion for polynomial multiplicities with a condition on a subsequence. Formal data on every list of dimensions can satisfy the stated numerical comparisons and have persistent oscillation for divergent majorants. The criterion is unverified for the true densities. No oscillating Euclidean packing densities are exhibited.

#### Checks

[check_products.py](code/check_products.py) bounds the threshold and seven sufficient rates with rational series, checks 3,549 angular inequalities, 1,368 shifts of finite autocorrelations and 200 parameter choices in the elementary construction. [check_sparse.py](code/check_sparse.py) tests 37,152 integer rounding steps and 6,561 four-block lists with rational auxiliary functions obeying the slope bounds. This checks the algebra of the model on finite grids. Neither program establishes the asymptotic results. Both use the Python standard library.

### Crystallization for products of truncated powers on the line

**[Read the paper](paper/crystal.pdf)** (12 pages) · [LaTeX](paper/crystal.tex) · [Literature comparison](docs/crystal-comparison.md)

#### Results

The energy is the expected sum of the potential over **all** images of the difference of two independent samples from a torus probability, multiplied by the cell volume. It includes the diagonal. The period lattice and the probability are both variable.

* **Theorem 1.1**. For all sufficiently large real $a$, in every dimension $k$, the minimum for $\prod_{i=1}^k(1-x_i^2)_+^a$ is exactly the $k$th power of the one-dimensional minimum. Every minimizer lifts to a translate of the equally weighted cubic grid with spacing $\delta(a)$. The threshold is independent of dimension. No numerical threshold is asserted.
* **Lemma 2.2 and Proposition 4.1**. A stationary point of the sum over all harmonics gives the reciprocal spacing. Five moment cancellations and separate treatment of the nearest integer give a Fourier minorant with exactly the prescribed double contacts. Section 5 eliminates sliding rows by combining spatial and Fourier equality.
* **Theorem 6.3**. For additive costs $-\log(1-u^2)$ on the open interval and infinite costs outside, a variational transform gives the optimal exponential rate of the pair-conflict estimate for independent blocks of vanishing relative size.
* **Theorem 7.1**. At sufficiently small fixed positive threshold, one scalar grid repeated over all coordinates attains this rate asymptotically. The leading improvement over uniform sampling is twice the absolute value of the first negative minimum of a normalized Bessel transform at the power optimized for the uniform law. The grid is a sampling law before selection of a separated subset. Neither the optimal hard intensity nor the Euclidean packing exponent is determined.

#### Checks

[check_cardinal.py](code/check_cardinal.py) uses 90 decimal digits in mpmath. It tunes the spacing by a finite spatial sum at powers 18.5, 32, 57.25 and 80, compares the exact spatial formula for the correction with 56 harmonics and tests seven double contacts per power by quadrature. It checks the five cancellations separately on rational data. These diagnostics do not certify the sign on a continuum.

[check_crossing.py](code/check_crossing.py) uses exact integer and rational arithmetic for 84 abstract tilted product laws with atoms at the threshold. It enumerates 80,016 replacement paths from below to at or above the threshold. It also checks 160 sets of exact moment and strict count relations on actual small grids. The abstract laws test the probabilistic step only.

## Reproduce

Use Python 3.12 in a clean virtual environment. The reference logs use CPython 3.12.16. From the top of the extracted release run

```sh
python -m venv .venv
# Activate the environment, for example "source .venv/bin/activate" on Unix
# or ".venv\Scripts\Activate.ps1" in PowerShell.
python -m pip install -r requirements.txt
python verify.py
```

The [manifest](SHA256SUMS.txt) lists the SHA-256 digest of every distributed file except itself. Keep the original bytes, including LF line endings. The verifier checks those digests, runs each script under `code/` with assertions enabled and compares standard output to the corresponding log under `results/`. For a digest check alone use `python verify.py --skip-examples`. On systems with different numerical libraries, inspect any last-digit changes. The optional `--allow-output-differences` prints changes while still requiring every script to succeed. The recorded checks used strict comparison. Finite tests help detect errors and do not prove asymptotic assertions.

For a clean typesetting check install [Tectonic](https://tectonic-typesetting.github.io/) and run

```sh
python verify.py --skip-examples --pdf
```

The build uses Tectonic 0.17.0 (build 20260731). The first run may need Internet access for TeX packages. Each standalone source includes its bibliography. The verifier uses a temporary directory, checks the compilation log and leaves the published PDFs unchanged. PDF metadata and font subsets can differ between builds. The manifest identifies the distributed PDFs.

## Research process and status

janahesse580 set the objectives, directed the research and authorized public release. OpenAI Codex performed substantial mathematical development, proof revision, literature searches, programming, verification and writing. The checks were internal. There has been no external peer review. The literature comparison is limited to the sources examined and makes no priority guarantee. The question whether $-\log_2(\Delta_n)/n$ converges for the optimal density of unrestricted Euclidean sphere packings remains open.

## Reuse

The original paper material, TeX sources, documentation and result logs are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original programs are under the [Apache License 2.0](LICENSE). See [NOTICE](NOTICE) for scope and [CITATION.cff](CITATION.cff) for citation metadata.

## Suggested citation

janahesse580 (2026). *Cartesian powers of convex bodies and product interaction energies*. Version 1.0.0. Zenodo. [10.5281/zenodo.25693508](https://doi.org/10.5281/zenodo.25693508). For a specific paper, give its title and page or theorem number as well.
