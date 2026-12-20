# Algebraic Low-Price Strata and Replica Operators in EGAS

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25423892.svg)](https://doi.org/10.5281/zenodo.25423892)

An independent, AI-assisted research project on **Euclidean geometry in the asymptotic spectrum of tensors (EGAS)**, with mathematical constructions, explicit four-qubit results, and reproducible computational checks.

This project studies compatible tensor prices, their algebraic sublevel sets, and the recovery of price information from observables on tensor powers. For a finite nondegenerate configuration $S$, the Euclidean price of a nonzero tensor is $H(T;S)=W(S)\log_2 F_S(T)$, where $W(S)$ is the normalized mean width and $F_S$ is a compatible spectral point. In particular, $W(S)=2$ for the unit square.

**[Zenodo record (all versions)](https://doi.org/10.5281/zenodo.25423892)** · **[Read the manuscript (PDF)](EGAS_paper.pdf)** · [LaTeX source](EGAS_paper.tex) · [Research notes (Japanese)](EGAS_research_notes.tex) · [Research history (Japanese)](HISTORY.md)

**Author:** Masafumi Abeta (independent researcher, Japan).

**Research status:** Revised manuscript v1.1 (repository version), an independent, AI-assisted research manuscript dated 20 December 2026; **not peer-reviewed**. The general selection and extension results explicitly assume the existing EGAS existence theorem and do not prove that theorem independently. The mathematical proofs have not undergone independent validation or full formal verification. A general effective price-evaluation algorithm is not claimed.

## Main contributions

### 1. Compatible price systems on the full EGAS domain

Starting from the EGAS existence theorem, the manuscript gives a countable closed-constraint selection rule for a compatible family of spectral points, followed by metric and algebraic extensions. The construction covers arbitrary coefficient fields (including finite fields and positive characteristic), arbitrary real Hilbert spaces, finite configurations, and finite-dimensional local spaces.

For the selected family, low-price sets are specified by extending the vanishing ideals of sublevel sets over a countable algebraically closed seed field. In each finite format, finitely many homogeneous equations suffice to define a sublevel set.

This is a mathematical selection and extension procedure, not a new proof of the underlying existence theorem or an effective algorithm for finding those equations.

### 2. A general single-limit representation

For a compatible complex spectral point $F_S$, let $Z_{S,q}=\{U:F_S(U)\leq q\}$ and define

$$
B_{n,q}=\operatorname{span}\{U^{\otimes n}:U\in Z_{S,q}\},
\qquad Q_{n,q}=P_{B_{n,q}^{\perp}}.
$$

Given an enumeration $q_1,q_2,\ldots$ of the rational numbers in $[1,\infty)$, set

$$
\mathcal O_{S,n}=I+\sum_{j=1}^{n}q_j^nQ_{n,q_j}.
$$

For every nonzero tensor $T$ in a fixed finite format, with $\psi=T/\|T\|$,

$$
F_S(T)=\lim_{n\to\infty}
\left\langle\psi^{\otimes n}\middle|
\mathcal O_{S,n}\middle|\psi^{\otimes n}\right\rangle^{1/n}.
$$

A separate quotient-rank formulation extends the single-limit representation to the selected family over arbitrary coefficient fields, without requiring a complex inner product. The general representation is distinct from the explicit low-price projectors constructed for the square.

Given exact membership in the degree-$n$ power spans, the intrinsic price error is bounded by $\frac{W(S)}n\log_2\binom{n+D-1}{D-1}$ in format dimension $D$. A finite threshold grid adds a mesh error. Obtaining the spans at arbitrary thresholds remains open.

### 3. Explicit results for four qubits on a unit square

For the selected complex price system, the family

$$
T_t=|0000\rangle+|1111\rangle+t(|0101\rangle+|1010\rangle)
$$

has exact Euclidean price $H(T_t)=2\sqrt{2}$ whenever $t$ is transcendental. For any jointly convex isometry-invariant system, $2\le H(T_t)\le2\sqrt2$ for every parameter. The endpoints are attained at $t=0$ and $t=\pm1$, respectively. The general algebraic case remains open.

The manuscript also derives universal lower bounds for the three-qubit W state on a triangle of the square and the four-qubit W state on the square:

$$
H(W_3)\geq\gamma_*=1.587754887\ldots,
\qquad H(W_4)\geq\beta_*=1.645815375\ldots.
$$

For every compatible complex square price system, three low-price sublevel sets are identified exactly:

| Price threshold $b$ | Tensors with $H(T)\leq b$ | Minimal quadratic generators | Minimal cubic generators |
| --- | --- | ---: | ---: |
| $0\leq b<1$ | Fully decomposable tensors | 55 | 0 |
| $1\leq b<\sqrt{2}$ | Union of single-edge pair cones | 19 | 16 |
| $\sqrt{2}\leq b<\gamma_*$ | Union of all single-pair cones | 1 | 160 |

A single-pair cone consists of an arbitrary two-qubit tensor on that pair, tensored with individual vectors at the remaining sites; the cones include zero.

The corresponding synchronized-permutation projectors yield an explicit positive replica operator, independent of the choice of spectral point, whose asymptotic readout is precisely

$$
H_{\mathrm{low}}(T)=\min\{H(T),\gamma_*\}
$$

for nonzero four-qubit tensors. We also establish three-copy algebraic membership tests, a bounded price observable, and additional quartic contraction and flattening diagnostics. These tests concern ideal zero/nonzero probabilities; they are not a uniform finite-sample classification guarantee.

## Repository contents

| Path | Description |
| --- | --- |
| [EGAS_paper.pdf](EGAS_paper.pdf) | English manuscript, including proofs and references |
| [EGAS_paper.tex](EGAS_paper.tex) | Self-contained LaTeX source |
| [EGAS_research_notes.tex](EGAS_research_notes.tex) | Detailed Japanese mathematical research notes |
| [W_GHZ_extension.tex](W_GHZ_extension.tex), [W4_price_extension.tex](W4_price_extension.tex) | Earlier extended work on W/GHZ tensors |
| [code/](code/) | Python scripts for algebraic computation, extraction experiments, and verification |
| [results/](results/) | Exact generator data, numerical experiments, and verification logs |
| [HISTORY.md](HISTORY.md) | Preserved Japanese research history and earlier reproduction instructions |
| [LICENSE.md](LICENSE.md), [code/LICENSE](code/LICENSE) | Licensing scope and software license |
| [MANIFEST.sha256](MANIFEST.sha256) | SHA-256 checksums for the research package |

## Reproducibility

From the repository root, use Python 3.12 and install the dependencies:

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Run the verification scripts:

```sh
python code/verify_low_price.py
python code/verify_symbolic.py
python code/verify_bound_intervals.py
python code/verify_initial_ideals.py
python code/verify_general_blocks.py
```

- **Initial ideals:** [85 leading monomials](results/initial_ideal_4.json) and [327 leading monomials](results/initial_ideal_6.json), certified by integer row elimination and Hilbert series comparison. Use the --write option to regenerate both lists.
- **Low-price ideals:** exact generator substitutions, Hilbert-series consistency, and small replica ranks, with separate floating-point sanity checks.
- **Symbolic diagnostics:** contraction polynomial Gram matrices, local changes of coordinates, flattening identities, and related projector computations.
- **Price bounds:** rational interval arithmetic certifying the W-state bounds.

The saved outputs from the last verification run are [low-price checks](results/paper_verify_low_price.log), [symbolic checks](results/paper_verify_symbolic.log), and [interval certificates](results/paper_verify_bound_intervals.log). Full generator and Hilbert-series calculations, including prior recomputation logs, are documented in the manuscript appendix and [HISTORY.md](HISTORY.md). The scripts are computational checks, not a formal proof of the general theorems.

To rebuild the English paper with a standard LaTeX installation:

```sh
pdflatex -interaction=nonstopmode -halt-on-error EGAS_paper.tex
pdflatex -interaction=nonstopmode -halt-on-error EGAS_paper.tex
```

To check package integrity on systems with GNU coreutils:

```sh
sha256sum -c MANIFEST.sha256
```

## Scope and relation to prior work

The starting point is OpenAI (with community contributions), [*Euclidean geometry in the asymptotic spectrum of tensors*](https://mathcommunity.github.io/oai-math-revised/papers/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf).

The manuscript explicitly discusses connections to algebraic spectral-point theory, multicopy polynomial measurements, simultaneous asymptotic resource extraction, and classical four-qubit invariant theory. It does not claim to introduce the original EGAS theorem, Zariski closedness of spectral sublevel sets, multicopy cone projectors, or the known W-state orbit closures. The contributions concern the compatible selection and extension, price representations, and the particular geometrically determined price strata and computations above.

General effective extraction of low-price ideals, arbitrary spectral-point evaluation, exact compatible-plane W-state prices, and systematic classification of higher price strata remain open in this work. The truncated and enhanced square-price observables do not themselves define a full spectral point. See the manuscript for precise hypotheses, proofs, and references.

## Citation and disclosure

To cite the work across all versions:

> Abeta, M. (2026). *Algebraic Low-Price Strata and Replica Operators in the Euclidean Asymptotic Spectrum of Tensors*. Zenodo. https://doi.org/10.5281/zenodo.25423892

**Concept DOI (all versions):** [10.5281/zenodo.25423892](https://doi.org/10.5281/zenodo.25423892). This DOI resolves to the latest version of the manuscript. For reproducibility, cite the version-specific DOI shown on the Zenodo record of the version you used, or identify the exact [repository commit](https://github.com/ground0state/egas-research/commits/main/) used for code and computational results.

This is an independent research project developed with substantial assistance from ChatGPT in mathematical exploration, proof drafting, code generation, computational verification assistance, literature investigation, and manuscript preparation. It has not undergone independent peer review or full formal verification. The general construction relies on the original EGAS existence theorem. Please treat its claims as research results presented for scrutiny, rather than as externally certified theorems.

## License

Copyright © 2026 Masafumi Abeta, for the original project material to the extent of licensable rights.

- **Research publications and documentation:** [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/).
- **Computational software and verification scripts:** [MIT License](code/LICENSE).

See [LICENSE.md](LICENSE.md) for the precise file scope and attribution information. Third-party material in `reference/` retains its original [Apache License 2.0](reference/LICENSE.txt); these project licenses do not override third-party terms. The generated results and logs are not assigned a separate license by this notice.
