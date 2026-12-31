# Drift and the area of Fibonacci Julia sets

**Produced by Haoyang Ji**

Research manuscript · Revision 3 · Revised text · 114 pages

[Read the paper](fibonacci_drift.pdf) · [LaTeX source](fibonacci_drift.tex) · [Verification code](verification/) · [Reproduction guide](REPRODUCING.md) · [Earlier verification archive](fibonacci-drift-v3-verification.zip) · [All numerical tables](results.json) · [Lean source](Crossing.lean) · [中文审阅说明](REVIEW.zh.md)

This repository studies the area of the Julia set of the real Fibonacci polynomial $P_\ell(z)=z^\ell+c_{\mathrm{Fib}}(\ell)$ for even critical degree $\ell\ge 4$. The manuscript is a research draft. The numerical verifiers check the stated finite inequalities. The analytic reductions remain subject to mathematical review.

The revised introduction defines the two-branch box mapping and the principal nest before deriving the renormalization equation. Figure 1 on page 2 shows the two return branches. Figure 2 on page 4 compares the principal nest with the homothetic critical neighborhoods. Page 7 outlines the proofs and page 8 lists the notation. This revision separates hypotheses, cases and computation steps into lists. The mathematical conclusions and numerical results are unchanged.

## Main results in the manuscript

- **Theorem A, p. 1.** The paper gives $10^{1\,000\,000}$ as a sufficient starting degree for zero planar area. The proof at a specified degree is in Sections 19–21. The smallest possible threshold is unknown.
- **Theorem B, p. 4.** Let $A_N$ and $B_N$ be the probabilities, under normalized planar area, of reaching depth $N$ in a positive or negative excursion before returning to or crossing the initial level. Positive area is characterized by the following series.

$$
\mathrm{area}(J(P_\ell))>0
\quad\Longleftrightarrow\quad
\sum_{N\ge1}\frac{B_N}{A_N}<\infty
\quad\Longleftrightarrow\quad
\sum_{N\ge1} B_N<\infty .
$$

- **Theorem C, p. 5.** Positive drift corresponds to positive area. Both zero drift and negative drift give zero area. In the zero-drift case both excursion probabilities have order $1/N$.
- **Theorem D, p. 6.** For each fixed $0<\gamma_0<1/20$, along even degrees,

$$
(\log\ell)d_\ell=-C_{\mathrm{Fib}}+O((\log\ell)^{-\gamma_0}),
\qquad C_{\mathrm{Fib}}\ge 8.15-2\pi .
$$

The drift is the mean displacement per first return to $S_B$. The displacement in one such return is $r-2$, where $r$ counts the subsequent ascents. All logarithms are natural.

## Computer-assisted estimates

Proposition 25.1 gives $d_\ell\le \log(q)/\theta$. Each cell is checked by interval arithmetic before its upper endpoint is rounded for display. The calculation at degree 128 shares some sums over 2,101 larger squares.

| Degree | Cells | Finite terms | Max. upper endpoint, approx. | $q$ | Strict upper bound on drift |
|---:|---:|---:|---:|---:|---:|
| 32 | 9,826 | 10,060,608 | 0.9768393 | 0.977 | −0.2326 |
| 64 | 39,903 | 163,438,974 | 0.9937154 | 0.995 | −0.10025 |
| 128 | 296,607 | 65,614,549 | 0.9984349 | 0.999 | −0.04002 |

[Interval bounds](interval-bounds.csv) · [Degree 32](degree32.log) · [Degrees 64 and 128](degrees64-128.log) · [Quadratic form](quadratic-form.log) · [Table checks](table-checks.log)

The quartic comparison uses [Runze Zhang's Proposition 12.1](https://arxiv.org/pdf/2611.18993v1#page=40). The archive contains a partial audit of the quartic run. The landing and loss computations rely on the [original verification release](https://github.com/RunzeZhangMATH/quartic-fibonacci-verification/releases/tag/v1.0.0).

## Orbit experiments

The following estimates come from 600 orbits per degree, with two batches of 300 orbits. Standard errors describe variation between orbit means. They exclude systematic errors from model fitting, stopping rules and unobserved tails. The degree 256 and 512 rows give experimental estimates only.

| Degree | Recorded returns | Mean displacement | Standard error | Mean times log degree |
|---:|---:|---:|---:|---:|
| 32 | 48,000,000 | -1.098979 | 0.000276 | -3.808773 |
| 64 | 48,000,000 | -1.003951 | 0.000418 | -4.175314 |
| 128 | 48,000,000 | -0.919050 | 0.000598 | -4.459259 |
| 256 | 96,000,000 | -0.848371 | 0.000609 | -4.704368 |
| 512 | 96,000,000 | -0.792206 | 0.000845 | -4.942039 |

[Orbit statistics](orbit-results.csv) · [All 18 tables, earlier runs and tail statistics](results.json)

The [per-orbit histograms](verification/samples/) cover 336 million recorded returns. The [earlier experiments](verification/earlier/) include a separate 40-million-return run at degree 32, finite polynomial itineraries, interpolation diagnostics and exploratory fits. Tables A.1–A.12 appear on pages 107–113.

## Verification code

All source files, input tables and reference logs needed for the checks are available in this repository. The [original ZIP](fibonacci-drift-v3-verification.zip) contains the original 104-page manuscript and its split LaTeX source. For the current manuscript, use the PDF and TeX files at the top of this repository.

| Calculation | Source and inputs | Recorded output |
|---|---|---|
| Tables, histograms and rounding | [results.py](results.py) · [data](data/) | [Table checks](logs/results.log) |
| Limiting inverse branches | [Real comparison](verification/limit/) · [Coefficient bounds](verification/certificate/coeff_check.py) | [Inverse checks](logs/inverse.log) |
| Large degrees, Sections 16–21 | [Interval verifier](verification/certificate/run_review.py) · [Matrix](verification/certificate/second_matrix.py) · [Scalar bounds](verification/bridge.py) | [Quadratic form](logs/functional.log) |
| Degree 32 | [Original test](verification/finite32/) · [Tighter bounds](verification/ab32/run.py) | [Excursions](logs/ab32.log) |
| Degrees 64 and 128 | [Driver](verification/high/run.py) · [Row checks](verification/high/code/) · [64](verification/high/64/) · [128](verification/high/128/) | [Full grid checks](logs/high160.log) |
| Landing depths and partial quartic audit | [Depth bounds](verification/depth/check_depth.py) · [Scope](verification/depth/README.md) | [Depths](logs/depth.log) · [Quartic audit](logs/quartic.log) |
| Orbit experiments | [C++ iteration](verification/samples/walk.cpp) · [Tail statistics](verification/samples/tails.py) | [Trajectory statistics](logs/experiments.log) |

## Reproduction

Start with a clean clone. The reference environment used Python 3.9.6 and python-flint 0.6.0. Keep Python assertions enabled. These commands use a POSIX shell.

```sh
git clone https://github.com/HaoYoungJi/fibonacci-julia-drift.git
cd fibonacci-julia-drift
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
sh rerun.sh --quick
```

The quick run checks input hashes, integer arithmetic, selected scalar inequalities, recorded trajectories and the published tables. To rebuild the interval matrix and evaluate the fixed-degree grids, use the full [replay script](rerun.sh). It writes logs to a new directory.

```sh
WORKERS=8 sh rerun.sh
```

To inspect the results without repeating the full computations, run `python3 -B results.py` or open [NUMERICS.html](NUMERICS.html) locally. The [reproduction guide](REPRODUCING.md) lists individual commands, optional simulation dependencies and the scope of each check. [SHA256SUMS](SHA256SUMS) covers the distributed files. The [reference logs](logs/) are retained for comparison.

## Lean scope

[Crossing.lean](Crossing.lean) imports Std and was checked with Lean 4.37.0. Run `lean Crossing.lean` from the repository root. See the [Lean output](lean-check.txt).

The file treats a path with unit increments of either sign and an explicit exit hypothesis. It proves the one-step identity, the finite sum identity and a bound on the endpoint correction. The drift, invariant density and Julia set results are proved in the manuscript and have not been formalized in Lean.

## Citation

Haoyang Ji. *Drift and the area of Fibonacci Julia sets*. Research manuscript, revision 3, revised text (114 pages). [Repository](https://github.com/HaoYoungJi/fibonacci-julia-drift).
