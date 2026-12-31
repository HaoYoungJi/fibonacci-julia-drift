# Drift and the area of Fibonacci Julia sets

**Produced by Haoyang Ji**

Research manuscript · Revision 3 · 104 pages

[Read the paper](fibonacci_drift.pdf) · [LaTeX source](fibonacci_drift.tex) · [Full verification package](fibonacci-drift-v3-verification.zip) · [All numerical tables](results.json) · [Lean source](Crossing.lean) · [中文审阅说明](REVIEW.zh.md)

This repository studies the area of the Julia set of the real Fibonacci polynomial $P_\ell(z)=z^\ell+c_{\mathrm{Fib}}(\ell)$ for even critical degree $\ell\ge 4$. The manuscript is a research draft. The numerical verifiers check the stated finite inequalities. The analytic reductions remain subject to mathematical review.

## Main results in the manuscript

- **Theorem A, p. 1.** The paper gives $10^{1\,000\,000}$ as a sufficient starting degree for zero planar area. The proof at a specified degree is in Sections 19–21. The smallest possible threshold is unknown.
- **Theorem B, p. 1.** Let $A_N$ and $B_N$ be the probabilities, under normalized planar area, of reaching depth $N$ in a positive or negative excursion before returning to or crossing the initial level. Positive area is characterized by the following series.

$$
\operatorname{area} J(P_\ell)>0
\quad\Longleftrightarrow\quad
\sum_{N\ge1}\frac{B_N}{A_N}<\infty
\quad\Longleftrightarrow\quad
\sum_{N\ge1} B_N<\infty .
$$

- **Theorem C, p. 2.** Positive drift corresponds to positive area. Both zero drift and negative drift give zero area. In the zero-drift case both excursion probabilities have order $1/N$.
- **Theorem D, p. 3.** For each fixed $0<\gamma_0<1/20$, along even degrees,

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

The verification archive also contains the original per-orbit histograms for 336 million recorded returns, an earlier 40-million-return experiment at degree 32, finite polynomial itineraries, interpolation diagnostics, discarded coarse trials and the original proof inputs. Tables A.1–A.12 are on pages 99–103.

## Reproduction

Download and extract [the verification archive](fibonacci-drift-v3-verification.zip). Open `NUMERICS.html` locally for a page-by-page index. Use Python 3 with `python-flint==0.6.0` and assertions enabled. From the extracted directory containing `rerun.sh`, run

```sh
python3 -B results.py
sh rerun.sh --quick
WORKERS=8 sh rerun.sh
```

The first command compares the printed tables with the records. The second also checks file integrity, integer arithmetic and selected numerical data. The last regenerates the interval matrix and checks all three fixed-degree grids. It writes new logs to a separate directory. The archive README gives commands for individual tests and optional orbit experiments. Use [SHA256SUMS](SHA256SUMS) to verify the repository downloads.

## Lean scope

[Crossing.lean](Crossing.lean) imports Std and was checked with Lean 4.37.0. Run `lean Crossing.lean` from the repository root. See the [Lean output](lean-check.txt).

The file treats a path with unit increments of either sign and an explicit exit hypothesis. It proves the one-step identity, the finite sum identity and a bound on the endpoint correction. The drift, invariant density and Julia set results are proved in the manuscript and have not been formalized in Lean.

## Citation

Haoyang Ji. *Drift and the area of Fibonacci Julia sets*. Research manuscript, revision 3. [Repository](https://github.com/HaoYoungJi/fibonacci-julia-drift).
