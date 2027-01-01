# Drift and the area of Fibonacci Julia sets

**Produced by Haoyang Ji**

This repository studies the planar area of the Julia set of the real Fibonacci polynomial $P_\ell(z)=z^\ell+c_{\mathrm{Fib}}(\ell)$ for even critical degree $\ell\ge 4$. The four papers are research manuscripts. The numerical programs check finite inequalities. The analytic arguments require separate mathematical review.

| Paper | PDF | LaTeX | Verification |
|---|---|---|---|
| Drift and the area of Fibonacci Julia sets · Revision 3 | [Main paper](fibonacci_drift.pdf) | [Source](fibonacci_drift.tex) | [Code](verification/) · [Guide](REPRODUCING.md) |
| Zero area for Fibonacci Julia sets of degrees 4, 6, 8 and 10 | [Degrees 4–10](companions/degrees-4-10/fibonacci_degrees_4_to_10.pdf) | [Source](companions/degrees-4-10/fibonacci_degrees_4_to_10.tex) | [Exact rational checks](companions/degrees-4-10/check_degrees_4_to_10.py) |
| An earlier proof for degree 4 using a Bergman space inequality | [Degree 4](companions/quartic/fibonacci_quartic.pdf) | [Source](companions/quartic/fibonacci_quartic.tex) | Analytic proof |
| Computer-assisted estimates for Fibonacci Julia sets | [Numerical paper](companions/numerics/fibonacci_numerics.pdf) | [Source](companions/numerics/fibonacci_numerics.tex) | [Unpacked programs and guide](companions/numerics/) · [Data](companions/numerics/tables/) |

[Main-paper tables](results.json) · [Lean source](Crossing.lean) · [中文审阅说明](REVIEW.zh.md) · [Checksums](SHA256SUMS)

## Companion papers

### Degrees 4, 6, 8 and 10

The [analytic companion](companions/degrees-4-10/fibonacci_degrees_4_to_10.pdf) gives a common proof for these four degrees. **Theorem A** gives zero planar area for the filled set and Julia set of the canonical box mapping and for the Julia set of the corresponding real unicritical Fibonacci polynomial. **Theorem B** gives negative drift for the projected return map.

Section 5 compares Dirichlet integrals of complete inverse branches on a single domain. With $x=\alpha^2$, the first two images contribute separately and the third radius controls the entire tail. Sections 6–10 bound the resulting coefficient

$$
Q_2=q_0^2+q_1^2+\frac{q_2^2}{1-x}.
$$

| Degree | Strict upper bound for $Q_2$ | Coefficient $\delta_\ell$ in Theorem B |
|---:|---:|---:|
| 4 | 0.27 | 0.73 |
| 6 | 0.56 | 0.44 |
| 8 | 0.82 | 0.18 |
| 10 | 0.99 | 0.01 |

For degree 10, $x<0.547$ and the three radii are $0.736$, $0.463$ and $0.325$. They give $Q_2<89624489/90600000<0.99$. The coefficient $0.01$ multiplies the positive mass $\mathcal H(A_\beta)$ in the lower bound for $-d_{10}$. The mass depends on the map.

To repeat the finite inequalities and compare the inputs with the four tables in the [LaTeX source](companions/degrees-4-10/fibonacci_degrees_4_to_10.tex), run this command from the repository root with Python 3.9 or later and assertions enabled.

```sh
python3 -B companions/degrees-4-10/check_degrees_4_to_10.py --check-tex
```

The [checker](companions/degrees-4-10/check_degrees_4_to_10.py) uses only the Python standard library. It evaluates rational bounds for the remainders by exact fraction arithmetic. Omit `--check-tex` to run it as a single file. It checks the arithmetic, including the five exclusion intervals in degree 10. It does not sample trajectories, compute the drift, or formalize the analytic arguments. Sections 11–12 explain how the drift implies the area conclusions and check the hypotheses of the rigidity theorem of Kozlovski, Shen and van Strien.

The [earlier degree 4 paper](companions/quartic/fibonacci_quartic.pdf) uses a Bergman space inequality on a half-plane. It remains available as a second proof for that degree.

### Finite-degree calculations

The [numerical paper](companions/numerics/fibonacci_numerics.pdf) uses the return map and sign convention of the main paper. Its two tests overlap.

- **Theorem A** gives $d_\ell\le (\log q)/\theta<0$ for every even degree from 4 through 82 and for 126 and 128. The weight is $\theta=16/(5\ell)$. The [47 grid records](companions/numerics/tables/record_index.csv) cover 42 distinct degrees.
- **Theorem B** compares gains and losses by a quadratic form for each even degree from 6 through 64. A common depth of 16 suffices. See the [30 comparisons](companions/numerics/tables/degrees.csv).
- **Degrees 256 and 512** have experimental estimates only. The [degree summary](companions/numerics/tables/fibonacci_degree_summary.csv) separates the interval tests from the orbit experiments.

Section 10 reports full grid reruns for test A at degree 4 and test E at degree 32, as well as all 30 quadratic-form comparisons. For the other 45 grid records the rerun checked the map enclosure, tree and tail bounds, applicable scalar inequalities and one selected row. The [record index](companions/numerics/tables/record_index.csv) gives paths to the original full logs. Checking a selected row does not verify the other rows.

| Calculation | Programs | Records |
|---|---|---|
| Weighted grids A–C | [A](companions/numerics/propagation/verify.py) · [B](companions/numerics/returns/verify.py) · [C](companions/numerics/common/replay.py) | [A at 4](companions/numerics/replay/quartic.log) |
| Weighted grids D–E | [D](companions/numerics/weighted/replay.py) · [E at 32](companions/numerics/drift_v3/verification/ab32/run.py) · [E at 64 and 128](companions/numerics/drift_v3/verification/high/run.py) | [E at 32](companions/numerics/replay/new32.log) |
| Finite comparison | [Driver](companions/numerics/prefix/verify.py) | [All 30 degrees](companions/numerics/replay/prefix.log) |
| Record audit and selected rows | [Audit](companions/numerics/audit.py) · [Selected rows](companions/numerics/spot.py) | [Audit log](companions/numerics/replay/record-audit.log) · [Selected rows](companions/numerics/replay/spot.log) |

From the repository root, run `python3 -B companions/numerics/audit.py` with Python 3.9 or later to check the stored records against the tables and manuscript. This uses only the standard library. For interval calculations, install the dependencies under [Reproduction](#reproduction), then follow the [numerical guide](companions/numerics/README.md). Run the commands in Section 10 from `companions/numerics/`.

## Main paper · Revision 3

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

## Interval estimates in the main paper

Proposition 25.1 gives $d_\ell\le \log(q)/\theta$. Each cell is checked by interval arithmetic before its upper endpoint is rounded for display. The calculation at degree 128 shares some sums over 2,101 larger squares.

| Degree | Cells | Finite terms | Max. upper endpoint, approx. | $q$ | Strict upper bound on drift |
|---:|---:|---:|---:|---:|---:|
| 32 | 9,826 | 10,060,608 | 0.9768393 | 0.977 | −0.2326 |
| 64 | 39,903 | 163,438,974 | 0.9937154 | 0.995 | −0.10025 |
| 128 | 296,607 | 65,614,549 | 0.9984349 | 0.999 | −0.04002 |

[Interval bounds](interval-bounds.csv) · [Degree 32](degree32.log) · [Degrees 64 and 128](degrees64-128.log) · [Quadratic form](quadratic-form.log) · [Table checks](table-checks.log)

The main paper’s comparison with the landing criterion uses [Runze Zhang's Proposition 12.1](https://arxiv.org/pdf/2611.18993v1#page=40). The archive contains a partial audit of the run in degree 4. The landing and loss computations rely on the [original verification release](https://github.com/RunzeZhangMATH/quartic-fibonacci-verification/releases/tag/v1.0.0).

## Orbit experiments

The following estimates come from 600 orbits per degree, with two batches of 300 orbits. Standard errors describe variation between orbit means. They exclude systematic errors from model fitting, stopping rules and unobserved tails. The degree 256 and 512 rows give experimental estimates only.

| Degree | Recorded returns | Mean displacement | Standard error | Mean times log degree |
|---:|---:|---:|---:|---:|
| 32 | 48,000,000 | -1.098979 | 0.000276 | -3.808773 |
| 64 | 48,000,000 | -1.003951 | 0.000418 | -4.175314 |
| 128 | 48,000,000 | -0.919050 | 0.000598 | -4.459259 |
| 256 | 96,000,000 | -0.848371 | 0.000609 | -4.704368 |
| 512 | 96,000,000 | -0.792206 | 0.000845 | -4.942039 |

[Orbit statistics](orbit-results.csv) · [18 main-paper tables, earlier runs and tail statistics](results.json)

The [per-orbit histograms](verification/samples/) cover 336 million recorded returns. The [earlier experiments](verification/earlier/) include a separate 40-million-return run at degree 32, finite polynomial itineraries, interpolation diagnostics and exploratory fits. Tables A.1–A.12 appear on pages 107–113.

## Verification code for the main paper

The links below refer to the main paper. The [original ZIP](fibonacci-drift-v3-verification.zip) contains the original 104-page manuscript and its split LaTeX source. Use the top-level PDF and TeX files for the 114-page revision.

| Calculation | Source and inputs | Recorded output |
|---|---|---|
| Tables, histograms and rounding | [results.py](results.py) · [data](data/) | [Table checks](logs/results.log) |
| Limiting inverse branches | [Real comparison](verification/limit/) · [Coefficient bounds](verification/certificate/coeff_check.py) | [Inverse checks](logs/inverse.log) |
| Large degrees, Sections 16–21 | [Interval verifier](verification/certificate/run_review.py) · [Matrix](verification/certificate/second_matrix.py) · [Scalar bounds](verification/bridge.py) | [Quadratic form](logs/functional.log) |
| Degree 32 | [Original test](verification/finite32/) · [Tighter bounds](verification/ab32/run.py) | [Excursions](logs/ab32.log) |
| Degrees 64 and 128 | [Driver](verification/high/run.py) · [Row checks](verification/high/code/) · [64](verification/high/64/) · [128](verification/high/128/) | [Full grid checks](logs/high160.log) |
| Landing depths and partial audit for degree 4 | [Depth bounds](verification/depth/check_depth.py) · [Scope](verification/depth/README.md) | [Depths](logs/depth.log) · [Degree 4 audit](logs/quartic.log) |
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

The quick run for the main paper checks input hashes, integer arithmetic, selected scalar inequalities, recorded trajectories and the published tables. To rebuild the interval matrix and evaluate the fixed-degree grids, use the full [replay script](rerun.sh). It writes logs to a new directory.

```sh
WORKERS=8 sh rerun.sh
```

To inspect the results without repeating the full computations, run `python3 -B results.py` or open [NUMERICS.html](NUMERICS.html) locally. The [reproduction guide](REPRODUCING.md) lists individual commands, optional simulation dependencies and the scope of each check. [SHA256SUMS](SHA256SUMS) covers the distributed files. The [reference logs](logs/) are retained for comparison.

## Lean scope

[Crossing.lean](Crossing.lean) imports Std and was checked with Lean 4.37.0. Run `lean Crossing.lean` from the repository root. See the [Lean output](lean-check.txt).

The file treats a path with unit increments of either sign and an explicit exit hypothesis. It proves the one-step identity, the finite sum identity and a bound on the endpoint correction. The drift, invariant density and Julia set results are proved in the manuscript and have not been formalized in Lean.

## Citation

- Haoyang Ji. [*Drift and the area of Fibonacci Julia sets*](fibonacci_drift.pdf). Research manuscript, revision 3.
- Haoyang Ji. [*Zero area for Fibonacci Julia sets of degrees 4, 6, 8 and 10*](companions/degrees-4-10/fibonacci_degrees_4_to_10.pdf). Companion paper.
- Haoyang Ji. [*An analytic proof of zero area for quartic Fibonacci Julia sets*](companions/quartic/fibonacci_quartic.pdf). Companion paper.
- Haoyang Ji. [*Computer-assisted estimates for Fibonacci Julia sets*](companions/numerics/fibonacci_numerics.pdf). Companion paper.

For a reproducible citation of a computation, include the [repository](https://github.com/HaoYoungJi/fibonacci-julia-drift) commit, the test and the degree.
