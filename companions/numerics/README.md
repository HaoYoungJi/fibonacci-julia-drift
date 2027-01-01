# Computer-assisted estimates for Fibonacci Julia sets

**Produced by Haoyang Ji**

[PDF](fibonacci_numerics.pdf) · [LaTeX](fibonacci_numerics.tex) · [Degree summary](tables/fibonacci_degree_summary.csv) · [Grid records](tables/record_index.csv) · [Replay logs](replay/) · [Quartic proof](../quartic/fibonacci_quartic.pdf) · [Main paper](../../fibonacci_drift.pdf)

Use this directory as the working directory for Section 10. All programs and inputs are unpacked. The paths under `drift_v3/` preserve the layout used by test E. The estimates rely on the analytic identifications and transfer results cited in the paper. The numerical algorithms have not been formalized in Lean.

From the repository root, enter this directory with `cd companions/numerics`. For interval calculations install the repository dependency with `python3 -m pip install -r ../../requirements.txt` in a virtual environment.

## Start with the records

Start with a clean working copy. The standard-library audit requires Python 3.9 or later and does not change the inputs. The reference interpreter was CPython 3.9.6. Typical commands on macOS are

    shasum -a 256 -c SHA256SUMS
    python3 -B audit.py

The audit reads the tables, the manuscript, the stored full checks, the new replay logs and all 3,000 individual orbit records. It is a consistency test. The maximum displayed in a log cannot certify any other row. The [manifest](SHA256SUMS) covers the files in this directory and its subdirectories. Check it before running programs that write new logs.

## Interval calculations

Use CPython with python-flint 0.6.0 and leave assertions enabled. To repeat the analytic validation, grid inputs, tail and scalar checks and one designated row for each of the 47 records run

    python3 -B spot.py 3

The optional argument gives the number of concurrent checks. The selected address comes from the archived full run. An interval row comparison must pass before the displayed number is compared. The display tolerance only checks reproducibility. The signed bounds in the manuscript rely on the full verifiers.

Run the following commands from `companions/numerics/` for complete checks. Start with the degree-four test if desired. The full grid calculations can take considerable time. The returns driver creates log files inside the degree directories. Use one worker for test C on systems without `fork`.

    python3 -B propagation/verify.py --degree 4 --workers 2
    python3 -B propagation/verify.py --workers 3
    python3 -B returns/verify.py 3
    python3 -B common/replay.py --workers 3
    python3 -B weighted/replay.py 74 76 78 80 82
    DRIFT32_BITS=144 python3 -B drift_v3/verification/ab32/run.py 3
    python3 -B drift_v3/verification/high/run.py --bits 160 --workers 3
    python3 -B prefix/verify.py --jobs 3
    python3 -B prefix/tail_series.py
    python3 -B weighted/replay.py kernel high
    python3 -B drift_v3/verification/depth/check_depth.py
    (cd drift_v3/verification/depth && python3 -B audit_logs.py)

The last line audits selected external quartic records. The [full external release](https://github.com/RunzeZhangMATH/quartic-fibonacci-verification/releases/tag/v1.0.0) is distributed separately. The earlier degree-32 verifier is in drift_v3/verification/finite32. It uses the same 9,826 cell inputs as E with a weaker threshold. The A test at 32 has 13,371 cells.

## Numerical data and references

* [tables/fibonacci_degree_summary.csv](tables/fibonacci_degree_summary.csv) compares 44 degrees. Blank columns mean that no result of the indicated kind is supplied. The analytic quartic entry refers to the companion quartic paper.
* [tables/fibonacci_degree_checks.csv](tables/fibonacci_degree_checks.csv) lists 47 grid and degree pairs. The log field retains original archive paths. For convenient paths in this distribution use tables/record_index.csv.
* [tables/degrees.csv](tables/degrees.csv) records the 30 quadratic-form checks. Its theta is the matrix parameter theta_0. The exponential weight in A through E is always 3.2 divided by the critical degree.
* [tables/interval-bounds.csv](tables/interval-bounds.csv) gives the three E results. [tables/orbit-results.csv](tables/orbit-results.csv) contains all 21 fields of the five-degree experiment.
* replay/ contains the calculations repeated for the present companion. In particular prefix.log covers all 30 degrees, quartic.log and new32.log cover the two full grids, spot.log covers the 47 selected rows, and auxiliary.log contains the regenerated 61-dimensional matrix check. The other full grids are archived in the original calculation folders.
* Appendix C cites an earlier research note on the positive pressure root. That note is separate from this distribution. The auxiliary checks are in [weighted/](weighted/).

## Experimental checks

The following commands recount stored data without generating new orbits. The summary program needs NumPy and overwrites its local results.csv. Use a working copy.

    (cd drift_v3/verification/samples && python3 -B summary.py && python3 -B tails.py)
    (cd drift_v3/verification/earlier/drift32 && python3 -B verify.py h48.txt h64.txt)
    (cd drift_v3/verification/earlier/drift32/principal && python3 -B verify.py && python3 -B verify_dimensions.py)

To generate new floating-point orbits in a separate copy, run sh sweep.sh from drift_v3/verification/samples with NumPy, SciPy and a C++17 compiler available as clang++. This overwrites trajectory data in that copy. Floating-point orbits can vary with platform and compiler. There is no sign certificate at 256 or 512 in these data.

## Build

Run pdfLaTeX three times in a working copy. The source uses Latin Modern and the same style as the main paper. No external figures or bibliography files are required.

    pdflatex -interaction=nonstopmode -halt-on-error fibonacci_numerics.tex

