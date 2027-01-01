# Weighted transfer test D and auxiliary bounds

Produced by Haoyang Ji

See [the numerical paper](../fibonacci_numerics.pdf), Appendices A and C. The checks cover finite
inequalities only. The proofs of the geometric inclusions, the construction
of the density at a root, the identification of the canonical map and the
passage to the polynomial are mathematical arguments.

## Replay

The recorded environment used Python 3.9.6 and python-flint 0.6.0.
Keep Python assertions enabled. Run from this directory.

    python3 -m pip install -r requirements.txt
    python3 -B replay.py kernel
    python3 -B replay.py high
    python3 -B replay.py 74 76 78 80 82

With no arguments the last command runs all targets in order. The kernel
check uses only the standard library. For a quick review without installing
packages run the kernel check and inspect the log files. A full replay checks
every cell and takes much longer.

## Inputs and outputs

* kernel_bounds.py uses integer arithmetic and rational enclosures for
  two values of the paired integral. See Appendix C for the tail bound.
* high contains the original finite quadratic-form certificate from the [main paper](../../../fibonacci_drift.pdf).
  run_review.py regenerates the matrix in a temporary directory and checks
  positive definiteness exactly. replay.log records this run.
* d74, d76, d78_82 contain separate parameter sets. Each numbered folder
  contains the chart coordinate, the approximate center, the integer grid
  weights and two logs. The center and weights are input data. mapcheck.py
  verifies the analytic enclosure, then verifyrows.py checks coverage under
  the allowed inverses, the tail bound and strict inequalities at 112 bits.
  The output lines MAP PASS and FULL PASS mark the two stages. Counts include
  multiplicity of branches using a shared enclosure. Printed maxima are
  rounded for display only. No orbit sampling is used.

The degree checks here cover 74, 76, 78, 80 and 82. See the [record index](../tables/record_index.csv) for the other tests.
