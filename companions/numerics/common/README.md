# Weighted transfer test C

See [the numerical paper](../fibonacci_numerics.pdf), Sections 3–4 and Appendix A. The eight degrees are verified separately. The checks do not establish monotonicity with respect to degree.

## Reproduction

Use an environment with Python 3 and python-flint 0.6.0. The recorded run used CPython 3.9 on macOS. Run in this directory with assertions enabled.

    python3 -m pip install -r requirements.txt
    python3 -B replay.py

For a single group use e.g. python3 -B replay.py --base 64. On a system supporting fork, use python3 -B replay.py --workers 5 for parallel row checks. A full run can take considerable time.

The program checks the map enclosure first. The low.py checker uses the parameters for degree 62. All other degrees use mapcheck.py. Both use analytic.py. The degree subdirectories contain center and chart inputs, with the two scalar entries followed by the nonconstant coefficients in the center file. Three w*.txt files contain positive integer proposals, one per group. No input depends for its validity on the way it was proposed. Lines are horizontal index, vertical index, dyadic depth, label and weight.

The row.py checker encloses the finite rows and the geometric tail. normcalc.py checks the slack used for perturbations and excursion bounds. batch.py schedules the very same verify function on disjoint groups of cells and checks the final count. The recorded row runs used row.py for bases 64 and 68 and batch.py with five workers for 128. The logs include progress, floating point display values and the decisive completion records. Only the strict comparisons in Arb are used. A failing test stops the replay. Compare MAP PASS, MARGIN PASS and FULL PASS with verified.log.
