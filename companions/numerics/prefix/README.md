# Finite comparison for the complex Fibonacci drift

This directory contains the verification of Theorem B for the 30 even degrees from 6 through 64. See [the numerical paper](../fibonacci_numerics.pdf), Sections 6–9 and Appendix B. The [analytic proof at degree four](../../quartic/fibonacci_quartic.pdf) is separate.

## Reproduce

The recorded run used Python 3.9.6 and python-flint 0.6.0 on macOS. From this directory with Python and the listed dependency installed, run

    python3 verify.py 32 64
    python3 verify.py
    python3 tail_series.py

To install the dependency in a separate environment, one possible setup is

    python3 -m venv .venv
    . .venv/bin/activate
    python3 -m pip install -r requirements.txt

For independent checks in concurrent processes use `python3 verify.py --jobs 3`. Do not disable assertions. The default run checks 30 degrees. It stops if a required assertion fails. A successful full run ends with `COMPLETE 30`. Neither an internet connection nor an external map archive is needed once the dependency is installed. The supplied centers are read as input, then validated. Recreating their floating-point search is unnecessary for checking the result.

## What gets checked

* Each numbered directory contains the fixed chart coordinate and the approximate center of the map coefficients. The center by itself gives no error guarantee.
* analytic.py and validate.py check the analytic contraction, the two circles, the sector, and the derivative bound on the center disk. They use the coefficient method in the main paper, with parameters for these 30 degrees.
* geometry.py and setup_grid.py enclose the real endpoints and check the disk inclusions. The letter R in analytic.py means the chart radius. In geometry.py the variable r means the original real endpoint raised to the power 1/ell.
* main.py builds the positive Gram matrix. For degrees through 16 it also performs the whole matrix test. For higher degrees forms.py combines that matrix with a lower bound for the visits. The driver supplies the grid size in GRID.
* push.py validates the local inverse and the logarithmic expression used to transport a point. patches.py counts visits only when the entire polar cell passes the test. From degree 34 polygon.py supplies extra support lines. Floating-point angles only select candidates to test. All membership decisions use ball arithmetic.
* residual.py checks the return from the auxiliary circle to the original excursion tail in Section 9. The four fields after RETURN_TAIL are the degree, a sufficient depth m, the coefficient bound D1 and the dimensionless error bound. Passes require the latter to be below 0.009. The reported m need not be minimal.
* tail_series.py checks the limiting error at 0.11. It is separate from the finite-degree tests.
* recheck.log records the full replay. tails.log and series.log record the two shorter calculations. See also the [degree table](degrees.csv).

The acceptance test uses the stationary drift per first return, with upward motion assigned positive sign. No orbit sampling enters this verification. The certificate does not compute a numerical value of drift and does not cover every even degree. The area transfer to a polynomial is a separate argument.
