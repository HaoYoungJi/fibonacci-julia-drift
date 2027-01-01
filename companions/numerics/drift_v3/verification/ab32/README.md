# Degree 32 excursion bounds

Read [ab32.pdf](ab32.pdf). The theorem concerns the canonical Fibonacci model. It uses no sampled trajectories. The analytic covering argument in Section 3 and the maximum argument in Section 4 replace comparison by a global Koebe constant. Transfer to a polynomial and the general equivalence theorem are outside this supplement.

## Replay

Use Python 3 with python-flint 0.6.0 and assertions enabled. Commands from this directory are

    python3 -m pip install python-flint==0.6.0
    python3 -B run.py 4

The integer is the worker count. The default precision for the cell calculation is 144 bits. The additional 160-bit replay in replay160.log used

    DRIFT32_BITS=160 python3 -B run.py 5

On this host the two passes gave the same displayed maximum row ratio near 0.97683929. The bound uses the strict Arb comparisons against 977/1000. The scalar estimates use the same weight table in units of 1e10. The original reference checker used the looser comparison against 98/100. The copy here changes this comparison only. The rows and map center are unchanged. The scalar script should only be used after the full cell check. See verification.tex for the analytic basis.

Compile the supplement twice using pdflatex ab32.tex. All files required for the computation are bundled. No cell-search phase is necessary.

## Files

- ab32.tex, preamble.tex, verification.tex and ab32.pdf contain the proof.
- base/ contains the inverse map, center, cell weights and interval verifiers.
- run.py runs both stages. excursions.py is the second stage.
- full.log and bounds.log record the 144-bit stages. replay160.log records the additional combined run.
- obligations.md lists the proof dependencies.
- SHA256SUMS records file hashes. Run shasum -a 256 -c SHA256SUMS on the extracted contents.

The replay verifies the interval inequalities. It cannot check the geometric identification of the map, domain coverage or the measure-theoretic argument. These are written proofs for review. The bounds do not identify the smallest depth where the ratio is less than one.
