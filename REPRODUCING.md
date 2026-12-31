# Drift and the area of Fibonacci Julia sets

**Produced by Haoyang Ji**

Revision 3 · Research manuscript · 114 pages

Open [the paper](fibonacci_drift.pdf) or [the numerical index](NUMERICS.html). The latter is in Chinese and links to PDF pages and individual logs. The [review notes](REVIEW.zh.md) distinguish mathematical arguments, finite computer-assisted comparisons and orbit data.

## Reading the paper

Theorem A appears on page 1. Pages 1–3 define the box mapping, the principal nest and the renormalization operator. Theorem B gives the excursion criterion on page 4. Theorem C classifies the sign of the drift on page 5. Theorem D states the logarithmic asymptotic on page 6. The proof outline, notation guide and contents are on pages 7, 8 and 9, respectively.

| Pages | Main question | Key location |
|---|---|---|
| 10–30 | What does area measure? | Propositions 2.3–2.6, 3.1 and 5.4, Corollary 5.11 |
| 31–59 | How does the return drift scale? | Proposition 8.3, Lemma 12.2 and Propositions 12.6–12.7 |
| 60–74 | What determines the sign of the limit? | Sections 13–18, especially equation (18.3) |
| 75–88 | Which explicit degree suffices? | Proposition 20.1, Lemmas 20.2–20.4 and Section 21 |
| 89–106 | How can the sign be tested at fixed degree? | Sections 22–26, including Propositions 22.5 and 25.1 |
| 107–113 | Which bounds enter proofs and which numbers are experimental? | Tables A.1–A.12 |
| 114 | References | The external quartic paper and release are linked here |

The numerical arguments are subject to the analytic reductions in the paper. The threshold 10^1000000 is a sufficient value in the manuscript. Its minimality and monotonicity in the degree are open here. For 256 and 512 only finite-orbit estimates of the drift are reported.

## Source and build

The standalone source contains all text and references. The [original ZIP](fibonacci-drift-v3-verification.zip) preserves the earlier 104-page text, including its split source and original verification files. For the single file run the following with TeX Live and pdfLaTeX from the repository root.

    mkdir -p build
    for pass in 1 2 3
    do
      pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build fibonacci_drift.tex
    done

The reference build used TeX Live 2021. The page links in NUMERICS.html refer to the 114-page PDF at the repository root. The comparison in logs/layout.log concerns the original archived manuscript.

## Reproducing the numerical checks

Run from the repository root. The reference system used Python 3.9.6 with python-flint 0.6.0. Leave assertions enabled. No network access or external coefficients are required for the local checks. The scripts do not download the author's quartic release.

    shasum -a 256 -c SHA256SUMS
    python3 -B results.py
    sh rerun.sh --quick
    WORKERS=8 sh rerun.sh

The four lines are alternatives with increasing scope. The first checks the distribution. The second reads the paper, saved logs and original histograms and compares them with data/results.json. The quick command also replays the integer test, checks cell labels, the necessary depths and the quartic record, and recounts the earlier experiments. The final command runs the local interval verifiers as well. Each invocation of rerun.sh creates a fresh replay directory. A full run includes a new calculation of the 61 by 61 matrix and all three fixed-degree grids. It uses the stored trajectory records, interpolation diagnostics and initial-sample result. The last two diagnostics have a separate optional replay below. Numeric checks do not validate mathematical hypotheses.

To run a single verification, first enter verification/ and then choose the relevant line. For the stronger 32 test the row precision is explicitly set to 144 bits. The 64 and 128 runs also support a single degree via --degree 64 or --degree 128.

    cd verification
    python3 -B verify.py files
    python3 -B verify.py integer
    python3 -B inspect_tables.py
    python3 -B audit/check_cutoff.py
    python3 -B verify.py limit
    (cd limit && python3 -B initial.py && python3 -B proof.py && python3 -B crosscheck.py)
    python3 -B bridge.py
    python3 -B verify.py 32 --bits 160 --workers 3
    DRIFT32_BITS=144 python3 -B ab32/run.py 3
    python3 -B high/run.py --bits 160 --workers 8
    python3 -B depth/check_depth.py
    (cd depth && python3 -B audit_logs.py)
    python3 -B samples/tails.py

## Map from the tables to the files

The path of each log in this table starts at logs/. Source paths in the right column start at verification/. These relative paths also apply to the short program names in the text.

| Tables | Log files | Inputs and algorithms |
|---|---|---|
| 1, 2, A.3 | functional.log, integer.log, bridge.log, inverse.log, cutoff.log | certificate/run_review.py, certificate/budget.py, limit/, bridge.py |
| 3, 4, A.1, A.2 | ab32.log, high160.log, bridge.log | ab32/excursions.py, high/code/scalars.py |
| 5, 6 | cells.log, order32.log, ab32.log, high160.log | finite32/, ab32/base/, high/64/, high/128/, high/code/ |
| A.4–A.7 | experiments.log | samples/a*.txt, samples/b*.txt, samples/results.csv and samples/tails.py |
| A.8, subsection A.5 | depth.log, quartic.log | depth/check_depth.py and depth/audit_logs.py |
| A.9 | high/logs/try28.log and high/logs/group72.log under verification/ | high/search/ |
| A.10–A.12 | previous.log, initial.log, interpolation.log, itineraries.log | earlier/drift32/ and its principal/ subdirectory |

The structured file data/results.json contains normalized table cells, unrounded sample statistics, interval strings and the provenance of comparisons. It stores the limits on printed decimals separately from the largest displayed row ratios. Rebuilding it with python3 -B results.py --write replaces the reference JSON. Use a separate working copy for this operation. data/pages.json records PDF labels. The script make_index.py rebuilds NUMERICS.html from these two files.

## Experiments and archives

Each degree in Tables A.4–A.7 has two batches of 300 orbits. The estimates were recounted from the saved histograms without simulating fresh trajectories. To generate new orbits with the supplied Taylor fits, run sh sweep.sh in a working copy of verification/samples/. To rewrite results.csv there use python3 summary.py. These steps require NumPy and, for the trajectory code, a C++17 compiler. Floating-point results depend on the platform. Sampling uncertainty excludes model and truncation errors.

To repeat the earlier interpolation and initial-area sample from the repository root, run sh legacy.sh with NumPy, SciPy and clang++. The reference versions were 2.0.2 and 1.13.1 for the two Python packages. Output goes to a fresh directory. The files under verification/earlier/drift_family/ retain exploratory fits at even degrees 34 to 44 without drift sign claims.

The 272 files listed in verification/SHA256SUMS retain their historical section numbers. A local temporary directory prefix was removed from verification/depth/logs/local2.log in this public copy. Its numerical contents are unchanged. References to Appendix K in those scripts refer to the material now in Sections 20–21. The scope of the archived quartic checks is recorded in verification/depth/README.md. Zhang's geometric landing and loss sets were not regenerated. The inverse checks share coefficient inputs and the Arb library. The Lean file concerns only a finite path identity. The rest of the proof is a mathematical manuscript.

## Lean check

Using Lean 4.37.0, run `lean verification/Crossing.lean` from this directory. The source imports only Std. See [the check log](logs/lean.log) for the version and the axioms reported for the one-step identity, its finite sum and the bound on the potential. An exit hypothesis is explicit in the Lean theorem. The analytic and area arguments are outside this formalization.
