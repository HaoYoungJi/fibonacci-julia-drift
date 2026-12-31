# Necessary depths and a partial quartic replay

## Analytic test

Read [depth.pdf](depth.pdf) for the proof and the hypotheses. The high-degree bounds concern Zhang's Theorem 7.3 with the universal majorant in (7.1). They rule out some choices of parameters. They give no verdict on the area or drift at any of the five higher degrees. No higher-degree geometric boxes or orbit certificates have been computed here.

With python-flint 0.6.0, run

    python3 -B check_depth.py

Compare with depth.log. The script uses Arb balls at 192 bits and no fitted values. Its role is limited to scalar inequalities. To build the note, run pdflatex twice in a separate directory containing depth.tex, so that the TeX log does not replace the scalar log.

## Quartic replay

With standard Python 3, run

    python3 -B audit_logs.py

This reads the 5,905 hexadecimal rows exactly and checks the supplied accounting and kernel summaries. The 22 selected jobs exited successfully. These jobs cover archive integrity, local checks, geometry, independent kernel evaluation and accounting. The input to the independent kernel is the supplied boxes, loss areas and slit endpoints. Its 48,421,000 pairs use 5,905 support rows and 8,200 loss groups. The exact fresh minimum exceeds the lower bound used in the paper. The final ratio using that paper bound is 2128573712302080/2160534643703221.

The LAND and LOSS orbit jobs and the production kernel were not rerun. In particular, checking the sums and unions does not independently validate membership of every cell. The full driver stopped at the host stack check on macOS (hard limit less than the requested 128 MiB). This subset used the original job definitions and unmodified kernel sources. The independent C++ job was compiled for x86_64 and run in that mode for the 64-bit long double significand check. Kernel inputs used the original 120-bit chart construction. Host Python 3.12.16, NumPy 2.3.5 and mpmath 1.3.0. The commands and individual status codes are in logs/phases.jsonl.

To repeat the subset, obtain the [author's release v1.0.0](https://github.com/RunzeZhangMATH/quartic-fibonacci-verification/releases/tag/v1.0.0) separately. The source zip used here is 376,580,138 bytes, SHA-256 972906a2200181ff5ac7a8bb3fb97c7cea46cfb364bfe92e6c2b0c29fa8dc4f8. Use a fresh extraction and a new empty log directory. Set RELEASE to the extracted directory containing reproduce.py. Follow the software requirements in the release. Keep Python assertions enabled.

    python3 -B replay_subset.py "$RELEASE" fresh_logs integrity local geometry ikernel accounting
    cp "$RELEASE/independent_kernel_rows.txt" fresh_logs/rows.txt
    python3 -B audit_logs.py fresh_logs

The release is not bundled. For full verification on the author's recommended Linux host, follow the original README. The [paper](https://arxiv.org/abs/2611.18993v1) gives the normalization, theorem and quartic data. The necessary depth estimates are new calculations in this note.
