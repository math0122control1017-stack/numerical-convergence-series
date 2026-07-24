# Source code for "Numerical Convergence of Decreasing Positive Series"

All programs use IEEE-754 binary32 arithmetic with round-to-nearest-even
(`fesetround(FE_TONEAREST)`), matching Section 7.1 of the paper.

## Build

```bash
gcc -O2 -std=c99 -fexcess-precision=standard -o <name> <name>.c -lm
```

The `-fexcess-precision=standard` flag guards against the x87 unit's
80-bit intermediate precision on some x86 targets; it is not
load-bearing on x86-64 with SSE (gcc's default), but costs nothing to
include.

## Files and what each one verifies

| File | Produces | Paper location |
|---|---|---|
| `reproduce.c` | Naive and dynamic-accumulation halting indices for the harmonic series, the p-series family, and the log/exponential-type series tested in Section 7 | Table 2 (divergent series), harmonic series figure data, Corollary 2.1 |
| `round_check.c` | Harmonic series naive stagnation point under four different rounding modes | Remark 1 (determining the rounding mode from published data) |
| `twoended.c` | S, T, and S+T for the two-ended partitioning method at N = 2^n, n = 1..30 | Section 4.2 (two-ended partitioning) |
| `table3.c` | Buffered-accumulation and Kahan-summation halting behaviour on the harmonic series | Table 1 (strategy comparison) |
| `verify_original.c` | Attempted reconstruction of the original three-phase dynamic-accumulation algorithm from OCR'd source-code images, used to attempt independent verification of the historical halting indices in Table 3 | Remark on the source of the dynamic-algorithm indices (Section 7.3); see note below |

## A note on `verify_original.c`

This program does **not** reproduce the specific halting indices
reported in the thesis underlying this work (103, 22, 53, 7632840704,
898783379456, 11137000144896). That discrepancy is discussed explicitly
in the paper: the original source code is available to us only as
screenshots, not as compilable text, and reconstruction from images
does not guarantee a byte-exact match. The classifications
(convergent/divergent) are not in question; the exact indices should be
confirmed by re-running the authors' own original source before final
submission. This file is included for transparency about what was and
was not independently verified, not as a claim that it reproduces the
historical numbers.

## Provenance

This code was written to support revisions to the thesis:

P.-Y. Chen, *A Study on Numerical Convergence for Decreasing Positive
Series*, Master's thesis, Institute of Applied Mathematics, National
Cheng Kung University, Tainan, Taiwan, 2024.
