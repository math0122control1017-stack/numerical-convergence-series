# Source code for "Numerical Convergence of Decreasing Positive Series"

All programs use IEEE-754 binary32 arithmetic with round-to-nearest-even.

## Build

```bash
gcc -O2 -std=gnu99 -ffp-contract=off -fexcess-precision=standard -o <name> <name>.c -lm
```

`-ffp-contract=off` stops gcc from fusing multiply-adds, so every float
operation is rounded once. `-fexcess-precision=standard` guards against the
x87 unit's 80-bit intermediate precision on some x86 targets; it is not
load-bearing on x86-64 with SSE (gcc's default), but costs nothing.

## Files and what each one verifies

| File | Produces | Paper location |
|---|---|---|
| `algorithm3.c` | Algorithm 3 (dynamic accumulation): the halting index K of each series, and its classification against M = 2^40 | Tables 3 and 4 (dynamic-algorithm columns), Section 6.3 |
| `reproduce.c` | Naive halting indices (k_max) for the harmonic series and the series of Tables 2 and 3, and the harmonic-series figure data | Table 2 and Table 3 (naive column), Corollary 2.1 |
| `round_check.c` | Harmonic-series naive stagnation point under four rounding modes | Remark 1 |
| `twoended.c` | S, T and S+T for the two-ended partitioning method at N = 2^n | Section 4.2 |
| `table3.c` | Buffered-accumulation and Kahan-summation behaviour on the harmonic series | Table 1 (strategy comparison) |

## `algorithm3.c`

```bash
./algorithm3 all              # all series of Tables 3 and 4, p = 1.01 and 1.1
./algorithm3 <id> [CAP] [p]   # one series (ids in the source); p only for id 8
```

The halting index K is the index of the last term whose addition changes
the sum S. The run ends when a_k underflows to zero or when k exceeds the
ceiling 2^CAP (default CAP = 46); K <= M = 2^40 means numerically
convergent, K > M numerically divergent. Phase 3 follows the
"subseries" reading of Section 4 of the paper: at each visited index only
the single term a_k is added to the buffer, and k advances by ulp(k).

Output of `./algorithm3 all` (binary32, M = 2^40):

| Series | naive k_max | K | Classification |
|---|---|---|---|
| 1/k | 2097152 | 14152880881664 (2^43.69) | divergent |
| 1/(k log k) | 628323 | 4574689099776 (2^42.06) | divergent |
| (log k)/k | 3984012 | 35007554912256 (2^44.99) | divergent |
| 2/sqrt(k) | 12658545 | reaches the ceiling (2^46) | divergent |
| e^k/(1+e^2k) | 18 | 17 | convergent |
| k^3/3^k | 23 | 22 | convergent |
| ((2k+3)/(3k+2))^k | 42 | 54 | convergent |
| 1/(k (log k)^3) | 10552 | 7632840704 | convergent |
| 1/k^1.1 | 740995 | 898783379456 | convergent |
| 1/k^1.01 | 1815681 | 11137000144896 | divergent |

## Provenance

The three phases of `algorithm3.c` are a line-by-line transcription of the
original program listing used for the thesis on which the paper builds. The
listing exists only as screenshots, and the transcription was made with the
assistance of an AI tool (Claude, Anthropic). It was checked against the
values printed in the paper: the large halting indices (7632840704,
898783379456, 11137000144896) and the calibration value 4574689099776 are
reproduced exactly, and (log k)/k gives K ~ 3.5 x 10^13 as stated.

One convention was added to the transcription: the original listing does not
say which index is reported as K, and the program as listed does not stop on
its own for slowly convergent series. K is defined as above (index of the last
term that changes S). Two entries of the thesis table differ from K under this
definition: 103 for e^k/(1+e^2k) is the last index at which a_k is still
nonzero in binary32, and 53 for ((2k+3)/(3k+2))^k is one less than the value computed here (54);
the classifications are unaffected.

A previous version of this repository contained `verify_original.c`, an
attempt to reconstruct the algorithm from OCR'd text, which did not reproduce
these numbers, and a `reproduce.c` whose dynamic part used a different
("quadrature") reading of Phase 3. Neither is used for the dynamic-algorithm
columns of the paper. `verify_original.c` has been removed; the dynamic part of
`reproduce.c` is kept only as an alternative variant and is labelled as such
at the top of that file.

P.-Y. Chen, *A Study on Numerical Convergence for Decreasing Positive
Series*, Master's thesis, Institute of Applied Mathematics, National
Cheng Kung University, Tainan, Taiwan, 2024.
