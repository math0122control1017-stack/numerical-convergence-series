/*
 * algorithm3.c -- Algorithm 3 ("dynamic accumulation") in binary32.
 *
 * Source of the "Alg. 3" columns of Tables 3 and 4 (K, the freezing index)
 * in "Numerical Convergence of Decreasing Positive Series: A Dynamic
 * Accumulation Criterion in Binary32".
 *
 * The three phases are a line-by-line transcription of the original
 * program listing (screenshot of the author's source, kept in the thesis
 * the paper grew out of). The transcription was done with the assistance
 * of an AI tool (Claude, Anthropic) and then checked against the values
 * printed in the paper; see README.md.
 *
 *   Phase 1  naive summation until fl(S + a_k) = S
 *   Phase 2  buffered accumulation, unit index steps, until k = 2^24
 *   Phase 3  buffered accumulation, index jump ulp(k) = 2^(floor(log2 k)-23),
 *            adding only the single term a_k at each visited index
 *            (the "subseries reading" described in Section 4 of the paper)
 *
 * Output K ("freezing index"): the index of the last term whose addition
 * changed S. The run ends when a_k underflows to 0 or when k exceeds the
 * ceiling 2^CAP (default CAP = 46 > log2 M = 40). For a series whose sum
 * freezes, K is far below the ceiling; if S is still changing near the
 * ceiling, K ~ 2^CAP > M and the series is reported as divergent.
 *
 * Classification (Definition 1 of the paper): K <= M = 2^40  ->  numerically
 * convergent;  K > M  ->  numerically divergent.
 *
 * Build:  gcc -O2 -std=gnu99 -ffp-contract=off -fexcess-precision=standard \
 *             -o algorithm3 algorithm3.c -lm
 * Usage:  ./algorithm3 all              # all series of Tables 3 and 4
 *         ./algorithm3 <id> [CAP] [p]   # one series; p only for id 8
 *
 * Note on the build flags: -ffp-contract=off keeps gcc from fusing
 * multiply-adds, so every float operation is rounded exactly once.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

static int    SER = 0;
static double PEXP = 1.1;          /* exponent for series 8 (p-series) */

static const char *NAME[] = {
  "1/k", "1/(k log k)", "(log k)/k", "2/sqrt(k)", "e^k/(1+e^(2k))",
  "k^3/3^k", "((2k+3)/(3k+2))^k", "1/(k (log k)^3)", "1/k^p"
};
#define NSER 9
/* series with a logarithm start at k = 2 (log 1 = 0); all others at k = 1 */
static int first_index(int s) { return (s == 1 || s == 2 || s == 7) ? 2 : 1; }

/* a_k evaluated in double, rounded once to binary32 */
static float a_k(float kf) {
  double x = kf, r;
  switch (SER) {
    case 0: r = 1.0 / x; break;
    case 1: r = 1.0 / (x * log(x)); break;
    case 2: r = log(x) / x; break;
    case 3: r = 2.0 / sqrt(x); break;
    case 4: r = exp(x) / (1.0 + exp(2 * x)); break;
    case 5: r = x * x * x / pow(3.0, x); break;
    case 6: r = pow((2 * x + 3) / (3 * x + 2), x); break;
    case 7: r = 1.0 / (x * pow(log(x), 3)); break;
    default: r = 1.0 / pow(x, PEXP); break;
  }
  return (float)r;
}

typedef struct { double naive_k; double K; double S; int hit_cap; } Result;

static Result run(int ser, double cap_log2) {
  SER = ser;
  const double cap = pow(2.0, cap_log2);
  float s = 0.0f, s1 = 1.0f, t_s = 0.0f, t_k = 0.0f;
  float k = (float)(first_index(ser) - 1);
  int e;
  double K = 0;
  Result R = {0, 0, 0, 0};

  /* Phase 1 */
  while (s1 != s) { k++; s1 = s; s = s + a_k(k); if (s != s1) K = k; }
  R.naive_k = k;                       /* first index that no longer changes S */

  /* Phase 2 */
  while (k != 16777216.0f && a_k(k) != 0.0f) {
    t_s = 0.0f;
    while (s1 == s && k != 16777216.0f && a_k(k) != 0.0f) {
      float sp = s, kk = k;
      t_s = t_s + a_k(k); k++; s = s + t_s;
      if (s != sp) K = kk;
    }
    s1 = s;
  }

  /* Phase 3 */
  while (a_k(k) != 0.0f) {
    int stop = 0;
    while (s1 == s && a_k(k) != 0.0f) {
      float kk = k, sp = s;
      t_s = t_s + a_k(k);
      e = (int)floor(log2(k));
      t_k = (float)pow(2.0, e - 23);
      k = k + t_k;
      s = s + t_s;
      if (s != sp) K = kk;             /* index of the term that moved S */
      if (k > cap) { stop = 1; R.hit_cap = 1; break; }
    }
    if (stop) break;
    s1 = s; t_s = 0.0f;
  }
  R.K = K; R.S = s;
  return R;
}

static void report(int ser, double cap_log2) {
  Result R = run(ser, cap_log2);
  const double M = pow(2.0, 40);
  printf("%-20s naive k_max = %-10.0f  K = %-16.0f (2^%.2f)  S = %-10.6f  %s%s\n",
         ser == 8 ? "1/k^p" : NAME[ser], R.naive_k, R.K, log2(R.K), R.S,
         R.K <= M ? "num. convergent" : "num. DIVERGENT",
         R.hit_cap ? "  [run stopped at the ceiling]" : "");
}

int main(int argc, char **argv) {
  double cap = 46;
  if (argc < 2) { fprintf(stderr, "usage: %s all | <id 0..8> [CAP] [p]\n", argv[0]); return 1; }
  if (argv[1][0] == 'a') {
    for (int s = 0; s < NSER; s++) {
      if (s == 8) {
        double ps[] = {1.01, 1.1};
        for (int j = 0; j < 2; j++) { PEXP = ps[j]; printf("p = %.2f: ", PEXP); report(8, cap); }
      } else report(s, cap);
    }
    return 0;
  }
  int id = atoi(argv[1]);
  if (argc > 2) cap = atof(argv[2]);
  if (argc > 3) PEXP = atof(argv[3]);
  report(id, cap);
  return 0;
}
