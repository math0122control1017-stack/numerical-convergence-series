#include <stdio.h>
#include <math.h>
#include <fenv.h>

/* 用同一支 naive 演算法,分別跑三種 rounding mode,看調和級數停在哪 */
static double run(int mode, float *S_out) {
    fesetround(mode);
    float S = 0.0f, Sold = -1.0f;
    long k = 0;
    while (S != Sold) {
        Sold = S; k++;
        S = S + 1.0f / (float)k;
        if (k > (1L<<26)) break;
    }
    *S_out = S;
    return (double)(k-1);
}

int main(void) {
    float S;
    double k;

    k = run(FE_TONEAREST, &S);
    printf("round-to-nearest : k = %.0f (2^%.4f), S = %.6f\n", k, log2(k), S);

    k = run(FE_DOWNWARD, &S);
    printf("round-DOWNWARD (向 -inf,等同截斷,因為都是正數) : k = %.0f (2^%.4f), S = %.6f\n", k, log2(k), S);

    k = run(FE_TOWARDZERO, &S);
    printf("round-toward-zero (截斷)    : k = %.0f (2^%.4f), S = %.6f\n", k, log2(k), S);

    k = run(FE_UPWARD, &S);
    printf("round-UPWARD (向 +inf)      : k = %.0f (2^%.4f), S = %.6f\n", k, log2(k), S);

    return 0;
}
