#include <stdio.h>
#include <math.h>
#include <fenv.h>

/* 忠實重建 Image/Algorithm7.jpg 的原始三階段演算法(OCR 逐行核對):
 *
 * Phase 1 (naive):
 *   while(s1!=s){ k++; s1=s; s=s+a_k(k); }
 *
 * Phase 2 (buffer, unit step, 到 k==2^24 為止):
 *   while(k!=2^24 && a_k(k)!=0){
 *     t_s=0;
 *     while(s1==s && k!=2^24 && a_k(k)!=0){
 *       t_s=t_s+a_k(k); k++; s=s+t_s;
 *     }
 *     s1=s;
 *   }
 *
 * Phase 3 (buffer + index jumping, SUBSERIES reading -- 只加 a_k(k) 一項):
 *   while(a_k(k)!=0){
 *     while(s1==s && a_k(k)!=0){
 *       t_s=t_s+a_k(k);
 *       e=floor(log2(k)); t_k=2^(e-23);
 *       k=k+t_k; s=s+t_s;
 *     }
 *     s1=s; t_s=0;
 *   }
 *
 * 關鍵:k 用 float 儲存(原始 Algorithm1.jpg: "float s=0.0,k=0.0,s1=1.0"),
 * 這是 Phase 2 在 k==2^24 就會停的原因(float k 過了 2^24 無法再 +1)。
 * 本重建保留這個特性,以便驗證表格數字的真實出處。
 */

typedef float (*term_fn)(float k);

static double run_original(term_fn a, long index_cap, float *S_out, int verbose) {
    float s = 0.0f, s1 = 1.0f, k = 0.0f;
    float t_s;
    long steps = 0;

    /* Phase 1 */
    while (s1 != s) {
        k = k + 1.0f;
        s1 = s;
        s = s + a(k);
        if (++steps > index_cap) { *S_out = s; return -1; }
    }
    if (verbose) fprintf(stderr, "  phase1 end: k=%.0f s=%.6f\n", k, s);

    /* Phase 2 */
    while (k != 16777216.0f && a(k) != 0.0f) {
        t_s = 0.0f;
        while (s1 == s && k != 16777216.0f && a(k) != 0.0f) {
            t_s = t_s + a(k);
            k = k + 1.0f;
            s = s + t_s;
            if (++steps > index_cap) { *S_out = s; return -1; }
        }
        s1 = s;
    }
    if (verbose) fprintf(stderr, "  phase2 end: k=%.0f s=%.6f\n", k, s);

    /* 若級數在 Phase 1/2 就已經 a_k(k)==0(下溢),代表收斂,直接回傳 */
    if (a(k) == 0.0f) { *S_out = s; return (double)k; }

    /* Phase 3 */
    t_s = 0.0f;
    float t_k = 0.0f;
    while (a(k) != 0.0f) {
        while (s1 == s && a(k) != 0.0f) {
            t_s = t_s + a(k);
            int e = (int)floorf(log2f(k));
            t_k = powf(2.0f, (float)(e - 23));
            k = k + t_k;
            s = s + t_s;
            if (++steps > index_cap) { *S_out = s; return -1; }
        }
        s1 = s;
        t_s = 0.0f;
    }
    *S_out = s;
    return (double)k;
}

/* 論文 convergent 表要驗證的五個級數 + 一個 divergent 的 p=1.01 */
static float t_exp(float k){ float e = expf(k); return e/(1.0f+e*e); }
static float t_k3_3k(float k){ return powf(k,3.0f)/powf(3.0f,k); }
static float t_root1(float k){ return powf((2.0f*k+3.0f)/(3.0f*k+2.0f), k); }
static float t_klogk3(float k){ if(k<2.0f) return 0.0f;
    float l = logf(k); return 1.0f/(k*l*l*l); }
static float t_p11(float k){ return powf(k, -1.1f); }
static float t_p101(float k){ return powf(k, -1.01f); }

int main(void) {
    fesetround(FE_TONEAREST);
    float S;
    double k;

    printf("=== 重跑原始 subseries reading 演算法,驗證論文表格數字 ===\n\n");

    k = run_original(t_exp, 100000000L, &S, 0);
    printf("sum e^k/(1+e^2k):     k=%.0f  S=%.6f   (論文記: 103)\n", k, S);

    k = run_original(t_k3_3k, 100000000L, &S, 0);
    printf("sum k^3/3^k:          k=%.0f  S=%.6f   (論文記: 22)\n", k, S);

    k = run_original(t_root1, 100000000L, &S, 0);
    printf("sum ((2k+3)/(3k+2))^k: k=%.0f  S=%.6f   (論文記: 53)\n", k, S);

    k = run_original(t_klogk3, 2000000000L, &S, 0);
    printf("sum 1/(k(ln k)^3):    k=%.0f  S=%.6f   (論文記: 7632840704)\n", k, S);

    k = run_original(t_p11, 2000000000L, &S, 0);
    printf("sum 1/k^1.1:          k=%.0f  S=%.6f   (論文記: 898783379456)\n", k, S);

    k = run_original(t_p101, 2000000000L, &S, 0);
    printf("sum 1/k^1.01:         k=%.0f  S=%.6f   (論文記: 11137000144896)\n", k, S);

    return 0;
}
