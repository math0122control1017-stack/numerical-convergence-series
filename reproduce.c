/* NOTE (read first).
 * The naive halting indices (k_max) printed by this program are the ones
 * used in the paper (Tables 2 and 3, Corollary 2.1).
 * The "dynamic" parts of this program implement a VARIANT of Phase 3 that
 * adds delta * a_k per jump (a quadrature reading). That is NOT Algorithm 3
 * of the paper, which adds only the single term a_k at each visited index.
 * The dynamic-algorithm columns of Tables 3 and 4 (halting index K) are
 * produced by algorithm3.c; use that file to check them.
 * 說明:本檔的 naive 欄位用於論文;「dynamic」部分是另一種讀法(每次跳躍加 delta*a_k),
 * 不是論文的 Algorithm 3。論文 Table 3/4 的 K 請用 algorithm3.c 驗證。
 */
/* =====================================================================
 * reproduce.c
 *
 * 重現「Numerical Convergence and Divergence of Decreasing Positive
 * Series」一文的全部數值結果。
 *
 * 編譯(重要 --- 旗標會影響結果):
 *     gcc -O2 -std=c99 -fexcess-precision=standard -ffloat-store \
 *         -o reproduce reproduce.c -lm
 *
 * 為什麼需要 -fexcess-precision=standard 與 -ffloat-store:
 *     x86 的 x87 浮點暫存器有 80-bit 額外精度。若不關閉,中間結果會以
 *     80-bit 計算後才捨入回 32-bit,binary32 的實驗結果會失真 --- 你會
 *     觀察到「比理論更好」的行為,而那是假的。x86-64 預設用 SSE 已無此
 *     問題,但 32-bit 目標或 -mfpmath=387 時會有。加上這兩個旗標可保證
 *     不論平台結果一致。審稿人一定會問編譯旗標。
 *
 * 執行:
 *     ./reproduce              跑全部
 *     ./reproduce sweep        只跑 p-series 的 M-sweep(論文最重要的實驗)
 *
 * 輸出為 TSV,可直接餵給 gnuplot / matplotlib 畫圖。
 * =====================================================================
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <fenv.h>

/* ------------------------------------------------------------------ */
/* ULP(x) = [x]_2 * 2^-23,[x]_2 = 不超過 x 的最大 2 冪                */
/* ------------------------------------------------------------------ */
static float ulp_of(float x)
{
    if (x <= 0.0f) return ldexpf(1.0f, -149);   /* 最小非正規數 */
    int e;
    frexpf(x, &e);                              /* x = m * 2^e, 0.5<=m<1 */
    return ldexpf(1.0f, e - 1 - 23);
}

/* 級數項的型別:輸入 index(double,可超過 2^24),回傳 binary32 項值 */
typedef float (*term_fn)(double k);

/* 起始 index。log 類級數必須從 k=2 開始:log(1)=0 會使項為 0 或發散,
   而演算法把「項為 0」當作下溢終止,從 k=1 起跑會立刻假性終止。      */
static double g_k0 = 1.0;

/* ------------------------------------------------------------------ */
/* 各測試級數                                                          */
/* ------------------------------------------------------------------ */
static double g_p = 1.0;   /* p-series 的參數,由 sweep 設定 */

static float t_harmonic (double k){ return (float)(1.0 / k); }
static float t_pseries  (double k){ return (float)(1.0 / pow(k, g_p)); }
static float t_klogk    (double k){ return (float)(1.0 / (k * log(k))); }
static float t_klogk3   (double k){ return (float)(1.0 / (k * pow(log(k),3.0))); }
static float t_logk_k   (double k){ return (float)(log(k) / k); }
static float t_2sqrtk   (double k){ return (float)(2.0 / sqrt(k)); }
static float t_kk1      (double k){ return (float)(1.0 / (k*(k+1.0))); }
static float t_3kk1     (double k){ return (float)(3.0 / (k*(k+1.0))); }
static float t_k_k3_5   (double k){ return (float)(k / (k*k*k + 5.0)); }
static float t_k3_3k    (double k){ double v = pow(k,3.0)/pow(3.0,k);
                                    return (float)v; }
static float t_root1    (double k){ return (float)pow((2*k+3)/(3*k+2), k); }
static float t_expser   (double k){ double e = exp(k);
                                    return (float)(e/(1.0+e*e)); }

/* ------------------------------------------------------------------ */
/* Algorithm 1: naive 逐項求和                                         */
/* 回傳停滯 index;S 由指標帶回                                        */
/* ------------------------------------------------------------------ */
static double alg_naive(term_fn a, float *S_out, double cap)
{
    float S = 0.0f;
    double k = g_k0;
    while (k <= cap) {
        float ak = a(k);
        if (ak == 0.0f) break;
        float Sn = S + ak;
        if (Sn == S) break;      /* 停滯 */
        S = Sn;
        k += 1.0;
    }
    *S_out = S;
    return k;
}

/* ------------------------------------------------------------------ */
/* Algorithm 7 (修正版): dynamic accumulation                          */
/*                                                                      */
/*   Phase 1  naive,直到停滯                                          */
/*   Phase 2  buffer 累積至 >= ULP(S),k 以 1 遞增,上限 2^24          */
/*   Phase 3  buffer 累積 + index jumping,增量 = ULP(k)               */
/*                                                                      */
/* 重要:Phase 3 採 QUADRATURE reading --- buffer 加的是 delta*a_k,     */
/* 不是 a_k。原稿的 C 程式(Algorithm7.jpg)加的是 a_k,那會算成子級數。 */
/*                                                                      */
/* 終止條件必須分辨三種情形,混淆它們正是原稿 16777216 的成因:         */
/*   EXIT_BUFFER_DEAD  buffer 自身停滯,再也達不到 ULP(S) -> 收斂      */
/*   EXIT_UNDERFLOW    a_k 下溢為 0                       -> 收斂      */
/*   EXIT_BOUND        k 超過 M                           -> 發散      */
/* 「撞到 Phase 2 的 2^24 邊界」不是終止,只是換相位。                  */
/* ------------------------------------------------------------------ */
enum { EXIT_BUFFER_DEAD, EXIT_UNDERFLOW, EXIT_BOUND };

/* 內層:累積 buffer 至 >= u。unit_step=1 表示 k 以 1 遞增(Phase 2),
   否則以 ULP(k) 跳躍並乘上 delta(Phase 3)。
   回傳 exit reason;*t_out 帶回 buffer,*k_io 帶回 index。            */
static int fill_buffer(term_fn a, float u, double *k_io, float *t_out,
                       double kcap, double M, int unit_step)
{
    float t = 0.0f;
    double k = *k_io;
    int reason = EXIT_BUFFER_DEAD;

    while (t < u) {
        if (k > M)    { reason = EXIT_BOUND;    break; }
        if (k >= kcap){ reason = EXIT_BOUND;    break; }  /* 相位邊界 */
        float term = a(k);
        if (term == 0.0f || !isfinite(term)) { reason = EXIT_UNDERFLOW; break; }

        float delta = 1.0f;
        float contrib = term;
        if (!unit_step) {
            delta = ulp_of((float)k);
            if (delta < 1.0f) delta = 1.0f;
            contrib = delta * term;             /* <-- QUADRATURE */
        }
        float tn = t + contrib;
        if (tn == t) { reason = EXIT_BUFFER_DEAD; break; }  /* buffer 停滯 */
        t = tn;
        k += (double)delta;
    }
    if (t >= u) reason = -1;      /* 成功:buffer 達標 */
    *k_io = k; *t_out = t;
    return reason;
}

static double alg_dynamic(term_fn a, float *S_out, double M, int verbose)
{
    float S = 0.0f;
    double k = g_k0;

    /* ---- Phase 1: naive ---- */
    while (k <= M) {
        float ak = a(k);
        if (ak == 0.0f || !isfinite(ak)) { *S_out = S; return k; }
        float Sn = S + ak;
        if (Sn == S) break;
        S = Sn;
        k += 1.0;
    }
    if (verbose) fprintf(stderr, "  phase1 end: k=%.0f S=%.7f\n", k, S);

    /* ---- Phase 2: buffer, unit step, 至 2^24 ---- */
    const double PH2CAP = 16777216.0;
    while (k < PH2CAP && k <= M) {
        float t; float u = ulp_of(S);
        int r = fill_buffer(a, u, &k, &t, PH2CAP, M, 1);
        if (r == -1) { S = S + t; continue; }
        if (r == EXIT_BOUND && k >= PH2CAP) {
            S = S + t;             /* 保留已累積的 buffer,進入 Phase 3 */
            break;
        }
        *S_out = S; return k;      /* buffer 死亡或下溢:收斂 */
    }
    if (verbose) fprintf(stderr, "  phase2 end: k=%.0f S=%.7f\n", k, S);

    /* ---- Phase 3: buffer + index jumping ---- */
    while (k <= M) {
        float t; float u = ulp_of(S);
        int r = fill_buffer(a, u, &k, &t, INFINITY, M, 0);
        if (r == -1) { S = S + t; continue; }
        S = S + t;
        *S_out = S; return k;      /* buffer 死亡 / 下溢 / 超過 M */
    }
    *S_out = S;
    return k;
}

/* ------------------------------------------------------------------ */
static void report(const char *name, term_fn a, double M, double k0)
{
    g_k0 = k0;
    float Sn = 0.0f, Sd = 0.0f;
    double kn = alg_naive(a, &Sn, 1e10);
    double kd = alg_dynamic(a, &Sd, M, 0);
    printf("%-26s\t%14.0f\t%10.6f\t%18.0f\t%8.2f\t%12.6f\t%s\n",
           name, kn, Sn, kd, log2(kd), Sd,
           kd > M ? "num.DIVERGENT" : "num.convergent");
}

/* ------------------------------------------------------------------ */
static void run_all(void)
{
    const double M = 1099511627776.0;   /* 2^40 */

    printf("# Algorithm 1 (naive) vs Algorithm 7 (dynamic), binary32, M=2^40\n");
    printf("# %-24s\t%14s\t%10s\t%18s\t%8s\t%12s\t%s\n",
           "series", "naive_k", "naive_S", "dyn_k", "log2", "dyn_S", "class");

    puts("#--- 論文 Table: divergent series ---");
    report("sum 1/k", t_harmonic, M, 1.0);
    report("sum 1/(k log k)  [CALIB]", t_klogk, M, 2.0);
    report("sum (log k)/k", t_logk_k, M, 2.0);
    report("sum 2/sqrt(k)", t_2sqrtk, M, 1.0);

    puts("#--- 論文 Table: convergent series ---");
    report("sum e^k/(1+e^2k)", t_expser, M, 1.0);
    report("sum k^3/3^k", t_k3_3k, M, 1.0);
    report("sum ((2k+3)/(3k+2))^k", t_root1, M, 1.0);
    report("sum 1/(k (log k)^3)", t_klogk3, M, 2.0);
    g_p = 1.1;  report("sum 1/k^1.1", t_pseries, M, 1.0);

    puts("#--- 失效區間 ---");
    g_p = 1.01; report("sum 1/k^1.01", t_pseries, M, 1.0);

    puts("#--- Remark artifact: 這幾個原稿都記為 16777216 ---");
    report("sum 1/(k(k+1))", t_kk1, M, 1.0);
    report("sum 3/(k(k+1))", t_3kk1, M, 1.0);
    report("sum k/(k^3+5)", t_k_k3_5, M, 1.0);
}

/* ------------------------------------------------------------------ */
/* p-series 的 M-sweep:論文最重要、目前完全缺失的實驗                  */
/* 對每個 M,掃 p 找出 K(p) 越過 M 的轉折點 = delta_c(M)               */
/* ------------------------------------------------------------------ */
static void run_sweep(void)
{
    double Ms[] = { 4294967296.0,        /* 2^32 */
                    68719476736.0,       /* 2^36 */
                    1099511627776.0,     /* 2^40 */
                    17592186044416.0 };  /* 2^44 */
    double ps[] = { 1.000, 1.002, 1.005, 1.008, 1.010,
                    1.012, 1.015, 1.020, 1.050, 1.100 };

    printf("# p-series M-sweep. 對每個 M,找 K(p) 首次 <= M 的 p,即 1+delta_c(M)\n");
    printf("# %-8s\t%-8s\t%18s\t%8s\t%s\n", "log2(M)", "p", "K", "log2(K)", "class");

    for (size_t i = 0; i < sizeof(Ms)/sizeof(Ms[0]); i++) {
        double M = Ms[i];
        for (size_t j = 0; j < sizeof(ps)/sizeof(ps[0]); j++) {
            g_p = ps[j];
            float S;
            g_k0 = 1.0;
            double K = alg_dynamic(t_pseries, &S, M, 0);
            printf("  %-8.0f\t%-8.3f\t%18.0f\t%8.2f\t%s\n",
                   log2(M), ps[j], K, log2(K),
                   K > M ? "num.DIVERGENT" : "num.convergent");
            fflush(stdout);
        }
        puts("");
    }
    printf("# 讀法:對每個 M,由上往下第一個 num.convergent 的 p 即為 1+delta_c(M)。\n");
    printf("# 若 delta_c 隨 M 增大而減小,Corollary (testable prediction) 成立。\n");
}

/* ------------------------------------------------------------------ */
int main(int argc, char **argv)
{
    /* 明確設定 round-to-nearest,不依賴預設 */
    fesetround(FE_TONEAREST);

    printf("# rounding mode: %s\n",
           fegetround() == FE_TONEAREST ? "FE_TONEAREST" : "OTHER -- 請檢查!");
    printf("# sizeof(float) = %zu, FLT_EPSILON-based ULP model\n", sizeof(float));
    printf("# 驗證: ULP(15.4) = %g  (應為 2^-20 = %g)\n",
           ulp_of(15.4f), ldexp(1.0, -20));
    puts("");

    if (argc > 1 && strcmp(argv[1], "sweep") == 0) run_sweep();
    else                                            run_all();
    return 0;
}
