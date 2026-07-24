#include <stdio.h>
#include <math.h>
#include <fenv.h>
#include <time.h>

/* 忠實實作 chapters/Algorithm.tex 的 Algorithm 2 (S-T partitioning):
 *   for n = 1 to n_max:
 *     N = 2^n; S = 0; T = 0
 *     for k = 1 to N/2:
 *        S = S + 1/k
 *        T = T + 1/(N+1-k)
 *     output S+T
 *
 * 注意:S 和 T 本身都是普通逐項累加(沒有 buffer / index jumping),
 * 所以個別仍受 Lemma stag 限制。這裡要驗證的是:兩邊分開累加、
 * 最後相加,能不能讓「總和」的成長超過單純 naive 加總的停滯點。
 *
 * 成本是 O(N) 每個 n,所以 n 只能跑到現實可行的範圍(這裡到 30,
 * 即 N=2^30,內迴圈 2^29 次),遠遠到不了論文宣稱的 2^128。
 */
int main(void) {
    fesetround(FE_TONEAREST);
    double prevST = -1.0;
    for (int n = 1; n <= 30; n++) {
        long N = 1L << n;
        long half = N / 2;
        float S = 0.0f, T = 0.0f;
        for (long k = 1; k <= half; k++) {
            S = S + 1.0f / (float)k;
            T = T + 1.0f / (float)(N + 1 - k);
        }
        double ST = (double)S + (double)T;
        printf("n=%2d  N=2^%-3d  S=%.6f  T=%.6f  S+T=%.6f  %s\n",
               n, n, S, T, ST,
               (ST == prevST) ? "<-- 與上一個 n 相同(停滯)" : "");
        prevST = ST;
        fflush(stdout);
    }
    return 0;
}
