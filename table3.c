#include <stdio.h>
#include <math.h>
#include <fenv.h>

/* Buffered accumulation (Algorithm 3 邏輯,但 k 用 long 避免計數器本身
 * 溢位的 artifact):buffer 累積至 >= ULP(S) 才加進 S,k 每次 +1。
 * 對調和級數這種發散級數,buffer 理論上永遠不會"死掉"(它會一路長大),
 * 所以我們只需跑到某個上限,看它是否仍在成長(表示尚未偵測到收斂/發散)。
 */
static float ulp_of(float x){ if(x<=0.f) return ldexpf(1.f,-149);
    int e; frexpf(x,&e); return ldexpf(1.f,e-1-23); }

static double buffered_harmonic(long cap, float *S_out) {
    float S = 0.0f;
    long k = 1;
    while (k <= cap) {
        float u = ulp_of(S);
        float t = 0.0f;
        long k0 = k;
        while (t < u && k <= cap) {
            t += 1.0f/(float)k;
            k++;
            if (k - k0 > 500000000L) { *S_out = S; return -k; } /* buffer 卡死,回傳負值標記 */
        }
        if (t < u) { *S_out = S; return k; }  /* buffer 死掉:回傳停止點 */
        S += t;
    }
    *S_out = S;
    return cap;  /* 撞到上限,仍在成長 */
}

/* Kahan compensated summation,一般版本,套用在調和級數上,
 * 看它在哪個 k 停止成長(S 值不再變化,不論補償項 c 是否還在動)。 */
static double kahan_harmonic(long cap, float *S_out) {
    float S = 0.0f, c = 0.0f;
    long k = 1;
    float Sold = -1.0f;
    while (k <= cap) {
        float y = 1.0f/(float)k - c;
        float t = S + y;
        c = (t - S) - y;
        float Snew = t;
        if (Snew == Sold) { *S_out = S; return k; }
        Sold = S;
        S = Snew;
        k++;
    }
    *S_out = S;
    return cap;
}

int main(void) {
    fesetround(FE_TONEAREST);
    float S;
    long CAP = 200000000L;  /* 2億,遠超過 naive 的 2^21,足以看出趨勢 */

    double kb = buffered_harmonic(CAP, &S);
    if (kb < 0)
        printf("Buffered accumulation: k=%ld 時 buffer 本身停滯 (S=%.6f)\n", -(long)kb, S);
    else if (kb >= CAP)
        printf("Buffered accumulation: 到達測試上限 k=%ld 仍在成長 (S=%.6f)\n", CAP, S);
    else
        printf("Buffered accumulation: 停於 k=%.0f (S=%.6f)\n", kb, S);

    double kk = kahan_harmonic(CAP, &S);
    if (kk >= CAP)
        printf("Kahan summation:       到達測試上限 k=%ld 仍在成長 (S=%.6f)\n", CAP, S);
    else
        printf("Kahan summation:       停於 k=%.0f (S=%.6f)\n", kk, S);

    return 0;
}
