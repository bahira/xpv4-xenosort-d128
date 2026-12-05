/* XPv4 D=128 on the XENO-SORT lifting.
   N=2^20 keys x_t in R^128. SimHash projects each key onto 20 Rademacher
   hyperplanes, giving a 20-bit code c_t; the Gray code g_t = c_t ^ (c_t>>1) is
   radix-sorted (2 x 10-bit stable passes) to reorder the keys so that similar
   vectors become adjacent. The XPv4 page/chunk hierarchy is then built on the
   reordered keys and prunes with the exact dual bound
       UB(B) = min( sum_d max(Q_d L_B[d], Q_d U_B[d]),  <Q,mu_B> + |Q| R_B )
   both provably >= max_t <Q,K_t>. The point is measured: the same keys, same
   query, same bounds, only the order changes -- and with it how much the
   hierarchy can prune. Checked against a brute-force FP32 oracle. */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define D 128
#define HB 20
#define N_TOK (1u << 20)
#define PAGE 256
#define CHUNK 16
#define N_PAGES (N_TOK / PAGE)
#define N_CHUNKS (N_TOK / CHUNK)

static uint64_t rng = 0x243F6A8885A308D3ULL;
static uint64_t xs(void) {
    uint64_t z = (rng += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static float urand(void) { return (float)((xs() >> 40) * (1.0 / 16777216.0)); }
static float nrand(void) { float u = urand(); if (u < 1e-7f) u = 1e-7f; return sqrtf(-2.0f * logf(u)) * cosf(6.283185307f * urand()); }
static double now_ms(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec * 1000.0 + ts.tv_nsec / 1e6; }

static float *K;
static float  Q[D], Qn;
static float  H[HB][D];

typedef struct { float L[D], U[D]; float mu[D]; float radius; } Block;

static inline float dot128(const float *a, const float *b) { float s = 0; for (int d = 0; d < D; d++) s += a[d] * b[d]; return s; }
static inline float exact_score(const float *keys, uint32_t t) { return dot128(Q, keys + (size_t)t * D); }
static inline float block_mean(const Block *b) { return dot128(Q, b->mu); }
static inline float block_ub(const Block *b) {
    float box = 0, m = 0;
    for (int d = 0; d < D; d++) { float v = (Q[d] >= 0) ? Q[d] * b->U[d] : Q[d] * b->L[d]; box += v; m += Q[d] * b->mu[d]; }
    float ball = m + Qn * b->radius;
    return (box < ball ? box : ball);
}

static int run_order(float *keys, const char *label, float dp, float dc) {
    Block *pages = malloc((size_t)N_PAGES * sizeof(Block));
    Block *chunks = malloc((size_t)N_CHUNKS * sizeof(Block));
    if (!pages || !chunks) { fprintf(stderr, "OOM\n"); exit(1); }
    double tb = now_ms();
    for (uint32_t g = 0; g < N_CHUNKS; g++) {
        Block *b = &chunks[g]; uint32_t first = g * CHUNK;
        for (int d = 0; d < D; d++) { b->L[d] = 1e30f; b->U[d] = -1e30f; b->mu[d] = 0; }
        for (uint32_t i = 0; i < CHUNK; i++) { const float *k = keys + (size_t)(first + i) * D; for (int d = 0; d < D; d++) { if (k[d] < b->L[d]) b->L[d] = k[d]; if (k[d] > b->U[d]) b->U[d] = k[d]; b->mu[d] += k[d]; } }
        for (int d = 0; d < D; d++) b->mu[d] /= CHUNK;
        float r2 = 0;
        for (uint32_t i = 0; i < CHUNK; i++) { const float *k = keys + (size_t)(first + i) * D; float r = 0; for (int d = 0; d < D; d++) { float df = k[d] - b->mu[d]; r += df * df; } if (r > r2) r2 = r; }
        b->radius = sqrtf(r2) * (1.0f + 1e-6f);
    }
    for (uint32_t p = 0; p < N_PAGES; p++) {
        Block *b = &pages[p]; uint32_t first = p * PAGE;
        for (int d = 0; d < D; d++) { b->L[d] = 1e30f; b->U[d] = -1e30f; b->mu[d] = 0; }
        for (uint32_t i = 0; i < PAGE; i++) { const float *k = keys + (size_t)(first + i) * D; for (int d = 0; d < D; d++) { if (k[d] < b->L[d]) b->L[d] = k[d]; if (k[d] > b->U[d]) b->U[d] = k[d]; b->mu[d] += k[d]; } }
        for (int d = 0; d < D; d++) b->mu[d] /= PAGE;
        float r2 = 0;
        for (uint32_t i = 0; i < PAGE; i++) { const float *k = keys + (size_t)(first + i) * D; float r = 0; for (int d = 0; d < D; d++) { float df = k[d] - b->mu[d]; r += df * df; } if (r > r2) r2 = r; }
        b->radius = sqrtf(r2) * (1.0f + 1e-6f);
    }
    double dtb = now_ms() - tb;
    double avg_radius = 0; for (uint32_t p = 0; p < N_PAGES; p++) avg_radius += pages[p].radius; avg_radius /= N_PAGES;

    float mx = -1e30f; uint32_t barg = 0;
    for (uint32_t t = 0; t < N_TOK; t++) { float s = exact_score(keys, t); if (s > mx) { mx = s; barg = t; } }

    long viol = 0;
    for (uint32_t p = 0; p < N_PAGES; p++) { float ub = block_ub(&pages[p]); for (uint32_t i = 0; i < PAGE; i++) if (exact_score(keys, p * PAGE + i) > ub + 1e-3f) viol++; }
    for (uint32_t g = 0; g < N_CHUNKS; g++) { float ub = block_ub(&chunks[g]); for (uint32_t i = 0; i < CHUNK; i++) if (exact_score(keys, g * CHUNK + i) > ub + 1e-3f) viol++; }

    double t0 = now_ms();
    typedef struct { float s; uint32_t p; } Cand;
    Cand top[8]; for (int k = 0; k < 8; k++) { top[k].s = -1e30f; top[k].p = 0; }
    for (uint32_t p = 0; p < N_PAGES; p++) { float ub = block_ub(&pages[p]); if (ub > top[7].s) { int pos = 7; while (pos > 0 && ub > top[pos - 1].s) { top[pos] = top[pos - 1]; pos--; } top[pos].s = ub; top[pos].p = p; } }
    float m_best = -1e30f; uint32_t arg_best = 0;
    for (int k = 0; k < 8; k++) { uint32_t p = top[k].p; for (uint32_t i = 0; i < PAGE; i++) { uint32_t t = p * PAGE + i; float s = exact_score(keys, t); if (s > m_best) { m_best = s; arg_best = t; } } }
    uint64_t ck = 0; float l0max = -1e30f; uint32_t l0arg = 0;
    for (uint32_t p = 0; p < N_PAGES; p++) {
        const Block *b = &pages[p]; float ub = block_ub(b);
        if (ub < m_best - dp) continue;
        for (uint32_t c = 0; c < PAGE / CHUNK; c++) {
            uint32_t g = p * (PAGE / CHUNK) + c; const Block *cb = &chunks[g]; float cub = block_ub(cb);
            if (cub < m_best - dc) continue;
            ck++;
            for (uint32_t i = 0; i < CHUNK; i++) { uint32_t t = g * CHUNK + i; float s = exact_score(keys, t); if (s > l0max) { l0max = s; l0arg = t; } }
        }
    }
    uint32_t xp_arg = (l0max > m_best) ? l0arg : arg_best;
    double dt_xp = now_ms() - t0;

    printf("[%s] build %.0f ms | avg page radius %.2f | brute arg=%u max=%.4f | XPv4 %.1f ms hits=%d/1 arg=%u | chunks %llu/%d (%.3f%%) | bounds %ld viol\n",
           label, dtb, avg_radius, barg, mx, dt_xp, xp_arg == barg ? 1 : 0, xp_arg,
           (unsigned long long)ck, N_CHUNKS, 100.0 * (double)ck / N_CHUNKS, viol);
    free(pages); free(chunks);
    return (viol == 0 && xp_arg == barg) ? 1 : 0;
}

int main(void) {
    float dp = 5.0f, dc = 2.0f;
    if (getenv("DP")) dp = (float)atof(getenv("DP"));
    if (getenv("DC")) dc = (float)atof(getenv("DC"));

    K = malloc((size_t)N_TOK * D * sizeof(float));
    if (!K) { fprintf(stderr, "OOM\n"); return 1; }
    for (int h = 0; h < HB; h++) { float n = 0; for (int d = 0; d < D; d++) { H[h][d] = nrand(); n += H[h][d] * H[h][d]; } n = sqrtf(n); for (int d = 0; d < D; d++) H[h][d] /= n; }
    for (int d = 0; d < D; d++) Q[d] = nrand();
    Qn = sqrtf(dot128(Q, Q));
    for (uint32_t t = 0; t < N_TOK; t++) for (int d = 0; d < D; d++) K[(size_t)t * D + d] = nrand();
    /* needle = query (unique argmax) */
    uint32_t needle = 123456;
    for (int d = 0; d < D; d++) K[(size_t)needle * D + d] = Q[d];

    uint32_t *code = malloc((size_t)N_TOK * sizeof(uint32_t));
    uint32_t *idx = malloc((size_t)N_TOK * sizeof(uint32_t));
    uint32_t *tmp = malloc((size_t)N_TOK * sizeof(uint32_t));
    if (!code || !idx || !tmp) { fprintf(stderr, "OOM\n"); return 1; }
    for (uint32_t t = 0; t < N_TOK; t++) {
        const float *k = K + (size_t)t * D; uint32_t c = 0;
        for (int h = 0; h < HB; h++) if (dot128(H[h], k) > 0) c |= (1u << h);
        code[t] = c ^ (c >> 1);   /* Gray */
        idx[t] = t;
    }
    /* two stable 10-bit counting passes over the Gray code */
    for (int pass = 0; pass < 2; pass++) {
        int shift = pass * 10; uint32_t cnt[1024]; memset(cnt, 0, sizeof(cnt));
        for (uint32_t i = 0; i < N_TOK; i++) cnt[(code[idx[i]] >> shift) & 1023u]++;
        uint32_t acc = 0; for (int k = 0; k < 1024; k++) { uint32_t c = cnt[k]; cnt[k] = acc; acc += c; }
        for (uint32_t i = 0; i < N_TOK; i++) { uint32_t id = idx[i]; tmp[cnt[(code[id] >> shift) & 1023u]++] = id; }
        memcpy(idx, tmp, (size_t)N_TOK * sizeof(uint32_t));
    }
    float *K2 = malloc((size_t)N_TOK * D * sizeof(float));
    if (!K2) { fprintf(stderr, "OOM\n"); return 1; }
    for (uint32_t t = 0; t < N_TOK; t++) memcpy(K2 + (size_t)t * D, K + (size_t)idx[t] * D, (size_t)D * sizeof(float));

    int ok1 = run_order(K, "original order", dp, dc);
    int ok2 = run_order(K2, "XENO-SORT order", dp, dc);
    printf("RESULT: %s\n", (ok1 && ok2) ? "PASS" : "FAIL");
    return (ok1 && ok2) ? 0 : 1;
}
