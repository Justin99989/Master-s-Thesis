#ifndef RAND_T_C_H
#define RAND_T_C_H

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include <limits.h>
#include <time.h>

// For OpenMP thread id
#include <omp.h>

// =====================================================================================
// --- 演算法常量定義 ---
// =====================================================================================
#define IM1 2147483563
#define IM2 2147483399
#define AM (1.0 / IM1)
#define IMM1 (IM1 - 1)
#define IA1 40014
#define IA2 40692
#define IQ1 53668
#define IQ2 52774
#define IR1 12211
#define IR2 3791
#define M_PI 3.14159265358979323846
#define NTAB 32
#define NDIV (1 + IMM1 / NTAB)
#define EPS 1.2e-7
#define RNMX (1.0 - EPS)

// =====================================================================================
// --- 線程安全的 PRNG 狀態結構 ---
// =====================================================================================
typedef struct PrngState
{
    long idum1;
    long idum2;
    long iy;
    long iv[NTAB];
    bool has_spare_gaussian;
    double spare_gaussian;
} PrngState;

static PrngState **g_prng_states = NULL;
static int g_num_threads = 0;

// =====================================================================================
// --- 公共函式宣告 (Public Function Declarations) ---
// =====================================================================================
void rand_init_parallel(int num_threads, const char *seed_str);
void rand_free_parallel(void);
double uniform_rand(int thread_id);
double gaussian(int thread_id);
// cauchy_rand 和 gauss_rand 定義為 static inline，無需在此宣告

// =====================================================================================
// --- 內部輔助函式實現 ---
// =====================================================================================
static inline void _srand_custom_internal(PrngState *state, long seed)
{
    if (seed == 0) {
        state->idum1 = -1L;
    } else if (seed == LONG_MIN) {
        state->idum1 = LONG_MAX;
    } else {
        state->idum1 = -labs(seed);
    }
    state->has_spare_gaussian = false;
    state->spare_gaussian = 0.0;
}

// =====================================================================================
// --- 公共函式實現 (Public Function Implementations) ---
// =====================================================================================

void rand_init_parallel(int num_threads, const char *seed_str)
{
    if (g_prng_states != NULL) {
        printf("[WARNING] PRNG already initialized. Re-initialization is not supported. Please call rand_free_parallel() first.\n");
        return;
    }

    long time_seed = (long)time(NULL);
    long final_seed = time_seed;

    if (seed_str) {
        for (size_t i = 0; i < strlen(seed_str); ++i) {
            final_seed = final_seed * 31 + seed_str[i];
        }
    }
    
    srand((unsigned int)final_seed);

    g_num_threads = num_threads > 0 ? num_threads : 1;
    g_prng_states = (PrngState **)malloc((size_t)g_num_threads * sizeof(PrngState *));
    if (!g_prng_states) {
        fprintf(stderr, "[ERROR] Failed to allocate memory for PRNG states array.\n");
        exit(1);
    }

    for (int i = 0; i < g_num_threads; ++i) {
        g_prng_states[i] = (PrngState *)malloc(sizeof(PrngState));
        if (!g_prng_states[i]) {
            fprintf(stderr, "[ERROR] Failed to allocate memory for PRNG state for thread %d.\n", i);
            for (int j = 0; j < i; ++j) free(g_prng_states[j]);
            free(g_prng_states);
            g_prng_states = NULL;
            exit(1);
        }
        _srand_custom_internal(g_prng_states[i], final_seed + i);
    }

    printf("[INIT] High-quality parallel random number generator initialized for %d threads.\n", g_num_threads);
}

void rand_free_parallel(void)
{
    if (g_prng_states) {
        for (int i = 0; i < g_num_threads; ++i) {
            if (g_prng_states[i]) {
                free(g_prng_states[i]);
            }
        }
        free(g_prng_states);
        g_prng_states = NULL;
        g_num_threads = 0;
        printf("[CLEANUP] Parallel PRNG states freed.\n");
    }
}

double uniform_rand(int thread_id)
{
    if (!g_prng_states || thread_id < 0 || thread_id >= g_num_threads) {
        // Fallback for safety, though should not happen if initialized correctly
        return ((double)rand() / (double)RAND_MAX);
    }

    PrngState *state = g_prng_states[thread_id];
    int j;
    long k;

    if (state->idum1 < 0)
    {
        state->idum1 = -state->idum1;
        state->idum2 = state->idum1;
        for (j = NTAB + 7; j >= 0; j--)
        {
            k = state->idum1 / IQ1;
            state->idum1 = IA1 * (state->idum1 - k * IQ1) - k * IR1;
            if (state->idum1 < 0) state->idum1 += IM1;
            if (j < NTAB) state->iv[j] = state->idum1;
        }
        state->iy = state->iv[0];
    }

    k = state->idum1 / IQ1;
    state->idum1 = IA1 * (state->idum1 - k * IQ1) - k * IR1;
    if (state->idum1 < 0) state->idum1 += IM1;

    k = state->idum2 / IQ2;
    state->idum2 = IA2 * (state->idum2 - k * IQ2) - k * IR2;
    if (state->idum2 < 0) state->idum2 += IM2;

    j = (int)(state->iy / NDIV);
    state->iy = state->iv[j] - state->idum2;
    state->iv[j] = state->idum1;
    if (state->iy < 1) state->iy += IMM1;

    double temp = AM * state->iy;
    return (temp > RNMX) ? RNMX : temp;
}

double gaussian(int thread_id)
{
    if (!g_prng_states || thread_id < 0 || thread_id >= g_num_threads) {
        return 0.0;
    }
    
    PrngState *state = g_prng_states[thread_id];

    if (state->has_spare_gaussian)
    {
        state->has_spare_gaussian = false;
        return state->spare_gaussian;
    }
    else
    {
        double u1, u2, s;
        do
        {
            u1 = 2.0 * uniform_rand(thread_id) - 1.0;
            u2 = 2.0 * uniform_rand(thread_id) - 1.0;
            s = u1 * u1 + u2 * u2;
        } while (s >= 1.0 || s == 0.0);

        double r = sqrt(-2.0 * log(s) / s);
        state->spare_gaussian = u2 * r;
        state->has_spare_gaussian = true;
        return u1 * r;
    }
}

static inline double cauchy_rand(double location, double scale, int thread_id)
{
    if (!(scale > 0.0)) return location;

    for (int attempt = 0; attempt < 2; ++attempt)
    {
        double p = uniform_rand(thread_id);
        const double eps = 1e-12;
        if (p < eps) p = eps;
        else if (p > 1.0 - eps) p = 1.0 - eps;

        double t = tan(M_PI * (p - 0.5));
        double x = location + scale * t;

        if (isfinite(x)) return x;
    }
    return location;
}

static inline double gauss_rand(double mu, double sigma, int thread_id)
{
    if (!(sigma > 0.0)) return mu;
    return mu + sigma * gaussian(thread_id);
}

#endif // RAND_T_C_H