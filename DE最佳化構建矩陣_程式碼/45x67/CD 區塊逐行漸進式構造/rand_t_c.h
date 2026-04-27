#ifndef RAND_T_C_H
#define RAND_T_C_H

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include <limits.h>
#include <time.h>
#include <stdint.h>

// =====================================================================================
// --- 線程局部存儲 (TLS) 配置 ---
// 修改說明：移除了 <threads.h>，優先使用編譯器原生關鍵字以兼容 Windows/MinGW
// =====================================================================================

#if defined(_MSC_VER)
    // Visual Studio
    #define TLS_STORAGE __declspec(thread)
#elif defined(__GNUC__)
    // GCC / Clang (包括 MinGW)
    #define TLS_STORAGE __thread
#elif defined(__STDC_VERSION__) && __STDC_VERSION__ >= 201112L
    // 標準 C11 (如果編譯器不支援 __thread 且支援 _Thread_local 關鍵字)
    #define TLS_STORAGE _Thread_local
#else
    // 如果都不支援，發出警告但定義為空（這在並行時會出錯，但能通過編譯）
    #warning "Thread Local Storage not supported. Parallel execution is unsafe."
    #define TLS_STORAGE
#endif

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
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define NTAB 32
#define NDIV (1 + IMM1 / NTAB)
#define EPS 1.2e-7
#define RNMX (1.0 - EPS)

// --- PRNG 狀態封裝 ---
// 使用 TLS_STORAGE 確保每個線程擁有獨立的 PRNG 狀態
static TLS_STORAGE struct
{
    long idum1;
    long idum2;
    long iy;
    long iv[NTAB];
    bool has_spare_gaussian;
    double spare_gaussian;
    bool is_initialized;
} prng_state = {
    -1,
    123456789L,
    0,
    {0},
    false,
    0.0,
    false};

// =====================================================================================
// --- 內部輔助函式實現 ---
// =====================================================================================

static inline void _srand_custom_internal(long seed)
{
    if (seed == 0) prng_state.idum1 = -1L;
    else if (seed == LONG_MIN) prng_state.idum1 = LONG_MAX;
    else prng_state.idum1 = -labs(seed);

    prng_state.is_initialized = true;
    prng_state.has_spare_gaussian = false;
    prng_state.spare_gaussian = 0.0;
}

// =====================================================================================
// --- 公共函式實現 ---
// =====================================================================================

/**
 * @brief 初始化當前線程的亂數產生器。
 */
static inline void rand_init(const char *seed_str)
{
    long time_seed = (long)time(NULL);
    long final_seed = time_seed;

    // 混入線程特定信息 (堆疊地址) 確保不同線程種子不同
    int dummy_var;
    final_seed ^= (long)(uintptr_t)&dummy_var;

    if (seed_str)
    {
        for (size_t i = 0; i < strlen(seed_str); ++i)
        {
            final_seed = final_seed * 31 + seed_str[i];
        }
    }
    
    _srand_custom_internal(final_seed);
}

static inline double uniform_rand(void)
{
    if (!prng_state.is_initialized)
    {
        rand_init("auto_init");
    }

    int j;
    long k;

    if (prng_state.idum1 < 0)
    {
        prng_state.idum1 = (prng_state.idum1 == LONG_MIN) ? LONG_MAX : -prng_state.idum1;
        prng_state.idum2 = prng_state.idum1;

        for (j = NTAB + 7; j >= 0; j--)
        {
            k = prng_state.idum1 / IQ1;
            prng_state.idum1 = IA1 * (prng_state.idum1 - k * IQ1) - k * IR1;
            if (prng_state.idum1 < 0) prng_state.idum1 += IM1;
            if (j < NTAB) prng_state.iv[j] = prng_state.idum1;
        }
        prng_state.iy = prng_state.iv[0];
    }

    k = prng_state.idum1 / IQ1;
    prng_state.idum1 = IA1 * (prng_state.idum1 - k * IQ1) - k * IR1;
    if (prng_state.idum1 < 0) prng_state.idum1 += IM1;

    k = prng_state.idum2 / IQ2;
    prng_state.idum2 = IA2 * (prng_state.idum2 - k * IQ2) - k * IR2;
    if (prng_state.idum2 < 0) prng_state.idum2 += IM2;

    j = (int)(prng_state.iy / NDIV);
    prng_state.iy = prng_state.iv[j] - prng_state.idum2;
    prng_state.iv[j] = prng_state.idum1;
    if (prng_state.iy < 1) prng_state.iy += IMM1;

    double temp = AM * prng_state.iy;
    return (temp > RNMX) ? RNMX : temp;
}

static inline double gaussian(void)
{
    if (prng_state.has_spare_gaussian)
    {
        prng_state.has_spare_gaussian = false;
        return prng_state.spare_gaussian;
    }
    else
    {
        double u1, u2, s;
        do
        {
            u1 = 2.0 * uniform_rand() - 1.0;
            u2 = 2.0 * uniform_rand() - 1.0;
            s = u1 * u1 + u2 * u2;
        } while (s >= 1.0 || s == 0.0);

        double r = sqrt(-2.0 * log(s) / s);
        prng_state.spare_gaussian = u2 * r;
        prng_state.has_spare_gaussian = true;
        return u1 * r;
    }
}

static inline double cauchy_rand(double location, double scale)
{
    if (!(scale > 0.0)) return location;
    for (int attempt = 0; attempt < 2; ++attempt)
    {
        double p = uniform_rand();
        const double eps = 1e-12;
        if (p < eps) p = eps;
        else if (p > 1.0 - eps) p = 1.0 - eps;

        double t = tan(M_PI * (p - 0.5));
        double x = location + scale * t;
        // isinf/isnan 是 C99 標準宏
        if (!isinf(x) && !isnan(x)) return x;
    }
    return location;
}

static inline double gauss_rand(double mu, double sigma)
{
    static TLS_STORAGE bool has_spare = false;
    static TLS_STORAGE double spare;

    if (has_spare)
    {
        has_spare = false;
        return mu + sigma * spare;
    }
    if (!(sigma > 0.0))
    {
        has_spare = false;
        return mu;
    }

    double u1 = uniform_rand();
    double u2 = uniform_rand();
    const double eps = 1e-12;
    if (u1 < eps) u1 = eps;

    double mag = sqrt(-2.0 * log(u1));
    double z0 = mag * cos(2.0 * M_PI * u2);
    double z1 = mag * sin(2.0 * M_PI * u2);
    spare = z1;
    has_spare = true;
    return mu + sigma * z0;
}
#endif