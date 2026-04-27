#ifndef RAND_T_C_H
#define RAND_T_C_H

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include <limits.h>
#include <time.h>

// =====================================================================================
// --- 演算法常量定義 ---
// 這些常量是 L'Ecuyer 組合式線性同餘產生器 (LCG) 和 Bays-Durham shuffle 演算法的核心參數。
// 該演算法結合了兩個獨立的LCG結果，並透過洗牌操作來產生週期極長、統計特性優良的偽隨機序列。
// 此實現源自經典著作 "Numerical Recipes in C"，是高品質科學模擬的常用選擇，其隨機性遠優於標準C庫的rand()。
// =====================================================================================

// --- L'Ecuyer 長週期產生器常數 ---
#define IM1 2147483563 // 第一個 LCG (線性同餘產生器) 的模數 m1
#define IM2 2147483399 // 第二個 LCG 的模數 m2
#define AM (1.0 / IM1) // 用於將第一個 LCG 的結果歸一化到 [0, 1) 區間
#define IMM1 (IM1 - 1)
#define IA1 40014 // LCG 1 的乘數 a1
#define IA2 40692 // LCG 2 的乘數 a2
#define IQ1 53668 // Schrage's method: floor(m1 / a1)，用於避免計算過程中的整數溢位
#define IQ2 52774 // Schrage's method: floor(m2 / a2)
#define IR1 12211 // Schrage's method: m1 mod a1
#define IR2 3791  // Schrage's method: m2 mod a2
#define M_PI 3.14159265358979323846

// --- Bays-Durham shuffle 常數 ---
// 這是一種洗牌演算法，用於打亂 LCG 輸出的序列，進一步消除低階序列相關性，提高隨機數的品質。
#define NTAB 32                // Bays-Durham shuffle (洗牌) 表的大小
#define NDIV (1 + IMM1 / NTAB) // 用於將一個整數映射到 NTAB 的索引範圍內

// --- 數值穩定性常數 ---
#define EPS 1.2e-7       // 一個極小值，用於防止 uniform_rand() 產生精確的 1.0
#define RNMX (1.0 - EPS) // 均勻隨機數的最大值 (略小於 1.0)，確保輸出區間為 [0.0, 1.0)

// --- PRNG 狀態封裝 ---
// 將所有內部狀態封裝到一個靜態結構體中，避免使用污染性的全域變數，提高模組的內聚性和可維護性。
static struct
{
    long idum1;    // LCG 產生器 #1 的當前狀態 (種子)
    long idum2;    // LCG 產生器 #2 的當前狀態 (種子)
    long iy;       // Bays-Durham shuffle 表的當前輸出值
    long iv[NTAB]; // Bays-Durham shuffle 表

    bool has_spare_gaussian; // Box-Muller 變換的備用值標誌
    double spare_gaussian;   // Box-Muller 變換的備用高斯隨機數

    bool is_initialized; // 確保 PRNG 至少被初始化過一次
} prng_state = {
    // 預設初始化值
    -1, // 將 idum1 設為負數，作為一個信號，將在第一次呼叫時觸發內部 shuffle 表的完整初始化流程。
    123456789L,
    0,
    {0},
    false,
    0.0,
    false};

// =====================================================================================
// --- 公共函式宣告 (Public Function Declarations) ---
// =====================================================================================
void rand_init(const char *seed_str);
double uniform_rand(void);
double gaussian(void);

// =====================================================================================
// --- 內部輔助函式實現 (Internal Helper Function Implementations) ---
// =====================================================================================

/**
 * @brief (內部函式) 設定自訂亂數產生器的種子。
 * @param seed 一個長整型種子值。
 */
static inline void _srand_custom_internal(long seed)
{
    // 將種子值設為負數。這是觸發 uniform_rand() 內部 shuffle 表初始化邏輯的信號。
    // 如果種子為 0，則將其設為 -1，以避免 LCG 演算法進入不動點或短週期。
    if (seed == 0)
    {
        prng_state.idum1 = -1L;
    }
    else if (seed == LONG_MIN)
    {
        // 安全地處理 LONG_MIN 的邊界情況，因為 -LONG_MIN 可能會溢位。
        prng_state.idum1 = LONG_MAX;
    }
    else
    {
        prng_state.idum1 = -labs(seed);
    }

    prng_state.is_initialized = true;

    // 重置高斯產生器的狀態，避免從舊種子生成的備用值被意外使用。
    prng_state.has_spare_gaussian = false;
    prng_state.spare_gaussian = 0.0;
}

// =====================================================================================
// --- 公共函式實現 (Public Function Implementations) ---
// =====================================================================================

/**
 * @brief 初始化整個亂數產生器模組。建議在程式啟動時呼叫一次以確保可重複性。
 * @details 使用當前系統時間戳和一個可選的字符串來生成一個獨特的種子，
 *          然後用這個種子初始化 C 標準庫的 rand() (以防萬一) 和本模組的高品質 PRNG。
 * @param seed_str [輸入] 一個可選的字符串，用於增加種子隨機性。可傳入 NULL。
 */
void rand_init(const char *seed_str)
{
    long time_seed = (long)time(NULL); // 以當前系統時間作為基礎種子
    long final_seed = time_seed;

    // 如果提供了額外的種子字符串，則將其內容混合進種子中，增加隨機性。
    if (seed_str)
    {
        for (size_t i = 0; i < strlen(seed_str); ++i)
        {
            // 乘以一個質數再相加，是一種常見且有效的簡單哈希混合方法。
            final_seed = final_seed * 31 + seed_str[i];
        }
    }

    // 1. 初始化 C 標準庫的 rand()，以防專案其他地方意外使用到它。
    srand((unsigned int)final_seed);

    // 2. 初始化本模組的高品質 PRNG。
    _srand_custom_internal(final_seed);

    printf("[INIT] High-quality random number generator initialized. (Base seed from time: %ld, Final seed: %ld)\n", time_seed, final_seed);
}

/**
 * @brief 產生一個在 [0.0, 1.0) 區間內均勻分布的雙精度浮點數。
 * @details 採用 L'Ecuyer 組合 LCG 演算法及 Bays-Durham shuffle，提供高品質的偽隨機序列。
 *          此實作源自 "Numerical Recipes in C" 中的 "ran2"。
 * @return 一個隨機的 double 值，範圍為 [0.0, 1.0)。
 */
double uniform_rand(void)
{
    // 如果使用者從未手動初始化，則進行一次預設初始化，增加函式庫的穩健性。
    if (!prng_state.is_initialized)
    {
        printf("[WARNING] PRNG not explicitly initialized. Performing default initialization.\n");
        rand_init("default_prng_init_from_uniform_rand");
    }

    int j;
    long k;

    // --- 內部狀態初始化 (僅在首次呼叫或手動重設種子時執行) ---
    // 透過檢查 idum1 是否為負來觸發。
    if (prng_state.idum1 < 0)
    {
        prng_state.idum1 = -prng_state.idum1;
        prng_state.idum2 = prng_state.idum1;

        // 使用 LCG 產生器"熱身" (warm-up) 幾輪，並用其輸出來填充 shuffle 表 `iv`，
        // 這可以打亂 LCG 初始序列的高度可預測性。
        for (j = NTAB + 7; j >= 0; j--)
        {
            // Schrage's method 用於高效地進行 (IA1 * idum1) % IM1 的大數模乘運算，可有效避免中途溢出。
            k = prng_state.idum1 / IQ1;
            prng_state.idum1 = IA1 * (prng_state.idum1 - k * IQ1) - k * IR1;
            if (prng_state.idum1 < 0)
                prng_state.idum1 += IM1;

            if (j < NTAB)
                prng_state.iv[j] = prng_state.idum1;
        }
        prng_state.iy = prng_state.iv[0];
    }

    // --- 核心演算法：結合兩個LCG並通過shuffle表生成下一個亂數 ---
    // 更新第一個 LCG 狀態
    k = prng_state.idum1 / IQ1;
    prng_state.idum1 = IA1 * (prng_state.idum1 - k * IQ1) - k * IR1;
    if (prng_state.idum1 < 0)
        prng_state.idum1 += IM1;

    // 更新第二個 LCG 狀態
    k = prng_state.idum2 / IQ2;
    prng_state.idum2 = IA2 * (prng_state.idum2 - k * IQ2) - k * IR2;
    if (prng_state.idum2 < 0)
        prng_state.idum2 += IM2;

    // Bays-Durham shuffle:
    // 1. 使用上一個輸出 `iy` 計算出在 shuffle 表 `iv` 中的一個索引 `j`。
    j = (int)(prng_state.iy / NDIV);
    // 2. 將該位置的值 `iv[j]` 與第二個 LCG 的狀態 `idum2` 組合，得到新的輸出 `iy`。
    prng_state.iy = prng_state.iv[j] - prng_state.idum2;
    // 3. 用第一個 LCG 的新狀態 `idum1` 替換被取出的 shuffle 表項。
    prng_state.iv[j] = prng_state.idum1;
    if (prng_state.iy < 1)
        prng_state.iy += IMM1;

    // 將整數結果正規化到 [0.0, 1.0) 區間，並透過 RNMX 確保不輸出精確的 1.0
    double temp = AM * prng_state.iy;
    return (temp > RNMX) ? RNMX : temp;
}

/**
 * @brief 產生一個服從標準常態分布 (均值0, 標準差1) 的隨機數。
 * @details 採用 Box-Muller 變換方法，並使用緩存優化。每次內部計算會生成一對獨立的高斯隨機數，
 *          函數會返回其中一個，並將另一個暫存起來供下次呼叫時直接使用，使平均效率提高近一倍。
 *          這對於模擬 AWGN (加性高斯白噪聲) 通道至關重要。
 * @return 一個高斯分佈的 double 值。
 */
double gaussian(void)
{
    // 如果有緩存的備用值，直接返回它，並清除標誌，這是主要的效能優化點。
    if (prng_state.has_spare_gaussian)
    {
        prng_state.has_spare_gaussian = false;
        return prng_state.spare_gaussian;
    }
    // 如果沒有備用值，則生成一對新的高斯數。
    else
    {
        double u1, u2, s;
        // 使用 "rejection method" 來確保點 (u1, u2) 是均勻分佈在單位圓內的。
        // 這一步是 Box-Muller 變換的極座標形式 (polar form) 的要求。
        do
        {
            u1 = 2.0 * uniform_rand() - 1.0; // 將 [0,1) 映射到 [-1, 1)
            u2 = 2.0 * uniform_rand() - 1.0; // 將 [0,1) 映射到 [-1, 1)
            s = u1 * u1 + u2 * u2;
        } while (s >= 1.0 || s == 0.0); // 循環直到點 (u1, u2) 落在單位圓內部 (不含邊界和圓心)。

        // Box-Muller 變換的核心公式
        double r = sqrt(-2.0 * log(s) / s);

        // 生成一對獨立的標準常態分佈隨機數 (g1, g2)
        // g1 = u1 * r;
        // g2 = u2 * r;

        // 保存其中一個 (g2) 作為備用值
        prng_state.spare_gaussian = u2 * r;
        prng_state.has_spare_gaussian = true;

        // 返回另一個 (g1)
        return u1 * r;
    }
}

static inline double cauchy_rand(double location, double scale)
{
    if (!(scale > 0.0))
        return location;

    // 以最多兩次重試方式避免 tan() 發散造成 inf/NaN
    for (int attempt = 0; attempt < 2; ++attempt)
    {
        double p = uniform_rand();
        const double eps = 1e-12;
        if (p < eps)
            p = eps;
        else if (p > 1.0 - eps)
            p = 1.0 - eps;

        double t = tan(M_PI * (p - 0.5));
        double x = location + scale * t;

        if (isfinite(x))
            return x; // 正常返回
        // 若非有限值（極端尾端），重試一次
    }
    // 如果極小機率仍不有限，回傳 location（或可改成最大的有限 double）
    return location;
}

static inline double gauss_rand(double mu, double sigma)
{
    static bool has_spare = false;
    static double spare;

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
    if (u1 < eps)
        u1 = eps;

    double mag = sqrt(-2.0 * log(u1));
    double z0 = mag * cos(2.0 * M_PI * u2);
    double z1 = mag * sin(2.0 * M_PI * u2);
    spare = z1;
    has_spare = true;
    return mu + sigma * z0;
}
#endif