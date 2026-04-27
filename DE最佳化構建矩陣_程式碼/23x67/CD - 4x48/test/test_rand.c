/*
 * --- START OF FILE test_rand.c ---
 * 這是一個用於嚴格測試 rand_t_c.h 模組的單元測試檔案。
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdbool.h>

// 包含我們要測試的目標頭文件
#include "rand_t_c.h"

// =====================================================================================
// --- 測試配置 ---
// =====================================================================================

// 用於統計測試的樣本數量，數量越大，統計結果越可靠。
#define NUM_SAMPLES 1000000

// 用於比較浮點數的容忍誤差
#define TOLERANCE 1e-3

// 用於卡方檢定的區間數量
#define NUM_BINS 20

// 簡單的斷言宏，用於在測試失敗時提供詳細信息
#define ASSERT(condition, message)                                   \
    do                                                               \
    {                                                                \
        if (!(condition))                                            \
        {                                                            \
            fprintf(stderr, "Assertion failed in %s, line %d: %s\n", \
                    __FILE__, __LINE__, message);                    \
            exit(EXIT_FAILURE);                                      \
        }                                                            \
    } while (0)

// =====================================================================================
// --- 測試函式 ---
// =====================================================================================

/**
 * @brief 測試 PRNG 的可重複性。
 * @details 使用相同的種子初始化兩次，應產生完全相同的隨機數序列。
 */
void test_repeatability()
{
    printf("\n--- Test 1: Repeatability Check ---\n");

    const long seed = 12345L;
    double seq1_uniform[10], seq2_uniform[10];
    double seq1_gaussian[10], seq2_gaussian[10];

    // 第一次生成序列
    _srand_custom_internal(seed);
    for (int i = 0; i < 10; ++i)
    {
        seq1_uniform[i] = uniform_rand();
        seq1_gaussian[i] = gaussian();
    }

    // 使用相同的種子再次初始化
    _srand_custom_internal(seed);
    for (int i = 0; i < 10; ++i)
    {
        seq2_uniform[i] = uniform_rand();
        seq2_gaussian[i] = gaussian();
    }

    // 比較兩個序列
    for (int i = 0; i < 10; ++i)
    {
        ASSERT(seq1_uniform[i] == seq2_uniform[i], "Uniform sequences do not match!");
        ASSERT(seq1_gaussian[i] == seq2_gaussian[i], "Gaussian sequences do not match!");
    }

    printf("[SUCCESS] Repeatability test passed. Same seed produces identical sequences.\n");
}

/**
 * @brief 測試 PRNG 的獨特性。
 * @details 使用不同的種子初始化，應產生不同的隨機數序列。
 */
void test_uniqueness()
{
    printf("\n--- Test 2: Uniqueness Check ---\n");

    const long seed1 = 54321L;
    const long seed2 = 98765L;
    double val1, val2;

    _srand_custom_internal(seed1);
    val1 = uniform_rand();

    _srand_custom_internal(seed2);
    val2 = uniform_rand();

    ASSERT(val1 != val2, "Different seeds produced the same uniform value (highly improbable)!");

    _srand_custom_internal(seed1);
    val1 = gaussian();

    _srand_custom_internal(seed2);
    val2 = gaussian();

    ASSERT(val1 != val2, "Different seeds produced the same gaussian value (highly improbable)!");

    printf("[SUCCESS] Uniqueness test passed. Different seeds produce different sequences.\n");
}

/**
 * @brief 測試 uniform_rand() 的統計特性。
 */
void test_uniform_distribution()
{
    printf("\n--- Test 3: Uniform Distribution Statistical Validation ---\n");
    printf("Generating %d samples for uniform_rand()...\n", NUM_SAMPLES);

    long bins[NUM_BINS] = {0};
    double sum = 0.0;
    double sum_sq = 0.0;

    rand_init("uniform_test_seed"); // 使用固定種子確保測試本身可重複

    for (int i = 0; i < NUM_SAMPLES; ++i)
    {
        double val = uniform_rand();

        // 1. 範圍檢查
        ASSERT(val >= 0.0 && val < 1.0, "uniform_rand() out of range [0.0, 1.0)!");

        // 2. 累加統計量
        sum += val;
        sum_sq += val * val;

        // 3. 卡方檢定分箱
        int bin_index = (int)(val * NUM_BINS);
        if (bin_index >= 0 && bin_index < NUM_BINS)
        {
            bins[bin_index]++;
        }
    }

    // --- 統計結果分析 ---
    // 檢查平均值
    double mean = sum / NUM_SAMPLES;
    double expected_mean = 0.5;
    printf("  - Mean:               %.6f (Expected: %.6f)\n", mean, expected_mean);
    ASSERT(fabs(mean - expected_mean) < TOLERANCE, "Mean is outside tolerance!");

    // 檢查變異數
    double variance = (sum_sq / NUM_SAMPLES) - (mean * mean);
    double expected_variance = 1.0 / 12.0;
    printf("  - Variance:           %.6f (Expected: %.6f)\n", variance, expected_variance);
    ASSERT(fabs(variance - expected_variance) < TOLERANCE, "Variance is outside tolerance!");

    // 計算卡方統計量
    double chi_squared = 0.0;
    double expected_bin_count = (double)NUM_SAMPLES / NUM_BINS;
    for (int i = 0; i < NUM_BINS; ++i)
    {
        chi_squared += pow(bins[i] - expected_bin_count, 2) / expected_bin_count;
    }

    // 卡方檢定的臨界值 (自由度=NUM_BINS-1=19, 顯著性水平 p=0.05 時，臨界值為 30.144)
    // 如果計算出的卡方值小於臨界值，則我們不能拒絕「數據是均勻分布」的原假設。
    double critical_value = 30.144;
    printf("  - Chi-Squared Stat:   %.2f (Critical Value for p=0.05 with %d bins: %.3f)\n", chi_squared, NUM_BINS, critical_value);
    ASSERT(chi_squared < critical_value, "Chi-Squared test failed!");

    printf("[SUCCESS] Uniform distribution tests passed.\n");
}

/**
 * @brief 測試 gaussian() 的統計特性。
 */
void test_gaussian_distribution()
{
    printf("\n--- Test 4: Gaussian Distribution Statistical Validation ---\n");
    printf("Generating %d samples for gaussian()...\n", NUM_SAMPLES);

    double sum = 0.0;
    double sum_sq = 0.0;

    rand_init("gaussian_test_seed"); // 使用固定種子確保測試本身可重複

    for (int i = 0; i < NUM_SAMPLES; ++i)
    {
        double val = gaussian();
        sum += val;
        sum_sq += val * val;
    }

    // 檢查平均值
    double mean = sum / NUM_SAMPLES;
    double expected_mean = 0.0;
    printf("  - Mean:               %.6f (Expected: %.6f)\n", mean, expected_mean);
    ASSERT(fabs(mean - expected_mean) < TOLERANCE, "Mean is outside tolerance!");

    // 檢查變異數與標準差
    double variance = (sum_sq / NUM_SAMPLES) - (mean * mean);
    double std_dev = sqrt(variance);
    double expected_std_dev = 1.0;
    printf("  - Standard Deviation: %.6f (Expected: %.6f)\n", std_dev, expected_std_dev);
    ASSERT(fabs(std_dev - expected_std_dev) < TOLERANCE, "Standard Deviation is outside tolerance!");

    printf("[SUCCESS] Gaussian distribution tests passed.\n");
}

// =====================================================================================
// --- 主函式 ---
// =====================================================================================

int main()
{
    printf("====================================================\n");
    printf("===  Starting Test Suite for rand_t_c.h          ===\n");
    printf("====================================================\n");

    // 執行所有測試
    test_repeatability();
    test_uniqueness();
    test_uniform_distribution();
    test_gaussian_distribution();

    printf("\n====================================================\n");
    printf("===  All tests passed successfully!              ===\n");
    printf("====================================================\n");

    return 0;
}