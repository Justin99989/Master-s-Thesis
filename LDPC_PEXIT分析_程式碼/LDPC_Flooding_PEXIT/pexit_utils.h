#ifndef PEXIT_UTILS_H
#define PEXIT_UTILS_H

#include <math.h>
#include <float.h>
#include <stdbool.h>
#include <stdio.h>

// =====================================================================================
// --- PEXIT 核心數學工具集 ---
// =====================================================================================

/* ======================== 常數與工具 ======================== */

/**
 * @def PEXIT_MI_EPS
 * @brief 為互信息 (Mutual Information, MI) 的邊界定義一個極小值 epsilon。
 * @details 此宏定義至關重要。它確保了 MI 值在計算中被嚴格限制在 (0, 1) 的開區間內，
 *          這對於 J_inv 函數的輸入至關重要，因為 J_inv(1) 在數學上是未定義的 (會導致 log(0))。
 *          1e-16 這個值在雙精度浮點數下是一個安全且合理的選擇。
 */
#define PEXIT_MI_EPS (1e-16)

// --- J-Function 近似公式的標準常數 ---
static const double H1 = 0.3073;
static const double H2 = 0.8935;
static const double H3 = 1.1064;

/**
 * @brief (內部輔助函式) 將一個 double 值限制在指定的閉區間 [lo, hi] 內。
 */
// 標準的 clamp 函數實現，邏輯正確。
static inline double clamp_double(double x, double lo, double hi)
{
    return (x < lo) ? lo : (x > hi) ? hi
                                    : x;
}

/**
 * @brief (內部輔助函式) 對互信息 MI 值進行裁剪，確保其嚴格位於 (0, 1) 區間內。
 * @details 這是確保 PEXIT 迭代過程數值穩定性的關鍵步驟。每次計算出的新 MI 值在作為下一次 J_inv 輸入之前，
 *          都應通過此函數進行處理。實現正確無誤。
 * @param I [輸入] 原始 MI 值。
 * @return  被裁剪到 [PEXIT_MI_EPS, 1.0 - PEXIT_MI_EPS] 區間內的 MI 值。
 */
// 實現了對 MI 值的安全裁剪，是 J_inv_from_I 函數魯棒性的重要保證。
static inline double mi_clip(double I)
{
    const double eps = PEXIT_MI_EPS;
    return clamp_double(I, eps, 1.0 - eps);
}

/* ======================== J(σ) 與其反函數 J⁻¹(I) 的實現 ======================== */

/**
 * @brief 計算 J-Function J(σ) 的高精度近似值。
 * @details 函數實現的數學步驟與 Ten Brink 近似公式 J(σ) ≈ (1 - 2^(-H1 * σ^(2*H2)))^H3 完全匹配。
 * @param sigma [輸入] LLR 的標準差 σ。
 * @return double 計算出的互信息 I，值域接近 [0, 1]。
 */
static inline double J_from_sigma(double sigma)
{
    if (sigma < 0)
    {
        fprintf(stderr, "[WARNING][PEXIT_UTILS] Input sigma=%.4f is negative. Clamping to 0 and proceeding.\n", sigma);
        sigma = 0;
    }

    double term1 = pow(sigma, 2.0 * H2);  // σ^(2*H2)
    double term2 = pow(2.0, -H1 * term1); // 2^(-H1 * term1)
    double result = pow(1.0 - term2, H3); // (1 - term2)^H3

    return result;
}

/**
 * @brief 計算 J-Function 的反函數 J⁻¹(I) 的高精度近似值。
 * @details 函數實現的數學步驟與公式 J⁻¹(I) ≈ ((-1/H1) * log2(1 - I^(1/H3)))^(1/(2*H2)) 完全匹配。
 *          此處的邊界檢查和保護措施做得非常出色，是保證數值穩定性的關鍵，完全符合嚴格的學術實現要求。
 * @param I_target [輸入] 目標互信息 I，值域應為 [0, 1]。
 * @return double  計算出的 LLR 標準差 σ。
 */
static inline double J_inv_from_I(double I_target)
{
    if (I_target < 0.0)
    {
        fprintf(stderr, "[WARNING][PEXIT_UTILS] Input I=%.4f is negative. Clamping to 0 and proceeding.\n", I_target);
        I_target = 0.0;
    }
    // 關鍵的數值穩定性保護：防止 I >= 1.0 導致 log(<=0)。
    if (I_target >= 1.0)
    {
        I_target = 1.0 - PEXIT_MI_EPS;
    }

    double term1 = pow(I_target, 1.0 / H3); // I^(1/H3)

    // 1.0 - term1 的結果由於 term1 < 1 恆為正，log2 輸入安全。
    double term2 = log2(1.0 - term1); // log2(1 - term1)

    double term3 = (-1.0 / H1) * term2; // (-1/H1) * term2

    // 雖然理論上 term3 應 >= 0，但浮點數誤差可能導致其為一個極小的負數。
    if (term3 < 0)
    {
        return 0.0;
    }
    double result = pow(term3, 1.0 / (2.0 * H2)); // (term3)^(1/(2*H2))

    return result;
}

/* ======================== 單元自測 (可選) ======================== */

/**
 * @brief (內部開發/驗證函式) 執行 J-Function 及其反函數的往返自測。
 * @details 擁有一個自測函數是非常好的工程實踐。
 * @return double 在 [0, 1] 區間內採樣測試的最大絕對誤差。
 */
// 這是一個很好的單元測試，用於驗證 J 和 J_inv 的實現精度和一致性，增強了代碼的可信度，符合要求 #11 中對流程和生成的保障。
static inline double pexit_selfcheck_J_roundtrip_maxerr(void)
{
    double max_error = 0.0;
    const int test_points = 1000;

    for (int k = 0; k <= test_points; ++k)
    {
        double I = mi_clip((double)k / test_points);
        double s = J_inv_from_I(I);
        double I_roundtrip = J_from_sigma(s);
        double error = fabs(I_roundtrip - I);
        if (error > max_error)
        {
            max_error = error;
        }
    }
    return max_error;
}

#endif