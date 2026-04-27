#ifndef PEXIT_UTILS_H
#define PEXIT_UTILS_H

#include <math.h>
#include <float.h>
#include <stdbool.h>
#include <stdio.h> // 包含 printf

// =====================================================================================
// --- PEXIT 核心數學工具集 ---
// 本檔案提供了 PEXIT 分析所需的底層數學函數，特別是 J-Function 及其反函數的高精度近似實現。
// =====================================================================================

/* ======================== 常數與工具 ======================== */

// 為互信息 (Mutual Information, MI) 的邊界定義一個極小值 epsilon。
// 在迭代計算中，MI 值應嚴格位於 (0, 1) 區間內，使用此微量可避免因浮點數誤差導致的 log(0) 或 J_inv(1) 等無效數學運算。
#define PEXIT_MI_EPS (1e-16)

// --- J-Function 近似公式的標準常數 ---
// J(σ) 函數沒有閉式解，這裡採用的是業界廣泛使用的高精度解析近似公式：
// J(σ) ≈ (1 - 2^(-H1 * σ^(2*H2)))^H3
// 這個近似公式在提供極高精度的同時，計算效率遠高於數值積分。
static const double H1 = 0.3073;
static const double H2 = 0.8935;
static const double H3 = 1.1064;

/**
 * @brief (內部輔助函式) 將一個 double 值限制在指定的閉區間 [lo, hi] 內。
 * @param x  [輸入] 原始 double 值。
 * @param lo [輸入] 區間下限。
 * @param hi [輸入] 區間上限。
 * @return   限制後的 double 值。
 */
static inline double clamp_double(double x, double lo, double hi)
{
    return (x < lo) ? lo : (x > hi) ? hi
                                    : x;
}

/**
 * @brief (內部輔助函式) 對互信息 MI 值進行裁剪，確保其嚴格位於 (0, 1) 區間內。
 * @details 這是確保 PEXIT 迭代過程數值穩定性的關鍵步驟，可防止後續 J_inv 函數的輸入超出定義域。
 * @param I [輸入] 原始 MI 值。
 * @return  被裁剪到 [PEXIT_MI_EPS, 1.0 - PEXIT_MI_EPS] 區間內的 MI 值。
 */
static inline double mi_clip(double I)
{
    const double eps = PEXIT_MI_EPS;
    return clamp_double(I, eps, 1.0 - eps);
}

/* ======================== J(σ) 與其反函數 J⁻¹(I) 的實現 ======================== */

/**
 * @brief 計算 J-Function J(σ) 的高精度近似值。
 * @details J(σ) 將一個均值為 ±σ²/2、方差為 σ² 的高斯分佈 LLR 的互信息計算出來。
 *          此處採用了高效的解析近似公式。
 * @param sigma [輸入] LLR 的標準差 σ。
 * @return double 計算出的互信息 I，值域接近 [0, 1]。
 */
static inline double J_from_sigma(double sigma)
{
    // 增加輸入檢查以保證數值穩定性，σ 理論上不應為負。
    if (sigma < 0)
    {
        fprintf(stderr, "[WARNING][PEXIT_UTILS] Input sigma=%.4f is negative. Clamping to 0.\n", sigma);
        sigma = 0;
    }

    // 步驟 1: 計算 σ^(2*H2)
    double term1 = pow(sigma, 2.0 * H2);
    // 步驟 2: 計算 2^(-H1 * term1)
    double term2 = pow(2.0, -H1 * term1);
    // 步驟 3: 計算 (1 - term2)^H3
    double result = pow(1.0 - term2, H3);

    return result;
}

/**
 * @brief 計算 J-Function 的反函數 J⁻¹(I) 的高精度近似值。
 * @details 給定互信息 I，反向求解對應的高斯 LLR 標準差 σ。
 *          此函數是 J_from_sigma 公式的直接數學逆運算。
 * @param I_target [輸入] 目標互信息 I，值域應為 [0, 1]。
 * @return double  計算出的 LLR 標準差 σ。
 */
static inline double J_inv_from_I(double I_target)
{
    // 邊界檢查：確保輸入在定義域內，防止 log(0) 或對負數開方等數學錯誤。
    if (I_target < 0.0)
    {
        fprintf(stderr, "[WARNING][PEXIT_UTILS] Input I=%.4f is negative. Clamping to 0.\n", I_target);
        I_target = 0.0;
    }
    // 為避免 log2(0) 導致的 -inf，將接近 1 的輸入稍微拉回。這是數值穩定性的關鍵。
    if (I_target >= 1.0)
    {
        I_target = 1.0 - 1e-15;
    }

    // 以下是 J(σ) 近似公式的逆運算步驟：
    // 步驟 1: 計算 I^(1/H3)
    double term1 = pow(I_target, 1.0 / H3);
    // 步驟 2: 計算 log2(1 - term1)
    // log2(x) = log(x) / log(2)
    double term2 = log2(1.0 - term1);
    // 步驟 3: 計算 (-1/H1) * term2
    double term3 = (-1.0 / H1) * term2;
    // 步驟 4: 計算 (term3)^(1/(2*H2))
    // 增加保護，防止因極端輸入導致的浮點數誤差使 term3 為負
    if (term3 < 0)
        return 0.0;
    double result = pow(term3, 1.0 / (2.0 * H2));

    return result;
}

/* ======================== 單元自測 (可選) ======================== */

/**
 * @brief (內部開發/驗證函式) 執行 J-Function 及其反函數的往返自測。
 * @details 計算 J(J⁻¹(I)) 並與原始的 I 比較，返回最大誤差。
 *          可用於驗證 J-Function 實現的精度和互逆性。
 * @return double 在 [0, 1] 區間內採樣測試的最大絕對誤差。
 */
static inline double pexit_selfcheck_J_roundtrip_maxerr(void)
{
    double max_error = 0.0;
    const int test_points = 40;
    // 在 (0, 1) 區間內均勻取樣
    for (int k = 0; k <= test_points; ++k)
    {
        double I = mi_clip((double)k / test_points); // 使用 mi_clip 確保輸入在有效範圍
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