#ifndef PEXIT_SEARCH_H
#define PEXIT_SEARCH_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "header.h"
#include "pexit_analysis.h"

// =====================================================================================
// --- PEXIT 結果數據結構 ---
// =====================================================================================



// =====================================================================================
// --- 核心閾值搜索函式 ---
// =====================================================================================

/**
 * @brief 尋找單個碼率點的 PEXIT 收斂閾值。
 * @details 此函數實現了 "包圍 (Bracketing) + 二分搜索 (Bisection)" 的高效數值方法，
 *          以高精度定位能夠使解碼器成功收斂的最小 S/N 值。
 * @param bg_choice   [輸入] 基圖選擇 (1 或 2)。
 * @param iLS         [輸入] 提升集索引 (0-7)。
 * @param code_rate   [輸入] 要分析的碼率 R。
 * @param m_bg_to_use [輸入] 為達到該碼率所需激活的校驗行數。
 * @return PEXIT_Result 包含閾值結果的結構體。若搜索失敗，返回的結構體中 code_rate 為 -1.0。
 */
static inline PEXIT_Result find_single_pexit_threshold(int bg_choice, int iLS, double code_rate, int m_bg_to_use)
{
    printf("\n--- [PEXIT_SEARCH] Analyzing BG=%d, iLS=%d, R=%.4f, M_bg_active=%d ---\n", bg_choice, iLS, code_rate, m_bg_to_use);

    PEXIT_Result result = {-1.0, 0, 0, 0}; // 初始化為錯誤狀態

    int m_bg_total, n_bg_total;
    int **H_BG = load_base_graph_matrix(bg_choice, iLS, &m_bg_total, &n_bg_total);
    if (!H_BG)
        return result;

    // --- 閾值搜索參數 ---
    const int PEXIT_MAX_ITER = 50;
    const double PRECISION_DB = 0.001;
    const double BRACKET_LIMIT_LOW_DB = -10.0, BRACKET_LIMIT_HIGH_DB = 10.0, BRACKET_STEP_DB = 1.0;

    printf("[PEXIT_SEARCH]   Bracketing S/N threshold within [%.1f, %.1f] dB...\n", BRACKET_LIMIT_LOW_DB, BRACKET_LIMIT_HIGH_DB);

    double SN_db_low = BRACKET_LIMIT_LOW_DB, SN_db_high = BRACKET_LIMIT_HIGH_DB;
    bool high_found = false, low_found = false;

    // --- 包圍階段 (Bracketing Phase) ---
    // 尋找一個收斂點(上界)和一個不收斂點(下界)
    for (double current_sn_db = 0.0; current_sn_db <= BRACKET_LIMIT_HIGH_DB; current_sn_db += BRACKET_STEP_DB)
    {
        double EsN0_linear = pow(10.0, current_sn_db / 10.0) / 2.0;
        double EbN0_linear = EsN0_linear / code_rate;
        double current_ebn0_db = 10.0 * log10(EbN0_linear);
        if (run_pexit_analysis(current_ebn0_db, code_rate, (const int *const *)H_BG, m_bg_total, n_bg_total, m_bg_to_use, PEXIT_MAX_ITER, NULL))
        {
            SN_db_high = current_sn_db;
            high_found = true;
            break;
        }
    }
    for (double current_sn_db = 0.0; current_sn_db >= BRACKET_LIMIT_LOW_DB; current_sn_db -= BRACKET_STEP_DB)
    {
        double EsN0_linear = pow(10.0, current_sn_db / 10.0) / 2.0;
        double EbN0_linear = EsN0_linear / code_rate;
        double current_ebn0_db = 10.0 * log10(EbN0_linear);
        if (!run_pexit_analysis(current_ebn0_db, code_rate, (const int *const *)H_BG, m_bg_total, n_bg_total, m_bg_to_use, PEXIT_MAX_ITER, NULL))
        {
            SN_db_low = current_sn_db;
            low_found = true;
            break;
        }
    }

    if (!low_found || !high_found)
    {
        fprintf(stderr, "[ERROR][PEXIT_SEARCH] Could not bracket the threshold for R=%.4f.\n", code_rate);
        free_base_graph_matrix(H_BG, m_bg_total);
        return result; // 返回錯誤狀態
    }
    printf("[PEXIT_SEARCH]   Bracketed range found: [%.2f dB (fail), %.2f dB (pass)]\n", SN_db_low, SN_db_high);

    // --- 二分搜索階段 (Bisection Phase) ---
    // 在已找到的區間內進行二分搜索，直到精度滿足要求
    int search_steps = 0;
    while ((SN_db_high - SN_db_low) > PRECISION_DB)
    {
        double mid_SN_db = SN_db_low + (SN_db_high - SN_db_low) / 2.0;
        search_steps++;

        // 將 S/N 轉換為 Eb/N0 以便傳遞給核心分析函數
        double EsN0_linear = pow(10.0, mid_SN_db / 10.0) / 2.0;
        double EbN0_linear = EsN0_linear / code_rate;
        double mid_EbN0_db = 10.0 * log10(EbN0_linear);

        if (run_pexit_analysis(mid_EbN0_db, code_rate, (const int *const *)H_BG, m_bg_total, n_bg_total, m_bg_to_use, PEXIT_MAX_ITER, NULL))
        {
            SN_db_high = mid_SN_db;
        }
        else
        {
            SN_db_low = mid_SN_db;
        }
    }

    // --- 結果整理與返回 ---
    result.code_rate = code_rate;
    result.threshold_sn_db = SN_db_high;
    result.threshold_esn0_db = result.threshold_sn_db - 10.0 * log10(2.0);
    result.threshold_ebn0_db = result.threshold_esn0_db - 10.0 * log10(code_rate);

    printf("[PEXIT_SEARCH]   Threshold search complete in %d steps.\n", search_steps);
    printf("[PEXIT_SEARCH]   >>> For R=%.4f, Estimated S/N Threshold is: %.4f dB <<<\n", code_rate, result.threshold_sn_db);

    free_base_graph_matrix(H_BG, m_bg_total);
    return result;
}

#endif 