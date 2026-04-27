#ifndef PEXIT_SEARCH_H
#define PEXIT_SEARCH_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "header.h"
#include "pexit_analysis.h"

// =====================================================================================
// --- 核心閾值搜索函式 ---
// =====================================================================================

/**
 * @brief 尋找給定基圖拓撲在特定配置下的 Layered PEXIT 收斂閾值。
 * @details 採用穩健的 "包圍 (Bracketing) + 二分搜索 (Bisection)" 策略。
 *          首先通過線性步進找到一個包含閾值的粗略區間 [fail_snr, pass_snr]，
 *          然後在該區間內進行二分搜索，直到達到預設精度。
 *
 * @param code_rate          [輸入] 要分析的碼率 R。
 * @param m_bg_active        [輸入] 為達到該碼率所需激活的校驗行數。
 * @param H_BG_topo          [輸入] 指向一個已加載的基圖拓撲 (0/1/多邊權重矩陣)。
 * @param m_bg_total         [輸入] H_BG_topo 的總行數。
 * @param n_bg_total         [輸入] H_BG_topo 的總列數。
 * @param punctured_cols_list[輸入] 一個陣列，包含所有被固定打孔的列的索引。
 * @param num_punctured_cols [輸入] punctured_cols_list 陣列的大小。
 * @param num_layers         [輸入] 用於 Layered PEXIT 的分層數。
 * @return PEXIT_Result      包含閾值結果的結構體。若搜索失敗，返回的結構體中 code_rate 為 -1.0。
 */
static inline PEXIT_Result find_single_pexit_threshold(double code_rate, int m_bg_active,
                                                       const int *const *H_BG_topo,
                                                       int m_bg_total, int n_bg_total,
                                                       const int *punctured_cols_list, int num_punctured_cols)
{
    // --- 0. 初始化與參數檢查 ---
    printf("\n--- [PEXIT_SEARCH] Starting Layered PEXIT threshold search for R=%.4f (m_active=%d, layers=%d)...\n", code_rate, m_bg_active);
    PEXIT_Result result = {-1.0, 0.0, 0.0, 0.0}; // 初始化為錯誤狀態

    if (!H_BG_topo)
    {
        fprintf(stderr, "[ERROR][PEXIT_SEARCH] H_BG_topo cannot be NULL.\n");
        return result;
    }

    // --- 1. 閾值搜索參數定義 ---
    // PEXIT_MAX_ITER: PEXIT分析的最大迭代次數。此值不需要很高，因為PEXIT主要用於判斷收斂趨勢。
    const int PEXIT_MAX_ITER = 10;
    const double PRECISION_DB = 0.0001;
    const double BRACKET_LIMIT_LOW_DB = -30.0, BRACKET_LIMIT_HIGH_DB = 30.0, BRACKET_STEP_DB = 1.0;

    // --- 2. 包圍階段 (Bracketing Phase) ---
    printf("[PEXIT_SEARCH]   Step 1: Bracketing SNR threshold within [%.1f, %.1f] dB...\n", BRACKET_LIMIT_LOW_DB, BRACKET_LIMIT_HIGH_DB);

    double SN_db_low = BRACKET_LIMIT_LOW_DB;
    double SN_db_high = BRACKET_LIMIT_HIGH_DB;
    bool high_found = false;
    bool low_found = false;

    // 從 0dB 向上搜索第一個收斂點 (pass point)
    for (double current_sn_db = 0.0; current_sn_db <= BRACKET_LIMIT_HIGH_DB; current_sn_db += BRACKET_STEP_DB)
    {
        double current_ebn0_db = current_sn_db - 10.0 * log10(2.0 * code_rate);

        if (run_layered_pexit_analysis(current_ebn0_db, code_rate, H_BG_topo, m_bg_total, n_bg_total, m_bg_active, punctured_cols_list, num_punctured_cols, PEXIT_MAX_ITER, NULL))
        {
            SN_db_high = current_sn_db;
            high_found = true;
            break;
        }
    }

    // 從 0dB 向下搜索第一個不收斂點 (fail point)
    for (double current_sn_db = 0.0 - BRACKET_STEP_DB; current_sn_db >= BRACKET_LIMIT_LOW_DB; current_sn_db -= BRACKET_STEP_DB)
    {
        double current_ebn0_db = current_sn_db - 10.0 * log10(2.0 * code_rate);

        if (!run_layered_pexit_analysis(current_ebn0_db, code_rate, H_BG_topo, m_bg_total, n_bg_total, m_bg_active, punctured_cols_list, num_punctured_cols, PEXIT_MAX_ITER, NULL))
        {
            SN_db_low = current_sn_db;
            low_found = true;
            break;
        }
    }

    if (!low_found || !high_found)
    {
        fprintf(stderr, "[ERROR][PEXIT_SEARCH] Could not bracket the threshold for R=%.4f. The curve might be entirely above or below the search range.\n", code_rate);
        return result;
    }
    printf("[PEXIT_SEARCH]   > Bracketed range found: [%.2f dB (fail), %.2f dB (pass)]\n", SN_db_low, SN_db_high);

    // --- 3. 二分搜索階段 (Bisection Phase) ---
    int search_steps = 0;
    while ((SN_db_high - SN_db_low) > PRECISION_DB)
    {
        double mid_SN_db = SN_db_low + (SN_db_high - SN_db_low) / 2.0;
        search_steps++;

        double mid_EbN0_db = mid_SN_db - 10.0 * log10(2.0 * code_rate);

        if (run_layered_pexit_analysis(mid_EbN0_db, code_rate, H_BG_topo, m_bg_total, n_bg_total, m_bg_active, punctured_cols_list, num_punctured_cols, PEXIT_MAX_ITER, NULL))
        {
            SN_db_high = mid_SN_db; // 收斂成功，閾值在更低的地方，縮小上界
        }
        else
        {
            SN_db_low = mid_SN_db; // 收斂失敗，閾值在更高的地方，提高下界
        }
    }

    // --- 4. 結果整理與返回 ---
    result.code_rate = code_rate;
    result.threshold_sn_db = SN_db_high;
    result.threshold_ebn0_db = SN_db_high - 10.0 * log10(2.0 * code_rate);
    result.threshold_esn0_db = result.threshold_ebn0_db + 10.0 * log10(code_rate);

    printf("[PEXIT_SEARCH]   > Threshold search complete in %d bisection steps.\n", search_steps);
    printf("[PEXIT_SEARCH]   >>> Result for R=%.4f: Eb/N0 threshold = %.4f dB <<<\n", code_rate, result.threshold_ebn0_db);

    return result;
}

#endif 