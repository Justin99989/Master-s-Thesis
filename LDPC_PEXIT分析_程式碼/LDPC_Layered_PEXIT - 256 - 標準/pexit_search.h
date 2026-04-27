#ifndef PEXIT_SEARCH_H
#define PEXIT_SEARCH_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "header.h"

// =====================================================================================
// --- 內部輔助函式 ---
// =====================================================================================

/**
 * @brief 將搜索中的 Eb/N0(dB) 轉換並分配為每個變數節點的基礎 MI (I_ch_base)
 * @details 數學鏈路:
 *          1. 系統 Eb/N0 (Coded) -> 未編碼 Eb/N0 (Uncoded, 用於查表)
 *          2. 查表得 4 個 MI -> 面積加權分配給各 Column
 */
static inline void prepare_ich_base(double ebn0_coded_db, double code_rate, int n_bg_total, const double *scales_to_use,
                                    double *I_ch_base_out, double *qam256_mis_out, double *ebn0_uncoded_db_out)
{
    // 1. 將「編碼後」的 Eb/N0 轉換為「未編碼」的 Eb/N0，以對應 MATLAB CSV 檔案。
    // 理論公式: E_b,uncoded = E_b,coded * R
    // dB 域公式: E_b,uncoded(dB) = E_b,coded(dB) + 10*log10(R)
    double ebn0_uncoded_db = ebn0_coded_db + 10.0 * log10(code_rate);

    if (ebn0_uncoded_db_out)
        *ebn0_uncoded_db_out = ebn0_uncoded_db;
    // 2. 使用未編碼的 Eb/N0 查表獲取 4 個 256QAM 的 MI
    double mis[4];
    get_qam256_mis(ebn0_uncoded_db, mis);
    if (qam256_mis_out)
    {
        for (int i = 0; i < 4; i++)
            qam256_mis_out[i] = mis[i];
    }

    // 3. 呼叫連續區間重疊算法，將 4 個 MI 精確分配給所有的 Column
    MI_Allocation_Result alloc_res;
    allocate_mi_to_columns(&alloc_res, scales_to_use, n_bg_total, mis);

    // 4. 將結果寫入輸出陣列給 PEXIT 分析器使用
    for (int i = 0; i < n_bg_total; i++)
    {
        I_ch_base_out[i] = alloc_res.I_ch_base[i];
    }
}

// =====================================================================================
// --- 核心閾值搜索函式 ---
// =====================================================================================

/**
 * @brief 尋找單個碼率點的 256QAM PEXIT 收斂閾值。
 * @details 搜尋核心變量為 Eb/N0 (dB)。
 */
static inline PEXIT_Result find_single_pexit_threshold(int bg_choice, int iLS, double code_rate, int m_bg_to_use, const double *channel_scales_in)
{
    printf("\n--- [PEXIT_SEARCH] Analyzing BG=%d, iLS=%d, R=%.4f, M_bg_active=%d ---\n", bg_choice, iLS, code_rate, m_bg_to_use);

    PEXIT_Result result = {-1.0, 0, 0, 0};

    int m_bg_total, n_bg_total;
    int **H_BG = load_base_graph_matrix(bg_choice, iLS, &m_bg_total, &n_bg_total);
    if (!H_BG)
        return result;

    double *local_scales = NULL;
    const double *scales_to_use = channel_scales_in;

    if (!scales_to_use)
    {
        printf("[PEXIT_SEARCH]   No custom channel scales provided. Using default (Cols 0-1 punctured, others active).\n");
        local_scales = (double *)malloc(n_bg_total * sizeof(double));
        if (!local_scales)
        {
            fprintf(stderr, "[ERROR] Memory allocation for local scales failed.\n");
            free_base_graph_matrix(H_BG, m_bg_total);
            return result;
        }
        for (int j = 0; j < n_bg_total; ++j)
        {
            if (j < 2)
                local_scales[j] = 0.0;
            else
                local_scales[j] = 1.0;
        }
        scales_to_use = local_scales;
    }

    const int PEXIT_MAX_ITER = 5;
    const double PRECISION_DB = 0.0001;
    // [關鍵修改] 搜尋範圍改回 Eb/N0，並將上界提高到 40dB，以確保涵蓋高碼率的 256QAM 需求
    const double BRACKET_LIMIT_LOW_DB = -30.0, BRACKET_LIMIT_HIGH_DB = 30.0, BRACKET_STEP_DB = 1.0;

    printf("[PEXIT_SEARCH]   Bracketing Eb/N0 threshold within [%.1f, %.1f] dB...\n", BRACKET_LIMIT_LOW_DB, BRACKET_LIMIT_HIGH_DB);

    double EbN0_db_low = BRACKET_LIMIT_LOW_DB, EbN0_db_high = BRACKET_LIMIT_HIGH_DB;
    bool high_found = false, low_found = false;
    double I_ch_base_buffer[MAX_BG_COLS];

    // --- 包圍階段 (Bracketing Phase) ---
    // 尋找一個收斂點(上界)和一個不收斂點(下界)
    for (double current_ebn0_db = 0.0; current_ebn0_db <= BRACKET_LIMIT_HIGH_DB; current_ebn0_db += BRACKET_STEP_DB)
    {
        prepare_ich_base(current_ebn0_db, code_rate, n_bg_total, scales_to_use, I_ch_base_buffer, NULL, NULL);

        if (run_layered_pexit_analysis(I_ch_base_buffer, (const int *const *)H_BG, m_bg_total, n_bg_total, m_bg_to_use, scales_to_use, PEXIT_MAX_ITER, NULL))
        {
            EbN0_db_high = current_ebn0_db;
            high_found = true;
            break;
        }
    }
    for (double current_ebn0_db = 0.0; current_ebn0_db >= BRACKET_LIMIT_LOW_DB; current_ebn0_db -= BRACKET_STEP_DB)
    {
        prepare_ich_base(current_ebn0_db, code_rate, n_bg_total, scales_to_use, I_ch_base_buffer, NULL, NULL);

        if (!run_layered_pexit_analysis(I_ch_base_buffer, (const int *const *)H_BG, m_bg_total, n_bg_total, m_bg_to_use, scales_to_use, PEXIT_MAX_ITER, NULL))
        {
            EbN0_db_low = current_ebn0_db;
            low_found = true;
            break;
        }
    }

    if (!low_found || !high_found)
    {
        fprintf(stderr, "[ERROR][PEXIT_SEARCH] Could not bracket the threshold for R=%.4f.\n", code_rate);
        if (local_scales)
            free(local_scales);
        free_base_graph_matrix(H_BG, m_bg_total);
        return result;
    }
    printf("[PEXIT_SEARCH]   Bracketed range found: [%.2f dB (fail), %.2f dB (pass)]\n", EbN0_db_low, EbN0_db_high);

    // --- 二分搜索階段 (Bisection Phase) ---
    int search_steps = 0;
    while ((EbN0_db_high - EbN0_db_low) > PRECISION_DB)
    {
        double mid_EbN0_db = EbN0_db_low + (EbN0_db_high - EbN0_db_low) / 2.0;
        search_steps++;

        prepare_ich_base(mid_EbN0_db, code_rate, n_bg_total, scales_to_use, I_ch_base_buffer, NULL, NULL);

        if (run_layered_pexit_analysis(I_ch_base_buffer, (const int *const *)H_BG, m_bg_total, n_bg_total, m_bg_to_use, scales_to_use, PEXIT_MAX_ITER, NULL))
        {
            EbN0_db_high = mid_EbN0_db; // 收斂，閾值在更低或等於此處
        }
        else
        {
            EbN0_db_low = mid_EbN0_db; // 不收斂，閾值在更高處
        }
    }

    // --- 結果整理與返回 ---
    result.code_rate = code_rate;
    result.threshold_ebn0_db = EbN0_db_high;

    // [關鍵] 在搜尋結束後，將找到的 Eb/N0 轉換為 Es/N0 和 S/N 以供繪圖
    // 1. Es/N0 (dB) = Eb/N0 (dB) + 10*log10(R * m)，其中 256QAM 的 m=8
    result.threshold_esn0_db = result.threshold_ebn0_db + 10.0 * log10(code_rate * 8.0);

    // 2. S/N (linear) = 2 * Es/N0 (linear)
    double esn0_linear_final = pow(10.0, result.threshold_esn0_db / 10.0);
    double sn_linear_final = esn0_linear_final;
    result.threshold_sn_db = 10.0 * log10(sn_linear_final);

    printf("[PEXIT_SEARCH]   Threshold search complete in %d steps.\n", search_steps);
    printf("[PEXIT_SEARCH]   >>> For R=%.4f, Estimated Eb/N0 Threshold: %.4f dB <<<\n", code_rate, result.threshold_ebn0_db);
    printf("[PEXIT_SEARCH]   >>>             Converted S/N Threshold:   %.4f dB <<<\n", result.threshold_sn_db);

    // --- 列印最終閾值處的精美 MI 分配表 ---
    double final_mis[4];
    double final_ebn0_uncoded_db;
    MI_Allocation_Result final_alloc;

    // 重新呼叫一次以獲取查表數據供印表使用
    prepare_ich_base(result.threshold_ebn0_db, code_rate, n_bg_total, scales_to_use, I_ch_base_buffer, final_mis, &final_ebn0_uncoded_db);
    allocate_mi_to_columns(&final_alloc, scales_to_use, n_bg_total, final_mis);

    // 這裡多傳了一個 final_ebn0_uncoded_db 參數進去！
    //print_mi_allocation_map(scales_to_use, &final_alloc, n_bg_total, result.threshold_ebn0_db, final_ebn0_uncoded_db, final_mis);
    if (local_scales)
        free(local_scales);
    free_base_graph_matrix(H_BG, m_bg_total);
    return result;
}

#endif /* PEXIT_SEARCH_H */