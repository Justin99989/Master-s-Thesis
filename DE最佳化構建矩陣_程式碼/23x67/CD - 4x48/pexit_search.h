#ifndef PEXIT_SEARCH_H
#define PEXIT_SEARCH_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "header.h"
#include "pexit_analysis.h"
// 假設 qam256_mi_lookup.h 已經在主程式或 header.h 中被引入
// 如果編譯時找不到 get_qam256_mis，請在此處取消註解下一行
// #include "qam256_mi_lookup.h"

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
 * @details 搜尋核心變量為 Eb/N0 (dB)。針對 DE 動態矩陣優化設計，無 printf 輸出以保證並行效能。
 */
static inline PEXIT_Result find_single_pexit_threshold(double code_rate, int m_bg_active,
                                                       const int *const *H_BG_topo,
                                                       int m_bg_total, int n_bg_total,
                                                       const double *channel_scales)
{
    PEXIT_Result result = {-1.0, 0.0, 0.0, 0.0};

    // --- 0. 參數檢查 ---
    if (!H_BG_topo || !channel_scales)
    {
        return result;
    }

    // --- 1. 閾值搜索參數定義 ---
    const int PEXIT_MAX_ITER = 10; 
    const double PRECISION_DB = 0.0001;
    const double BRACKET_LIMIT_LOW_DB = -30.0;
    const double BRACKET_LIMIT_HIGH_DB = 30.0;
    const double BRACKET_STEP_DB = 1.0;

    double EbN0_db_low = BRACKET_LIMIT_LOW_DB;
    double EbN0_db_high = BRACKET_LIMIT_HIGH_DB;
    bool high_found = false, low_found = false;
    double I_ch_base_buffer[MAX_BG_COLS];

    // --- 2. 包圍階段 (Bracketing Phase) ---
    // 尋找一個收斂點(上界)
    for (double current_ebn0_db = 0.0; current_ebn0_db <= BRACKET_LIMIT_HIGH_DB; current_ebn0_db += BRACKET_STEP_DB)
    {
        prepare_ich_base(current_ebn0_db, code_rate, n_bg_total, channel_scales, I_ch_base_buffer, NULL, NULL);

        if (run_layered_pexit_analysis(I_ch_base_buffer, H_BG_topo, m_bg_total, n_bg_total, m_bg_active, channel_scales, PEXIT_MAX_ITER, NULL))
        {
            EbN0_db_high = current_ebn0_db;
            high_found = true;
            break;
        }
    }
    
    // 尋找一個不收斂點(下界)
    for (double current_ebn0_db = 0.0; current_ebn0_db >= BRACKET_LIMIT_LOW_DB; current_ebn0_db -= BRACKET_STEP_DB)
    {
        prepare_ich_base(current_ebn0_db, code_rate, n_bg_total, channel_scales, I_ch_base_buffer, NULL, NULL);

        if (!run_layered_pexit_analysis(I_ch_base_buffer, H_BG_topo, m_bg_total, n_bg_total, m_bg_active, channel_scales, PEXIT_MAX_ITER, NULL))
        {
            EbN0_db_low = current_ebn0_db;
            low_found = true;
            break;
        }
    }

    if (!low_found || !high_found)
    {
        // 無法包圍閾值，返回錯誤狀態
        return result;
    }

    // --- 3. 二分搜索階段 (Bisection Phase) ---
    while ((EbN0_db_high - EbN0_db_low) > PRECISION_DB)
    {
        double mid_EbN0_db = EbN0_db_low + (EbN0_db_high - EbN0_db_low) / 2.0;

        prepare_ich_base(mid_EbN0_db, code_rate, n_bg_total, channel_scales, I_ch_base_buffer, NULL, NULL);

        if (run_layered_pexit_analysis(I_ch_base_buffer, H_BG_topo, m_bg_total, n_bg_total, m_bg_active, channel_scales, PEXIT_MAX_ITER, NULL))
        {
            EbN0_db_high = mid_EbN0_db; // 收斂，閾值在更低或等於此處
        }
        else
        {
            EbN0_db_low = mid_EbN0_db; // 不收斂，閾值在更高處
        }
    }

    // --- 4. 結果整理與返回 ---
    result.code_rate = code_rate;
    result.threshold_ebn0_db = EbN0_db_high;

    // 將找到的 Eb/N0 轉換為 Es/N0 和 S/N (256QAM m=8)
    result.threshold_esn0_db = result.threshold_ebn0_db + 10.0 * log10(code_rate * 8.0);
    double esn0_linear_final = pow(10.0, result.threshold_esn0_db / 10.0);
    result.threshold_sn_db = 10.0 * log10(esn0_linear_final);

    return result;
}

#endif /* PEXIT_SEARCH_H */