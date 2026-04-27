#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#include <math.h>
#include <assert.h>

// 包含所有必要的專案頭文件
#include "header.h"

// 用於 qsort 的比較函數，確保結果按碼率從小到大排序，畫線才會平滑連續
int compare_pexit_results(const void *a, const void *b)
{
    PEXIT_Result *r1 = (PEXIT_Result *)a;
    PEXIT_Result *r2 = (PEXIT_Result *)b;
    if (r1->code_rate < r2->code_rate)
        return -1;
    if (r1->code_rate > r2->code_rate)
        return 1;
    return 0;
}

// =====================================================================================
// --- P-EXIT 碼率掃描主函式 (Main Function) ---
// 目的: 自動遍歷標準碼率與自定義的特殊高碼率(256QAM UEP)，尋找閾值並繪製性能曲線。
// =====================================================================================
int main()
{
    // --- 參數設定 ---
    const int BG_TO_ANALYZE = 1; // 分析 BG1
    const int ILS_FOR_GRAPH = 0; // 提升集索引 (0-7)

    clock_t start_time = clock();
    printf("=================================================================\n");
    printf("--- 5G NR LDPC P-EXIT Analysis (256QAM) vs. Code Rate Sweep ---\n");
    printf("=================================================================\n\n");

    // --- 步驟 1: 初始化與預計算 ---
    printf("[PREPARATION] Initializing 256QAM utilities and Shannon Limit...\n");

    // 載入 MATLAB 計算好的 256QAM MI 查表 CSV 檔
    if (!load_qam256_mi_table("MI_3GPP_256QAM_4Unique_EbN0.csv"))
    {
        fprintf(stderr, "[FATAL] Failed to load QAM256 MI table. Exiting...\n");
        return -1;
    }

    // 生成香農極限曲線數據 (作為繪圖背景)
    generate_shannon_limit_data();
    printf("\n");

    // --- 準備拓撲參數 ---
    int n_bg_total = (BG_TO_ANALYZE == 1) ? BG1_COLS : BG2_COLS; // 68
    int m_bg_total = (BG_TO_ANALYZE == 1) ? BG1_ROWS : BG2_ROWS; // 46
    int kb = (BG_TO_ANALYZE == 1) ? 22 : 10;
    int punctured_cols = 2; // Col 0, 1 固定打孔

    // 預估最大測試點數量 (標準行數掃描 + 3個特殊高碼率點)
    int max_points = (m_bg_total - 4 + 1) + 5;
    PEXIT_Result *results_array = (PEXIT_Result *)malloc((size_t)max_points * sizeof(PEXIT_Result));
    double *scales = (double *)malloc(n_bg_total * sizeof(double));
    if (!results_array || !scales)
    {
        fprintf(stderr, "[ERROR] Memory allocation failed.\n");
        return 1;
    }
    int num_successful_results = 0;

    // =========================================================================
    // 步驟 2: 執行特殊高碼率分析 (針對 BG1 Core Graph 的細部 Rate Matching)
    // 核心概念：
    // K = 22。基礎資訊列 (Col 2~21) 共 20 列。
    // 核心校驗列 (Col 22~25) 共 4 列。
    // 若完全傳輸 (Col 2~25)，N_eff = 24，R = 22/24 = 11/12
    // =========================================================================

    printf("-----------------------------------------------------------------\n");
    printf(">>> Phase 1: Special High Code Rates (Puncturing Core Parity) <<<\n");
    printf("-----------------------------------------------------------------\n");

    int m_bg_active_special = 4; // 高碼率只使用前 4 行校驗矩陣

    // --- Case A: Rate 11/12 (22/24) ---
    {
        printf("\n[PEXIT_SCAN] Special Case A: Rate 11/12 (R ~ 0.9166), All Core Parity Transmitted\n");
        for (int j = 0; j < n_bg_total; ++j)
        {
            if (j < 2)
                scales[j] = 0.0; // 打孔資訊
            else if (j <= 25)
                scales[j] = 1.0; // 傳輸 Col 2 ~ 25 (共 24 列)
            else
                scales[j] = 0.0; // 不傳輸擴展校驗
        }
        double rate_A = (double)kb / 24.0;
        PEXIT_Result res = find_single_pexit_threshold(BG_TO_ANALYZE, ILS_FOR_GRAPH, rate_A, m_bg_active_special, scales);
        if (res.code_rate > 0)
            results_array[num_successful_results++] = res;
    }

    // --- Case B: Rate ~0.9258 (Partial Puncturing on Col 25) ---
    {
        printf("\n[PEXIT_SCAN] Special Case B: High Rate (R ~ 0.9258), Partial Col 25 (Scale 0.763)\n");
        for (int j = 0; j < n_bg_total; ++j)
        {
            if (j < 2)
                scales[j] = 0.0;
            else if (j <= 24)
                scales[j] = 1.0; // 傳輸 Col 2 ~ 24 (共 23 列)
            else if (j == 25)
                scales[j] = 0.763; // 部分傳輸 Col 25
            else
                scales[j] = 0.0;
        }
        double n_eff_B = 23.0 + 0.763;
        double rate_B = (double)kb / n_eff_B;
        PEXIT_Result res = find_single_pexit_threshold(BG_TO_ANALYZE, ILS_FOR_GRAPH, rate_B, m_bg_active_special, scales);
        if (res.code_rate > 0)
            results_array[num_successful_results++] = res;
    }

    // --- Case C: Rate 22/23 (Full Puncturing on Col 25) ---
    {
        printf("\n[PEXIT_SCAN] Special Case C: Rate 22/23 (R ~ 0.9565), Col 25 Fully Punctured\n");
        for (int j = 0; j < n_bg_total; ++j)
        {
            if (j < 2)
                scales[j] = 0.0;
            else if (j <= 24)
                scales[j] = 1.0; // 傳輸 Col 2 ~ 24 (共 23 列)
            else
                scales[j] = 0.0; // Col 25 完全打孔
        }
        double rate_C = (double)kb / 23.0;
        PEXIT_Result res = find_single_pexit_threshold(BG_TO_ANALYZE, ILS_FOR_GRAPH, rate_C, m_bg_active_special, scales);
        if (res.code_rate > 0)
            results_array[num_successful_results++] = res;
    }

    // =========================================================================
    // 步驟 3: 執行標準碼率掃描 (遍歷擴展的 m_bg_active)
    // 註：m=4 (11/12) 已經在 Case A 算過了，所以這裡從 m=5 開始。
    // =========================================================================
    printf("\n-----------------------------------------------------------------\n");
    printf(">>> Phase 2: Standard Rate Sweep (m_bg = 5 to %d) <<<\n", m_bg_total);
    printf("-----------------------------------------------------------------\n");

    for (int m_bg_active = 5; m_bg_active <= m_bg_total; ++m_bg_active)
    {
        // 隨著 m_bg_active 增加，我們激活更多擴展校驗列 (Extension Parity Columns)
        int current_n_eff_int = kb + m_bg_active - 2; // 總參與列數 - 2個固定打孔列

        for (int j = 0; j < n_bg_total; ++j)
        {
            if (j < 2)
                scales[j] = 0.0;
            else if (j < kb + m_bg_active)
                scales[j] = 1.0; // 傳輸到對應的校驗列
            else
                scales[j] = 0.0;
        }

        double current_code_rate = (double)kb / (double)current_n_eff_int;

        PEXIT_Result current_result = find_single_pexit_threshold(BG_TO_ANALYZE, ILS_FOR_GRAPH, current_code_rate, m_bg_active, scales);
        if (current_result.code_rate > 0)
        {
            results_array[num_successful_results++] = current_result;
        }
    }

    // =========================================================================
    // 步驟 4: 結果排序與繪製最終性能匯總圖
    // =========================================================================
    if (num_successful_results > 0)
    {
        // 排序：確保碼率由小到大排列，繪圖的連線才會平滑
        qsort(results_array, num_successful_results, sizeof(PEXIT_Result), compare_pexit_results);

        char sim_name[FILENAME_BUFFER_SIZE];
        snprintf(sim_name, sizeof(sim_name), "PEXIT_256QAM_BG%d_iLS%d", BG_TO_ANALYZE, ILS_FOR_GRAPH);

        printf("\n[PEXIT_SCAN] Scan complete. %d points successfully collected.\n", num_successful_results);
        printf("[PEXIT_SCAN] Generating summary plot (S/N vs Code Rate)...\n");

        plot_pexit_curve_vs_shannon(sim_name, results_array, num_successful_results);
    }
    else
    {
        printf("[WARNING] No PEXIT thresholds were successfully found. No curve will be plotted.\n");
    }

    // --- 步驟 5: 清理與總結 ---
    free(results_array);
    free(scales);
    free_qam256_mi_table(); // 釋放 256QAM 查表記憶體

    printf("\n=================================================================\n");
    printf("P-EXIT 256QAM Full Rate Scan Finished.\n");
    printf("Total execution time: %.2f seconds\n", (double)(clock() - start_time) / CLOCKS_PER_SEC);
    printf("=================================================================\n");

    return 0;
}