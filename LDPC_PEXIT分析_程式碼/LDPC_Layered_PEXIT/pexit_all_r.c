#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#include <math.h>
#include <assert.h>

// 包含所有必要的專案頭文件
#include "header.h"
#include "shannon_limit.h"
#include "pexit_search.h" // 引入核心的閾值搜索模組

// =====================================================================================
// --- P-EXIT 碼率掃描主函式 (Main Function) ---
// 目的: 自動遍歷一系列碼率（包含自定義的特殊碼率），為每個碼率找到 PEXIT 解碼閾值，
//       並繪製最終的性能曲線與香農極限進行對比。
// =====================================================================================
int main()
{
    // --- 參數設定 ---
    const int BG_TO_ANALYZE = 1; // 要分析的基圖選擇 (1 或 2)。
    const int ILS_FOR_GRAPH = 5; // 基圖對應的提升集索引 (0-7)。

    clock_t start_time = clock();
    printf("--- 5G NR LDPC P-EXIT Analysis vs. Code Rate (Full Sweep) ---\n");

    // --- 步驟 1: 初始化與預計算 ---
    printf("[PREPARATION] Initializing utilities...\n");

    // (可選) 執行 J-Function 自檢以確保數學庫的正確性
    double max_roundtrip_error = pexit_selfcheck_J_roundtrip_maxerr();
    if (max_roundtrip_error > 1e-12)
    {
        printf("[WARNING] J-Function round-trip error (%.2e) is larger than expected.\n", max_roundtrip_error);
    }

    // 生成香農極限曲線的數據文件，作為後續繪圖的參考背景
    generate_shannon_limit_data();
    printf("\n");

    // --- 準備參數變數 ---
    int n_bg_total = (BG_TO_ANALYZE == 1) ? BG1_COLS : BG2_COLS;
    int m_bg_total = (BG_TO_ANALYZE == 1) ? BG1_ROWS : BG2_ROWS;
    int kb = (BG_TO_ANALYZE == 1) ? 22 : 10;
    int punctured_cols = 2; // 標準的前2列打孔

    // 預估最大可能的測試點數量：標準掃描點 + 特殊點
    int max_points = (m_bg_total - 4 + 1) + 10;

    // 為存儲結果動態分配記憶體
    PEXIT_Result *results_array = (PEXIT_Result *)malloc((size_t)max_points * sizeof(PEXIT_Result));
    if (!results_array)
    {
        fprintf(stderr, "[ERROR] Memory allocation failed for results array.\n");
        return 1;
    }
    int num_successful_results = 0;

    // =========================================================================
    // 步驟 2: 執行特殊高碼率分析
    // =========================================================================

    // --- Case Special A: Rate 22/23 (Col 25 Fully Punctured) ---
    // 這是您要求的 22/23 碼率案例 (Col 24 scales=0 意指不傳輸之後的列)
    {
        printf("[PEXIT_SCAN] Special Case B: Rate 22/23 (R ~ 0.9565)...\n");

        double *special_scales = (double *)malloc(n_bg_total * sizeof(double));
        if (special_scales)
        {
            // 設定規則:
            // Col 0, 1: 0.0
            // Col 2 ~ 24: 1.0 (共 23 列，對應 N_eff=23)
            // Col 25: 0.0 (完全不傳輸)
            // Col 26+: 0.0
            for (int j = 0; j < n_bg_total; ++j)
            {
                if (j < 2)
                    special_scales[j] = 0.0;
                else if (j <= 24)
                    special_scales[j] = 1.0;
                else
                    special_scales[j] = 0.0; // Col 25 及之後設為 0
            }

            // 計算碼率: N_eff = 23.0, R = 22/23
            double n_eff_special = 23.0;
            double rate_special = (double)kb / n_eff_special;
            int m_bg_active_special = 4;

            PEXIT_Result res = find_single_pexit_threshold(BG_TO_ANALYZE, ILS_FOR_GRAPH, rate_special, m_bg_active_special, special_scales);

            if (res.code_rate > 0)
            {
                results_array[num_successful_results++] = res;
            }
            free(special_scales);
        }
    }

    // --- Case Special B: Rate ~ 0.9258 (Col 25 Partial Puncturing) ---
    {
        printf("[PEXIT_SCAN] Special Case A: High Rate (R ~ 0.9258) using Mixture Model...\n");

        double *special_scales = (double *)malloc(n_bg_total * sizeof(double));
        if (special_scales)
        {
            // 設定規則:
            // Col 0, 1: 0.0 (固定打孔)
            // Col 2 ~ 24: 1.0 (完全傳輸, 共 23 列)
            // Col 25: 0.763 (部分傳輸)
            // Col 26+: 0.0 (不傳輸)
            for (int j = 0; j < n_bg_total; ++j)
            {
                if (j < 2)
                    special_scales[j] = 0.0;
                else if (j <= 24)
                    special_scales[j] = 1.0;
                else if (j == 25)
                    special_scales[j] = 0.763;
                else
                    special_scales[j] = 0.0;
            }

            // 計算碼率: N_eff = 23 + 0.763 = 23.763
            double n_eff_special = 23.0 + 0.763;
            double rate_special = (double)kb / n_eff_special;
            int m_bg_active_special = 4; // 使用核心圖

            PEXIT_Result res = find_single_pexit_threshold(BG_TO_ANALYZE, ILS_FOR_GRAPH, rate_special, m_bg_active_special, special_scales);

            if (res.code_rate > 0)
            {
                results_array[num_successful_results++] = res;
            }
            free(special_scales);
        }
    }

    // =========================================================================
    // 步驟 3: 執行標準碼率掃描 (遍歷 m_bg_active)
    // 從最高標準碼率 (m=4, R=22/24) 到最低碼率 (m=max)
    // =========================================================================
    printf("\n[PEXIT_SCAN] Starting Standard Rate Sweep (m_bg = 4 to %d)...\n", m_bg_total);

    for (int m_bg_active = 4; m_bg_active <= m_bg_total; ++m_bg_active)
    {
        // 標準速率匹配：
        // N_eff = n_bg_total - punctured_cols - (m_bg_total - m_bg_active)
        double current_n_eff = (double)(n_bg_total - punctured_cols - (m_bg_total - m_bg_active));
        double current_code_rate = (double)kb / current_n_eff;

        // 傳入 NULL 使用標準配置
        PEXIT_Result current_result = find_single_pexit_threshold(BG_TO_ANALYZE, ILS_FOR_GRAPH, current_code_rate, m_bg_active, NULL);

        if (current_result.code_rate > 0)
        {
            results_array[num_successful_results++] = current_result;
        }
    }

    // --- 步驟 4: 繪製最終的性能匯總圖 ---
    if (num_successful_results > 0)
    {
        char sim_name[FILENAME_BUFFER_SIZE];
        snprintf(sim_name, sizeof(sim_name), "PEXIT_Curve_BG%d_iLS%d", BG_TO_ANALYZE, ILS_FOR_GRAPH);

        printf("\n[PEXIT_SCAN] Scan complete. %d points collected.\n", num_successful_results);
        printf("[PEXIT_SCAN] Generating summary plot (S/N vs Code Rate)...\n");

        plot_pexit_curve_vs_shannon(sim_name, results_array, num_successful_results);
    }
    else
    {
        printf("[WARNING] No PEXIT thresholds were successfully found. No curve will be plotted.\n");
    }

    // --- 步驟 5: 清理與總結 ---
    free(results_array);

    printf("\n--------------------------------------------------\n");
    printf("P-EXIT full rate scan finished.\n");
    printf("Total execution time: %.2f seconds\n", (double)(clock() - start_time) / CLOCKS_PER_SEC);

    return 0;
}