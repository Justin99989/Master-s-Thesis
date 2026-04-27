/*
 * --- START OF FILE pexit_all_r.c ---
 */

#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#include <math.h>
#include <assert.h>

// 包含所有必要的專案頭文件
#include "header.h"
#include "shannon_limit.h"
#include "qam256_mi_lookup.h"
#include "pexit_search.h"
#include "output_result.h"

// 用於 qsort 的比較函數，確保結果按碼率從小到大排序，畫線才會平滑連續
int compare_pexit_results(const void *a, const void *b)
{
    PEXIT_Result *r1 = (PEXIT_Result *)a;
    PEXIT_Result *r2 = (PEXIT_Result *)b;
    if (r1->code_rate < r2->code_rate)
        return 1;
    if (r1->code_rate > r2->code_rate)
        return -1;
    return 0;
}

// =====================================================================================
// --- P-EXIT 碼率掃描主函式 (Main Function) ---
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
    int n_bg_total = (BG_TO_ANALYZE == 1) ? BG1_COLS : BG2_COLS;
    int m_bg_total = (BG_TO_ANALYZE == 1) ? BG1_ROWS : BG2_ROWS;
    int kb = (BG_TO_ANALYZE == 1) ? 22 : 10;

    // 預估最大測試點數量 (足以容納步長 0.5 的細緻掃描)
    int max_points = 200;
    PEXIT_Result *results_array = (PEXIT_Result *)malloc((size_t)max_points * sizeof(PEXIT_Result));
    double *scales = (double *)malloc(n_bg_total * sizeof(double));
    if (!results_array || !scales)
    {
        fprintf(stderr, "[ERROR] Memory allocation failed.\n");
        return 1;
    }
    int num_successful_results = 0;

    // =========================================================================
    // 步驟 2: 建立我們要測試的所有 N_eff (有效列數) 陣列
    // =========================================================================
    double target_n_eff_list[200];
    int num_targets = 0;

    // 1. 手動加入特殊的高碼率點
    target_n_eff_list[num_targets++] = 23.0;   // 碼率 22/23 (~0.9565)
    target_n_eff_list[num_targets++] = 23.763; // 碼率 ~0.9258

    // 2. 自動加入步長為 0.5 的細緻掃描點
    // 從 24.0 (11/12) 一直掃描到 BG1 的極限 66.0 (約 1/3 碼率)
    // 這將自動涵蓋您要求的 24.5(0.8979), 25.5(0.8627), 26.5(0.8301) ... 等等
    double max_transmission_cols = (double)(n_bg_total - 2);
    for (double n = 24.0; n <= max_transmission_cols; n += 0.5)
    {
        target_n_eff_list[num_targets++] = n;
    }

    printf("[PEXIT_SCAN] Configured %d rate points for scanning (Resolution: 0.5 cols).\n\n", num_targets);

    // =========================================================================
    // 步驟 3: 執行通用碼率掃描引擎
    // 透過統一的數學模型，將任何 N_eff 轉化為 Scales 與 m_bg_active
    // =========================================================================

    for (int t = 0; t < num_targets; ++t)
    {
        double n_eff = target_n_eff_list[t];
        double current_code_rate = (double)kb / n_eff;

        // 計算完整傳輸的列數與小數部分的比例
        int full_cols = (int)floor(n_eff);
        double partial_scale = n_eff - (double)full_cols;

        // 設定 scales 陣列
        for (int j = 0; j < n_bg_total; ++j)
        {
            if (j < 2)
            {
                scales[j] = 0.0; // Col 0, 1 固定打孔
            }
            else if (j < 2 + full_cols)
            {
                scales[j] = 1.0; // 完整傳輸的列
            }
            else if (j == 2 + full_cols)
            {
                scales[j] = partial_scale; // 小數部分的列
            }
            else
            {
                scales[j] = 0.0; // 尚未傳輸的擴展校驗列
            }
        }

        // 計算所需的有效校驗行數 m_bg_active
        // Col 2~25 對應核心圖 (m=4)，Col 26 對應第一行擴展 (m=5)
        int last_col_idx = 2 + full_cols;
        if (partial_scale == 0.0)
            last_col_idx -= 1; // 如果是整數，最後一列就是滿的

        int m_bg_active = last_col_idx - 21; // 數學推導: 25-21=4, 26-21=5...
        if (m_bg_active < 4)
            m_bg_active = 4;
        if (m_bg_active > m_bg_total)
            m_bg_active = m_bg_total;

        printf("-----------------------------------------------------------------\n");
        printf(">>> Sweep Point %d/%d: N_eff = %.3f, R ~ %.4f, M_bg = %d <<<\n",
               t + 1, num_targets, n_eff, current_code_rate, m_bg_active);

        // 呼叫搜尋引擎
        PEXIT_Result res = find_single_pexit_threshold(BG_TO_ANALYZE, ILS_FOR_GRAPH, current_code_rate, m_bg_active, scales);

        if (res.code_rate > 0)
        {
            results_array[num_successful_results++] = res;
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