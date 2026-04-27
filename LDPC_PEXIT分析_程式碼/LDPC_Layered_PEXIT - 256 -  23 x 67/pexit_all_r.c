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
// --- P-EXIT 自定義矩陣 (4 x 48) 分析主函式 ---
// =====================================================================================
int main()
{
    // --- 參數設定 ---
    const int BG_TO_ANALYZE = 1; // 維持原樣，對應你直接覆寫的矩陣檔案
    const int ILS_FOR_GRAPH = 0;

    clock_t start_time = clock();
    printf("=================================================================\n");
    printf("--- Custom LDPC (4x48) P-EXIT Analysis for 256QAM ---\n");
    printf("=================================================================\n\n");

    // --- 步驟 1: 初始化 256QAM 查表 ---
    printf("[PREPARATION] Initializing 256QAM utilities...\n");
    if (!load_qam256_mi_table("MI_3GPP_256QAM_4Unique_EbN0.csv"))
    {
        fprintf(stderr, "[FATAL] Failed to load QAM256 MI table. Exiting...\n");
        return -1;
    }

    // 若有需要繪圖背景，可保留此行
    // generate_shannon_limit_data();
    printf("\n");

    // --- 準備拓撲參數 (針對 4x48 矩陣) ---
    // 這裡強制指定維度，確保與你的新矩陣一致
    int m_bg_total = 4;
    int n_bg_total = 48;
    int kb = 44; // 根據 44/48 的碼率推導，資訊位元長度為 44

    PEXIT_Result *results_array = (PEXIT_Result *)malloc(2 * sizeof(PEXIT_Result)); // 只測 2 個點
    double *scales = (double *)malloc(n_bg_total * sizeof(double));
    if (!results_array || !scales)
    {
        fprintf(stderr, "[ERROR] Memory allocation failed.\n");
        return 1;
    }
    int num_successful_results = 0;

    // =========================================================================
    // 步驟 2: 執行 Case 1 - 碼率 44/48 (不做任何打孔)
    // =========================================================================
    printf("-----------------------------------------------------------------\n");
    printf(">>> Case 1: Rate 44/48 (R ~ 0.9167), No Puncturing <<<\n");
    printf("-----------------------------------------------------------------\n");

    // 初始化 Scales：全部 48 個 Column 均完整傳輸 (Scale = 1.0)
    for (int j = 0; j < n_bg_total; ++j)
    {
        scales[j] = 1.0;
    }

    double rate_1 = (double)kb / 48.0;

    // 執行尋找閾值 (使用全部的 m_bg_total = 4 列)
    PEXIT_Result res1 = find_single_pexit_threshold(BG_TO_ANALYZE, ILS_FOR_GRAPH, rate_1, m_bg_total, scales);
    if (res1.code_rate > 0)
    {
        results_array[num_successful_results++] = res1;
    }

    // =========================================================================
    // 步驟 3: 執行 Case 2 - 碼率 0.9258 (第47 col的scales為0.5264)
    // =========================================================================
    printf("\n-----------------------------------------------------------------\n");
    printf(">>> Case 2: Rate ~0.9258, Col 47 scale = 0.5264 <<<\n");
    printf("-----------------------------------------------------------------\n");

    // 初始化 Scales：前 47 個 Column (0~46) 完整傳輸，最後一個 Column (47) 部分打孔
    for (int j = 0; j < n_bg_total; ++j)
    {
        if (j < 47)
        {
            scales[j] = 1.0;
        }
        else
        {
            scales[j] = 0.5264; // 第 47 col 針對性 Rate Matching
        }
    }

    double n_eff_2 = 47.0 + 0.5264;
    double rate_2 = (double)kb / n_eff_2; // 數學驗證: 44 / 47.5264 = 0.925801

    // 執行尋找閾值
    PEXIT_Result res2 = find_single_pexit_threshold(BG_TO_ANALYZE, ILS_FOR_GRAPH, rate_2, m_bg_total, scales);
    if (res2.code_rate > 0)
    {
        results_array[num_successful_results++] = res2;
    }

    // =========================================================================
    // 步驟 4: 結果匯總與繪圖
    // =========================================================================
    if (num_successful_results > 0)
    {
        // 排序：確保碼率由小到大排列
        qsort(results_array, num_successful_results, sizeof(PEXIT_Result), compare_pexit_results);

        char sim_name[FILENAME_BUFFER_SIZE];
        snprintf(sim_name, sizeof(sim_name), "PEXIT_256QAM_Custom_4x48");

        printf("\n[PEXIT_SCAN] Analysis complete. %d points successfully collected.\n", num_successful_results);
        printf("[PEXIT_SCAN] Generating summary plot...\n");

        // 如果你的專案有支援繪圖函式，會在此呼叫
        plot_pexit_curve_vs_shannon(sim_name, results_array, num_successful_results);
    }
    else
    {
        printf("[WARNING] No PEXIT thresholds were successfully found.\n");
    }

    // --- 步驟 5: 清理與總結 ---
    free(results_array);
    free(scales);
    free_qam256_mi_table(); // 釋放查表記憶體

    printf("\n=================================================================\n");
    printf("P-EXIT 256QAM Custom Scan Finished.\n");
    printf("Total execution time: %.2f seconds\n", (double)(clock() - start_time) / CLOCKS_PER_SEC);
    printf("=================================================================\n");

    return 0;
}