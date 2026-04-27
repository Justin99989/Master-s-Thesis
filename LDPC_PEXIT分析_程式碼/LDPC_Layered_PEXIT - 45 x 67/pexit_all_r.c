#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include <float.h>

// 包含所有必要的專案頭文件
#include "header.h"
#include "shannon_limit.h"
#include "pexit_search.h"

// 引用為新基圖定義的宏
#define newBG1_ROWS 45
#define newBG1_COLS 67

// =====================================================================================
// --- P-EXIT 碼率掃描主函式 (Main Function) ---
// 目的: 針對一個新的 45x67 基圖，執行一個帶有複雜分段打孔策略的碼率掃描，
//       並繪製最終的性能曲線與香農極限比較。
// =====================================================================================
int main()
{
    // --- 參數設定 ---
    const int BG_TO_ANALYZE = 1;
    const int ILS_FOR_GRAPH = 0;

    clock_t start_time = clock();
    printf("--- 5G NR LDPC P-EXIT Analysis with Complex Staged Puncturing ---\n");

    // --- 步驟 1: 初始化 ---
    printf("[PREPARATION] Initializing utilities...\n");
    generate_shannon_limit_data();
    printf("\n");

    // --- 步驟 2: 根據基圖確定固定參數 ---
    int n_bg_total = (BG_TO_ANALYZE == 1) ? newBG1_COLS : BG2_COLS;
    int m_bg_total = (BG_TO_ANALYZE == 1) ? newBG1_ROWS : BG2_ROWS;
    int kb = (BG_TO_ANALYZE == 1) ? 22 : 10;

    printf("[CONFIG] Analyzing BG=%d (New %dx%d), iLS=%d\n", BG_TO_ANALYZE, m_bg_total, n_bg_total, ILS_FOR_GRAPH);
    printf("[CONFIG] Puncturing strategy is staged based on specific code rates.\n");

    // 為存儲所有結果動態分配記憶體
    PEXIT_Result *results_array = (PEXIT_Result *)malloc((size_t)m_bg_total * sizeof(PEXIT_Result));
    if (!results_array)
    {
        fprintf(stderr, "[ERROR] Memory allocation failed for results array.\n");
        return 1;
    }
    int num_successful_results = 0;

    // --- 步驟 3: 執行分段掃描 ---

    // --- 新階段 A: 處理 R ≈ 22/23 (m_bg_active=4, 打孔 {0, 24, 25}) ---
    {
        printf("\n====================================================================\n");
        int m_bg_active = 4;
        int num_punctured_cols = 3;
        double channel_scales[newBG1_COLS];
        for (int i = 0; i < n_bg_total; ++i)
            channel_scales[i] = 1.0;
        channel_scales[0] = 0.0;
        channel_scales[24] = 0.0;
        channel_scales[25] = 0.0;

        double current_code_rate = (double)kb / (double)(n_bg_total - num_punctured_cols - (m_bg_total - m_bg_active));
        printf("Stage A: Analyzing for R ~ %.4f (m_bg_active=%d, puncturing {0, 24, 25})\n", (22.0 / 23.0), m_bg_active);

        PEXIT_Result result = find_single_pexit_threshold(BG_TO_ANALYZE, ILS_FOR_GRAPH, current_code_rate, m_bg_active, channel_scales);
        if (result.code_rate > 0)
        {
            results_array[num_successful_results++] = result;
        }
    }

    // --- 新階段 B: 處理 R = 0.9258 (m_bg_active=4, 部分打孔) ---
    {
        printf("\n====================================================================\n");
        int m_bg_active = 4;
        double num_effective_punctured = 2.0 + (1.0 - 0.763);
        double channel_scales[newBG1_COLS];
        for (int i = 0; i < n_bg_total; ++i)
            channel_scales[i] = 1.0;
        channel_scales[0] = 0.0;
        channel_scales[25] = 0.0;
        channel_scales[24] = 0.763;

        double current_code_rate = (double)kb / (double)(n_bg_total - num_effective_punctured - (m_bg_total - m_bg_active));
        printf("Stage B: Analyzing for R ~ %.4f (m_bg_active=%d, puncturing {0, 25} and {24} with scale=%.3f)\n", 0.9258, m_bg_active, channel_scales[24]);

        PEXIT_Result result = find_single_pexit_threshold(BG_TO_ANALYZE, ILS_FOR_GRAPH, current_code_rate, m_bg_active, channel_scales);
        if (result.code_rate > 0)
        {
            results_array[num_successful_results++] = result;
        }
    }

    // --- 階段 1: 處理碼率 R ≈ 22/24 ---
    {
        printf("\n====================================================================\n");
        int m_bg_active = 4;
        int num_punctured_cols = 2;
        double channel_scales[newBG1_COLS];
        for (int i = 0; i < n_bg_total; ++i)
            channel_scales[i] = 1.0;
        channel_scales[0] = 0.0;
        channel_scales[25] = 0.0;

        double current_code_rate = (double)kb / (double)(n_bg_total - num_punctured_cols - (m_bg_total - m_bg_active));
        printf("Stage 1: Analyzing for R ~ %.4f (m_bg_active=%d, puncturing {22, 25})\n", (22.0 / 24.0), m_bg_active);

        PEXIT_Result result = find_single_pexit_threshold(BG_TO_ANALYZE, ILS_FOR_GRAPH, current_code_rate, m_bg_active, channel_scales);
        if (result.code_rate > 0)
        {
            results_array[num_successful_results++] = result;
        }
    }

    // --- 階段 2: 處理碼率 R ≈ 22/25 ---
    {
        printf("\n====================================================================\n");
        int m_bg_active = 4;
        int num_punctured_cols = 1;
        double channel_scales[newBG1_COLS];
        for (int i = 0; i < n_bg_total; ++i)
            channel_scales[i] = 1.0;
        channel_scales[0] = 0.0;

        double current_code_rate = (double)kb / (double)(n_bg_total - num_punctured_cols - (m_bg_total - m_bg_active));
        printf("Stage 2: Analyzing for R ~ %.4f (m_bg_active=%d, puncturing {22})\n", (22.0 / 25.0), m_bg_active);

        PEXIT_Result result = find_single_pexit_threshold(BG_TO_ANALYZE, ILS_FOR_GRAPH, current_code_rate, m_bg_active, channel_scales);
        if (result.code_rate > 0)
        {
            results_array[num_successful_results++] = result;
        }
    }

    // --- 階段 3: 處理 R > 22/25 ---
    printf("\n====================================================================\n");
    printf("Stage 3: Analyzing for higher rates (m_bg_active from 5 to %d, puncturing {22})\n", m_bg_total);
    for (int m_bg_active = 5; m_bg_active <= m_bg_total; ++m_bg_active)
    {
        int num_punctured_cols = 1;
        double channel_scales[newBG1_COLS];
        for (int i = 0; i < n_bg_total; ++i)
            channel_scales[i] = 1.0;
        channel_scales[22] = 0.0;

        double current_code_rate = (double)kb / (double)(n_bg_total - num_punctured_cols - (m_bg_total - m_bg_active));

        PEXIT_Result result = find_single_pexit_threshold(BG_TO_ANALYZE, ILS_FOR_GRAPH, current_code_rate, m_bg_active, channel_scales);

        if (result.code_rate > 0)
        {
            results_array[num_successful_results++] = result;
        }
    }

    // --- 步驟 4: 繪製最終的性能匯總圖 ---
    if (num_successful_results > 0)
    {
        char sim_name[FILENAME_BUFFER_SIZE];
        snprintf(sim_name, sizeof(sim_name), "PEXIT_ComplexStagedPuncturing_BG%d_iLS%d", BG_TO_ANALYZE, ILS_FOR_GRAPH);
        plot_pexit_curve_vs_shannon(sim_name, results_array, num_successful_results);
    }
    else
    {
        printf("[WARNING] No PEXIT thresholds were successfully found. No curve will be plotted.\n");
    }

    // --- 步驟 5: 清理與總結 ---
    free(results_array);

    printf("\n--------------------------------------------------\n");
    printf("P-EXIT complex staged puncturing scan finished.\n");
    printf("Total execution time: %.2f seconds\n", (double)(clock() - start_time) / CLOCKS_PER_SEC);

    return 0;
}