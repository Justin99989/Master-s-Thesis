#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#include "header.h"
#include "shannon_limit.h"
#include "pexit_search.h" 

// =====================================================================================
// --- P-EXIT 碼率掃描主函式 (Main Function) ---
// 目的: 自動遍歷一系列碼率，為每個碼率找到 PEXIT 解碼閾值，並繪製最終的性能曲線。
// =====================================================================================
int main()
{
    // --- 參數設定 ---
    const int BG_TO_ANALYZE = 1; // 要分析的基圖選擇 (1 或 2)。
    const int ILS_FOR_GRAPH = 0; // 基圖對應的提升集索引 (0-7)。

    clock_t start_time = clock();
    printf("--- 5G NR LDPC P-EXIT Analysis vs. Code Rate ---\n");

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

    // --- 步驟 2: 遍歷不同的碼率 (通過改變激活的校驗行數) ---
    int n_bg_total = (BG_TO_ANALYZE == 1) ? BG1_COLS : BG2_COLS;
    int m_bg_total = (BG_TO_ANALYZE == 1) ? BG1_ROWS : BG2_ROWS;
    int kb = (BG_TO_ANALYZE == 1) ? 22 : 10;
    int punctured_cols = 2;

    // 為存儲結果動態分配記憶體
    PEXIT_Result *results_array = (PEXIT_Result *)malloc((size_t)m_bg_total * sizeof(PEXIT_Result));
    if (!results_array)
    {
        fprintf(stderr, "[ERROR] Memory allocation failed for results array.\n");
        return 1;
    }
    int num_successful_results = 0;

    // 循環遍歷所有可能的有效校驗行數 m_bg_active
    // 從 4 (核心校驗行) 開始，直到全部行都被激活
    for (int m_bg_active = 4; m_bg_active <= m_bg_total; ++m_bg_active)
    {
        // 根據當前的 m_bg_active 計算實際碼率
        double current_code_rate = (double)kb / (double)(n_bg_total - punctured_cols - (m_bg_total - m_bg_active));

        // 調用核心閾值搜索函數
        PEXIT_Result current_result = find_single_pexit_threshold(BG_TO_ANALYZE, ILS_FOR_GRAPH, current_code_rate, m_bg_active);

        // 如果搜索成功 (code_rate > 0)，則保存結果
        if (current_result.code_rate > 0)
        {
            results_array[num_successful_results++] = current_result;
        }
    }

    // --- 步驟 3: 繪製最終的性能匯總圖 ---
    if (num_successful_results > 0)
    {
        char sim_name[FILENAME_BUFFER_SIZE];
        snprintf(sim_name, sizeof(sim_name), "PEXIT Curve BG%d iLS%d", BG_TO_ANALYZE, ILS_FOR_GRAPH);

        // 調用新的繪圖函數，繪製 PEXIT 性能曲線與香農極限的對比圖
        plot_pexit_curve_vs_shannon(sim_name, results_array, num_successful_results);
    }
    else
    {
        printf("[WARNING] No PEXIT thresholds were successfully found. No curve will be plotted.\n");
    }

    // --- 步驟 4: 清理與總結 ---
    free(results_array);

    printf("\n--------------------------------------------------\n");
    printf("P-EXIT rate scan finished.\n");
    printf("Total execution time: %.2f seconds\n", (double)(clock() - start_time) / CLOCKS_PER_SEC);

    return 0;
}