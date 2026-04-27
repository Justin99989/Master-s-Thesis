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

// --- PEXIT 相關函式原型宣告 ---
static void find_and_plot_pexit_threshold(int bg_choice, int iLS, double code_rate, int m_bg_to_use);
static void verify_and_plot_j_functions();

// =====================================================================================
// --- P-EXIT 主函式 (Main Function) ---
// 目的: 針對單一目標碼率，遍歷所有指定的打孔位置，找出該碼率下的最佳打孔策略及其性能閾值。
// =====================================================================================
int main()
{
    // --- 參數設定 ---
    const int BG_TO_ANALYZE = 1;                 // 要分析的基圖選擇 (1 或 2)。
    const int ILS_FOR_GRAPH = 1;                 // 基圖對應的提升集索引 (0-7)。
    const double TARGET_CODE_RATE = 22.0 / 25.0; // 目標碼率 R。

    clock_t start_time = clock();
    printf("--- 5G NR LDPC P-EXIT Analysis for Optimal Puncturing at a Fixed Rate ---\n");

    // --- 根據目標碼率，計算分析所需的有效校驗行數 (m_bg_active) ---
    int m_bg_to_use;
    int n_bg_total = (BG_TO_ANALYZE == 1) ? newBG1_COLS : BG2_COLS;
    int m_bg_total = (BG_TO_ANALYZE == 1) ? newBG1_ROWS : BG2_ROWS;
    int kb = (BG_TO_ANALYZE == 1) ? 22 : 10;
    int num_punctured_cols_fixed = 1; // 在此模式下，我們固定只打一個孔

    // 碼率 R = kb / (n_bg_total - num_punctured_cols - (m_bg_total - m_bg_active))
    double calculated_m_bg = (double)kb / TARGET_CODE_RATE - (double)(n_bg_total - num_punctured_cols_fixed - m_bg_total);
    m_bg_to_use = (int)round(calculated_m_bg);

    if (m_bg_to_use < 4)
        m_bg_to_use = 4;
    if (m_bg_to_use > m_bg_total)
        m_bg_to_use = m_bg_total;

    double actual_code_rate = (double)kb / (double)(n_bg_total - num_punctured_cols_fixed - (m_bg_total - m_bg_to_use));

    printf("[CONFIG] Target Code Rate R:      ~%.4f\n", TARGET_CODE_RATE);
    printf("[CONFIG] Analyzing BG=%d, iLS=%d\n", BG_TO_ANALYZE, ILS_FOR_GRAPH);
    printf("[CONFIG] Calculated active check rows (m_bg_active): %d (out of %d)\n", m_bg_to_use, m_bg_total);
    printf("[CONFIG] Actual simulated Code Rate:  ~%.4f\n\n", actual_code_rate);

    // --- 步驟 1: 初始化 ---
    printf("[PREPARATION] Performing J-Function self-check and generating Shannon limit curve...\n");
    verify_and_plot_j_functions();
    generate_shannon_limit_data();
    printf("\n");

    // --- 步驟 2: 執行分析 - 為指定碼率尋找最佳打孔位置 ---
    find_and_plot_pexit_threshold(BG_TO_ANALYZE, ILS_FOR_GRAPH, actual_code_rate, m_bg_to_use);

    printf("\n--------------------------------------------------\n");
    printf("P-EXIT analysis finished.\n");
    printf("Total execution time: %.2f seconds\n", (double)(clock() - start_time) / CLOCKS_PER_SEC);

    return 0;
}

/**
 * @brief 針對單一碼率，執行打孔位置掃描，找到最佳閾值並繪製詳細圖表。
 */
void find_and_plot_pexit_threshold(int bg_choice, int iLS, double code_rate, int m_bg_to_use)
{
    printf("\n--- [PEXIT_MAIN] Starting analysis for R=%.4f (m_bg_active=%d) ---\n", code_rate, m_bg_to_use);

    int m_bg_total, n_bg_total;
    int **H_BG = load_base_graph_matrix(bg_choice, iLS, &m_bg_total, &n_bg_total);
    if (!H_BG)
        return;

    // --- [新邏輯] 遍歷所有候選打孔位置 ---
    const int PUNCTURE_SCAN_START = 22;
    const int PUNCTURE_SCAN_END = 22;
    const int num_scan_points = PUNCTURE_SCAN_END - PUNCTURE_SCAN_START + 1;

    PEXIT_Result *results_array = (PEXIT_Result *)malloc((size_t)num_scan_points * sizeof(PEXIT_Result));
    if (!results_array)
    {
        fprintf(stderr, "[ERROR] Memory allocation failed for results array.\n");
        free_base_graph_matrix(H_BG, m_bg_total);
        return;
    }
    int num_successful_results = 0;

    for (int p_col = PUNCTURE_SCAN_START; p_col <= PUNCTURE_SCAN_END; ++p_col)
    {
        int punctured_cols_list[1] = {p_col};

        PEXIT_Result current_result = find_single_pexit_threshold(bg_choice, iLS, code_rate, m_bg_to_use, punctured_cols_list, 1);

        if (current_result.code_rate > 0)
        {
            results_array[num_successful_results++] = current_result;
        }
    }

    // --- 分析掃描結果，找出最佳點 ---
    if (num_successful_results > 0)
    {
        PEXIT_Result best_result = {-1.0, DBL_MAX, 0, 0, -1};
        for (int i = 0; i < num_successful_results; ++i)
        {
            if (results_array[i].threshold_sn_db < best_result.threshold_sn_db)
            {
                best_result = results_array[i];
            }
        }

        printf("\n--- [OPTIMIZATION RESULT] for Code Rate R=%.4f ---\n", code_rate);
        printf(" > Best performance achieved by puncturing column: %d\n", best_result.punctured_col);
        printf(" > Lowest S/N Threshold achieved: %.4f dB\n", best_result.threshold_sn_db);
        printf("   (Corresponding Es/N0: %.4f dB, Eb/N0: %.4f dB)\n", best_result.threshold_esn0_db, best_result.threshold_ebn0_db);

        // --- 使用「最佳點」的數據進行詳細繪圖 ---
        printf("\n[PEXIT_MAIN] Generating final plots for the optimal case (punctured col %d)...\n", best_result.punctured_col);
        const int PEXIT_MAX_ITER = 10;
        double (*trajectory)[3] = (double (*)[3])malloc(sizeof(double[PEXIT_MAX_ITER + 1][3]));
        if (trajectory)
        {
            int punctured_list_best[1] = {best_result.punctured_col};
            run_layered_pexit_analysis(best_result.threshold_ebn0_db, code_rate, (const int *const *)H_BG, m_bg_total, n_bg_total, m_bg_to_use, punctured_list_best, 1, PEXIT_MAX_ITER, trajectory);

            char sim_name[FILENAME_BUFFER_SIZE];
            snprintf(sim_name, sizeof(sim_name), "PEXIT BG%d iLS%d R%.3f OptPunc%d", bg_choice, iLS, code_rate, best_result.punctured_col);

            plot_shannon_limit_with_results(sim_name, best_result.threshold_sn_db, code_rate);
            plot_full_pexit_chart(sim_name, best_result.threshold_sn_db, code_rate, trajectory, PEXIT_MAX_ITER);
            plot_iapp_convergence(sim_name, trajectory, PEXIT_MAX_ITER);

            free(trajectory);
        }
    }
    else
    {
        printf("[WARNING] No converging puncture position found for this code rate. No plots will be generated.\n");
    }

    free(results_array);
    free_base_graph_matrix(H_BG, m_bg_total);
}

/**
 * @brief (驗證與繪圖函式) 生成 J-Function 及其反函數的數據點，並調用 Gnuplot 繪製圖表。
 */
static inline void verify_and_plot_j_functions()
{
    // [此函數無需修改，其功能獨立於信噪比單位]
    ensure_result_dir_exists();
    const int num_points = 200;
    char data_filename_j[FILENAME_BUFFER_SIZE], data_filename_j_inv[FILENAME_BUFFER_SIZE];
    char script_filename[FILENAME_BUFFER_SIZE], output_filename[FILENAME_BUFFER_SIZE];
    char command[FILENAME_BUFFER_SIZE * 2];

    snprintf(data_filename_j, sizeof(data_filename_j), "%s/j_function_data.txt", RESULT_DIR);
    snprintf(data_filename_j_inv, sizeof(data_filename_j_inv), "%s/j_inv_function_data.txt", RESULT_DIR);

    FILE *file_j = fopen(data_filename_j, "w");
    if (file_j)
    {
        fprintf(file_j, "# Sigma\tI=J(Sigma)\n");
        for (int i = 0; i <= num_points; ++i)
        {
            double sigma = (double)i / (num_points / 8.0);
            fprintf(file_j, "%.6f\t%.6f\n", sigma, J_from_sigma(sigma));
        }
        fclose(file_j);
    }
    FILE *file_j_inv = fopen(data_filename_j_inv, "w");
    if (file_j_inv)
    {
        fprintf(file_j_inv, "# I\tSigma=J_inv(I)\n");
        for (int i = 0; i <= num_points; ++i)
        {
            double I = (double)i / num_points;
            fprintf(file_j_inv, "%.6f\t%.6f\n", I, J_inv_from_I(I));
        }
        fclose(file_j_inv);
    }

    snprintf(script_filename, sizeof(script_filename), "%s/plot_j_funcs.gp", RESULT_DIR);
    snprintf(output_filename, sizeof(output_filename), "%s/j_functions_plot.png", RESULT_DIR);

    FILE *gp = fopen(script_filename, "w");
    if (gp)
    {
        fprintf(gp,
                "set term pngcairo size 1200,500 enhanced font 'Arial,10'\n"
                "set output '%s'\n"
                "set multiplot layout 1,2 title 'J-Function and Inverse (Approximation)'\n"
                "set grid\n"
                "set key left top\n"
                "set xlabel 'sigma'\n"
                "set ylabel 'I = J(sigma)'\n"
                "plot '%s' using 1:2 with lines title 'J(sigma)'\n"
                "set xlabel 'I'\n"
                "set ylabel 'sigma = J^{-1}(I)'\n"
                "plot '%s' using 1:2 with lines title 'J^{-1}(I)'\n"
                "unset multiplot\n",
                output_filename, data_filename_j, data_filename_j_inv);
        fclose(gp);

        snprintf(command, sizeof(command), "gnuplot \"%s\"", script_filename);
        system(command);
        printf("[VERIFY_J]   > Plot of J-Functions saved to: %s\n", output_filename);
    }
}