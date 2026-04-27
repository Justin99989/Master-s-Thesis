#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#include "header.h"
#include "shannon_limit.h"  
#include "pexit_analysis.h" 

// --- PEXIT 相關函式原型宣告 ---
static void find_and_plot_pexit_threshold(int bg_choice, int iLS, double code_rate, int m_bg_to_use);
static void verify_and_plot_j_functions();

// =====================================================================================
// --- P-EXIT 主函式 (Main Function) ---
// 這是 5G NR LDPC 原模圖 EXIT (P-EXIT) 分析工具的主入口和控制器。
// =====================================================================================
int main()
{
    // --- 參數設定 ---
    // 透過修改此區塊的參數來配置不同的 PEXIT 分析場景。
    const int BG_TO_ANALYZE = 1;                 // 要分析的基圖選擇 (1 或 2)。
    const int ILS_FOR_GRAPH = 0;                 // 基圖對應的提升集索引 (0-7)，決定使用哪個移位值矩陣。
    const double TARGET_CODE_RATE = 22.0 / 66.0; // 目標碼率 R。

    clock_t start_time = clock();
    printf("--- 5G NR LDPC Protograph EXIT (P-EXIT) Chart Analysis ---\n");

    // --- 根據目標碼率，計算分析所需的有效校驗行數 (m_bg_active) ---
    // 碼率 R = K / N_eff = (kb*Zc) / ((n_bg - punctured - parity_punctured)*Zc)
    //         = kb / (n_bg - 2 - (m_bg_total - m_bg_active))
    // 反解 m_bg_active，即可得到為達到目標碼率需要激活多少行。
    int m_bg_to_use;
    int n_bg_total = (BG_TO_ANALYZE == 1) ? BG1_COLS : BG2_COLS;
    int m_bg_total = (BG_TO_ANALYZE == 1) ? BG1_ROWS : BG2_ROWS;
    int kb = (BG_TO_ANALYZE == 1) ? 22 : 10;
    int punctured_cols = 2; // 固定的打孔信息位元列數

    double calculated_m_bg = (double)kb / TARGET_CODE_RATE - (double)(n_bg_total - punctured_cols - m_bg_total);
    m_bg_to_use = (int)round(calculated_m_bg);

    // 邊界保護，確保 m_bg_to_use 在有效範圍內
    if (m_bg_to_use < 4)
        m_bg_to_use = 4; // 至少需要4個核心校驗行
    if (m_bg_to_use > m_bg_total)
        m_bg_to_use = m_bg_total;

    // 根據最終的 m_bg_to_use 計算實際模擬的碼率
    double actual_code_rate = (double)kb / (double)(n_bg_total - punctured_cols - (m_bg_total - m_bg_to_use));

    printf("[CONFIG] Target Code Rate R:      ~%.4f\n", TARGET_CODE_RATE);
    printf("[CONFIG] Analyzing BG=%d, iLS=%d\n", BG_TO_ANALYZE, ILS_FOR_GRAPH);
    printf("[CONFIG] Calculated active check rows (m_bg_active): %d (out of %d)\n", m_bg_to_use, m_bg_total);
    printf("[CONFIG] Actual simulated Code Rate:  %.4f\n\n", actual_code_rate);

    // 步驟 1: J-Function 自我檢測與理論曲線生成
    printf("[PREPARATION] Performing J-Function self-check and generating Shannon limit curve...\n");
    verify_and_plot_j_functions();
    double max_roundtrip_error = pexit_selfcheck_J_roundtrip_maxerr();
    printf("[PREPARATION]   > Maximum J-Function round-trip error is: %.2e\n", max_roundtrip_error);
    if (max_roundtrip_error > 1e-12)
    {
        printf("[WARNING]     J-Function round-trip error is larger than expected.\n");
    }
    generate_shannon_limit_data();
    printf("\n");

    // --- 步驟 2: 執行 P-EXIT 分析以尋找收斂閾值 ---
    find_and_plot_pexit_threshold(BG_TO_ANALYZE, ILS_FOR_GRAPH, actual_code_rate, m_bg_to_use);

    printf("\n--------------------------------------------------\n");
    printf("P-EXIT analysis finished.\n");
    printf("Total execution time: %.2f seconds\n", (double)(clock() - start_time) / CLOCKS_PER_SEC);

    return 0;
}

/**
 * @brief 執行 P-EXIT 分析的完整流程：閾值搜索、軌跡記錄與繪圖。
 */
void find_and_plot_pexit_threshold(int bg_choice, int iLS, double code_rate, int m_bg_to_use)
{
    printf("\n--- [PEXIT_MAIN] Starting analysis for BG=%d, iLS=%d, R=%.4f, M_bg_active=%d ---\n", bg_choice, iLS, code_rate, m_bg_to_use);

    int m_bg_total, n_bg_total;
    int **H_BG = load_base_graph_matrix(bg_choice, iLS, &m_bg_total, &n_bg_total);
    if (!H_BG)
        return;

    // --- 步驟 2: 使用「包圍 + 二分」搜尋 S/N 收斂閾值 ---
    const int PEXIT_MAX_ITER = 50;
    const double PRECISION_DB = 0.001;
    const double BRACKET_LIMIT_LOW_DB = -10.0, BRACKET_LIMIT_HIGH_DB = 10.0, BRACKET_STEP_DB = 1.0;

    printf("[PEXIT_SEARCH] Bracketing S/N threshold within [%.1f, %.1f] dB...\n", BRACKET_LIMIT_LOW_DB, BRACKET_LIMIT_HIGH_DB);

    double SN_db_low = BRACKET_LIMIT_LOW_DB, SN_db_high = BRACKET_LIMIT_HIGH_DB;
    bool high_found = false, low_found = false;

    // 包圍階段：尋找一個收斂點(上界)和一個不收斂點(下界)
    // 搜索變量為 S/N (dB)
    for (double current_sn_db = 0.0; current_sn_db <= BRACKET_LIMIT_HIGH_DB; current_sn_db += BRACKET_STEP_DB)
    {
        double EsN0_linear = pow(10.0, current_sn_db / 10.0) / 2.0;
        double EbN0_linear = EsN0_linear / code_rate;
        double current_ebn0_db = 10.0 * log10(EbN0_linear);
        if (run_pexit_analysis(current_ebn0_db, code_rate, (const int *const *)H_BG, m_bg_total, n_bg_total, m_bg_to_use, PEXIT_MAX_ITER, NULL))
        {
            SN_db_high = current_sn_db;
            high_found = true;
            break;
        }
    }
    for (double current_sn_db = 0.0; current_sn_db >= BRACKET_LIMIT_LOW_DB; current_sn_db -= BRACKET_STEP_DB)
    {
        double EsN0_linear = pow(10.0, current_sn_db / 10.0) / 2.0;
        double EbN0_linear = EsN0_linear / code_rate;
        double current_ebn0_db = 10.0 * log10(EbN0_linear);
        if (!run_pexit_analysis(current_ebn0_db, code_rate, (const int *const *)H_BG, m_bg_total, n_bg_total, m_bg_to_use, PEXIT_MAX_ITER, NULL))
        {
            SN_db_low = current_sn_db;
            low_found = true;
            break;
        }
    }

    if (!low_found || !high_found)
    {
        fprintf(stderr, "[ERROR][PEXIT_SEARCH] Could not bracket the threshold.\n");
        free_base_graph_matrix(H_BG, m_bg_total);
        return;
    }
    printf("[PEXIT_SEARCH]   Bracketed range found: [%.2f dB (fail), %.2f dB (pass)]\n", SN_db_low, SN_db_high);

    // 二分搜索階段：在已找到的區間內進行二分搜索，直到精度滿足要求
    int search_steps = 0;
    while ((SN_db_high - SN_db_low) > PRECISION_DB)
    {
        double mid_SN_db = SN_db_low + (SN_db_high - SN_db_low) / 2.0;
        search_steps++;

        // [關鍵] 單位轉換：將 S/N 轉換為 Eb/N0 以便傳遞給核心分析函數
        double EsN0_linear = pow(10.0, mid_SN_db / 10.0) / 2.0;
        double EbN0_linear = EsN0_linear / code_rate;
        double mid_EbN0_db = 10.0 * log10(EbN0_linear);

        if (run_pexit_analysis(mid_EbN0_db, code_rate, (const int *const *)H_BG, m_bg_total, n_bg_total, m_bg_to_use, PEXIT_MAX_ITER, NULL))
        {
            SN_db_high = mid_SN_db; // 收斂，閾值在更低或等於此處
        }
        else
        {
            SN_db_low = mid_SN_db; // 不收斂，閾值在更高處
        }
    }
    double threshold_sn_db = SN_db_high;
    double threshold_esn0_db = threshold_sn_db - 10.0 * log10(2.0);
    double threshold_ebn0_db = threshold_esn0_db - 10.0 * log10(code_rate);

    printf("[PEXIT_MAIN]   Threshold search complete in %d steps.\n", search_steps);
    printf("[PEXIT_MAIN]   >>> Estimated S/N Threshold is: %.4f dB <<<\n", threshold_sn_db);
    printf("[PEXIT_MAIN]       (Corresponding Es/N0: %.4f dB, Eb/N0: %.4f dB)\n", threshold_esn0_db, threshold_ebn0_db);

    // --- 步驟 3: 在閾值處記錄軌跡並繪製最終圖表 ---
    printf("[PEXIT_MAIN]   Generating final plots at the threshold...\n");

    double (*trajectory)[3] = (double (*)[3])malloc(sizeof(double[PEXIT_MAX_ITER + 1][3]));
    if (trajectory)
    {
        run_pexit_analysis(threshold_ebn0_db, code_rate, (const int *const *)H_BG, m_bg_total, n_bg_total, m_bg_to_use, PEXIT_MAX_ITER, trajectory);

        char sim_name[FILENAME_BUFFER_SIZE];
        snprintf(sim_name, sizeof(sim_name), "PEXIT BG%d iLS%d R%.3f", bg_choice, iLS, code_rate);

        plot_shannon_limit_with_results(sim_name, threshold_sn_db, code_rate);
        plot_full_pexit_chart(sim_name, threshold_sn_db, code_rate, trajectory, PEXIT_MAX_ITER);
        plot_iapp_convergence(sim_name, trajectory, PEXIT_MAX_ITER);

        free(trajectory);
    }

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