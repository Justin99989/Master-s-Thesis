#ifndef OUTPUT_RESULT_H
#define OUTPUT_RESULT_H

#include <stdio.h>
#include <stdlib.h>
// 根據操作系統引入不同的頭文件，用於目錄創建
#if defined(_WIN32)
#include <direct.h> // 提供 _mkdir 函數
#else
#include <sys/stat.h> // 提供 mkdir 函數
#include <sys/types.h>
#endif
#include "header.h"
#include "pexit_utils.h"

// 定義儲存所有模擬結果和圖表的目錄名稱
#define RESULT_DIR "results"

// =====================================================================================
// --- 內部輔助函式 (Internal Helper Function) ---
// =====================================================================================
static inline void ensure_result_dir_exists()
{
#if defined(_WIN32)
    _mkdir(RESULT_DIR);
#else
    mkdir(RESULT_DIR, 0775);
#endif
}

// =====================================================================================
// --- 公共函式宣告 (Public Function Declarations) ---
// =====================================================================================

void save_BER(const char *sim_name, const double *x_axis_values_dB, const double *ber_final, NoiseMeasurementMode mode);
void save_BLER(const char *sim_name, const double *x_axis_values_dB, const double *bler_final, NoiseMeasurementMode mode);
void plot_BER(const char *sim_name, NoiseMeasurementMode mode);
void plot_BLER(const char *sim_name, NoiseMeasurementMode mode);
void plot_full_pexit_chart(const char *sim_name, double SN_db, double code_rate, const double (*trajectory)[3], int max_iter);
void plot_iapp_convergence(const char *sim_name, const double (*trajectory)[3], int max_iter);
void plot_shannon_limit_with_results(const char *sim_name, double threshold_sn_db, double code_rate);
void plot_pexit_curve_vs_shannon(const char *sim_name, const PEXIT_Result *results, int num_results);
// =====================================================================================
// --- 數據保存函式實現 (鏈路級模擬) ---
// =====================================================================================
void save_BER(const char *sim_name, const double *x_axis_values_dB, const double *ber_final, NoiseMeasurementMode mode)
{
    ensure_result_dir_exists();
    char fileName[FILENAME_BUFFER_SIZE];
    snprintf(fileName, sizeof(fileName), "%s/%s_BER_data.txt", RESULT_DIR, sim_name);

    FILE *data_file = fopen(fileName, "w");
    if (!data_file)
        return;

    fprintf(data_file, "# %s\tBER\n", (mode == MODE_EBN0) ? "Eb/N0(dB)" : "SNR(dB)");
    for (int i = 0; i < NUM_SNR_POINTS; i++)
    {
        fprintf(data_file, "%-12.4f\t%-15.6e\n", x_axis_values_dB[i], ber_final[i]);
    }
    fclose(data_file);
    printf("[OUTPUT] BER data saved to: %s\n", fileName);
}

void save_BLER(const char *sim_name, const double *x_axis_values_dB, const double *bler_final, NoiseMeasurementMode mode)
{
    ensure_result_dir_exists();
    char fileName[FILENAME_BUFFER_SIZE];
    snprintf(fileName, sizeof(fileName), "%s/%s_BLER_data.txt", RESULT_DIR, sim_name);

    FILE *data_file = fopen(fileName, "w");
    if (!data_file)
        return;

    fprintf(data_file, "# %s\tBLER\n", (mode == MODE_EBN0) ? "Eb/N0(dB)" : "SNR(dB)");
    for (int i = 0; i < NUM_SNR_POINTS; i++)
    {
        fprintf(data_file, "%-12.4f\t%-15.6e\n", x_axis_values_dB[i], bler_final[i]);
    }
    fclose(data_file);
    printf("[OUTPUT] BLER data saved to: %s\n", fileName);
}

// =====================================================================================
// --- 繪圖函式實現 (鏈路級模擬) ---
// =====================================================================================
void plot_BER(const char *sim_name, NoiseMeasurementMode mode)
{
    char data_filename[FILENAME_BUFFER_SIZE], script_filename[FILENAME_BUFFER_SIZE];
    char output_filename[FILENAME_BUFFER_SIZE], plot_title[FILENAME_BUFFER_SIZE];
    char command[FILENAME_BUFFER_SIZE * 2];

    snprintf(data_filename, sizeof(data_filename), "%s_BER_data.txt", sim_name);
    snprintf(script_filename, sizeof(script_filename), "%s/%s_BER_plot.gp", RESULT_DIR, sim_name);
    snprintf(output_filename, sizeof(output_filename), "%s_BER_plot.png", sim_name);
    snprintf(plot_title, sizeof(plot_title), "BER Performance of %s", sim_name);

    FILE *gp_script = fopen(script_filename, "w");
    if (!gp_script)
        return;

    fprintf(gp_script, "set terminal pngcairo size 800,600 enhanced font 'Arial,12'\n");
    fprintf(gp_script, "set output '%s/%s'\n", RESULT_DIR, output_filename);
    fprintf(gp_script, "set title '%s' font ',14'\n", plot_title);
    fprintf(gp_script, "set xlabel '%s'\n", (mode == MODE_EBN0) ? "Eb/N0 (dB)" : "SNR (dB)");
    fprintf(gp_script, "set ylabel 'Bit Error Rate (BER)'\n");
    fprintf(gp_script, "set grid xtics ytics; set logscale y; set format y '10^{%%L}'\n");
    fprintf(gp_script, "plot '%s/%s' using 1:2 with linespoints pt 7 ps 1.2 lw 2 title 'BER'\n", RESULT_DIR, data_filename);
    fclose(gp_script);

    snprintf(command, sizeof(command), "gnuplot \"%s\"", script_filename);
    if (system(command) != 0)
    {
        fprintf(stderr, "\n[WARNING] Gnuplot execution failed for BER plot.\n");
    }
    else
    {
        printf("[OUTPUT] BER plot generated: %s/%s\n", RESULT_DIR, output_filename);
    }
}

void plot_BLER(const char *sim_name, NoiseMeasurementMode mode)
{
    char data_filename[FILENAME_BUFFER_SIZE], script_filename[FILENAME_BUFFER_SIZE];
    char output_filename[FILENAME_BUFFER_SIZE], plot_title[FILENAME_BUFFER_SIZE];
    char command[FILENAME_BUFFER_SIZE * 2];

    snprintf(data_filename, sizeof(data_filename), "%s_BLER_data.txt", sim_name);
    snprintf(script_filename, sizeof(script_filename), "%s/%s_BLER_plot.gp", RESULT_DIR, sim_name);
    snprintf(output_filename, sizeof(output_filename), "%s_BLER_plot.png", sim_name);
    snprintf(plot_title, sizeof(plot_title), "BLER Performance of %s", sim_name);

    FILE *gp_script = fopen(script_filename, "w");
    if (!gp_script)
        return;

    fprintf(gp_script, "set terminal pngcairo size 800,600 enhanced font 'Arial,12'\n");
    fprintf(gp_script, "set output '%s/%s'\n", RESULT_DIR, output_filename);
    fprintf(gp_script, "set title '%s' font ',14'\n", plot_title);
    fprintf(gp_script, "set xlabel '%s'\n", (mode == MODE_EBN0) ? "Eb/N0 (dB)" : "SNR (dB)");
    fprintf(gp_script, "set ylabel 'Block Error Rate (BLER)'\n");
    fprintf(gp_script, "set grid xtics ytics; set logscale y; set format y '10^{%%L}'\n");
    fprintf(gp_script, "plot '%s/%s' using 1:2 with linespoints pt 5 ps 1.2 lw 2 lc 'red' title 'BLER'\n", RESULT_DIR, data_filename);
    fclose(gp_script);

    snprintf(command, sizeof(command), "gnuplot \"%s\"", script_filename);
    if (system(command) != 0)
    {
        fprintf(stderr, "\n[WARNING] Gnuplot execution failed for BLER plot.\n");
    }
    else
    {
        printf("[OUTPUT] BLER plot generated: %s/%s\n", RESULT_DIR, output_filename);
    }
}

// =====================================================================================
// --- 繪圖函式實現 (P-EXIT 分析) ---
// =====================================================================================

/**
 * @brief 使用 Gnuplot 繪製包含解碼軌跡的完整 P-EXIT 圖表。
 * @param sim_name    [輸入] 用於構建檔名的模擬名稱字串。
 * @param SN_db       [輸入] 繪圖所基於的 S/N (dB) 值。
 * @param code_rate   [輸入] 當前的碼率。
 * @param trajectory  [輸入] 一個二維陣列，記錄了每次迭代的平均 MI (IEv, IEc, Iapp)。
 * @param max_iter    [輸入] 最大迭代次數。
 */
void plot_full_pexit_chart(const char *sim_name, double SN_db, double code_rate, const double (*trajectory)[3], int max_iter)
{
    printf("[PEXIT_PLOT] Generating trajectory-fitted P-EXIT chart...\n");
    ensure_result_dir_exists();

    char transfer_filename[FILENAME_BUFFER_SIZE], trajectory_filename[FILENAME_BUFFER_SIZE];
    char script_filename[FILENAME_BUFFER_SIZE], output_filename[FILENAME_BUFFER_SIZE];
    char plot_title[FILENAME_BUFFER_SIZE], command[FILENAME_BUFFER_SIZE * 2];

    snprintf(transfer_filename, sizeof(transfer_filename), "%s/%s_transfer_curves_fitted.txt", RESULT_DIR, sim_name);
    snprintf(trajectory_filename, sizeof(trajectory_filename), "%s/%s_trajectory_data.txt", RESULT_DIR, sim_name);
    snprintf(script_filename, sizeof(script_filename), "%s/%s_full_pexit_plot.gp", RESULT_DIR, sim_name);
    snprintf(output_filename, sizeof(output_filename), "%s_full_pexit_plot.png", sim_name);

    // 根據 S/N 計算對應的 Es/N0 和 Eb/N0，用於在標題中顯示
    double EsN0_linear = pow(10.0, SN_db / 10.0) / 2.0;
    double EbN0_linear = EsN0_linear / code_rate;
    double EsN0_db = 10.0 * log10(EsN0_linear);
    double EbN0_db = 10.0 * log10(EbN0_linear);
    snprintf(plot_title, sizeof(plot_title), "P-EXIT Chart for %s\\nS/N = %.4f dB (Es/N0 = %.4f dB, Eb/N0 = %.4f dB)", sim_name, SN_db, EsN0_db, EbN0_db);

    // --- 數據生成部分與之前相同，僅複製軌跡數據 ---
    FILE *transfer_file = fopen(transfer_filename, "w");
    if (transfer_file && trajectory)
    {
        fprintf(transfer_file, "# IAv(x)\tIEv(y)\tIAc(y)\tIEc(x)\n");
        fprintf(transfer_file, "%.6f\t%.6f\t%.6f\t%.6f\n", 0.0, trajectory[0][0], trajectory[0][0], 0.0);
        for (int i = 1; i <= max_iter; ++i)
        {
            double IAv = trajectory[i - 1][1];
            double IEv = trajectory[i][0];
            double IAc = IEv;
            double IEc = trajectory[i][1];
            fprintf(transfer_file, "%.6f\t%.6f\t%.6f\t%.6f\n", IAv, IEv, IAc, IEc);
            if (fabs(IEv - 1.0) < 1e-7 && fabs(IEc - 1.0) < 1e-7)
                break;
        }
        fclose(transfer_file);
    }
    FILE *trajectory_file = fopen(trajectory_filename, "w");
    if (trajectory_file && trajectory)
    {
        fprintf(trajectory_file, "# I_X\tI_Y\n");
        fprintf(trajectory_file, "%.6f\t%.6f\n", 0.0, 0.0);
        for (int i = 0; i < max_iter; ++i)
        {
            double I_Av_in = trajectory[i][1];
            double I_Ev_out = trajectory[i + 1][0];
            double I_Ec_out = trajectory[i + 1][1];
            fprintf(trajectory_file, "%.6f\t%.6f\n", I_Av_in, I_Ev_out);
            fprintf(trajectory_file, "%.6f\t%.6f\n", I_Ec_out, I_Ev_out);
            if (fabs(I_Ev_out - 1.0) < 1e-7 && fabs(I_Ec_out - 1.0) < 1e-7)
                break;
        }
        fclose(trajectory_file);
    }

    FILE *gp_script = fopen(script_filename, "w");
    if (!gp_script)
        return;

    fprintf(gp_script, "set terminal pngcairo size 800,800 enhanced font 'Arial,12'\n");
    fprintf(gp_script, "set output '%s/%s'\n", RESULT_DIR, output_filename);
    fprintf(gp_script, "set title \"%s\" font ',14'\n", plot_title);
    fprintf(gp_script, "set xlabel 'I_{A,V}, I_{E,C}'\n");
    fprintf(gp_script, "set ylabel 'I_{E,V}, I_{A,C}'\n");
    fprintf(gp_script, "set xtics 0.1; set ytics 0.1\n");
    fprintf(gp_script, "set grid; set size square; set xrange [0:1]; set yrange [0:1]; set key right bottom\n");
    fprintf(gp_script, "plot '%s' using 1:2 with lines lw 2.5 lc 'purple' title 'VND Curve', \\\n", transfer_filename);
    fprintf(gp_script, "     '%s' using 4:3 with lines lw 2.5 lc 'sea-green' title 'CND Curve', \\\n", transfer_filename);
    fprintf(gp_script, "     '%s' with steps lw 2 lc 'red' title 'Decoding Trajectory'\n", trajectory_filename);
    fclose(gp_script);

    snprintf(command, sizeof(command), "gnuplot \"%s\"", script_filename);
    system(command);
    printf("[PEXIT_PLOT]   > Full P-EXIT chart generated: %s/%s\n", RESULT_DIR, output_filename);
}

/**
 * @brief 使用 Gnuplot 工具繪製 I_APP vs. Iterations 的收斂曲線圖。
 */
void plot_iapp_convergence(const char *sim_name, const double (*trajectory)[3], int max_iter)
{
    printf("[PEXIT_PLOT] Generating I_APP convergence plot...\n");
    ensure_result_dir_exists();

    char data_filename[FILENAME_BUFFER_SIZE], script_filename[FILENAME_BUFFER_SIZE], output_filename[FILENAME_BUFFER_SIZE];
    char plot_title[FILENAME_BUFFER_SIZE], command[FILENAME_BUFFER_SIZE * 2];

    snprintf(data_filename, sizeof(data_filename), "%s/%s_iapp_convergence.txt", RESULT_DIR, sim_name);
    snprintf(script_filename, sizeof(script_filename), "%s/%s_iapp_plot.gp", RESULT_DIR, sim_name);
    snprintf(output_filename, sizeof(output_filename), "%s_iapp_plot.png", sim_name);
    snprintf(plot_title, sizeof(plot_title), "Convergence of E[I_{APP}] for %s", sim_name);

    FILE *data_file = fopen(data_filename, "w");
    if (!data_file)
        return;

    fprintf(data_file, "# Iteration\tAvg_I_APP\n");
    for (int i = 0; i <= max_iter; ++i)
    {
        fprintf(data_file, "%d\t%.8f\n", i, trajectory[i][2]);
    }
    fclose(data_file);
    printf("[PEXIT_PLOT]   > I_APP convergence data saved to: %s\n", data_filename);

    FILE *gp_script = fopen(script_filename, "w");
    if (!gp_script)
        return;

    fprintf(gp_script, "set terminal pngcairo size 800,600 enhanced font 'Arial,12'\n");
    fprintf(gp_script, "set output '%s/%s'\n", RESULT_DIR, output_filename);
    fprintf(gp_script, "set title '%s' font ',14'\n", plot_title);
    fprintf(gp_script, "set xlabel 'Iteration Number'\n");
    fprintf(gp_script, "set ylabel 'Average A-Posteriori MI (E[I_{APP}])'\n");
    fprintf(gp_script, "set grid xtics ytics; set yrange [0:1.05]; set key top left\n");
    fprintf(gp_script, "set arrow from 0,0.999999 to %d,0.999999 nohead dashtype 2 lc 'red' lw 1.5\n", max_iter);
    fprintf(gp_script, "plot '%s' using 1:2 with linespoints pt 7 ps 1.2 lw 2 title 'E[I_{APP}]'\n", data_filename);
    fclose(gp_script);

    snprintf(command, sizeof(command), "gnuplot \"%s\"", script_filename);
    system(command);
    printf("[PEXIT_PLOT]   > I_APP convergence plot generated: %s/%s\n", RESULT_DIR, output_filename);
}

/**
 * @brief   使用 Gnuplot 繪製香農極限曲線，並在圖上標出 PEXIT 分析的閾值點。
 * @param sim_name          [輸入] 用於構建檔名的模擬名稱字串。
 * @param threshold_sn_db   [輸入] PEXIT 分析得出的 S/N 閾值 (dB)。
 * @param code_rate         [輸入] 對應的碼率 R。
 */
void plot_shannon_limit_with_results(const char *sim_name, double threshold_sn_db, double code_rate)
{
    printf("[SHANNON_PLOT] Generating Shannon limit plot with single P-EXIT result (S/N vs Rate)...\n");
    ensure_result_dir_exists();

    char shannon_data_filename[] = "results/shannon_limit_data.txt";
    char pexit_point_filename[FILENAME_BUFFER_SIZE];
    char shannon_point_filename[FILENAME_BUFFER_SIZE];
    char script_filename[FILENAME_BUFFER_SIZE];
    char output_filename[FILENAME_BUFFER_SIZE];
    char plot_title[FILENAME_BUFFER_SIZE];
    char command[FILENAME_BUFFER_SIZE * 2];

    snprintf(pexit_point_filename, sizeof(pexit_point_filename), "%s/%s_pexit_point.txt", RESULT_DIR, sim_name);
    snprintf(shannon_point_filename, sizeof(shannon_point_filename), "%s/%s_shannon_point.txt", RESULT_DIR, sim_name);
    snprintf(script_filename, sizeof(script_filename), "%s/%s_shannon_comparison.gp", RESULT_DIR, sim_name);
    snprintf(output_filename, sizeof(output_filename), "%s_shannon_comparison.png", sim_name);
    snprintf(plot_title, sizeof(plot_title), "P-EXIT Threshold vs. Shannon Limit for %s", sim_name);

    // --- 創建 PEXIT 閾值點的數據文件 (X: Rate, Y: S/N) ---
    FILE *pexit_file = fopen(pexit_point_filename, "w");
    if (pexit_file)
    {
        fprintf(pexit_file, "# Code_Rate_R\tS/N(dB)\n");
        fprintf(pexit_file, "%.6f\t%.6f\n", code_rate, threshold_sn_db);
        fclose(pexit_file);
    }

    // --- 創建理論閾值點的數據文件 (X: Rate, Y: S/N) ---
    double theoretical_sn_db;
    double sigma_ch = J_inv_from_I(code_rate);
    double ebn0_linear = (sigma_ch * sigma_ch) / (8.0 * code_rate);
    double esn0_linear = ebn0_linear * code_rate;
    theoretical_sn_db = 10.0 * log10(2.0 * esn0_linear);

    FILE *shannon_file = fopen(shannon_point_filename, "w");
    if (shannon_file)
    {
        fprintf(shannon_file, "# Code_Rate_R\tS/N(dB)\n");
        fprintf(shannon_file, "%.6f\t%.6f\n", code_rate, theoretical_sn_db);
        fclose(shannon_file);
    }

    // --- 創建 Gnuplot 腳本  ---
    FILE *gp_script = fopen(script_filename, "w");
    if (!gp_script)
        return;

    fprintf(gp_script, "set terminal pngcairo size 800,600 enhanced font 'Arial,12'\n");
    fprintf(gp_script, "set output '%s/%s'\n", RESULT_DIR, output_filename);
    fprintf(gp_script, "set title '%s' font ',14'\n", plot_title);
    fprintf(gp_script, "set xlabel 'Code Rate (R)'\n"); 
    fprintf(gp_script, "set ylabel 'S/N (dB)'\n");      
    fprintf(gp_script, "set grid xtics ytics\n");
    fprintf(gp_script, "set key top left\n");

    fprintf(gp_script, "plot '%s' using 1:2 with lines lw 2 lc 'purple' title 'Shannon Limit (S/N vs R)', \\\n", shannon_data_filename);
    fprintf(gp_script, "     '%s' using 1:2 with points pt 7 ps 2 lc 'blue' title 'Theoretical Threshold at R=%.3f', \\\n", shannon_point_filename, code_rate);
    fprintf(gp_script, "     '%s' using 1:2 with points pt 7 ps 2 lc 'red' title 'P-EXIT Threshold at R=%.3f'\n", pexit_point_filename, code_rate);
    fclose(gp_script);

    snprintf(command, sizeof(command), "gnuplot \"%s\"", script_filename);
    system(command);
    printf("[SHANNON_PLOT] > Shannon limit comparison plot generated: %s/%s\n", RESULT_DIR, output_filename);
}

/**
 * @brief 使用 Gnuplot 繪製 PEXIT 性能曲線與香農極限的對比圖。
 * @details X軸: Code Rate (R), Y軸: S/N (dB)
 */
void plot_pexit_curve_vs_shannon(const char *sim_name, const PEXIT_Result *results, int num_results)
{
    printf("[PEXIT_PLOT] Generating P-EXIT performance curve vs. Shannon limit (S/N vs Rate)...\n");
    ensure_result_dir_exists();

    char pexit_curve_filename[FILENAME_BUFFER_SIZE];
    char shannon_limit_filename[] = "results/shannon_limit_data.txt";
    char script_filename[FILENAME_BUFFER_SIZE];
    char output_filename[FILENAME_BUFFER_SIZE];
    char plot_title[FILENAME_BUFFER_SIZE];
    char command[FILENAME_BUFFER_SIZE * 2];

    snprintf(pexit_curve_filename, sizeof(pexit_curve_filename), "%s/%s_pexit_curve_data.txt", RESULT_DIR, sim_name);
    snprintf(script_filename, sizeof(script_filename), "%s/%s_pexit_curve_plot.gp", RESULT_DIR, sim_name);
    snprintf(output_filename, sizeof(output_filename), "%s_pexit_curve_plot.png", sim_name);
    snprintf(plot_title, sizeof(plot_title), "P-EXIT Threshold Curve vs. Shannon Limit for %s", sim_name);

    // --- 步驟 1: 創建 PEXIT 性能曲線的數據文件 (X: Rate, Y: S/N) ---
    FILE *pexit_curve_file = fopen(pexit_curve_filename, "w");
    if (!pexit_curve_file)
    {
        fprintf(stderr, "[ERROR] Could not create file for P-EXIT curve data: %s\n", pexit_curve_filename);
        return;
    }

    fprintf(pexit_curve_file, "# Code_Rate_R\tS/N(dB)\n"); 
    for (int i = 0; i < num_results; ++i)
    {
        fprintf(pexit_curve_file, "%.6f\t%.6f\n", results[i].code_rate, results[i].threshold_sn_db); 
    }
    fclose(pexit_curve_file);
    printf("[PEXIT_PLOT]   > P-EXIT curve data saved to: %s\n", pexit_curve_filename);

    // --- 步驟 2: 創建優化後的 Gnuplot 腳本 ---
    FILE *gp_script = fopen(script_filename, "w");
    if (!gp_script)
        return;

    fprintf(gp_script, "set terminal pngcairo size 800,600 enhanced font 'Arial,12'\n");
    fprintf(gp_script, "set output '%s/%s'\n", RESULT_DIR, output_filename);
    fprintf(gp_script, "set title '%s' font ',14'\n", plot_title);
    fprintf(gp_script, "set xlabel 'Code Rate (R)'\n"); 
    fprintf(gp_script, "set ylabel 'S/N (dB)'\n");      
    fprintf(gp_script, "set grid xtics ytics\n");
    // fprintf(gp_script, "set xrange [0.3:1.0]\n"); 
    // fprintf(gp_script, "set yrange [-2:8]\n");  
    fprintf(gp_script, "set xtics 0.1\n");
    // fprintf(gp_script, "set ytics 1\n");
    fprintf(gp_script, "set key top left\n");

    // --- 步驟 3: 繪製曲線和數據點 ---
    fprintf(gp_script, "plot '%s' using 1:2 with lines lw 2.5 lc 'black' title 'Shannon Limit', \\\n", shannon_limit_filename);
    fprintf(gp_script, "     '%s' using 1:2 with linespoints pt 7 ps 0.4 lc 'red' title 'P-EXIT Threshold Curve'\n", pexit_curve_filename);
    fclose(gp_script);

    // --- 步驟 4: 執行 Gnuplot ---
    snprintf(command, sizeof(command), "gnuplot \"%s\"", script_filename);
    if (system(command) != 0)
    {
        fprintf(stderr, "\n[WARNING] Gnuplot execution failed for P-EXIT curve plot.\n");
    }
    else
    {
        printf("[PEXIT_PLOT]   > P-EXIT curve comparison plot generated: %s/%s\n", RESULT_DIR, output_filename);
    }
}
#endif