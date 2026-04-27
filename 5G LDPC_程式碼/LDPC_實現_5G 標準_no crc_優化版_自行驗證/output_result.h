/*
 * --- START OF FILE output_result.h ---
 */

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

// 定義儲存所有模擬結果和圖表的目錄名稱
#define RESULT_DIR "results"

// [新增] 定義輸出的起始迭代次數
// 設定為 5，表示只輸出 Iter 5 到 N_MAX_ITE 的結果到文字檔和圖表
#define START_OUTPUT_ITER 5

// =====================================================================================
// --- 內部輔助函式 (Internal Helper Function) ---
// =====================================================================================

/**
 * @brief (內部函式) 確保結果輸出目錄存在。如果不存在，則嘗試創建它。
 */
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

void save_BER(const char *sim_name, const double *x_axis_values_dB, const double **ber_final, NoiseMeasurementMode mode, int max_iter);
void save_BLER(const char *sim_name, const double *x_axis_values_dB, const double **bler_final, NoiseMeasurementMode mode, int max_iter);
void plot_BER(const char *sim_name, NoiseMeasurementMode mode, int max_iter);
void plot_BLER(const char *sim_name, NoiseMeasurementMode mode, int max_iter);

// =====================================================================================
// --- 數據保存函式實現 ---
// =====================================================================================

/**
 * @brief 將指定範圍迭代次數的 BER 結果保存到文字檔中。
 */
void save_BER(const char *sim_name, const double *x_axis_values_dB, const double **ber_final, NoiseMeasurementMode mode, int max_iter)
{
    ensure_result_dir_exists();
    char fileName[FILENAME_BUFFER_SIZE];
    snprintf(fileName, sizeof(fileName), "%s/%s_BER_data.txt", RESULT_DIR, sim_name);

    FILE *data_file = fopen(fileName, "w");
    if (!data_file) {
        fprintf(stderr, "[ERROR] Could not open file to save BER data: %s\n", fileName);
        return;
    }

    // 寫入表頭
    fprintf(data_file, "# %s", (mode == MODE_EBN0) ? "Eb/N0(dB)" : "SNR(dB)");
    // [修改] 從 START_OUTPUT_ITER 開始寫入表頭
    // 陣列索引是 iter-1 (例如 Iter 5 對應 index 4)
    for(int iter_idx = START_OUTPUT_ITER - 1; iter_idx < max_iter; ++iter_idx) {
        fprintf(data_file, "\tIter%d", iter_idx + 1);
    }
    fprintf(data_file, "\n");

    // 寫入數據
    for (int i = 0; i < NUM_SNR_POINTS; i++)
    {
        fprintf(data_file, "%-12.4f", x_axis_values_dB[i]);
        // [修改] 從 START_OUTPUT_ITER 開始寫入數據
        for(int iter_idx = START_OUTPUT_ITER - 1; iter_idx < max_iter; ++iter_idx) {
            fprintf(data_file, "\t%-15.6e", ber_final[iter_idx][i]);
        }
        fprintf(data_file, "\n");
    }
    fclose(data_file);
    printf("[OUTPUT] BER data (Iter %d to %d) saved to: %s\n", START_OUTPUT_ITER, max_iter, fileName);
}

/**
 * @brief 將指定範圍迭代次數的 BLER 結果保存到文件中。
 */
void save_BLER(const char *sim_name, const double *x_axis_values_dB, const double **bler_final, NoiseMeasurementMode mode, int max_iter)
{
    ensure_result_dir_exists();
    char fileName[FILENAME_BUFFER_SIZE];
    snprintf(fileName, sizeof(fileName), "%s/%s_BLER_data.txt", RESULT_DIR, sim_name);

    FILE *data_file = fopen(fileName, "w");
    if (!data_file) {
        fprintf(stderr, "[ERROR] Could not open file to save BLER data: %s\n", fileName);
        return;
    }

    fprintf(data_file, "# %s", (mode == MODE_EBN0) ? "Eb/N0(dB)" : "SNR(dB)");
    // [修改] 從 START_OUTPUT_ITER 開始寫入表頭
    for(int iter_idx = START_OUTPUT_ITER - 1; iter_idx < max_iter; ++iter_idx) {
        fprintf(data_file, "\tIter%d", iter_idx + 1);
    }
    fprintf(data_file, "\n");

    for (int i = 0; i < NUM_SNR_POINTS; i++)
    {
        fprintf(data_file, "%-12.4f", x_axis_values_dB[i]);
        // [修改] 從 START_OUTPUT_ITER 開始寫入數據
        for(int iter_idx = START_OUTPUT_ITER - 1; iter_idx < max_iter; ++iter_idx) {
            fprintf(data_file, "\t%-15.6e", bler_final[iter_idx][i]);
        }
        fprintf(data_file, "\n");
    }
    fclose(data_file);
    printf("[OUTPUT] BLER data (Iter %d to %d) saved to: %s\n", START_OUTPUT_ITER, max_iter, fileName);
}

// =====================================================================================
// --- 繪圖函式實現 ---
// =====================================================================================

/**
 * @brief 使用 Gnuplot 繪製多條 BER 曲線。
 */
void plot_BER(const char *sim_name, NoiseMeasurementMode mode, int max_iter)
{
    char data_filename[FILENAME_BUFFER_SIZE];
    char script_filename[FILENAME_BUFFER_SIZE];
    char output_filename[FILENAME_BUFFER_SIZE];
    char plot_title[FILENAME_BUFFER_SIZE];
    char command[FILENAME_BUFFER_SIZE * 2];

    snprintf(data_filename, sizeof(data_filename), "%s_BER_data.txt", sim_name);
    snprintf(script_filename, sizeof(script_filename), "%s/%s_BER_plot.gp", RESULT_DIR, sim_name);
    snprintf(output_filename, sizeof(output_filename), "%s_BER_plot.png", sim_name);
    snprintf(plot_title, sizeof(plot_title), "BER Performance of %s", sim_name);

    FILE *gp_script = fopen(script_filename, "w");
    if (!gp_script) return;

    fprintf(gp_script, "# Gnuplot script generated automatically\n");
    fprintf(gp_script, "set terminal pngcairo size 1024,768 enhanced font 'Arial,12'\n");
    fprintf(gp_script, "set output '%s/%s'\n", RESULT_DIR, output_filename);
    fprintf(gp_script, "set title '%s' noenhanced\n", plot_title);
    fprintf(gp_script, "set xlabel '%s'\n", (mode == MODE_EBN0) ? "Eb/N0 (dB)" : "SNR (dB)");
    fprintf(gp_script, "set ylabel 'Bit Error Rate (BER)'\n");
    fprintf(gp_script, "set grid xtics ytics mxtics mytics\n");
    fprintf(gp_script, "set key top right\n");
    fprintf(gp_script, "set logscale y\n");
    fprintf(gp_script, "set format y '10^{%%L}'\n");
    
    // [修改] 動態生成 plot 命令
    // 文字檔的第 1 欄是 X 軸
    // 第 2 欄對應 START_OUTPUT_ITER
    // 第 3 欄對應 START_OUTPUT_ITER + 1 ...
    fprintf(gp_script, "plot ");
    int col_counter = 2; // Gnuplot 欄位從 1 開始，第 2 欄是第一個數據欄
    for(int iter_num = START_OUTPUT_ITER; iter_num <= max_iter; ++iter_num) {
        fprintf(gp_script, "'%s/%s' using 1:%d with linespoints title 'Iter %d'", 
                RESULT_DIR, data_filename, col_counter, iter_num);
        
        if (iter_num < max_iter) fprintf(gp_script, ", \\\n     ");
        col_counter++;
    }
    fprintf(gp_script, "\n");

    fclose(gp_script);

    snprintf(command, sizeof(command), "gnuplot \"%s\"", script_filename);
    int ret = system(command);
    if (ret != 0) fprintf(stderr, "[WARNING] Gnuplot execution failed for BER plot.\n");
    else printf("[OUTPUT] BER plot generated: %s/%s\n", RESULT_DIR, output_filename);
}

/**
 * @brief 使用 Gnuplot 繪製多條 BLER 曲線。
 */
void plot_BLER(const char *sim_name, NoiseMeasurementMode mode, int max_iter)
{
    char data_filename[FILENAME_BUFFER_SIZE];
    char script_filename[FILENAME_BUFFER_SIZE];
    char output_filename[FILENAME_BUFFER_SIZE];
    char plot_title[FILENAME_BUFFER_SIZE];
    char command[FILENAME_BUFFER_SIZE * 2];

    snprintf(data_filename, sizeof(data_filename), "%s_BLER_data.txt", sim_name);
    snprintf(script_filename, sizeof(script_filename), "%s/%s_BLER_plot.gp", RESULT_DIR, sim_name);
    snprintf(output_filename, sizeof(output_filename), "%s_BLER_plot.png", sim_name);
    snprintf(plot_title, sizeof(plot_title), "BLER Performance of %s", sim_name);

    FILE *gp_script = fopen(script_filename, "w");
    if (!gp_script) return;

    fprintf(gp_script, "# Gnuplot script generated automatically\n");
    fprintf(gp_script, "set terminal pngcairo size 1024,768 enhanced font 'Arial,12'\n");
    fprintf(gp_script, "set output '%s/%s'\n", RESULT_DIR, output_filename);
    fprintf(gp_script, "set title '%s' noenhanced\n", plot_title);
    fprintf(gp_script, "set xlabel '%s'\n", (mode == MODE_EBN0) ? "Eb/N0 (dB)" : "SNR (dB)");
    fprintf(gp_script, "set ylabel 'Block Error Rate (BLER)'\n");
    fprintf(gp_script, "set grid xtics ytics mxtics mytics\n");
    fprintf(gp_script, "set key top right\n");
    fprintf(gp_script, "set logscale y\n");
    fprintf(gp_script, "set format y '10^{%%L}'\n");

    // [修改] 動態生成 plot 命令
    fprintf(gp_script, "plot ");
    int col_counter = 2;
    for(int iter_num = START_OUTPUT_ITER; iter_num <= max_iter; ++iter_num) {
        fprintf(gp_script, "'%s/%s' using 1:%d with linespoints title 'Iter %d'", 
                RESULT_DIR, data_filename, col_counter, iter_num);
        
        if (iter_num < max_iter) fprintf(gp_script, ", \\\n     ");
        col_counter++;
    }
    fprintf(gp_script, "\n");

    fclose(gp_script);

    snprintf(command, sizeof(command), "gnuplot \"%s\"", script_filename);
    int ret = system(command);
    if (ret != 0) fprintf(stderr, "[WARNING] Gnuplot execution failed for BLER plot.\n");
    else printf("[OUTPUT] BLER plot generated: %s/%s\n", RESULT_DIR, output_filename);
}

#endif