/**
 * @file test_capacity.c
 * @brief 測試 modulation.h 模組的通道容量模擬器
 * @details
 *  這個程式專門用於驗證 modulation.h 中軟解調函數的性能。
 *  它透過蒙地卡羅模擬計算不同QAM調變在AWGN通道下的通道容量，
 *  並與香農極限進行比較，最終生成一張與參考圖一致的性能曲線圖。
 *
 *  編譯指令:
 *  gcc -o test_capacity test_capacity.c -lm
 *
 *  執行指令:
 *  ./test_capacity
 *
 *  執行後，會在 "results" 目錄下生成數據文件和 "capacity_performance.png" 圖表。
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "header.h"

// --- 模擬參數 ---
#define NUM_CAPACITY_SNR_POINTS 56 // SNR 點的數量 (-10 dB to 30 dB, step 1 dB)
#define MONTE_CARLO_TRIALS 20000   // 每個SNR點的蒙地卡羅模擬次數

// 函數宣告
static double calculate_capacity_via_llr(ModulationOrder mod_order, double snr_linear);
static void save_and_plot_results(const double *snr_db_axis, const double results[][NUM_CAPACITY_SNR_POINTS]);

/**
 * @brief 主函式，驅動整個通道容量模擬流程。
 */
int main()
{
    // --- 1. 初始化 ---
    rand_init("capacity_test"); // 初始化高品質隨機數產生器
    initialize_qam_maps();      // 初始化QAM星座圖

    printf("--- Modulation Capacity Simulation ---\n");
    printf("[CONFIG] Monte Carlo Trials per SNR point: %d\n", MONTE_CARLO_TRIALS);

    // --- 2. 準備儲存結果的陣列 ---
    // results[0]: Shannon, [1]: BPSK, [2]: QPSK, [3]: 16QAM, [4]: 64QAM, [5]: 256QAM
    double results[6][NUM_CAPACITY_SNR_POINTS] = {0};
    double snr_db_axis[NUM_CAPACITY_SNR_POINTS] = {0};
    ModulationOrder mod_orders[] = {BPSK, QPSK, QAM16, QAM64, QAM256};
    const int num_mod_schemes = sizeof(mod_orders) / sizeof(mod_orders[0]);

    clock_t start_time = clock();

    // --- 3. 遍歷所有SNR點進行計算 ---
    for (int i = 0; i < NUM_CAPACITY_SNR_POINTS; ++i)
    {
        snr_db_axis[i] = -10 + i * 1.0;
        double snr_linear = pow(10.0, snr_db_axis[i] / 10.0);

        // 計算香農極限
        results[0][i] = log2(1.0 + snr_linear);

        // 計算各調變方式的通道容量
        for (int j = 0; j < num_mod_schemes; ++j)
        {
            results[j + 1][i] = calculate_capacity_via_llr(mod_orders[j], snr_linear);
        }

        printf("Progress: SNR = %.1f dB completed.\n", snr_db_axis[i]);
    }

    printf("\nCalculation finished in %.2f seconds.\n", (double)(clock() - start_time) / CLOCKS_PER_SEC);

    // --- 4. 保存數據並繪圖 ---
    save_and_plot_results(snr_db_axis, results);

    return 0;
}

/**
 * @brief 透過蒙地卡羅模擬和LLR計算通道容量。
 * @details 通道容量 C = Σ I(b_i; y)，其中 I 是互信息。
 *          I(b_i; y) = 1 - E[log2(1 + exp(-b_i * LLR(b_i)))]，b_i 為 +/-1 形式的發送位元。
 *          此函數模擬這個過程來估計容量。
 *
 * @param mod_order  [輸入] 調變階數。
 * @param snr_linear [輸入] 線性信噪比。
 * @return 計算出的通道容量 (bits/symbol)。
 */
static double calculate_capacity_via_llr(ModulationOrder mod_order, double snr_linear)
{
    // 假設符號平均能量為1 (因為星座點已歸一化)，Es/N0 = SNR
    // N0 = 1 / snr_linear
    // 噪聲功率 sigma^2 = N0 / 2 (因為是複高斯噪聲，功率分佈在I和Q兩個維度)
    double sigma_squared = 1.0 / (2.0 * snr_linear);
    double sigma = sqrt(sigma_squared);

    double total_mutual_information = 0.0;

    for (long i = 0; i < MONTE_CARLO_TRIALS; ++i)
    {
        int bits_in[8]; // Max Qm=8 for 256QAM
        Complex tx_symbol;
        double llr_out[8];

        // 1. 生成隨機位元並進行調變
        for (int j = 0; j < mod_order; ++j)
        {
            bits_in[j] = (uniform_rand() < 0.5) ? 0 : 1;
        }
        modulation(bits_in, &tx_symbol, mod_order, mod_order);

        // 2. 添加AWGN噪聲
        Complex noise = {gaussian() * sigma, gaussian() * sigma};
        Complex rx_symbol = {tx_symbol.i + noise.i, tx_symbol.q + noise.q};

        // 3. 軟解調得到LLR
        soft_demodulation(rx_symbol, mod_order, sigma_squared, llr_out);

        // 4. 根據LLR計算該符號承載的互信息
        for (int j = 0; j < mod_order; ++j)
        {
            // 將發送位元 (0, 1) 轉換為 (-1, 1) 的形式
            double sent_bit_pm1 = (bits_in[j] == 0) ? 1.0 : -1.0;
            // I(b;y) = 1 - E[log2(1+exp(-b*L))]
            total_mutual_information += 1.0 - log2(1.0 + exp(-sent_bit_pm1 * llr_out[j]));
        }
    }

    // 返回平均互信息，即通道容量
    return total_mutual_information / MONTE_CARLO_TRIALS;
}

/**
 * @brief 將所有結果保存到文件，並生成gnuplot腳本進行繪圖。
 */
static void save_and_plot_results(const double *snr_db_axis, const double results[][NUM_CAPACITY_SNR_POINTS])
{
    ensure_result_dir_exists();
    const char *filenames[] = {"capacity_shannon.txt", "capacity_bpsk.txt", "capacity_qpsk.txt",
                               "capacity_16qam.txt", "capacity_64qam.txt", "capacity_256qam.txt"};
    const char *labels[] = {"log_2(1+SNR)", "BPSK", "QPSK", "16-QAM", "64-QAM", "256-QAM"};

    // --- 1. 保存數據文件 ---
    for (int i = 0; i < 6; ++i)
    {
        char filepath[FILENAME_BUFFER_SIZE];
        snprintf(filepath, sizeof(filepath), "%s/%s", "Capacity", filenames[i]);
        FILE *f = fopen(filepath, "w");
        if (!f)
        {
            fprintf(stderr, "Error opening file %s for writing.\n", filepath);
            continue;
        }
        fprintf(f, "# SNR(dB)\tCapacity(bits/Tx)\n");
        for (int j = 0; j < NUM_CAPACITY_SNR_POINTS; ++j)
        {
            fprintf(f, "%f\t%f\n", snr_db_axis[j], results[i][j]);
        }
        fclose(f);
        printf("[OUTPUT] Saved data to %s\n", filepath);
    }

    // --- 2. 生成 Gnuplot 腳本 ---
    char script_path[FILENAME_BUFFER_SIZE];
    snprintf(script_path, sizeof(script_path), "%s/plot_capacity.gp", "Capacity");
    FILE *gp = fopen(script_path, "w");
    if (!gp)
    {
        fprintf(stderr, "Error creating gnuplot script.\n");
        return;
    }

    fprintf(gp, "set terminal pngcairo size 800,600 enhanced font 'Arial,12'\n");
    fprintf(gp, "set output '%s/capacity_performance.png'\n", "Capacity");
    fprintf(gp, "set title 'Channel Capacity vs. SNR' font ',16'\n");
    fprintf(gp, "set xlabel 'SNR (Es/No) dB'\n");
    fprintf(gp, "set ylabel 'Capacity (bits/Tx)'\n");
    fprintf(gp, "set grid\n");
    fprintf(gp, "set key top left\n");
    fprintf(gp, "set xrange [-10:45]\n");
    fprintf(gp, "set yrange [0:10]\n");
    fprintf(gp, "set label 'log_2(1+SNR)' at 15, 8.5\n");
    fprintf(gp, "set label 'BPSK' at 27, 1.2\n");
    fprintf(gp, "set label 'QPSK' at 27, 2.2\n");
    fprintf(gp, "set label '16-QAM' at 27, 4.2\n");
    // 論文中還有8-PSK和32-QAM，這裡我們只畫我們有的
    fprintf(gp, "set label '64-QAM' at 27, 6.2\n");
    fprintf(gp, "set label '256-QAM' at 27, 8.2\n");
    // 繪圖指令
    fprintf(gp, "plot ");
    // 定義你想要的顏色，例如用 Gnuplot 內建的顏色名稱或 RGB 值
    const char *colors[] = {"'black'", "'red'", "'blue'", "'orange'", "'yellow'", "'purple'"};
    for (int i = 0; i < 6; ++i)
    {
        // 使用 'lc rgb' 指定顏色，lw 2 指定線寬
        fprintf(gp, "'%s/%s' with lines lw 2 lc rgb %s title '%s'", "Capacity", filenames[i], colors[i], labels[i]);
        if (i < 5)
        {
            fprintf(gp, ", \\\n      ");
        }
    }
    fprintf(gp, "\n");

    fclose(gp);
    printf("[OUTPUT] Gnuplot script created at %s\n", script_path);

    // --- 3. 執行 Gnuplot ---
    char command[FILENAME_BUFFER_SIZE * 2];
    snprintf(command, sizeof(command), "gnuplot \"%s\"", script_path);
    int ret = system(command);

    if (ret != 0)
    {
        fprintf(stderr, "\n[WARNING] Gnuplot execution failed (return code: %d).\n", ret);
        fprintf(stderr, "           Please ensure 'gnuplot' is installed and in the system's PATH.\n");
    }
    else
    {
        printf("[OUTPUT] Plot generated: %s/capacity_performance.png\n", "Capacity");
    }
}