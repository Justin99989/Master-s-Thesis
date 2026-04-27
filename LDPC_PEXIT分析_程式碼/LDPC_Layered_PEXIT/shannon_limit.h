#ifndef SHANNON_LIMIT_H
#define SHANNON_LIMIT_H

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "header.h"
#include "pexit_utils.h"

// =====================================================================================
// --- 公共函式宣告 ---
// =====================================================================================

/**
 * @brief 計算並保存 BIAWGN 通道的香農極限數據。
 * @details 該函數遍歷一系列碼率 R，並根據香農第二定理的臨界條件 R=C (碼率=通道容量)，
 *          反向計算出在該碼率下，理論上可實現無差錯傳輸所需的最小 S/N (信噪比)。
 *          結果將被保存到一個文字檔中，用於後續與 PEXIT 或仿真結果進行比較。
 * @return int 成功返回 0，若檔案操作失敗則返回 -1。
 */
int generate_shannon_limit_data(void);

// =====================================================================================
// --- 核心函式實現 ---
// =====================================================================================

int generate_shannon_limit_data(void)
{
    printf("[SHANNON_LIMIT] Generating Shannon limit data for BIAWGN channel...\n");
    ensure_result_dir_exists(); 

    char data_filename[FILENAME_BUFFER_SIZE];
    snprintf(data_filename, sizeof(data_filename), "%s/shannon_limit_data.txt", RESULT_DIR);

    FILE *data_file = fopen(data_filename, "w");
    if (!data_file)
    {
        fprintf(stderr, "[ERROR] Could not create file for Shannon limit data: %s\n", data_filename);
        return -1;
    }

    // X 軸為碼率 R，Y 軸為 S/N (dB)
    fprintf(data_file, "# Code_Rate_R\tS/N(dB)\n");

    // 遍歷碼率 R 從一個極小值到接近 1，以生成平滑的曲線
    for (double R = 0.001; R < 1.0; R += 0.001)
    {
        const double I_ch = R;
        double sigma_ch = J_inv_from_I(I_ch);
        double sigma_ch_sq = sigma_ch * sigma_ch;
        double EbN0_linear = sigma_ch_sq / (8.0 * R);
        double EsN0_linear = EbN0_linear * R;
        double SN_linear = 2.0 * EsN0_linear;
        double SN_db = 10.0 * log10(SN_linear);

        fprintf(data_file, "%.6f\t%.6f\n", R, SN_db);
    }

    fclose(data_file);
    printf("[SHANNON_LIMIT]   > Shannon limit data (S/N vs R) saved to: %s\n", data_filename);

    return 0;
}

#endif