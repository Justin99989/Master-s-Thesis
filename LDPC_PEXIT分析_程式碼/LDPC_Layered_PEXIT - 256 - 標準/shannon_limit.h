/*
 * --- START OF FILE shannon_limit.h ---
 */

#ifndef SHANNON_LIMIT_H
#define SHANNON_LIMIT_H

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "header.h"
#include "qam256_mi_lookup.h" // 必須引入以取得 256QAM 查表資料

// =====================================================================================
// --- 公共函式宣告 ---
// =====================================================================================

/**
 * @brief 計算並保存 256QAM 的理論容量極限 (Shannon Limit / BICM Capacity)。
 * @details 此函數直接利用 MATLAB 預計算的 256QAM MI 數據，
 *          精確轉換出不同碼率 R 下所需的最小 S/N (dB)。
 * @return int 成功返回 0，若檔案操作失敗或未載入表單則返回 -1。
 */
int generate_shannon_limit_data(void);

// =====================================================================================
// --- 核心函式實現 ---
// =====================================================================================

int generate_shannon_limit_data(void)
{
    printf("[SHANNON_LIMIT] Generating theoretical capacity limits for 256QAM...\n");
    ensure_result_dir_exists();

    char data_filename[FILENAME_BUFFER_SIZE];
    snprintf(data_filename, sizeof(data_filename), "%s/shannon_limit_data.txt", RESULT_DIR);

    FILE *data_file = fopen(data_filename, "w");
    if (!data_file)
    {
        fprintf(stderr, "[ERROR] Could not create file for Shannon limit data: %s\n", data_filename);
        return -1;
    }

    // 寫入表頭 (X 軸: 碼率 R, Y 軸: S/N dB)
    // 提供兩組 Y 軸數據供對照：256QAM 專屬容量 (Col 2) 與 無約束理論極限 (Col 3)
    fprintf(data_file, "# Code_Rate_R\t256QAM_S/N(dB)\tUnconstrained_S/N(dB)\n");

    // 確保 256QAM 的 MI 查表已經載入
    if (!g_qam256_mi_table.is_loaded || g_qam256_mi_table.num_records == 0)
    {
        fprintf(stderr, "[ERROR] QAM256 MI table not loaded. Cannot generate 256QAM limit.\n");
        fclose(data_file);
        return -1;
    }

    // 遍歷 256QAM 查表中的每一個記錄，計算對應的 R 與 S/N
    for (int i = 0; i < g_qam256_mi_table.num_records; ++i)
    {
        // 1. 獲取未編碼的 Eb/N0 (dB) (CSV 的第一欄)
        double ebn0_uncoded_db = g_qam256_mi_table.records[i].ebn0_db;

        // 2. 計算總互信息 (BICM Capacity)
        // 由於 256QAM 有 8 個 bit channels，其中 I/Q 是對稱的 (b0/b1, b2/b3...)
        // 總 MI = 2 * (MI_b0b1 + MI_b2b3 + MI_b4b5 + MI_b6b7)
        double mi_total = 2.0 * (g_qam256_mi_table.records[i].mi[0] +
                                 g_qam256_mi_table.records[i].mi[1] +
                                 g_qam256_mi_table.records[i].mi[2] +
                                 g_qam256_mi_table.records[i].mi[3]);

        // 3. 計算對應的碼率 R (每個 256QAM 符號 8 bits)
        double R = mi_total / 8.0;

        // 過濾掉極端值，保持曲線繪製穩定
        if (R < 0.001 || R > 0.9999)
            continue;

        // 4. 計算 256QAM 的物理 S/N (dB)
        // Es/N0(dB) = Eb/N0_uncoded(dB) + 10*log10(8)
        double esn0_db = ebn0_uncoded_db + 10.0 * log10(8.0);
        double esn0_linear = pow(10.0, esn0_db / 10.0);

        // 根據教授定義: S/N = Es/N0 (線性域)
        double sn_linear_256qam = esn0_linear;
        double sn_db_256qam = 10.0 * log10(sn_linear_256qam);

        // 5. [學術嚴謹] 計算無約束香農極限 (Unconstrained Shannon Limit) 的 S/N (dB)
        // 理論連續通道容量: C = log2(1 + S/N) => 8R = log2(1 + S/N) => S/N = 2^(8R) - 1
        double sn_linear_unconstrained = pow(2.0, 8.0 * R) - 1.0;
        double sn_db_unconstrained = 10.0 * log10(sn_linear_unconstrained);

        // 寫入文件 (Code_Rate_R, 256QAM_S/N_dB, Unconstrained_S/N_dB)
        fprintf(data_file, "%.6f\t%.6f\t\n", R, sn_db_256qam);
    }

    fclose(data_file);
    printf("[SHANNON_LIMIT]   > 256QAM BICM Capacity limit data saved to: %s\n", data_filename);

    return 0;
}

#endif /* SHANNON_LIMIT_H */