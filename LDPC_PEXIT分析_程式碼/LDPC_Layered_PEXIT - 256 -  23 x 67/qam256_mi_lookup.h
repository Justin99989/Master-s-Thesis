#ifndef QAM256_MI_LOOKUP_H
#define QAM256_MI_LOOKUP_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include "header.h"

#define MAX_BG_COLS 48

// =====================================================================================
// --- 資料結構定義 ---
// =====================================================================================

/**
 * @brief 儲存從 CSV 讀取單行 256QAM MI 數據的結構體 (適應 5 欄位格式)
 */
typedef struct
{
    double ebn0_db;
    double mi[4]; // 分別對應 MI_b0_b1, MI_b2_b3, MI_b4_b5, MI_b6_b7
} QAM256_MIRecord;

typedef struct
{
    QAM256_MIRecord *records;
    int num_records;
    bool is_loaded;
} QAM256_MITable;

static QAM256_MITable g_qam256_mi_table = {NULL, 0, false};

typedef struct
{
    double I_ch_base[MAX_BG_COLS];
    double overlap_ratios[MAX_BG_COLS][4];
} MI_Allocation_Result;

// =====================================================================================
// --- 查表與插值核心函式 ---
// =====================================================================================

static inline bool load_qam256_mi_table(const char *filepath)
{
    if (g_qam256_mi_table.is_loaded)
        return true;

    FILE *fp = fopen(filepath, "r");
    if (!fp)
    {
        fprintf(stderr, "[ERROR] Cannot open QAM256 MI table file: %s\n", filepath);
        return false;
    }

    int lines = 0;
    char buffer[1024];
    while (fgets(buffer, sizeof(buffer), fp))
        lines++;

    g_qam256_mi_table.records = (QAM256_MIRecord *)malloc(lines * sizeof(QAM256_MIRecord));
    if (!g_qam256_mi_table.records)
    {
        fclose(fp);
        return false;
    }
    g_qam256_mi_table.num_records = 0;

    rewind(fp);

    // [修改] 解析 5 個欄位: EbN0_db, MI1, MI2, MI3, MI4
    while (fgets(buffer, sizeof(buffer), fp))
    {
        if (strstr(buffer, "EbN0") || strstr(buffer, "Code_Rate"))
            continue; // 跳過表頭

        QAM256_MIRecord rec;
        int parsed = sscanf(buffer, "%lf,%lf,%lf,%lf,%lf",
                            &rec.ebn0_db,
                            &rec.mi[0], &rec.mi[1], &rec.mi[2], &rec.mi[3]);

        // 支援 Tab 或空格分隔的 CSV
        if (parsed != 5)
        {
            parsed = sscanf(buffer, "%lf %lf %lf %lf %lf",
                            &rec.ebn0_db,
                            &rec.mi[0], &rec.mi[1], &rec.mi[2], &rec.mi[3]);
        }

        if (parsed == 5)
        {
            g_qam256_mi_table.records[g_qam256_mi_table.num_records++] = rec;
        }
    }

    fclose(fp);
    g_qam256_mi_table.is_loaded = true;
    printf("[MI_TABLE] Loaded %d records from %s\n", g_qam256_mi_table.num_records, filepath);
    return true;
}

static inline void free_qam256_mi_table()
{
    if (g_qam256_mi_table.records)
    {
        free(g_qam256_mi_table.records);
        g_qam256_mi_table.records = NULL;
    }
    g_qam256_mi_table.num_records = 0;
    g_qam256_mi_table.is_loaded = false;
}

static inline bool get_qam256_mis(double ebn0_db, double mi_out[4])
{
    if (!g_qam256_mi_table.is_loaded || g_qam256_mi_table.num_records == 0)
        return false;

    if (ebn0_db <= g_qam256_mi_table.records[0].ebn0_db)
    {
        for (int i = 0; i < 4; i++)
            mi_out[i] = g_qam256_mi_table.records[0].mi[i];
        return true;
    }
    int last_idx = g_qam256_mi_table.num_records - 1;
    if (ebn0_db >= g_qam256_mi_table.records[last_idx].ebn0_db)
    {
        for (int i = 0; i < 4; i++)
            mi_out[i] = g_qam256_mi_table.records[last_idx].mi[i];
        return true;
    }

    int low = 0, high = last_idx;
    while (low <= high)
    {
        int mid = low + (high - low) / 2;
        if (g_qam256_mi_table.records[mid].ebn0_db == ebn0_db)
        {
            for (int i = 0; i < 4; i++)
                mi_out[i] = g_qam256_mi_table.records[mid].mi[i];
            return true;
        }
        if (g_qam256_mi_table.records[mid].ebn0_db < ebn0_db)
            low = mid + 1;
        else
            high = mid - 1;
    }

    int idx1 = high, idx2 = low;
    double x1 = g_qam256_mi_table.records[idx1].ebn0_db;
    double x2 = g_qam256_mi_table.records[idx2].ebn0_db;
    double fraction = (ebn0_db - x1) / (x2 - x1);

    for (int i = 0; i < 4; i++)
    {
        double y1 = g_qam256_mi_table.records[idx1].mi[i];
        double y2 = g_qam256_mi_table.records[idx2].mi[i];
        mi_out[i] = y1 + fraction * (y2 - y1);
    }
    return true;
}

// =====================================================================================
// --- 核心演算法：連續區間重疊算法 (Continuous Interval Overlap Algorithm) ---
// =====================================================================================

static inline void allocate_mi_to_columns(MI_Allocation_Result *result, const double *channel_scales, int n_bg_total, const double *qam256_mis)
{
    double L_total = 0.0;
    for (int j = 0; j < n_bg_total; j++)
        L_total += channel_scales[j];

    if (L_total <= 0.0)
    {
        for (int j = 0; j < n_bg_total; j++)
        {
            result->I_ch_base[j] = 0.0;
            for (int m = 0; m < 4; m++)
                result->overlap_ratios[j][m] = 0.0;
        }
        return;
    }

    double L_step = L_total / 4.0;
    double current_pos = 0.0;

    for (int j = 0; j < n_bg_total; j++)
    {
        double scale = channel_scales[j];
        result->I_ch_base[j] = 0.0;
        for (int m = 0; m < 4; m++)
            result->overlap_ratios[j][m] = 0.0;

        if (scale <= 1e-6)
            continue;

        double L_start = current_pos;
        double L_end = current_pos + scale;
        double integral = 0.0;

        for (int m = 0; m < 4; m++)
        {
            double seg_start = m * L_step;
            double seg_end = (m + 1) * L_step;
            double overlap_start = (L_start > seg_start) ? L_start : seg_start;
            double overlap_end = (L_end < seg_end) ? L_end : seg_end;

            if (overlap_start < overlap_end)
            {
                double overlap_len = overlap_end - overlap_start;
                integral += overlap_len * qam256_mis[m];
                result->overlap_ratios[j][m] = overlap_len / scale;
            }
        }
        result->I_ch_base[j] = integral / scale;
        current_pos = L_end;
    }
}

// =====================================================================================
// --- 終端機格式化輸出 ---
// =====================================================================================

/**
 * @brief [修改] 將 MI 分配的詳細結果印出，並明確區分 System Eb/N0 與 CSV Uncoded Eb/N0
 */
static inline void print_mi_allocation_map(const double *channel_scales, const MI_Allocation_Result *result,
                                           int n_bg_total, double ebn0_system_db, double ebn0_uncoded_db, const double *qam256_mis)
{
    // printf("\n============================================================================================================\n");
    // printf("--- MI Allocation Map for 256QAM ---\n");
    // printf("  > [1] System Threshold Eb/N0 (Coded)   = %8.4f dB (System performance limits found by PEXIT)\n", ebn0_system_db);
    // printf("  > [2] CSV Lookup Eb/N0       (Uncoded) = %8.4f dB Please find the information for this line in the CSV file!\n", ebn0_uncoded_db);
    // printf("  ------------------------------------------------------------------------------------------------------\n");
    // printf("  > Found CSV MIs: MI_1(b0b1) = %.9f, MI_2(b2b3) = %.9f\n", qam256_mis[0], qam256_mis[1]);
    // printf("                   MI_3(b4b5) = %.9f, MI_4(b6b7) = %.9f\n", qam256_mis[2], qam256_mis[3]);
    // printf("============================================================================================================\n");
    // printf("| Col Index | Scale |  Overlap MI_1  |  Overlap MI_2  |  Overlap MI_3  |  Overlap MI_4  | Base Avg MI (I_ch)|\n");
    // printf("|-----------|-------|----------------|----------------|----------------|----------------|-------------------|\n");
    // for (int j = 0; j < n_bg_total; j++)
    // {
    //     if (channel_scales[j] < 1e-6)
    //     {
    //         if (j < 2)
    //         {
    //             printf("| %2d (Punc)| 0.000 |      0.00%%     |      0.00%%     |      0.00%%     |      0.00%%     |     0.000000      |\n", j);
    //         }
    //         else
    //         {
    //             printf("| %2d        | 0.000 |      0.00%%     |      0.00%%     |      0.00%%     |      0.00%%     |     0.000000      |\n", j);
    //         }
    //     }
    //     else
    //     {
    //         char label[20];
    //         if (channel_scales[j] >= 0.999999)
    //         {
    //             snprintf(label, sizeof(label), "%2d       ", j);
    //         }
    //         else
    //         {
    //             snprintf(label, sizeof(label), "%2d (Part)", j);
    //         }
    //         printf("| %s| %.3f |    %7.2f%%   |    %7.2f%%   |    %7.2f%%   |    %7.2f%%   |     %.6f      |\n",
    //                label, channel_scales[j],
    //                result->overlap_ratios[j][0] * 100.0,
    //                result->overlap_ratios[j][1] * 100.0,
    //                result->overlap_ratios[j][2] * 100.0,
    //                result->overlap_ratios[j][3] * 100.0,
    //                result->I_ch_base[j]);
    //     }
    // }
    //printf("============================================================================================================\n\n");
}

#endif /* QAM256_MI_LOOKUP_H */