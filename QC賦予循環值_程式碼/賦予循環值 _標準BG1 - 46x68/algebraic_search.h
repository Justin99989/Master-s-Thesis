#ifndef ALGEBRAIC_SEARCH_H
#define ALGEBRAIC_SEARCH_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include <float.h>
#include <math.h>
#include <time.h>

#include "algebra_utils.h"
#include "wanc.h"

/*
 * 本檔案負責：
 *   1) 使用 GRASP (Greedy Randomized Adaptive Search Procedure)
 *   2) 結合 WANC 指標與快速 DFS (預先枚舉的 BaseCycleSet)
 *   3) (新增) Fine-Tuning: 針對關鍵邊進行 0~383 全域搜尋
 */

/* ========================================================================== */
/*  GRASP 相關參數                                                            */
/* ========================================================================== */
#define GRASP_TOP_K_CANDIDATES 25     /* RCL: 每一行保留 WANC 最小的前 K 個候選 */
#define LOCAL_SEARCH_MAX_PASSES 8     /* local search 最大迭代次數 */
#define LOCAL_SEARCH_TRIES_PER_ROW 33 /* 每一 row 嘗試替換 T_cc row 的次數 */

/* ======================================================================== */
/*  內部工具函數                                                             */
/* ======================================================================== */

/* 判斷某一個 row 是否存在「非固定且 B=1」的位置 */
static inline bool row_has_flexible_position(const uint8_t *const *B, int row, int n)
{
    if (!B || row < 0 || n <= 0 || !B[row])
        return false;
    for (int j = 0; j < n; ++j)
    {
        if (B[row][j] == 1 && !is_fixed_exponent_position(row, j))
            return true;
    }
    return false;
}

/*
 * 快速計算 WANC (使用預先枚舉好的 Cycles)
 * 這是搜索過程中最頻繁呼叫的函式
 */
static inline double calculate_wanc_from_pre_enumerated_cycles(
    const int *const *P, const BaseCycleSet *cycles, const int *Z_set, int num_Z,
    const double *w_c, int num_w_c, const double *w_z)
{
    if (!P || !cycles || !Z_set || !w_c || !w_z || num_Z <= 0)
        return -1.0;

    double total_wanc = 0.0;

    // 為了極致效能，這裡我們不重新 allocate N_cycle，而是直接累加 score
    // Score = sum( w_z[z] * sum( w_c[len] * count ) )

    for (int zi = 0; zi < num_Z; ++zi)
    {
        int Z = Z_set[zi];
        if (Z <= 0)
            continue;

        double current_z_score = 0.0;

        for (int idx = 0; idx < cycles->count; ++idx)
        {
            const BaseCyclePattern *c = &cycles->data[idx];
            int type_idx = c->half_len - 2; // L=4 -> 0, L=6 -> 1

            if (type_idx >= 0 && type_idx < num_w_c)
            {
                // 使用 wanc.h 提供的閉合檢查
                if (base_cycle_is_exponent_closed(P, c, Z))
                {
                    current_z_score += w_c[type_idx];
                }
            }
        }

        total_wanc += w_z[zi] * current_z_score;
    }
    return total_wanc;
}

/* ======================================================================== */
/*  Local Search：在既有解附近做微調                                         */
/* ======================================================================== */
static inline void local_search_refine(int **P, const BaseCycleSet *cycles, const uint8_t *const *B, int m, int n,
                                       const int *const *T_cc, int Nt_rows, const int *Z_set, int num_Z,
                                       const double *w_c, int num_w_c, const double *w_z,
                                       int *row2tcc, double *best_wanc)
{
    printf("[LocalSearch] Start. Base WANC = %.6f\n", *best_wanc);

// 簡單的隨機數生成器封裝
#define MY_RAND_DOUBLE() ((double)rand() / (double)RAND_MAX)

    for (int pass = 0; pass < LOCAL_SEARCH_MAX_PASSES; ++pass)
    {
        bool improved_in_pass = false;

        for (int i = 0; i < m; ++i)
        {
            if (!row_has_flexible_position(B, i, n))
                continue;

            int old_tcc_idx = row2tcc[i];

            // 備份 Row i
            int *row_backup = (int *)malloc(n * sizeof(int));
            memcpy(row_backup, P[i], n * sizeof(int));

            int best_cand = -1;
            double best_w_row = *best_wanc;

            for (int trial = 0; trial < LOCAL_SEARCH_TRIES_PER_ROW; ++trial)
            {
                int cand_tcc = (int)(MY_RAND_DOUBLE() * Nt_rows);
                if (cand_tcc < 0 || cand_tcc >= Nt_rows || cand_tcc == old_tcc_idx)
                    continue;

                apply_row_from_tcc(P, T_cc, B, i, cand_tcc, n);
                double w = calculate_wanc_from_pre_enumerated_cycles((const int *const *)P, cycles, Z_set, num_Z, w_c, num_w_c, w_z);

                if (w < best_w_row)
                {
                    best_w_row = w;
                    best_cand = cand_tcc;
                }
            }

            if (best_cand != -1)
            {
                // 採用更好的
                apply_row_from_tcc(P, T_cc, B, i, best_cand, n);
                *best_wanc = best_w_row;
                row2tcc[i] = best_cand;
                improved_in_pass = true;
                free(row_backup);
            }
            else
            {
                // 還原
                memcpy(P[i], row_backup, n * sizeof(int));
                free(row_backup);
            }
        }

        if (!improved_in_pass)
            break;
        printf("[LocalSearch] Pass %d improved WANC to %.6f\n", pass + 1, *best_wanc);
    }
    printf("[LocalSearch] Done. Final WANC = %.6f\n", *best_wanc);
}

/* ======================================================================== */
/*  Fine-Tuning: 針對關鍵位置進行 0~383 全域搜尋                            */
/* ======================================================================== */

typedef struct
{
    int r;
    int c;
    int score; // 參與短環的次數
} EdgeScore;

// 排序用比較函式 (由大到小)
static int compare_edge_score(const void *a, const void *b)
{
    return ((EdgeScore *)b)->score - ((EdgeScore *)a)->score;
}

/*
 * 智慧型全域搜尋微調函式
 * - 找出參與最多短環的邊
 * - 對這些邊進行 0~383 的暴力搜尋
 */
static inline void fine_tune_exponent_matrix_exhaustive(
    int **P, const BaseCycleSet *cycles, const uint8_t *const *B, int m, int n,
    const int *Z_set, int num_Z,
    const double *w_c, int num_w_c, const double *w_z,
    int max_edges_to_tune)
{
    printf("\n[FineTune] Starting Exhaustive Search (0~383)...\n");

    // 1. 計算目前的 WANC
    double current_wanc = calculate_wanc_from_pre_enumerated_cycles(
        (const int *const *)P, cycles, Z_set, num_Z, w_c, num_w_c, w_z);
    printf("[FineTune] Initial WANC: %.6f\n", current_wanc);

    // 2. 找出 "戰犯" (參與 L4/L6 最多的邊)
    int **edge_counts = alloc_int_mat(m, n);
    if (!edge_counts)
    {
        fprintf(stderr, "[FineTune] Memory allocation failed.\n");
        return;
    }
    for (int i = 0; i < m; ++i)
        memset(edge_counts[i], 0, n * sizeof(int));

    // 使用 wanc.h 新增的統計功能
    count_short_cycle_participation((const int *const *)P, cycles, Z_set, num_Z, edge_counts);

    // 將所有可調整的邊放入列表
    EdgeScore *candidates = (EdgeScore *)malloc((size_t)m * (size_t)n * sizeof(EdgeScore));
    if (!candidates)
    {
        free_tcc_table(edge_counts, m);
        return;
    }

    int cand_count = 0;
    for (int i = 0; i < m; ++i)
    {
        for (int j = 0; j < n; ++j)
        {
            // 排除固定區塊與無邊位置 (P[i][j] == -1 表示原本 BG 沒有邊)
            if (P[i][j] == -1 || is_fixed_exponent_position(i, j))
                continue;

            candidates[cand_count].r = i;
            candidates[cand_count].c = j;
            candidates[cand_count].score = edge_counts[i][j];
            cand_count++;
        }
    }
    free_tcc_table(edge_counts, m); // 釋放計數矩陣

    // 依據分數排序 (優先處理問題最大的邊)
    qsort(candidates, (size_t)cand_count, sizeof(EdgeScore), compare_edge_score);

    // 3. 開始微調
    int limit = (max_edges_to_tune < cand_count) ? max_edges_to_tune : cand_count;
    int Z_max = 384; // 設定最大搜尋範圍 (0 ~ 383)

    printf("[FineTune] Tuning top %d problematic edges out of %d candidates...\n", limit, cand_count);
    if (cand_count > 0)
    {
        printf("[FineTune] Max edge score: %d (at r=%d, c=%d)\n",
               candidates[0].score, candidates[0].r, candidates[0].c);
    }

    clock_t t_start = clock();
    int improved_count = 0;

    for (int k = 0; k < limit; ++k)
    {
        int r = candidates[k].r;
        int c = candidates[k].c;
        int original_val = P[r][c];

        // 注意：即使 score 為 0，修改這個值也可能幫助消除 L8 環，或者避免潛在問題
        // 故我們對前 limit 個邊都進行嘗試

        double best_local_wanc = current_wanc;
        int best_val = original_val;
        bool found_better = false;

        // --- 全域遍歷 0 ~ 383 ---
        for (int v = 0; v < Z_max; ++v)
        {
            if (v == original_val)
                continue;

            P[r][c] = v; // 試填

            // 計算新分數 (檢查所有 Z)
            double w = calculate_wanc_from_pre_enumerated_cycles(
                (const int *const *)P, cycles, Z_set, num_Z, w_c, num_w_c, w_z);

            if (w < best_local_wanc)
            {
                best_local_wanc = w;
                best_val = v;
                found_better = true;
            }
        }

        // 決策：是否採納新值
        if (found_better)
        {
            P[r][c] = best_val;
            current_wanc = best_local_wanc;
            improved_count++;
            // 選擇性印出：若分數下降明顯可印出
            // printf("[FineTune] Edge (%d, %d) updated: %d -> %d, WANC: %.6f\n", r, c, original_val, best_val, current_wanc);
        }
        else
        {
            P[r][c] = original_val; // 還原
        }

        // 每處理 50 條邊回報一次進度
        if ((k + 1) % 50 == 0 || k == limit - 1)
        {
            double elapsed = (double)(clock() - t_start) / CLOCKS_PER_SEC;
            printf("[FineTune] Processed %d/%d edges. Improved: %d. WANC: %.6f. Time: %.1fs\n",
                   k + 1, limit, improved_count, current_wanc, elapsed);
        }
    }

    free(candidates);
    printf("[FineTune] Completed. Final WANC: %.6f\n", current_wanc);
}

/* ======================================================================== */
/*  GRASP 主程序                                                            */
/* ======================================================================== */
static inline bool search_exponent_matrix_grasp(
    int **P, const uint8_t *const *B, int m, int n,
    const int *const *T_cc, int Nt_rows, int Nt_cols,
    const int *Z_set, int num_Z, const double *w_c, int num_w_c, const double *w_z,
    const int (*fixed_b_block)[4])
{
    if (!P || !B || !T_cc || !Z_set)
        return false;

    printf("[GRASP] Start search (m=%d, n=%d)...\n", m, n);
    clock_t t_start = clock();

    // 1. 預先枚舉 Base Cycles (使用新的快速 DFS)
    BaseCycleSet cycles;
    init_base_cycle_set(&cycles);
    // 這裡我們搜尋長度 8，對應 Algorithm 2 的需求
    enumerate_base_cycles(B, m, n, MAX_CYCLE_LEN_TO_CHECK, &cycles);

    if (cycles.count == 0)
    {
        printf("[GRASP] Warning: No base cycles found (girth > 8?).\n");
    }
    else
    {
        printf("[GRASP] Pre-enumerated %d cycles.\n", cycles.count);
    }

    // 2. 初始化矩陣
    init_exponent_matrix_with_fixed_blocks(P, B, m, n, fixed_b_block);

    int *row2tcc = (int *)malloc((size_t)m * sizeof(int));
    for (int i = 0; i < m; ++i)
        row2tcc[i] = -1;

    // 3. Constructive Phase
    for (int i = 0; i < m; ++i)
    {
        if (!row_has_flexible_position(B, i, n))
            continue;

        int cand_indices[GRASP_TOP_K_CANDIDATES];
        double cand_scores[GRASP_TOP_K_CANDIDATES];
        int cand_count = 0;

        // 為了效能，我們只從 T_cc 中隨機抽樣一部分，或者遍歷全部 (如果 Nt_rows 不大)
        // 這裡假設 T_cc ~ 741 行，遍歷是可以的
        for (int r = 0; r < Nt_rows; ++r)
        {
            apply_row_from_tcc(P, T_cc, B, i, r, n);
            double w = calculate_wanc_from_pre_enumerated_cycles((const int *const *)P, &cycles, Z_set, num_Z, w_c, num_w_c, w_z);

            // 維護 Top-K 列表
            if (cand_count < GRASP_TOP_K_CANDIDATES)
            {
                cand_indices[cand_count] = r;
                cand_scores[cand_count] = w;
                cand_count++;
            }
            else
            {
                // 找出目前最差的替換掉
                int worst_idx = 0;
                double worst_val = cand_scores[0];
                for (int k = 1; k < cand_count; ++k)
                {
                    if (cand_scores[k] > worst_val)
                    {
                        worst_val = cand_scores[k];
                        worst_idx = k;
                    }
                }
                if (w < worst_val)
                {
                    cand_indices[worst_idx] = r;
                    cand_scores[worst_idx] = w;
                }
            }
        }

        // 隨機選一個
        int choice = rand() % cand_count;
        int chosen_tcc = cand_indices[choice];
        apply_row_from_tcc(P, T_cc, B, i, chosen_tcc, n);
        row2tcc[i] = chosen_tcc;

        if (i % 5 == 0)
            printf("."); // Progress bar
    }
    printf("\n[GRASP] Construction done.\n");

    // 4. 計算初始 WANC
    double initial_wanc = calculate_wanc_from_pre_enumerated_cycles((const int *const *)P, &cycles, Z_set, num_Z, w_c, num_w_c, w_z);

    // 5. Local Search
    local_search_refine(P, &cycles, B, m, n, T_cc, Nt_rows, Z_set, num_Z, w_c, num_w_c, w_z, row2tcc, &initial_wanc);

    free(row2tcc);
    free_base_cycle_set(&cycles);

    printf("[GRASP] Finished. WANC=%.6f, Time=%.3fs\n", initial_wanc, (double)(clock() - t_start) / CLOCKS_PER_SEC);
    return true;
}

#endif /* ALGEBRAIC_SEARCH_H */