#ifndef ALGEBRAIC_SEARCH_H
#define ALGEBRAIC_SEARCH_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include <float.h>
#include <math.h>
#include <time.h>
#include <omp.h>  /* OpenMP */

#include "algebra_utils.h"
#include "wanc.h"

/*
 * 本檔案負責：
 *   1) GRASP: 初步建構
 *   2) Fine-Tuning (Three-Stage Strategy):
 *      - Phase 1: Global Tuning (Open)
 *      - Phase 2: Kernel Tuning (Iterative, Focused on Kernel + Virtual Col)
 *      - Phase 3: Extension Tuning (Global score, Kernel Locked)
 */

/* ========================================================================== */
/*  參數設定                                                                  */
/* ========================================================================== */
#define GRASP_TOP_K_CANDIDATES 24
#define LOCAL_SEARCH_MAX_PASSES 10
#define LOCAL_SEARCH_TRIES_PER_ROW 50

/* ======================================================================== */
/*  工具函數                                                                 */
/* ======================================================================== */

static inline bool row_has_flexible_position(const uint8_t *const *B, int row, int n)
{
    if (!B || row < 0 || n <= 0 || !B[row]) return false;
    for (int j = 0; j < n; ++j) {
        if (B[row][j] == 1 && !is_fixed_exponent_position(row, j)) return true;
    }
    return false;
}

/* 
 * [標準版] 全域 WANC 計算
 * max_len_limit: GRASP 用 6，Fine-Tuning 用 8
 */
static inline double calculate_wanc_from_pre_enumerated_cycles(
    const int *const *P, const BaseCycleSet *cycles, const int *Z_set, int num_Z,
    const double *w_c, int num_w_c, const double *w_z,
    int max_len_limit) 
{
    if (!P || !cycles || !Z_set || !w_c || !w_z || num_Z <= 0) return -1.0;

    double total_wanc = 0.0;
    
    for (int zi = 0; zi < num_Z; ++zi)
    {
        int Z = Z_set[zi];
        if (Z <= 0) continue;

        double current_z_score = 0.0;
        
        for (int idx = 0; idx < cycles->count; ++idx)
        {
            const BaseCyclePattern *c = &cycles->data[idx];
            
            if (c->length > max_len_limit) continue;

            int type_idx = c->half_len - 2;
            if (type_idx >= 0 && type_idx < num_w_c)
            {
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

/* 
 * [Phase 2 專用] Kernel WANC 計算
 * 只計算 "所有節點都在 Rows 0-3 範圍內" 的環
 * 忽略所有經過 Extension (Row >= 4) 的環
 */
static inline double calculate_wanc_kernel_only(
    const int *const *P, const BaseCycleSet *cycles, const int *Z_set, int num_Z,
    const double *w_c, int num_w_c, const double *w_z,
    int max_len_limit) 
{
    double total_wanc = 0.0;
    int kernel_row_limit = 4; // 5G Kernel Rows

    for (int zi = 0; zi < num_Z; ++zi)
    {
        int Z = Z_set[zi];
        if (Z <= 0) continue;

        double current_z_score = 0.0;
        
        for (int idx = 0; idx < cycles->count; ++idx)
        {
            const BaseCyclePattern *c = &cycles->data[idx];
            if (c->length > max_len_limit) continue;

            // ★★★ 檢查環是否完全在 Kernel 內 ★★★
            bool inside_kernel = true;
            for(int k=0; k < c->half_len; ++k) {
                if (c->rows[k] >= kernel_row_limit) {
                    inside_kernel = false;
                    break;
                }
            }
            if (!inside_kernel) continue; // 環跑出去了，忽略

            int type_idx = c->half_len - 2;
            if (type_idx >= 0 && type_idx < num_w_c)
            {
                if (base_cycle_is_exponent_closed(P, c, Z))
                {
                    // 在 Kernel 優化階段，給予極大權重
                    double penalty = 1.0; 
                    current_z_score += w_c[type_idx] * penalty;
                }
            }
        }
        total_wanc += w_z[zi] * current_z_score;
    }
    return total_wanc;
}

/* ======================================================================== */
/*  Local Search                                                            */
/* ======================================================================== */
static inline void local_search_refine(int **P, const BaseCycleSet *cycles, const uint8_t *const *B, int m, int n,
                                       const int *const *T_cc, int Nt_rows, const int *Z_set, int num_Z,
                                       const double *w_c, int num_w_c, const double *w_z,
                                       int *row2tcc, double *best_wanc)
{
    printf("[LocalSearch] Start. Base WANC(L6) = %.6f\n", *best_wanc);
    
    #define MY_RAND_DOUBLE() ((double)rand() / (double)RAND_MAX)

    for (int pass = 0; pass < LOCAL_SEARCH_MAX_PASSES; ++pass)
    {
        bool improved_in_pass = false;
        
        for (int i = 0; i < m; ++i)
        {
            if (!row_has_flexible_position(B, i, n)) continue;

            int old_tcc_idx = row2tcc[i];
            int *row_backup = (int *)malloc(n * sizeof(int));
            memcpy(row_backup, P[i], n * sizeof(int));

            int best_cand = -1;
            double best_w_row = *best_wanc;

            for (int trial = 0; trial < LOCAL_SEARCH_TRIES_PER_ROW; ++trial)
            {
                int cand_tcc = (int)(MY_RAND_DOUBLE() * Nt_rows);
                if (cand_tcc < 0 || cand_tcc >= Nt_rows || cand_tcc == old_tcc_idx) continue;

                apply_row_from_tcc(P, T_cc, B, i, cand_tcc, n);
                double w = calculate_wanc_from_pre_enumerated_cycles((const int *const *)P, cycles, Z_set, num_Z, w_c, num_w_c, w_z, 6);

                if (w < best_w_row) {
                    best_w_row = w;
                    best_cand = cand_tcc;
                }
            }

            if (best_cand != -1) {
                apply_row_from_tcc(P, T_cc, B, i, best_cand, n);
                *best_wanc = best_w_row;
                row2tcc[i] = best_cand;
                improved_in_pass = true;
                free(row_backup); 
            } else {
                memcpy(P[i], row_backup, n * sizeof(int));
                free(row_backup);
            }
        }
        if (!improved_in_pass) break;
    }
    printf("[LocalSearch] Done. Final WANC(L6) = %.6f\n", *best_wanc);
}

/* ======================================================================== */
/*  Fine-Tuning 輔助結構                                                     */
/* ======================================================================== */

typedef struct {
    int r, c, score;
} EdgeScore;

static int compare_edge_score(const void *a, const void *b) {
    return ((EdgeScore *)b)->score - ((EdgeScore *)a)->score;
}

/* ======================================================================== */
/*  Phase 1 & 3: 全域微調 (可選鎖定 Kernel)                                  */
/* ======================================================================== */
static inline void fine_tune_exponent_matrix_exhaustive(
    int **P, const BaseCycleSet *cycles, const uint8_t *const *B, int m, int n,
    const int *Z_set, int num_Z, 
    const double *w_c, int num_w_c, const double *w_z,
    int max_edges_to_tune,
    bool lock_kernel) // [NEW] Phase 3 用於鎖定 Kernel
{
    if (lock_kernel) printf("\n[FineTune-Global] Starting (Kernel Locked)...\n");
    else             printf("\n[FineTune-Global] Starting (Full Tuning)...\n");

    int tuning_depth = 8;
    double current_wanc = calculate_wanc_from_pre_enumerated_cycles(
        (const int *const *)P, cycles, Z_set, num_Z, w_c, num_w_c, w_z, tuning_depth);
    printf("  Initial Global WANC(L%d): %.6f\n", tuning_depth, current_wanc);

    int **edge_counts = alloc_int_mat(m, n);
    for(int i=0; i<m; ++i) memset(edge_counts[i], 0, n * sizeof(int));
    count_short_cycle_participation((const int *const *)P, cycles, Z_set, num_Z, edge_counts);

    EdgeScore *candidates = (EdgeScore *)malloc((size_t)m * n * sizeof(EdgeScore));
    int cand_count = 0;
    for(int i=0; i<m; ++i) {
        for(int j=0; j<n; ++j) {
            if (P[i][j] == -1 || is_fixed_exponent_position(i, j)) continue;
            
            // [Phase 3] 如果鎖定 Kernel 且此邊在 Row 0-3，跳過不加入候選
            // 注意：這裡會鎖定包含 Virtual Column (Col 67) 在內的整個 Kernel Row
            if (lock_kernel && i < 4) continue;

            candidates[cand_count++] = (EdgeScore){i, j, edge_counts[i][j]};
        }
    }
    free_tcc_table(edge_counts, m);
    qsort(candidates, cand_count, sizeof(EdgeScore), compare_edge_score);

    int limit = (max_edges_to_tune < cand_count) ? max_edges_to_tune : cand_count;
    int Z_max = 384; 
    
    printf("  Tuning top %d edges. OpenMP Threads: %d\n", limit, omp_get_max_threads());
    
    clock_t t_start = clock();
    int improved_count = 0;

    for (int k = 0; k < limit; ++k)
    {
        int r = candidates[k].r;
        int c = candidates[k].c;
        int original_val = P[r][c];
        
        double global_best_wanc = current_wanc;
        int global_best_val = original_val;

        #pragma omp parallel
        {
            int **P_local = alloc_int_mat(m, n);
            copy_int_mat_fast(P_local, (const int *const *)P, m, n);

            double local_best_wanc = DBL_MAX;
            int local_best_val = -1;

            #pragma omp for nowait
            for (int v = 0; v < Z_max; ++v)
            {
                if (v == original_val) continue;
                P_local[r][c] = v;
                double w = calculate_wanc_from_pre_enumerated_cycles(
                    (const int *const *)P_local, cycles, Z_set, num_Z, w_c, num_w_c, w_z, tuning_depth);
                
                if (w < local_best_wanc) {
                    local_best_wanc = w;
                    local_best_val = v;
                }
            }

            #pragma omp critical
            {
                if (local_best_wanc < global_best_wanc) {
                    global_best_wanc = local_best_wanc;
                    global_best_val = local_best_val;
                }
            }
            free_int_mat(P_local, m);
        }

        if (global_best_val != original_val) {
            P[r][c] = global_best_val;
            current_wanc = global_best_wanc;
            improved_count++;
        }

        if ((k+1) % 50 == 0 || k == limit - 1) {
            double elapsed = (double)(clock() - t_start) / CLOCKS_PER_SEC;
            printf("  Processed %d/%d edges. Improved: %d. WANC: %.6f. Time: %.1fs\n", 
                   k+1, limit, improved_count, current_wanc, elapsed);
        }
    }
    free(candidates);
    printf("  Global Tuning Done. Final WANC: %.6f\n", current_wanc);
}

/* ======================================================================== */
/*  Phase 2: 核心區域重複轟炸 (Kernel Iterative Tuning)                      */
/* ======================================================================== */
static inline void fine_tune_kernel_iterative(
    int **P, const BaseCycleSet *cycles, const uint8_t *const *B, 
    int m, int n,
    const int *Z_set, int num_Z, 
    const double *w_c, int num_w_c, const double *w_z,
    int repeat_times)
{
    printf("\n[FineTune-Kernel] Starting Phase 2 (Target: Rows 0-3, Repeat: %d)...\n", repeat_times);
    
    int tuning_depth = 8;
    // 使用 Kernel 專用評分
    double current_k_wanc = calculate_wanc_kernel_only(
        (const int *const *)P, cycles, Z_set, num_Z, w_c, num_w_c, w_z, tuning_depth);
    
    printf("  Initial Kernel-Only WANC(L%d): %.6f\n", tuning_depth, current_k_wanc);

    int Z_max = 384;

    for (int iter = 0; iter < repeat_times; ++iter)
    {
        printf("  >>> Kernel Iteration %d/%d <<<\n", iter + 1, repeat_times);

        // 1. 抓戰犯 (基於 Kernel-Only 的分數可能更好，但使用全域統計來抓最嚴重的 Kernel 邊也行)
        // 這裡我們抓全域戰犯，但篩選出屬於 Kernel 的部分
        int **edge_counts = alloc_int_mat(m, n);
        for(int i=0; i<m; ++i) memset(edge_counts[i], 0, n * sizeof(int));
        count_short_cycle_participation((const int *const *)P, cycles, Z_set, num_Z, edge_counts);

        EdgeScore *candidates = (EdgeScore *)malloc((size_t)m * n * sizeof(EdgeScore));
        int cand_count = 0;
        
        // ★★★ 關鍵修改：只選取 Kernel 相關的 Columns (含 Col 67) ★★★
        // Kernel Rows: 0~3
        // Kernel Cols: 0~25 (標準) + 67 (Virtual)
        for(int i=0; i<4; ++i) { 
            for(int j=0; j<n; ++j) {
                // 檢查是否為 Kernel 的 Column
                bool is_kernel_col = (j < 26) || (j == 67);
                if (!is_kernel_col) continue;

                if (P[i][j] == -1 || is_fixed_exponent_position(i, j)) continue;
                
                candidates[cand_count++] = (EdgeScore){i, j, edge_counts[i][j]};
            }
        }
        free_tcc_table(edge_counts, m);
        qsort(candidates, cand_count, sizeof(EdgeScore), compare_edge_score);

        // 2. 對 Kernel 內所有可能出問題的邊進行微調
        int limit = (cand_count < 200) ? cand_count : 200; 
        
        clock_t t_iter_start = clock();
        int improved_count = 0;

        for (int k = 0; k < limit; ++k)
        {
            int r = candidates[k].r;
            int c = candidates[k].c;
            int original_val = P[r][c];
            
            double global_best_wanc = current_k_wanc;
            int global_best_val = original_val;

            #pragma omp parallel
            {
                int **P_local = alloc_int_mat(m, n);
                copy_int_mat_fast(P_local, (const int *const *)P, m, n);

                double local_best_wanc = DBL_MAX;
                int local_best_val = -1;

                #pragma omp for nowait
                for (int v = 0; v < Z_max; ++v)
                {
                    if (v == original_val) continue;
                    P_local[r][c] = v;
                    
                    // ★★★ 使用 Kernel-Only 評分 ★★★
                    double w = calculate_wanc_kernel_only(
                        (const int *const *)P_local, cycles, Z_set, num_Z, w_c, num_w_c, w_z, tuning_depth);
                    
                    if (w < local_best_wanc) {
                        local_best_wanc = w;
                        local_best_val = v;
                    }
                }

                #pragma omp critical
                {
                    if (local_best_wanc < global_best_wanc) {
                        global_best_wanc = local_best_wanc;
                        global_best_val = local_best_val;
                    }
                }
                free_int_mat(P_local, m);
            }

            if (global_best_val != original_val) {
                P[r][c] = global_best_val;
                current_k_wanc = global_best_wanc;
                improved_count++;
            }
        }
        free(candidates);
        
        double elapsed = (double)(clock() - t_iter_start) / CLOCKS_PER_SEC;
        printf("  Iter %d Done. Improved: %d. Kernel WANC: %.6f. Time: %.1fs\n", 
               iter+1, improved_count, current_k_wanc, elapsed);
        
        if (current_k_wanc == 0.0) {
            printf("  Kernel WANC reached 0.0! Stopping Phase 2 early.\n");
            break;
        }
    }
    printf("[FineTune-Kernel] Phase 2 Completed.\n");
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
    if (!P || !B || !T_cc || !Z_set) return false;

    printf("[GRASP] Start search (m=%d, n=%d) using OpenMP (Threads: %d)...\n", 
           m, n, omp_get_max_threads());
    clock_t t_start = clock();

    BaseCycleSet cycles;
    init_base_cycle_set(&cycles);
    enumerate_base_cycles(B, m, n, MAX_CYCLE_LEN_TO_CHECK, &cycles);
    
    if (cycles.count == 0) printf("[GRASP] Warning: No base cycles found.\n");
    else printf("[GRASP] Pre-enumerated %d cycles.\n", cycles.count);

    init_exponent_matrix_with_fixed_blocks(P, B, m, n, fixed_b_block);

    int *row2tcc = (int *)malloc((size_t)m * sizeof(int));
    for(int i=0; i<m; ++i) row2tcc[i] = -1;

    // --- Constructive Phase ---
    for (int i = 0; i < m; ++i)
    {
        if (!row_has_flexible_position(B, i, n)) continue;

        double *all_scores = (double *)malloc((size_t)Nt_rows * sizeof(double));
        
        #pragma omp parallel
        {
            int **P_local = alloc_int_mat(m, n);
            copy_int_mat_fast(P_local, (const int *const *)P, m, n);

            #pragma omp for schedule(dynamic)
            for (int r = 0; r < Nt_rows; ++r)
            {
                apply_row_from_tcc(P_local, T_cc, B, i, r, n);
                // GRASP: 只看 L6
                all_scores[r] = calculate_wanc_from_pre_enumerated_cycles(
                    (const int *const *)P_local, &cycles, Z_set, num_Z, w_c, num_w_c, w_z, 6);
            }
            free_tcc_table(P_local, m);
        }

        int cand_indices[GRASP_TOP_K_CANDIDATES];
        double cand_scores[GRASP_TOP_K_CANDIDATES];
        int cand_count = 0;

        for(int r = 0; r < Nt_rows; ++r) {
            double w = all_scores[r];
            if(w < 0) continue; 

            if (cand_count < GRASP_TOP_K_CANDIDATES) {
                cand_indices[cand_count] = r;
                cand_scores[cand_count] = w;
                cand_count++;
            } else {
                int worst_idx = 0;
                double worst_val = cand_scores[0];
                for(int k=1; k<cand_count; ++k) {
                    if(cand_scores[k] > worst_val) { worst_val = cand_scores[k]; worst_idx = k; }
                }
                if(w < worst_val) {
                    cand_indices[worst_idx] = r;
                    cand_scores[worst_idx] = w;
                }
            }
        }
        free(all_scores);
        
        int choice = rand() % cand_count;
        int chosen_tcc = cand_indices[choice];
        apply_row_from_tcc(P, T_cc, B, i, chosen_tcc, n);
        row2tcc[i] = chosen_tcc;
        
        if (i % 5 == 0) printf("."); 
    }
    printf("\n[GRASP] Construction done.\n");

    double initial_wanc = calculate_wanc_from_pre_enumerated_cycles(
        (const int *const *)P, &cycles, Z_set, num_Z, w_c, num_w_c, w_z, 6);
    
    local_search_refine(P, &cycles, B, m, n, T_cc, Nt_rows, Z_set, num_Z, w_c, num_w_c, w_z, row2tcc, &initial_wanc);

    free(row2tcc);
    free_base_cycle_set(&cycles);
    
    printf("[GRASP] Finished. WANC(L6)=%.6f, Time=%.3fs\n", initial_wanc, (double)(clock()-t_start)/CLOCKS_PER_SEC);
    return true;
}

#endif /* ALGEBRAIC_SEARCH_H */