#ifndef ALGEBRAIC_SEARCH_H
#define ALGEBRAIC_SEARCH_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include <float.h>
#include <math.h>
#include <time.h>
#include <omp.h>

#include "algebra_utils.h"
#include "wanc.h"

#define GRASP_TOP_K_CANDIDATES 24
#define LOCAL_SEARCH_MAX_PASSES 5
#define LOCAL_SEARCH_TRIES_PER_ROW 32

/* ======================================================================== */
/*  輔助函數：家族基因連動                                                   */
/* ======================================================================== */

static inline bool family_has_flexible_position(
    int fam, const int *family_map, bool const *const *is_fixed, 
    const uint8_t *const *B_final, int m, int n) 
{
    for (int r = 0; r < m; ++r) {
        if (family_map[r] == fam) {
            for (int c = 0; c < n; ++c) {
                if (B_final[r][c] == 1 && !is_fixed[r][c]) return true;
            }
        }
    }
    return false;
}

/* ======================================================================== */
/*  多碼率聯合評分 (Joint WANC Evaluation)                                   */
/* ======================================================================== */

static inline double calculate_joint_wanc(
    const int *const *P_mother, 
    const SubmatrixSet *sub_set,
    const BaseCycleSet *cycles_history,
    const int *Z_set, int num_Z,
    const double *w_c, int num_w_c, const double *w_z,
    int max_len_limit,
    const double *stage_weights,
    int active_stage_only)
{
    double total_joint_wanc = 0.0;
    
    for (int s = 0; s < sub_set->num_matrices; ++s) 
    {
        if (active_stage_only != -1 && s != active_stage_only) continue;

        // ★ 加入強迫轉型 (const int *const *)
        double w = calculate_wanc_mapped(
            P_mother, (const int *const *)sub_set->src_map[s], &cycles_history[s], 
            Z_set, num_Z, w_c, num_w_c, w_z, max_len_limit);
            
        if (w < 0) continue; 

        double weight = (stage_weights != NULL) ? stage_weights[s] : 1.0;
        total_joint_wanc += weight * w;
    }
    return total_joint_wanc;
}

static inline void count_joint_short_cycle_participation(
    const int *const *P_mother, 
    const SubmatrixSet *sub_set,
    const BaseCycleSet *cycles_history,
    const int *Z_set, int num_Z,
    int **edge_counts_mother,
    int active_stage_only)
{
    for (int s = 0; s < sub_set->num_matrices; ++s) 
    {
        if (active_stage_only != -1 && s != active_stage_only) continue;

        // ★ 加入強迫轉型
        count_short_cycle_participation_mapped(
            P_mother, (const int *const *)sub_set->src_map[s], &cycles_history[s], 
            Z_set, num_Z, edge_counts_mother);
    }
}

/* ======================================================================== */
/*  Local Search (以家族為單位進行微調)                                      */
/* ======================================================================== */

static inline void local_search_refine_joint(
    int **P_mother, const SubmatrixSet *sub_set, const BaseCycleSet *cycles_history,
    const uint8_t *const *B_final, int m, int n,
    const int *family_map, bool const *const *is_fixed,
    const int *const *T_cc, int Nt_rows, const int *Z_set, int num_Z,
    const double *w_c, int num_w_c, const double *w_z, const double *stage_weights,
    int *family2tcc, double *best_joint_wanc)
{
    printf("[LocalSearch] Start. Base Joint WANC(L6) = %.6f\n", *best_joint_wanc);
    fflush(stdout); // ★ 強制輸出，避免崩潰時訊息還卡在緩衝區
    
    #define MY_RAND_DOUBLE() ((double)rand() / (double)RAND_MAX)

    for (int pass = 0; pass < LOCAL_SEARCH_MAX_PASSES; ++pass) {
        bool improved = false;
        
        for (int fam = 0; fam < m; ++fam) {
            if (!family_has_flexible_position(fam, family_map, is_fixed, B_final, m, n)) continue;

            int old_tcc = family2tcc[fam];
            
            int **P_backup = alloc_int_mat(m, n);
            // 防呆保護：如果記憶體不足，立刻報錯而不是無聲崩潰
            if (!P_backup) {
                fprintf(stderr, "\n[FATAL ERROR] Out of Memory in Local Search!\n");
                exit(EXIT_FAILURE);
            }
            copy_int_mat_fast(P_backup, (const int *const *)P_mother, m, n);

            int best_cand = -1;
            double best_w = *best_joint_wanc;

            for (int trial = 0; trial < LOCAL_SEARCH_TRIES_PER_ROW; ++trial) {
                int cand_tcc = (int)(MY_RAND_DOUBLE() * Nt_rows);
                if (cand_tcc < 0 || cand_tcc >= Nt_rows || cand_tcc == old_tcc) continue;

                apply_tcc_to_family(P_mother, T_cc, B_final, fam, family_map, is_fixed, m, n, cand_tcc);
                
                double w = calculate_joint_wanc(
                    (const int *const *)P_mother, sub_set, cycles_history, 
                    Z_set, num_Z, w_c, num_w_c, w_z, 6, stage_weights, -1);
                
                if (w < best_w) {
                    best_w = w;
                    best_cand = cand_tcc;
                }
                copy_int_mat_fast(P_mother, (const int *const *)P_backup, m, n);
            }

            if (best_cand != -1) {
                apply_tcc_to_family(P_mother, T_cc, B_final, fam, family_map, is_fixed, m, n, best_cand);
                *best_joint_wanc = best_w;
                family2tcc[fam] = best_cand;
                improved = true;
            }
            free_int_mat(P_backup, m);
            
            // ★ 加入進度條，每處理完一個家族就印出一個 + 號
            printf("+"); 
            fflush(stdout);
        }
        if (!improved) break;
    }
    printf("\n[LocalSearch] Done. Final Joint WANC(L6) = %.6f\n", *best_joint_wanc);
    fflush(stdout);
}

/* ======================================================================== */
/*  Fine-Tuning: 基因連動全域搜尋                                             */
/* ======================================================================== */

typedef struct {
    int fam;    
    int c;      
    int score;  
} FamilyEdgeScore;

static int compare_fam_edge_score(const void *a, const void *b) {
    return ((FamilyEdgeScore *)b)->score - ((FamilyEdgeScore *)a)->score;
}

static inline void fine_tune_joint_exhaustive(
    int **P_mother, const SubmatrixSet *sub_set, const BaseCycleSet *cycles_history,
    const uint8_t *const *B_final, int m, int n,
    const int *family_map, bool const *const *is_fixed,
    const int *Z_set, int num_Z, 
    const double *w_c, int num_w_c, const double *w_z, const double *stage_weights,
    int max_edges_to_tune,
    bool lock_kernel,      
    int active_stage_only) 
{
    int tuning_depth = 8;
    double current_wanc = calculate_joint_wanc(
        (const int *const *)P_mother, sub_set, cycles_history, 
        Z_set, num_Z, w_c, num_w_c, w_z, tuning_depth, stage_weights, active_stage_only);
        
    printf("  Initial WANC(L%d): %.6f\n", tuning_depth, current_wanc);

    int **edge_counts = alloc_int_mat(m, n);
    for(int i=0; i<m; ++i) memset(edge_counts[i], 0, n * sizeof(int));
    
    count_joint_short_cycle_participation(
        (const int *const *)P_mother, sub_set, cycles_history, 
        Z_set, num_Z, edge_counts, active_stage_only);

    FamilyEdgeScore *candidates = (FamilyEdgeScore *)malloc((size_t)m * n * sizeof(FamilyEdgeScore));
    int cand_count = 0;

    for (int fam = 0; fam < m; ++fam) {
        if (lock_kernel && fam < 4) continue;
        
        bool valid_fam = false;
        for(int r=0; r<m; ++r) if(family_map[r] == fam) valid_fam = true;
        if (!valid_fam) continue;

        for (int c = 0; c < n; ++c) {
            int fam_score = 0;
            bool flexible = false;
            
            for (int r = 0; r < m; ++r) {
                if (family_map[r] == fam && B_final[r][c] == 1 && !is_fixed[r][c]) {
                    fam_score += edge_counts[r][c];
                    flexible = true;
                }
            }
            if (flexible) {
                candidates[cand_count++] = (FamilyEdgeScore){fam, c, fam_score};
            }
        }
    }
    free_int_mat(edge_counts, m);
    qsort(candidates, cand_count, sizeof(FamilyEdgeScore), compare_fam_edge_score);

    int limit = (max_edges_to_tune < cand_count) ? max_edges_to_tune : cand_count;
    
    // ★★★ 將 Z_max 更新為 192 ★★★
    int Z_max = 192; 
    
    printf("  Tuning top %d family-edges. OpenMP Threads: %d\n", limit, omp_get_max_threads());
    
    clock_t t_start = clock();
    int improved_count = 0;

    for (int k = 0; k < limit; ++k)
    {
        int fam = candidates[k].fam;
        int c = candidates[k].c;
        
        int original_val = -1;
        for(int r=0; r<m; ++r) {
            if (family_map[r] == fam && !is_fixed[r][c] && B_final[r][c] == 1) {
                original_val = P_mother[r][c];
                break;
            }
        }
        if (original_val == -1) continue; 
        
        double global_best_wanc = current_wanc;
        int global_best_val = original_val;

        #pragma omp parallel
        {
            int **P_local = alloc_int_mat(m, n);
            copy_int_mat_fast(P_local, (const int *const *)P_mother, m, n);

            double local_best_wanc = DBL_MAX;
            int local_best_val = -1;

            #pragma omp for nowait
            for (int v = 0; v < Z_max; ++v)
            {
                if (v == original_val) continue;
                
                for(int r=0; r<m; ++r) {
                    if (family_map[r] == fam && !is_fixed[r][c] && B_final[r][c] == 1) {
                        P_local[r][c] = v;
                    }
                }
                
                // ★ 轉型
                double w = calculate_joint_wanc(
                    (const int *const *)P_local, sub_set, cycles_history, 
                    Z_set, num_Z, w_c, num_w_c, w_z, tuning_depth, stage_weights, active_stage_only);
                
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
            for(int r=0; r<m; ++r) {
                if (family_map[r] == fam && !is_fixed[r][c] && B_final[r][c] == 1) {
                    P_mother[r][c] = global_best_val;
                }
            }
            current_wanc = global_best_wanc;
            improved_count++;
        }

        if ((k+1) % 50 == 0 || k == limit - 1) {
            double elapsed = (double)(clock() - t_start) / CLOCKS_PER_SEC;
            printf("  Processed %d/%d family-edges. Improved: %d. WANC: %.6f. Time: %.1fs\n", 
                   k+1, limit, improved_count, current_wanc, elapsed);
        }
    }
    free(candidates);
    printf("  Tuning Done. Final WANC: %.6f\n", current_wanc);
}

/* ======================================================================== */
/*  GRASP 主程序                                                            */
/* ======================================================================== */
static inline bool search_exponent_matrix_grasp_joint(
    int **P_mother, const SubmatrixSet *sub_set, const BaseCycleSet *cycles_history,
    const uint8_t *const *B_final, int m, int n,
    const int *family_map, bool const *const *is_fixed,
    const int *const *T_cc, int Nt_rows, int Nt_cols,
    const int *Z_set, int num_Z, const double *w_c, int num_w_c, const double *w_z,
    const double *stage_weights)
{
    printf("[GRASP] Start Joint Search using OpenMP (Threads: %d)...\n", omp_get_max_threads());
    clock_t t_start = clock();

    int *family2tcc = (int *)malloc((size_t)m * sizeof(int));
    for(int i=0; i<m; ++i) family2tcc[i] = -1;

    for (int fam = 0; fam < m; ++fam)
    {
        if (!family_has_flexible_position(fam, family_map, is_fixed, B_final, m, n)) continue;

        double *all_scores = (double *)malloc((size_t)Nt_rows * sizeof(double));
        
        #pragma omp parallel
        {
            int **P_local = alloc_int_mat(m, n);
            copy_int_mat_fast(P_local, (const int *const *)P_mother, m, n);

            #pragma omp for schedule(dynamic)
            // ★ 修正迴圈變數名稱
            for (int tcc_row = 0; tcc_row < Nt_rows; ++tcc_row)
            {
                apply_tcc_to_family(P_local, T_cc, B_final, fam, family_map, is_fixed, m, n, tcc_row);
                
                // ★ 轉型
                all_scores[tcc_row] = calculate_joint_wanc(
                    (const int *const *)P_local, sub_set, cycles_history, 
                    Z_set, num_Z, w_c, num_w_c, w_z, 6, stage_weights, -1);
            }
            free_int_mat(P_local, m);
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
        
        apply_tcc_to_family(P_mother, T_cc, B_final, fam, family_map, is_fixed, m, n, chosen_tcc);
        family2tcc[fam] = chosen_tcc;
        
        printf("."); 
    }
    printf("\n[GRASP] Construction done.\n");

    // ★ 轉型
    double initial_wanc = calculate_joint_wanc(
        (const int *const *)P_mother, sub_set, cycles_history, 
        Z_set, num_Z, w_c, num_w_c, w_z, 6, stage_weights, -1);
    
    local_search_refine_joint(
        P_mother, sub_set, cycles_history, B_final, m, n, family_map, is_fixed,
        T_cc, Nt_rows, Z_set, num_Z, w_c, num_w_c, w_z, stage_weights,
        family2tcc, &initial_wanc);

    free(family2tcc);
    
    printf("[GRASP] Finished. Joint WANC(L6)=%.6f, Time=%.3fs\n", initial_wanc, (double)(clock()-t_start)/CLOCKS_PER_SEC);
    return true;
}

#endif /* ALGEBRAIC_SEARCH_H */