/*
 * design_new_bg1.c
 * 
 * Main program for designing the A-Block of a new LDPC Base Graph 1 (BG1) - Expanded Version.
 * Specifications:
 *  - Matrix Dimensions: 4 x 48 (A-Block: 4x44, B-Block: 4x4)
 *  - Channel Model: 256QAM (using Continuous Interval Overlap Algorithm)
 *  - Optimization: Direct Matrix Optimization using L-SHADE
 *  - Node Type: Standard Binary (0/1), Double-Edge removed
 *  - Objectives: 
 *      1. R = 44/48 (Mother Rate, scales = 1.0)
 *      2. R = 0.9258 (Rate Matching with Partial Puncturing on Col 47, scale = 0.5264)
 *  - Parallelization: OpenMP (20 Threads)
 */

#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include <float.h>

// 引入 OpenMP 支援並行處理
#include <omp.h>

#include "header.h"
#include "rand_t_c.h"
#include "pexit_utils.h"
// 必須在 pexit_search.h 之前引入，以提供 256QAM 查表與分配功能
#include "qam256_mi_lookup.h" 
#include "pexit_analysis.h"
#include "pexit_search.h"
#include "protograph_utils.h" 
#include "de_optimizer.h"

// =====================================================================================
// --- 全局配置 ---
// =====================================================================================

#define NUM_THREADS 22

// 總列數 (A: 44 + B: 4)
#define TOTAL_COLS 48
#define KB 44

// =====================================================================================
// --- 狀態管理結構 ---
// =====================================================================================

// 用於在整個優化流程中，即時追蹤和保存歷史最佳結果
typedef struct
{
    double global_best_fitness; // 當前最佳適應度 (兩個閾值之和)
    double best_thresh_R44_48;  // R=44/48 時的最佳閾值
    double best_thresh_R09258;  // R=0.9258 時的最佳閾值
    int best_E_so_far;          // 對應的總邊數
    int best_W_so_far;          // 對應的最大列重
    int generation_found;       // 發現於第幾代
} OptimizationState;

// =====================================================================================
// --- 函數原型 ---
// =====================================================================================

FitnessResult calculate_fitness_A_block_direct(const uint8_t (*matrix_A)[DESIGNABLE_COLS_A], int current_generation, void *context, int thread_id);
void export_topology_to_file(const Protograph *G, const char *filename, const uint8_t (*matrix_A)[DESIGNABLE_COLS_A]);
void analyze_puncturing_for_A_block(const Protograph *G);
int **load_topology(const char *filename, int rows, int cols);
void free_topology(int **topo, int rows);

// =====================================================================================
// --- 主程序 (Main Function) ---
// =====================================================================================
int main()
{
    clock_t start_time = clock();
    
    // --- 1. 初始化並行環境與隨機數 ---
    omp_set_num_threads(NUM_THREADS);
    
    printf("--- LDPC BG1' A-Block Design (4x48 Direct DE Optimization with 256QAM) ---\n");
    printf("--- Features: R=44/48 & R=0.9258 (Rate Matching), 256QAM MI Allocation, 20 Threads ---\n");
    printf("====================================================================================\n");
    printf("[INIT] Setting up %d threads...\n", NUM_THREADS);

    rand_init_parallel(NUM_THREADS, "final_design_4x48_256qam_parallel");

    // --- 2. 載入 256QAM MI 查表資料 (非常重要!) ---
    // 請確保執行目錄下有此 CSV 檔案
    if (!load_qam256_mi_table("MI_3GPP_256QAM_4Unique_EbN0.csv")) {
        fprintf(stderr, "[FATAL] Failed to load QAM256_MI.csv. Exiting.\n");
        rand_free_parallel();
        return -1;
    }

    // --- 3. 初始化優化狀態 ---
    OptimizationState state = {
        .global_best_fitness = DBL_MAX,
        .best_thresh_R44_48 = DBL_MAX,
        .best_thresh_R09258 = DBL_MAX,
        .best_E_so_far = 0,
        .best_W_so_far = 0,
        .generation_found = -1
    };

    // --- 4. 啟動 DE 優化器 ---
    uint8_t best_matrix_found[DESIGNABLE_ROWS_A][DESIGNABLE_COLS_A];
    
    run_de_optimizer_A_matrix(best_matrix_found, calculate_fitness_A_block_direct, &state);

    printf("\n\n--- [DE OPTIMIZATION] Search Finished. ---\n");

    // --- 5. 最終結果分析與導出 ---
    if (state.global_best_fitness < DBL_MAX)
    {
        char best_filename[FILENAME_BUFFER_SIZE];
        snprintf(best_filename, sizeof(best_filename), 
                 "BEST_A_BLOCK_4x44_Gen%d_SumFit%.4f_TR1_%.4f_TR2_%.4f.txt", 
                 state.generation_found, 
                 state.global_best_fitness, 
                 state.best_thresh_R44_48, 
                 state.best_thresh_R09258);
        
        printf("\n--- [FINALIZATION] Loading/Verifying best found topology from disk: %s ---\n", best_filename);

        int **best_topo_data = load_topology(best_filename, 4, TOTAL_COLS);
        if (best_topo_data)
        {
            Protograph final_graph;
            final_graph.rows = 4;
            final_graph.cols = TOTAL_COLS;
            final_graph.H_topo = best_topo_data;

            analyze_puncturing_for_A_block(&final_graph);

            free_topology(best_topo_data, 4);
        }
        else
        {
            fprintf(stderr, "[WARNING] Could not reload best file. Using memory copy for analysis.\n");
            Protograph G_mem;
            G_mem.rows = 4; G_mem.cols = TOTAL_COLS;
            G_mem.H_topo = (int**)malloc(4 * sizeof(int*));
            for(int i=0; i<4; ++i) G_mem.H_topo[i] = (int*)malloc(TOTAL_COLS * sizeof(int));
            
            // 重建 4x48 完整圖
            const int b_matrix_topo[4][4] = {{1, 1, 0, 0}, {1, 1, 1, 0}, {0, 0, 1, 1}, {1, 0, 0, 1}};
            for(int i=0; i<4; ++i) {
                for(int j=0; j<44; ++j) G_mem.H_topo[i][j] = best_matrix_found[i][j];
                for(int j=0; j<4; ++j) G_mem.H_topo[i][j+44] = b_matrix_topo[i][j];
            }
            
            analyze_puncturing_for_A_block(&G_mem);
            
            for(int i=0; i<4; ++i) free(G_mem.H_topo[i]);
            free(G_mem.H_topo);
        }
    }
    else
    {
        fprintf(stderr, "[ERROR][FINALIZATION] No valid solution was found during the optimization.\n");
    }

    // --- 6. 清理系統資源 ---
    free_qam256_mi_table();
    rand_free_parallel();
    
    printf("\n--- Design Process Finished ---\n");
    printf("Total execution time: %.2f seconds\n", (double)(clock() - start_time) / CLOCKS_PER_SEC);
    return 0;
}


// =====================================================================================
// --- 實現：適應度函數 (Fitness Function) ---
// =====================================================================================

FitnessResult calculate_fitness_A_block_direct(const uint8_t (*matrix_A)[DESIGNABLE_COLS_A], int current_generation, void *context, int thread_id)
{
    assert(context != NULL && "Context (OptimizationState) pointer cannot be NULL!");
    OptimizationState *state = (OptimizationState *)context;

    FitnessResult result = {DBL_MAX, false};
    
    Protograph *G = create_protograph(4, TOTAL_COLS);
    if (!G) return result;

    // --- 1. 構建完整的 4x48 測試矩陣 ---
    for (int i = 0; i < DESIGNABLE_ROWS_A; ++i) {
        for (int j = 0; j < DESIGNABLE_COLS_A; ++j) {
            G->H_topo[i][j] = matrix_A[i][j];
        }
    }
    const int b_matrix_topo[4][4] = {{1, 1, 0, 0}, {1, 1, 1, 0}, {0, 0, 1, 1}, {1, 0, 0, 1}};
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            G->H_topo[i][j + 44] = b_matrix_topo[i][j];
        }
    }

    // --- 2. 多目標 PEXIT 評估 (256QAM) ---
    double scales[TOTAL_COLS];

    // 目標 1: R = 44/48 = 0.9167 (母碼率)
    for(int k=0; k<TOTAL_COLS; ++k) scales[k] = 1.0; 
    
    PEXIT_Result r1 = find_single_pexit_threshold(44.0/48.0, 4, (const int *const *)G->H_topo, 4, TOTAL_COLS, scales);
    double t1 = (r1.code_rate > 0) ? r1.threshold_ebn0_db : 100.0;

    // 目標 2: R = 0.9258 (Rate Matching)
    // 總傳輸需求 N_tx = 44 / 0.9258 ~= 47.5264。Col 47 Scale = 0.5264
    for(int k=0; k<TOTAL_COLS; ++k) scales[k] = 1.0;
    scales[47] = 0.5264; 

    PEXIT_Result r2 = find_single_pexit_threshold(0.9258, 4, (const int *const *)G->H_topo, 4, TOTAL_COLS, scales);
    double t2 = (r2.code_rate > 0) ? r2.threshold_ebn0_db : 100.0;

    // --- 3. 綜合評分 ---
    double total_fitness = t1 + t2;

    if (t1 < 50.0 && t2 < 50.0) {
        result.threshold_ebn0_db = total_fitness;
        result.constructible = true;
    } else {
        result.threshold_ebn0_db = DBL_MAX;
        result.constructible = false;
    }

    // --- 4. 線程安全地更新全局最佳結果並保存 ---
    if (result.constructible && total_fitness < state->global_best_fitness) {
        #pragma omp critical
        {
            if (total_fitness < state->global_best_fitness) {
                state->global_best_fitness = total_fitness;
                state->best_thresh_R44_48 = t1;
                state->best_thresh_R09258 = t2;
                state->generation_found = current_generation + 1;
                
                int total_edges = 0, max_weight = 0;
                for (int j = 0; j < DESIGNABLE_COLS_A; ++j) {
                    int w = 0;
                    for (int i = 0; i < DESIGNABLE_ROWS_A; ++i) w += matrix_A[i][j];
                    total_edges += w;
                    if (w > max_weight) max_weight = w;
                }
                state->best_E_so_far = total_edges;
                state->best_W_so_far = max_weight;

                printf("\n    *** [Thread %d] New Best! Sum: %.4f (R_44/48:%.4f, R_0.9258:%.4f) ***\n", 
                       thread_id, total_fitness, t1, t2);
                
                char filename[FILENAME_BUFFER_SIZE];
                snprintf(filename, sizeof(filename), 
                         "BEST_A_BLOCK_4x44_Gen%d_Sum%.4f_TR1_%.4f_TR2_%.4f.txt", 
                         state->generation_found, total_fitness, t1, t2);
                
                export_topology_to_file(G, filename, matrix_A);
            }
        }
    }
    
    free_protograph(G);
    return result;
}

// =====================================================================================
// --- 實現：輔助與最終分析函數 ---
// =====================================================================================

void analyze_puncturing_for_A_block(const Protograph *G)
{
    printf("\n[FINAL_ANALYSIS] Performing detailed 256QAM analysis for the best 4x48 structure...\n");
    FILE *f = fopen("core_graph_puncture_analysis_4x48_256QAM.txt", "w");
    if (!f) return;

    fprintf(f, "# Analysis for the optimized 4x44 A-Block (Total 4x48) under 256QAM\n");
    fprintf(f, "# Thresholds are Eb/N0 (dB)\n\n");

    const int main_thread_id = 0;
    double scales[TOTAL_COLS];

    // 1. R = 44/48 (Mother Rate)
    fprintf(f, "--- Rate = 44/48 (Mother Rate) ---\n");
    printf("  > Analyzing R=44/48 for final map print...\n");
    for(int k=0; k<TOTAL_COLS; ++k) scales[k] = 1.0;
    PEXIT_Result r1 = find_single_pexit_threshold(44.0/48.0, 4, (const int *const *)G->H_topo, G->rows, G->cols, scales);
    fprintf(f, "Full Transmission: %.6f dB\n", r1.threshold_ebn0_db);
    
    // 印出詳細的 MI 分配表
    if (r1.code_rate > 0) {
        double I_ch_base_buffer[MAX_BG_COLS], final_mis[4], final_ebn0_uncoded_db;
        prepare_ich_base(r1.threshold_ebn0_db, 44.0/48.0, TOTAL_COLS, scales, I_ch_base_buffer, final_mis, &final_ebn0_uncoded_db);
        MI_Allocation_Result final_alloc;
        allocate_mi_to_columns(&final_alloc, scales, TOTAL_COLS, final_mis);
        print_mi_allocation_map(scales, &final_alloc, TOTAL_COLS, r1.threshold_ebn0_db, final_ebn0_uncoded_db, final_mis);
    }

    // 2. R = 0.9258 (Rate Matching)
    fprintf(f, "\n--- Rate = 0.9258 (Rate Matching) ---\n");
    printf("  > Analyzing R=0.9258 for final map print...\n");
    for(int k=0; k<TOTAL_COLS; ++k) scales[k] = 1.0;
    scales[47] = 0.5264;
    PEXIT_Result r2 = find_single_pexit_threshold(0.9258, 4, (const int *const *)G->H_topo, G->rows, G->cols, scales);
    fprintf(f, "Scale Col 47 (0.5264): %.6f dB\n", r2.threshold_ebn0_db);

    if (r2.code_rate > 0) {
        double I_ch_base_buffer[MAX_BG_COLS], final_mis[4], final_ebn0_uncoded_db;
        prepare_ich_base(r2.threshold_ebn0_db, 0.9258, TOTAL_COLS, scales, I_ch_base_buffer, final_mis, &final_ebn0_uncoded_db);
        MI_Allocation_Result final_alloc;
        allocate_mi_to_columns(&final_alloc, scales, TOTAL_COLS, final_mis);
        print_mi_allocation_map(scales, &final_alloc, TOTAL_COLS, r2.threshold_ebn0_db, final_ebn0_uncoded_db, final_mis);
    }

    fclose(f);
    printf("[FINAL_ANALYSIS] Complete. Results saved.\n");
}

void export_topology_to_file(const Protograph *G, const char *filename, const uint8_t (*matrix_A)[DESIGNABLE_COLS_A])
{
    if (!G || !G->H_topo) return;
    FILE *f = fopen(filename, "w");
    if (!f) return;

    fprintf(f, "# Protograph Topology (%dx%d) - 4x44 A-Block Optimization\n", G->rows, G->cols);
    
    if (matrix_A) {
        int total_weight = 0;
        int max_col_w = 0;
        fprintf(f, "# Column Weights (A-Block 0-%d):[ ", DESIGNABLE_COLS_A - 1);
        for (int j = 0; j < DESIGNABLE_COLS_A; ++j) {
            int w = 0;
            for(int i=0; i<DESIGNABLE_ROWS_A; ++i) w += matrix_A[i][j];
            fprintf(f, "%d ", w);
            total_weight += w;
            if (w > max_col_w) max_col_w = w;
        }
        fprintf(f, "]\n");
        fprintf(f, "# Total Weight (A): %d, Max Col Weight (A): %d\n", total_weight, max_col_w);
    }

    for (int i = 0; i < G->rows; ++i) {
        for (int j = 0; j < G->cols; ++j) {
            fprintf(f, "%d%s", G->H_topo[i][j], (j == G->cols - 1) ? "" : " ");
        }
        fprintf(f, "\n");
    }
    fclose(f);
    printf("[EXPORT] Topology saved to: %s\n", filename);
}

int **load_topology(const char *filename, int rows, int cols)
{
    FILE *f = fopen(filename, "r");
    if (!f) return NULL;

    int **topo = (int **)malloc((size_t)rows * sizeof(int *));
    if (!topo) { fclose(f); return NULL; }
    
    for (int i = 0; i < rows; ++i) {
        topo[i] = (int *)malloc((size_t)cols * sizeof(int));
        if (!topo[i]) {
            for(int k=0; k<i; ++k) free(topo[k]);
            free(topo); fclose(f); return NULL;
        }
    }

    char line[4096];
    int row_idx = 0;
    while (fgets(line, sizeof(line), f) && row_idx < rows) {
        if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') continue;
        
        char *ptr = line;
        int col_idx = 0;
        while (col_idx < cols) {
            while (*ptr == ' ' || *ptr == '\t') ptr++;
            if (*ptr == '\0' || *ptr == '\n') break;
            
            topo[row_idx][col_idx] = (int)strtol(ptr, &ptr, 10);
            col_idx++;
        }
        if (col_idx == cols) row_idx++;
    }

    fclose(f);
    return topo;
}

void free_topology(int **topo, int rows)
{
    if (!topo) return;
    for (int i = 0; i < rows; ++i) {
        if (topo[i]) free(topo[i]);
    }
    free(topo);
}