#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include <float.h>

#include <omp.h> // NEW: 引入 OpenMP 頭文件

#include "header.h"
#include "rand_t_c.h"
#include "pexit_utils.h"
#include "pexit_analysis.h"
#include "pexit_search.h"
#include "protograph_utils.h"
#include "de_optimizer.h"

// =====================================================================================
// --- 全局配置與狀態管理 ---
// =====================================================================================

#define NUM_THREADS 23 // NEW: 設定要使用的並行線程數量

// 用於在整個優化流程中，即時追蹤和保存歷史最佳結果的狀態結構
typedef struct
{
    double global_best_fitness; // 現在儲存的是閾值之和
    double best_thresh_22_25;   // R=22/25 時的最佳閾值
    double best_thresh_22_24;   // R=11/12 時的最佳閾值
    int best_E_so_far;
    int best_W_so_far;
    int generation_found;
} OptimizationState;

// =====================================================================================
// --- 函數原型 ---
// =====================================================================================

// MODIFIED: 函數簽名增加 thread_id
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

    // --- 步驟 1: 初始化並行環境 ---
    omp_set_num_threads(NUM_THREADS);
    printf("--- LDPC BG1' A-Block Design (Direct DE - Multi-Objective - Parallel) ---\n");
    printf("=============================================================================\n");
    printf("[INIT] Parallel execution configured with %d threads.\n", NUM_THREADS);

    // MODIFIED: 調用並行初始化函數
    rand_init_parallel(NUM_THREADS, "a_very_good_and_reproducible_random_seed_v4_parallel");

    // --- 步驟 2: 初始化全局優化狀態 ---
    OptimizationState state = {
        .global_best_fitness = DBL_MAX,
        .best_thresh_22_25 = DBL_MAX,
        .best_thresh_22_24 = DBL_MAX,
        .best_E_so_far = 0,
        .best_W_so_far = 0,
        .generation_found = -1
    };

    // --- 步驟 3: 啟動 L-SHADE 直接矩陣優化器 ---
    uint8_t best_matrix_found[DESIGNABLE_ROWS_A][DESIGNABLE_COLS_A];
    
    // 將適應度函數和狀態上下文傳遞給優化器
    run_de_optimizer_A_matrix(best_matrix_found, calculate_fitness_A_block_direct, &state);

    printf("\n\n--- [DE OPTIMIZATION] Search Finished. ---\n");

    // --- 步驟 4: 加載並分析最終找到的最佳拓撲 ---
    if (state.global_best_fitness < DBL_MAX)
    {
        char best_filename[FILENAME_BUFFER_SIZE];
        snprintf(best_filename, sizeof(best_filename), 
                 "BEST_A_BLOCK_DIRECT_Gen%d_E%d_W%d_SumFit%.4f_T25_%.4f_T24_%.4f.txt", 
                 state.generation_found, state.best_E_so_far, state.best_W_so_far, 
                 state.global_best_fitness, state.best_thresh_22_25, state.best_thresh_22_24);
        
        printf("\n--- [FINALIZATION] Loading best found topology from: %s ---\n", best_filename);

        int **best_topo_data = load_topology(best_filename, 4, 26);
        if (best_topo_data)
        {
            Protograph final_graph;
            final_graph.rows = 4;
            final_graph.cols = 26;
            final_graph.H_topo = best_topo_data;
            analyze_puncturing_for_A_block(&final_graph);
            free_topology(best_topo_data, 4);
        }
        else
        {
            fprintf(stderr, "[ERROR][FINALIZATION] Could not load the best-so-far file for final analysis.\n");
        }
    }
    else
    {
        fprintf(stderr, "[ERROR][FINALIZATION] No valid solution was found during the optimization.\n");
    }

    // --- 步驟 5: 清理資源 ---
    rand_free_parallel();
    printf("\n--- Design Process Finished ---\n");
    printf("Total execution time: %.2f seconds\n", (double)(clock() - start_time) / CLOCKS_PER_SEC);
    return 0;
}


// =====================================================================================
// --- 回調/目標函數與工具函數實現 ---
// =====================================================================================

FitnessResult calculate_fitness_A_block_direct(const uint8_t (*matrix_A)[DESIGNABLE_COLS_A], int current_generation, void *context, int thread_id)
{
    assert(context != NULL && "Context (OptimizationState) pointer cannot be NULL!");
    OptimizationState *state = (OptimizationState *)context;

    FitnessResult result = {DBL_MAX, false};
    Protograph *G = create_protograph(4, 26);
    if (!G) return result;

    for (int i = 0; i < DESIGNABLE_ROWS_A; ++i) {
        for (int j = 0; j < DESIGNABLE_COLS_A; ++j) {
            G->H_topo[i][j] = (matrix_A[i][j] == 1) ? 1 : 0;
        }
    }
    const int b_matrix_topo[4][4] = {{1, 1, 0, 0}, {1, 1, 1, 0}, {0, 0, 1, 1}, {1, 0, 0, 1}};
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            G->H_topo[i][j + DESIGNABLE_COLS_A] = b_matrix_topo[i][j];
        }
    }

    // --- 多目標 PEXIT 評估 (傳遞 thread_id) ---
    // 註：find_single_pexit_threshold 內部也需要修改以接收和使用 thread_id
    const int punc_22_25[] = {0};
    PEXIT_Result res_22_25 = find_single_pexit_threshold(22.0 / 25.0, 4, (const int *const *)G->H_topo, G->rows, G->cols, punc_22_25, 1);
    double thresh_22_25 = (res_22_25.code_rate > 0) ? res_22_25.threshold_ebn0_db : DBL_MAX;

    const int punc_22_24[] = {0, 25};
    PEXIT_Result res_22_24 = find_single_pexit_threshold(22.0 / 24.0, 4, (const int *const *)G->H_topo, G->rows, G->cols, punc_22_24, 2);
    double thresh_22_24 = (res_22_24.code_rate > 0) ? res_22_24.threshold_ebn0_db : DBL_MAX;

    if (thresh_22_25 != DBL_MAX && thresh_22_24 != DBL_MAX) {
        result.threshold_ebn0_db = thresh_22_25 + thresh_22_24;
        result.constructible = true;
    } else {
        result.threshold_ebn0_db = DBL_MAX;
        result.constructible = false;
    }
    
    // --- NEW: 使用臨界區保護全局最佳狀態的更新 ---
    #pragma omp critical
    {
        if (result.constructible && result.threshold_ebn0_db < state->global_best_fitness) {
            state->global_best_fitness = result.threshold_ebn0_db;
            state->best_thresh_22_25 = thresh_22_25;
            state->best_thresh_22_24 = thresh_22_24;
            state->generation_found = current_generation + 1;
            
            int total_edges = 0, max_weight = 0;
            for (int j = 0; j < DESIGNABLE_COLS_A; ++j) {
                int current_col_weight = 0;
                for (int i = 0; i < DESIGNABLE_ROWS_A; ++i) {
                    if (matrix_A[i][j] == 1) current_col_weight++;
                }
                total_edges += current_col_weight;
                if (current_col_weight > max_weight) max_weight = current_col_weight;
            }
            state->best_E_so_far = total_edges;
            state->best_W_so_far = max_weight;

            printf("\n    *** [CALLBACK on Thread %d] New global best matrix found! Combined Fitness: %.4f dB (T25:%.4f, T24:%.4f) ***\n", 
                   thread_id, state->global_best_fitness, state->best_thresh_22_25, state->best_thresh_22_24);

            char filename[FILENAME_BUFFER_SIZE];
            snprintf(filename, sizeof(filename), "BEST_A_BLOCK_DIRECT_Gen%d_E%d_W%d_SumFit%.4f_T25_%.4f_T24_%.4f.txt", 
                     state->generation_found, state->best_E_so_far, state->best_W_so_far, 
                     state->global_best_fitness, state->best_thresh_22_25, state->best_thresh_22_24);
            
            export_topology_to_file(G, filename, matrix_A);
        }
    }
    
    free_protograph(G);
    return result;
}

void analyze_puncturing_for_A_block(const Protograph *G)
{
    printf("\n[PUNCTURE_ANALYSIS] Analyzing all puncturing strategies for the final 4x26 core graph...\n");
    FILE *f = fopen("core_graph_puncture_analysis_direct.txt", "w");
    if (!f) return;

    fprintf(f, "# Puncturing Analysis for the optimized 4x26 core graph (Direct DE)\n");
    fprintf(f, "# Punctured_Cols, Code_Rate, Threshold_Eb/N0(dB)\n");

    const int core_parity_cols[] = {0};
    const int main_thread_id = 0; // 分析階段使用主線程的 PRNG

    printf("\n[PUNCTURE_ANALYSIS] Analyzing for R = 22/25 (puncturing 1 column)...\n");
    fprintf(f, "\n# Rate = 22/25 (Puncturing 1 column)\n");
    for (int i = 0; i < 1; ++i) {
        int punc[] = {core_parity_cols[i]};
        PEXIT_Result res = find_single_pexit_threshold(22.0 / 25.0, 4, (const int *const *)G->H_topo, G->rows, G->cols, punc, 1);
        fprintf(f, "%d, %.4f, %.6f\n", punc[0], 22.0 / 25.0, res.threshold_ebn0_db);
        fflush(f);
    }

    printf("\n[PUNCTURE_ANALYSIS] Analyzing for R = 11/12 (puncturing col 25 and one other)...\n");
    fprintf(f, "\n# Rate = 11/12 (Puncturing 2 columns, col 25 is fixed)\n");
    for (int i = 0; i < 1; ++i) {
        int punc[] = {core_parity_cols[i], 25};
        PEXIT_Result res = find_single_pexit_threshold(22.0 / 24.0, 4, (const int *const *)G->H_topo, G->rows, G->cols, punc, 2);
        fprintf(f, "%d %d, %.4f, %.6f\n", punc[0], punc[1], 22.0 / 24.0, res.threshold_ebn0_db);
        fflush(f);
    }

    fclose(f);
    printf("[PUNCTURE_ANALYSIS] Analysis saved to: core_graph_puncture_analysis_direct.txt\n");
}

void export_topology_to_file(const Protograph *G, const char *filename, const uint8_t (*matrix_A)[DESIGNABLE_COLS_A])
{
    if (!G || !G->H_topo) return;
    FILE *f = fopen(filename, "w");
    if (!f) {
        fprintf(stderr, "[ERROR][EXPORT] Could not open file: %s\n", filename);
        return;
    }

    fprintf(f, "# Protograph Topology (%dx%d) - Directly Optimized Matrix\n", G->rows, G->cols);
    if (matrix_A) {
        int total_edges = 0;
        int max_weight = 0;
        fprintf(f, "# Column Degrees (Designable Part): [ ");
        for (int j = 0; j < DESIGNABLE_COLS_A; ++j) {
            int current_col_weight = 0;
            for(int i=0; i<DESIGNABLE_ROWS_A; ++i) if(matrix_A[i][j] == 1) current_col_weight++;
            fprintf(f, "%d ", current_col_weight);
            total_edges += current_col_weight;
            if(current_col_weight > max_weight) max_weight = current_col_weight;
        }
        fprintf(f, "]\n# Total Edges in A: %d, Max Column Weight in A: %d\n", total_edges, max_weight);
    }

    for (int i = 0; i < G->rows; ++i) {
        for (int j = 0; j < G->cols; ++j) {
            fprintf(f, "%d%s", G->H_topo[i][j], (j == G->cols - 1) ? "" : " ");
        }
        fprintf(f, "\n");
    }
    fclose(f);
    printf("[EXPORT] Protograph topology saved to: %s\n", filename);
}

int **load_topology(const char *filename, int rows, int cols)
{
    FILE *f = fopen(filename, "r");
    if (!f) {
        fprintf(stderr, "[ERROR][LOADER] Could not open topology file: %s\n", filename);
        return NULL;
    }

    int **topo = (int **)malloc((size_t)rows * sizeof(int *));
    if (!topo) { fclose(f); return NULL; }
    for (int i = 0; i < rows; ++i) {
        topo[i] = (int *)malloc((size_t)cols * sizeof(int));
        if (!topo[i]) {
            for (int k = 0; k < i; ++k) free(topo[k]);
            free(topo);
            fclose(f);
            return NULL;
        }
    }

    char line[2048];
    int row_idx = 0;
    while (fgets(line, sizeof(line), f) && row_idx < rows) {
        if (line[0] == '#' || line[0] == '\n' || strlen(line) < (size_t)cols) continue;
        char *token_ptr = line;
        for (int col_idx = 0; col_idx < cols; ++col_idx) {
            topo[row_idx][col_idx] = (int)strtol(token_ptr, &token_ptr, 10);
        }
        row_idx++;
    }

    fclose(f);
    if (row_idx != rows) {
        fprintf(stderr, "[WARNING][LOADER] File '%s' contains %d rows, but %d were expected.\n", filename, row_idx, rows);
    }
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