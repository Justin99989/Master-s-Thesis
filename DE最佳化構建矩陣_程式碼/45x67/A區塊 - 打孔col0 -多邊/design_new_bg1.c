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
#include "pexit_analysis.h"
#include "pexit_search.h"
#include "protograph_utils.h" // 雖然直接優化不調用構造函數，但需要 Protograph 結構定義
#include "de_optimizer.h"

// =====================================================================================
// --- 全局配置 ---
// =====================================================================================

// 設定並行執行的線程數
#define NUM_THREADS 20

// A 區塊的分層數 (每一行視為一層)
static const int g_num_layers_A = 4;

// =====================================================================================
// --- 狀態管理結構 ---
// =====================================================================================

// 用於在整個優化流程中，即時追蹤和保存歷史最佳結果
typedef struct
{
    double global_best_fitness; // 當前最佳適應度 (閾值之和)
    double best_thresh_22_25;   // R=22/25 時的最佳閾值
    double best_thresh_22_24;   // R=11/12 時的最佳閾值
    int best_E_so_far;          // 對應的總邊數
    int best_W_so_far;          // 對應的最大列重
    int generation_found;       // 發現於第幾代
} OptimizationState;

// =====================================================================================
// --- 函數原型 ---
// =====================================================================================

// 適應度函數：接收二元矩陣 (含 0,1,2)，計算 PEXIT 閾值
FitnessResult calculate_fitness_A_block_direct(const uint8_t (*matrix_A)[DESIGNABLE_COLS_A], int current_generation, void *context, int thread_id);

// 匯出拓撲結構到文件
void export_topology_to_file(const Protograph *G, const char *filename, const uint8_t (*matrix_A)[DESIGNABLE_COLS_A]);

// 最終分析函數：對最佳矩陣進行詳細的打孔分析
void analyze_puncturing_for_A_block(const Protograph *G);

// 輔助函數：載入和釋放拓撲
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
    
    printf("--- LDPC BG1' A-Block Design (Direct DE Matrix Optimization - Multi-Objective - Parallel) ---\n");
    printf("--- Features: Double-Edge Support (Col 0), Thread-Safe PRNG, Enhanced L-SHADE ---\n");
    printf("==============================================================================================\n");
    printf("[INIT] Setting up %d threads...\n", NUM_THREADS);

    // 初始化線程安全的隨機數生成器
    rand_init_parallel(NUM_THREADS, "final_design_v5_double_edge_parallel");

    // --- 2. 初始化優化狀態 ---
    OptimizationState state = {
        .global_best_fitness = DBL_MAX,
        .best_thresh_22_25 = DBL_MAX,
        .best_thresh_22_24 = DBL_MAX,
        .best_E_so_far = 0,
        .best_W_so_far = 0,
        .generation_found = -1
    };

    // --- 3. 啟動 DE 優化器 ---
    // 這裡將存儲最終找到的最佳矩陣
    uint8_t best_matrix_found[DESIGNABLE_ROWS_A][DESIGNABLE_COLS_A];
    
    // 執行優化：傳遞適應度函數指針和狀態上下文
    run_de_optimizer_A_matrix(best_matrix_found, calculate_fitness_A_block_direct, &state);

    printf("\n\n--- [DE OPTIMIZATION] Search Finished. ---\n");

    // --- 4. 最終結果分析與導出 ---
    if (state.global_best_fitness < DBL_MAX)
    {
        // 構建最佳結果的文件名
        char best_filename[FILENAME_BUFFER_SIZE];
        snprintf(best_filename, sizeof(best_filename), 
                 "BEST_A_BLOCK_DIRECT_Gen%d_E%d_W%d_SumFit%.4f_T25_%.4f_T24_%.4f.txt", 
                 state.generation_found, state.best_E_so_far, state.best_W_so_far, 
                 state.global_best_fitness, state.best_thresh_22_25, state.best_thresh_22_24);
        
        printf("\n--- [FINALIZATION] Loading/Verifying best found topology from disk: %s ---\n", best_filename);

        // 嘗試從磁碟加載剛剛保存的文件進行確認分析
        // (也可以直接使用 best_matrix_found，但加載文件可以驗證文件寫入是否成功)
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
            fprintf(stderr, "[WARNING] Could not reload best file. Using memory copy for analysis.\n");
            // Fallback: 使用內存中的最佳矩陣進行分析
            Protograph G_mem;
            G_mem.rows = 4; G_mem.cols = 26;
            G_mem.H_topo = (int**)malloc(4 * sizeof(int*));
            for(int i=0; i<4; ++i) G_mem.H_topo[i] = (int*)malloc(26 * sizeof(int));
            
            // 重建完整圖 (A + B)
            const int b_matrix_topo[4][4] = {{1, 1, 0, 0}, {1, 1, 1, 0}, {0, 0, 1, 1}, {1, 0, 0, 1}};
            for(int i=0; i<4; ++i) {
                for(int j=0; j<22; ++j) G_mem.H_topo[i][j] = best_matrix_found[i][j];
                for(int j=0; j<4; ++j) G_mem.H_topo[i][j+22] = b_matrix_topo[i][j];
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

    // --- 5. 清理 ---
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
    // 確保上下文指針有效
    if (!context) {
        return (FitnessResult){DBL_MAX, false};
    }
    OptimizationState *state = (OptimizationState *)context;

    FitnessResult result = {DBL_MAX, false};
    
    // 為每個評估創建一個臨時的 Protograph 結構
    Protograph *G = create_protograph(4, 26);
    if (!G) return result;

    // --- 1. 構建完整的 4x26 測試矩陣 ---
    
    // 1a. 複製 DE 生成的 A 區塊 (包含 0, 1, 2)
    for (int i = 0; i < DESIGNABLE_ROWS_A; ++i) {
        for (int j = 0; j < DESIGNABLE_COLS_A; ++j) {
            // 直接複製數值：0, 1 或 2 (Double Edge)
            G->H_topo[i][j] = matrix_A[i][j];
        }
    }
    
    // 1b. 填充固定的 4x4 B 區塊 (標準 5G BG1 結構)
    const int b_matrix_topo[4][4] = {{1, 1, 0, 0}, {1, 1, 1, 0}, {0, 0, 1, 1}, {1, 0, 0, 1}};
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            G->H_topo[i][j + DESIGNABLE_COLS_A] = b_matrix_topo[i][j];
        }
    }

    // --- 2. 多目標 PEXIT 評估 ---
    
    // 目標 1: R = 22/25 (打孔 Col 0 - 雙邊節點)
    const int punc_22_25[] = {0}; 
    const double rate_22_25 = 22.0 / 25.0;
    PEXIT_Result res_22_25 = find_single_pexit_threshold(rate_22_25, 4, (const int *const *)G->H_topo, G->rows, G->cols, punc_22_25, 1);
    double thresh_22_25 = (res_22_25.code_rate > 0) ? res_22_25.threshold_ebn0_db : DBL_MAX;

    // 如果第一個目標就失敗了，可以提前剪枝以節省時間 (可選，這裡為了完整性繼續跑)
    
    // 目標 2: R = 11/12 (打孔 Col 0 和 Col 25)
    const int punc_11_12[] = {0, 25};
    const double rate_11_12 = 22.0 / 24.0;
    PEXIT_Result res_11_12 = find_single_pexit_threshold(rate_11_12, 4, (const int *const *)G->H_topo, G->rows, G->cols, punc_11_12, 2);
    double thresh_22_24 = (res_11_12.code_rate > 0) ? res_11_12.threshold_ebn0_db : DBL_MAX;

    // --- 3. 計算綜合適應度 ---
    if (thresh_22_25 != DBL_MAX && thresh_22_24 != DBL_MAX) {
        // Fitness = 兩者閾值之和 (越小越好)
        result.threshold_ebn0_db = thresh_22_25 + thresh_22_24;
        result.constructible = true;
    } else {
        result.threshold_ebn0_db = DBL_MAX;
        result.constructible = false;
    }

    // --- 4. 線程安全地更新全局最佳結果並保存 ---
    // 只有當找到比當前全局最佳更好的結果時才進入臨界區
    if (result.constructible && result.threshold_ebn0_db < state->global_best_fitness) {
        #pragma omp critical
        {
            // 再次檢查 (Double-Checked Locking pattern)，防止其他線程剛剛已經更新了
            if (result.threshold_ebn0_db < state->global_best_fitness) {
                
                // 更新狀態
                state->global_best_fitness = result.threshold_ebn0_db;
                state->best_thresh_22_25 = thresh_22_25;
                state->best_thresh_22_24 = thresh_22_24;
                state->generation_found = current_generation + 1;
                
                // 計算一些統計信息用於文件名
                int total_edges = 0, max_weight = 0;
                for (int j = 0; j < DESIGNABLE_COLS_A; ++j) {
                    int current_col_weight = 0;
                    for (int i = 0; i < DESIGNABLE_ROWS_A; ++i) {
                        // 這裡 2 算作 2 條邊嗎？通常統計邊數是按非零元素算，還是按權重算？
                        // 為了和 DE 中的修復邏輯一致，這裡按權重算 (0, 1, 2)
                        current_col_weight += matrix_A[i][j]; 
                    }
                    total_edges += current_col_weight;
                    if (current_col_weight > max_weight) max_weight = current_col_weight;
                }
                state->best_E_so_far = total_edges;
                state->best_W_so_far = max_weight;

                printf("\n    *** [CALLBACK Thread %d] New Best! SumFit: %.4f (T25:%.4f, T24:%.4f) ***\n", 
                       thread_id, state->global_best_fitness, state->best_thresh_22_25, state->best_thresh_22_24);

                // 保存到文件
                char filename[FILENAME_BUFFER_SIZE];
                snprintf(filename, sizeof(filename), "BEST_A_BLOCK_DIRECT_Gen%d_E%d_W%d_SumFit%.4f_T25_%.4f_T24_%.4f.txt", 
                         state->generation_found, state->best_E_so_far, state->best_W_so_far, 
                         state->global_best_fitness, state->best_thresh_22_25, state->best_thresh_22_24);
                
                export_topology_to_file(G, filename, matrix_A);
            }
        }
    }
    
    free_protograph(G);
    return result;
}

// =====================================================================================
// --- 實現：輔助與分析函數 ---
// =====================================================================================

void analyze_puncturing_for_A_block(const Protograph *G)
{
    printf("\n[PUNCTURE_ANALYSIS] Performing comprehensive puncturing analysis...\n");
    FILE *f = fopen("core_graph_puncture_analysis_final.txt", "w");
    if (!f) return;

    fprintf(f, "# Comprehensive Puncturing Analysis\n");
    fprintf(f, "# Mode: Direct Optimization with Double-Edge Support on Col 0\n");
    fprintf(f, "# Thresholds are Eb/N0 (dB)\n\n");

    const int main_thread_id = 0; // 分析階段單線程執行

    // 1. 分析 R=22/25 (單打孔)
    fprintf(f, "--- Rate = 22/25 (Single Puncture) ---\n");
    printf("  > Analyzing R=22/25...\n");
    // 優先測試 Col 0 (Double Edge Node)
    {
        int punc[] = {0};
        PEXIT_Result res = find_single_pexit_threshold(22.0 / 25.0, 4, (const int *const *)G->H_topo, G->rows, G->cols, punc, 1);
        fprintf(f, "Puncture {0}: %.6f dB\n", res.threshold_ebn0_db);
    }


    // 2. 分析 R=11/12 (雙打孔)
    fprintf(f, "\n--- Rate = 22/24 (Double Puncture) ---\n");
    printf("  > Analyzing R=11/12...\n");
    // 優先測試 {0, 25}
    {
        int punc[] = {0, 25};
        PEXIT_Result res = find_single_pexit_threshold(22.0 / 24.0, 4, (const int *const *)G->H_topo, G->rows, G->cols, punc, 2);
        fprintf(f, "Puncture {0, 25}: %.6f dB\n", res.threshold_ebn0_db);
    }

    fclose(f);
    printf("[PUNCTURE_ANALYSIS] Complete. Results saved to core_graph_puncture_analysis_final.txt\n");
}

void export_topology_to_file(const Protograph *G, const char *filename, const uint8_t (*matrix_A)[DESIGNABLE_COLS_A])
{
    if (!G || !G->H_topo) return;
    FILE *f = fopen(filename, "w");
    if (!f) {
        fprintf(stderr, "[ERROR] Could not open file %s for writing.\n", filename);
        return;
    }

    fprintf(f, "# Protograph Topology (%dx%d) - Direct Optimization (0/1/2)\n", G->rows, G->cols);
    
    // 輸出統計信息
    if (matrix_A) {
        int total_weight = 0;
        int max_col_w = 0;
        fprintf(f, "# Column Weights (A-Block): [ ");
        for (int j = 0; j < DESIGNABLE_COLS_A; ++j) {
            int w = 0;
            for(int i=0; i<DESIGNABLE_ROWS_A; ++i) w += matrix_A[i][j];
            fprintf(f, "%d ", w);
            total_weight += w;
            if (w > max_col_w) max_col_w = w;
        }
        fprintf(f, "]\n");
        fprintf(f, "# Total Weight (A): %d, Max Col Weight (A): %d\n", total_weight, max_col_w);
        fprintf(f, "# NOTE: '2' indicates a double-edge connection.\n");
    }

    // 輸出矩陣內容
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
            // Error handling...
            for(int k=0; k<i; ++k) free(topo[k]);
            free(topo); fclose(f); return NULL;
        }
    }

    char line[4096];
    int row_idx = 0;
    while (fgets(line, sizeof(line), f) && row_idx < rows) {
        // Skip comments and empty lines
        if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') continue;
        
        char *ptr = line;
        int col_idx = 0;
        while (col_idx < cols) {
            // Skip whitespace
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