#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include <float.h>
#include <omp.h> // 引入 OpenMP

#include "header.h"
#include "rand_t_c.h"
#include "pexit_utils.h"
#include "pexit_analysis.h"
#include "pexit_search.h"
#include "protograph_utils.h"
#include "de_optimizer.h"

// =====================================================================================
// --- 全局配置 ---
// =====================================================================================

// 打孔列索引
static const int g_punctured_col_index = 0; 

// =====================================================================================
// --- 函數原型 ---
// =====================================================================================

FitnessResult_Row calculate_fitness_for_row(const Protograph *G, int row_to_design, const uint8_t *candidate_pattern, int current_generation, void *context);
void export_topology_to_file(const Protograph *G, const char *filename);
int **load_core_topology(const char *filename, int rows, int cols);
void free_topology(int **topo, int rows);

// =====================================================================================
// --- 主程序 (Main Function) - C/D 區塊逐行設計流程 ---
// =====================================================================================
int main()
{
    clock_t start_time = clock();
    printf("--- LDPC BG1' Progressive Row-by-Row Design Tool (C/D Blocks) ---\n");
    printf("--- Strategy: Unconstrained Row-Weight DE with OpenMP & Mixed Double-Edge Core ---\n");
    printf("=====================================================================\n");
    
    // 初始化隨機數種子 (主執行緒)
    rand_init("a_very_good_and_reproducible_random_seed_for_rows_v4_mixed");

    // 設置 OpenMP 執行緒數
    int num_threads = 23;
    omp_set_num_threads(num_threads);
    printf("[INIT] OpenMP configured to use %d threads.\n", num_threads);

    // --- 步驟 1: 創建一個 45x67 的空基圖 ---
    Protograph *G = create_protograph(NEW_BG_ROWS, NEW_BG_COLS);
    if (!G) return 1;

    // --- 步驟 2: 加載並固化已優化好的 A 區塊 (4x22) 和 B 區塊 (4x4) ---
    // [使用者注意]: 請確保此檔名對應到您已經包含 0/1/2 的最佳 A 區塊檔案
    const char *core_block_filename = "BEST_A_BLOCK.txt"; 
    
    printf("\n--- [PHASE 1] Loading pre-optimized 4x26 core matrix ---\n");
    int **core_topo = load_core_topology(core_block_filename, 4, 26);
    if (!core_topo) {
        fprintf(stderr, "[ERROR] Failed to load core block. Please check filename: %s\n", core_block_filename);
        free_protograph(G);
        return 1;
    }

    // 將核心區塊複製到主圖中
    // MODIFIED: 這裡直接複製檔案中的值 (包含 0, 1, 2)，不做額外修改
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 26; ++j) {
            G->H_topo[i][j] = core_topo[i][j];
        }
    }
    free_topology(core_topo, 4);
    printf("  > Loaded A/B blocks from: %s (Values 0/1/2 preserved)\n", core_block_filename);

    // --- 步驟 3: 逐行漸進式設計 C, D 區塊 (從第 5 行開始，Index=4) ---
    printf("\n--- [PHASE 2] Starting progressive design for C and D blocks ---\n");

    // 逐行優化：此迴圈有數據依賴，不可平行化
    for (int i = 4; i < NEW_BG_ROWS; ++i)
    {
        printf("\n--------------------------------------------------\n");
        printf("--- Designing Row %d/%d (Index %d) ---\n", i + 1, NEW_BG_ROWS, i);

        // 1. 設置 I 矩陣 (對角線)：在第 i 行，列索引 26 + (i-4) 處置 1
        int diag_col_idx = ROW_DE_VECTOR_DIM + (i - 4);
        G->H_topo[i][diag_col_idx] = 1;

        // 2. 運行 DE 優化器尋找該行的最佳 C/D 連接模式 (0~25列)
        // 注意：對於 Row >= 4，DE 只會生成 0 或 1
        uint8_t best_pattern_for_this_row[ROW_DE_VECTOR_DIM];
        run_de_optimizer_row(best_pattern_for_this_row, G, i, calculate_fitness_for_row, NULL);

        // 3. 將 DE 找到的最佳模式「固化」到主圖 G 中
        int final_weight = 0;
        for (int j = 0; j < ROW_DE_VECTOR_DIM; ++j) {
            int val = best_pattern_for_this_row[j];
            
            // MODIFIED: 直接使用 DE 輸出的值 (對於擴展行，這將是 0 或 1)
            G->H_topo[i][j] = val;
            
            if (val > 0) final_weight++; 
        }

        // 4. 計算並顯示最終確定的適應度
        FitnessResult_Row final_res = calculate_fitness_for_row(G, i, best_pattern_for_this_row, -1, NULL);

        printf("--- Row %d Fixed. Weight: %d (approx), Threshold: %.4f dB ---\n",
               i + 1, final_weight, final_res.threshold_ebn0_db);
        
        // 5. 保存中間結果
        char temp_filename[FILENAME_BUFFER_SIZE];
        snprintf(temp_filename, sizeof(temp_filename), "TEMP_BG_row_%02d.txt", i + 1);
        export_topology_to_file(G, temp_filename);
    }

    // --- 步驟 4: 匯出最終的 45x67 基圖拓撲 ---
    printf("\n\n--- [FINALIZATION] Progressive design complete. Exporting final 45x67 graph. ---\n");
    export_topology_to_file(G, "FINAL_BG_45x67_Mixed.txt");

    free_protograph(G);
    printf("\n--- Design Process Finished ---\n");
    printf("Total execution time: %.2f seconds\n", (double)(clock() - start_time) / CLOCKS_PER_SEC);
    return 0;
}

// =====================================================================================
// --- 回調/目標函數與工具函數實現 ---
// =====================================================================================

FitnessResult_Row calculate_fitness_for_row(const Protograph *G, int row_to_design, const uint8_t *candidate_pattern, int current_generation, void *context)
{
    (void)current_generation;
    (void)context;

    FitnessResult_Row result = {DBL_MAX, true};

    // 1. 創建臨時圖
    Protograph *G_temp = create_protograph(G->rows, G->cols);
    if (!G_temp) {
        result.constructible = false;
        return result;
    }

    // 2. 複製「已固化」的歷史部分
    // 注意：這會正確複製核心區塊中的 '2' (雙邊)
    for (int r = 0; r < row_to_design; ++r) {
        memcpy(G_temp->H_topo[r], G->H_topo[r], (size_t)G->cols * sizeof(int));
    }

    // 3. 複製「當前行」的 I 矩陣對角線
    int diag_col = ROW_DE_VECTOR_DIM + (row_to_design - 4);
    G_temp->H_topo[row_to_design][diag_col] = 1;

    // 4. 填入 DE 提供的「候選 C/D 模式」 (Col 0 到 25)
    // MODIFIED: 直接填入，因為 DE 已經根據行號決定了是生成 0/1 還是 0/1/2
    for (int j = 0; j < ROW_DE_VECTOR_DIM; ++j) {
        G_temp->H_topo[row_to_design][j] = candidate_pattern[j];
    }

    // 5. 計算當前階段的碼率
    int n_curr = 26 + (row_to_design - 4 + 1);
    int m_curr = row_to_design + 1;
    double code_rate = 22.0 / (double)(n_curr - 1);

    // 6. 執行 PEXIT 分析
    int punctured_list[] = {g_punctured_col_index};

    PEXIT_Result res = find_single_pexit_threshold(code_rate, m_curr,
                                                   (const int *const *)G_temp->H_topo,
                                                   G->rows, G->cols, 
                                                   punctured_list, 1);

    result.threshold_ebn0_db = (res.code_rate > 0) ? res.threshold_ebn0_db : DBL_MAX;

    free_protograph(G_temp);
    return result;
}

int **load_core_topology(const char *filename, int rows, int cols)
{
    FILE *f = fopen(filename, "r");
    if (!f) return NULL;

    int **topo = (int **)malloc((size_t)rows * sizeof(int *));
    if (!topo) { fclose(f); return NULL; }

    for (int i = 0; i < rows; ++i) {
        topo[i] = (int *)malloc((size_t)cols * sizeof(int));
        if (!topo[i]) {
            for (int k = 0; k < i; ++k) free(topo[k]);
            free(topo); fclose(f); return NULL;
        }
    }

    char line[4096];
    int row_idx = 0;
    while (fgets(line, sizeof(line), f) && row_idx < rows) {
        if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') continue;

        char *ptr = line;
        int col_idx = 0;
        while (col_idx < cols && *ptr != '\0') {
            while (*ptr == ' ' || *ptr == '\t') ptr++;
            if (*ptr == '\0' || *ptr == '\n') break;

            int val = (int)strtol(ptr, &ptr, 10);
            topo[row_idx][col_idx] = val;
            col_idx++;
        }
        row_idx++;
    }

    fclose(f);
    if (row_idx < rows) {
        free_topology(topo, rows);
        return NULL;
    }
    return topo;
}

void export_topology_to_file(const Protograph *G, const char *filename)
{
    FILE *f = fopen(filename, "w");
    if (!f) {
        fprintf(stderr, "[ERROR][EXPORT] Could not open file: %s\n", filename);
        return;
    }

    fprintf(f, "# Protograph Topology (%dx%d)\n", G->rows, G->cols);
    fprintf(f, "# Punctured Col %d (Value 2 indicates Double Edge)\n", g_punctured_col_index);
    fprintf(f, "# --------------------------------------------------------\n");

    for (int i = 0; i < G->rows; ++i) {
        for (int j = 0; j < G->cols; ++j) {
            int val = G->H_topo[i][j];
            if (val == -1) val = 0;
            fprintf(f, "%d ", val);
        }
        fprintf(f, "\n");
    }
    fclose(f);
    printf("[EXPORT] Saved topology to: %s\n", filename);
}

void free_topology(int **topo, int rows)
{
    if (!topo) return;
    for (int i = 0; i < rows; ++i) {
        if (topo[i]) free(topo[i]);
    }
    free(topo);
}