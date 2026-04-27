#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <time.h>
#include <omp.h>

#include "header.h"
#include "rand_t_c.h"
#include "pexit_utils.h"
#include "qam256_mi_lookup.h"
#include "pexit_analysis.h"

#define NUM_THREADS 22
#define CORE_ROWS 4
#define CORE_COLS 48
#define KB 44
#define TARGET_EDGES 143

/* 函式宣告 */
static bool load_matrix(const char* filename, int H[CORE_ROWS][CORE_COLS]);
static bool save_matrix(const char* filename, const int H[CORE_ROWS][CORE_COLS]);
static int count_total_edges(const int H[CORE_ROWS][CORE_COLS]);
static int count_col_weight(const int H[CORE_ROWS][CORE_COLS], int col);
static bool evaluate_core(const int H[CORE_ROWS][CORE_COLS], double* t_main, double* t_aux, double* fitness);

int main(int argc, char** argv)
{
    clock_t start_time = clock();
    const char* input_file = (argc >= 2) ? argv[1] : "best_core_4x48.txt";
    const char* output_file = (argc >= 3) ? argv[2] : "pruned_core_4x48_152edges.txt";

    omp_set_num_threads(NUM_THREADS);
    printf("=========================================================\n");
    printf("   LDPC Core Matrix Edge Pruning Tool (Greedy Search)    \n");
    printf("=========================================================\n");
    printf("[CONFIG] Threads = %d\n", NUM_THREADS);
    printf("[CONFIG] Input File = %s\n", input_file);
    printf("[CONFIG] Output File = %s\n", output_file);
    printf("[CONFIG] Target Edges = %d\n", TARGET_EDGES);

    /* 1. 初始化查表檔 */
    if (!load_qam256_mi_table("MI_3GPP_256QAM_4Unique_EbN0.csv")) {
        fprintf(stderr, "[FATAL] Failed to load MI_3GPP_256QAM_4Unique_EbN0.csv\n");
        return -1;
    }

    /* 2. 載入矩陣並檢查初始邊數 */
    int H_current[CORE_ROWS][CORE_COLS];
    if (!load_matrix(input_file, H_current)) {
        fprintf(stderr, "[FATAL] Failed to load matrix from %s\n", input_file);
        free_qam256_mi_table();
        return -1;
    }

    int current_edges = count_total_edges(H_current);
    printf("[STATUS] Initial total edges = %d\n", current_edges);

    if (current_edges <= TARGET_EDGES) {
        printf("[INFO] The matrix already has %d edges (<= %d). No pruning needed.\n", current_edges, TARGET_EDGES);
        free_qam256_mi_table();
        return 0;
    }

    /* 3. 評估基準線 (Baseline Evaluation) */
    double base_t_main, base_t_aux, base_fitness;
    if (!evaluate_core(H_current, &base_t_main, &base_t_aux, &base_fitness)) {
        fprintf(stderr, "[FATAL] Initial matrix is not constructible or PEXIT failed!\n");
        free_qam256_mi_table();
        return -1;
    }
    printf("\n[BASELINE] Rate 44/48 Threshold: %.6f dB\n", base_t_main);
    printf("[BASELINE] Rate 0.9258 Threshold: %.6f dB\n", base_t_aux);
    printf("[BASELINE] Initial Total Fitness: %.6f\n\n", base_fitness);

    /* 4. 貪婪反向淘汰核心迴圈 (Greedy Backward Elimination) */
    int edges_to_remove = current_edges - TARGET_EDGES;
    printf(">>> Starting Pruning Phase: Need to remove %d edges from info section (cols 0~43) <<<\n", edges_to_remove);

    for (int step = 1; step <= edges_to_remove; ++step) {
        double best_fitness = DBL_MAX;
        int best_r = -1;
        int best_c = -1;
        double best_t_main = 0, best_t_aux = 0;

        // 用一維陣列儲存 176 個候選位置 (4 x 44) 的 PEXIT 結果
        int num_candidates = CORE_ROWS * KB;
        double candidate_fitness[176];
        double candidate_t_main[176];
        double candidate_t_aux[176];

        for (int i = 0; i < num_candidates; i++) {
            candidate_fitness[i] = DBL_MAX;
        }

        /* 透過 OpenMP 平行測試拔除每一條邊 */
#pragma omp parallel for schedule(dynamic)
        for (int idx = 0; idx < num_candidates; ++idx) {
            int r = idx / KB;
            int c = idx % KB;

            // 只有當該位置是 '1' 時才進行測試
            if (H_current[r][c] == 1) {
                // 防呆機制：確保拔除這條邊後，該變數節點(Column)不會變成全 0 (Degree 0)
                int col_wt = count_col_weight(H_current, c);
                if (col_wt <= 1) {
                    continue; // 拔掉就會變成 0，絕對不允許，直接跳過
                }

                // 複製一份暫存矩陣並進行刪邊
                int H_local[CORE_ROWS][CORE_COLS];
                memcpy(H_local, H_current, sizeof(H_local));
                H_local[r][c] = 0;

                double t_main, t_aux, fit;
                if (evaluate_core(H_local, &t_main, &t_aux, &fit)) {
                    candidate_fitness[idx] = fit;
                    candidate_t_main[idx] = t_main;
                    candidate_t_aux[idx] = t_aux;
                }
            }
        }

        /* 在所有合法的刪邊選擇中，找出犧牲最小 (Fitness 最低) 的那一個 */
        for (int idx = 0; idx < num_candidates; ++idx) {
            if (candidate_fitness[idx] < best_fitness) {
                best_fitness = candidate_fitness[idx];
                best_t_main = candidate_t_main[idx];
                best_t_aux = candidate_t_aux[idx];
                best_r = idx / KB;
                best_c = idx % KB;
            }
        }

        /* 判斷是否卡死 (所有刪除方案都會導致無法解碼) */
        if (best_r == -1 || best_fitness == DBL_MAX) {
            fprintf(stderr, "\n[WARNING] Pruning stuck at %d edges! Cannot safely remove any more edges without breaking PEXIT.\n", current_edges);
            break;
        }

        /* 確定斬首，正式從矩陣中刪除該邊 */
        H_current[best_r][best_c] = 0;
        current_edges--;

        printf("[Step %02d/%02d] Removed edge at (%d, %02d) | Edges Left: %d | New Fitness: %.6f (Loss: %+.6f)\n",
            step, edges_to_remove, best_r, best_c, current_edges, best_fitness, best_fitness - base_fitness);
    }

    /* 5. 結果總結與儲存 */
    printf("\n=========================================================\n");
    printf("[FINAL REPORT]\n");
    printf("Final Edges: %d (Target was %d)\n", current_edges, TARGET_EDGES);

    double final_t_main, final_t_aux, final_fitness;
    evaluate_core(H_current, &final_t_main, &final_t_aux, &final_fitness);

    printf("Final Rate 44/48 Threshold: %.6f dB (Penalty: %+.6f dB)\n", final_t_main, final_t_main - base_t_main);
    printf("Final Rate 0.9258 Threshold: %.6f dB (Penalty: %+.6f dB)\n", final_t_aux, final_t_aux - base_t_aux);
    printf("Final Total Fitness: %.6f (Total Penalty: %+.6f)\n", final_fitness, final_fitness - base_fitness);
    printf("=========================================================\n");

    if (save_matrix(output_file, H_current)) {
        printf("[SUCCESS] Pruned matrix successfully saved to: %s\n", output_file);
    }
    else {
        fprintf(stderr, "[ERROR] Failed to save output matrix!\n");
    }

    free_qam256_mi_table();
    printf("[DONE] Total execution time: %.2f seconds\n", (double)(clock() - start_time) / CLOCKS_PER_SEC);
    return 0;
}

/* ================== 輔助函式實作 ================== */

static bool evaluate_core(const int H[CORE_ROWS][CORE_COLS], double* t_main, double* t_aux, double* fitness)
{
    const int* row_ptrs[CORE_ROWS];
    for (int i = 0; i < CORE_ROWS; ++i) {
        row_ptrs[i] = H[i];
    }

    double scales[CORE_COLS];
    for (int k = 0; k < CORE_COLS; ++k) scales[k] = 1.0;

    // 評估碼率 44/48
    PEXIT_Result r_main = find_single_pexit_threshold(44.0 / 48.0,
        CORE_ROWS,
        (const int* const*)row_ptrs,
        CORE_ROWS,
        CORE_COLS,
        scales);
    *t_main = (r_main.code_rate > 0) ? r_main.threshold_ebn0_db : 100.0;

    // 評估碼率 0.9258
    for (int k = 0; k < CORE_COLS; ++k) scales[k] = 1.0;
    scales[47] = 0.5264; // 對最後一欄的 Scaling
    PEXIT_Result r_aux = find_single_pexit_threshold(0.9258,
        CORE_ROWS,
        (const int* const*)row_ptrs,
        CORE_ROWS,
        CORE_COLS,
        scales);
    *t_aux = (r_aux.code_rate > 0) ? r_aux.threshold_ebn0_db : 100.0;

    // 若兩個碼率都能解出合理的門檻 (< 50 dB)，則視為合法
    if (*t_main < 50.0 && *t_aux < 50.0) {
        *fitness = *t_main + *t_aux;
        return true;
    }

    *fitness = DBL_MAX;
    return false;
}

static int count_total_edges(const int H[CORE_ROWS][CORE_COLS])
{
    int count = 0;
    for (int i = 0; i < CORE_ROWS; ++i) {
        for (int j = 0; j < CORE_COLS; ++j) {
            if (H[i][j] == 1) count++;
        }
    }
    return count;
}

static int count_col_weight(const int H[CORE_ROWS][CORE_COLS], int col)
{
    int weight = 0;
    for (int i = 0; i < CORE_ROWS; ++i) {
        if (H[i][col] == 1) weight++;
    }
    return weight;
}

static bool load_matrix(const char* filename, int H[CORE_ROWS][CORE_COLS])
{
    FILE* fp = fopen(filename, "r");
    if (!fp) return false;
    for (int i = 0; i < CORE_ROWS; ++i) {
        for (int j = 0; j < CORE_COLS; ++j) {
            if (fscanf(fp, "%d", &H[i][j]) != 1) {
                fclose(fp);
                return false;
            }
        }
    }
    fclose(fp);
    return true;
}

static bool save_matrix(const char* filename, const int H[CORE_ROWS][CORE_COLS])
{
    FILE* fp = fopen(filename, "w");
    if (!fp) return false;
    for (int i = 0; i < CORE_ROWS; ++i) {
        for (int j = 0; j < CORE_COLS; ++j) {
            fprintf(fp, "%d", H[i][j]);
            if (j + 1 < CORE_COLS) fputc(' ', fp);
        }
        fputc('\n', fp);
    }
    fclose(fp);
    return true;
}