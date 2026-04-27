#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <assert.h>
#include <time.h>
#include <errno.h>
#include <sys/types.h>
#ifdef _WIN32
#include <direct.h>
#else
#include <sys/stat.h>
#endif
#include <omp.h>

#include "header.h"
#include "rand_t_c.h"
#include "pexit_utils.h"
#include "qam256_mi_lookup.h"
#include "pexit_analysis.h"
#include "pexit_search.h"
#include "protograph_utils.h"
#include "de_optimizer.h"

#define NUM_THREADS 22
#define KB 44
#define FINAL_ROWS 23  
#define FINAL_COLS 67
#define SUMMARY_DESC_LEN 512

/* 專屬配置：單次透支上限 (最多只能比 Base 多借幾條邊) */
#define MAX_BORROW_EDGES 4

/* BG1 標準參考基準 (Step 1 ~ 19，對應 49欄 ~ 67欄) */
const double BG1_THRES[19] = {
    15.5028, 15.1096, 14.8001, 14.4995, 14.2332, 13.9502, 13.7446, 13.5340,
    13.2329, 12.9194, 12.6913, 12.4600, 12.2675, 12.0692, 11.8412, 11.6058,
    11.4655, 11.3338, 11.1992
};
const int BG1_EDGES[19] = {
    155, 158, 166, 174, 183, 192, 199, 206, 216, 226,
    235, 244, 251, 258, 266, 274, 281, 288, 294
};

typedef enum { STEP_EXTENSION = 2 } StepType;

typedef struct {
    int step_index;
    StepType type;
    int rows_after;
    int cols_after;
    double code_rate;
    double threshold_main;
    double threshold_aux;
    double fitness;
    int parent_row;
    int new_row_index;
    int new_col_index;
    int support_weight;
    int active_positions[FINAL_COLS];
    int active_count;
    char description[SUMMARY_DESC_LEN];
} StepInfo;

static void clear_matrix_state(MatrixState* state);
static bool ensure_output_dir(const char* dirpath);
static double compute_rate_from_cols(int cols);
static int count_total_edges(const MatrixState* state);
static bool load_specific_matrix(const char* filename, int target_rows, int target_cols, MatrixState* state);
static bool save_matrix_to_file(const char* filename, const MatrixState* state);
static bool save_step_summary_to_file(const char* filename, const MatrixState* state, const StepInfo* info);

static StepFitness evaluate_current_matrix(const MatrixState* state, double target_rate, void* pexit_context, StepInfo* info);
static bool build_one_extension_step(const MatrixState* cur, const Individual_ExtStep* ind, MatrixState* next, StepInfo* info);
static FitnessResult fitness_ext_candidate(const MatrixState* cur, const Individual_ExtStep* ind, void* context, int thread_id);

static int run_resume_extension_pipeline(const char* input_matrix_file, const char* output_dir, void* pexit_context);


int main(int argc, char** argv)
{
    clock_t start_time = clock();
    /* 預設讀取 step_14_matrix.txt 作為起點 */
    const char* input_matrix_file = (argc >= 2) ? argv[1] : "split_extension_outputs/step_14_matrix.txt";
    const char* output_dir = (argc >= 3) ? argv[2] : "split_extension_outputs";

    omp_set_num_threads(NUM_THREADS);
    printf("--- RESUME MODE: Paced Extension Constructor (Step 15~19) ---\n");
    printf("[CONFIG] Threads=%d\n", NUM_THREADS);
    printf("[CONFIG] Input matrix file=%s\n", input_matrix_file);
    printf("[CONFIG] Output dir=%s\n", output_dir);
    printf("[CONFIG] Strategy: Smart Budgeting + Early Stop + Max Borrow %d\n", MAX_BORROW_EDGES);

    rand_init_parallel(NUM_THREADS, "resume_extension_pipeline_parallel");
    if (!load_qam256_mi_table("MI_3GPP_256QAM_4Unique_EbN0.csv")) {
        fprintf(stderr, "[FATAL] Failed to load MI_3GPP_256QAM_4Unique_EbN0.csv\n");
        rand_free_parallel();
        return -1;
    }

    int ret = run_resume_extension_pipeline(input_matrix_file, output_dir, NULL);

    free_qam256_mi_table();
    rand_free_parallel();
    printf("[DONE] Total execution time: %.2f seconds\n", (double)(clock() - start_time) / CLOCKS_PER_SEC);
    return ret;
}

static int run_resume_extension_pipeline(const char* input_matrix_file, const char* output_dir, void* pexit_context)
{
    if (!ensure_output_dir(output_dir)) {
        fprintf(stderr, "[ERROR] Failed to access output directory: %s\n", output_dir);
        return -1;
    }

    MatrixState cur;
    clear_matrix_state(&cur);

    // Step 14 結束時，矩陣應該要是 18x62
    int start_rows = 18;
    int start_cols = 62;

    if (!load_specific_matrix(input_matrix_file, start_rows, start_cols, &cur)) {
        fprintf(stderr, "[ERROR] Failed to load %dx%d matrix from %s\n", start_rows, start_cols, input_matrix_file);
        return -2;
    }

    int current_total_edges = count_total_edges(&cur);
    printf("[LOAD] Matrix successfully loaded: %d x %d (Current edges = %d)\n", cur.rows, cur.cols, current_total_edges);

    printf("\n==========================================================================\n");
    printf("  STARTING FINAL SPRINT: Step 15 to 19 (Paced Edge Allocation)\n");
    printf("==========================================================================\n");

    for (int step = 15; step <= 19; ++step) {
        MatrixState next_mat;
        StepInfo next_info;
        clear_matrix_state(&next_mat);
        memset(&next_info, 0, sizeof(next_info));

        int step_idx = step - 1;
        double bg1_thres = BG1_THRES[step_idx];
        double target_soft = bg1_thres - 0.10; // 理想目標: 好 0.1 dB
        double target_hard = bg1_thres - 0.05; // 絕對底線: 好 0.05 dB
        int max_allowed_edges = BG1_EDGES[step_idx];

        int bg1_delta = BG1_EDGES[step_idx] - BG1_EDGES[step_idx - 1];
        int surplus = max_allowed_edges - current_total_edges;

        // 1. 計算起步預算 (bg1_delta + 5% of surplus)
        int base_ext_total = bg1_delta + (int)floor(surplus * 0.05);
        int base_prefix_limit = base_ext_total - 1; // 扣掉右側的 1 條 Anchor 邊

        // 2. 設定上限與防呆鎖定
        int max_possible_prefix = surplus - 1;
        if (base_prefix_limit < STEPWISE_MIN_EXT_WEIGHT) base_prefix_limit = STEPWISE_MIN_EXT_WEIGHT;
        if (max_possible_prefix < STEPWISE_MIN_EXT_WEIGHT) max_possible_prefix = STEPWISE_MIN_EXT_WEIGHT;

        // 機制 A: 絕對透支上限 (最多比 Base 多借 MAX_BORROW_EDGES)
        int absolute_max_prefix = base_prefix_limit + MAX_BORROW_EDGES;
        if (absolute_max_prefix > max_possible_prefix) absolute_max_prefix = max_possible_prefix;
        if (base_prefix_limit > absolute_max_prefix) base_prefix_limit = absolute_max_prefix; // 防呆交錯

        printf("\n[STEP %02d] Cur: %dx%d (Edges: %d) -> Target: %dx%d (Max Edges: %d)\n",
            step, cur.rows, cur.cols, current_total_edges, cur.rows + 1, cur.cols + 1, max_allowed_edges);
        printf("          BG1 Ref Threshold : %.4f dB\n", bg1_thres);
        printf("          Soft Target (-0.1): <= %.4f dB\n", target_soft);
        printf("          Hard Limit (-0.05): <= %.4f dB\n", target_hard);
        printf("          -> Budget: Surplus = %d, BG1 Delta = %d\n", surplus, bg1_delta);
        printf("          -> Paced Prefix Weight limits: [%d to %d] (Max Borrow: %d)\n",
            base_prefix_limit, absolute_max_prefix, MAX_BORROW_EDGES);

        Individual_ExtStep best_ext_ind;
        FitnessResult best_ext_fit;
        best_ext_fit.fitness = DBL_MAX;
        int used_weight = 0;

        // ====================================================================
        // 漸進增邊迴圈 (Paced Extension Loop)
        // ====================================================================
        for (int w = base_prefix_limit; w <= absolute_max_prefix; ++w) {
            printf("          -> Trying Extension with max prefix weight %d... ", w);
            Individual_ExtStep temp_ind;
            FitnessResult temp_fit;

            if (run_de_optimizer_extension_step(&cur, w, fitness_ext_candidate, pexit_context, &temp_ind, &temp_fit)) {
                printf("Thres = %.4f dB", temp_fit.threshold_main_db);

                // 記錄歷代最佳
                if (temp_fit.constructible && temp_fit.fitness < best_ext_fit.fitness) {
                    best_ext_fit = temp_fit;
                    best_ext_ind = temp_ind;
                    used_weight = w;
                }

                // 機制 B-1: 達到理想 Soft Target
                if (temp_fit.threshold_main_db <= target_soft) {
                    printf("  -> [MET SOFT TARGET 🎯] Stopping edge increment.\n");
                    break;
                }
                // 機制 B-2: 保底知足常樂 (達 Hard Limit 且已多借 2 條邊)
                else if (temp_fit.threshold_main_db <= target_hard && w >= base_prefix_limit + 2) {
                    printf("  -> [SATISFIED 🛡️] Met Hard Limit & borrowed 2 edges. Stopping early to save budget.\n");
                    break;
                }
                else {
                    printf("\n");
                }
            }
            else {
                printf("Failed to construct.\n");
            }
        }

        // ====================================================================
        // 最終底線防護與套用
        // ====================================================================
        if (best_ext_fit.fitness == DBL_MAX) {
            fprintf(stderr, "\n[FATAL ERROR] Extension completely failed to construct at Step %d!\n", step);
            return -101;
        }

        build_one_extension_step(&cur, &best_ext_ind, &next_mat, &next_info);
        evaluate_current_matrix(&next_mat, compute_rate_from_cols(next_mat.cols), pexit_context, &next_info);

        if (next_info.threshold_main > target_hard) {
            fprintf(stderr, "\n[FATAL ERROR] Best found threshold %.4f dB exceeds HARD LIMIT %.4f dB!\n",
                next_info.threshold_main, target_hard);
            fprintf(stderr, "Physical limit reached at Step %d. You may need to relax constraints or increase DE population.\n", step);
            return -102;
        }

        current_total_edges = count_total_edges(&next_mat);

        char fsum[512], fmat[512];
        snprintf(fsum, sizeof(fsum), "%s/step_%02d_summary.txt", output_dir, step);
        snprintf(fmat, sizeof(fmat), "%s/step_%02d_matrix.txt", output_dir, step);

        printf("[STEP %02d] RESULT: Mode=EXTEN | Rate=44/%d=%.4f | Prefix W=%d | Threshold=%.4f dB | Final Edges=%d\n",
            step, next_mat.cols, next_info.code_rate, used_weight, next_info.threshold_main, current_total_edges);

        save_step_summary_to_file(fsum, &next_mat, &next_info);
        save_matrix_to_file(fmat, &next_mat);

        cur = next_mat;
    }

    printf("\n[SUCCESS] Matrix generation completed up to Step 19! Final Matrix saved to: %s\n", output_dir);
    return 0;
}

/* ============================================================
   Helper Functions (無 Split 負擔)
   ============================================================ */

static bool load_specific_matrix(const char* filename, int target_rows, int target_cols, MatrixState* state) {
    FILE* fp = fopen(filename, "r");
    if (!fp) return false;
    clear_matrix_state(state);
    state->rows = target_rows;
    state->cols = target_cols;
    for (int i = 0; i < target_rows; ++i) {
        for (int j = 0; j < target_cols; ++j) {
            if (fscanf(fp, "%d", &state->H[i][j]) != 1) { fclose(fp); return false; }
        }
    }
    fclose(fp);
    return true;
}

static int count_total_edges(const MatrixState* state) {
    int edges = 0;
    for (int i = 0; i < state->rows; ++i) {
        for (int j = 0; j < state->cols; ++j) {
            if (state->H[i][j] == 1) edges++;
        }
    }
    return edges;
}

static FitnessResult fitness_ext_candidate(const MatrixState* cur, const Individual_ExtStep* ind, void* context, int thread_id) {
    (void)thread_id;
    MatrixState next;
    StepInfo info;
    clear_matrix_state(&next);
    memset(&info, 0, sizeof(info));
    if (!build_one_extension_step(cur, ind, &next, &info)) {
        FitnessResult bad = { 100.0, NAN, DBL_MAX, false };
        return bad;
    }
    return evaluate_current_matrix(&next, compute_rate_from_cols(next.cols), context, &info);
}

static bool build_one_extension_step(const MatrixState* cur, const Individual_ExtStep* ind, MatrixState* next, StepInfo* info) {
    if (cur->rows + 1 > FINAL_ROWS || cur->cols + 1 > FINAL_COLS) return false;

    clear_matrix_state(next);
    next->rows = cur->rows + 1;
    next->cols = cur->cols + 1;

    for (int i = 0; i < cur->rows; ++i) {
        for (int j = 0; j < cur->cols; ++j) next->H[i][j] = cur->H[i][j];
    }

    const int new_row = cur->rows;
    const int new_col = cur->cols;
    const int optimize_limit = stepwise_min_int(cur->cols, FIRST_OPT_COLS);
    int active_count = 0;

    for (int j = 0; j < optimize_limit; ++j) {
        next->H[new_row][j] = ind->new_row_mask[j] ? 1 : 0;
        if (next->H[new_row][j]) info->active_positions[active_count++] = j;
    }
    for (int j = optimize_limit; j < cur->cols; ++j) {
        next->H[new_row][j] = 0;
    }

    next->H[new_row][new_col] = 1; // Anchor bit

    info->step_index = cur->rows - 4 + 1; // Core rows is 4
    info->type = STEP_EXTENSION;
    info->rows_after = next->rows;
    info->cols_after = next->cols;
    info->code_rate = compute_rate_from_cols(next->cols);
    info->parent_row = -1;
    info->new_row_index = new_row;
    info->new_col_index = new_col;
    info->support_weight = active_count;
    info->active_count = active_count;
    snprintf(info->description, sizeof(info->description),
        "Add extension row %d with %d active positions over information/core prefix and nested parity anchor column %d.",
        new_row, active_count, new_col);
    return true;
}

static StepFitness evaluate_current_matrix(const MatrixState* state, double target_rate, void* pexit_context, StepInfo* info) {
    (void)pexit_context;
    StepFitness fit;
    fit.threshold_main_db = 100.0;
    fit.threshold_aux_db = NAN;
    fit.fitness = DBL_MAX;
    fit.constructible = false;

    const int* row_ptrs[FINAL_ROWS] = { 0 };
    for (int i = 0; i < state->rows; ++i) row_ptrs[i] = state->H[i];

    double scales[FINAL_COLS];
    for (int k = 0; k < state->cols; ++k) scales[k] = 1.0;

    PEXIT_Result r = find_single_pexit_threshold(target_rate, state->rows, (const int* const*)row_ptrs, state->rows, state->cols, scales);
    double t = (r.code_rate > 0) ? r.threshold_ebn0_db : 100.0;
    if (t < 50.0) {
        fit.threshold_main_db = t;
        fit.fitness = t;
        fit.constructible = true;
    }

    if (info) {
        info->rows_after = state->rows;
        info->cols_after = state->cols;
        info->code_rate = target_rate;
        info->threshold_main = fit.threshold_main_db;
        info->threshold_aux = NAN;
        info->fitness = fit.fitness;
    }
    return fit;
}

static void clear_matrix_state(MatrixState* state) { memset(state, 0, sizeof(*state)); }
static double compute_rate_from_cols(int cols) { return (cols > 0) ? ((double)KB / (double)cols) : 0.0; }

static bool ensure_output_dir(const char* dirpath) {
#ifdef _WIN32
    if (_mkdir(dirpath) == 0) return true;
#else
    if (mkdir(dirpath, 0755) == 0) return true;
#endif
    if (errno == EEXIST) return true;
    return false;
}

static bool save_matrix_to_file(const char* filename, const MatrixState* state) {
    FILE* fp = fopen(filename, "w");
    if (!fp) return false;
    for (int i = 0; i < state->rows; ++i) {
        for (int j = 0; j < state->cols; ++j) {
            fprintf(fp, "%d", state->H[i][j]);
            if (j + 1 < state->cols) fputc(' ', fp);
        }
        fputc('\n', fp);
    }
    fclose(fp);
    return true;
}

static bool save_step_summary_to_file(const char* filename, const MatrixState* state, const StepInfo* info) {
    FILE* fp = fopen(filename, "w");
    if (!fp) return false;
    fprintf(fp, "Step: %d\nType: EXTENSION\nMatrix size: %d x %d\n", info->step_index, state->rows, state->cols);
    fprintf(fp, "Rate: 44/%d = %.10f\nThreshold(main): %.10f\nFitness: %.10f\n", state->cols, info->code_rate, info->threshold_main, info->fitness);
    fprintf(fp, "New row: %d\nNew col: %d\nSupport weight: %d\nActive positions:", info->new_row_index, info->new_col_index, info->support_weight);
    for (int i = 0; i < info->active_count; ++i) fprintf(fp, " %d", info->active_positions[i]);
    fprintf(fp, "\nDescription: %s\n", info->description);
    fclose(fp);
    return true;
}