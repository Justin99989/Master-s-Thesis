#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <assert.h>
#include <time.h>
#include <errno.h>
#include <stdint.h>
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

#define NUM_THREADS 24
#define CORE_ROWS 4
#define CORE_COLS 48
#define KB 44
#define FINAL_ROWS 23
#define FINAL_COLS 67
#define TOTAL_GROWTH_STEPS (FINAL_ROWS - CORE_ROWS) /* 19 */
#define SUMMARY_DESC_LEN 512
#define SPLIT_MIN_WEIGHT 10
#define MAX_BORROW 6
#define SPLIT_TOLERANCE 0.015
#define MEMO_SIZE 8192

/* 執行配置定義 */
typedef struct
{
    double edge_penalty_base;
    double target_hard_offset;
    int cache_top_k;
    double split_bias;
} RunConfig;

/* 失敗型態分類 */
typedef enum
{
    FAIL_NONE = 0,
    FAIL_THRES_NOT_MET,
    FAIL_EDGE_EXCEED,
    FAIL_MATH_BOUND,
    FAIL_EXHAUSTED
} FailReason;

static const double BG1_THRES[19] = {
    15.5028, 15.1096, 14.8001, 14.4995, 14.2332, 13.9502, 13.7446, 13.5340,
    13.2329, 12.9194, 12.6913, 12.4600, 12.2675, 12.0692, 11.8412, 11.6058,
    11.4655, 11.3338, 11.1992 };
static const int BG1_EDGES[19] = {
    155, 158, 166, 174, 183, 192, 199, 206, 216, 226,
    235, 244, 251, 258, 266, 274, 281, 288, 294 };

typedef enum
{
    STEP_CORE = 0,
    STEP_SPLIT = 1,
    STEP_EXTENSION = 2
} StepType;

typedef struct
{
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

typedef struct
{
    int at_step;
    int parent_row;
    int w_before;
    int w_after;
    int split_weight;
} SplitEvent;

typedef struct
{
    Individual_ExtStep inds[CACHE_TOP_K];
    FitnessResult fits[CACHE_TOP_K];
    int count;
    int next_idx;
    bool materialized;
    bool exhausted;
    uint64_t state_hash;
} ExtCacheEntry;

typedef struct
{
    Individual_SplitStep inds[CACHE_TOP_K];
    FitnessResult fits[CACHE_TOP_K];
    int count;
    int next_idx;
    bool materialized;
    bool exhausted;
    uint64_t state_hash;
} SplitCacheEntry;

typedef struct
{
    MatrixState mat[FINAL_ROWS + 2];
    StepInfo info[FINAL_ROWS + 1];
    int ext_edges[FINAL_ROWS + 1];
    int mode[FINAL_ROWS + 1];
    SplitEvent split_log[TOTAL_GROWTH_STEPS];
    int split_log_snap[FINAL_ROWS + 2];
    int split_log_count;
    double final_thres;
} ElitePath;

typedef struct
{
    int step;
    int type;
    int cost;
    double original_thres;
    double new_thres;
    double roi;
} UpgradeOption;

#define MAX_COMBO_SIZE 4
typedef struct
{
    int num_ops;
    UpgradeOption ops[MAX_COMBO_SIZE];
    int total_cost;
    int earliest_step;
    double joint_new_thres;
    double joint_roi;
    double penalized_roi;
} UpgradeCombo;

typedef enum
{
    PF_FIRST_PASS = 0,
    PF_IDLE,
    PF_MARGINAL_PROFILING,
    PF_JOINT_PROFILING,
    PF_COMMIT_RUN,
    PF_DONE
} PhaseFState;

/* --- 全域變數宣告區 --- */
static ExtCacheEntry ext_cache[FINAL_ROWS + 1][FINAL_COLS + 1];
static SplitCacheEntry split_cache[FINAL_ROWS + 1][CORE_ROWS];
static bool weight_tested[FINAL_ROWS + 1][FINAL_COLS + 1];
static SplitEvent split_log[TOTAL_GROWTH_STEPS];
static int split_log_count = 0;

static int step_fail_count[FINAL_ROWS + 1] = { 0 };
static int step_exhaust_count[FINAL_ROWS + 1] = { 0 };
static FailReason last_fail[FINAL_ROWS + 1] = { FAIL_NONE };

static uint64_t memo_eval_hash[FINAL_ROWS + 1][MEMO_SIZE];
static double memo_best_thres[FINAL_ROWS + 1][MEMO_SIZE];

/* --- 內部函式前向宣告 --- */
static void clear_matrix_state(MatrixState* state);
static bool ensure_output_dir(const char* dirpath);
static double compute_rate_from_cols(int cols);
static int count_total_edges(const MatrixState* state);
static int count_row_weight_prefix(const MatrixState* state, int row, int prefix);
static bool is_split_candidate(const MatrixState* state, int core_row);
static uint64_t compute_state_hash(const MatrixState* state);

static void init_all_caches(void);
static void invalidate_cache_from(int from_step);
static void materialize_split_slot(const MatrixState* cur, int step, int core_row, SearchContext* sctx);
static void materialize_ext_slot(const MatrixState* cur, int step, int w, SearchContext* sctx);
static double get_best_untried_potential(int step, uint64_t target_hash, int max_ext_allow, double default_fallback_thres, int top_k);
static int find_recovery_step(const MatrixState* history_mat, const StepInfo* history_info, const int* history_max_allow, int failed_step, int top_k);
static void rerun_from_step(int target_step, const int* split_log_snap, int* step_io);

static bool verify_split_transition(const MatrixState* cur, int parent_row, const Individual_SplitStep* ind, const MatrixState* next);
static bool verify_extension_transition(const MatrixState* cur, const Individual_ExtStep* ind, const MatrixState* next);
static void print_step_header(int step, int retry_level, const MatrixState* cur, double target_soft, double target_hard, int ext_budget, int max_edges);
static bool load_core_matrix_4x48(const char* filename, MatrixState* state);
static bool save_matrix_to_file(const char* filename, const MatrixState* state);
static bool save_step_summary_to_file(const char* filename, const MatrixState* state, const StepInfo* info, const SplitEvent* log, int log_count);
static void export_elite_path(const ElitePath* elite, const char* output_dir);

static StepFitness evaluate_core_step0(const MatrixState* core_state, void* pexit_context, StepInfo* info);
static StepFitness evaluate_current_matrix(const MatrixState* state, double target_rate, void* pexit_context, StepInfo* info);
static int run_split_extension_pipeline(const char* core_matrix_file, const char* output_dir_base, void* pexit_context, const RunConfig* config, char run_id);

static bool build_one_split_step(const MatrixState* cur, int parent_row, const Individual_SplitStep* ind, MatrixState* next, StepInfo* info);
static bool build_one_extension_step(const MatrixState* cur, const Individual_ExtStep* ind, MatrixState* next, StepInfo* info);
static FitnessResult fitness_split_candidate(const MatrixState* cur, int parent_row, const Individual_SplitStep* ind, void* context, int thread_id);
static FitnessResult fitness_ext_candidate(const MatrixState* cur, const Individual_ExtStep* ind, void* context, int thread_id);

static int compare_upgrades(const void* a, const void* b)
{
    double rA = ((UpgradeOption*)a)->roi;
    double rB = ((UpgradeOption*)b)->roi;
    if (rA > rB) return -1;
    if (rA < rB) return 1;
    return 0;
}

int main(int argc, char** argv)
{
    clock_t start_time = clock();
    const char* core_matrix_file = (argc >= 2) ? argv[1] : "best_core_4x48.txt";
    const char* output_dir = (argc >= 3) ? argv[2] : "split_extension_outputs";
    omp_set_num_threads(NUM_THREADS);

    printf("==========================================================================\n");
    printf("  Rate-Compatible LDPC BG Constructor  (Coarse-to-Fine Tier Edition)\n");
    printf("==========================================================================\n");
    rand_init_parallel(NUM_THREADS, "split_extension_pipeline_parallel");
    if (!load_qam256_mi_table("MI_3GPP_256QAM_4Unique_EbN0.csv"))
        return -1;

    RunConfig configs[3] = {
        {0.008, 0.00, CACHE_TOP_K, 1.0},
        {0.012, 0.05, CACHE_TOP_K, 0.8},
        {0.005, -0.02, CACHE_TOP_K - 1, 1.2}
    };

    int ret = 0;
    for (int run_idx = 0; run_idx < 3; run_idx++)
    {
        char run_id = 'A' + run_idx;
        printf("\n\n>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>\n");
        printf(">>> STARTING GLOBAL FIRST PASS RUN %c <<<\n", run_id);
        printf(">>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>\n");
        int res = run_split_extension_pipeline(core_matrix_file, output_dir, NULL, &configs[run_idx], run_id);
        if (res != 0 && ret == 0)
            ret = res;
    }

    free_qam256_mi_table();
    rand_free_parallel();
    printf("\n[DONE] All passes finished. Total time: %.2f s\n", (double)(clock() - start_time) / CLOCKS_PER_SEC);
    return ret;
}

static uint64_t compute_state_hash(const MatrixState* state)
{
    uint64_t hash = 1469598103934665603ULL;
    for (int i = 0; i < state->rows; ++i)
        for (int j = 0; j < state->cols; ++j)
        {
            hash ^= (uint64_t)state->H[i][j];
            hash *= 1099511628211ULL;
        }
    return hash ^ ((uint64_t)state->rows << 32) ^ (uint64_t)state->cols;
}

static void init_all_caches(void)
{
    memset(ext_cache, 0, sizeof(ext_cache));
    memset(split_cache, 0, sizeof(split_cache));
    memset(weight_tested, 0, sizeof(weight_tested));
}

static void invalidate_cache_from(int from_step)
{
    for (int s = from_step; s <= FINAL_ROWS; s++)
    {
        memset(ext_cache[s], 0, sizeof(ext_cache[s]));
        memset(split_cache[s], 0, sizeof(split_cache[s]));
        memset(weight_tested[s], 0, sizeof(weight_tested[s]));
    }
}

static void materialize_split_slot(const MatrixState* cur, int step, int core_row, SearchContext* sctx)
{
    SplitCacheEntry* sc = &split_cache[step][core_row];
    memset(sc, 0, sizeof(*sc));
    sc->materialized = true;
    sc->state_hash = compute_state_hash(cur);
    SplitCandidatePool pool;
    if (run_de_optimizer_split_step_topk(cur, core_row, fitness_split_candidate, sctx, &pool))
    {
        sc->count = pool.count;
        for (int k = 0; k < pool.count; ++k)
        {
            sc->inds[k] = pool.inds[k];
            sc->fits[k] = pool.fits[k];
        }
    }
    sc->next_idx = 0;
    sc->exhausted = (sc->count <= 0);
}

static void materialize_ext_slot(const MatrixState* cur, int step, int w, SearchContext* sctx)
{
    ExtCacheEntry* ec = &ext_cache[step][w];
    memset(ec, 0, sizeof(*ec));
    ec->materialized = true;
    ec->state_hash = compute_state_hash(cur);
    ExtCandidatePool pool;
    if (run_de_optimizer_extension_step_topk(cur, w, fitness_ext_candidate, sctx, &pool))
    {
        ec->count = pool.count;
        for (int k = 0; k < pool.count; ++k)
        {
            ec->inds[k] = pool.inds[k];
            ec->fits[k] = pool.fits[k];
        }
    }
    ec->next_idx = 0;
    ec->exhausted = (ec->count <= 0);
}

static double get_best_untried_potential(int step, uint64_t target_hash, int max_ext_allow, double default_fallback_thres, int top_k)
{
    double best_thres = DBL_MAX;
    for (int w = STEPWISE_MIN_EXT_WEIGHT; w <= max_ext_allow; w++)
    {
        if (ext_cache[step][w].materialized && ext_cache[step][w].state_hash == target_hash && !ext_cache[step][w].exhausted)
        {
            for (int k = ext_cache[step][w].next_idx; k < ext_cache[step][w].count && k < top_k; k++)
            {
                if (ext_cache[step][w].fits[k].constructible && ext_cache[step][w].fits[k].true_threshold_db < best_thres)
                    best_thres = ext_cache[step][w].fits[k].true_threshold_db;
            }
        }
        if (!weight_tested[step][w])
            if (default_fallback_thres + 0.05 < best_thres)
                best_thres = default_fallback_thres + 0.05;
    }
    for (int r = 0; r < CORE_ROWS; r++)
    {
        if (split_cache[step][r].materialized && split_cache[step][r].state_hash == target_hash && !split_cache[step][r].exhausted)
        {
            for (int k = split_cache[step][r].next_idx; k < split_cache[step][r].count && k < top_k; k++)
            {
                if (split_cache[step][r].fits[k].constructible && split_cache[step][r].fits[k].true_threshold_db < best_thres)
                    best_thres = split_cache[step][r].fits[k].true_threshold_db;
            }
        }
    }
    return best_thres;
}

static int find_recovery_step(const MatrixState* history_mat, const StepInfo* history_info, const int* history_max_allow, int failed_step, int top_k)
{
    int best_step = 0;
    double best_score = DBL_MAX;
    for (int t = failed_step - 1; t >= 1; --t)
    {
        double fallback = (t == 1) ? 15.5 : history_info[t - 1].threshold_main;
        double potential_thres = get_best_untried_potential(t, compute_state_hash(&history_mat[t]), history_max_allow[t], fallback, top_k);
        if (potential_thres != DBL_MAX)
        {
            double score = potential_thres + ((failed_step - t) * 0.02);
            if (score < best_score)
            {
                best_score = score;
                best_step = t;
            }
        }
    }
    return best_step;
}

static void rerun_from_step(int target_step, const int* split_log_snap, int* step_io)
{
    invalidate_cache_from(target_step + 1);
    for (int s = target_step + 1; s <= FINAL_ROWS; s++)
    {
        step_fail_count[s] = 0;
        step_exhaust_count[s] = 0;
        last_fail[s] = FAIL_NONE;
    }
    split_log_count = split_log_snap[target_step];
    *step_io = target_step;
}

static void export_elite_path(const ElitePath* elite, const char* output_dir)
{
    for (int i = 1; i <= TOTAL_GROWTH_STEPS; i++)
    {
        char fsum[512], fmat[512];
        snprintf(fsum, sizeof(fsum), "%s/step_%02d_summary.txt", output_dir, i);
        snprintf(fmat, sizeof(fmat), "%s/step_%02d_matrix.txt", output_dir, i);
        save_step_summary_to_file(fsum, &elite->mat[i + 1], &elite->info[i], elite->split_log, elite->split_log_snap[i + 1]);
        save_matrix_to_file(fmat, &elite->mat[i + 1]);
    }
}

/* =========================================================================
 * 核心狀態機 pipeline
 * ========================================================================= */
static int run_split_extension_pipeline(const char* core_matrix_file, const char* output_dir_base, void* pexit_context, const RunConfig* config, char run_id)
{
    char output_dir[1024];
    snprintf(output_dir, sizeof(output_dir), "%s_Run%c", output_dir_base, run_id);
    if (!ensure_output_dir(output_dir))
        return -1;

    MatrixState init_cur;
    clear_matrix_state(&init_cur);
    if (!load_core_matrix_4x48(core_matrix_file, &init_cur))
        return -2;

    StepInfo info0;
    StepFitness fit0 = evaluate_core_step0(&init_cur, pexit_context, &info0);
    if (!fit0.constructible)
        return -3;

    init_all_caches();
    split_log_count = 0;

    for (int i = 0; i <= FINAL_ROWS; i++)
    {
        step_fail_count[i] = 0;
        step_exhaust_count[i] = 0;
        last_fail[i] = FAIL_NONE;
        for (int j = 0; j < MEMO_SIZE; j++)
        {
            memo_eval_hash[i][j] = 0;
            memo_best_thres[i][j] = DBL_MAX;
        }
    }

    MatrixState history_mat[FINAL_ROWS + 2];
    StepInfo history_info[FINAL_ROWS + 1];
    history_info[0] = info0;
    int ext_budget_limit[FINAL_ROWS + 1], history_max_ext_allow[FINAL_ROWS + 1], history_ext_edges[FINAL_ROWS + 1], history_mode[FINAL_ROWS + 1], split_log_snap[FINAL_ROWS + 2];

    ElitePath elites[3];
    int elite_count = 0;

    SplitEvent best_split_log[TOTAL_GROWTH_STEPS];
    int best_split_log_snap[FINAL_ROWS + 2];
    int best_split_log_count = 0;
    double best_final_thres = DBL_MAX;
    MatrixState best_path_mat[FINAL_ROWS + 2];
    StepInfo best_path_info[FINAL_ROWS + 1];
    int best_path_ext_edges[FINAL_ROWS + 1], best_path_mode[FINAL_ROWS + 1];

    PhaseFState pf_state = PF_FIRST_PASS;
    UpgradeOption marginal_ops[100];
    int num_marginal_ops = 0, current_marginal_idx = 0;
    UpgradeCombo combos[32];
    int num_combos = 0, current_combo_idx = 0;
    int permanent_forced_ext[FINAL_ROWS + 1] = { 0 };
    int permanent_forced_split[FINAL_ROWS + 1] = { 0 };
    int active_forced_ext[FINAL_ROWS + 1] = { 0 };
    int active_forced_split[FINAL_ROWS + 1] = { 0 };

    int retry_level = 0;
    bool global_success = false;

    while (retry_level <= 2 && !global_success)
    {
        printf("\n==========================================================================\n");
        printf("[DFS ENGINE Run %c] RETRY LEVEL %d\n", run_id, retry_level);
        printf("==========================================================================\n");

        int step = 1;
        history_mat[1] = init_cur;
        split_log_count = 0;
        split_log_snap[1] = 0;
        for (int i = 1; i <= TOTAL_GROWTH_STEPS; i++)
            ext_budget_limit[i] = ((i == 1) ? (BG1_EDGES[0] - 152) : (BG1_EDGES[i - 1] - BG1_EDGES[i - 2])) + MAX_BORROW;
        init_all_caches();

        while (step >= 1)
        {
            if (step > TOTAL_GROWTH_STEPS)
            {
                /* =========================================================
                 * Phase F: Joint Optimization
                 * ========================================================= */
                bool needs_setup = false;

                if (pf_state == PF_FIRST_PASS)
                {
                    best_final_thres = history_info[19].threshold_main;
                    for (int i = 1; i <= 20; i++) best_path_mat[i] = history_mat[i];
                    for (int i = 1; i <= 19; i++)
                    {
                        best_path_info[i] = history_info[i];
                        best_path_ext_edges[i] = history_ext_edges[i];
                        best_path_mode[i] = history_mode[i];
                    }
                    best_split_log_count = split_log_snap[20];
                    memcpy(best_split_log, split_log, best_split_log_count * sizeof(SplitEvent));
                    memcpy(best_split_log_snap, split_log_snap, sizeof(split_log_snap));
                    pf_state = PF_IDLE;
                }

                if (pf_state == PF_IDLE)
                {
                    int surplus = 500 - count_total_edges(&best_path_mat[20]);
                    if (surplus > 0)
                    {
                        num_marginal_ops = 0;
                        for (int s = 1; s <= 19; s++)
                        {
                            if (best_path_mode[s] == STEP_EXTENSION)
                            {
                                if (surplus >= 1) marginal_ops[num_marginal_ops++] = (UpgradeOption){ s, 1, 1, best_final_thres, 0, 0 };
                                if (surplus >= 2) marginal_ops[num_marginal_ops++] = (UpgradeOption){ s, 2, 2, best_final_thres, 0, 0 };
                            }
                            else if (best_path_mode[s] == STEP_SPLIT)
                            {
                                if (surplus >= 1) marginal_ops[num_marginal_ops++] = (UpgradeOption){ s, 3, 1, best_final_thres, 0, 0 };
                            }
                        }
                        if (num_marginal_ops > 0)
                        {
                            pf_state = PF_MARGINAL_PROFILING;
                            current_marginal_idx = 0;
                            needs_setup = true;
                            printf("\n[JOINT-OPT] Starting Marginal Profiling (%d ops) with Surplus %d...\n", num_marginal_ops, surplus);
                        }
                        else pf_state = PF_DONE;
                    }
                    else pf_state = PF_DONE;
                }
                else if (pf_state == PF_MARGINAL_PROFILING)
                {
                    marginal_ops[current_marginal_idx].new_thres = history_info[19].threshold_main;
                    marginal_ops[current_marginal_idx].roi = (best_final_thres - history_info[19].threshold_main) / marginal_ops[current_marginal_idx].cost;
                    printf("          -> Profiled Step %d (Type %d): ROI %.4f\n", marginal_ops[current_marginal_idx].step, marginal_ops[current_marginal_idx].type, marginal_ops[current_marginal_idx].roi);
                    current_marginal_idx++;

                    if (current_marginal_idx < num_marginal_ops) needs_setup = true;
                    else
                    {
                        qsort(marginal_ops, num_marginal_ops, sizeof(UpgradeOption), compare_upgrades);
                        int K = 0;
                        UpgradeOption top_ops[MAX_COMBO_SIZE];
                        for (int i = 0; i < num_marginal_ops && K < MAX_COMBO_SIZE; i++)
                            if (marginal_ops[i].roi > 0.0) top_ops[K++] = marginal_ops[i];

                        if (K == 0)
                        {
                            printf("[JOINT-OPT] No positive marginal ROI found.\n");
                            pf_state = PF_DONE;
                        }
                        else
                        {
                            num_combos = 0;
                            int surplus = 500 - count_total_edges(&best_path_mat[20]);
                            const double RERUN_PENALTY_LAMBDA = 0.005;
                            for (int mask = 1; mask < (1 << K); mask++)
                            {
                                UpgradeCombo c;
                                memset(&c, 0, sizeof(c));
                                c.earliest_step = 20;
                                bool conflict = false;
                                int step_used[FINAL_ROWS + 1] = { 0 };
                                for (int bit = 0; bit < K; bit++)
                                {
                                    if (mask & (1 << bit))
                                    {
                                        if (step_used[top_ops[bit].step]) { conflict = true; break; }
                                        step_used[top_ops[bit].step] = 1;
                                        c.ops[c.num_ops++] = top_ops[bit];
                                        c.total_cost += top_ops[bit].cost;
                                        if (top_ops[bit].step < c.earliest_step) c.earliest_step = top_ops[bit].step;
                                    }
                                }
                                if (!conflict && c.total_cost <= surplus)
                                {
                                    double expected_raw_roi = 0;
                                    for (int i = 0; i < c.num_ops; i++) expected_raw_roi += c.ops[i].roi;
                                    c.penalized_roi = expected_raw_roi - (20 - c.earliest_step) * RERUN_PENALTY_LAMBDA;
                                    if (c.penalized_roi > 0.0) combos[num_combos++] = c;
                                }
                            }
                            if (num_combos > 0)
                            {
                                pf_state = PF_JOINT_PROFILING;
                                current_combo_idx = 0;
                                needs_setup = true;
                                printf("\n[JOINT-OPT] Evaluating %d Joint Combinations (Early Pruned) from Top-%d marginals...\n", num_combos, K);
                            }
                            else pf_state = PF_DONE;
                        }
                    }
                }
                else if (pf_state == PF_JOINT_PROFILING)
                {
                    const double RERUN_PENALTY_LAMBDA = 0.005;
                    combos[current_combo_idx].joint_new_thres = history_info[19].threshold_main;
                    combos[current_combo_idx].joint_roi = (best_final_thres - history_info[19].threshold_main) / combos[current_combo_idx].total_cost;
                    combos[current_combo_idx].penalized_roi = combos[current_combo_idx].joint_roi - (20 - combos[current_combo_idx].earliest_step) * RERUN_PENALTY_LAMBDA;

                    printf("          -> Joint Combo %d Evaluated: Joint ROI %.4f (Penalized: %.4f)\n", current_combo_idx, combos[current_combo_idx].joint_roi, combos[current_combo_idx].penalized_roi);
                    current_combo_idx++;

                    if (current_combo_idx < num_combos) needs_setup = true;
                    else
                    {
                        int best_c = -1;
                        double best_roi = 0.0001;
                        for (int i = 0; i < num_combos; i++)
                            if (combos[i].penalized_roi > best_roi)
                            {
                                best_roi = combos[i].penalized_roi;
                                best_c = i;
                            }
                        if (best_c != -1)
                        {
                            printf("\n[JOINT-OPT] *** COMMITTING BEST COMBO %d (Penalized ROI: %.4f) ***\n", best_c, best_roi);
                            for (int i = 0; i < combos[best_c].num_ops; i++)
                            {
                                UpgradeOption op = combos[best_c].ops[i];
                                if (op.type == 1) permanent_forced_ext[op.step] = best_path_ext_edges[op.step] + 1;
                                if (op.type == 2) permanent_forced_ext[op.step] = best_path_ext_edges[op.step] + 2;
                                if (op.type == 3) permanent_forced_split[op.step] = 1;
                            }
                            pf_state = PF_COMMIT_RUN;
                            needs_setup = true;
                        }
                        else pf_state = PF_DONE;
                    }
                }
                else if (pf_state == PF_COMMIT_RUN)
                {
                    if (history_info[19].threshold_main < best_final_thres)
                    {
                        best_final_thres = history_info[19].threshold_main;
                        for (int i = 1; i <= 20; i++) best_path_mat[i] = history_mat[i];
                        for (int i = 1; i <= 19; i++)
                        {
                            best_path_info[i] = history_info[i];
                            best_path_ext_edges[i] = history_ext_edges[i];
                            best_path_mode[i] = history_mode[i];
                        }
                        best_split_log_count = split_log_snap[20];
                        memcpy(best_split_log, split_log, best_split_log_count * sizeof(SplitEvent));
                        memcpy(best_split_log_snap, split_log_snap, sizeof(split_log_snap));
                        printf("[JOINT-OPT] Commit successful! New Best Thres: %.4f\n", best_final_thres);
                    }
                    pf_state = PF_IDLE;
                    continue;
                }

                if (needs_setup)
                {
                    int earliest_step = 20;
                    memset(active_forced_ext, 0, sizeof(active_forced_ext));
                    memset(active_forced_split, 0, sizeof(active_forced_split));
                    for (int s = 1; s <= 19; s++)
                    {
                        active_forced_ext[s] = permanent_forced_ext[s];
                        active_forced_split[s] = permanent_forced_split[s];
                        if ((active_forced_ext[s] || active_forced_split[s]) && s < earliest_step) earliest_step = s;
                    }

                    if (pf_state == PF_MARGINAL_PROFILING)
                    {
                        UpgradeOption op = marginal_ops[current_marginal_idx];
                        if (op.type == 1) active_forced_ext[op.step] = best_path_ext_edges[op.step] + 1;
                        if (op.type == 2) active_forced_ext[op.step] = best_path_ext_edges[op.step] + 2;
                        if (op.type == 3) active_forced_split[op.step] = 1;
                        if (op.step < earliest_step) earliest_step = op.step;
                    }
                    else if (pf_state == PF_JOINT_PROFILING)
                    {
                        UpgradeCombo* c = &combos[current_combo_idx];
                        for (int i = 0; i < c->num_ops; i++)
                        {
                            UpgradeOption op = c->ops[i];
                            if (op.type == 1) active_forced_ext[op.step] = best_path_ext_edges[op.step] + 1;
                            if (op.type == 2) active_forced_ext[op.step] = best_path_ext_edges[op.step] + 2;
                            if (op.type == 3) active_forced_split[op.step] = 1;
                            if (op.step < earliest_step) earliest_step = op.step;
                        }
                    }

                    if (earliest_step > 19) earliest_step = 19;
                    step = earliest_step;
                    for (int i = 1; i <= step; i++) history_mat[i] = best_path_mat[i];
                    for (int i = 1; i < step; i++)
                    {
                        history_info[i] = best_path_info[i];
                        history_mode[i] = best_path_mode[i];
                        history_ext_edges[i] = best_path_ext_edges[i];
                    }
                    split_log_count = best_split_log_snap[step];
                    memcpy(split_log, best_split_log, split_log_count * sizeof(SplitEvent));
                    memcpy(split_log_snap, best_split_log_snap, sizeof(split_log_snap));
                    rerun_from_step(step, best_split_log_snap, &step);
                    continue;
                }

                if (pf_state == PF_DONE)
                {
                    elites[elite_count].final_thres = best_final_thres;
                    for (int i = 1; i <= 20; i++) elites[elite_count].mat[i] = best_path_mat[i];
                    for (int i = 1; i <= 19; i++)
                    {
                        elites[elite_count].info[i] = best_path_info[i];
                        elites[elite_count].ext_edges[i] = best_path_ext_edges[i];
                        elites[elite_count].mode[i] = best_path_mode[i];
                        elites[elite_count].split_log_snap[i] = best_split_log_snap[i];
                    }
                    elites[elite_count].split_log_snap[20] = best_split_log_snap[20];
                    elites[elite_count].split_log_count = best_split_log_count;
                    memcpy(elites[elite_count].split_log, best_split_log, best_split_log_count * sizeof(SplitEvent));
                    elite_count++;

                    if (elite_count < 3)
                    {
                        printf("\n[ELITE] Found Elite Path %d. Restarting search for diversity...\n", elite_count);
                        int target_step = find_recovery_step(history_mat, history_info, history_max_ext_allow, 19, config->cache_top_k);
                        if (target_step > 4) target_step = 4;
                        if (target_step >= 1)
                        {
                            rerun_from_step(target_step, split_log_snap, &step);
                            pf_state = PF_FIRST_PASS;
                            best_final_thres = DBL_MAX;
                            memset(permanent_forced_ext, 0, sizeof(permanent_forced_ext));
                            memset(permanent_forced_split, 0, sizeof(permanent_forced_split));
                            continue;
                        }
                    }
                    global_success = true;
                    break;
                }
            } // End Phase F

            int step_idx = step - 1;
            MatrixState cur = history_mat[step];
            uint64_t current_hash = compute_state_hash(&cur);
            int cur_edges = count_total_edges(&cur);
            double bg1_thres = BG1_THRES[step_idx];

            /* =========================================================
             * 效能目標 (Threshold Targets) 與鐵血妥協線
             * ========================================================= */
            double target_soft_ext, target_hard_ext, target_hard_split;

            /* 妥協線：絕對等於原廠標準，拔除所有 offset 寬容，保證最差不低於標準 */
            double target_compromise = bg1_thres;

            if (step <= 13)
            {
                target_soft_ext = bg1_thres - 0.12 + (retry_level * 0.05);
                target_hard_ext = bg1_thres - 0.05 + (retry_level * 0.05);
                target_hard_split = bg1_thres - 0.05 + (retry_level * 0.05);
            }
            else
            {
                target_soft_ext = bg1_thres - 0.12 + (retry_level * 0.05);
                target_hard_ext = bg1_thres - 0.05 + (retry_level * 0.05);
                target_hard_split = bg1_thres - 0.085 + (retry_level * 0.05);
            }
            target_soft_ext += config->target_hard_offset;
            target_hard_ext += config->target_hard_offset;
            target_hard_split += config->target_hard_offset;

            /* =========================================================
             * 單步最大邊數與全域預算解禁
             * ========================================================= */
            int max_allowed_edges;
            int min_required_future_edges = (TOTAL_GROWTH_STEPS - step) * STEPWISE_MIN_EXT_WEIGHT;
            int global_surplus, local_surplus, usable_surplus, max_ext_allow;

            if (step <= 13)
            {
                max_allowed_edges = BG1_EDGES[step_idx] + (retry_level == 2 ? 2 : 0);
                global_surplus = 294 - cur_edges - min_required_future_edges;
                local_surplus = max_allowed_edges - cur_edges;
                usable_surplus = stepwise_min_int(local_surplus, global_surplus);
                max_ext_allow = stepwise_min_int(ext_budget_limit[step], usable_surplus);
                if (max_ext_allow > 17) max_ext_allow = 17;
            }
            else
            {
                max_allowed_edges = cur_edges + 25;
                global_surplus = 9999;
                local_surplus = max_allowed_edges - cur_edges;
                usable_surplus = local_surplus;
                max_ext_allow = 25;
            }

            if (max_ext_allow < STEPWISE_MIN_EXT_WEIGHT) max_ext_allow = 0;
            history_max_ext_allow[step] = max_ext_allow;

            print_step_header(step, retry_level, &cur, target_soft_ext, target_hard_ext, ext_budget_limit[step], max_allowed_edges);

            int total_available_split_weight = 0;
            for (int r = 0; r < CORE_ROWS; r++)
            {
                int w = count_row_weight_prefix(&cur, r, KB);
                if (w >= SPLIT_MIN_WEIGHT) total_available_split_weight += (w - STEPWISE_MIN_UPDATED_WEIGHT);
            }

            double base_pen = config->edge_penalty_base;
            double sctx_split_pen = base_pen * config->split_bias + ((total_available_split_weight < 17) ? 0.001 : 0.0);
            double congestion_ratio = 10.0;
            if (min_required_future_edges > 0)
            {
                int local_cap = (step <= 13) ? 294 : 500;
                congestion_ratio = (double)(local_cap - cur_edges - STEPWISE_MIN_EXT_WEIGHT) / min_required_future_edges;
            }
            double sctx_ext_pen = base_pen;
            if (congestion_ratio > 0 && congestion_ratio < 2.0)
                sctx_ext_pen = base_pen * (1.0 + 2.0 * exp(-(congestion_ratio - 1.0)));

            if (last_fail[step] == FAIL_THRES_NOT_MET) { sctx_ext_pen *= 0.5; sctx_split_pen *= 0.5; }
            else if (last_fail[step] == FAIL_EDGE_EXCEED) { sctx_ext_pen *= 2.0; sctx_split_pen *= 2.0; }

            if (pf_state == PF_MARGINAL_PROFILING || pf_state == PF_JOINT_PROFILING)
            {
                sctx_ext_pen = base_pen;
                sctx_split_pen = base_pen;
            }

            int de_effort = 0;
            if (step_fail_count[step] > 3 || step_exhaust_count[step] > 1)
            {
                de_effort = 1;
                printf("[ADAPTIVE] Step %d is HOT (Fails:%d, Exh:%d). Switching to FULL DE.\n", step, step_fail_count[step], step_exhaust_count[step]);
            }

            SearchContext sctx_split = { pexit_context, sctx_split_pen, usable_surplus, step, de_effort };
            SearchContext sctx_ext = { pexit_context, sctx_ext_pen, usable_surplus, step, de_effort };

            last_fail[step] = FAIL_NONE;

            /* =================================================================
             * Phase A: Probe Split
             * =============================================================== */
            bool split_probed = false;
            int best_split_parent = -1;
            Individual_SplitStep best_split_ind;
            FitnessResult best_split_fit;
            best_split_fit.true_threshold_db = DBL_MAX;
            MatrixState next_split_mat;
            StepInfo info_split;
            int target_forced_split = active_forced_split[step];

            for (int i = 0; i < CORE_ROWS; i++)
            {
                if (!is_split_candidate(&cur, i)) continue;
                SplitCacheEntry* sc = &split_cache[step][i];
                if (!sc->materialized || sc->state_hash != current_hash)
                    materialize_split_slot(&cur, step, i, &sctx_split);

                int fetch_idx = (target_forced_split > 0) ? target_forced_split : sc->next_idx;
                if (sc->exhausted || fetch_idx >= config->cache_top_k || fetch_idx >= sc->count) continue;

                FitnessResult cand_fit = sc->fits[fetch_idx];
                printf("          [Split row %d] rank %d/%d Thres=%.4f dB\n", i, fetch_idx + 1, sc->count, cand_fit.true_threshold_db);
                if (cand_fit.constructible && cand_fit.true_threshold_db < best_split_fit.true_threshold_db)
                {
                    best_split_fit = cand_fit;
                    best_split_ind = sc->inds[fetch_idx];
                    best_split_parent = i;
                    split_probed = true;
                }
            }
            if (split_probed)
            {
                build_one_split_step(&cur, best_split_parent, &best_split_ind, &next_split_mat, &info_split);
                evaluate_current_matrix(&next_split_mat, compute_rate_from_cols(next_split_mat.cols), pexit_context, &info_split);
            }

            /* =================================================================
             * Phase B: Probe Extension (Coarse-to-Fine for 1~13, Incremental for 14+)
             * =============================================================== */
            bool ext_probed = false;
            Individual_ExtStep best_ext_ind;
            FitnessResult best_ext_fit;
            best_ext_fit.true_threshold_db = DBL_MAX;
            MatrixState next_ext_mat;
            StepInfo info_ext;
            int actual_used_ext_edges = 0;

            int target_forced_ext_w = active_forced_ext[step];

            if (target_forced_ext_w > 0)
            {
                weight_tested[step][target_forced_ext_w] = true;
                if (!ext_cache[step][target_forced_ext_w].materialized || ext_cache[step][target_forced_ext_w].state_hash != current_hash) {
                    materialize_ext_slot(&cur, step, target_forced_ext_w, &sctx_ext);
                }
            }
            else if (step <= 13)
            {
                /* 【Coarse-to-Fine Search】 Step 1~13 專用大步快跑與小步回測 */
                int hit_w = -1;
                printf("[Phase B - Extension] Coarse Jump Search:\n");
                for (int w = STEPWISE_MIN_EXT_WEIGHT; w <= max_ext_allow; w += 3)
                {
                    weight_tested[step][w] = true;
                    ExtCacheEntry* ec = &ext_cache[step][w];
                    if (!ec->materialized || ec->state_hash != current_hash)
                        materialize_ext_slot(&cur, step, w, &sctx_ext);

                    if (!ec->exhausted&& ec->next_idx < ec->count) {
                        double thres = ec->fits[ec->next_idx].true_threshold_db;
                        printf("          w=%2d rank %d/%d Thres=%.4f dB\n", w, ec->next_idx + 1, ec->count, thres);
                        if (thres <= target_hard_ext) {
                            hit_w = w;
                            break; /* 達標！鎖定區間，中斷大步搜尋 */
                        }
                    }
                }

                if (hit_w != -1)
                {
                    printf("          -> Hard Target met at w=%d! Initiating Fine-Grained Backtracking...\n", hit_w);
                    /* 小步回測：往回找 1 步或 2 步，確認真正的最小邊數 */
                    for (int w = hit_w - 1; w > hit_w - 3 && w >= STEPWISE_MIN_EXT_WEIGHT; w--)
                    {
                        weight_tested[step][w] = true;
                        ExtCacheEntry* ec = &ext_cache[step][w];
                        if (!ec->materialized || ec->state_hash != current_hash)
                            materialize_ext_slot(&cur, step, w, &sctx_ext);

                        if (!ec->exhausted && ec->next_idx < ec->count) {
                            double thres = ec->fits[ec->next_idx].true_threshold_db;
                            printf("          w=%2d rank %d/%d Thres=%.4f dB\n", w, ec->next_idx + 1, ec->count, thres);
                            if (thres <= target_hard_ext) {
                                hit_w = w; /* 更新為更小的邊數 */
                            }
                            else {
                                break; /* 如果 w-1 沒達標，w-2 肯定也達不到，直接中斷回測 */
                            }
                        }
                    }
                }
                else
                {
                    /* Rescue +5 Mechanism (若大步快跑全滅) */
                    int expanded_max_ext = max_ext_allow + 8;
                    if (expanded_max_ext > 17) expanded_max_ext = 17;
                    if (expanded_max_ext > max_ext_allow) {
                        printf("          ->[Phase B Rescue] Target not met. Relaxing budget by +5 edges (up to w=%d)...\n", expanded_max_ext);
                        SearchContext relaxed_sctx_ext = sctx_ext;
                        relaxed_sctx_ext.remaining_budget += 5;
                        for (int w = max_ext_allow + 1; w <= expanded_max_ext; w++) {
                            weight_tested[step][w] = true;
                            ExtCacheEntry* ec = &ext_cache[step][w];
                            if (!ec->materialized || ec->state_hash != current_hash)
                                materialize_ext_slot(&cur, step, w, &relaxed_sctx_ext);

                            if (!ec->exhausted && ec->next_idx < ec->count) {
                                double thres = ec->fits[ec->next_idx].true_threshold_db;
                                printf("          [Rescue] w=%2d rank %d/%d Thres=%.4f dB\n", w, ec->next_idx + 1, ec->count, thres);
                                if (thres <= target_hard_ext) break;
                            }
                        }
                    }
                }
            }
            else /* Step 14 ~ 19 */
            {
                /* 嚴格遞增搜尋，確保能找到效能最好且邊數最小的 */
                printf("[Phase B - Extension] Sequential Search (Max w=25):\n");
                for (int w = STEPWISE_MIN_EXT_WEIGHT; w <= 25; w++)
                {
                    weight_tested[step][w] = true;
                    ExtCacheEntry* ec = &ext_cache[step][w];
                    if (!ec->materialized || ec->state_hash != current_hash)
                        materialize_ext_slot(&cur, step, w, &sctx_ext);

                    if (!ec->exhausted && ec->next_idx < ec->count) {
                        double thres = ec->fits[ec->next_idx].true_threshold_db;
                        printf("          w=%2d rank %d/%d Thres=%.4f dB\n", w, ec->next_idx + 1, ec->count, thres);
                        /* 若碰到完美高標，提前結束省時 */
                        if (thres <= target_soft_ext) {
                            printf("          ->[SOFT TARGET MET]. Stop searching higher weights!\n");
                            break;
                        }
                    }
                }
            }

            /* Phase B Selection: 從上述測過的 weight_tested 中挑出最佳候選人 */
            if (step <= 13)
            {
                /* 前段班：傳統的 CP 值計分選拔 (Threshold + Penalty) */
                double best_score = DBL_MAX;
                for (int w = STEPWISE_MIN_EXT_WEIGHT; w <= 17; w++) {
                    if (!weight_tested[step][w]) continue;
                    ExtCacheEntry* ec = &ext_cache[step][w];
                    if (ec->exhausted || ec->next_idx >= ec->count) continue;
                    FitnessResult f = ec->fits[ec->next_idx];
                    if (!f.constructible) continue;

                    double score = f.true_threshold_db + (w + 1.0) * sctx_ext_pen;
                    if (score < best_score) {
                        best_score = score;
                        best_ext_fit = f;
                        best_ext_ind = ec->inds[ec->next_idx];
                        actual_used_ext_edges = w;
                        ext_probed = true;
                    }
                }
            }
            else /* Step 14 ~ 19: 效能至上與 Tier 分級選拔 */
            {
                bool found_hard = false;
                double best_score_hard = DBL_MAX;

                bool found_tier1 = false;
                double best_thres_tier1 = DBL_MAX;
                int w_tier1 = -1;

                bool found_tier2 = false;
                double best_thres_tier2 = DBL_MAX;
                int w_tier2 = -1;

                for (int w = STEPWISE_MIN_EXT_WEIGHT; w <= 25; w++) {
                    if (!weight_tested[step][w]) continue;
                    ExtCacheEntry* ec = &ext_cache[step][w];
                    if (ec->exhausted || ec->next_idx >= ec->count) continue;
                    FitnessResult f = ec->fits[ec->next_idx];
                    if (!f.constructible) continue;

                    /* 若有人過 Hard Target，恢復使用 Penalty 挑出 CP 值最好的過關者 */
                    if (f.true_threshold_db <= target_hard_ext) {
                        found_hard = true;
                        double score = f.true_threshold_db + (w + 1.0) * sctx_ext_pen;
                        if (score < best_score_hard) {
                            best_score_hard = score;
                            best_ext_fit = f;
                            best_ext_ind = ec->inds[ec->next_idx];
                            actual_used_ext_edges = w;
                            ext_probed = true;
                        }
                    }
                    /* 若沒過 Hard，但「優於或等於官方標準 (妥協線)」 -> 進行 Tier 分級 */
                    else if (!found_hard && f.true_threshold_db <= target_compromise) {
                        if (w <= 15) {
                            /* Tier 1 (w <= 15): 無視 penalty，純比 Threshold 效能 */
                            if (f.true_threshold_db < best_thres_tier1) {
                                best_thres_tier1 = f.true_threshold_db;
                                w_tier1 = w;
                                found_tier1 = true;
                            }
                        }
                        else {
                            /* Tier 2 (w > 15): 備胎計畫 */
                            if (f.true_threshold_db < best_thres_tier2) {
                                best_thres_tier2 = f.true_threshold_db;
                                w_tier2 = w;
                                found_tier2 = true;
                            }
                        }
                    }
                }

                /* 如果沒有任何解過 Hard，正式啟用 Tier 妥協提拔 */
                if (!found_hard) {
                    if (found_tier1) {
                        ExtCacheEntry* ec = &ext_cache[step][w_tier1];
                        best_ext_fit = ec->fits[ec->next_idx];
                        best_ext_ind = ec->inds[ec->next_idx];
                        actual_used_ext_edges = w_tier1;
                        ext_probed = true;
                        printf("          ->[Tier 1 Compromise Selected]: w=%d, Thres=%.4f dB\n", actual_used_ext_edges, best_ext_fit.true_threshold_db);
                    }
                    else if (found_tier2) {
                        ExtCacheEntry* ec = &ext_cache[step][w_tier2];
                        best_ext_fit = ec->fits[ec->next_idx];
                        best_ext_ind = ec->inds[ec->next_idx];
                        actual_used_ext_edges = w_tier2;
                        ext_probed = true;
                        printf("          ->[Tier 2 Compromise Selected]: w=%d, Thres=%.4f dB (Exceeds 15 edges)\n", actual_used_ext_edges, best_ext_fit.true_threshold_db);
                    }
                }
            }

            if (ext_probed)
            {
                build_one_extension_step(&cur, &best_ext_ind, &next_ext_mat, &info_ext);
                evaluate_current_matrix(&next_ext_mat, compute_rate_from_cols(next_ext_mat.cols), pexit_context, &info_ext);
            }

            /* =================================================================
             * Phase C & D: Validation & Final Selection (霸王條款)
             * =============================================================== */
            int chosen_mode = 0;
            MatrixState next_mat;
            StepInfo next_info;
            bool step_success = false;

            /* 1. 先確認雙方各自是否有通過 Hard Target 或是 Compromise Target */
            bool ext_hard_pass = ext_probed && (best_ext_fit.true_threshold_db <= target_hard_ext);
            bool split_hard_pass = split_probed && (best_split_fit.true_threshold_db <= target_hard_split);

            bool ext_comp_pass = ext_probed && (best_ext_fit.true_threshold_db <= target_compromise);
            bool split_comp_pass = split_probed && (best_split_fit.true_threshold_db <= target_compromise);

            /* 2. 計算雙方 CP 值分數 (作為後備或雙雙達標時的比較基準) */
            double s_score = split_probed ? (best_split_fit.true_threshold_db + 2.0 * sctx_split_pen) : DBL_MAX;
            double e_score = ext_probed ? (best_ext_fit.true_threshold_db + (actual_used_ext_edges + 1.0) * sctx_ext_pen) : DBL_MAX;

            /* 3. 霸王條款邏輯執行 */
            if (ext_hard_pass && !split_hard_pass) {
                chosen_mode = 2; /* 強制保送 Ext */
            }
            else if (split_hard_pass && !ext_hard_pass) {
                chosen_mode = 1; /* 強制保送 Split */
            }
            else if (ext_hard_pass && split_hard_pass) {
                chosen_mode = (s_score <= e_score + SPLIT_TOLERANCE) ? 1 : 2; /* 雙強對決，回歸 CP 值 */
            }
            else {
                /* 雙方皆未達 Hard Target */
                if (step <= 13) {
                    /* 前段班沒有妥協機制，直接用 CP 值選人去撞牆（交給後續的 FAIL 去觸發回溯） */
                    if (split_probed || ext_probed) chosen_mode = (s_score <= e_score + SPLIT_TOLERANCE) ? 1 : 2;
                }
                else {
                    /* 後段班啟動妥協線霸王條款 */
                    if (ext_comp_pass && !split_comp_pass) {
                        chosen_mode = 2;
                    }
                    else if (split_comp_pass && !ext_comp_pass) {
                        chosen_mode = 1;
                    }
                    else if (ext_comp_pass && split_comp_pass) {
                        chosen_mode = (s_score <= e_score + SPLIT_TOLERANCE) ? 1 : 2; /* 雙妥協對決，回歸 CP 值 */
                    }
                    else {
                        /* 連底線都達不到的全滅狀態 */
                        if (split_probed || ext_probed) chosen_mode = (s_score <= e_score + SPLIT_TOLERANCE) ? 1 : 2;
                    }
                }
            }

            if (chosen_mode == 1)
            {
                next_mat = next_split_mat;
                next_info = info_split;
            }
            else if (chosen_mode == 2)
            {
                next_mat = next_ext_mat;
                next_info = info_ext;
            }

            /* 4. 最終過閘安檢 */
            if (chosen_mode != 0)
            {
                double applied_target_hard = (chosen_mode == 1) ? target_hard_split : target_hard_ext;
                int applied_max_edges = max_allowed_edges;
                if (step <= 13 && chosen_mode == 2 && actual_used_ext_edges > max_ext_allow) {
                    applied_max_edges += 5; /* 配合 Rescue 放寬安檢 */
                }

                if (next_info.threshold_main > applied_target_hard)
                {
                    if (step >= 14 && next_info.threshold_main <= target_compromise) {
                        step_success = true;
                        printf("          [COMPROMISE PASS]: Mode=%s, Thres=%.4f dB > hard %.4f, but <= STRICT compromise %.4f. Borrowing performance from future steps.\n",
                            chosen_mode == 1 ? "SPLIT" : "EXT", next_info.threshold_main, applied_target_hard, target_compromise);
                    }
                    else {
                        printf("          FAIL: thres %.4f > hard %.4f (Strict Compromise target: %.4f).\n", next_info.threshold_main, applied_target_hard, target_compromise);
                        last_fail[step] = FAIL_THRES_NOT_MET;
                    }
                }
                else if (count_total_edges(&next_mat) > applied_max_edges)
                {
                    printf("          FAIL: edges %d > max %d.\n", count_total_edges(&next_mat), applied_max_edges);
                    last_fail[step] = FAIL_EDGE_EXCEED;
                }
                else if (step <= 13 && count_total_edges(&next_mat) + min_required_future_edges > 500)
                {
                    printf("          FAIL: B&B Math Pruning (Need %d for future, total > 500).\n", min_required_future_edges);
                    last_fail[step] = FAIL_MATH_BOUND;
                }
                else
                {
                    step_success = true;
                    printf("          PASS: Mode=%s, Thres=%.4f dB, Score=%.4f\n", chosen_mode == 1 ? "SPLIT" : "EXT", next_info.threshold_main, chosen_mode == 1 ? s_score : e_score);
                }
            }
            else
            {
                last_fail[step] = FAIL_EXHAUSTED;
            }

            /* =================================================================
             * Phase E: Advance or Backtrack
             * =============================================================== */
            if (step_success)
            {
                if (chosen_mode == 1)
                {
                    split_cache[step][best_split_parent].next_idx++;
                    if (split_cache[step][best_split_parent].next_idx >= split_cache[step][best_split_parent].count ||
                        split_cache[step][best_split_parent].next_idx >= config->cache_top_k)
                    {
                        split_cache[step][best_split_parent].exhausted = true;
                    }
                    SplitEvent ev = { step, best_split_parent, count_row_weight_prefix(&cur, best_split_parent, KB), count_row_weight_prefix(&next_mat, best_split_parent, KB), info_split.support_weight };
                    split_log[split_log_count++] = ev;
                }
                else
                {
                    ext_cache[step][actual_used_ext_edges].next_idx++;
                    if (ext_cache[step][actual_used_ext_edges].next_idx >= ext_cache[step][actual_used_ext_edges].count ||
                        ext_cache[step][actual_used_ext_edges].next_idx >= config->cache_top_k)
                    {
                        ext_cache[step][actual_used_ext_edges].exhausted = true;
                    }
                }
                history_mat[step + 1] = next_mat;
                history_info[step] = next_info;
                history_mode[step] = chosen_mode;
                history_ext_edges[step] = (chosen_mode == 2) ? actual_used_ext_edges : 0;
                split_log_snap[step + 1] = split_log_count;
                step++;
            }
            else
            {
                step_fail_count[step]++;
                if (pf_state == PF_MARGINAL_PROFILING || pf_state == PF_JOINT_PROFILING)
                {
                    printf("[JOINT-OPT] Profile run failed. Abandoning this profile.\n");
                    if (pf_state == PF_MARGINAL_PROFILING)
                    {
                        marginal_ops[current_marginal_idx].new_thres = 100.0;
                        marginal_ops[current_marginal_idx].roi = -1.0;
                        current_marginal_idx++;
                    }
                    else
                    {
                        combos[current_combo_idx].joint_new_thres = 100.0;
                        combos[current_combo_idx].joint_roi = -1.0;
                        combos[current_combo_idx].penalized_roi = -1.0;
                        current_combo_idx++;
                    }
                    step = TOTAL_GROWTH_STEPS + 1;
                    continue;
                }

                if (chosen_mode == 1)
                {
                    split_cache[step][best_split_parent].next_idx++;
                    if (split_cache[step][best_split_parent].next_idx >= split_cache[step][best_split_parent].count ||
                        split_cache[step][best_split_parent].next_idx >= config->cache_top_k)
                    {
                        split_cache[step][best_split_parent].exhausted = true;
                        step_exhaust_count[step]++;
                    }
                }
                else if (chosen_mode == 2)
                {
                    ext_cache[step][actual_used_ext_edges].next_idx++;
                    if (ext_cache[step][actual_used_ext_edges].next_idx >= ext_cache[step][actual_used_ext_edges].count ||
                        ext_cache[step][actual_used_ext_edges].next_idx >= config->cache_top_k)
                    {
                        ext_cache[step][actual_used_ext_edges].exhausted = true;
                        step_exhaust_count[step]++;
                    }
                }
                else
                {
                    step_exhaust_count[step]++;
                }

                bool force_backtrack = false;
                if (last_fail[step] == FAIL_MATH_BOUND) force_backtrack = true;

                double fallback = (step == 1) ? 15.5 : history_info[step - 1].threshold_main;
                if (!force_backtrack && get_best_untried_potential(step, current_hash, history_max_ext_allow[step], fallback, config->cache_top_k) != DBL_MAX)
                {
                    printf("          [RETRY] Trying alternative candidate in current Step %02d...\n", step);
                    continue;
                }
                else
                {
                    printf("\n[!!! BACKTRACK !!!] Step %02d dead end. Searching recovery tree...\n", step);
                    int target_step = find_recovery_step(history_mat, history_info, history_max_ext_allow, step, config->cache_top_k);
                    if (target_step >= 1) rerun_from_step(target_step, split_log_snap, &step);
                    else
                    {
                        printf("[FATAL] No recovery point. Retry Level %d exhausted.\n", retry_level);
                        step = 0;
                    }
                }
            }
        }

        if (global_success)
        {
            printf("\n[SUCCESS] Final optimization complete! Found Elite Path(s) at Retry Level %d.\n", retry_level);
            if (elite_count > 0)
            {
                int best_e = 0;
                for (int e = 1; e < elite_count; e++)
                    if (elites[e].final_thres < elites[best_e].final_thres) best_e = e;
                printf("          -> Outputting Elite Path %d with final Threshold %.4f dB.\n", best_e + 1, elites[best_e].final_thres);
                export_elite_path(&elites[best_e], output_dir);
            }
        }
        else retry_level++;
    }
    return global_success ? 0 : -1;
}

static void clear_matrix_state(MatrixState* s) { memset(s, 0, sizeof(*s)); }
static double compute_rate_from_cols(int c) { return (c > 0) ? ((double)KB / c) : 0.0; }
static int count_total_edges(const MatrixState* s)
{
    int e = 0;
    for (int i = 0; i < s->rows; i++)
        for (int j = 0; j < s->cols; j++)
            if (s->H[i][j]) e++;
    return e;
}
static bool ensure_output_dir(const char* p)
{
#ifdef _WIN32
    if (_mkdir(p) == 0) return true;
#else
    if (mkdir(p, 0755) == 0) return true;
#endif
    return (errno == EEXIST);
}
static bool load_core_matrix_4x48(const char* filename, MatrixState* state)
{
    FILE* fp = fopen(filename, "r");
    if (!fp) return false;
    clear_matrix_state(state);
    state->rows = CORE_ROWS;
    state->cols = CORE_COLS;
    for (int i = 0; i < CORE_ROWS; i++)
        for (int j = 0; j < CORE_COLS; j++)
            if (fscanf(fp, "%d", &state->H[i][j]) != 1) { fclose(fp); return false; }
    fclose(fp);
    return true;
}
static bool save_matrix_to_file(const char* filename, const MatrixState* state)
{
    FILE* fp = fopen(filename, "w");
    if (!fp) return false;
    for (int i = 0; i < state->rows; i++)
    {
        for (int j = 0; j < state->cols; j++)
        {
            fprintf(fp, "%d", state->H[i][j]);
            if (j + 1 < state->cols) fputc(' ', fp);
        }
        fputc('\n', fp);
    }
    fclose(fp);
    return true;
}
static bool save_step_summary_to_file(const char* filename, const MatrixState* state, const StepInfo* info, const SplitEvent* log, int log_count)
{
    FILE* fp = fopen(filename, "w");
    if (!fp) return false;
    fprintf(fp, "===== Step Summary =====\nStep         : %d\nType         : %s\nMatrix size  : %d x %d\nCode rate    : 44/%d = %.10f\nThreshold    : %.10f dB\nFitness      : %.10f\nParent row   : %d\nNew row idx  : %d\nNew col idx  : %d\nSupport wt   : %d\nActive pos   :", info->step_index, info->type == STEP_CORE ? "CORE" : info->type == STEP_SPLIT ? "SPLIT" : "EXTENSION",
        state->rows, state->cols, state->cols, info->code_rate, info->threshold_main, info->fitness, info->parent_row, info->new_row_index, info->new_col_index, info->support_weight);
    for (int i = 0; i < info->active_count; i++) fprintf(fp, " %d", info->active_positions[i]);
    fprintf(fp, "\nDescription  : %s\n", info->description);
    fclose(fp);
    return true;
}
static void print_step_header(int step, int retry_level, const MatrixState* cur, double target_soft, double target_hard, int ext_budget, int max_edges) { printf("\n##########################################################################\n[STEP %02d | Lvl %d] Matrix: %dx%d | Edges: %d | Target Hard: <= %.4f dB\n--------------------------------------------------------------------------\n", step, retry_level, cur->rows, cur->cols, count_total_edges(cur), target_hard); }
static int count_row_weight_prefix(const MatrixState* state, int row, int prefix)
{
    int w = 0, lim = (prefix < state->cols) ? prefix : state->cols;
    for (int j = 0; j < lim; j++)
        if (state->H[row][j]) w++;
    return w;
}
static bool is_split_candidate(const MatrixState* state, int core_row)
{
    if (core_row < 0 || core_row >= CORE_ROWS) return false;
    return count_row_weight_prefix(state, core_row, KB) >= SPLIT_MIN_WEIGHT;
}

static bool verify_split_transition(const MatrixState* cur, int parent_row, const Individual_SplitStep* ind, const MatrixState* next)
{
    const int old_rows = cur->rows, old_cols = cur->cols, new_row = old_rows, new_col = old_cols, split_limit = stepwise_min_int(cur->cols, KB);
    if (next->rows != old_rows + 1 || next->cols != old_cols + 1) return false;
    for (int i = 0; i < old_rows; ++i)
    {
        if (i == parent_row) continue;
        for (int j = 0; j < old_cols; ++j) if (next->H[i][j] != cur->H[i][j]) return false;
    }
    for (int j = 0; j < split_limit; ++j)
    {
        const int split_val = ind->split_mask[j] ? 1 : 0;
        if (split_val && cur->H[parent_row][j] != 1) return false;
        if ((next->H[parent_row][j] | next->H[new_row][j]) != cur->H[parent_row][j]) return false;
        if ((next->H[parent_row][j] & next->H[new_row][j]) != 0) return false;
    }
    for (int j = split_limit; j < old_cols; ++j)
    {
        if (next->H[parent_row][j] != cur->H[parent_row][j]) return false;
        if (next->H[new_row][j] != 0) return false;
    }
    for (int i = 0; i < old_rows; ++i) if (next->H[i][new_col] != ((i == parent_row) ? 1 : 0)) return false;
    if (next->H[new_row][new_col] != 1) return false;
    return true;
}

static bool verify_extension_transition(const MatrixState* cur, const Individual_ExtStep* ind, const MatrixState* next)
{
    const int old_rows = cur->rows, old_cols = cur->cols, new_row = old_rows, new_col = old_cols, optimize_limit = stepwise_min_int(cur->cols, FIRST_OPT_COLS);
    if (next->rows != old_rows + 1 || next->cols != old_cols + 1) return false;
    for (int i = 0; i < old_rows; ++i)
        for (int j = 0; j < old_cols; ++j) if (next->H[i][j] != cur->H[i][j]) return false;
    for (int j = 0; j < optimize_limit; ++j) if (next->H[new_row][j] != (ind->new_row_mask[j] ? 1 : 0)) return false;
    for (int j = optimize_limit; j < old_cols; ++j) if (next->H[new_row][j] != 0) return false;
    for (int i = 0; i < old_rows; ++i) if (next->H[i][new_col] != 0) return false;
    if (next->H[new_row][new_col] != 1) return false;
    return true;
}

static bool build_one_split_step(const MatrixState* cur, int parent_row, const Individual_SplitStep* ind, MatrixState* next, StepInfo* info)
{
    if (parent_row < 0 || parent_row >= CORE_ROWS || cur->rows + 1 > FINAL_ROWS || cur->cols + 1 > FINAL_COLS) return false;
    clear_matrix_state(next);
    next->rows = cur->rows + 1;
    next->cols = cur->cols + 1;
    for (int i = 0; i < cur->rows; i++)
        for (int j = 0; j < cur->cols; j++) next->H[i][j] = cur->H[i][j];
    const int new_row = cur->rows, new_col = cur->cols, split_limit = stepwise_min_int(cur->cols, KB);
    int active_count = 0;
    for (int j = 0; j < split_limit; j++)
    {
        const int parent_val = cur->H[parent_row][j], split_val = ind->split_mask[j] ? 1 : 0;
        if (split_val && parent_val != 1) return false;
        next->H[parent_row][j] = parent_val ^ split_val;
        next->H[new_row][j] = split_val;
        if (split_val) info->active_positions[active_count++] = j;
    }
    for (int j = split_limit; j < cur->cols; j++)
    {
        next->H[parent_row][j] = cur->H[parent_row][j];
        next->H[new_row][j] = 0;
    }
    next->H[parent_row][new_col] = 1;
    next->H[new_row][new_col] = 1;
    if (count_row_weight_prefix(next, parent_row, KB) < STEPWISE_MIN_UPDATED_WEIGHT) return false;
    if (count_row_weight_prefix(next, new_row, KB) < STEPWISE_MIN_SPLIT_WEIGHT) return false;
    if (!verify_split_transition(cur, parent_row, ind, next)) return false;
    info->step_index = cur->rows - CORE_ROWS + 1;
    info->type = STEP_SPLIT;
    info->rows_after = next->rows;
    info->cols_after = next->cols;
    info->code_rate = compute_rate_from_cols(next->cols);
    info->parent_row = parent_row;
    info->new_row_index = new_row;
    info->new_col_index = new_col;
    info->support_weight = active_count;
    info->active_count = active_count;
    snprintf(info->description, sizeof(info->description), "Split core row %d into row %d and new row %d using %d borrowed edges; anchor col=%d.", parent_row, parent_row, new_row, active_count, new_col);
    return true;
}

static bool build_one_extension_step(const MatrixState* cur, const Individual_ExtStep* ind, MatrixState* next, StepInfo* info)
{
    if (cur->rows + 1 > FINAL_ROWS || cur->cols + 1 > FINAL_COLS) return false;
    clear_matrix_state(next);
    next->rows = cur->rows + 1;
    next->cols = cur->cols + 1;
    for (int i = 0; i < cur->rows; i++)
        for (int j = 0; j < cur->cols; j++) next->H[i][j] = cur->H[i][j];
    const int new_row = cur->rows, new_col = cur->cols, optimize_limit = stepwise_min_int(cur->cols, FIRST_OPT_COLS);
    int active_count = 0;
    for (int j = 0; j < optimize_limit; j++)
    {
        next->H[new_row][j] = ind->new_row_mask[j] ? 1 : 0;
        if (next->H[new_row][j]) info->active_positions[active_count++] = j;
    }
    for (int j = optimize_limit; j < cur->cols; j++) next->H[new_row][j] = 0;
    next->H[new_row][new_col] = 1;
    if (count_row_weight_prefix(next, new_row, optimize_limit) < STEPWISE_MIN_EXT_WEIGHT) return false;
    if (!verify_extension_transition(cur, ind, next)) return false;
    info->step_index = cur->rows - CORE_ROWS + 1;
    info->type = STEP_EXTENSION;
    info->rows_after = next->rows;
    info->cols_after = next->cols;
    info->code_rate = compute_rate_from_cols(next->cols);
    info->parent_row = -1;
    info->new_row_index = new_row;
    info->new_col_index = new_col;
    info->support_weight = active_count;
    info->active_count = active_count;
    snprintf(info->description, sizeof(info->description), "Add ext row %d with %d active positions; anchor col=%d.", new_row, active_count, new_col);
    return true;
}

static StepFitness evaluate_core_step0(const MatrixState* core_state, void* pexit_context, StepInfo* info)
{
    (void)pexit_context;
    StepFitness fit = { 100.0, 100.0, DBL_MAX, DBL_MAX, DBL_MAX, false };
    const int* row_ptrs[FINAL_ROWS] = { 0 };
    for (int i = 0; i < core_state->rows; i++) row_ptrs[i] = core_state->H[i];
    double scales[CORE_COLS];
    for (int k = 0; k < CORE_COLS; k++) scales[k] = 1.0;
    PEXIT_Result r_main = find_single_pexit_threshold(44.0 / 48.0, core_state->rows, (const int* const*)row_ptrs, core_state->rows, core_state->cols, scales);
    double t_main = (r_main.code_rate > 0) ? r_main.threshold_ebn0_db : 100.0;
    scales[47] = 0.5264;
    PEXIT_Result r_aux = find_single_pexit_threshold(0.9258, core_state->rows, (const int* const*)row_ptrs, core_state->rows, core_state->cols, scales);
    double t_aux = (r_aux.code_rate > 0) ? r_aux.threshold_ebn0_db : 100.0;
    if (t_main < 50.0 && t_aux < 50.0)
    {
        fit.threshold_main_db = t_main;
        fit.threshold_aux_db = t_aux;
        fit.objective_db = t_main + t_aux;
        fit.true_threshold_db = t_main;
        fit.fitness = t_main + t_aux;
        fit.constructible = true;
    }
    if (info)
    {
        memset(info, 0, sizeof(*info));
        info->step_index = 0;
        info->type = STEP_CORE;
        info->rows_after = core_state->rows;
        info->cols_after = core_state->cols;
        info->code_rate = 44.0 / 48.0;
        info->threshold_main = fit.threshold_main_db;
        info->threshold_aux = fit.threshold_aux_db;
        info->fitness = fit.fitness;
    }
    return fit;
}

static StepFitness evaluate_current_matrix(const MatrixState* state, double target_rate, void* pexit_context, StepInfo* info)
{
    (void)pexit_context;
    StepFitness fit = { 100.0, NAN, DBL_MAX, DBL_MAX, DBL_MAX, false };
    const int* row_ptrs[FINAL_ROWS] = { 0 };
    for (int i = 0; i < state->rows; i++) row_ptrs[i] = state->H[i];
    double scales[FINAL_COLS];
    for (int k = 0; k < state->cols; k++) scales[k] = 1.0;
    PEXIT_Result r = find_single_pexit_threshold(target_rate, state->rows, (const int* const*)row_ptrs, state->rows, state->cols, scales);
    double t = (r.code_rate > 0) ? r.threshold_ebn0_db : 100.0;
    if (t < 50.0)
    {
        fit.threshold_main_db = t;
        fit.objective_db = t;
        fit.true_threshold_db = t;
        fit.fitness = t;
        fit.constructible = true;
    }
    if (info)
    {
        info->rows_after = state->rows;
        info->cols_after = state->cols;
        info->code_rate = target_rate;
        info->threshold_main = fit.threshold_main_db;
        info->threshold_aux = NAN;
        info->fitness = fit.fitness;
    }
    return fit;
}

static FitnessResult fitness_split_candidate(const MatrixState* cur, int parent_row, const Individual_SplitStep* ind, void* context, int thread_id)
{
    (void)thread_id;
    SearchContext* sctx = (SearchContext*)context;
    void* pexit_ctx = sctx ? sctx->pexit_context : NULL;
    int step = sctx ? sctx->step_index : 0;

    MatrixState next;
    StepInfo info;
    clear_matrix_state(&next);
    memset(&info, 0, sizeof(info));

    if (!build_one_split_step(cur, parent_row, ind, &next, &info))
    {
        FitnessResult bad;
        set_fitness_result(&bad, 100.0, NAN, DBL_MAX, DBL_MAX, false);
        return bad;
    }

    if (sctx)
    {
        int added_edges = count_total_edges(&next) - count_total_edges(cur);
        if (added_edges > sctx->remaining_budget + MAX_BORROW)
        {
            double fake_thres = 30.0 + (added_edges - sctx->remaining_budget) * 2.0;
            FitnessResult fake_res;
            set_fitness_result(&fake_res, fake_thres, NAN, fake_thres, fake_thres, true);
            return fake_res;
        }
    }

    uint64_t h = compute_state_hash(&next);
    int bucket = h & (MEMO_SIZE - 1);
    double cached_t = DBL_MAX;

#pragma omp critical(memo_lock)
    {
        if (memo_eval_hash[step][bucket] == h) cached_t = memo_best_thres[step][bucket];
    }

    if (cached_t != DBL_MAX)
    {
        FitnessResult res;
        set_fitness_result(&res, cached_t, NAN, cached_t, cached_t, true);
        return res;
    }

    FitnessResult res = evaluate_current_matrix(&next, compute_rate_from_cols(next.cols), pexit_ctx, &info);

    if (res.constructible)
    {
#pragma omp critical(memo_lock)
        {
            if (memo_eval_hash[step][bucket] == 0 ||
                memo_eval_hash[step][bucket] == h ||
                res.true_threshold_db < memo_best_thres[step][bucket])
            {
                memo_eval_hash[step][bucket] = h;
                memo_best_thres[step][bucket] = res.true_threshold_db;
            }
        }
    }
    return res;
}

static FitnessResult fitness_ext_candidate(const MatrixState* cur, const Individual_ExtStep* ind, void* context, int thread_id)
{
    (void)thread_id;
    SearchContext* sctx = (SearchContext*)context;
    void* pexit_ctx = sctx ? sctx->pexit_context : NULL;
    int step = sctx ? sctx->step_index : 0;

    MatrixState next;
    StepInfo info;
    clear_matrix_state(&next);
    memset(&info, 0, sizeof(info));

    if (!build_one_extension_step(cur, ind, &next, &info))
    {
        FitnessResult bad;
        set_fitness_result(&bad, 100.0, NAN, DBL_MAX, DBL_MAX, false);
        return bad;
    }

    if (sctx)
    {
        int added_edges = count_total_edges(&next) - count_total_edges(cur);
        if (added_edges > sctx->remaining_budget + MAX_BORROW)
        {
            double fake_thres = 30.0 + (added_edges - sctx->remaining_budget) * 2.0;
            FitnessResult fake_res;
            set_fitness_result(&fake_res, fake_thres, NAN, fake_thres, fake_thres, true);
            return fake_res;
        }
    }

    uint64_t h = compute_state_hash(&next);
    int bucket = h & (MEMO_SIZE - 1);
    double cached_t = DBL_MAX;

#pragma omp critical(memo_lock)
    {
        if (memo_eval_hash[step][bucket] == h) cached_t = memo_best_thres[step][bucket];
    }

    if (cached_t != DBL_MAX)
    {
        FitnessResult res;
        set_fitness_result(&res, cached_t, NAN, cached_t, cached_t, true);
        return res;
    }

    FitnessResult res = evaluate_current_matrix(&next, compute_rate_from_cols(next.cols), pexit_ctx, &info);

    if (res.constructible)
    {
#pragma omp critical(memo_lock)
        {
            if (memo_eval_hash[step][bucket] == 0 ||
                memo_eval_hash[step][bucket] == h ||
                res.true_threshold_db < memo_best_thres[step][bucket])
            {
                memo_eval_hash[step][bucket] = h;
                memo_best_thres[step][bucket] = res.true_threshold_db;
            }
        }
    }
    return res;
}
