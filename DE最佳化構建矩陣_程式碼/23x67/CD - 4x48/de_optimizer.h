#ifndef DE_OPTIMIZER_H
#define DE_OPTIMIZER_H

#include <stdio.h>
#include <stdlib.h>
#include <float.h>
#include <string.h>
#include <stdbool.h>
#include <math.h>
#include <limits.h>
#include <stdint.h>
#include <omp.h>

#include "rand_t_c.h"

#ifndef FILENAME_BUFFER_SIZE
#define FILENAME_BUFFER_SIZE 512
#endif

#define KB 44
#define CORE_ROWS 4
#define CORE_COLS 48
#define FINAL_ROWS 23
#define FINAL_COLS 67
#define FIRST_OPT_COLS 48

#ifndef CACHE_TOP_K
#define CACHE_TOP_K 4
#endif

/* =========================================================================
 * 自適應 DE 參數設定 (Adaptive Search Effort)
 * ========================================================================= */
#define MAX_POPULATION_SIZE 500
#define MIN_POPULATION_SIZE 10

 /* Quick 模式 (預設，用於順利推進時) */
#define DEFAULT_QUICK_POP 150
#define DEFAULT_QUICK_GENS 150
#define DEFAULT_QUICK_STAG 15

/* Deep 模式 (用於卡關、Fail次數多或候選池提早枯竭時) */
#define DEFAULT_DEEP_POP 500
#define DEFAULT_DEEP_GENS 500
#define DEFAULT_DEEP_STAG 20

/* DE 演算法通用常數 */
#define ARCHIVE_SIZE_RATIO 2.5
#define HISTORICAL_MEMORY_SIZE 8
#define P_BEST_RATIO 0.15
#define JDE_PARAM_RESET_PROB 0.15
#define PLATEAU_K 20
#define PLATEAU_RECOVERY_GENS 20
#define MUTATION_STRATEGY_COUNT 3
#define EPSILON_GREEDY 0.05
#define DIFF_MIN_RATIO 0.05
#define F_MIN 0.05
#define ARCHIVE_BIAS_START 0.4

#define STEPWISE_MIN_SPLIT_WEIGHT 2
#define STEPWISE_MIN_UPDATED_WEIGHT 2
#define STEPWISE_DEFAULT_MAX_SPLIT_RATIO 0.65
#define STEPWISE_DEFAULT_MIN_SPLIT_RATIO 0.20
#define STEPWISE_MIN_EXT_WEIGHT 3
#define STEPWISE_OPTIMIZE_ONLY_FIRST48 1

/* 預設邊數風險懲罰權重 */
#define EDGE_PENALTY_FACTOR 0.0001

/* =========================================================================
 * 資料結構定義
 * ========================================================================= */
typedef struct
{
    int rows;
    int cols;
    int H[FINAL_ROWS][FINAL_COLS];
} MatrixState;

typedef struct
{
    double threshold_main_db;
    double threshold_aux_db;
    double objective_db;
    double true_threshold_db;
    double fitness;
    bool constructible;
} FitnessResult;

typedef FitnessResult StepFitness;

typedef struct
{
    uint8_t split_mask[FINAL_COLS];
    double fitness;
    double true_threshold;
} Individual_SplitStep;

typedef struct
{
    uint8_t new_row_mask[FINAL_COLS];
    double fitness;
    double true_threshold;
} Individual_ExtStep;

typedef struct
{
    Individual_SplitStep inds[CACHE_TOP_K];
    FitnessResult fits[CACHE_TOP_K];
    int count;
} SplitCandidatePool;

typedef struct
{
    Individual_ExtStep inds[CACHE_TOP_K];
    FitnessResult fits[CACHE_TOP_K];
    int count;
} ExtCandidatePool;

/* 動態風險與預算感知上下文 */
typedef struct
{
    void* pexit_context;
    double current_edge_penalty;
    int remaining_budget;
    int step_index;
    int de_effort_level;
} SearchContext;

typedef FitnessResult(*FitnessFunc_SplitStep)(const MatrixState* cur,
    int parent_row,
    const Individual_SplitStep* ind,
    void* context,
    int thread_id);

typedef FitnessResult(*FitnessFunc_ExtStep)(const MatrixState* cur,
    const Individual_ExtStep* ind,
    void* context,
    int thread_id);

static inline int stepwise_min_int(int a, int b) { return (a < b) ? a : b; }
static inline int stepwise_max_int(int a, int b) { return (a > b) ? a : b; }

static inline void set_fitness_result(FitnessResult* dst,
    double threshold_main_db,
    double threshold_aux_db,
    double objective_db,
    double true_threshold_db,
    bool constructible)
{
    dst->threshold_main_db = threshold_main_db;
    dst->threshold_aux_db = threshold_aux_db;
    dst->objective_db = objective_db;
    dst->true_threshold_db = true_threshold_db;
    dst->fitness = objective_db;
    dst->constructible = constructible;
}

/* ============================= Split helpers ============================= */
static inline int count_parent_support_prefix(const MatrixState* cur, int parent_row, int prefix_len)
{
    int w = 0;
    for (int j = 0; j < prefix_len; ++j)
        if (cur->H[parent_row][j]) ++w;
    return w;
}

static inline int count_mask_weight_prefix_u8(const uint8_t* mask, int prefix_len)
{
    int w = 0;
    for (int j = 0; j < prefix_len; ++j)
        if (mask[j]) ++w;
    return w;
}

static inline int compute_min_split_weight_from_parent(int parent_support, double min_ratio, int hard_min)
{
    int w = (int)ceil(parent_support * min_ratio);
    return stepwise_max_int(hard_min, w);
}

static inline int compute_max_split_weight_from_parent(int parent_support, double max_ratio, int min_updated_weight)
{
    int by_ratio = (int)floor(parent_support * max_ratio);
    int by_updated = parent_support - min_updated_weight;
    int w = stepwise_min_int(by_ratio, by_updated);
    return stepwise_max_int(0, w);
}

static inline void get_dynamic_split_ratios(SearchContext* sctx, double* min_ratio, double* max_ratio)
{
    *min_ratio = STEPWISE_DEFAULT_MIN_SPLIT_RATIO;
    *max_ratio = STEPWISE_DEFAULT_MAX_SPLIT_RATIO;
    if (sctx) {
        if (sctx->step_index > 14) {
            *min_ratio = 0.40;
            *max_ratio = 0.50;
        }
        else if (sctx->step_index > 10) {
            *min_ratio = 0.35;
            *max_ratio = 0.55;
        }
        else if (sctx->step_index > 6) {
            *min_ratio = 0.30;
            *max_ratio = 0.60;
        }
    }
}

static inline void random_fill_subset_from_parent(uint8_t* split_mask,
    const MatrixState* cur,
    int parent_row,
    int prefix_len,
    int target_weight,
    int thread_id)
{
    memset(split_mask, 0, (size_t)FINAL_COLS * sizeof(uint8_t));
    int support_positions[FINAL_COLS];
    int support_count = 0;
    for (int j = 0; j < prefix_len; ++j)
    {
        if (cur->H[parent_row][j] == 1) support_positions[support_count++] = j;
    }
    if (support_count <= 0) return;
    if (target_weight > support_count) target_weight = support_count;
    if (target_weight < 0) target_weight = 0;

    for (int i = 0; i < target_weight; ++i)
    {
        int pick = i + (int)floor(uniform_rand(thread_id) * (support_count - i));
        int tmp = support_positions[i];
        support_positions[i] = support_positions[pick];
        support_positions[pick] = tmp;
        split_mask[support_positions[i]] = 1;
    }
}

static inline void initialize_individual_split_step(Individual_SplitStep* p,
    const MatrixState* cur,
    int parent_row,
    SearchContext* sctx,
    int thread_id)
{
    const int prefix = stepwise_min_int(cur->cols, KB);
    const int parent_support = count_parent_support_prefix(cur, parent_row, prefix);

    double min_ratio, max_ratio;
    get_dynamic_split_ratios(sctx, &min_ratio, &max_ratio);

    const int min_w = compute_min_split_weight_from_parent(parent_support, min_ratio, STEPWISE_MIN_SPLIT_WEIGHT);
    const int max_w = compute_max_split_weight_from_parent(parent_support, max_ratio, STEPWISE_MIN_UPDATED_WEIGHT);

    memset(p, 0, sizeof(*p));
    if (parent_support <= 0 || max_w < min_w)
    {
        p->fitness = DBL_MAX;
        p->true_threshold = DBL_MAX;
        return;
    }

    int target_weight = min_w;
    if (max_w > min_w) target_weight = min_w + (int)floor(uniform_rand(thread_id) * (max_w - min_w + 1));

    random_fill_subset_from_parent(p->split_mask, cur, parent_row, prefix, target_weight, thread_id);
    p->fitness = DBL_MAX;
    p->true_threshold = DBL_MAX;
}

static inline void repair_individual_split_step(Individual_SplitStep* p,
    const MatrixState* cur,
    int parent_row,
    SearchContext* sctx,
    int thread_id)
{
    const int prefix = stepwise_min_int(cur->cols, KB);
    const int parent_support = count_parent_support_prefix(cur, parent_row, prefix);

    double min_ratio, max_ratio;
    get_dynamic_split_ratios(sctx, &min_ratio, &max_ratio);

    const int min_w = compute_min_split_weight_from_parent(parent_support, min_ratio, STEPWISE_MIN_SPLIT_WEIGHT);
    const int max_w = compute_max_split_weight_from_parent(parent_support, max_ratio, STEPWISE_MIN_UPDATED_WEIGHT);

    for (int j = 0; j < prefix; ++j)
    {
        if (p->split_mask[j] && cur->H[parent_row][j] != 1) p->split_mask[j] = 0;
    }
    for (int j = prefix; j < FINAL_COLS; ++j) p->split_mask[j] = 0;

    int current_w = count_mask_weight_prefix_u8(p->split_mask, prefix);

    while (current_w > max_w && current_w > 0)
    {
        int active_positions[FINAL_COLS];
        int cnt = 0;
        for (int j = 0; j < prefix; ++j)
            if (p->split_mask[j]) active_positions[cnt++] = j;
        if (cnt <= 0) break;
        int pick = active_positions[(int)floor(uniform_rand(thread_id) * cnt)];
        p->split_mask[pick] = 0;
        --current_w;
    }
    while (current_w < min_w)
    {
        int candidate_positions[FINAL_COLS];
        int cnt = 0;
        for (int j = 0; j < prefix; ++j)
        {
            if (!p->split_mask[j] && cur->H[parent_row][j] == 1) candidate_positions[cnt++] = j;
        }
        if (cnt <= 0) break;
        int pick = candidate_positions[(int)floor(uniform_rand(thread_id) * cnt)];
        p->split_mask[pick] = 1;
        ++current_w;
    }
    while ((parent_support - current_w) < STEPWISE_MIN_UPDATED_WEIGHT && current_w > 0)
    {
        int active_positions[FINAL_COLS];
        int cnt = 0;
        for (int j = 0; j < prefix; ++j)
            if (p->split_mask[j]) active_positions[cnt++] = j;
        if (cnt <= 0) break;
        int pick = active_positions[(int)floor(uniform_rand(thread_id) * cnt)];
        p->split_mask[pick] = 0;
        --current_w;
    }
}

/* =========================== Extension helpers =========================== */
static inline void initialize_individual_ext_step(Individual_ExtStep* p,
    const MatrixState* cur,
    int max_ext_weight,
    SearchContext* sctx,
    int thread_id)
{
    memset(p, 0, sizeof(*p));
    const int prefix = STEPWISE_OPTIMIZE_ONLY_FIRST48 ? stepwise_min_int(cur->cols, FIRST_OPT_COLS) : cur->cols;

    /*
     * [硬限制檢查] 這裡的 max_ext_weight 已經被主程式 design_new_bg1.c 嚴格設定為：
     * Step <= 13 時，不得超過 12；
     * Step >= 14 時，不得超過 15。
     * 同時確保不超出當前剩餘的 budget，完美遵守分階段放寬的規則。
     */
    int budget = sctx ? sctx->remaining_budget : 999;
    int safe_max = max_ext_weight;
    if (safe_max > budget) safe_max = budget;
    if (safe_max < STEPWISE_MIN_EXT_WEIGHT) safe_max = STEPWISE_MIN_EXT_WEIGHT;
    if (safe_max > prefix) safe_max = prefix;

    int target_weight = STEPWISE_MIN_EXT_WEIGHT;
    if (safe_max > STEPWISE_MIN_EXT_WEIGHT)
    {
        if (sctx && budget <= safe_max + 1)
        {
            target_weight = STEPWISE_MIN_EXT_WEIGHT + (uniform_rand(thread_id) < 0.8 ? 0 : 1);
            if (target_weight > safe_max) target_weight = safe_max;
        }
        else
        {
            target_weight = STEPWISE_MIN_EXT_WEIGHT + (int)floor(uniform_rand(thread_id) * (safe_max - STEPWISE_MIN_EXT_WEIGHT + 1));
        }
    }

    int positions[FINAL_COLS];
    for (int j = 0; j < prefix; ++j) positions[j] = j;

    for (int i = 0; i < target_weight; ++i)
    {
        int pick = i + (int)floor(uniform_rand(thread_id) * (prefix - i));
        int tmp = positions[i];
        positions[i] = positions[pick];
        positions[pick] = tmp;
        p->new_row_mask[positions[i]] = 1;
    }
    p->fitness = DBL_MAX;
    p->true_threshold = DBL_MAX;
}

static inline void repair_individual_ext_step(Individual_ExtStep* p,
    const MatrixState* cur,
    int max_ext_weight,
    SearchContext* sctx,
    int thread_id)
{
    const int prefix = STEPWISE_OPTIMIZE_ONLY_FIRST48 ? stepwise_min_int(cur->cols, FIRST_OPT_COLS) : cur->cols;

    /* [硬限制檢查] 修復機制同樣嚴格看守 12/15 的邊數上限，確保突變或交配不會產生超限個體 */
    int budget = sctx ? sctx->remaining_budget : 999;
    int safe_max = max_ext_weight;
    if (safe_max > budget) safe_max = budget;
    if (safe_max < STEPWISE_MIN_EXT_WEIGHT) safe_max = STEPWISE_MIN_EXT_WEIGHT;
    if (safe_max > prefix) safe_max = prefix;

    for (int j = prefix; j < FINAL_COLS; ++j) p->new_row_mask[j] = 0;
    int current_w = count_mask_weight_prefix_u8(p->new_row_mask, prefix);

    while (current_w > safe_max && current_w > 0)
    {
        int active_positions[FINAL_COLS];
        int cnt = 0;
        for (int j = 0; j < prefix; ++j)
            if (p->new_row_mask[j]) active_positions[cnt++] = j;
        if (cnt <= 0) break;
        int pick = active_positions[(int)floor(uniform_rand(thread_id) * cnt)];
        p->new_row_mask[pick] = 0;
        --current_w;
    }

    while (current_w < STEPWISE_MIN_EXT_WEIGHT)
    {
        int inactive_positions[FINAL_COLS];
        int cnt = 0;
        for (int j = 0; j < prefix; ++j)
            if (!p->new_row_mask[j]) inactive_positions[cnt++] = j;
        if (cnt <= 0) break;
        int pick = inactive_positions[(int)floor(uniform_rand(thread_id) * cnt)];
        p->new_row_mask[pick] = 1;
        ++current_w;
    }
}

static inline int compare_individuals_split(const void* a, const void* b)
{
    const Individual_SplitStep* A = (const Individual_SplitStep*)a;
    const Individual_SplitStep* B = (const Individual_SplitStep*)b;
    if (A->fitness < B->fitness) return -1;
    if (A->fitness > B->fitness) return 1;
    return 0;
}

static inline int compare_individuals_ext(const void* a, const void* b)
{
    const Individual_ExtStep* A = (const Individual_ExtStep*)a;
    const Individual_ExtStep* B = (const Individual_ExtStep*)b;
    if (A->fitness < B->fitness) return -1;
    if (A->fitness > B->fitness) return 1;
    return 0;
}

static inline bool equal_masks_u8(const uint8_t* a, const uint8_t* b, int len)
{
    return memcmp(a, b, (size_t)len * sizeof(uint8_t)) == 0;
}

static inline bool archive_contains_split(const Individual_SplitStep* archive, int archive_size, const Individual_SplitStep* cand)
{
    for (int i = 0; i < archive_size; ++i)
        if (equal_masks_u8(archive[i].split_mask, cand->split_mask, FINAL_COLS)) return true;
    return false;
}

static inline bool archive_contains_ext(const Individual_ExtStep* archive, int archive_size, const Individual_ExtStep* cand)
{
    for (int i = 0; i < archive_size; ++i)
        if (equal_masks_u8(archive[i].new_row_mask, cand->new_row_mask, FINAL_COLS)) return true;
    return false;
}

static inline void mutate_crossover_split_step(const Individual_SplitStep* target, const Individual_SplitStep* best, const Individual_SplitStep* pbest, const Individual_SplitStep* r1, const Individual_SplitStep* r2, Individual_SplitStep* trial, double Fi, double CRi, int prefix_len, int mutation_strategy, int thread_id)
{
    memset(trial, 0, sizeof(*trial));
    int jrand = (int)floor(uniform_rand(thread_id) * prefix_len);
    for (int j = 0; j < prefix_len; ++j)
    {
        if (uniform_rand(thread_id) < CRi || j == jrand)
        {
            double vj;
            switch (mutation_strategy)
            {
            case 0:
                vj = (double)target->split_mask[j] + Fi * ((double)pbest->split_mask[j] - (double)target->split_mask[j]) + Fi * ((double)r1->split_mask[j] - (double)r2->split_mask[j]);
                break;
            case 1:
                vj = (double)r1->split_mask[j] + Fi * ((double)best->split_mask[j] - (double)r2->split_mask[j]);
                break;
            default:
                vj = (double)best->split_mask[j] + Fi * ((double)r1->split_mask[j] - (double)r2->split_mask[j]);
                break;
            }
            trial->split_mask[j] = (uniform_rand(thread_id) < (1.0 / (1.0 + exp(-(vj - 0.5))))) ? 1 : 0;
        }
        else trial->split_mask[j] = target->split_mask[j];
    }
    trial->fitness = DBL_MAX;
    trial->true_threshold = DBL_MAX;
}

static inline void mutate_crossover_ext_step(const Individual_ExtStep* target, const Individual_ExtStep* best, const Individual_ExtStep* pbest, const Individual_ExtStep* r1, const Individual_ExtStep* r2, Individual_ExtStep* trial, double Fi, double CRi, int prefix_len, int mutation_strategy, int thread_id)
{
    memset(trial, 0, sizeof(*trial));
    int jrand = (int)floor(uniform_rand(thread_id) * prefix_len);
    for (int j = 0; j < prefix_len; ++j)
    {
        if (uniform_rand(thread_id) < CRi || j == jrand)
        {
            double vj;
            switch (mutation_strategy)
            {
            case 0:
                vj = (double)target->new_row_mask[j] + Fi * ((double)pbest->new_row_mask[j] - (double)target->new_row_mask[j]) + Fi * ((double)r1->new_row_mask[j] - (double)r2->new_row_mask[j]);
                break;
            case 1:
                vj = (double)r1->new_row_mask[j] + Fi * ((double)best->new_row_mask[j] - (double)r2->new_row_mask[j]);
                break;
            default:
                vj = (double)best->new_row_mask[j] + Fi * ((double)r1->new_row_mask[j] - (double)r2->new_row_mask[j]);
                break;
            }
            trial->new_row_mask[j] = (uniform_rand(thread_id) < (1.0 / (1.0 + exp(-(vj - 0.5))))) ? 1 : 0;
        }
        else trial->new_row_mask[j] = target->new_row_mask[j];
    }
    trial->fitness = DBL_MAX;
    trial->true_threshold = DBL_MAX;
}

/* =========================================================================
 * Core DE Optimizer: Split Step
 * ========================================================================= */
static inline bool run_de_optimizer_split_step_topk(const MatrixState* cur,
    int parent_row,
    FitnessFunc_SplitStep fitness_func,
    void* context,
    SplitCandidatePool* pool)
{
    if (!cur || !fitness_func || !pool) return false;
    memset(pool, 0, sizeof(*pool));

    SearchContext* sctx = (SearchContext*)context;
    double dynamic_penalty = EDGE_PENALTY_FACTOR;
    int effort_level = 0;
    int step_idx = 0;
    if (sctx != NULL)
    {
        if (sctx->current_edge_penalty > 0.0) dynamic_penalty = sctx->current_edge_penalty;
        effort_level = sctx->de_effort_level;
        step_idx = sctx->step_index;
    }

    int init_pop_size = (effort_level > 0) ? DEFAULT_DEEP_POP : DEFAULT_QUICK_POP;
    int max_gens = (effort_level > 0) ? DEFAULT_DEEP_GENS : DEFAULT_QUICK_GENS;
    int stag_limit = (effort_level > 0) ? DEFAULT_DEEP_STAG : DEFAULT_QUICK_STAG;
    int max_evals = init_pop_size * max_gens;

    double dynamic_jde_reset = JDE_PARAM_RESET_PROB;
    if (step_idx > 14) dynamic_jde_reset = 0.30;
    else if (step_idx > 10) dynamic_jde_reset = 0.20;
    else if (step_idx > 6)  dynamic_jde_reset = 0.18;

    const int prefix = stepwise_min_int(cur->cols, KB);
    const int parent_support = count_parent_support_prefix(cur, parent_row, prefix);

    double min_ratio, max_ratio;
    get_dynamic_split_ratios(sctx, &min_ratio, &max_ratio);

    const int min_w = compute_min_split_weight_from_parent(parent_support, min_ratio, STEPWISE_MIN_SPLIT_WEIGHT);
    const int max_w = compute_max_split_weight_from_parent(parent_support, max_ratio, STEPWISE_MIN_UPDATED_WEIGHT);

    if (parent_support <= 0 || max_w < min_w) return false;

    Individual_SplitStep* population = (Individual_SplitStep*)malloc((size_t)init_pop_size * sizeof(Individual_SplitStep));
    if (!population) return false;

    int current_population_size = init_pop_size;
    int archive_capacity = (int)(init_pop_size * ARCHIVE_SIZE_RATIO);
    Individual_SplitStep* archive = (Individual_SplitStep*)malloc((size_t)archive_capacity * sizeof(Individual_SplitStep));
    int archive_size = 0;

    double M_F[HISTORICAL_MEMORY_SIZE], M_CR[HISTORICAL_MEMORY_SIZE];
    for (int h = 0; h < HISTORICAL_MEMORY_SIZE; ++h)
    {
        M_F[h] = 0.5;
        M_CR[h] = 0.8;
    }
    int memory_idx = 0;

    int num_evaluations = 0, stagnation_counter = 0, plateau_counter = 0, recovery_mode_gens = 0;
    double last_best_fitness = DBL_MAX;
    long strategy_success_count[MUTATION_STRATEGY_COUNT] = { 0 };
    long strategy_total_count[MUTATION_STRATEGY_COUNT] = { 0 };

#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < current_population_size; ++i)
        initialize_individual_split_step(&population[i], cur, parent_row, sctx, omp_get_thread_num());

    for (int gen = 0; gen < max_gens && num_evaluations < max_evals; ++gen)
    {
        qsort(population, (size_t)current_population_size, sizeof(Individual_SplitStep), compare_individuals_split);

        if (population[0].fitness < last_best_fitness - 1e-9)
        {
            last_best_fitness = population[0].fitness;
            stagnation_counter = 0;
        }
        else if (population[0].fitness != DBL_MAX) stagnation_counter++;

        if (stagnation_counter >= stag_limit)
        {
#pragma omp parallel for schedule(dynamic)
            for (int i = current_population_size / 2; i < current_population_size; ++i)
                initialize_individual_split_step(&population[i], cur, parent_row, sctx, omp_get_thread_num());
            for (int h = 0; h < HISTORICAL_MEMORY_SIZE; ++h)
            {
                M_F[h] = 0.5;
                M_CR[h] = 0.8;
            }
            stagnation_counter = 0;
        }

        if (recovery_mode_gens > 0)
        {
            recovery_mode_gens--;
            plateau_counter = 0;
        }
        else if (plateau_counter >= PLATEAU_K)
        {
            recovery_mode_gens = PLATEAU_RECOVERY_GENS;
            plateau_counter = 0;
        }

        Individual_SplitStep* next_pop = (Individual_SplitStep*)malloc((size_t)current_population_size * sizeof(Individual_SplitStep));

        double SF[MAX_POPULATION_SIZE], SCR[MAX_POPULATION_SIZE], dF[MAX_POPULATION_SIZE];
        int global_success_count = 0;

#pragma omp parallel for schedule(dynamic)
        for (int i = 0; i < current_population_size; ++i)
        {
            int tid = omp_get_thread_num();
            if (population[i].fitness == DBL_MAX)
            {
                FitnessResult res = fitness_func(cur, parent_row, &population[i], context, tid);
                if (res.constructible)
                {
                    population[i].true_threshold = res.true_threshold_db;
                    population[i].fitness = res.true_threshold_db + (2.0 * dynamic_penalty);
                }
                else
                {
                    population[i].fitness = DBL_MAX;
                    population[i].true_threshold = DBL_MAX;
                }
#pragma omp atomic
                num_evaluations++;
            }

            int mem_r = (int)floor(uniform_rand(tid) * HISTORICAL_MEMORY_SIZE);
            double Fi = cauchy_rand(M_F[mem_r], 0.1, tid), CRi = gauss_rand(M_CR[mem_r], 0.1, tid);
            int while_limit = 0;
            while ((Fi <= F_MIN || Fi > 1.0) && while_limit++ < 50)
                Fi = cauchy_rand(M_F[mem_r], 0.1, tid);
            if (Fi <= F_MIN || Fi > 1.0) Fi = 0.5;
            if (CRi > 1.0) CRi = 1.0;
            if (CRi < 0.0) CRi = 0.0;

            if (uniform_rand(tid) < dynamic_jde_reset)
            {
                Fi = 0.1 + uniform_rand(tid) * 0.9;
                CRi = uniform_rand(tid);
            }
            if (recovery_mode_gens > 0)
            {
                Fi = 0.7 + 0.3 * uniform_rand(tid);
                CRi = 0.9 + 0.1 * uniform_rand(tid);
            }

            int p_num = stepwise_max_int(2, (int)floor(current_population_size * P_BEST_RATIO));
            int pbest_idx = (int)floor(uniform_rand(tid) * p_num);
            int mutation_strategy = 0, r1 = -1, r2_idx = -1, diff_remedy_attempts = 2;
            const Individual_SplitStep* r2_vec = NULL;

            while (1)
            {
                do
                {
                    r1 = (int)floor(uniform_rand(tid) * current_population_size);
                } while (r1 == i || r1 == pbest_idx);
                double p_archive = ((double)num_evaluations / max_evals) * ((archive_size > 0) ? ((double)archive_size / (current_population_size + archive_size)) : 0.0) + (1.0 - ((double)num_evaluations / max_evals)) * ARCHIVE_BIAS_START;
                if (recovery_mode_gens > 0) p_archive = fmin(0.9, p_archive * 1.5);

                if (uniform_rand(tid) < p_archive && archive_size > 0)
                {
                    r2_vec = &archive[(int)floor(uniform_rand(tid) * archive_size)];
                }
                else
                {
                    do
                    {
                        r2_idx = (int)floor(uniform_rand(tid) * current_population_size);
                    } while (r2_idx == i || r2_idx == pbest_idx || r2_idx == r1);
                    r2_vec = &population[r2_idx];
                }
                int diff_bits = 0;
                for (int j = 0; j < prefix; ++j)
                    if (population[r1].split_mask[j] != r2_vec->split_mask[j]) diff_bits++;
                if (diff_bits >= prefix * DIFF_MIN_RATIO || diff_remedy_attempts == 0)
                {
                    if (diff_remedy_attempts < 2) mutation_strategy = 1;
                    break;
                }
                diff_remedy_attempts--;
            }

            if (mutation_strategy != 1)
            {
                double strat_probs[MUTATION_STRATEGY_COUNT], total_rate = 0.0;
                for (int s = 0; s < MUTATION_STRATEGY_COUNT; ++s)
                {
                    strat_probs[s] = (strategy_total_count[s] > 0) ? ((double)strategy_success_count[s] / strategy_total_count[s]) + EPSILON_GREEDY : EPSILON_GREEDY;
                    total_rate += strat_probs[s];
                }
                double rand_p = uniform_rand(tid) * total_rate, cumulative = 0.0;
                for (int s = 0; s < MUTATION_STRATEGY_COUNT; ++s)
                {
                    cumulative += strat_probs[s];
                    if (rand_p <= cumulative) { mutation_strategy = s; break; }
                }
            }
#pragma omp atomic
            strategy_total_count[mutation_strategy]++;

            Individual_SplitStep trial;
            mutate_crossover_split_step(&population[i], &population[0], &population[pbest_idx], &population[r1], r2_vec, &trial, Fi, CRi, prefix, mutation_strategy, tid);
            repair_individual_split_step(&trial, cur, parent_row, sctx, tid);

            FitnessResult trial_res = fitness_func(cur, parent_row, &trial, context, tid);

            if (trial_res.constructible)
            {
                trial.true_threshold = trial_res.true_threshold_db;
                trial.fitness = trial_res.true_threshold_db + (2.0 * dynamic_penalty);
            }
            else
            {
                trial.fitness = DBL_MAX;
                trial.true_threshold = DBL_MAX;
            }

#pragma omp atomic
            num_evaluations++;

            if (trial.fitness <= population[i].fitness)
            {
                if (trial.fitness < population[i].fitness)
                {
#pragma omp atomic
                    strategy_success_count[mutation_strategy]++;
#pragma omp critical
                    {
                        if (!archive_contains_split(archive, archive_size, &population[i]))
                        {
                            if (archive_size < archive_capacity) archive[archive_size++] = population[i];
                            else archive[(int)floor(uniform_rand(tid) * archive_capacity)] = population[i];
                        }
                    }
                }
                int idx;
#pragma omp atomic capture
                idx = global_success_count++;
                if (idx < MAX_POPULATION_SIZE)
                {
                    dF[idx] = fabs(population[i].fitness - trial.fitness);
                    SF[idx] = Fi;
                    SCR[idx] = CRi;
                }
                next_pop[i] = trial;
            }
            else next_pop[i] = population[i];
        }

        int success_count = (global_success_count > current_population_size) ? current_population_size : global_success_count;
        if (success_count == 0) plateau_counter++;
        else plateau_counter = 0;

        if (success_count > 0)
        {
            double sum_df = 0.0, MF_num = 0.0, MF_den = 0.0, MC_num = 0.0, MC_den = 0.0;
            int safe_count = stepwise_min_int(success_count, MAX_POPULATION_SIZE);
            for (int k = 0; k < safe_count; ++k) sum_df += dF[k];
            if (sum_df > 1e-9)
            {
                for (int k = 0; k < safe_count; ++k)
                {
                    double w = dF[k] / sum_df;
                    MF_num += w * SF[k] * SF[k];
                    MF_den += w * SF[k];
                    MC_num += w * SCR[k] * SCR[k];
                    MC_den += w * SCR[k];
                }
                if (MF_den > 1e-9) M_F[memory_idx] = MF_num / MF_den;
                if (MC_den > 1e-9) M_CR[memory_idx] = MC_num / MC_den;
                memory_idx = (memory_idx + 1) % HISTORICAL_MEMORY_SIZE;
            }
        }
        if (gen > 0 && gen % 30 == 0)
        {
            for (int s = 0; s < MUTATION_STRATEGY_COUNT; ++s)
            {
                strategy_success_count[s] /= 2;
                strategy_total_count[s] /= 2;
            }
        }
        memcpy(population, next_pop, (size_t)current_population_size * sizeof(Individual_SplitStep));
        free(next_pop);

        int next_size = (int)llround((double)init_pop_size - sqrt((double)num_evaluations / max_evals) * (init_pop_size - MIN_POPULATION_SIZE));
        if (next_size < MIN_POPULATION_SIZE) next_size = MIN_POPULATION_SIZE;
        if (next_size < current_population_size)
        {
            qsort(population, (size_t)current_population_size, sizeof(Individual_SplitStep), compare_individuals_split);
            current_population_size = next_size;
            archive_capacity = (int)((double)current_population_size * ARCHIVE_SIZE_RATIO);
            if (archive_size > archive_capacity) archive_size = archive_capacity;
        }
    }

    qsort(population, (size_t)current_population_size, sizeof(Individual_SplitStep), compare_individuals_split);
    for (int i = 0; i < current_population_size && pool->count < CACHE_TOP_K; ++i)
    {
        if (population[i].fitness == DBL_MAX) continue;
        bool is_dup = false;
        for (int k = 0; k < pool->count; ++k)
        {
            if (equal_masks_u8(pool->inds[k].split_mask, population[i].split_mask, FINAL_COLS) ||
                fabs(pool->inds[k].fitness - population[i].fitness) < 1e-4)
            {
                is_dup = true;
                break;
            }
        }
        if (!is_dup)
        {
            pool->inds[pool->count] = population[i];
            set_fitness_result(&pool->fits[pool->count], population[i].true_threshold, NAN, population[i].fitness, population[i].true_threshold, true);
            pool->count++;
        }
    }
    free(population);
    free(archive);
    return pool->count > 0;
}

/* =========================================================================
 * Core DE Optimizer: Extension Step
 * ========================================================================= */
static inline bool run_de_optimizer_extension_step_topk(const MatrixState* cur,
    int max_ext_weight,
    FitnessFunc_ExtStep fitness_func,
    void* context,
    ExtCandidatePool* pool)
{
    if (!cur || !fitness_func || !pool) return false;
    memset(pool, 0, sizeof(*pool));

    SearchContext* sctx = (SearchContext*)context;
    double dynamic_penalty = EDGE_PENALTY_FACTOR;
    int effort_level = 0;
    int step_idx = 0;
    if (sctx != NULL)
    {
        if (sctx->current_edge_penalty > 0.0) dynamic_penalty = sctx->current_edge_penalty;
        effort_level = sctx->de_effort_level;
        step_idx = sctx->step_index;
    }

    int init_pop_size = (effort_level > 0) ? DEFAULT_DEEP_POP : DEFAULT_QUICK_POP;
    int max_gens = (effort_level > 0) ? DEFAULT_DEEP_GENS : DEFAULT_QUICK_GENS;
    int stag_limit = (effort_level > 0) ? DEFAULT_DEEP_STAG : DEFAULT_QUICK_STAG;
    int max_evals = init_pop_size * max_gens;

    double dynamic_jde_reset = JDE_PARAM_RESET_PROB;
    if (step_idx > 14) dynamic_jde_reset = 0.30;
    else if (step_idx > 10) dynamic_jde_reset = 0.20;
    else if (step_idx > 6)  dynamic_jde_reset = 0.18;

    const int prefix = STEPWISE_OPTIMIZE_ONLY_FIRST48 ? stepwise_min_int(cur->cols, FIRST_OPT_COLS) : cur->cols;

    Individual_ExtStep* population = (Individual_ExtStep*)malloc((size_t)init_pop_size * sizeof(Individual_ExtStep));
    if (!population) return false;

    int current_population_size = init_pop_size;
    int archive_capacity = (int)(init_pop_size * ARCHIVE_SIZE_RATIO);
    Individual_ExtStep* archive = (Individual_ExtStep*)malloc((size_t)archive_capacity * sizeof(Individual_ExtStep));
    int archive_size = 0;

    double M_F[HISTORICAL_MEMORY_SIZE], M_CR[HISTORICAL_MEMORY_SIZE];
    for (int h = 0; h < HISTORICAL_MEMORY_SIZE; ++h)
    {
        M_F[h] = 0.5;
        M_CR[h] = 0.8;
    }
    int memory_idx = 0;
    int num_evaluations = 0, stagnation_counter = 0, plateau_counter = 0, recovery_mode_gens = 0;
    double last_best_fitness = DBL_MAX;
    long strategy_success_count[MUTATION_STRATEGY_COUNT] = { 0 };
    long strategy_total_count[MUTATION_STRATEGY_COUNT] = { 0 };

#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < current_population_size; ++i)
        initialize_individual_ext_step(&population[i], cur, max_ext_weight, sctx, omp_get_thread_num());

    for (int gen = 0; gen < max_gens && num_evaluations < max_evals; ++gen)
    {
        qsort(population, (size_t)current_population_size, sizeof(Individual_ExtStep), compare_individuals_ext);

        if (population[0].fitness < last_best_fitness - 1e-9)
        {
            last_best_fitness = population[0].fitness;
            stagnation_counter = 0;
        }
        else if (population[0].fitness != DBL_MAX) stagnation_counter++;

        if (stagnation_counter >= stag_limit)
        {
#pragma omp parallel for schedule(dynamic)
            for (int i = current_population_size / 2; i < current_population_size; ++i)
                initialize_individual_ext_step(&population[i], cur, max_ext_weight, sctx, omp_get_thread_num());
            for (int h = 0; h < HISTORICAL_MEMORY_SIZE; ++h)
            {
                M_F[h] = 0.5;
                M_CR[h] = 0.8;
            }
            stagnation_counter = 0;
        }

        if (recovery_mode_gens > 0)
        {
            recovery_mode_gens--;
            plateau_counter = 0;
        }
        else if (plateau_counter >= PLATEAU_K)
        {
            recovery_mode_gens = PLATEAU_RECOVERY_GENS;
            plateau_counter = 0;
        }

        Individual_ExtStep* next_pop = (Individual_ExtStep*)malloc((size_t)current_population_size * sizeof(Individual_ExtStep));

        double SF[MAX_POPULATION_SIZE], SCR[MAX_POPULATION_SIZE], dF[MAX_POPULATION_SIZE];
        int global_success_count = 0;

#pragma omp parallel for schedule(dynamic)
        for (int i = 0; i < current_population_size; ++i)
        {
            int tid = omp_get_thread_num();
            if (population[i].fitness == DBL_MAX)
            {
                FitnessResult res = fitness_func(cur, &population[i], context, tid);
                if (res.constructible)
                {
                    int w = count_mask_weight_prefix_u8(population[i].new_row_mask, prefix);
                    population[i].true_threshold = res.true_threshold_db;
                    population[i].fitness = res.true_threshold_db + ((w + 1.0) * dynamic_penalty);
                }
                else
                {
                    population[i].fitness = DBL_MAX;
                    population[i].true_threshold = DBL_MAX;
                }
#pragma omp atomic
                num_evaluations++;
            }

            int mem_r = (int)floor(uniform_rand(tid) * HISTORICAL_MEMORY_SIZE);
            double Fi = cauchy_rand(M_F[mem_r], 0.1, tid), CRi = gauss_rand(M_CR[mem_r], 0.1, tid);
            int while_limit = 0;
            while ((Fi <= F_MIN || Fi > 1.0) && while_limit++ < 50)
                Fi = cauchy_rand(M_F[mem_r], 0.1, tid);
            if (Fi <= F_MIN || Fi > 1.0) Fi = 0.5;
            if (CRi > 1.0) CRi = 1.0;
            if (CRi < 0.0) CRi = 0.0;

            if (uniform_rand(tid) < dynamic_jde_reset)
            {
                Fi = 0.1 + uniform_rand(tid) * 0.9;
                CRi = uniform_rand(tid);
            }
            if (recovery_mode_gens > 0)
            {
                Fi = 0.7 + 0.3 * uniform_rand(tid);
                CRi = 0.9 + 0.1 * uniform_rand(tid);
            }

            int p_num = stepwise_max_int(2, (int)floor(current_population_size * P_BEST_RATIO));
            int pbest_idx = (int)floor(uniform_rand(tid) * p_num);
            int mutation_strategy = 0, r1 = -1, r2_idx = -1, diff_remedy_attempts = 2;
            const Individual_ExtStep* r2_vec = NULL;

            while (1)
            {
                do
                {
                    r1 = (int)floor(uniform_rand(tid) * current_population_size);
                } while (r1 == i || r1 == pbest_idx);
                double p_archive = ((double)num_evaluations / max_evals) * ((archive_size > 0) ? ((double)archive_size / (current_population_size + archive_size)) : 0.0) + (1.0 - ((double)num_evaluations / max_evals)) * ARCHIVE_BIAS_START;
                if (recovery_mode_gens > 0) p_archive = fmin(0.9, p_archive * 1.5);

                if (uniform_rand(tid) < p_archive && archive_size > 0)
                {
                    r2_vec = &archive[(int)floor(uniform_rand(tid) * archive_size)];
                }
                else
                {
                    do
                    {
                        r2_idx = (int)floor(uniform_rand(tid) * current_population_size);
                    } while (r2_idx == i || r2_idx == pbest_idx || r2_idx == r1);
                    r2_vec = &population[r2_idx];
                }
                int diff_bits = 0;
                for (int j = 0; j < prefix; ++j)
                    if (population[r1].new_row_mask[j] != r2_vec->new_row_mask[j]) diff_bits++;
                if (diff_bits >= prefix * DIFF_MIN_RATIO || diff_remedy_attempts == 0)
                {
                    if (diff_remedy_attempts < 2) mutation_strategy = 1;
                    break;
                }
                diff_remedy_attempts--;
            }

            if (mutation_strategy != 1)
            {
                double strat_probs[MUTATION_STRATEGY_COUNT], total_rate = 0.0;
                for (int s = 0; s < MUTATION_STRATEGY_COUNT; ++s)
                {
                    strat_probs[s] = (strategy_total_count[s] > 0) ? ((double)strategy_success_count[s] / strategy_total_count[s]) + EPSILON_GREEDY : EPSILON_GREEDY;
                    total_rate += strat_probs[s];
                }
                double rand_p = uniform_rand(tid) * total_rate, cumulative = 0.0;
                for (int s = 0; s < MUTATION_STRATEGY_COUNT; ++s)
                {
                    cumulative += strat_probs[s];
                    if (rand_p <= cumulative) { mutation_strategy = s; break; }
                }
            }
#pragma omp atomic
            strategy_total_count[mutation_strategy]++;

            Individual_ExtStep trial;
            mutate_crossover_ext_step(&population[i], &population[0], &population[pbest_idx], &population[r1], r2_vec, &trial, Fi, CRi, prefix, mutation_strategy, tid);
            repair_individual_ext_step(&trial, cur, max_ext_weight, sctx, tid);

            FitnessResult trial_res = fitness_func(cur, &trial, context, tid);

            if (trial_res.constructible)
            {
                int w = count_mask_weight_prefix_u8(trial.new_row_mask, prefix);
                trial.true_threshold = trial_res.true_threshold_db;
                trial.fitness = trial_res.true_threshold_db + ((w + 1.0) * dynamic_penalty);
            }
            else
            {
                trial.fitness = DBL_MAX;
                trial.true_threshold = DBL_MAX;
            }

#pragma omp atomic
            num_evaluations++;

            if (trial.fitness <= population[i].fitness)
            {
                if (trial.fitness < population[i].fitness)
                {
#pragma omp atomic
                    strategy_success_count[mutation_strategy]++;
#pragma omp critical
                    {
                        if (!archive_contains_ext(archive, archive_size, &population[i]))
                        {
                            if (archive_size < archive_capacity) archive[archive_size++] = population[i];
                            else archive[(int)floor(uniform_rand(tid) * archive_capacity)] = population[i];
                        }
                    }
                }
                int idx;
#pragma omp atomic capture
                idx = global_success_count++;
                if (idx < MAX_POPULATION_SIZE)
                {
                    dF[idx] = fabs(population[i].fitness - trial.fitness);
                    SF[idx] = Fi;
                    SCR[idx] = CRi;
                }
                next_pop[i] = trial;
            }
            else next_pop[i] = population[i];
        }

        int success_count = (global_success_count > current_population_size) ? current_population_size : global_success_count;
        if (success_count == 0) plateau_counter++;
        else plateau_counter = 0;

        if (success_count > 0)
        {
            double sum_df = 0.0, MF_num = 0.0, MF_den = 0.0, MC_num = 0.0, MC_den = 0.0;
            int safe_count = stepwise_min_int(success_count, MAX_POPULATION_SIZE);
            for (int k = 0; k < safe_count; ++k) sum_df += dF[k];
            if (sum_df > 1e-9)
            {
                for (int k = 0; k < safe_count; ++k)
                {
                    double w = dF[k] / sum_df;
                    MF_num += w * SF[k] * SF[k];
                    MF_den += w * SF[k];
                    MC_num += w * SCR[k] * SCR[k];
                    MC_den += w * SCR[k];
                }
                if (MF_den > 1e-9) M_F[memory_idx] = MF_num / MF_den;
                if (MC_den > 1e-9) M_CR[memory_idx] = MC_num / MC_den;
                memory_idx = (memory_idx + 1) % HISTORICAL_MEMORY_SIZE;
            }
        }
        if (gen > 0 && gen % 30 == 0)
        {
            for (int s = 0; s < MUTATION_STRATEGY_COUNT; ++s)
            {
                strategy_success_count[s] /= 2;
                strategy_total_count[s] /= 2;
            }
        }
        memcpy(population, next_pop, (size_t)current_population_size * sizeof(Individual_ExtStep));
        free(next_pop);

        int next_size = (int)llround((double)init_pop_size - sqrt((double)num_evaluations / max_evals) * (init_pop_size - MIN_POPULATION_SIZE));
        if (next_size < MIN_POPULATION_SIZE) next_size = MIN_POPULATION_SIZE;
        if (next_size < current_population_size)
        {
            qsort(population, (size_t)current_population_size, sizeof(Individual_ExtStep), compare_individuals_ext);
            current_population_size = next_size;
            archive_capacity = (int)((double)current_population_size * ARCHIVE_SIZE_RATIO);
            if (archive_size > archive_capacity) archive_size = archive_capacity;
        }
    }

    qsort(population, (size_t)current_population_size, sizeof(Individual_ExtStep), compare_individuals_ext);
    for (int i = 0; i < current_population_size && pool->count < CACHE_TOP_K; ++i)
    {
        if (population[i].fitness == DBL_MAX) continue;
        bool is_dup = false;
        for (int k = 0; k < pool->count; ++k)
        {
            if (equal_masks_u8(pool->inds[k].new_row_mask, population[i].new_row_mask, FINAL_COLS) ||
                fabs(pool->inds[k].fitness - population[i].fitness) < 1e-4)
            {
                is_dup = true;
                break;
            }
        }
        if (!is_dup)
        {
            pool->inds[pool->count] = population[i];
            set_fitness_result(&pool->fits[pool->count], population[i].true_threshold, NAN, population[i].fitness, population[i].true_threshold, true);
            pool->count++;
        }
    }
    free(population);
    free(archive);
    return pool->count > 0;
}

#endif /* DE_OPTIMIZER_H */
