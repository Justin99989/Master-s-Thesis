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

#include "protograph_utils.h"
#include "rand_t_c.h" 

// =====================================================================================
// --- L-SHADE 參數配置 ---
// =====================================================================================

// 初始化族群大小：決定初始搜尋覆蓋範圍
#define INITIAL_POPULATION_SIZE 5000

// 最小族群大小：LPSR 縮減下限
#define MIN_POPULATION_SIZE 1

// 最大演化代數
#define MAX_GENERATIONS 5000

// Archive 容量比例
#define ARCHIVE_SIZE_RATIO 3

// 總評估次數上限
#define MAX_EVALUATIONS (MAX_GENERATIONS * INITIAL_POPULATION_SIZE)

// 成功歷史記憶長度
#define HISTORICAL_MEMORY_SIZE 8

// p-best 比例
#define P_BEST_RATIO 0.15

// 設計維度
#define DESIGNABLE_ROWS_A NEW_BG_MB // 4
#define DESIGNABLE_COLS_A NEW_BG_KB // 22

// 每欄最小權重：避免 degree-1 結點 (Double Edge 的值為 2，單獨一個就滿足此條件)
#define MIN_COL_WEIGHT_A 2

// --- 探索性增強參數 ---
#define JDE_PARAM_RESET_PROB 0.15      // F/CR 參數隨機重置概率
#define STAGNATION_LIMIT 15          // 適應度停滯多少代後觸發重置
#define PLATEAU_K 15                   // 種群活力停滯門檻
#define PLATEAU_RECOVERY_GENS 15        // 自救模式持續代數

#define MUTATION_STRATEGY_COUNT 3      // 變異策略數量
#define EPSILON_GREEDY 0.05            // 自適應策略選擇中的最小探索概率

#define DIFF_MIN_RATIO 0.05            // 差分退化門檻
#define F_MIN 0.05                     // F值下限

#define ARCHIVE_BIAS_START 0.4         // 初期 Archive 偏置概率

// =====================================================================================
// --- 數據結構與外部接口 ---
// =====================================================================================

typedef struct
{
    // matrix 存儲 0, 1, 或 2 (僅 Col 0 允許為 2)
    uint8_t matrix[DESIGNABLE_ROWS_A][DESIGNABLE_COLS_A];
    double fitness;
} Individual_A;

typedef struct
{
    double threshold_ebn0_db;
    bool constructible;
} FitnessResult;

typedef FitnessResult (*FitnessFunc_A_Matrix)(const uint8_t (*)[DESIGNABLE_COLS_A], int, void *, int);

// =====================================================================================
// --- 內部輔助函式 ---
// =====================================================================================

static int compare_individuals_A(const void *a, const void *b)
{
    const Individual_A *indA = (const Individual_A *)a;
    const Individual_A *indB = (const Individual_A *)b;
    if (indA->fitness < indB->fitness)
        return -1;
    if (indA->fitness > indB->fitness)
        return 1;
    return 0;
}

static inline bool equal_individual_matrices_A(const Individual_A *a, const Individual_A *b)
{
    return memcmp(a->matrix, b->matrix, sizeof(uint8_t) * DESIGNABLE_ROWS_A * DESIGNABLE_COLS_A) == 0;
}

static inline bool archive_contains_A(const Individual_A *archive, int archive_size, const Individual_A *cand)
{
    for (int i = 0; i < archive_size; ++i)
    {
        if (equal_individual_matrices_A(&archive[i], cand))
            return true;
    }
    return false;
}

// MODIFIED: 初始化個體，Col 0 允許生成 0, 1, 2
static inline void initialize_individual_A(Individual_A *p, int thread_id)
{
    memset(p->matrix, 0, sizeof(p->matrix));

    for (int j = 0; j < DESIGNABLE_COLS_A; ++j)
    {
        int current_weight = 0;
        int max_val_for_col = (j == 0) ? 2 : 1; // Col 0 max 2, others max 1

        // 隨機填充直到滿足最小權重
        while (current_weight < MIN_COL_WEIGHT_A)
        {
            int r = (int)floor(uniform_rand(thread_id) * DESIGNABLE_ROWS_A);
            
            // 如果該位置還可以增加數值
            if (p->matrix[r][j] < max_val_for_col)
            {
                // 隨機決定增加 1 還是直接設為 2 (僅對 Col 0 有效)
                int increment = 1;
                if (max_val_for_col == 2 && p->matrix[r][j] == 0) {
                     // 50% 機率直接變成 2 (雙邊)，50% 變成 1
                     if (uniform_rand(thread_id) < 0.5) increment = 2;
                }

                p->matrix[r][j] += increment;
                if (p->matrix[r][j] > max_val_for_col) p->matrix[r][j] = max_val_for_col; // Clamp

                // 重新計算權重
                current_weight = 0;
                for(int k=0; k<DESIGNABLE_ROWS_A; ++k) current_weight += p->matrix[k][j];
            }
        }
    }
    p->fitness = DBL_MAX;
}

// MODIFIED: 修復函數，支持 Col 0 的權重計算 (2算2分)
static inline void repair_matrix_A_col_weight(Individual_A *p, int thread_id)
{
    for (int j = 0; j < DESIGNABLE_COLS_A; ++j)
    {
        int current_weight = 0;
        for (int i = 0; i < DESIGNABLE_ROWS_A; ++i)
        {
            current_weight += p->matrix[i][j]; // 0, 1, or 2
        }

        int max_val_for_col = (j == 0) ? 2 : 1;

        while (current_weight < MIN_COL_WEIGHT_A)
        {
            // 找出所有可以"升級"的位置 (未達 max_val)
            int candidate_rows[DESIGNABLE_ROWS_A];
            int candidate_count = 0;
            for (int i = 0; i < DESIGNABLE_ROWS_A; ++i)
            {
                if (p->matrix[i][j] < max_val_for_col)
                {
                    candidate_rows[candidate_count++] = i;
                }
            }

            if (candidate_count > 0)
            {
                int rand_idx = candidate_rows[(int)floor(uniform_rand(thread_id) * candidate_count)];
                p->matrix[rand_idx][j]++; // 增加 1 (可能 0->1 或 1->2)
                current_weight++;
            }
            else
            {
                // 理論上不應發生，除非 DESIGNABLE_ROWS_A * max_val < MIN_COL_WEIGHT
                break;
            }
        }
    }
}

// =====================================================================================
// --- L-SHADE 主程序 (直接矩陣優化版本) ---
// =====================================================================================
static inline void run_de_optimizer_A_matrix(uint8_t (*best_matrix_out)[DESIGNABLE_COLS_A],
                                             FitnessFunc_A_Matrix fitness_func, void *context)
{
    printf("\n=== [DE_OPTIMIZER] L-SHADE for A-Block (4x22) - Direct Matrix Optimization (Double-Edge Capable) ===\n");
    printf("Pop:%d->%d, MaxGen:%d, MinColWeight:%d\n",
           INITIAL_POPULATION_SIZE, MIN_POPULATION_SIZE, MAX_GENERATIONS, MIN_COL_WEIGHT_A);

    Individual_A *population = (Individual_A *)malloc((size_t)INITIAL_POPULATION_SIZE * sizeof(Individual_A));
    int current_population_size = INITIAL_POPULATION_SIZE;

    int archive_capacity = (int)(INITIAL_POPULATION_SIZE * ARCHIVE_SIZE_RATIO);
    Individual_A *archive = (Individual_A *)malloc((size_t)archive_capacity * sizeof(Individual_A));
    int archive_size = 0;

    double M_F[HISTORICAL_MEMORY_SIZE], M_CR[HISTORICAL_MEMORY_SIZE];
    for (int h = 0; h < HISTORICAL_MEMORY_SIZE; ++h)
    {
        M_F[h] = 0.5;
        M_CR[h] = 0.8;
    }
    int memory_idx = 0;

    char log_filename[FILENAME_BUFFER_SIZE];
    snprintf(log_filename, sizeof(log_filename), "de_log_A_block_direct_matrix_double_edge.txt");
    FILE *logf = fopen(log_filename, "w");
    if (logf)
    {
        fprintf(logf, "#Gen,Pop,Evals,BestFitness,AvgFitness,mu_F,mu_CR\n");
        fflush(logf);
    }

    // 初始化族群
    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < current_population_size; ++i)
    {
        int tid = omp_get_thread_num();
        initialize_individual_A(&population[i], tid);
    }

    int num_evaluations = 0;
    const int matrix_dims = DESIGNABLE_ROWS_A * DESIGNABLE_COLS_A;
    int stagnation_counter = 0;
    double last_best_fitness = DBL_MAX;
    int plateau_counter = 0;
    int recovery_mode_gens = 0;

    long strategy_success_count[MUTATION_STRATEGY_COUNT] = {0};
    long strategy_total_count[MUTATION_STRATEGY_COUNT] = {0};

    // === 主演化迴圈 ===
    for (int gen = 0; gen < MAX_GENERATIONS && num_evaluations < MAX_EVALUATIONS; ++gen)
    {
        qsort(population, (size_t)current_population_size, sizeof(Individual_A), compare_individuals_A);
        printf("\n--- [DE_OPTIMIZER] Gen %d (Pop:%d, Arch:%d, Stag:%d, Plat:%d) ---\n", gen + 1, current_population_size, archive_size, stagnation_counter, plateau_counter);

        // 停滯檢測與重置
        if (population[0].fitness < last_best_fitness - 1e-9)
        {
            last_best_fitness = population[0].fitness;
            stagnation_counter = 0;
        }
        else
        {
            if (population[0].fitness != DBL_MAX)
                stagnation_counter++;
        }

        if (stagnation_counter >= STAGNATION_LIMIT)
        {
            printf("  [DE] Stagnation detected! Resetting memory and perturbing population.\n");
            for (int h = 0; h < HISTORICAL_MEMORY_SIZE; ++h)
            {
                M_F[h] = 0.5;
                M_CR[h] = 0.8;
            }
            #pragma omp parallel for schedule(dynamic)
            for (int i = current_population_size / 2; i < current_population_size; ++i)
            {
                int tid = omp_get_thread_num();
                initialize_individual_A(&population[i], tid);
            }
            stagnation_counter = 0;
        }

        if (recovery_mode_gens > 0)
        {
            recovery_mode_gens--;
            plateau_counter = 0;
            printf("  [DE] In Plateau Recovery Mode (%d gens left).\n", recovery_mode_gens);
        }
        else if (plateau_counter >= PLATEAU_K)
        {
            printf("  [DE] Plateau detected! Activating recovery mode.\n");
            recovery_mode_gens = PLATEAU_RECOVERY_GENS;
            plateau_counter = 0;
        }

        Individual_A *next_pop = (Individual_A *)malloc((size_t)current_population_size * sizeof(Individual_A));
        if (!next_pop) break;

        double SF[INITIAL_POPULATION_SIZE], SCR[INITIAL_POPULATION_SIZE], dF[INITIAL_POPULATION_SIZE];
        int global_success_count = 0;

        // === OPENMP PARALLEL FOR ===
        #pragma omp parallel for schedule(dynamic)
        for (int i = 0; i < current_population_size; ++i)
        {
            int tid = omp_get_thread_num();

            // 1. 評估 (延遲評估)
            if (population[i].fitness == DBL_MAX)
            {
                FitnessResult res = fitness_func(population[i].matrix, gen, context, tid);
                population[i].fitness = res.constructible ? res.threshold_ebn0_db : DBL_MAX;
                #pragma omp atomic
                num_evaluations++;
            }

            // 2. 參數生成
            int r_mem = (int)floor(uniform_rand(tid) * HISTORICAL_MEMORY_SIZE);
            double mu_CR = M_CR[r_mem], mu_F = M_F[r_mem];

            double F_std_dev = (recovery_mode_gens > 0) ? 0.3 : 0.1;
            double CR_std_dev = (recovery_mode_gens > 0) ? 0.3 : 0.1;
            double cr_lower_bound = (recovery_mode_gens > 0) ? 0.1 : 0.0;

            double CRi = (uniform_rand(tid) < JDE_PARAM_RESET_PROB) ? uniform_rand(tid) : gauss_rand(mu_CR, CR_std_dev, tid);
            CRi = fmax(CRi, cr_lower_bound);
            CRi = (CRi < 0.0) ? 0.0 : (CRi > 1.0) ? 1.0 : CRi;

            double Fi;
            do
            {
                Fi = (uniform_rand(tid) < JDE_PARAM_RESET_PROB) ? uniform_rand(tid) * 0.9 + 0.1 : cauchy_rand(mu_F, F_std_dev, tid);
            } while (Fi <= 0.0);
            if (Fi > 1.0) Fi = 1.0;
            Fi = fmax(Fi, F_MIN);

            // 3. 策略選擇
            int pbest_count = (int)fmax(2.0, floor((double)current_population_size * P_BEST_RATIO));
            int pbest_idx = (int)floor(uniform_rand(tid) * pbest_count);
            int r1, r2_idx;
            Individual_A *r2_vec;
            int diff_remedy_attempts = 2;
            int mutation_strategy = 0;

            while (diff_remedy_attempts >= 0)
            {
                do { r1 = (int)floor(uniform_rand(tid) * current_population_size); } while (r1 == i || r1 == pbest_idx);
                
                double progress = (double)num_evaluations / (double)MAX_EVALUATIONS;
                double p_archive_base = (archive_size > 0) ? ((double)archive_size / (current_population_size + archive_size)) : 0.0;
                double p_archive = progress * p_archive_base + (1.0 - progress) * ARCHIVE_BIAS_START;
                if (recovery_mode_gens > 0) p_archive = fmin(0.9, p_archive * 1.5);
                
                if (uniform_rand(tid) < p_archive && archive_size > 0) {
                    r2_idx = (int)floor(uniform_rand(tid) * archive_size);
                    r2_vec = &archive[r2_idx];
                } else {
                    do { r2_idx = (int)floor(uniform_rand(tid) * current_population_size); } while (r2_idx == i || r2_idx == pbest_idx || r2_idx == r1);
                    r2_vec = &population[r2_idx];
                }
                
                // 差異檢查
                uint8_t *p_r1_d = (uint8_t *)population[r1].matrix;
                uint8_t *p_r2_d = (uint8_t *)r2_vec->matrix;
                int diff_bits = 0;
                for (int j = 0; j < matrix_dims; ++j) if (p_r1_d[j] != p_r2_d[j]) diff_bits++;

                if (diff_bits >= matrix_dims * DIFF_MIN_RATIO || diff_remedy_attempts == 0) {
                    if (diff_remedy_attempts < 2) mutation_strategy = 1;
                    break;
                }
                diff_remedy_attempts--;
            }

            uint8_t *p_target = (uint8_t *)population[i].matrix;
            uint8_t *p_best = (uint8_t *)population[0].matrix;
            uint8_t *p_pbest = (uint8_t *)population[pbest_idx].matrix;
            uint8_t *p_r1 = (uint8_t *)population[r1].matrix;
            uint8_t *p_r2 = (uint8_t *)r2_vec->matrix;

            Individual_A trial;
            uint8_t *p_trial = (uint8_t *)trial.matrix;
            int jrand = (int)floor(uniform_rand(tid) * matrix_dims);

            if (mutation_strategy != 1)
            {
                double strat_probs[MUTATION_STRATEGY_COUNT];
                double total_rate = 0;
                for (int s = 0; s < MUTATION_STRATEGY_COUNT; ++s)
                {
                    strat_probs[s] = (strategy_total_count[s] > 0) ? ((double)strategy_success_count[s] / strategy_total_count[s]) : 0.0;
                    strat_probs[s] += EPSILON_GREEDY;
                    total_rate += strat_probs[s];
                }
                double rand_p = uniform_rand(tid) * total_rate;
                double cumulative_p = 0;
                for (int s = 0; s < MUTATION_STRATEGY_COUNT; ++s)
                {
                    cumulative_p += strat_probs[s];
                    if (rand_p <= cumulative_p) { mutation_strategy = s; break; }
                }
            }
            #pragma omp atomic
            strategy_total_count[mutation_strategy]++;

            // Step 3. Mutation & Discretization (MODIFIED)
            for (int j = 0; j < matrix_dims; ++j)
            {
                if (uniform_rand(tid) < CRi || j == jrand)
                {
                    double vj;
                    switch (mutation_strategy)
                    {
                    case 0: vj = (double)p_target[j] + Fi * ((double)p_pbest[j] - (double)p_target[j]) + Fi * ((double)p_r1[j] - (double)p_r2[j]); break;
                    case 1: {
                        int r3;
                        bool r2_is_from_pop = (r2_vec >= population && r2_vec < population + current_population_size);
                        int r2_pop_idx = r2_is_from_pop ? (int)(r2_vec - population) : -1;
                        do { r3 = (int)floor(uniform_rand(tid) * current_population_size); } while (r3 == i || r3 == r1 || r3 == r2_pop_idx);
                        uint8_t *p_r3 = (uint8_t *)population[r3].matrix;
                        vj = (double)p_r3[j] + Fi * ((double)p_r1[j] - (double)p_r2[j]);
                        break;
                    }
                    case 2: vj = (double)p_best[j] + Fi * ((double)p_r1[j] - (double)p_r2[j]); break;
                    }

                    // MODIFIED: 針對 Col 0 (j % DESIGNABLE_COLS_A == 0) 使用 3-value mapping
                    int col_idx = j % DESIGNABLE_COLS_A;
                    
                    // Sigmoid 轉換：將 (-inf, inf) 映射到 (0, 1)
                    double prob = 1.0 / (1.0 + exp(-(vj - 0.5)));

                    if (col_idx == 0) {
                        // 縮放 Sigmoid：映射到 (0, 2)
                        double scaled_val = 2.0 * prob;
                        
                        // 隨機捨入 (Probabilistic Rounding)
                        int base = (int)scaled_val; // 0 or 1
                        if (base >= 2) p_trial[j] = 2;
                        else {
                            double frac = scaled_val - base;
                            p_trial[j] = base + ((uniform_rand(tid) < frac) ? 1 : 0);
                        }
                    } else {
                        // 標準二值化：映射到 {0, 1}
                        p_trial[j] = (uniform_rand(tid) < prob) ? 1 : 0;
                    }
                }
                else
                {
                    p_trial[j] = p_target[j];
                }
            }

            repair_matrix_A_col_weight(&trial, tid);
            FitnessResult trial_res = fitness_func(trial.matrix, gen, context, tid);
            trial.fitness = trial_res.constructible ? trial_res.threshold_ebn0_db : DBL_MAX;
            #pragma omp atomic
            num_evaluations++;

            if (trial.fitness <= population[i].fitness)
            {
                double old_fitness = population[i].fitness;
                if (trial.fitness < old_fitness)
                {
                    #pragma omp atomic
                    strategy_success_count[mutation_strategy]++;
                    #pragma omp critical
                    {
                        if (!archive_contains_A(archive, archive_size, &population[i]))
                        {
                            if (archive_size < archive_capacity) archive[archive_size++] = population[i];
                            else archive[(int)floor(uniform_rand(tid) * archive_capacity)] = population[i];
                        }
                    }
                }
                
                int idx;
                #pragma omp atomic capture
                idx = global_success_count++;

                if (idx < INITIAL_POPULATION_SIZE)
                {
                    dF[idx] = fabs(old_fitness - trial.fitness);
                    SF[idx] = Fi;
                    SCR[idx] = CRi;
                }
                next_pop[i] = trial;
            }
            else
            {
                next_pop[i] = population[i];
            }
        } // End parallel for

        // 更新與縮減 (Serial part)
        int success_count = (global_success_count > INITIAL_POPULATION_SIZE) ? INITIAL_POPULATION_SIZE : global_success_count;
        
        if (success_count == 0) plateau_counter++;
        else plateau_counter = 0;

        if (success_count > 0)
        {
            double sum_df = 0.0;
            for (int k = 0; k < success_count; ++k) sum_df += dF[k];
            if (sum_df > 1e-9)
            {
                double MF_num = 0.0, MF_den = 0.0, MC_num = 0.0, MC_den = 0.0;
                for (int k = 0; k < success_count; ++k)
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

        memcpy(population, next_pop, (size_t)current_population_size * sizeof(Individual_A));
        free(next_pop);

        double best_f = DBL_MAX, sum_f = 0.0;
        int best_idx = -1, valid_count = 0;
        for (int i = 0; i < current_population_size; ++i)
        {
            if (population[i].fitness < best_f)
            {
                best_f = population[i].fitness;
                best_idx = i;
            }
            if (population[i].fitness != DBL_MAX)
            {
                sum_f += population[i].fitness;
                valid_count++;
            }
        }
        double avg_f = (valid_count > 0) ? (sum_f / valid_count) : DBL_MAX;
        printf("--- Gen %d End. Best Fitness: %.4f, Avg Fitness: %.4f ---\n", gen + 1, best_f, avg_f);

        if (logf && best_idx != -1)
        {
            int last_mem_idx = (memory_idx - 1 + HISTORICAL_MEMORY_SIZE) % HISTORICAL_MEMORY_SIZE;
            fprintf(logf, "%d,%d,%d,%.6f,%.6f,%.4f,%.4f\n", gen + 1, current_population_size, num_evaluations, best_f, avg_f, M_F[last_mem_idx], M_CR[last_mem_idx]);
            fflush(logf);
        }

        double progress = sqrt((double)num_evaluations / (double)MAX_EVALUATIONS);
        int next_size = (int)llround((double)INITIAL_POPULATION_SIZE - progress * (double)(INITIAL_POPULATION_SIZE - MIN_POPULATION_SIZE));
        if (next_size < MIN_POPULATION_SIZE)
            next_size = MIN_POPULATION_SIZE;

        if (next_size < current_population_size)
        {
            qsort(population, (size_t)current_population_size, sizeof(Individual_A), compare_individuals_A);
            current_population_size = next_size;
            archive_capacity = (int)((double)current_population_size * ARCHIVE_SIZE_RATIO);
            if (archive_size > archive_capacity)
                archive_size = archive_capacity;
        }
    }

    double best = DBL_MAX;
    int best_idx = -1;
    for (int i = 0; i < current_population_size; ++i)
    {
        if (population[i].fitness < best)
        {
            best = population[i].fitness;
            best_idx = i;
        }
    }

    if (best_idx != -1)
    {
        memcpy(best_matrix_out, population[best_idx].matrix, sizeof(uint8_t) * DESIGNABLE_ROWS_A * DESIGNABLE_COLS_A);
    }
    else
    {
        memset(best_matrix_out, 0, sizeof(uint8_t) * DESIGNABLE_ROWS_A * DESIGNABLE_COLS_A);
    }

    if (logf)
        fclose(logf);
    free(population);
    free(archive);
}

#endif // DE_OPTIMIZER_H