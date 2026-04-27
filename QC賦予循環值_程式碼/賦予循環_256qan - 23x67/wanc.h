#ifndef WANC_H
#define WANC_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include <stdint.h>
#include <float.h>
#include <time.h>

#include "algebra_utils.h"

/*
 * 本檔案負責：
 *   1) 拓樸環搜尋：利用優化 DFS 在各個 0/1 子矩陣上列舉 simple base cycles。
 *   2) 記憶體瘦身：避免 20 個子矩陣的環路紀錄撐爆記憶體 (OOM)。
 *   3) 時空溯源閉合檢查：透過 src_map 將子矩陣的邊映射回母矩陣，判斷是否閉合。
 *   4) 時空溯源戰犯統計：統計母矩陣中每條邊參與短環的次數，供精修使用。
 */

#define MAX_CYCLE_LEN_TO_CHECK 8 /* 最大檢查的環路長度 (必須為偶數) */

/* ============================================================================
 *  基圖 (BG) 上 simple base cycle 的資料結構
 * ==========================================================================*/

typedef struct
{
    int length;
    int half_len;
    int rows[MAX_CYCLE_LEN_TO_CHECK / 2]; /* 子矩陣中的 row index */
    int cols[MAX_CYCLE_LEN_TO_CHECK / 2]; /* 子矩陣中的 col index */
} BaseCyclePattern;

typedef struct
{
    BaseCyclePattern *data;
    int count;
    int capacity;
} BaseCycleSet;

static inline void init_base_cycle_set(BaseCycleSet *set) {
    if (!set) return;
    set->data = NULL;
    set->count = 0;
    set->capacity = 0;
}

static inline void free_base_cycle_set(BaseCycleSet *set) {
    if (!set) return;
    free(set->data);
    set->data = NULL;
    set->count = 0;
    set->capacity = 0;
}

static inline void add_cycle_direct(BaseCycleSet *set, const int *rows, const int *cols, int half_len) {
    if (!set || !rows || !cols) return;
    
    // 動態翻倍擴充容量
    if (set->count >= set->capacity) {
        int new_cap = (set->capacity == 0) ? 1024 : (set->capacity * 2);
        BaseCyclePattern *new_data = (BaseCyclePattern *)realloc(set->data, (size_t)new_cap * sizeof(BaseCyclePattern));
        if (!new_data) {
            fprintf(stderr, "[WANC] Failed to realloc BaseCycleSet.\n");
            return;
        }
        set->data = new_data;
        set->capacity = new_cap;
    }
    
    BaseCyclePattern *c = &set->data[set->count++];
    c->half_len = half_len;
    c->length = 2 * half_len;
    memcpy(c->rows, rows, (size_t)half_len * sizeof(int));
    memcpy(c->cols, cols, (size_t)half_len * sizeof(int));
}

/* ============================================================================
 *  Optimized DFS for Cycle Enumeration (適用於任意 0/1 子矩陣)
 * ==========================================================================*/

typedef struct {
    const AdjacencyGraph *ag;
    BaseCycleSet *cycles;
    int start_row;
    int max_depth;
    bool *visited_rows;
    bool *visited_cols;
    int path_rows[MAX_CYCLE_LEN_TO_CHECK / 2];
    int path_cols[MAX_CYCLE_LEN_TO_CHECK / 2];
} DfsContext;

static void dfs_cycle_search(DfsContext *ctx, int curr_row, int depth)
{
    int limit_depth = ctx->max_depth; 
    const AdjacencyGraph *ag = ctx->ag;
    int degree = ag->row_degrees[curr_row];
    int *neighbors = ag->row_adj[curr_row];

    for (int k = 0; k < degree; ++k)
    {
        int col = neighbors[k];
        
        // 避免走回頭路
        if (ctx->visited_cols[col]) continue;

        ctx->visited_cols[col] = true;
        ctx->path_cols[depth] = col;

        int col_deg = ag->col_degrees[col];
        int *col_neighbors = ag->col_adj[col];

        for (int m = 0; m < col_deg; ++m)
        {
            int next_row = col_neighbors[m];

            // 1. 避免原地折返
            if (next_row == curr_row) continue;

            // 2. 檢查是否形成環 (回到起點)
            if (next_row == ctx->start_row)
            {
                int current_half_len = depth + 1;
                if (current_half_len >= 2) {
                    /* Direction Constraint: 限制第一條邊的 Col 必須小於最後一條邊的 Col，避免順逆時針重複記錄 */
                    if (ctx->path_cols[0] < col) {
                        add_cycle_direct(ctx->cycles, ctx->path_rows, ctx->path_cols, current_half_len);
                    }
                }
            }
            // 3. 繼續往下鑽 (Ordering Constraint: 只能往 Index 更大的 Row 走，避免不同起點重複找)
            else if (next_row > ctx->start_row)
            {
                if (depth + 1 < limit_depth) {
                    if (!ctx->visited_rows[next_row]) {
                        ctx->visited_rows[next_row] = true;
                        ctx->path_rows[depth + 1] = next_row;
                        
                        dfs_cycle_search(ctx, next_row, depth + 1);
                        
                        ctx->visited_rows[next_row] = false; // Backtrack
                    }
                }
            }
        }
        ctx->visited_cols[col] = false; // Backtrack
    }
}

/* 列舉單一 0/1 子矩陣上的所有 simple base cycles，並在最後進行記憶體瘦身 */
static void enumerate_base_cycles(const uint8_t *const *B, int m, int n, int max_cycle_len, BaseCycleSet *cycles)
{
    if (!B || !cycles || m <= 0 || n <= 0 || max_cycle_len < 4) return;
    if (max_cycle_len > MAX_CYCLE_LEN_TO_CHECK) max_cycle_len = MAX_CYCLE_LEN_TO_CHECK;
    
    AdjacencyGraph *ag = build_adjacency_graph(B, m, n);
    if (!ag) return;

    bool *visited_rows = (bool *)calloc((size_t)m, sizeof(bool));
    bool *visited_cols = (bool *)calloc((size_t)n, sizeof(bool));
    
    int max_half = max_cycle_len / 2;
    DfsContext ctx = {ag, cycles, 0, max_half, visited_rows, visited_cols, {0}, {0}};

    clock_t t_start = clock();

    for (int i = 0; i < m; ++i) {
        if (ag->row_degrees[i] == 0) continue;
        ctx.start_row = i;
        visited_rows[i] = true;
        ctx.path_rows[0] = i;
        
        dfs_cycle_search(&ctx, i, 0);
        
        visited_rows[i] = false;
    }

    clock_t t_end = clock();
    double elapsed = (double)(t_end - t_start) / CLOCKS_PER_SEC;

    /* ★★★[記憶體瘦身 Shrink-to-fit] ★★★
     * 因為 realloc 是翻倍給空間的，找完環之後通常會多出很多沒用到的空白記憶體。
     * 20 個子矩陣累積下來很容易讓 32-bit 程式爆掉 2GB 限制。
     * 這裡我們把多餘的記憶體退還給系統。
     */
    if (cycles->count > 0 && cycles->count < cycles->capacity) {
        BaseCyclePattern *shrinked = (BaseCyclePattern *)realloc(cycles->data, (size_t)cycles->count * sizeof(BaseCyclePattern));
        if (shrinked) {
            cycles->data = shrinked;
            cycles->capacity = cycles->count;
        }
    }

    // 資源清理
    free(visited_rows);
    free(visited_cols);
    free_adjacency_graph(ag);
}

/* ============================================================================
 *  [NEW] 溯源評分引擎 (Mapped WANC Evaluation)
 * ==========================================================================*/

/* 
 * 溯源閉合檢查：透過 src_map 將子矩陣的邊映射回母矩陣 P_mother 
 */
static inline bool base_cycle_is_exponent_closed_mapped(
    const int *const *P_mother, const int *const *src_map_sub,
    const BaseCyclePattern *cycle, int Z)
{
    if (!P_mother || !src_map_sub || !cycle || Z <= 0) return false;
    int k = cycle->half_len;
    long long sum = 0; 
    
    for (int t = 0; t < k; ++t)
    {
        int r_curr_sub = cycle->rows[t];
        int r_next_sub = cycle->rows[(t + 1) % k];
        int c_edge     = cycle->cols[t];
        
        // 透過 src_map 找到這條邊在母矩陣中真實的 Row Index
        int true_r_curr = src_map_sub[r_curr_sub][c_edge];
        int true_r_next = src_map_sub[r_next_sub][c_edge];
        
        // 如果追溯不到 (代表這條邊在母矩陣是無效的或尚未填值)
        if (true_r_curr < 0 || true_r_next < 0) return false;

        // 讀取母矩陣統一的循環值
        int e_curr = P_mother[true_r_curr][c_edge];
        int e_next = P_mother[true_r_next][c_edge];
        
        // 若有任何一邊尚未填入有效值 (-1)，則不視為閉合環
        if (e_curr < 0 || e_next < 0) return false; 
        
        sum += (long long)e_curr - (long long)e_next;
    }
    
    return (sum % Z) == 0;
}

/* 
 * 溯源 WANC 計算：計算單一子矩陣在 P_mother 影響下的 WANC 分數 
 */
static inline double calculate_wanc_mapped(
    const int *const *P_mother, const int *const *src_map_sub,
    const BaseCycleSet *cycles, const int *Z_set, int num_Z,
    const double *w_c, int num_w_c, const double *w_z,
    int max_len_limit)
{
    if (!P_mother || !src_map_sub || !cycles || !Z_set || num_Z <= 0) return -1.0;
    double total_wanc = 0.0;
    
    for (int zi = 0; zi < num_Z; ++zi) {
        int Z = Z_set[zi];
        if (Z <= 0) continue;
        double current_z_score = 0.0;
        
        for (int idx = 0; idx < cycles->count; ++idx) {
            const BaseCyclePattern *c = &cycles->data[idx];
            if (c->length > max_len_limit) continue;

            int type_idx = c->half_len - 2; 
            if (type_idx >= 0 && type_idx < num_w_c) {
                // 呼叫溯源閉合檢查
                if (base_cycle_is_exponent_closed_mapped(P_mother, src_map_sub, c, Z)) {
                    current_z_score += w_c[type_idx];
                }
            }
        }
        total_wanc += w_z[zi] * current_z_score;
    }
    return total_wanc;
}

/* ============================================================================
 *  [NEW] 溯源戰犯統計 (Mapped Edge Counting)
 *  用於 Fine-Tuning 階段鎖定 "戰犯"
 * ==========================================================================*/

/* 
 * 統計子矩陣的短環，並將罪惡值累加到母矩陣 edge_counts_mother 對應的真實位置
 */
static inline void count_short_cycle_participation_mapped(
    const int *const *P_mother, const int *const *src_map_sub,
    const BaseCycleSet *cycles, const int *Z_set, int num_Z,
    int **edge_counts_mother)
{
    if (!P_mother || !src_map_sub || !cycles || !Z_set || !edge_counts_mother) return;

    for (int zi = 0; zi < num_Z; ++zi)
    {
        int Z = Z_set[zi];
        if (Z <= 0) continue;
        
        for (int idx = 0; idx < cycles->count; ++idx)
        {
            const BaseCyclePattern *c = &cycles->data[idx];
            if (c->length > 6) continue; // 為了效率，只抓 L4 和 L6 當戰犯

            // 若在母矩陣影響下形成短環
            if (base_cycle_is_exponent_closed_mapped(P_mother, src_map_sub, c, Z))
            {
                int k = c->half_len;
                for (int t = 0; t < k; ++t)
                {
                    int r_curr_sub = c->rows[t];
                    int r_next_sub = c->rows[(t + 1) % k];
                    int c_edge     = c->cols[t];
                    
                    // 找出兩端的母矩陣真實 Row
                    int true_r_curr = src_map_sub[r_curr_sub][c_edge];
                    int true_r_next = src_map_sub[r_next_sub][c_edge];
                    
                    // 累加到母矩陣計分板
                    if (true_r_curr >= 0) edge_counts_mother[true_r_curr][c_edge]++;
                    if (true_r_next >= 0) edge_counts_mother[true_r_next][c_edge]++;
                }
            }
        }
    }
}

/* ============================================================================
 *  [NEW] 溯源 Cycle Spectrum (Mapped Spectrum Dump)
 * ==========================================================================*/

static inline void dump_cycle_spectrum_mapped(
    const int *const *P_mother, const int *const *src_map_sub,
    const BaseCycleSet *cycles, const int *Z_set, int num_Z, int max_cycle_len,
    const char *submatrix_name)
{
    if (!P_mother || !src_map_sub || !cycles || num_Z <= 0) return;
    
    printf("\n=== Cycle Spectrum Analysis (%s) ===\n", submatrix_name);
    printf("[Spectrum] Unique base cycles in this topology: %d\n", cycles->count);

    int num_types = max_cycle_len / 2 - 1;

    for (int zi = 0; zi < num_Z; ++zi) {
        int Z = Z_set[zi];
        long *N_cycle = (long *)calloc((size_t)num_types, sizeof(long));

        for (int idx = 0; idx < cycles->count; ++idx) {
            const BaseCyclePattern *c = &cycles->data[idx];
            int j = c->half_len - 2;
            if (j >= 0 && j < num_types) {
                if (base_cycle_is_exponent_closed_mapped(P_mother, src_map_sub, c, Z)) {
                    N_cycle[j]++;
                }
            }
        }

        int girth = 0;
        for (int j = 0; j < num_types; ++j) {
            if (N_cycle[j] > 0) {
                girth = 2 * (j + 2);
                break;
            }
        }

        if (girth == 0) printf("Z = %-3d | Girth > %-2d | ", Z, max_cycle_len);
        else            printf("Z = %-3d | Girth = %-2d | ", Z, girth);

        for (int j = 0; j < num_types; ++j) {
            printf("L=%-2d: %-5ld ", 2 * (j + 2), N_cycle[j]);
        }
        printf("\n");
        free(N_cycle);
    }
    printf("===========================================\n");
}

#endif /* WANC_H */