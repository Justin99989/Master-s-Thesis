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
 *   1) 利用優化的 DFS (Ordering Constraint) 在 BG 上列舉所有 simple base cycles。
 *      - 速度優化：使用 Adjacency List 取代矩陣掃描。
 *      - 準確性優化：利用 Start Node Constraint 與 Direction Constraint 確保不重不漏。
 *   2) 依據論文的 exponent 閉合條件判斷 QC cycle。
 *   3) 計算 WANC 指標與 Cycle Spectrum。
 *   4) (新增) 統計邊的短環參與度，用於 Fine-Tuning。
 */

#define MAX_CYCLE_LEN_TO_CHECK 8 /* 最大檢查的環路長度 (必須為偶數) */

/* ============================================================================
 *  基圖 (BG) 上 simple base cycle 的資料結構
 * ==========================================================================*/

/* 儲存一個 base cycle 的 row/col 序列（半長度 k=L/2） */
typedef struct
{
    int length;                           /* cycle 總長度 L */
    int half_len;                         /* k = L/2 */
    int rows[MAX_CYCLE_LEN_TO_CHECK / 2]; /* cycle 中依序出現的 row index */
    int cols[MAX_CYCLE_LEN_TO_CHECK / 2]; /* cycle 中依序出現的 col index */
} BaseCyclePattern;

/* 動態集合，用來存放所有 unique canonical cycles */
typedef struct
{
    BaseCyclePattern *data;
    int count;
    int capacity;
} BaseCycleSet;

/* 初始化 BaseCycleSet */
static inline void init_base_cycle_set(BaseCycleSet *set)
{
    if (!set)
        return;
    set->data = NULL;
    set->count = 0;
    set->capacity = 0;
}

/* 釋放 BaseCycleSet 內部記憶體 */
static inline void free_base_cycle_set(BaseCycleSet *set)
{
    if (!set)
        return;
    free(set->data);
    set->data = NULL;
    set->count = 0;
    set->capacity = 0;
}

/* 加入一個 cycle 到集合 (假設已是 unique/canonical，不需再檢查) */
static inline void add_cycle_direct(BaseCycleSet *set, const int *rows, const int *cols, int half_len)
{
    if (!set || !rows || !cols)
        return;

    if (set->count >= set->capacity)
    {
        int new_cap = (set->capacity == 0) ? 1024 : (set->capacity * 2);
        BaseCyclePattern *new_data = (BaseCyclePattern *)realloc(set->data, (size_t)new_cap * sizeof(BaseCyclePattern));
        if (!new_data)
        {
            fprintf(stderr, "[WANC] Failed to realloc BaseCycleSet (new_cap=%d).\n", new_cap);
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
 *  Optimized DFS for Cycle Enumeration
 *  - 使用 Ordering Constraint (Start Node Constraint)
 *  - 使用 Direction Constraint (First Col < Last Col)
 * ==========================================================================*/

typedef struct
{
    const AdjacencyGraph *ag;
    BaseCycleSet *cycles;
    int start_row; /* 此次搜尋的起始 Row (Root) */
    int max_depth; /* 最大深度 (L=8 -> depth=3: r0-c0-r1-c1-r2-c2-r3-c3-r0) */

    bool *visited_rows;
    bool *visited_cols;

    int path_rows[MAX_CYCLE_LEN_TO_CHECK / 2];
    int path_cols[MAX_CYCLE_LEN_TO_CHECK / 2];
} DfsContext;

/*
 * 深度優先搜尋核心
 * curr_row: 當前所在的 Row
 * depth: 目前已走過的 "Row-Col" 對數 (0-based)
 */
static void dfs_cycle_search(DfsContext *ctx, int curr_row, int depth)
{
    int limit_depth = ctx->max_depth;

    const AdjacencyGraph *ag = ctx->ag;
    int degree = ag->row_degrees[curr_row];
    int *neighbors = ag->row_adj[curr_row];

    for (int k = 0; k < degree; ++k)
    {
        int col = neighbors[k];

        /* 避免走回頭路 (同一路徑內不重複 Col) */
        if (ctx->visited_cols[col])
            continue;

        /* 標記 Col */
        ctx->visited_cols[col] = true;
        ctx->path_cols[depth] = col;

        /* 遍歷 Col 的鄰居 (Next Rows) */
        int col_deg = ag->col_degrees[col];
        int *col_neighbors = ag->col_adj[col];

        for (int m = 0; m < col_deg; ++m)
        {
            int next_row = col_neighbors[m];

            /* 1. 避免原地折返 */
            if (next_row == curr_row)
                continue;

            /* 2. 檢查是否形成環 (回到 start_row) */
            if (next_row == ctx->start_row)
            {
                /* 計算當前環長度 L = 2 * (depth + 1) */
                int current_half_len = depth + 1;

                /* 最小環長限制 (>= 4) */
                if (current_half_len >= 2)
                {
                    /* --- Direction Constraint (方向約束) ---
                     * 強制要求 path_cols[0] < path_cols[depth] (第一條邊 Col < 最後一條邊 Col)
                     */
                    if (ctx->path_cols[0] < col)
                    {
                        add_cycle_direct(ctx->cycles, ctx->path_rows, ctx->path_cols, current_half_len);
                    }
                }
            }
            /* 3. 繼續延伸搜尋 (Ordering Constraint: 只往 Index 更大的 Row 走) */
            else if (next_row > ctx->start_row)
            {
                /* 檢查深度限制 */
                if (depth + 1 < limit_depth)
                {
                    if (!ctx->visited_rows[next_row])
                    {
                        ctx->visited_rows[next_row] = true;
                        ctx->path_rows[depth + 1] = next_row;

                        dfs_cycle_search(ctx, next_row, depth + 1);

                        ctx->visited_rows[next_row] = false; /* Backtrack */
                    }
                }
            }
            /* 若 next_row < start_row，直接忽略 (剪枝) */
        }

        /* Backtrack Col */
        ctx->visited_cols[col] = false;
    }
}

/* 列舉 BG 上所有 simple base cycles (Optimized Version) */
static void enumerate_base_cycles(const uint8_t *const *B, int m, int n, int max_cycle_len, BaseCycleSet *cycles)
{
    if (!B || !cycles || m <= 0 || n <= 0 || max_cycle_len < 4)
        return;

    if (max_cycle_len > MAX_CYCLE_LEN_TO_CHECK)
        max_cycle_len = MAX_CYCLE_LEN_TO_CHECK;

    /* 建立鄰接表 */
    AdjacencyGraph *ag = build_adjacency_graph(B, m, n);
    if (!ag)
    {
        fprintf(stderr, "[WANC] Failed to build AdjacencyGraph.\n");
        return;
    }

    bool *visited_rows = (bool *)calloc((size_t)m, sizeof(bool));
    bool *visited_cols = (bool *)calloc((size_t)n, sizeof(bool));
    if (!visited_rows || !visited_cols)
    {
        free_adjacency_graph(ag);
        free(visited_rows);
        free(visited_cols);
        return;
    }

    /* 設定搜尋環境 */
    int max_half = max_cycle_len / 2;
    DfsContext ctx;
    ctx.ag = ag;
    ctx.cycles = cycles;
    ctx.max_depth = max_half;
    ctx.visited_rows = visited_rows;
    ctx.visited_cols = visited_cols;

    printf("[WANC] Enumerating cycles (Optimized DFS) up to length %d...\n", max_cycle_len);
    clock_t t_start = clock();

    /* 對每個 Row 作為 Root 進行一次 DFS */
    for (int i = 0; i < m; ++i)
    {
        if (ag->row_degrees[i] == 0)
            continue;

        ctx.start_row = i;
        visited_rows[i] = true;
        ctx.path_rows[0] = i;

        dfs_cycle_search(&ctx, i, 0);

        visited_rows[i] = false;
    }

    clock_t t_end = clock();
    double elapsed = (double)(t_end - t_start) / CLOCKS_PER_SEC;
    printf("[WANC] Enumeration complete. Found %d unique cycles. elapsed=%.3f sec\n", cycles->count, elapsed);

    /* 清理資源 */
    free(visited_rows);
    free(visited_cols);
    free_adjacency_graph(ag);
}

/* ============================================================================
 *  WANC 計算：論文版 N(Z,j) = base cycle + exponent 閉合條件
 * ==========================================================================*/

/* 判斷某個 base cycle 在 exponent matrix P 下、對給定 Z 是否形成 QC cycle
 * 使用論文中的指數閉合條件： sum_t ( e(r_t, c_t) - e(r_t, c_{t-1}) ) ≡ 0 (mod Z)
 */
static inline bool base_cycle_is_exponent_closed(const int *const *P, const BaseCyclePattern *cycle, int Z)
{
    if (!P || !cycle || Z <= 0)
        return false;
    int k = cycle->half_len;
    long long sum = 0;

    /*
     * BaseCyclePattern 結構:
     * path_cols[t] 連接 path_rows[t] 和 path_rows[(t + 1) % k]
     *
     * 對應到矩陣位置 P[r][c]:
     *  - Edge A: P[rows[t]][cols[t]]
     *  - Edge B: P[rows[(t + 1) % k]][cols[t]]
     *
     * 閉合條件計算 sum += (Edge A - Edge B)
     */

    for (int t = 0; t < k; ++t)
    {
        int r_curr = cycle->rows[t];
        int r_next = cycle->rows[(t + 1) % k];
        int c_edge = cycle->cols[t];

        int e_curr = P[r_curr][c_edge];
        int e_next = P[r_next][c_edge];

        if (e_curr < 0 || e_next < 0)
            return false;

        sum += (long long)e_curr - (long long)e_next;
    }

    return (sum % Z) == 0;
}

/* 計算完整的 WANC */
static inline double calculate_wanc_full(const int *const *P, const uint8_t *const *B, int m, int n,
                                         const int *Z_set, int num_Z, const double *w_c, int num_w_c,
                                         const double *w_z, int num_w_z)
{
    if (!P || !B || !Z_set || !w_c || !w_z || num_Z <= 0)
        return -1.0;

    BaseCycleSet cycles;
    init_base_cycle_set(&cycles);

    enumerate_base_cycles(B, m, n, MAX_CYCLE_LEN_TO_CHECK, &cycles);

    if (cycles.count == 0)
    {
        free_base_cycle_set(&cycles);
        return 0.0;
    }

    double total_wanc = 0.0;

    for (int zi = 0; zi < num_Z; ++zi)
    {
        int Z = Z_set[zi];
        long *N_cycle = (long *)calloc((size_t)num_w_c, sizeof(long));

        for (int idx = 0; idx < cycles.count; ++idx)
        {
            const BaseCyclePattern *c = &cycles.data[idx];
            int j = c->half_len - 2; /* L=4->j=0, L=6->j=1 */
            if (j >= 0 && j < num_w_c)
            {
                if (base_cycle_is_exponent_closed(P, c, Z))
                {
                    N_cycle[j]++;
                }
            }
        }

        double sum_wc_N = 0.0;
        for (int j = 0; j < num_w_c; ++j)
        {
            sum_wc_N += w_c[j] * (double)N_cycle[j];
        }
        total_wanc += w_z[zi] * sum_wc_N;
        free(N_cycle);
    }

    free_base_cycle_set(&cycles);
    return total_wanc;
}

/* 輸出 cycle spectrum */
static inline void dump_cycle_spectrum(const int *const *P, const uint8_t *const *B, int m, int n, const int *Z_set, int num_Z, int max_cycle_len)
{
    if (!P || !B || !Z_set || num_Z <= 0)
        return;

    BaseCycleSet cycles;
    init_base_cycle_set(&cycles);
    enumerate_base_cycles(B, m, n, max_cycle_len, &cycles);

    printf("\n=== Cycle Spectrum Analysis (Optimized) ===\n");
    printf("[Spectrum] Unique base cycles: %d\n", cycles.count);

    int num_types = max_cycle_len / 2 - 1;

    for (int zi = 0; zi < num_Z; ++zi)
    {
        int Z = Z_set[zi];
        long *N_cycle = (long *)calloc((size_t)num_types, sizeof(long));

        for (int idx = 0; idx < cycles.count; ++idx)
        {
            const BaseCyclePattern *c = &cycles.data[idx];
            int j = c->half_len - 2;
            if (j >= 0 && j < num_types)
            {
                if (base_cycle_is_exponent_closed(P, c, Z))
                {
                    N_cycle[j]++;
                }
            }
        }

        int girth = 0;
        for (int j = 0; j < num_types; ++j)
        {
            if (N_cycle[j] > 0)
            {
                girth = 2 * (j + 2);
                break;
            }
        }

        if (girth == 0)
            printf("Z = %-3d | Girth > %-2d | ", Z, max_cycle_len);
        else
            printf("Z = %-3d | Girth = %-2d | ", Z, girth);

        for (int j = 0; j < num_types; ++j)
        {
            printf("L=%-2d: %-5ld ", 2 * (j + 2), N_cycle[j]);
        }
        printf("\n");
        free(N_cycle);
    }
    printf("===========================================\n");
    free_base_cycle_set(&cycles);
}

/* ============================================================================
 *  輔助分析：統計每個矩陣位置 (r, c) 參與短環 (L4, L6) 的次數
 *  用於 Fine-Tuning 階段鎖定 "戰犯"
 * ==========================================================================*/

/*
 * edge_counts 必須是外部配置好大小為 m x n 的 int 陣列，初始化為 0
 * 只統計長度 <= 6 的環 (因為這些最致命)
 */
static inline void count_short_cycle_participation(
    const int *const *P, const BaseCycleSet *cycles, const int *Z_set, int num_Z,
    int **edge_counts)
{
    if (!P || !cycles || !Z_set || !edge_counts)
        return;

    // 針對每一個 Z
    for (int zi = 0; zi < num_Z; ++zi)
    {
        int Z = Z_set[zi];
        if (Z <= 0)
            continue;

        // 針對每一個環
        for (int idx = 0; idx < cycles->count; ++idx)
        {
            const BaseCyclePattern *c = &cycles->data[idx];

            // 只關心 L4 和 L6，L8 暫時忽略以加速
            if (c->length > 6)
                continue;

            // 檢查這個環在當前 Z 下是否閉合 (形成短環)
            if (base_cycle_is_exponent_closed(P, c, Z))
            {
                // 若閉合，則環上的每一條邊，計數 +1
                int k = c->half_len;
                for (int t = 0; t < k; ++t)
                {
                    // 在 BaseCyclePattern 中，cols[t] 連接 rows[t] 和 rows[(t+1)%k]
                    // 這對應到 Exponent Matrix 中的兩個位置：
                    // 1. (rows[t], cols[t])
                    // 2. (rows[(t+1)%k], cols[t])

                    int r_curr = c->rows[t];
                    int r_next = c->rows[(t + 1) % k];
                    int c_edge = c->cols[t];

                    edge_counts[r_curr][c_edge]++;
                    edge_counts[r_next][c_edge]++;
                }
            }
        }
    }
}

#endif /* WANC_H */