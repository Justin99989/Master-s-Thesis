#ifndef PROTOGRAPH_UTILS_H
#define PROTOGRAPH_UTILS_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include <limits.h>
#include "header.h"

/* =====================================================================================
 * --- PEG 演算法控制參數 ---
 * =====================================================================================
 */
#define PEG_LOOKAHEAD_R 2
#define PEG_MAX_SEARCH_DEPTH 4
#define PEG_ENABLE_BACKTRACKING 1
#define PEG_MAX_BACKTRACK_STEPS 50

// =====================================================================================
// --- 數據結構定義 ---
// =====================================================================================

typedef struct
{
    int rows;
    int cols;
    int **H_topo;
} Protograph;

typedef struct
{
    int *data;
    int front, rear, size, capacity;
} Queue;

typedef struct
{
    int girth_depth;
    bool has_conflict;
    int cn_degree;
    int ace_value;
} PegCandidateScore;

typedef struct
{
    int girth_half;
    int *path;
    int path_len;
} BfsResult;

// =====================================================================================
// --- 輔助函數 ---
// =====================================================================================

static inline Queue *create_queue(int capacity)
{
    Queue *q = (Queue *)malloc(sizeof(Queue));
    if (!q)
        return NULL;
    q->capacity = capacity;
    q->front = q->size = 0;
    q->rear = capacity - 1;
    q->data = (int *)malloc((size_t)q->capacity * sizeof(int));
    if (!q->data)
    {
        free(q);
        return NULL;
    }
    return q;
}
static inline bool is_queue_empty(Queue *q) { return (q->size == 0); }
static inline void enqueue(Queue *q, int item)
{
    if (q->size == q->capacity)
        return;
    q->rear = (q->rear + 1) % q->capacity;
    q->data[q->rear] = item;
    q->size++;
}
static inline int dequeue(Queue *q)
{
    if (is_queue_empty(q))
        return INT_MIN;
    int item = q->data[q->front];
    q->front = (q->front + 1) % q->capacity;
    q->size--;
    return item;
}
static inline void free_queue(Queue *q)
{
    if (q)
    {
        if (q->data)
            free(q->data);
        free(q);
    }
}

static inline Protograph *create_protograph(int rows, int cols)
{
    Protograph *G = (Protograph *)malloc(sizeof(Protograph));
    if (!G)
    {
        fprintf(stderr, "[ERROR] Failed to allocate Protograph struct.\n");
        return NULL;
    }
    G->rows = rows;
    G->cols = cols;
    G->H_topo = (int **)calloc((size_t)rows, sizeof(int *));
    if (!G->H_topo)
    {
        fprintf(stderr, "[ERROR] Failed to allocate H_topo row pointers.\n");
        free(G);
        return NULL;
    }
    for (int i = 0; i < rows; ++i)
    {
        G->H_topo[i] = (int *)malloc((size_t)cols * sizeof(int));
        if (!G->H_topo[i])
        {
            for (int k = 0; k < i; ++k)
                free(G->H_topo[k]);
            free(G->H_topo);
            free(G);
            fprintf(stderr, "[ERROR] Failed to allocate H_topo row %d.\n", i);
            return NULL;
        }
        for (int j = 0; j < cols; ++j)
            G->H_topo[i][j] = -1;
    }
    return G;
}
static inline void free_protograph(Protograph *G)
{
    if (!G)
        return;
    if (G->H_topo)
    {
        for (int i = 0; i < G->rows; ++i)
            if (G->H_topo[i])
                free(G->H_topo[i]);
        free(G->H_topo);
    }
    free(G);
}

static inline int get_current_degree(const Protograph *G, int index, bool is_col)
{
    int degree = 0;
    if (is_col)
    {
        for (int i = 0; i < G->rows; ++i)
            if (G->H_topo[i][index] == 1)
                degree++;
    }
    else
    {
        for (int j = 0; j < G->cols; ++j)
            if (G->H_topo[index][j] == 1)
                degree++;
    }
    return degree;
}
static inline int get_pre_set_edges(const Protograph *G, int r_start, int r_end, int c_start, int c_end)
{
    if (!G || !G->H_topo)
        return 0;
    int count = 0;
    for (int i = r_start; i < r_end; ++i)
        for (int j = c_start; j < c_end; ++j)
            if (G->H_topo[i][j] == 1)
                count++;
    return count;
}
static inline bool check_layering_constraint(const Protograph *G, int c_node, int v_node, int num_layers)
{
    if (num_layers <= 1)
        return false;
    int target_layer = c_node % num_layers;
    for (int i = 0; i < G->rows; ++i)
    {
        if (G->H_topo[i][v_node] == 1 && (i % num_layers) == target_layer)
            return true;
    }
    return false;
}

// =====================================================================================
// --- PEG/MM-QC-PEGA 算法核心---
// =====================================================================================

static PegCandidateScore peg_evaluate_candidate_recursively(Protograph *G, int v_node, const int *target_col_weights, int c_node_candidate, int depth, int num_layers);

static inline BfsResult do_bfs_for_peg_with_path(const Protograph *G, int v_node, int c_node_candidate)
{
    int num_nodes = G->rows + G->cols;
    int *dist = (int *)malloc((size_t)num_nodes * sizeof(int));
    int *parent = (int *)malloc((size_t)num_nodes * sizeof(int));
    for (int i = 0; i < num_nodes; i++)
    {
        dist[i] = -1;
        parent[i] = -1;
    }

    Queue *q = create_queue(num_nodes);
    if (!q || !dist || !parent)
    {
        if (q)
            free_queue(q);
        free(dist);
        free(parent);
        return (BfsResult){PEG_MAX_SEARCH_DEPTH + 1, NULL, 0};
    }

    dist[v_node] = 0;
    for (int i = 0; i < G->rows; ++i)
    {
        if (G->H_topo[i][v_node] == 1)
        {
            dist[G->cols + i] = 1;
            parent[G->cols + i] = v_node;
            enqueue(q, G->cols + i);
        }
    }

    BfsResult result = {PEG_MAX_SEARCH_DEPTH + 1, NULL, 0};
    int path_end_node = -1;

    while (!is_queue_empty(q))
    {
        int u_idx = dequeue(q);
        int d = dist[u_idx];
        if ((d + 2) / 2 >= result.girth_half)
            continue;

        if (u_idx >= G->cols)
        {
            int c_idx = u_idx - G->cols;
            for (int j = 0; j < G->cols; ++j)
            {
                if (j != v_node && G->H_topo[c_idx][j] == 1 && dist[j] == -1)
                {
                    dist[j] = d + 1;
                    parent[j] = u_idx;
                    enqueue(q, j);
                }
            }
        }
        else
        {
            int v_idx = u_idx;
            for (int i = 0; i < G->rows; ++i)
            {
                if (G->H_topo[i][v_idx] == 1)
                {
                    if (i == c_node_candidate)
                    {
                        if ((d + 2) / 2 < result.girth_half)
                        {
                            result.girth_half = (d + 2) / 2;
                            path_end_node = v_idx;
                        }
                    }
                    else if (dist[G->cols + i] == -1)
                    {
                        dist[G->cols + i] = d + 1;
                        parent[G->cols + i] = u_idx;
                        enqueue(q, G->cols + i);
                    }
                }
            }
        }
    }

    if (path_end_node != -1)
    {
        result.path = (int *)malloc((size_t)(result.girth_half * 2) * sizeof(int));
        if (result.path)
        {
            result.path_len = 0;
            for (int curr = path_end_node; curr != -1; curr = parent[curr])
            {
                if (curr < G->cols)
                    result.path[result.path_len++] = curr;
            }
        }
    }
    free_queue(q);
    free(dist);
    free(parent);
    return result;
}

static inline int calculate_ace_from_path(const BfsResult *res, int root_v_node, const int *target_col_weights)
{
    if (!res || !res->path || res->path_len == 0)
        return INT_MAX;
    int ace = 0;
    for (int i = 0; i < res->path_len; ++i)
    {
        if (res->path[i] != root_v_node)
            ace += (target_col_weights[res->path[i]] - 2);
    }
    return ace;
}

static inline PegCandidateScore peg_evaluate_candidate_recursively(Protograph *G, int v_node, const int *target_col_weights, int c_node_candidate, int depth, int num_layers)
{
    BfsResult bfs_res = do_bfs_for_peg_with_path(G, v_node, c_node_candidate);
    int immediate_girth = bfs_res.girth_half;
    int immediate_ace = calculate_ace_from_path(&bfs_res, v_node, target_col_weights);
    if (bfs_res.path)
        free(bfs_res.path);

    bool has_conflict = check_layering_constraint(G, c_node_candidate, v_node, num_layers);
    int current_cn_degree = get_current_degree(G, c_node_candidate, false);

    if (depth <= 1 || immediate_girth <= PEG_MAX_SEARCH_DEPTH)
    {
        return (PegCandidateScore){immediate_girth, has_conflict, current_cn_degree, immediate_ace};
    }

    G->H_topo[c_node_candidate][v_node] = 1;
    PegCandidateScore best_future = {0, true, INT_MAX, -1};
    if (target_col_weights[v_node] - get_current_degree(G, v_node, true) > 0)
    {
        for (int next_cn = 0; next_cn < G->rows; ++next_cn)
        {
            if (G->H_topo[next_cn][v_node] != -1)
                continue;
            PegCandidateScore future = peg_evaluate_candidate_recursively(G, v_node, target_col_weights, next_cn, depth - 1, num_layers);
            if (future.girth_depth > best_future.girth_depth ||
                (future.girth_depth == best_future.girth_depth && future.ace_value > best_future.ace_value) ||
                (future.girth_depth == best_future.girth_depth && future.ace_value == best_future.ace_value && future.cn_degree < best_future.cn_degree))
            {
                best_future = future;
            }
        }
    }
    G->H_topo[c_node_candidate][v_node] = -1;

    PegCandidateScore final_score;
    final_score.girth_depth = (immediate_girth < best_future.girth_depth) ? immediate_girth : best_future.girth_depth;
    final_score.has_conflict = has_conflict;
    final_score.cn_degree = current_cn_degree;
    final_score.ace_value = immediate_ace;
    return final_score;
}

// 主生成器，增加了範圍參數，並實現了新的、以性能為導向的多目標比較邏輯
static inline int generate_topology_peg_scoped(Protograph *G, const int *target_col_weights, int num_layers,
                                               const int row_start, const int row_end, const int col_start, const int col_end)
{
    printf("[PEG_GENERATOR] Starting Scoped PEG (Rows [%d-%d], Cols [%d-%d]).\n", row_start, row_end - 1, col_start, col_end - 1);

    int total_edges_target_in_scope = 0;
    for (int j = col_start; j < col_end; ++j)
        total_edges_target_in_scope += target_col_weights[j];
    int preset_edges_in_scope = get_pre_set_edges(G, row_start, row_end, col_start, col_end);
    int total_edges_to_add = total_edges_target_in_scope - preset_edges_in_scope;
    if (total_edges_to_add <= 0)
    {
        // 清理整個圖的狀態
        for (int i = 0; i < G->rows; ++i)
            for (int j_idx = 0; j_idx < G->cols; ++j_idx)
                if (G->H_topo[i][j_idx] != 1)
                    G->H_topo[i][j_idx] = 0;
        return 0;
    }

    int (*history_stack)[2] = (int (*)[2])malloc((size_t)total_edges_to_add * sizeof(int[2]));
    if (!history_stack)
    {
        fprintf(stderr, "[ERROR][PEG] Failed to allocate history stack.\n");
        return -1;
    }
    int history_top = -1;

    int j = col_start;
    while (j < col_end)
    {
        int initial_weight = get_current_degree(G, j, true);
        int edges_to_add = target_col_weights[j] - initial_weight;

        for (int k = 0; k < edges_to_add; ++k)
        {
            PegCandidateScore best_score = {0, true, INT_MAX, -1};
            int best_candidates[G->rows];
            int num_best = 0;

            for (int i = row_start; i < row_end; ++i)
            {
                if (G->H_topo[i][j] != -1)
                    continue;

                PegCandidateScore current = peg_evaluate_candidate_recursively(G, j, target_col_weights, i, PEG_LOOKAHEAD_R, num_layers);

                // --- 新的、以性能為導向的多目標比較邏輯 ---
                // 優先級: P1:環圍 > P2:分層衝突 > P3:CN度 > P4:ACE
                bool is_better = false;
                if (current.girth_depth > best_score.girth_depth)
                {
                    is_better = true;
                }
                else if (current.girth_depth == best_score.girth_depth)
                {
                    if (current.has_conflict < best_score.has_conflict)
                    { // false is better than true
                        is_better = true;
                    }
                    else if (current.has_conflict == best_score.has_conflict)
                    {
                        if (current.cn_degree < best_score.cn_degree)
                        {
                            is_better = true;
                        }
                        else if (current.cn_degree == best_score.cn_degree)
                        {
                            if (current.ace_value > best_score.ace_value)
                            {
                                is_better = true;
                            }
                        }
                    }
                }

                if (is_better)
                {
                    best_score = current;
                    num_best = 1;
                    best_candidates[0] = i;
                }
                else if (current.girth_depth == best_score.girth_depth &&
                         current.has_conflict == best_score.has_conflict &&
                         current.cn_degree == best_score.cn_degree &&
                         current.ace_value == best_score.ace_value)
                {
                    best_candidates[num_best++] = i;
                }
            }

            int best_c = (num_best > 0) ? best_candidates[rand() % num_best] : -1;

            if (best_c != -1)
            {
                G->H_topo[best_c][j] = 1;
                history_top++;
                history_stack[history_top][0] = best_c;
                history_stack[history_top][1] = j;
            }
            else
            {
                fprintf(stderr, "[WARNING][PEG] Dead end at col %d (edge %d/%d). Triggering backtracking...\n", j, k, edges_to_add);
                if (!PEG_ENABLE_BACKTRACKING)
                {
                    free(history_stack);
                    return -1;
                }

                bool success = false;
                for (int b = 0; b < PEG_MAX_BACKTRACK_STEPS && history_top >= 0; ++b)
                {
                    int last_r = history_stack[history_top][0];
                    int last_c = history_stack[history_top][1];
                    history_top--;
                    G->H_topo[last_r][last_c] = 0;

                    if (last_c >= col_start && last_c < col_end)
                    {
                        j = last_c;
                        success = true;
                        fprintf(stderr, "  > Backtracked. Re-processing from col %d.\n", last_c);
                        goto next_column_iteration;
                    }
                }
                if (!success)
                {
                    fprintf(stderr, "[ERROR][PEG] Backtracking failed. Cannot generate a valid topology.\n");
                    free(history_stack);
                    return -1;
                }
            }
        }
        j++;
    next_column_iteration:;
    }

    free(history_stack);

    // 清理整個圖的狀態
    for (int i = 0; i < G->rows; ++i)
        for (int j_idx = 0; j_idx < G->cols; ++j_idx)
            if (G->H_topo[i][j_idx] != 1)
                G->H_topo[i][j_idx] = 0;

    printf("[PEG_GENERATOR] Scoped PEG with new strategy finished successfully.\n");
    return total_edges_to_add;
}

#endif /* PROTOGRAPH_UTILS_H */