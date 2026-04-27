#ifndef PROTOGRAPH_UTILS_H
#define PROTOGRAPH_UTILS_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include <limits.h>
#include "header.h"

#define PEG_LOOKAHEAD_R 2
#define PEG_LOOKAHEAD_BOOST 1
#define PEG_MAX_SEARCH_DEPTH 6
#define PEG_ENABLE_BACKTRACKING 1
#define PEG_MAX_BACKTRACK_STEPS 50
#define MAX_CYCLES_TO_FIND 5
#define POST_PROCESSING_ITERATIONS 5000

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
    int worst_ace_at_min_girth;
    bool has_conflict;
    int cn_degree;
} PegCandidateScore;

typedef struct
{
    int girth_half;
    int ace;
} CycleInfo;

typedef struct
{
    CycleInfo cycles[MAX_CYCLES_TO_FIND];
    int num_cycles_found;
} BfsSpectrumResult;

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
        memset(G->H_topo[i], -1, (size_t)cols * sizeof(int));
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
        {
            if (G->H_topo[i])
                free(G->H_topo[i]);
        }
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
        {
            if (G->H_topo[i][index] == 1)
                degree++;
        }
    }
    else
    {
        for (int j = 0; j < G->cols; ++j)
        {
            if (G->H_topo[index][j] == 1)
                degree++;
        }
    }
    return degree;
}

static inline int get_pre_set_edges(const Protograph *G, int r_start, int r_end, int c_start, int c_end)
{
    if (!G || !G->H_topo)
        return 0;
    int count = 0;
    for (int i = r_start; i < r_end; ++i)
    {
        for (int j = c_start; j < c_end; ++j)
        {
            if (G->H_topo[i][j] == 1)
                count++;
        }
    }
    return count;
}

static inline bool check_layering_constraint(const Protograph *G, int c_node, int v_node, int num_layers)
{
    if (num_layers <= 1)
        return false;
    int target_layer = c_node % num_layers;
    for (int i = 0; i < G->rows; ++i)
    {
        if (i == c_node)
            continue;
        if (G->H_topo[i][v_node] == 1 && (i % num_layers) == target_layer)
        {
            return true;
        }
    }
    return false;
}

static PegCandidateScore peg_evaluate_candidate_recursively(Protograph *G, int v_node, const int *target_col_weights, int c_node_candidate, int depth, int num_layers);

static inline BfsSpectrumResult do_bfs_for_peg_spectrum(const Protograph *G, int v_node, int c_node_candidate, const int *target_col_weights)
{
    BfsSpectrumResult result = {.num_cycles_found = 0};
    int num_nodes = G->rows + G->cols;
    int *dist = (int *)malloc((size_t)num_nodes * sizeof(int));
    int *parent = (int *)malloc((size_t)num_nodes * sizeof(int));
    memset(dist, -1, (size_t)num_nodes * sizeof(int));
    memset(parent, -1, (size_t)num_nodes * sizeof(int));

    Queue *q = create_queue(num_nodes);
    if (!q || !dist || !parent)
    {
        if (q)
            free_queue(q);
        free(dist);
        free(parent);
        return result;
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

    while (!is_queue_empty(q))
    {
        int u_idx = dequeue(q);
        int d = dist[u_idx];

        if ((d + 1) / 2 >= PEG_MAX_SEARCH_DEPTH)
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
                        if (result.num_cycles_found < MAX_CYCLES_TO_FIND)
                        {
                            CycleInfo *cycle = &result.cycles[result.num_cycles_found];
                            cycle->girth_half = (d + 2) / 2;
                            int ace = 0;
                            for (int curr = v_idx; curr != v_node && curr != -1; curr = parent[curr])
                            {
                                if (curr < G->cols)
                                {
                                    ace += (target_col_weights[curr] - 2);
                                }
                            }
                            cycle->ace = ace;
                            result.num_cycles_found++;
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
    free_queue(q);
    free(dist);
    free(parent);
    return result;
}

static inline PegCandidateScore peg_evaluate_candidate_recursively(Protograph *G, int v_node, const int *target_col_weights, int c_node_candidate, int depth, int num_layers)
{
    BfsSpectrumResult spectrum_res = do_bfs_for_peg_spectrum(G, v_node, c_node_candidate, target_col_weights);

    int immediate_girth = PEG_MAX_SEARCH_DEPTH + 1;
    int worst_ace_at_min_girth = INT_MAX;
    if (spectrum_res.num_cycles_found > 0)
    {
        immediate_girth = spectrum_res.cycles[0].girth_half;
        worst_ace_at_min_girth = spectrum_res.cycles[0].ace;
        for (int i = 1; i < spectrum_res.num_cycles_found; ++i)
        {
            if (spectrum_res.cycles[i].girth_half == immediate_girth)
            {
                if (spectrum_res.cycles[i].ace < worst_ace_at_min_girth)
                {
                    worst_ace_at_min_girth = spectrum_res.cycles[i].ace;
                }
            }
            else
            {
                break;
            }
        }
    }

    bool has_conflict = check_layering_constraint(G, c_node_candidate, v_node, num_layers);
    int current_cn_degree = get_current_degree(G, c_node_candidate, false);

    if (depth <= 1 || immediate_girth < PEG_MAX_SEARCH_DEPTH)
    {
        return (PegCandidateScore){immediate_girth, worst_ace_at_min_girth, has_conflict, current_cn_degree};
    }

    G->H_topo[c_node_candidate][v_node] = 1;
    PegCandidateScore best_future_score = {0, -1, true, INT_MAX};
    if (target_col_weights[v_node] - get_current_degree(G, v_node, true) > 0)
    {
        for (int next_cn = 0; next_cn < G->rows; ++next_cn)
        {
            if (G->H_topo[next_cn][v_node] != -1)
                continue;
            PegCandidateScore future = peg_evaluate_candidate_recursively(G, v_node, target_col_weights, next_cn, depth - 1, num_layers);

            bool is_future_better = false;
            if (future.girth_depth > best_future_score.girth_depth)
                is_future_better = true;
            else if (future.girth_depth == best_future_score.girth_depth)
            {
                if (future.worst_ace_at_min_girth > best_future_score.worst_ace_at_min_girth)
                    is_future_better = true;
                else if (future.worst_ace_at_min_girth == best_future_score.worst_ace_at_min_girth && future.cn_degree < best_future_score.cn_degree)
                    is_future_better = true;
            }
            if (is_future_better)
                best_future_score = future;
        }
    }
    G->H_topo[c_node_candidate][v_node] = -1;

    PegCandidateScore final_score;
    final_score.girth_depth = (immediate_girth < best_future_score.girth_depth) ? immediate_girth : best_future_score.girth_depth;
    final_score.worst_ace_at_min_girth = (final_score.girth_depth == immediate_girth) ? worst_ace_at_min_girth : INT_MAX;
    final_score.has_conflict = has_conflict;
    final_score.cn_degree = current_cn_degree;
    return final_score;
}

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
        for (int i = 0; i < G->rows; ++i)
        {
            for (int j_idx = 0; j_idx < G->cols; ++j_idx)
            {
                if (G->H_topo[i][j_idx] != 1)
                    G->H_topo[i][j_idx] = 0;
            }
        }
        return 0;
    }

    int (*history_stack)[2] = (int (*)[2])malloc((size_t)total_edges_to_add * sizeof(int[2]));
    if (!history_stack)
    {
        fprintf(stderr, "[ERROR][PEG] Failed to allocate history stack.\n");
        return -1;
    }
    int history_top = -1;
    bool is_backtracked = false;

    int j = col_start;
    while (j < col_end)
    {
        int initial_weight = get_current_degree(G, j, true);
        int edges_to_add = target_col_weights[j] - initial_weight;

        for (int k = 0; k < edges_to_add; ++k)
        {
            int current_lookahead_r = is_backtracked ? (PEG_LOOKAHEAD_R + PEG_LOOKAHEAD_BOOST) : PEG_LOOKAHEAD_R;
            is_backtracked = false;

            PegCandidateScore best_score = {0, -1, true, INT_MAX};
            int best_candidates[G->rows];
            int num_best = 0;

            for (int i = row_start; i < row_end; ++i)
            {
                if (G->H_topo[i][j] != -1)
                    continue;
                PegCandidateScore current_score = peg_evaluate_candidate_recursively(G, j, target_col_weights, i, current_lookahead_r, num_layers);

                bool is_better = false;
                if (current_score.girth_depth > best_score.girth_depth)
                {
                    is_better = true;
                }
                else if (current_score.girth_depth == best_score.girth_depth)
                {
                    if (current_score.worst_ace_at_min_girth > best_score.worst_ace_at_min_girth)
                    {
                        is_better = true;
                    }
                    else if (current_score.worst_ace_at_min_girth == best_score.worst_ace_at_min_girth)
                    {
                        if (current_score.has_conflict < best_score.has_conflict)
                        {
                            is_better = true;
                        }
                        else if (current_score.has_conflict == best_score.has_conflict)
                        {
                            if (current_score.cn_degree < best_score.cn_degree)
                            {
                                is_better = true;
                            }
                        }
                    }
                }

                if (is_better)
                {
                    best_score = current_score;
                    num_best = 1;
                    best_candidates[0] = i;
                }
                else if (current_score.girth_depth == best_score.girth_depth &&
                         current_score.worst_ace_at_min_girth == best_score.worst_ace_at_min_girth &&
                         current_score.has_conflict == best_score.has_conflict &&
                         current_score.cn_degree == best_score.cn_degree)
                {
                    best_candidates[num_best++] = i;
                }
            }

            int best_c = (num_best > 0) ? best_candidates[rand() % num_best] : -1;

            if (best_c != -1)
            {
                G->H_topo[best_c][j] = 1;
                if (++history_top < total_edges_to_add)
                {
                    history_stack[history_top][0] = best_c;
                    history_stack[history_top][1] = j;
                }
            }
            else
            {
                fprintf(stderr, "[WARNING][PEG] Dead end at col %d (edge %d/%d). Triggering backtracking...\n", j, k + 1, edges_to_add);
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
                        is_backtracked = true;
                        success = true;
                        fprintf(stderr, "  > Backtracked. Re-processing from col %d with increased depth.\n", last_c);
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
    for (int i = 0; i < G->rows; ++i)
    {
        for (int j_idx = 0; j_idx < G->cols; ++j_idx)
        {
            if (G->H_topo[i][j_idx] != 1)
                G->H_topo[i][j_idx] = 0;
        }
    }
    printf("[PEG_GENERATOR] Scoped PEG with new strategy finished successfully.\n");
    return total_edges_to_add;
}

typedef struct
{
    int min_girth_half;
    int min_ace;
} GraphQuality;

static inline GraphQuality evaluate_graph_quality(const Protograph *G, const int *target_col_weights)
{
    GraphQuality quality = {INT_MAX, INT_MAX};

    for (int j = 0; j < G->cols; ++j)
    {
        for (int i = 0; i < G->rows; ++i)
        {
            if (G->H_topo[i][j] == 1)
            {
                G->H_topo[i][j] = 0;
                BfsSpectrumResult res = do_bfs_for_peg_spectrum(G, j, i, target_col_weights);
                G->H_topo[i][j] = 1;

                if (res.num_cycles_found > 0)
                {
                    int girth = res.cycles[0].girth_half;
                    int ace = res.cycles[0].ace;

                    if (girth < quality.min_girth_half)
                    {
                        quality.min_girth_half = girth;
                        quality.min_ace = ace;
                    }
                    else if (girth == quality.min_girth_half)
                    {
                        if (ace < quality.min_ace)
                        {
                            quality.min_ace = ace;
                        }
                    }
                }
            }
        }
    }
    return quality;
}

static inline void post_process_with_edge_swapping(Protograph *G, const int *target_col_weights)
{
    printf("[POST_PROCESS] Starting edge swapping optimization for %d iterations...\n", POST_PROCESSING_ITERATIONS);
    int num_edges = 0;
    for (int j = 0; j < G->cols; ++j)
        num_edges += get_current_degree(G, j, true);
    if (num_edges < 4)
        return;

    int (*edge_list)[2] = malloc((size_t)num_edges * sizeof(int[2]));
    if (!edge_list)
    {
        fprintf(stderr, "[POST_PROCESS] Failed to allocate edge list.\n");
        return;
    }

    int edge_count = 0;
    for (int i = 0; i < G->rows; ++i)
    {
        for (int j = 0; j < G->cols; ++j)
        {
            if (G->H_topo[i][j] == 1)
            {
                edge_list[edge_count][0] = i;
                edge_list[edge_count][1] = j;
                edge_count++;
            }
        }
    }

    GraphQuality current_quality = evaluate_graph_quality(G, target_col_weights);
    printf("  > Initial graph quality: Girth_half=%d, Worst_ACE=%d\n", current_quality.min_girth_half, current_quality.min_ace);

    int improvements = 0;
    for (int iter = 0; iter < POST_PROCESSING_ITERATIONS; ++iter)
    {
        int idx1 = rand() % edge_count;
        int idx2 = rand() % edge_count;
        if (idx1 == idx2)
            continue;

        int r1 = edge_list[idx1][0], c1 = edge_list[idx1][1];
        int r2 = edge_list[idx2][0], c2 = edge_list[idx2][1];

        if (r1 == r2 || c1 == c2)
            continue;
        if (G->H_topo[r1][c2] == 1 || G->H_topo[r2][c1] == 1)
            continue;

        G->H_topo[r1][c1] = 0;
        G->H_topo[r2][c2] = 0;
        G->H_topo[r1][c2] = 1;
        G->H_topo[r2][c1] = 1;

        GraphQuality new_quality = evaluate_graph_quality(G, target_col_weights);

        bool accepted = false;
        if (new_quality.min_girth_half > current_quality.min_girth_half)
        {
            accepted = true;
        }
        else if (new_quality.min_girth_half == current_quality.min_girth_half)
        {
            if (new_quality.min_ace > current_quality.min_ace)
            {
                accepted = true;
            }
        }

        if (accepted)
        {
            current_quality = new_quality;
            edge_list[idx1][1] = c2;
            edge_list[idx2][1] = c1;
            improvements++;
        }
        else
        {
            G->H_topo[r1][c1] = 1;
            G->H_topo[r2][c2] = 1;
            G->H_topo[r1][c2] = 0;
            G->H_topo[r2][c1] = 0;
        }
    }

    free(edge_list);
    printf("[POST_PROCESS] Edge swapping finished. Found %d improvements. Final quality: Girth_half=%d, Worst_ACE=%d\n",
           improvements, current_quality.min_girth_half, current_quality.min_ace);
}

#endif /* PROTOGRAPH_UTILS_H */