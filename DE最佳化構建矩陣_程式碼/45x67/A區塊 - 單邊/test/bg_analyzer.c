// bg_analyzer.c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include <limits.h>

// 假設您的 nr_ldpc_definitions.h 在這裡
// 為了獨立運行，我們先在這裡定義
#ifndef NR_LDPC_DEFINITIONS_H
#define NR_LDPC_DEFINITIONS_H
// (這裡可以包含您 nr_ldpc_definitions.h 中的內容，如果有的話)
#endif

// 直接包含您現有的 protograph_utils.h 來複用數據結構和 BFS 函數
#include "protograph_utils.h"

// 宏定義：我們需要分析標準 BG1
#define BG1_ROWS 46
#define BG1_COLS 68

// 函數：從文件讀取基圖拓撲
Protograph *load_protograph_from_file(const char *filename, int expected_rows, int expected_cols)
{
    FILE *f = fopen(filename, "r");
    if (!f)
    {
        fprintf(stderr, "Error: Cannot open file %s\n", filename);
        return NULL;
    }

    Protograph *G = create_protograph(expected_rows, expected_cols);
    if (!G)
    {
        fclose(f);
        return NULL;
    }

    for (int i = 0; i < expected_rows; ++i)
    {
        for (int j = 0; j < expected_cols; ++j)
        {
            if (fscanf(f, "%d", &G->H_topo[i][j]) != 1)
            {
                fprintf(stderr, "Error: Failed to read matrix element at (%d, %d)\n", i, j);
                free_protograph(G);
                fclose(f);
                return NULL;
            }
        }
    }
    fclose(f);
    return G;
}

// 函數：計算並打印度分佈
void analyze_degree_distribution(const Protograph *G)
{
    printf("\n--- Degree Distribution Analysis ---\n");

    // VN 度分佈
    int max_vn_deg = 0;
    int vn_deg_counts[G->cols];
    memset(vn_deg_counts, 0, sizeof(vn_deg_counts));
    for (int j = 0; j < G->cols; ++j)
    {
        int deg = get_current_degree(G, j, true);
        if (deg < G->cols)
            vn_deg_counts[deg]++;
        if (deg > max_vn_deg)
            max_vn_deg = deg;
    }
    printf("Variable Node (VN) Degree Distribution:\n");
    for (int d = 0; d <= max_vn_deg; ++d)
    {
        if (vn_deg_counts[d] > 0)
        {
            printf("  Degree %2d: %3d nodes (%.2f%%)\n", d, vn_deg_counts[d], (double)vn_deg_counts[d] * 100.0 / G->cols);
        }
    }

    // CN 度分佈
    int max_cn_deg = 0;
    int cn_deg_counts[G->rows];
    memset(cn_deg_counts, 0, sizeof(cn_deg_counts));
    for (int i = 0; i < G->rows; ++i)
    {
        int deg = get_current_degree(G, i, false);
        if (deg < G->rows)
            cn_deg_counts[deg]++;
        if (deg > max_cn_deg)
            max_cn_deg = deg;
    }
    printf("\nCheck Node (CN) Degree Distribution:\n");
    for (int d = 0; d <= max_cn_deg; ++d)
    {
        if (cn_deg_counts[d] > 0)
        {
            printf("  Degree %2d: %3d nodes (%.2f%%)\n", d, cn_deg_counts[d], (double)cn_deg_counts[d] * 100.0 / G->rows);
        }
    }
}

// 函數：計算局部環圍
int get_local_girth(const Protograph *G, int v_node)
{
    int min_cycle_len = INT_MAX;
    for (int i = 0; i < G->rows; ++i)
    {
        if (G->H_topo[i][v_node] == 1)
        { // 對於 v_node 的每個鄰居
            // 臨時移除邊 (i, v_node)
            G->H_topo[i][v_node] = 0;
            // 在剩餘的圖中尋找從 v_node 到 i 的最短路徑
            int num_nodes = G->rows + G->cols;
            int *dist = (int *)malloc((size_t)num_nodes * sizeof(int));
            for (int k = 0; k < num_nodes; ++k)
                dist[k] = -1;

            Queue *q = create_queue(num_nodes);

            dist[v_node] = 0;
            enqueue(q, v_node);

            int path_len = -1;

            while (!is_queue_empty(q))
            {
                int u = dequeue(q);
                if (u == (G->cols + i))
                { // 找到了目標校驗節點
                    path_len = dist[u];
                    break;
                }

                if (u >= G->cols)
                { // u is a CN
                    int c_idx = u - G->cols;
                    for (int j = 0; j < G->cols; ++j)
                    {
                        if (G->H_topo[c_idx][j] == 1 && dist[j] == -1)
                        {
                            dist[j] = dist[u] + 1;
                            enqueue(q, j);
                        }
                    }
                }
                else
                { // u is a VN
                    for (int r = 0; r < G->rows; ++r)
                    {
                        if (G->H_topo[r][u] == 1 && dist[G->cols + r] == -1)
                        {
                            dist[G->cols + r] = dist[u] + 1;
                            enqueue(q, G->cols + r);
                        }
                    }
                }
            }

            if (path_len != -1)
            {
                if (path_len + 1 < min_cycle_len)
                {
                    min_cycle_len = path_len + 1;
                }
            }

            free(dist);
            free_queue(q);
            // 恢復邊
            G->H_topo[i][v_node] = 1;
        }
    }
    return (min_cycle_len == INT_MAX) ? 0 : min_cycle_len; // 0 代表沒有環
}

// 函數：分析環圍分佈
void analyze_girth_histogram(Protograph *G)
{
    printf("\n--- Girth Histogram Analysis ---\n");
    int max_girth = 0;
    int girth_counts[G->cols]; // 假設最大環圍不會超過列數
    memset(girth_counts, 0, sizeof(girth_counts));

    for (int j = 0; j < G->cols; ++j)
    {
        printf("Analyzing local girth for VN %d...\r", j);
        fflush(stdout);
        int girth = get_local_girth(G, j);
        if (girth > 0 && girth < G->cols)
        {
            girth_counts[girth]++;
            if (girth > max_girth)
                max_girth = girth;
        }
    }
    printf("\nVariable Node (VN) Local Girth Distribution:\n");
    for (int g = 4; g <= max_girth; g += 2)
    { // 環路長度必為偶數
        if (girth_counts[g] > 0)
        {
            printf("  Girth %2d: %3d nodes (%.2f%%)\n", g, girth_counts[g], (double)girth_counts[g] * 100.0 / G->cols);
        }
    }
}

int main(int argc, char *argv[])
{
    if (argc != 2)
    {
        fprintf(stderr, "Usage: %s <protograph_file.txt>\n", argv[0]);
        return 1;
    }

    // 假設標準 BG1 是 46x68
    Protograph *G = load_protograph_from_file(argv[1], BG1_ROWS, BG1_COLS);
    if (!G)
        return 1;

    printf("Successfully loaded protograph file: %s\n", argv[1]);
    printf("Dimensions: %d rows, %d columns\n", G->rows, G->cols);

    analyze_degree_distribution(G);
    analyze_girth_histogram(G);

    free_protograph(G);
    return 0;
}