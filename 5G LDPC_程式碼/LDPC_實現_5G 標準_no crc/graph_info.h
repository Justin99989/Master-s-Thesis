#ifndef GRAPH_INFO_H
#define GRAPH_INFO_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>

#include "header.h"
#include "nr_ldpc_definitions.h"

// ==============================================================================
// 本檔案經確認不包含任何 CRC 相關邏輯。
// 以下內容保持原樣，僅保留 QC-LDPC 圖結構生成邏輯。
// ==============================================================================

// 定義儲存基底圖檔案的目錄名稱
#define BASEGRAPH_DIR "BG"

// =====================================================================================
// --- 公共函式宣告 (Public Function Declarations) ---
// =====================================================================================

int init_alist_from_basegraph(alist *A, int bg_choice, int Zc, int iLS, int k_b);
void free_alist_memory(alist *A);

// =====================================================================================
// --- 內部輔助函式實現 (Internal Helper Function Implementations) ---
// =====================================================================================

/**
 * @brief (內部輔助函式) 安全地釋放一個透過 malloc 分配的二維整數陣列的記憶體。
 * @param array          [輸入] 指向要釋放的二維陣列的指標。
 * @param allocated_rows [輸入] 該陣列已成功分配的行數。
 */
static inline void free_2d_int_array(int **array, int allocated_rows)
{
    if (!array)
    {
        return;
    }
    for (int i = 0; i < allocated_rows; i++)
    {
        if (array[i])
        {
            free(array[i]);
        }
    }
    free(array);
}

// =====================================================================================
// --- 核心函式實現 (Core Function Implementations) ---
// =====================================================================================

/**
 * @brief 從指定的基底圖和參數，完整地初始化一個 alist 結構體。
 * @details 採用「直接推導法」，跳過巨大 H 矩陣生成步驟，直接建立 QC-LDPC 的節點連結資訊。
 *          同時支援 3GPP NR BG2 的縮短碼 (Shortening) 機制。
 */
int init_alist_from_basegraph(alist *A, int bg_choice, int Zc, int iLS, int k_b)
{
    printf("[ALIST_INIT] Initializing alist structure for BG=%d, Zc=%d, iLS=%d, Kb=%d...\n", bg_choice, Zc, iLS, k_b);

    // Step 1: 基本參數設定
    A->bg_choice = bg_choice;
    A->z_c = Zc;
    A->iLS = iLS;
    A->k_b = k_b;

    const int m_bg = (bg_choice == 1) ? BG1_ROWS : BG2_ROWS;
    const int n_bg = (bg_choice == 1) ? BG1_COLS : BG2_COLS;

    A->m = m_bg * Zc;
    A->n = n_bg * Zc;
    A->k = k_b * Zc;

    // Step 2: 讀取基底圖移位值矩陣 H_BG
    char bg_filename[FILENAME_BUFFER_SIZE];
    int len = snprintf(bg_filename, sizeof(bg_filename), "%s/NR_%d_%d.txt", BASEGRAPH_DIR, bg_choice, iLS);
    if (len < 0 || (size_t)len >= sizeof(bg_filename))
    {
        fprintf(stderr, "[ERROR] Failed to construct base graph filename (snprintf overflow).\n");
        goto cleanup;
    }

    int **H_BG = (int **)malloc((size_t)m_bg * sizeof(int *));
    if (!H_BG)
        goto cleanup;
    memset(H_BG, 0, (size_t)m_bg * sizeof(int *));

    for (int i = 0; i < m_bg; i++)
    {
        H_BG[i] = (int *)malloc((size_t)n_bg * sizeof(int));
        if (!H_BG[i])
        {
            free_2d_int_array(H_BG, i);
            H_BG = NULL;
            goto cleanup;
        }
    }
    A->H_BG = H_BG;

    FILE *file = fopen(bg_filename, "r");
    if (!file)
    {
        fprintf(stderr, "[ERROR] Failed to open base graph file: %s.\n", bg_filename);
        goto cleanup;
    }
    int read_count = 0;
    for (int i = 0; i < m_bg; i++)
        for (int j = 0; j < n_bg; j++)
            if (fscanf(file, "%d", &H_BG[i][j]) == 1)
                read_count++;
    fclose(file);

    if (read_count != m_bg * n_bg)
    {
        fprintf(stderr, "[ERROR] Incomplete read from base graph file: %s.\n", bg_filename);
        goto cleanup;
    }

    // Step 3: 計算節點度數
    A->variable_deg = (int *)calloc(A->n, sizeof(int));
    A->check_deg = (int *)calloc(A->m, sizeof(int));
    if (!A->variable_deg || !A->check_deg)
        goto cleanup;

    A->total_connection = 0;
    const int max_info_cols = (bg_choice == 1) ? (BG1_COLS - BG1_ROWS) : (BG2_COLS - BG2_ROWS);

    for (int i = 0; i < m_bg; i++)
        for (int j = 0; j < n_bg; j++)
        {
            if (j < max_info_cols && j >= k_b)
                continue;
            if (H_BG[i][j] != -1)
            {
                A->total_connection += Zc;
                for (int z = 0; z < Zc; z++)
                {
                    A->check_deg[i * Zc + z]++;
                    A->variable_deg[j * Zc + z]++;
                }
            }
        }

    A->max_row_weight = 0;
    A->max_column_weight = 0;
    for (int i = 0; i < A->m; i++)
        if (A->check_deg[i] > A->max_row_weight)
            A->max_row_weight = A->check_deg[i];
    for (int i = 0; i < A->n; i++)
        if (A->variable_deg[i] > A->max_column_weight)
            A->max_column_weight = A->variable_deg[i];

    // Step 4: 分配鄰接表記憶體
    A->c_node_connected_index = (int **)malloc((size_t)A->m * sizeof(int *));
    A->v_node_connected_index = (int **)malloc((size_t)A->n * sizeof(int *));
    A->cv_to_edge = (int **)malloc((size_t)A->m * sizeof(int *));
    A->edge = (EdgeInfo *)malloc((size_t)A->total_connection * sizeof(EdgeInfo));
    if (!A->c_node_connected_index || !A->v_node_connected_index || !A->cv_to_edge || !A->edge)
        goto cleanup;

    memset(A->c_node_connected_index, 0, (size_t)A->m * sizeof(int *));
    memset(A->v_node_connected_index, 0, (size_t)A->n * sizeof(int *));
    memset(A->cv_to_edge, 0, (size_t)A->m * sizeof(int *));

    for (int i = 0; i < A->m; i++)
    {
        A->c_node_connected_index[i] = (int *)malloc((size_t)A->check_deg[i] * sizeof(int));
        A->cv_to_edge[i] = (int *)malloc((size_t)A->n * sizeof(int));
        if (!A->c_node_connected_index[i] || !A->cv_to_edge[i])
            goto cleanup;
        memset(A->cv_to_edge[i], -1, (size_t)A->n * sizeof(int));
    }
    for (int i = 0; i < A->n; i++)
    {
        A->v_node_connected_index[i] = (int *)malloc((size_t)A->variable_deg[i] * sizeof(int));
        if (!A->v_node_connected_index[i])
            goto cleanup;
    }

    // Step 5: 建立鄰接關係
    int *c_deg_temp_counter = (int *)calloc(A->m, sizeof(int));
    int *v_deg_temp_counter = (int *)calloc(A->n, sizeof(int));
    if (!c_deg_temp_counter || !v_deg_temp_counter)
        goto cleanup;

    int edge_count = 0;
    for (int i = 0; i < m_bg; i++)
        for (int j = 0; j < n_bg; j++)
        {
            if (j < max_info_cols && j >= k_b)
                continue;

            int p_ij = A->H_BG[i][j];
            if (p_ij != -1)
                for (int z = 0; z < Zc; z++)
                {
                    int c_node = i * Zc + z;
                    int v_node = j * Zc + ((z + p_ij) % Zc);
                    A->c_node_connected_index[c_node][c_deg_temp_counter[c_node]++] = v_node;
                    A->v_node_connected_index[v_node][v_deg_temp_counter[v_node]++] = c_node;
                    A->edge[edge_count].c = c_node;
                    A->edge[edge_count].v = v_node;
                    A->cv_to_edge[c_node][v_node] = edge_count;
                    edge_count++;
                }
        }

    free(c_deg_temp_counter);
    free(v_deg_temp_counter);

    printf("[ALIST_INIT] Alist structure for BG%d (Zc=%d) created successfully.\n", bg_choice, Zc);
    return 0;

cleanup:
    fprintf(stderr, "[ERROR] Memory allocation or file operation failed during alist initialization. Cleaning up.\n");
    free_alist_memory(A);
    return -1;
}

/**
 * @brief 釋放 alist 結構體的記憶體。
 */
void free_alist_memory(alist *A)
{
    if (!A) return;
    if (A->H_BG)
        free_2d_int_array(A->H_BG, (A->bg_choice == 1) ? BG1_ROWS : BG2_ROWS);
    if (A->variable_deg)
        free(A->variable_deg);
    if (A->check_deg)
        free(A->check_deg);
    if (A->v_node_connected_index)
        free_2d_int_array(A->v_node_connected_index, A->n);
    if (A->c_node_connected_index)
        free_2d_int_array(A->c_node_connected_index, A->m);
    if (A->cv_to_edge)
        free_2d_int_array(A->cv_to_edge, A->m);
    if (A->edge)
        free(A->edge);
    memset(A, 0, sizeof(alist));
}

#endif
