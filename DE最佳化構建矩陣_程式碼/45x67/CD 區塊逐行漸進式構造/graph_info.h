#ifndef GRAPH_INFO_H
#define GRAPH_INFO_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>

#include "header.h"
#include "nr_ldpc_definitions.h"

// 定義儲存基底圖檔案的目錄名稱
#define BASEGRAPH_DIR "BG"
#define PROTOGRAPH_DIR "Protograph"

// =====================================================================================
// --- 公共函式宣告 (Public Function Declarations) ---
// =====================================================================================

/**
 * @brief 從基底圖檔案和指定的 LDPC 參數，完整地初始化一個 alist 結構體。
 * @param A             [輸出] 指向要被初始化的 alist 結構體。
 * @param bg_choice     [輸入] 基礎圖選擇 (1 或 2)。
 * @param Zc            [輸入] 擴展因子 (Lifting Size)。
 * @param iLS           [輸入] 擴展集索引，用於確定讀取哪個 H_BG 檔案。
 * @param k_b           [輸入] 實際使用的基礎圖資訊塊列數。
 * @return int          成功返回 0，失敗返回 -1。
 */
int init_alist_from_basegraph(alist *A, int bg_choice, int Zc, int iLS, int k_b);

/**
 * @brief 釋放為 alist 結構體動態分配的所有相關記憶體。
 * @param A [輸入/輸出] 指向要釋放記憶體的 alist 結構體。
 */
void free_alist_memory(alist *A);

/**
 * @brief 專為 P-EXIT 分析設計的輕量級函式，僅讀取並返回基圖的移位值矩陣。
 * @param bg_choice [輸入] 基圖選擇 (1 或 2)。
 * @param iLS       [輸入] 提升集索引 (0-7)。
 * @param m_bg_out  [輸出] 指向儲存基圖行數的變數指標。
 * @param n_bg_out  [輸出] 指向儲存基圖列數的變數指標。
 * @return int**    成功則返回一個動態分配的 m_bg x n_bg 二維陣列，失敗則返回 NULL。
 */
int **load_base_graph_matrix(int bg_choice, int iLS, int *m_bg_out, int *n_bg_out);

/**
 * @brief 釋放由 load_base_graph_matrix 分配的記憶體。
 * @param H_BG      [輸入] 指向要釋放的二維陣列。
 * @param m_bg      [輸入] 該陣列的行數。
 */
void free_base_graph_matrix(int **H_BG, int m_bg);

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
        // 檢查每一行是否已成功分配，防止對空指標調用 free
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
 * @details 此函數採用高效的「直接推導法」，完全跳過了在記憶體中顯式生成巨大H矩陣的中間步驟。
 *          它直接遍歷稀疏的基礎圖(Base Graph)，並在數學上推導出提升後(lifted)的圖連接關係，
 *          直接填充alist結構。這極大地降低了記憶體消耗和初始化時間。
 *          此函數也正確處理了 3GPP 標準中 BG2 的縮短碼 (Shortening) 機制。
 *
 * @param A             [輸出] 指向要被初始化的 alist 結構體。
 * @param bg_choice     [輸入] 基礎圖選擇 (1 或 2)。
 * @param Zc            [輸入] 擴展因子 (Lifting Size)。
 * @param iLS           [輸入] 擴展集索引，用於確定讀取哪個 H_BG 檔案。
 * @param k_b           [輸入] 實際使用的基礎圖資訊塊列數。此參數是實現 BG2 縮短碼的關鍵。
 * @return int          成功返回 0，失敗返回 -1。
 */
int init_alist_from_basegraph(alist *A, int bg_choice, int Zc, int iLS, int k_b)
{
    printf("[ALIST_INIT] Initializing alist structure for BG=%d, Zc=%d, iLS=%d, Kb=%d...\n", bg_choice, Zc, iLS, k_b);

    // --- 步驟 1. 設置核心參數 ---
    // 將所有傳入的核心參數保存到 alist 結構體中，以供後續模組使用。
    A->bg_choice = bg_choice;
    A->z_c = Zc;
    A->iLS = iLS;
    A->k_b = k_b;

    const int m_bg = (bg_choice == 1) ? BG1_ROWS : BG2_ROWS;
    const int n_bg = (bg_choice == 1) ? BG1_COLS : BG2_COLS;

    // 計算提升後(lifted)的矩陣維度
    A->m = m_bg * Zc; // 總行數 (校驗節點總數, M = m_bg * Zc)。
    A->n = n_bg * Zc; // 總列數 (變數節點總數, N = n_bg * Zc)，即碼字長度。
    A->k = k_b * Zc;  // 編碼器內部處理的資訊位長度 (K = Kb * Zc)，包含因縮短(shortening)而產生的<NULL>填充位元。

    // --- 步驟 2. 從檔案讀取基礎圖移位值矩陣 H_BG ---
    char bg_filename[FILENAME_BUFFER_SIZE];
    int len = snprintf(bg_filename, sizeof(bg_filename), "%s/NR_%d_%d.txt", BASEGRAPH_DIR, bg_choice, iLS);
    if (len < 0 || (size_t)len >= sizeof(bg_filename))
    {
        fprintf(stderr, "[ERROR] Failed to construct base graph filename (snprintf overflow).\n");
        goto cleanup;
    }
    printf("[ALIST_INIT]   Step 1: Reading base graph exponent matrix from '%s'.\n", bg_filename);

    // 為 H_BG 分配記憶體
    int **H_BG = (int **)malloc((size_t)m_bg * sizeof(int *));
    if (!H_BG)
        goto cleanup;
    memset(H_BG, 0, (size_t)m_bg * sizeof(int *)); // 初始化指標陣列為NULL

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

    // 讀取檔案內容
    FILE *file = fopen(bg_filename, "r");
    if (!file)
    {
        fprintf(stderr, "[ERROR] Failed to open base graph file: %s.\n", bg_filename);
        goto cleanup;
    }
    int read_count = 0;
    for (int i = 0; i < m_bg; i++)
    {
        for (int j = 0; j < n_bg; j++)
        {
            if (fscanf(file, "%d", &H_BG[i][j]) == 1)
            {
                read_count++;
            }
        }
    }
    fclose(file);
    // 增加穩健性檢查，確保讀取了完整的矩陣
    if (read_count != m_bg * n_bg)
    {
        fprintf(stderr, "[ERROR] Incomplete read from base graph file: %s. Expected %d values, got %d.\n",
                bg_filename, m_bg * n_bg, read_count);
        goto cleanup;
    }

    // --- 步驟 3. 直接從 H_BG 推導 alist 拓撲 (第一遍遍歷: 計算節點度) ---
    printf("[ALIST_INIT]   Step 2: Calculating node degrees directly from base graph...\n");
    A->variable_deg = (int *)calloc(A->n, sizeof(int));
    A->check_deg = (int *)calloc(A->m, sizeof(int));
    if (!A->variable_deg || !A->check_deg)
        goto cleanup;

    A->total_connection = 0;
    // 根據標準，BG1 的最大資訊塊列數為 68-46=22，BG2 的最大資訊塊列數為 52-42=10。
    const int max_info_cols = (bg_choice == 1) ? (BG1_COLS - BG1_ROWS) : (BG2_COLS - BG2_ROWS);

    // 檢查是否需要進行縮短(Shortening)。此情況僅發生在BG2。
    if (bg_choice == 2 && k_b < max_info_cols)
    {
        printf("[ALIST_INIT]     > BG2 Shortening detected: Kb (%d) is less than max info columns (%d).\n", k_b, max_info_cols);
        printf("[ALIST_INIT]     > Columns %d to %d will be skipped during graph construction.\n", k_b, max_info_cols - 1);
    }

    for (int i = 0; i < m_bg; i++)
    {
        for (int j = 0; j < n_bg; j++)
        {
            // [關鍵標準實現：BG2 的縮短(Shortening)機制]
            // 如果當前列 j 屬於資訊部分 (j < max_info_cols)，但其索引大於等於實際使用的資訊塊列數 k_b，
            // 則跳過此列，不為其生成任何連接。這等效於從基礎圖中移除了這些列，從而實現了縮短碼。
            if (j < max_info_cols && j >= k_b)
            {
                continue;
            }

            // 如果移位值不為-1 (表示存在連接)
            if (H_BG[i][j] != -1)
            {
                // 一個基礎圖中的連接，在提升後會產生 Zc 條平行的邊。
                A->total_connection += Zc;
                for (int z = 0; z < Zc; z++)
                {
                    A->check_deg[i * Zc + z]++;
                    A->variable_deg[j * Zc + z]++;
                }
            }
        }
    }

    // 計算並儲存最大的行重和列重
    A->max_row_weight = 0;
    A->max_column_weight = 0;
    for (int i = 0; i < A->m; i++)
        if (A->check_deg[i] > A->max_row_weight)
            A->max_row_weight = A->check_deg[i];
    for (int i = 0; i < A->n; i++)
        if (A->variable_deg[i] > A->max_column_weight)
            A->max_column_weight = A->variable_deg[i];

    printf("[ALIST_INIT]   > Node degrees calculated. Total edges: %d, Max row weight: %d, Max col weight: %d.\n", A->total_connection, A->max_row_weight, A->max_column_weight);

    // --- 步驟 4. 依據節點度，為 alist 結構精確分配記憶體 ---
    printf("[ALIST_INIT]   Step 3: Allocating memory for adjacency lists...\n");
    double mem_alloc_size_mb = (double)((size_t)A->total_connection * (sizeof(int) * 2 + sizeof(EdgeInfo)) + (size_t)(A->m + A->n) * sizeof(int *) + (size_t)A->m * A->n * sizeof(int)) / (1024.0 * 1024.0);
    printf("[ALIST_INIT]     > Estimated memory for alist: %.2f MB\n", mem_alloc_size_mb);

    A->c_node_connected_index = (int **)malloc((size_t)A->m * sizeof(int *));
    A->v_node_connected_index = (int **)malloc((size_t)A->n * sizeof(int *));
    A->cv_to_edge = (int **)malloc((size_t)A->m * sizeof(int *));
    A->edge = (EdgeInfo *)malloc((size_t)A->total_connection * sizeof(EdgeInfo));
    if (!A->c_node_connected_index || !A->v_node_connected_index || !A->cv_to_edge || !A->edge)
        goto cleanup;

    memset(A->c_node_connected_index, 0, (size_t)A->m * sizeof(int *));
    memset(A->v_node_connected_index, 0, (size_t)A->n * sizeof(int *));
    memset(A->cv_to_edge, 0, (size_t)A->m * sizeof(int *));

    // 為每個節點的鄰接表分配精確大小的記憶體
    for (int i = 0; i < A->m; i++)
    {
        A->c_node_connected_index[i] = (int *)malloc((size_t)A->check_deg[i] * sizeof(int));
        A->cv_to_edge[i] = (int *)malloc((size_t)A->n * sizeof(int));
        if (!A->c_node_connected_index[i] || !A->cv_to_edge[i])
            goto cleanup;
        memset(A->cv_to_edge[i], -1, (size_t)A->n * sizeof(int)); // 初始化查找表為-1 (無邊)
    }
    for (int i = 0; i < A->n; i++)
    {
        A->v_node_connected_index[i] = (int *)malloc((size_t)A->variable_deg[i] * sizeof(int));
        if (!A->v_node_connected_index[i])
            goto cleanup;
    }

    // --- 步驟 5. 直接從 H_BG 推導 alist 拓撲 (第二遍遍歷: 填充鄰接表) ---
    printf("[ALIST_INIT]   Step 4: Building adjacency lists and lookup tables...\n");
    // 使用臨時計數器來追蹤每個節點鄰接表中已填充的位置
    int *c_deg_temp_counter = (int *)calloc(A->m, sizeof(int));
    int *v_deg_temp_counter = (int *)calloc(A->n, sizeof(int));
    if (!c_deg_temp_counter || !v_deg_temp_counter)
    {
        free(c_deg_temp_counter);
        free(v_deg_temp_counter);
        goto cleanup;
    }

    int edge_count = 0;
    for (int i = 0; i < m_bg; i++) // 遍歷基礎圖的行
    {
        for (int j = 0; j < n_bg; j++) // 遍歷基礎圖的列
        {
            // 再次應用縮短碼邏輯，確保填充鄰接表時也跳過這些列
            if (j < max_info_cols && j >= k_b)
            {
                continue;
            }

            int p_ij = A->H_BG[i][j]; // 獲取移位值
            if (p_ij != -1)
            {
                // 對於基底圖中的每個非-1元素，生成 Zc 條邊
                for (int z = 0; z < Zc; z++)
                {
                    // 計算提升後(lifted)的校驗節點和變數節點的實際索引
                    int c_node = i * Zc + z;
                    // 核心的 QC-LDPC 關係式：H_BG中(i,j)位置的連接，在提升後對應於 (i*Zc+z, j*Zc + (z+p_ij)%Zc) 的連接
                    int v_node = j * Zc + ((z + p_ij) % Zc);

                    // 填充鄰接表
                    A->c_node_connected_index[c_node][c_deg_temp_counter[c_node]++] = v_node;
                    A->v_node_connected_index[v_node][v_deg_temp_counter[v_node]++] = c_node;

                    // 填充邊資訊和快速查找表
                    A->edge[edge_count].c = c_node;
                    A->edge[edge_count].v = v_node;
                    A->cv_to_edge[c_node][v_node] = edge_count;

                    edge_count++;
                }
            }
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
 * @brief 釋放為 alist 結構體動態分配的所有相關記憶體。
 * @details 確保程式結束時不會發生記憶體洩漏，是穩健程式設計的必要部分。
 * @param A [輸入/輸出] 指向要釋放記憶體的 alist 結構體。
 */
void free_alist_memory(alist *A)
{
    if (!A)
        return;

    const int m_bg = (A->bg_choice == 1) ? BG1_ROWS : BG2_ROWS;

    // 按與分配相反的順序安全地釋放記憶體
    if (A->H_BG)
        free_2d_int_array(A->H_BG, m_bg);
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

    // 將所有指標設為 NULL 是良好的程式設計習慣，防止懸空指標 (dangling pointers)。
    memset(A, 0, sizeof(alist));
}

/**
 * @brief (PEXIT專用) 從檔案加載基圖矩陣。
 * @details 這是一個輕量級的數據加載器，專為PEXIT分析提供原始的基圖移位值矩陣，
 *          而不會像 init_alist_from_basegraph 那樣執行完整的圖提升和鄰接表構建。
 */
int **load_base_graph_matrix(int bg_choice, int iLS, int *m_bg_out, int *n_bg_out)
{
    printf("[BG_LOADER] Loading base graph matrix for BG=%d, iLS=%d...\n", bg_choice, iLS);

    // 步驟 1: 根據基圖選擇，確定矩陣維度
    const int m_bg = (bg_choice == 1) ? BG1_ROWS : BG2_ROWS;
    const int n_bg = (bg_choice == 1) ? BG1_COLS : BG2_COLS;
    *m_bg_out = m_bg;
    *n_bg_out = n_bg;

    // 步驟 2: 構造基圖檔名
    char bg_filename[FILENAME_BUFFER_SIZE];
    snprintf(bg_filename, sizeof(bg_filename), "%s/NR_%d_%d.txt", PROTOGRAPH_DIR, bg_choice, iLS);

    // 步驟 3: 打開檔案
    FILE *file = fopen(bg_filename, "r");
    if (!file)
    {
        fprintf(stderr, "[ERROR] Failed to open base graph file: %s.\n", bg_filename);
        return NULL;
    }

    // 步驟 4: 為二維陣列分配記憶體 (行指標)
    int **H_BG = (int **)malloc((size_t)m_bg * sizeof(int *));
    if (!H_BG)
    {
        fclose(file);
        fprintf(stderr, "[ERROR] Memory allocation failed for H_BG row pointers.\n");
        return NULL;
    }
    memset(H_BG, 0, (size_t)m_bg * sizeof(int *));

    // 步驟 5: 循環為每一行分配記憶體，並提供完善的錯誤回滾機制
    for (int i = 0; i < m_bg; i++)
    {
        H_BG[i] = (int *)malloc((size_t)n_bg * sizeof(int));
        if (!H_BG[i])
        {
            fprintf(stderr, "[ERROR] Memory allocation failed for H_BG row %d.\n", i);
            // [關鍵] 錯誤處理：如果中途失敗，釋放所有已成功分配的部分
            free_2d_int_array(H_BG, i);
            fclose(file);
            return NULL;
        }
    }

    // 步驟 6: 從檔案讀取數據到矩陣中
    int read_count = 0;
    for (int i = 0; i < m_bg; i++)
    {
        for (int j = 0; j < n_bg; j++)
        {
            if (fscanf(file, "%d", &H_BG[i][j]) == 1)
            {
                read_count++;
            }
        }
    }
    fclose(file);

    // 步驟 7: 驗證讀取到的數據數量是否完整
    if (read_count != m_bg * n_bg)
    {
        fprintf(stderr, "[ERROR] Incomplete read from base graph file: %s. Expected %d values, got %d.\n", bg_filename, m_bg * n_bg, read_count);
        free_2d_int_array(H_BG, m_bg);
        return NULL;
    }

    printf("[BG_LOADER]   Base graph matrix loaded successfully (%d rows, %d cols).\n", m_bg, n_bg);
    return H_BG;
}

/**
 * @brief (PEXIT專用) 釋放由 load_base_graph_matrix 分配的基圖矩陣記憶體。
 */
void free_base_graph_matrix(int **H_BG, int m_bg)
{
    if (H_BG)
    {
        free_2d_int_array(H_BG, m_bg);
    }
}

#endif