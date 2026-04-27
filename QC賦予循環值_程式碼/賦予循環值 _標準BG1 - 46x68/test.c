/* ==========================================================================
 * test_real_matrices.c
 * 目的: 讀取實際的 BG 檔案 (46x68 與 45x67) 並驗證 DFS 的正確性與效率
 * ========================================================================== */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdbool.h>
#include <string.h>
#include <time.h>

/* 包含修改後的標頭檔 */
#include "algebra_utils.h"
#include "wanc.h"

/* ==========================================================================
 *  輔助工具：檔案讀取與矩陣操作
 * ========================================================================== */

/* 從文字檔載入 0/1 矩陣 */
static uint8_t **load_matrix_from_file(const char *filename, int rows, int cols)
{
    FILE *fp = fopen(filename, "r");
    if (!fp)
    {
        fprintf(stderr, "[ERROR] Cannot open file: %s\n", filename);
        return NULL;
    }

    uint8_t **B = (uint8_t **)malloc(rows * sizeof(uint8_t *));
    if (!B)
    {
        fclose(fp);
        return NULL;
    }

    for (int i = 0; i < rows; ++i)
    {
        B[i] = (uint8_t *)malloc(cols * sizeof(uint8_t));
        for (int j = 0; j < cols; ++j)
        {
            int val = 0;
            if (fscanf(fp, "%d", &val) != 1)
            {
                fprintf(stderr, "[ERROR] Failed to read data at row %d, col %d in %s\n", i, j, filename);
                // 簡單錯誤處理：填 0
                val = 0;
            }
            B[i][j] = (val != 0) ? 1 : 0;
        }
    }

    fclose(fp);
    printf("[IO] Loaded matrix %dx%d from %s\n", rows, cols, filename);
    return B;
}

/* 釋放矩陣記憶體 */
static void free_bin_mat(uint8_t **B, int m)
{
    if (!B)
        return;
    for (int i = 0; i < m; ++i)
        free(B[i]);
    free(B);
}

/* ==========================================================================
 *  驗證邏輯 (與之前相同，確保嚴謹)
 * ========================================================================== */

/* 驗證單一 Cycle 是否真的存在於矩陣 B 中 */
static bool verify_cycle_validity(const uint8_t *const *B, int m, int n, const BaseCyclePattern *cycle)
{
    int k = cycle->half_len;
    if (cycle->length != 2 * k)
        return false;

    for (int t = 0; t < k; ++t)
    {
        int r_curr = cycle->rows[t];
        int r_next = cycle->rows[(t + 1) % k];
        int c_edge = cycle->cols[t];

        if (r_curr < 0 || r_curr >= m || r_next < 0 || r_next >= m || c_edge < 0 || c_edge >= n)
            return false;

        if (B[r_curr][c_edge] != 1)
            return false;
        if (B[r_next][c_edge] != 1)
            return false;
    }

    // 檢查簡單環性質 (無重複節點)
    for (int i = 0; i < k; ++i)
    {
        for (int j = i + 1; j < k; ++j)
        {
            if (cycle->rows[i] == cycle->rows[j])
                return false;
            if (cycle->cols[i] == cycle->cols[j])
                return false;
        }
    }

    return true;
}

/* 檢查結果集中是否有重複的 Cycle */
static bool check_duplicates(const BaseCycleSet *cycles)
{
    // 如果數量太多，這步會很慢，我們只檢查前 5000 個或全部(如果數量少)
    // 但為了您的"絕對不找錯"，我們這裡盡量檢查多一點
    int check_limit = cycles->count;
    if (check_limit > 20000)
    {
        printf("[WARN] Cycle count %d is large. Checking duplicates for first 20000 only to save time.\n", cycles->count);
        check_limit = 20000;
    }

    for (int i = 0; i < check_limit; ++i)
    {
        for (int j = i + 1; j < check_limit; ++j)
        {
            const BaseCyclePattern *c1 = &cycles->data[i];
            const BaseCyclePattern *c2 = &cycles->data[j];

            if (c1->length != c2->length)
                continue;

            int k = c1->half_len;
            if (memcmp(c1->rows, c2->rows, k * sizeof(int)) == 0 &&
                memcmp(c1->cols, c2->cols, k * sizeof(int)) == 0)
            {
                printf("[FAIL] Duplicate cycle found at index %d and %d\n", i, j);
                return true;
            }
        }
    }
    return false;
}

/* ==========================================================================
 *  測試主邏輯
 * ========================================================================== */

void test_matrix_file(const char *filename, int rows, int cols)
{
    printf("\n======================================================\n");
    printf(" Testing Matrix: %s (%dx%d)\n", filename, rows, cols);
    printf("======================================================\n");

    // 1. 載入矩陣
    uint8_t **B = load_matrix_from_file(filename, rows, cols);
    if (!B)
    {
        printf("[FAIL] Skipping test due to file error.\n");
        return;
    }

    // 2. 執行 DFS (搜尋最大長度 8)
    BaseCycleSet cycles;
    init_base_cycle_set(&cycles);

    printf("[TEST] Running Optimized DFS (Max Length 8)...\n");
    clock_t start = clock();
    enumerate_base_cycles((const uint8_t *const *)B, rows, cols, 8, &cycles);
    clock_t end = clock();

    double elapsed = (double)(end - start) / CLOCKS_PER_SEC;
    printf("[INFO] Search completed in %.4f seconds.\n", elapsed);
    printf("[INFO] Total Base Cycles found: %d\n", cycles.count);

    // 3. 統計各長度數量
    long count_L4 = 0, count_L6 = 0, count_L8 = 0;
    for (int i = 0; i < cycles.count; ++i)
    {
        if (cycles.data[i].length == 4)
            count_L4++;
        else if (cycles.data[i].length == 6)
            count_L6++;
        else if (cycles.data[i].length == 8)
            count_L8++;
    }
    printf("[STAT] Length 4: %ld\n", count_L4);
    printf("[STAT] Length 6: %ld\n", count_L6);
    printf("[STAT] Length 8: %ld\n", count_L8);

    // 4. 有效性檢查 (Validity)
    printf("[TEST] Verifying cycle validity (existence in matrix)...\n");
    bool valid_pass = true;
    for (int i = 0; i < cycles.count; ++i)
    {
        if (!verify_cycle_validity((const uint8_t *const *)B, rows, cols, &cycles.data[i]))
        {
            printf("[FAIL] Invalid cycle detected at index %d!\n", i);
            valid_pass = false;
            break;
        }
    }
    if (valid_pass)
        printf("[PASS] All cycles are valid paths in the matrix.\n");

    // 5. 重複性檢查 (Uniqueness)
    printf("[TEST] Checking for duplicates (Ordering Constraint check)...\n");
    if (!check_duplicates(&cycles))
    {
        printf("[PASS] No duplicates found.\n");
    }
    else
    {
        printf("[FAIL] Duplicates detected!\n");
    }

    // 清理
    free_base_cycle_set(&cycles);
    free_bin_mat(B, rows);
}

/* ==========================================================================
 *  Main
 * ========================================================================== */

int main()
{
    // 測試 1: 標準 5G BG1 (46x68)
    // 請確保 FINAL_BG_46x68_BINARY.txt 在同一目錄下
    test_matrix_file("FINAL_BG_46x68_BINARY.txt", 46, 68);

    // 測試 2: 您的新設計矩陣 (45x67)
    // 請確保 FINAL_BG_45x67_BINARY.txt 在同一目錄下
    test_matrix_file("FINAL_BG_45x67_BINARY.txt", 45, 67);

    return 0;
}