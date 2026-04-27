#include <stdio.h>
#include <stdbool.h>
#include <assert.h>
#include "header.h" // 包含所有專案頭文件

// --- 測試輔助函式原型 ---
bool run_test_case(int bg, int kb, int zc, int ils, int *pass_count, int *fail_count);
long calculate_expected_connections(int **h_bg, int m_bg, int n_bg, int max_info_cols, int kb, int zc);
int calculate_expected_var_deg(int **h_bg, int col_idx, int m_bg, int max_info_cols, int kb);

/**
 * @brief 測試程序主入口
 */
int main()
{
    printf("=========================================================\n");
    printf("=== Comprehensive Test for graph_info.h Initializer ===\n");
    printf("===    (Testing ALL 51 standard Zc values)          ===\n");
    printf("=========================================================\n\n");

    int total_tests = 0;
    int total_passed = 0;
    int total_failed = 0;

    // 遍歷所有 iLS 集合
    for (int ils = 0; ils < 8; ++ils)
    {
        // 遍歷該集合中的所有 Zc 值
        for (int j = 0; LIFTING_SETS[ils][j] != -1; ++j)
        {
            int zc = LIFTING_SETS[ils][j];

            // --- 測試 BG1 ---
            total_tests++;
            if (!run_test_case(1, 22, zc, ils, &total_passed, &total_failed))
            {
                // 如果一個案例失敗，可以選擇立即終止以方便除錯
                // goto summary;
            }

            // --- 測試 BG2 (所有 Kb 情況) ---
            int bg2_kbs[] = {10, 9, 8, 6};
            for (int k_idx = 0; k_idx < 4; ++k_idx)
            {
                int kb = bg2_kbs[k_idx];
                total_tests++;
                if (!run_test_case(2, kb, zc, ils, &total_passed, &total_failed))
                {
                    // goto summary;
                }
            }
        }
    }

    // summary: // 如果需要提前終止，可以跳轉到此處
    printf("\n====================================================\n");
    printf("===            Comprehensive Test Summary        ===\n");
    printf("====================================================\n");
    printf("Total test configurations executed: %d\n", total_tests);
    printf("Tests passed:                     %d\n", total_passed);
    printf("Tests failed:                     %d\n", total_failed);

    if (total_failed == 0)
    {
        printf("\nResult: ALL %d TEST CONFIGURATIONS PASSED SUCCESSFULLY!\n", total_tests);
    }
    else
    {
        printf("\nResult: %d TEST CONFIGURATION(S) FAILED!\n", total_failed);
    }
    printf("====================================================\n");

    return (total_failed == 0) ? 0 : 1;
}

/**
 * @brief 執行單個測試案例並驗證 alist 結構的所有關鍵部分。
 * @return bool - 如果所有檢查項都通過，返回 true；否則返回 false。
 */
bool run_test_case(int bg, int kb, int zc, int ils, int *pass_count, int *fail_count)
{
    printf("\n--- Running Test: BG=%d, Kb=%d, Zc=%d, iLS=%d ---\n", bg, kb, zc, ils);
    alist A = {0};
    bool is_current_test_ok = true;

    if (init_alist_from_basegraph(&A, bg, zc, ils, kb) != 0)
    {
        printf("    [FAIL] init_alist_from_basegraph() returned an error. Check if BG/NR_%d_%d.txt exists and is correct.\n", bg, ils);
        (*fail_count)++;
        return false;
    }

    // --- 獨立計算期望值 ---
    const int m_bg = (bg == 1) ? BG1_ROWS : BG2_ROWS;
    const int n_bg = (bg == 1) ? BG1_COLS : BG2_COLS;
    const int max_info_cols = (bg == 1) ? (BG1_COLS - BG1_ROWS) : (BG2_COLS - BG2_ROWS);

    // 驗證 1: 總邊數
    long expected_connections = calculate_expected_connections(A.H_BG, m_bg, n_bg, max_info_cols, kb, zc);
    if (A.total_connection != expected_connections)
    {
        printf("    [FAIL] Total Connections: Expected %ld, but got %d\n", expected_connections, A.total_connection);
        is_current_test_ok = false;
    }

    // 驗證 2: 節點度總和
    long sum_check_deg = 0, sum_var_deg = 0;
    for (int i = 0; i < A.m; i++)
        sum_check_deg += A.check_deg[i];
    for (int i = 0; i < A.n; i++)
        sum_var_deg += A.variable_deg[i];
    if (sum_check_deg != A.total_connection || sum_var_deg != A.total_connection)
    {
        printf("    [FAIL] Sum of Degrees: check_deg=%ld, var_deg=%ld. Both should be %d.\n", sum_check_deg, sum_var_deg, A.total_connection);
        is_current_test_ok = false;
    }

    // 驗證 3: BG2 縮短碼節點度
    if (bg == 2 && kb < max_info_cols)
    {
        // 檢查被縮短的第一個節點塊的度是否為 0
        if (A.variable_deg[kb * zc] != 0)
        {
            printf("    [FAIL] Shortened Node Degree: VarNode at base column %d should have degree 0, but got %d.\n", kb, A.variable_deg[kb * zc]);
            is_current_test_ok = false;
        }
    }

    // 如果所有檢查都通過，則只打印一個簡潔的通過信息
    if (is_current_test_ok)
    {
        printf("    [PASS] All checks passed for this configuration.\n");
        (*pass_count)++;
    }
    else
    {
        (*fail_count)++;
    }

    free_alist_memory(&A);
    return is_current_test_ok;
}

// --- 以下為與之前相同的輔助函式 ---

long calculate_expected_connections(int **h_bg, int m_bg, int n_bg, int max_info_cols, int kb, int zc)
{
    long non_zero_count = 0;
    for (int i = 0; i < m_bg; i++)
    {
        for (int j = 0; j < n_bg; j++)
        {
            if (j < max_info_cols && j >= kb)
                continue;
            if (h_bg[i][j] != -1)
            {
                non_zero_count++;
            }
        }
    }
    return non_zero_count * zc;
}

int calculate_expected_var_deg(int **h_bg, int col_idx, int m_bg, int max_info_cols, int kb)
{
    if (col_idx < max_info_cols && col_idx >= kb)
        return 0;

    int deg = 0;
    for (int i = 0; i < m_bg; i++)
    {
        if (h_bg[i][col_idx] != -1)
        {
            deg++;
        }
    }
    return deg;
}