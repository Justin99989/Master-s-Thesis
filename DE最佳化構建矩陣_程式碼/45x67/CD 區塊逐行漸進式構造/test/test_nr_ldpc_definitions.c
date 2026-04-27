#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>

// 包含核心頭文件，這會自動引入 nr_ldpc_definitions.h
#include "header.h"

// 測試案例的計數器
static int tests_run = 0;
static int tests_failed = 0;

/**
 * @brief 執行單個測試案例並報告結果。
 * @details 封裝了參數傳遞、函數調用、結果比較和日誌打印的完整流程。
 *
 * @param test_name 測試案例的描述性名稱。
 * @param K_prime 碼塊長度 (K')。
 * @param B 傳輸塊大小 (B)。
 * @param bg_choice 基礎圖選擇 (1 或 2)。
 * @param expected_Kb 預期的 Kb 值。
 * @param expected_Zc 預期的 Zc 值。
 * @param expected_iLS 預期的 iLS 值。
 * @param expect_fail 標誌，指示此測試案例是否預期會失敗(返回-1)。
 */
void run_test_case(const char *test_name, int K_prime, int B, int bg_choice,
                   int expected_Kb, int expected_Zc, int expected_iLS, bool expect_fail)
{
    tests_run++;
    int actual_Zc, actual_iLS, actual_Kb;

    printf("\n--- Running Test: %s ---\n", test_name);

    int ret = select_ldpc_parameters(K_prime, B, bg_choice, &actual_Zc, &actual_iLS, &actual_Kb);

    if (expect_fail)
    {
        if (ret == -1)
        {
            printf("[PASS] Function correctly returned an error as expected.\n");
        }
        else
        {
            printf("[FAIL] Function did NOT return an error as expected.\n");
            tests_failed++;
        }
        return;
    }

    if (ret != 0)
    {
        printf("[FAIL] Function returned an unexpected error.\n");
        tests_failed++;
        return;
    }

    bool pass = true;
    if (actual_Kb != expected_Kb)
    {
        printf("[FAIL] Kb mismatch. Expected: %d, Got: %d\n", expected_Kb, actual_Kb);
        pass = false;
    }
    if (actual_Zc != expected_Zc)
    {
        printf("[FAIL] Zc mismatch. Expected: %d, Got: %d\n", expected_Zc, actual_Zc);
        pass = false;
    }
    if (actual_iLS != expected_iLS)
    {
        printf("[FAIL] iLS mismatch. Expected: %d, Got: %d\n", expected_iLS, actual_iLS);
        pass = false;
    }

    if (pass)
    {
        printf("[PASS] All parameters match the expected values (Kb=%d, Zc=%d, iLS=%d).\n",
               expected_Kb, expected_Zc, expected_iLS);
    }
    else
    {
        tests_failed++;
    }
}

int main()
{
    printf("====================================================\n");
    printf("=== Testing nr_ldpc_definitions.h                  ===\n");
    printf("====================================================\n");

    // 測試案例 1: BG1 標準情況
    // Kb=22. Condition: 22*Zc >= 1000 => Zc >= 45.45. Smallest Zc is 48 from iLS=1.
    run_test_case("BG1 Standard Case", 1000, 5000, 1, 22, 48, 1, false);

    // 測試案例 2: BG2, Kb=6 (B <= 192)
    // Kb=6. Condition: 6*Zc >= 300 => Zc >= 50. Smallest Zc is 52 from iLS=6.
    run_test_case("BG2, Kb=6 Boundary (B=192)", 300, 192, 2, 6, 52, 6, false);

    // 測試案例 3: BG2, Kb=8 (192 < B <= 560)
    // Kb=8. Condition: 8*Zc >= 500 => Zc >= 62.5. Smallest Zc is 64 from iLS=0.
    run_test_case("BG2, Kb=8 Boundary (B=560)", 500, 560, 2, 8, 64, 0, false);

    // 測試案例 4: BG2, Kb=9 (560 < B <= 640)
    // Kb=9. Condition: 9*Zc >= 600 => Zc >= 66.67. Smallest Zc is 72 from iLS=4.
    run_test_case("BG2, Kb=9 Boundary (B=640)", 600, 640, 2, 9, 72, 4, false);

    // 測試案例 5: BG2, Kb=10 (B > 640)
    // Kb=10. Condition: 10*Zc >= 800 => Zc >= 80. Smallest Zc is 80 from iLS=2.
    run_test_case("BG2, Kb=10 Case (B=1000)", 800, 1000, 2, 10, 80, 2, false);

    // 測試案例 6: K' 精確邊界 (Kb * Zc == K')
    // Kb=22. K'=528. Condition: 22*Zc >= 528 => Zc >= 24. Smallest Zc is 24 from iLS=1.
    run_test_case("Exact K' Boundary Case", 528, 1000, 1, 22, 24, 1, false);

    // 測試案例 7: 錯誤處理 - K' 過大
    // Max Kb*Zc for BG1 = 22*384 = 8448. K'=8449 should fail.
    run_test_case("Error Case: K' too large", 8449, 8449, 1, 0, 0, 0, true);

    // 測試案例 8: 錯誤處理 - 無效的 BG 選擇
    run_test_case("Error Case: Invalid BG choice", 500, 1000, 3, 0, 0, 0, true);

    // --- 總結 ---
    printf("\n====================================================\n");
    printf("=== Test Summary                                 ===\n");
    printf("====================================================\n");
    if (tests_failed == 0)
    {
        printf("Result: ALL %d TESTS PASSED!\n", tests_run);
    }
    else
    {
        printf("Result: %d out of %d TESTS FAILED.\n", tests_failed, tests_run);
    }
    printf("====================================================\n");

    return (tests_failed > 0) ? 1 : 0;
}