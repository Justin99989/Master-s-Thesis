/**
 * @file test_encoder.c
 * @brief 對 encoder.h 中 ldpc_encode 功能的獨立測試程序。
 * @details
 *  - 目的：嚴格且全面地驗證 ldpc_encode 函式的正確性，特別是對於所有基底圖結構和縮短碼情況。
 *  - 驗證方法：
 *    1. 為每個測試配置生成一個隨機的資訊位元序列。
 *    2. 呼叫 ldpc_encode 進行編碼。
 *    3. 呼叫 verify_ldpc_codeword 計算生成碼字的校驗子 (Syndrome)。
 *    4. 檢查校驗子是否全為零 (H * c^T == 0)。任何非零校驗子都表示編碼失敗。
 *  - 核心測試點：
 *    1. 完整覆蓋 BG1 和 BG2 的所有 Kb 組合。
 *    2. 完整覆蓋所有 8 個 iLS 集合，確保 B 矩陣的所有結構（包括特殊結構）都被測試到。
 *
 *  - 編譯指令 (假設所有 .h 文件在同一目錄):
 *    gcc -o test_encoder test_encoder.c -lm
 *
 *  - 執行前準備:
 *    1. 確保當前目錄下有一個名為 "BG" 的資料夾。
 *    2. 在 "BG" 資料夾中，必須包含所有 16 個基底圖檔案 (NR_1_0.txt 至 NR_2_7.txt)。
 */

#include <stdio.h>
#include <stdbool.h>
#include <assert.h>
#include "header.h" // 包含所有專案頭文件

// --- 測試輔助函式原型 ---
bool run_encoder_test_case(int bg, int kb, int zc, int ils, int *pass_count, int *fail_count);

/**
 * @brief 測試程序主入口
 */
int main()
{
    printf("====================================================\n");
    printf("===  Testing encoder.h LDPC Encoder Logic    ===\n");
    printf("====================================================\n\n");

    // 初始化模擬所需模組
    rand_init("test_encoder");

    int total_tests = 0;
    int total_passed = 0;
    int total_failed = 0;

    // --- 測試案例 ---
    // 從每個 iLS 集合中抽取一個代表性的 Zc 進行測試。
    // 選擇中等大小的 Zc 可以更好地代表一般情況。
    const int zc_samples[8] = {
        16, // iLS = 0
        24, // iLS = 1
        40, // iLS = 2
        28, // iLS = 3
        36, // iLS = 4
        44, // iLS = 5 (BG1 特殊結構)
        52, // iLS = 6
        60  // iLS = 7 (BG2 特殊結構)
    };

    // 遍歷所有 8 個 iLS 集合
    for (int ils = 0; ils < 8; ++ils)
    {
        int zc = zc_samples[ils];

        // --- 測試 BG1 (Kb=22) ---
        total_tests++;
        run_encoder_test_case(1, 22, zc, ils, &total_passed, &total_failed);

        // --- 測試 BG2 (所有 Kb 情況) ---
        int bg2_kbs[] = {10, 9, 8, 6};
        for (int k_idx = 0; k_idx < 4; ++k_idx)
        {
            int kb = bg2_kbs[k_idx];
            total_tests++;
            run_encoder_test_case(2, kb, zc, ils, &total_passed, &total_failed);
        }
    }

    // --- 總結 ---
    printf("\n====================================================\n");
    printf("===           Encoder Test Summary             ===\n");
    printf("====================================================\n");
    printf("Total test configurations executed: %d\n", total_tests);
    printf("Tests passed:                     %d\n", total_passed);
    printf("Tests failed:                     %d\n", total_failed);

    if (total_failed == 0)
    {
        printf("\nResult: ALL %d ENCODER TESTS PASSED SUCCESSFULLY!\n", total_tests);
        printf("The encoder correctly generates valid codewords for all tested BG/Kb/iLS combinations.\n");
    }
    else
    {
        printf("\nResult: %d ENCODER TEST(S) FAILED!\n", total_failed);
    }
    printf("====================================================\n");

    return (total_failed == 0) ? 0 : 1;
}

/**
 * @brief 執行單個編碼器測試案例：初始化alist -> 生成隨機數據 -> 編碼 -> 驗證校驗子。
 * @return bool - 如果驗證通過，返回 true；否則返回 false。
 */
bool run_encoder_test_case(int bg, int kb, int zc, int ils, int *pass_count, int *fail_count)
{
    printf("\n--- Running Encoder Test: BG=%d, Kb=%d, Zc=%d, iLS=%d ---\n", bg, kb, zc, ils);
    alist A = {0};
    bool is_current_test_ok = true;

    // 1. 初始化 alist 結構 (這是 encoder 的依賴)
    if (init_alist_from_basegraph(&A, bg, zc, ils, kb) != 0)
    {
        printf("    [FAIL] Pre-requisite failed: init_alist_from_basegraph() returned an error.\n");
        printf("           Please ensure 'BG/NR_%d_%d.txt' exists and is correctly formatted.\n", bg, ils);
        (*fail_count)++;
        return false;
    }

    // 2. 準備隨機資訊位元
    int *info_bits_padded = (int *)calloc(A.k, sizeof(int));
    // 雖然標準中 K' < K 時前面是填充<NULL>，但此處用隨機位元填充整個 K，
    // 可以更嚴格地測試 encoder 是否正確處理所有輸入位元。
    // encoder 內部會正確處理縮短碼，只使用前 Kb*Zc 個系統位元。
    for (int i = 0; i < A.k; ++i)
    {
        info_bits_padded[i] = (uniform_rand() < 0.5) ? 0 : 1;
    }

    // 3. 準備輸出緩衝區
    int *codeword_out = (int *)calloc(A.n, sizeof(int));

    if (!info_bits_padded || !codeword_out)
    {
        fprintf(stderr, "    [FAIL] Memory allocation failed for test buffers.\n");
        is_current_test_ok = false;
        goto cleanup;
    }

    // 4. 執行編碼
    printf("    [INFO] Encoding %d info bits into %d codeword bits...\n", A.k, A.n);
    if (ldpc_encode(&A, info_bits_padded, codeword_out) != 0)
    {
        printf("    [FAIL] ldpc_encode() returned an error.\n");
        is_current_test_ok = false;
        goto cleanup;
    }

    // 5. 驗證碼字
    printf("    [INFO] Verifying the generated codeword by calculating syndrome...\n");
    int syndrome_errors = verify_ldpc_codeword(&A, codeword_out);
    if (syndrome_errors == 0)
    {
        printf("    [PASS] Syndrome check passed. The codeword is valid.\n");
    }
    else
    {
        printf("    [FAIL] Syndrome check failed with %d errors. The codeword is invalid.\n", syndrome_errors);
        is_current_test_ok = false;
    }

cleanup:
    // 釋放資源
    free(info_bits_padded);
    free(codeword_out);
    free_alist_memory(&A);

    if (is_current_test_ok)
    {
        (*pass_count)++;
    }
    else
    {
        (*fail_count)++;
    }
    return is_current_test_ok;
}