#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include <assert.h>
#include <time.h>

#include "header.h"

// =====================================================================================
// --- 測試輔助函式 (Test Helper Functions) ---
// =====================================================================================

/**
 * @brief 執行單個 BG1 編碼器測試案例並將日誌寫入檔案。
 * @param log_fp        [輸入] 指向已開啟的日誌檔案指標。
 * @param iLS           [輸入] 正在測試的 Lifting Set Index。
 * @param Zc            [輸入] 正在測試的 Lifting Size。
 * @return bool         如果測試通過則返回 true，否則返回 false。
 */
bool run_bg1_encoder_test(FILE *log_fp, int iLS, int Zc)
{
    fprintf(log_fp, "\n--- Running Test: BG=1, Zc=%d, iLS=%d, Kb=22 ---\n", Zc, iLS);
    printf("Testing BG1 with Zc = %-3d, iLS = %d ... ", Zc, iLS);

    const int bg_choice = 1;
    const int Kb = 22;
    alist A = {0};

    // --- 1. 初始化 Alist 結構 ---
    if (init_alist_from_basegraph(&A, bg_choice, Zc, iLS, Kb) != 0)
    {
        fprintf(log_fp, "[FAIL] Alist initialization failed.\n");
        printf("FAILED (Alist Init)\n");
        return false;
    }
    fprintf(log_fp, "Alist initialized successfully. K=%d, N=%d\n", A.k, A.n);

    // --- 2. 準備隨機輸入數據 ---
    int *info_bits_padded = (int *)calloc(A.k, sizeof(int));
    if (!info_bits_padded)
    {
        fprintf(log_fp, "[FAIL] Malloc failed for info_bits_padded.\n");
        printf("FAILED (Malloc)\n");
        free_alist_memory(&A);
        return false;
    }

    // 為了測試，我們假設一個隨機長度的資訊塊
    int k_prime_len = A.k * (0.5 + (rand() / (double)RAND_MAX) * 0.45);
    int num_shortened = A.k - k_prime_len;

    for (int i = 0; i < num_shortened; ++i)
    {
        info_bits_padded[i] = (uniform_rand() < 0.5) ? 0 : 1;
    }
    for (int i = num_shortened; i < A.k; ++i)
    {
        info_bits_padded[i] = 0;
    }
    fprintf(log_fp, "Generated %d random info bits, padded to K=%d.\n", k_prime_len, A.k);

    // --- 3. 執行編碼 ---
    int *codeword = (int *)calloc(A.n, sizeof(int));
    if (!codeword)
    {
        fprintf(log_fp, "[FAIL] Malloc failed for codeword buffer.\n");
        printf("FAILED (Malloc)\n");
        free(info_bits_padded);
        free_alist_memory(&A);
        return false;
    }

    if (ldpc_encode(&A, info_bits_padded, codeword) != 0)
    {
        fprintf(log_fp, "[FAIL] ldpc_encode returned a non-zero error code.\n");
        printf("FAILED (Encode Error)\n");
        free(info_bits_padded);
        free(codeword);
        free_alist_memory(&A);
        return false;
    }

    // --- 4. 驗證碼字 ---
    int syndrome_errors = verify_ldpc_codeword(&A, codeword);

    // --- 5. 判斷結果與清理 ---
    free(info_bits_padded);
    free(codeword);
    free_alist_memory(&A);

    if (syndrome_errors == 0)
    {
        fprintf(log_fp, "[PASS] Codeword verified successfully (syndrome is all-zero).\n");
        printf("PASSED\n");
        return true;
    }
    else
    {
        fprintf(log_fp, "[FAIL] Verification FAILED with %d syndrome errors!\n", syndrome_errors);
        printf("FAILED (%d syndrome errors)\n", syndrome_errors);
        return false;
    }
}

int main(int argc, char *argv[])
{
    // 初始化隨機數種子
    srand((unsigned int)time(NULL));
    // 初始化 LDPC 函式庫可能需要的內部狀態（如果有的話）
    init_crc_lookup_tables();
    initialize_qam_maps();

    // --- 準備日誌檔案 ---
    FILE *log_file = fopen("test_encoder_bg1_log.txt", "w");
    if (!log_file)
    {
        fprintf(stderr, "Fatal: Could not open log file for writing.\n");
        return 1;
    }

    fprintf(log_file, "========================================================\n");
    fprintf(log_file, "======    Exhaustive Test for encoder.h (BG1)   ======\n");
    fprintf(log_file, "========================================================\n");
    time_t now = time(NULL);
    fprintf(log_file, "Test started on: %s", ctime(&now));

    printf("========================================================\n");
    printf("======    Exhaustive Test for encoder.h (BG1)   ======\n");
    printf("========================================================\n");
    printf("Detailed log will be saved to 'test_encoder_bg1_log.txt'\n\n");

    int tests_passed = 0;
    int total_tests = 0;

    // --- 遍歷所有 BG1 的 Zc 值 ---
    for (int i_ls = 0; i_ls < 8; ++i_ls)
    {
        for (int j = 0; LIFTING_SETS[i_ls][j] != -1; ++j)
        {
            int current_Zc = LIFTING_SETS[i_ls][j];
            total_tests++;
            if (run_bg1_encoder_test(log_file, i_ls, current_Zc))
            {
                tests_passed++;
            }
        }
    }

    // --- 最終總結 ---
    fprintf(log_file, "\n========================================================\n");
    fprintf(log_file, "======              Test Summary                  ======\n");
    fprintf(log_file, "========================================================\n");
    fprintf(log_file, ">>> Passed %d out of %d tests.\n", tests_passed, total_tests);

    printf("\n========================================================\n");
    printf("======              Test Summary                  ======\n");
    printf("========================================================\n");
    printf(">>> Passed %d out of %d tests.\n", tests_passed, total_tests);

    if (tests_passed == total_tests)
    {
        fprintf(log_file, ">>> All exhaustive tests for encoder.h (BG1) passed successfully!\n");
        printf(">>> All exhaustive tests for encoder.h (BG1) passed successfully!\n");
        fclose(log_file);
        return 0; // Success
    }
    else
    {
        fprintf(log_file, ">>> Some tests for encoder.h (BG1) FAILED! Please check the log.\n");
        fprintf(stderr, ">>> Some tests for encoder.h (BG1) FAILED! Please check 'test_encoder_bg1_log.txt' for details.\n");
        fclose(log_file);
        return 1; // Failure
    }
}