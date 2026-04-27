#ifndef ENCODER_H
#define ENCODER_H

#include <math.h>
#include <string.h>
#include "header.h"

/**
 * @brief (內部輔助函式) 對一個長度為 Zc 的位元塊進行循環左移。
 * @details 這是 QC-LDPC 編碼中的核心運算單元，對應於校驗矩陣 H 中移位值為 P 的循環置換矩陣與一個向量的乘法。
 *          此處的 `shift` 值直接來自 H_BG 表格，代表循環置換的位移量。
 * @param dst   [輸出] 儲存移位後結果的緩衝區。
 * @param src   [輸入] 原始數據塊。
 * @param Zc    [輸入] 塊大小 (擴展因子)。
 * @param shift [輸入] 左移的位數。若為 -1，則對應於 H_BG 中的全零子矩陣，輸出全零塊。
 */
static inline void cyclic_left_shift_block(int *dst, const int *src, int Zc, int shift)
{
    // 處理 H_BG 中的 -1 (零矩陣)，直接輸出全零
    if (shift < 0)
    {
        memset(dst, 0, (size_t)Zc * sizeof(int));
        return;
    }
    // 確保移位值在有效範圍內
    int safe_shift = shift % Zc;
    // 執行循環移位
    for (int i = 0; i < Zc; ++i)
    {
        dst[i] = src[(i + safe_shift) % Zc];
    }
}
/**
 * @brief (內部輔助函式) 對兩個長度為 Zc 的位元塊進行異或(XOR)操作。
 * @details 這是 GF(2) 域上的加法實現，對應於矩陣運算中的加法。
 *          在數學上，此函式實現了 a = a + b 的操作。
 * @param a [輸入/輸出] 第一個塊，運算結果將存儲於此。
 * @param b [輸入] 第二個塊。
 * @param Zc [輸入] 塊大小。
 */
static inline void xor_blocks(int *a, const int *b, int Zc)
{
    for (int i = 0; i < Zc; ++i)
    {
        a[i] ^= b[i];
    }
}

// =====================================================================================
// --- 核心函式實現 (Core Function Implementations) ---
// =====================================================================================

/**
 * @brief 對指定的資訊位元序列進行高效 LDPC 編碼 (通用於 BG1 和 BG2)。
 *          演算法核心是將校驗矩陣 H 分解為 H = [A B 0; C1 C2 I]，並分步求解方程 H*c^T = 0。
 *          1. 先求解 A*s^T + B*pa^T = 0，得到第一部分校驗位元 pa。
 *          2. 再求解 C1*s^T + C2*pa^T + Ipc^T = 0，得到第二部分校驗位元 pc。
 *          此實現包含了對所有標準中定義的特殊 B 矩陣結構的精確求解邏輯。
 * @param A                 [輸入] 指向已初始化的 alist 結構體，描述了碼的拓撲和參數。
 * @param info_bits_padded  [輸入] 資訊位元序列，長度必須為 K = Kb * Zc，已包含 <NULL> 填充位。
 * @param codeword_out      [輸出] 用於存放輸出的完整碼字 (資訊位 + 校驗位) 的緩衝區，長度應為 N。
 * @return int              成功返回 0，失敗返回 -1。
 */
int ldpc_encode(const alist *A, const int *info_bits_padded, int *codeword_out)
{
    // --- 0. 參數初始化與有效性檢查 ---
    if (!A || !info_bits_padded || !codeword_out)
    {
        fprintf(stderr, "[ERROR][ENCODER] Null pointer provided to ldpc_encode.\n");
        return -1;
    }

    const int Zc = A->z_c;
    const int Kb = A->k_b;
    const int K = A->k;
    const int mb = A->m / Zc;
    const int num_core_parity_blocks = 4;
    const int max_info_cols = (A->bg_choice == 1) ? (BG1_COLS - BG1_ROWS) : (BG2_COLS - BG2_ROWS);
    const int full_k = max_info_cols * Zc;

    // --- 1. 準備資訊位元 (系統位元 s) ---
    // 系統位元 s 直接存放在輸出碼字緩衝區的前 K (或 full_k) 個位置。
    int *s = codeword_out;
    // 將外部傳入的、已填充的資訊位元複製到輸出緩衝區
    memcpy(s, info_bits_padded, (size_t)K * sizeof(int));
    // 對於 BG2 縮短碼，被縮短掉的資訊位元在編碼時視為全零
    if (K < full_k)
    {
        memset(s + K, 0, (size_t)(full_k - K) * sizeof(int));
    }

    // --- 為大型陣列在堆上分配記憶體 ---
    int *lambda_flat = (int *)calloc((size_t)num_core_parity_blocks * Zc, sizeof(int));
    int *p_core_flat = (int *)calloc((size_t)num_core_parity_blocks * Zc, sizeof(int));
    int *temp_shifted_block = (int *)malloc((size_t)Zc * sizeof(int));
    int *temp_buffer = (int *)malloc((size_t)Zc * sizeof(int));

    if (!lambda_flat || !p_core_flat || !temp_shifted_block || !temp_buffer)
    {
        fprintf(stderr, "[ERROR][ENCODER] Memory allocation failed for internal buffers.\n");
        free(lambda_flat);
        free(p_core_flat);
        free(temp_shifted_block);
        free(temp_buffer);
        return -1;
    }

    // --- 2. 計算中間向量 λ = A * s^T ---
    // 計算 λ_i = Σ_{j=0}^{Kb-1} (A_{i,j} * s_j) for i=0,1,2,3
    for (int row = 0; row < num_core_parity_blocks; ++row)
    {
        int *lambda_row = lambda_flat + row * Zc;
        for (int col = 0; col < Kb; ++col)
        {
            int shift = A->H_BG[row][col];
            // 如果移位值不為-1 (即非零矩陣)
            if (shift != -1)
            {
                // 對應的資訊位元子塊 s_j 進行循環移位
                cyclic_left_shift_block(temp_shifted_block, s + col * Zc, Zc, shift);
                // 將移位結果異或累加到 lambda_i 中
                xor_blocks(lambda_row, temp_shifted_block, Zc);
            }
        }
    }

    // --- 3. 計算核心校驗位元 p_core (對應論文中的 pa) ---
    int *p_core_0 = p_core_flat + 0 * Zc;
    int *p_core_1 = p_core_flat + 1 * Zc;
    int *p_core_2 = p_core_flat + 2 * Zc;
    int *p_core_3 = p_core_flat + 3 * Zc;
    int *lambda_0 = lambda_flat + 0 * Zc;
    int *lambda_1 = lambda_flat + 1 * Zc;
    int *lambda_2 = lambda_flat + 2 * Zc;
    int *lambda_3 = lambda_flat + 3 * Zc;

    // 根據 BG 和 iLS 選擇正確的求解策略
    if (A->bg_choice == 1 && A->iLS == 6)
    {
        // --- (BG1, iLS=6 特殊情況) ---
        //   B = [ P(0)   P(0)   0      0    ]
        //       [ P(105) P(0)   P(0)   0    ]
        //       [ 0      0      P(0)   P(0) ]
        //       [ P(0)   0      0      P(0) ]
        // --- 最終解 ---
        //   pa1 = P(-105) * (λ1 + λ2 + λ3 + λ4)
        //   pa2 = λ1 + pa1
        //   pa4 = λ4 + pa1
        //   pa3 = λ3 + pa4
        // --- 程式碼實現 ---
        printf("[ENCODER] Using specific solver for BG1, iLS=6.\n");
        int shift_105 = 105 % Zc;
        int inv_shift_105 = (Zc - shift_105) % Zc;
        for (int k = 0; k < Zc; ++k)
            temp_shifted_block[k] = lambda_0[k] ^ lambda_1[k] ^ lambda_2[k] ^ lambda_3[k];
        cyclic_left_shift_block(p_core_0, temp_shifted_block, Zc, inv_shift_105);
        memcpy(p_core_1, p_core_0, (size_t)Zc * sizeof(int));
        xor_blocks(p_core_1, lambda_0, Zc);
        memcpy(p_core_3, p_core_0, (size_t)Zc * sizeof(int));
        xor_blocks(p_core_3, lambda_3, Zc);
        memcpy(p_core_2, p_core_3, (size_t)Zc * sizeof(int));
        xor_blocks(p_core_2, lambda_2, Zc);
    }
    else if (A->bg_choice == 2 && (A->iLS == 3 || A->iLS == 7))
    {
        // --- (BG2, iLS=3, 7 特殊情況) ---
        //   B = [ P(1)   P(0)   0      0    ]
        //       [ 0      P(0)   P(0)   0    ]
        //       [ P(0)   0      P(0)   P(0) ]
        //       [ P(1)   0      0      P(0) ]
        //   P(1)pa1 + pa2                     = λ1
        //             pa2 + pa3               = λ2
        //                   pa3 + pa4         = λ3
        //   P(1)pa1 +             pa4         = λ4
        // --- 最終解 ---
        //   pa1 = λ1 + λ2 + λ3 + λ4
        //   pa2 = λ1 + P(1)pa1
        //   pa3 = λ2 + pa2
        //   pa4 = λ4 + P(1)pa1
        // --- 程式碼實現 ---
        printf("[ENCODER] Using specific solver for BG2, iLS=%d.\n", A->iLS);
        // 計算 pa1 (p_core_0)
        for (int k = 0; k < Zc; ++k)
            p_core_0[k] = lambda_0[k] ^ lambda_1[k] ^ lambda_2[k] ^ lambda_3[k];
        cyclic_left_shift_block(temp_shifted_block, p_core_0, Zc, 1);
        // 計算 pa2 (p_core_1)
        for (int k = 0; k < Zc; ++k)
            p_core_1[k] = lambda_0[k] ^ temp_shifted_block[k];
        // 計算 pa3 (p_core_2)
        for (int k = 0; k < Zc; ++k)
            p_core_2[k] = lambda_1[k] ^ p_core_1[k];
        // 計算 pa4 (p_core_3)
        for (int k = 0; k < Zc; ++k)
            p_core_3[k] = lambda_3[k] ^ temp_shifted_block[k];
    }
    else // 所有常規雙對角結構的情況
    {
        if (A->bg_choice == 1)
        {
            // --- (BG1, 常規情況) ---
            //   P(1)pa1 + pa2             = λ1
            //   pa1     + pa2 + pa3       = λ2
            //                   pa3 + pa4 = λ3
            //   P(1)pa1             + pa4 = λ4
            // --- 最終解 ---
            //   pa1 = λ1 + λ2 + λ3 + λ4
            //   pa2 = λ1 + P(1)pa1
            //   pa4 = λ4 + P(1)pa1
            //   pa3 = λ3 + pa4
            // 計算 pa1 (p_core_0)
            for (int k = 0; k < Zc; ++k)
                p_core_0[k] = lambda_0[k] ^ lambda_1[k] ^ lambda_2[k] ^ lambda_3[k];
            cyclic_left_shift_block(temp_shifted_block, p_core_0, Zc, 1);
            // 計算 pa2 (p_core_1) pa4 (p_core_3)
            for (int k = 0; k < Zc; ++k)
            {
                p_core_1[k] = lambda_0[k] ^ temp_shifted_block[k];
                p_core_3[k] = lambda_3[k] ^ temp_shifted_block[k];
            }
            // 計算 pa3 (p_core_2)
            for (int k = 0; k < Zc; ++k)
                p_core_2[k] = lambda_2[k] ^ p_core_3[k];
        }
        else // BG2 (常規情況)
        {
            // --- 推導過程 (BG2, 常規情況) ---
            // 對於 BG2 的常規雙對角結構 B 矩陣，求解的方程組是：
            //   pa1     + pa2             = λ1
            //             pa2 + pa3       = λ2
            //   P(1)pa1       + pa3 + pa4 = λ3
            //   pa1 +                 pa4 = λ4
            // --- 最終解 ---
            //   pa1 = P(-1) * (λ1 + λ2 + λ3 + λ4)
            //   pa2 = λ1 + pa1
            //   pa3 = λ2 + pa2
            //   pa4 = λ4 + pa1
            // --- 程式碼實現 ---
            // 計算 pa1 (p_core_0)
            for (int k = 0; k < Zc; ++k)
                temp_shifted_block[k] = lambda_0[k] ^ lambda_1[k] ^ lambda_2[k] ^ lambda_3[k];
            cyclic_left_shift_block(p_core_0, temp_shifted_block, Zc, Zc - 1);
            // 計算 pa2 (p_core_1)
            for (int k = 0; k < Zc; ++k)
                p_core_1[k] = lambda_0[k] ^ p_core_0[k];
            // 計算 pa3 (p_core_2)
            for (int k = 0; k < Zc; ++k)
                p_core_2[k] = lambda_1[k] ^ p_core_1[k];
            // 計算 pa4 (p_core_3)
            for (int k = 0; k < Zc; ++k)
                p_core_3[k] = lambda_3[k] ^ p_core_0[k];
        }
    }

    // 將計算出的核心校驗位元複製到輸出碼字的對應位置
    memcpy(&codeword_out[full_k], p_core_flat, (size_t)num_core_parity_blocks * Zc * sizeof(int));

    // --- 4. 計算附加校驗位元 p_add (論文中的 pc) ---
    // 這是編碼的第二步。
    // 由於 H 矩陣的右下角 I 是單位陣，pc 的每一塊都可以獨立並行計算。
    // pc_i^T = C1_i * s^T + C2_i * pa^T
    //      = (Σ_{j=0}^{Kb-1} C1_{i,j}*s_j) + (Σ_{j=0}^{3} C2_{i,j}*pa_j)
    // 其中 C1 是 H 矩陣的左下部分，C2 是 H 矩陣的中下部分。
    int *p_add = &codeword_out[full_k + num_core_parity_blocks * Zc];
    for (int row = num_core_parity_blocks; row < mb; ++row)
    {
        int *p_add_row = p_add + (row - num_core_parity_blocks) * Zc;
        memset(p_add_row, 0, (size_t)Zc * sizeof(int));
        // 計算 C1*s^T 部分: Σ_{j=0}^{Kb-1} (C1_{i,j}*s_j)
        for (int col = 0; col < Kb; ++col)
        {
            int shift = A->H_BG[row][col];
            if (shift != -1)
            {
                cyclic_left_shift_block(temp_shifted_block, s + col * Zc, Zc, shift);
                xor_blocks(p_add_row, temp_shifted_block, Zc);
            }
        }
        // 計算 C2*pa^T 部分 (在標準中 C2 即為 D 矩陣): Σ_{j=0}^{3} (C2_{i,j}*pa_j)
        for (int col = 0; col < num_core_parity_blocks; ++col)
        {
            int shift = A->H_BG[row][max_info_cols + col];
            if (shift != -1)
            {
                cyclic_left_shift_block(temp_shifted_block, p_core_flat + col * Zc, Zc, shift);
                xor_blocks(p_add_row, temp_shifted_block, Zc);
            }
        }
    }

    // --- 5. 釋放記憶體 ---
    free(lambda_flat);
    free(p_core_flat);
    free(temp_shifted_block);
    free(temp_buffer);

    return 0;
}
/**
 * @brief 驗證一個LDPC碼字是否有效。
 * @details 此函式透過計算校驗子(Syndrome) H * c^T 來進行驗證。
 *          根據LDPC碼的定義，一個有效的碼字 c 必須滿足 H * c^T = 0。
 *          如果計算結果的任何一位不為零，則碼字無效。
 * @param A             [輸入] 指向已初始化的 alist 結構體，其中包含了圖的連接資訊。
 * @param codeword_in   [輸入] 指向待驗證的完整碼字，長度為 N。
 * @return int          返回校驗子中不為零的元素數量。如果為 0，則碼字有效。
 */
int verify_ldpc_codeword(const alist *A, const int *codeword_in)
{
    if (!A || !codeword_in)
        return -1;
    int syndrome_errors = 0;
    // 遍歷所有校驗節點 (H矩陣的每一行)
    for (int i = 0; i < A->m; ++i)
    {
        int check_sum = 0;
        // 將該校驗節點連接的所有變數節點的值進行異或求和
        for (int j = 0; j < A->check_deg[i]; j++)
        {
            int v_node_idx = A->c_node_connected_index[i][j];
            check_sum ^= codeword_in[v_node_idx];
        }
        // 如果任何一個校驗方程的結果不為0，則存在錯誤
        if (check_sum != 0)
        {
            syndrome_errors++;
        }
    }
    if (syndrome_errors > 0)
    {
        fprintf(stderr, "[VERIFY] FAILED: Codeword verification failed. Found %d syndrome errors.\n", syndrome_errors);
    }
    else
    {
        printf("[VERIFY] PASSED: Codeword is valid (syndrome is all-zero).\n");
    }
    return syndrome_errors;
}

#endif