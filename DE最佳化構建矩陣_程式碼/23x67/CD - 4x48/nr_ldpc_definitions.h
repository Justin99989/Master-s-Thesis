#ifndef NR_LDPC_DEFINITIONS_H
#define NR_LDPC_DEFINITIONS_H

#include <stdio.h>
#include <stdlib.h>
#include <limits.h>
#include <stdbool.h>
#include "header.h"

// =====================================================================================
// --- 3GPP TS 38.212 標準定義常量 ---
// 本節定義的所有常數均直接來源於 3GPP NR 標準文件，是實現 LDPC 編碼與解碼的基礎。
// =====================================================================================

// --- 基底圖維度 (Base Graph Dimensions) ---
// 定義了兩種基底圖的校驗節點數(行數)與變數節點數(列數)。
// 參考標準: 3GPP TS 38.212, Section 5.3.2
#define BG1_ROWS 46 // 基礎圖 1 (Base Graph 1) 的校驗節點數 (m_bg)
#define BG1_COLS 68 // 基礎圖 1 (Base Graph 1) 的變數節點數 (n_bg)
#define BG2_ROWS 42 // 基礎圖 2 (Base Graph 2) 的校驗節點數 (m_bg)
#define BG2_COLS 52 // 基礎圖 2 (Base Graph 2) 的變數節點數 (n_bg)
#define NEW_BG_ROWS 45
#define NEW_BG_COLS 67
#define NEW_BG_KB 22
#define NEW_BG_MB 4
// --- 擴展因子集合 (Lifting Size Sets) ---
// 5G NR LDPC 碼的核心設計之一，提供了高度的靈活性以適應不同的碼塊長度。
// 每個集合 (iLS) 包含了一系列 Zc 值，它們之間存在倍數關係。
// 此陣列的定義嚴格遵循標準表格，使用 -1 作為每行的結束標記(sentinel)，以方便安全地遍歷。
// 參考標準: 3GPP TS 38.212, Table 5.3.2-1 "Sets of LDPC lifting size Z"。
static const int LIFTING_SETS[8][9] = {
    {2, 4, 8, 16, 32, 64, 128, 256, -1},  // i_LS = 0, 基礎值 a=2
    {3, 6, 12, 24, 48, 96, 192, 384, -1}, // i_LS = 1, 基礎值 a=3
    {5, 10, 20, 40, 80, 160, 320, -1},    // i_LS = 2, 基礎值 a=5
    {7, 14, 28, 56, 112, 224, -1},        // i_LS = 3, 基礎值 a=7
    {9, 18, 36, 72, 144, 288, -1},        // i_LS = 4, 基礎值 a=9
    {11, 22, 44, 88, 176, 352, -1},       // i_LS = 5, 基礎值 a=11
    {13, 26, 52, 104, 208, -1},           // i_LS = 6, 基礎值 a=13
    {15, 30, 60, 120, 240, -1}            // i_LS = 7, 基礎值 a=15
};

// =====================================================================================
// --- 核心參數選擇函式 ---
// =====================================================================================

/**
 * @brief 根據 3GPP TS 38.212 Sec 5.2.2 為一個碼塊選擇合適的 LDPC 參數 (Kb, Zc, iLS)。
 * @details 這是編碼流程中的關鍵決策步驟，它決定了後續所有編碼操作的基礎矩陣和擴展因子。
 *          此函數的邏輯嚴格遵循標準，確保了參數選擇的正確性。
 *
 * @param K_cb_len      [輸入] 碼塊中的位元總長度 (資訊位元 + CRC)。對應標準中的 K'。
 * @param B_tb_size     [輸入] 原始傳輸塊的大小 (Transport Block size)，*不包含* TB-CRC。此參數僅用於 BG2 的 Kb 選擇邏輯。
 * @param bg_choice     [輸入] 已根據標準預先選擇的基礎圖 (1 或 2)。
 * @param pZc           [輸出] 指向存儲計算出的擴展因子 Zc 的變數指標。
 * @param piLS          [輸出] 指向存儲計算出的擴展集索引 iLS 的變數指標。
 * @param pKb           [輸出] 指向存儲計算出的基礎圖資訊塊數 Kb 值的變數指標。
 * @return int          成功返回 0，若發生錯誤則返回 -1。
 */
int select_ldpc_parameters(int K_cb_len, int B_tb_size, int bg_choice, int *pZc, int *piLS, int *pKb)
{
    // K' 是指一個碼塊中需要編碼的總位元數，即 (資訊位元 + 碼塊CRC位元)。
    // 這個值是後續用來尋找最小 Zc 的基礎。
    const int K_prime = K_cb_len;
    int Kb; // 基礎圖的資訊塊列數 (information circulant columns)，是標準定義的參數。

    printf("[PARAM_SELECT] Start LDPC parameter selection...\n");
    printf("[PARAM_SELECT]   Inputs: K' (bits per CB) = %d, B (TB size) = %d, BG = %d\n", K_prime, B_tb_size, bg_choice);

    // --- 步驟 1: 根據 3GPP TS 38.212 Section 5.2.2，確定 Kb ---
    // Kb 的選擇是整個參數選擇過程的第一步。
    if (bg_choice == 1)
    {
        // 對於BG1，標準規定 Kb 固定為22。
        Kb = 22;
    }
    else if (bg_choice == 2)
    {
        // 對於BG2，Kb 的選擇依賴於原始傳輸塊 B_tb_size 的總大小 (不含TB-CRC)，而非當前碼塊的大小 K'。
        // 這是標準中的一個關鍵細節，必須遵循，以確保所有分割後的碼塊使用相同的 Kb 值。
        if (B_tb_size > 640) // B_tb_size > 640
        {
            Kb = 10;
        }
        else if (B_tb_size > 560) // 560 < B_tb_size <= 640
        {
            Kb = 9;
        }
        else if (B_tb_size > 192) // 192 < B_tb_size <= 560
        {
            Kb = 8;
        }
        else // B_tb_size <= 192
        {
            Kb = 6;
        }
    }
    else
    {
        fprintf(stderr, "[ERROR] Invalid base graph choice (%d) in select_ldpc_parameters. Must be 1 or 2.\n", bg_choice);
        return -1;
    }
    printf("[PARAM_SELECT]   Step 1: Determined Kb = %d for BG%d (based on TB size).\n", Kb, bg_choice);
    *pKb = Kb; // 將計算結果寫入輸出參數

    // --- 步驟 2: 根據 3GPP TS 38.212 Section 5.2.2，遍歷所有提升集合，尋找滿足條件的全局最小 Zc ---
    // 標準要求："find the minimum value of Z in ALL sets of lifting sizes..., such that Kb * Z >= K'"
    // 這意味著我們必須遍歷所有8個集合來找到全局最小值，而不是只在某個特定集合中尋找。
    int best_Zc = INT_MAX; // 初始化為整數最大值，以確保任何有效的Zc都能將其取代。
    int best_iLS = -1;     // 初始化為無效索引。

    printf("[PARAM_SELECT]   Step 2: Searching for minimum Zc across all 8 lifting sets satisfying the condition: (Kb * Zc >= K') => (%d * Zc >= %d)\n", Kb, K_prime);

    // 外層迴圈遍歷 8 個提升大小集合 (i_LS = 0 to 7)。
    for (int i_ls = 0; i_ls < 8; ++i_ls)
    {
        // 內層迴圈遍歷當前集合中的每一個 Zc 值。
        for (int j = 0; LIFTING_SETS[i_ls][j] != -1; ++j)
        {
            const int current_Zc = LIFTING_SETS[i_ls][j];

            // 檢查是否滿足 `Kb * Zc >= K'` 的條件。
            // 使用 long long 進行乘法運算以防止潛在的整數溢位，增強穩健性。
            if ((long long)Kb * current_Zc >= K_prime)
            {
                // 如果滿足條件，且當前的 Zc 比我們已找到的 best_Zc 還要小，就更新它。
                if (current_Zc < best_Zc)
                {
                    best_Zc = current_Zc;
                    best_iLS = i_ls;
                }
                // 優化：由於每個集合內的 Zc 值是按升序排列的，一旦找到滿足條件的第一個 Zc，
                // 該集合內後續的 Zc 值必然更大，無需再檢查。可以直接跳到下一個集合。
                break;
            }
        }
    }

    // --- 步驟 3: 返回結果或報告錯誤 ---
    // 如果遍歷完所有集合後 best_Zc 仍然是初始最大值，說明沒有找到任何合適的 Zc。
    // 這通常意味著輸入的 K_prime 過大，超出了標準定義的範圍。
    if (best_Zc == INT_MAX)
    {
        fprintf(stderr, "[ERROR] Could not find a valid lifting size (Zc) for the given parameters.\n");
        fprintf(stderr, "         - K' (bits in CB) = %d\n", K_prime);
        fprintf(stderr, "         - Base Graph      = BG%d\n", bg_choice);
        fprintf(stderr, "         - Kb              = %d\n", Kb);
        fprintf(stderr, "         - Condition Failed: No Zc found where %d * Zc >= %d.\n", Kb, K_prime);
        *pZc = -1;
        *piLS = -1;
        return -1;
    }

    // 將找到的最佳參數通過指標返回。
    *pZc = best_Zc;
    *piLS = best_iLS;

    printf("[PARAM_SELECT]   Step 3: Search complete. Final selected parameters: Zc = %d, iLS = %d.\n", best_Zc, best_iLS);

    return 0; // 成功
}

#endif