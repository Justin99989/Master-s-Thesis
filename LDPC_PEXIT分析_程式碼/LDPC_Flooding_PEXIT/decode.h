#ifndef DECODERS_H
#define DECODERS_H

#include <math.h>
#include <float.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>

#include "header.h"
#include "crc.h"

// =====================================================================================
// --- 內部輔助函式 (Internal Helper Functions) ---
// =====================================================================================

/**
 * @brief Phi 函數，用於 Sum-Product Algorithm (SPA) 解碼中的非線性轉換。
 * @details 數學定義為 Phi(x) = -log(tanh(|x|/2))。此函數是 BP/SPA 演算法的核心，
 *          用於在對數域(Log-domain)計算校驗節點消息。為增強數值穩定性，對極大和極小輸入進行了邊界處理。
 * @param x [輸入] 輸入的 LLR 絕對值。
 * @return  [輸出] Phi 運算的結果，恆為正值。
 */
static inline double Phi(double x)
{
    // 對輸入取絕對值，因為 Phi 函數是對稱的。
    double abs_x = fabs(x);
    // 邊界處理：對於非常小的輸入，tanh(x/2) ≈ x/2，-log(x)會趨近無窮大。返回一個預設的大值以維持穩定。
    if (abs_x < 1e-10)
        return 23.02585; // 約 -log(1e-10)
    // 邊界處理：對於非常大的輸入，tanh(|x|/2) 趨近於 1，-log(1-ε) ≈ ε。使用近似公式 2*exp(-|x|) 避免浮點數精度問題。
    if (abs_x > 30.0)
        return 2.0 * exp(-abs_x);
    // 標準計算公式。
    return -log(tanh(abs_x / 2.0));
}

/**
 * @brief (內部輔助函式) 在解碼成功通過校驗子檢查後，進一步進行 CRC 校驗。
 * @details LDPC 解碼器有時會收斂到一個滿足 Hc'=0 但 c'!=c 的錯誤碼字(偽碼字)。CRC 是檢測這種情況的最後一道防線。
 * @param decoded_info_bits [輸入] 指向已解碼出的、不含填充位的純資訊位元序列。
 * @param num_info_bits     [輸入] 該序列的長度 (不含CRC)。
 * @param is_cb_segmented   [輸入] 標誌位，指示當前碼塊是否是分割後產生的。
 * @param expected_crc      [輸入] 發送端附加的預期 CRC 值。
 * @return bool             如果 CRC 匹配則返回 true，否則返回 false。
 */
static inline bool check_crc_for_decoded_word(const int *decoded_info_bits, size_t num_info_bits, bool is_cb_segmented, uint32_t expected_crc)
{
    // 根據是否為碼塊分割，選擇對應的 CRC 類型進行計算。
    if (is_cb_segmented)
    {
        // 如果是分割後的碼塊 (C > 1)，則使用 CRC-24B 進行校驗 (TS 38.212, Sec 5.2.2)。
        uint32_t calculated_crc = calculate_crc24b(decoded_info_bits, num_info_bits);
        return (calculated_crc == expected_crc);
    }
    else
    {
        // 如果是未分割的傳輸塊 (C = 1)，則根據長度選擇 CRC-24A 或 CRC-16 (TS 38.212, Sec 6.2.1/7.2.1)。
        if (num_info_bits > 3824)
        {
            uint32_t calculated_crc = calculate_crc24a(decoded_info_bits, num_info_bits);
            return (calculated_crc == expected_crc);
        }
        else
        {
            uint16_t calculated_crc = calculate_crc16(decoded_info_bits, num_info_bits);
            return ((uint32_t)calculated_crc == expected_crc);
        }
    }
}

// =====================================================================================
// --- 公共函式宣告 ---
// =====================================================================================

bool SPA_decode(int *dec_word_out, const alist *A, const double *llr_in, size_t k_info_len_no_crc, uint32_t expected_crc, bool is_cb_segmented);
bool LSPA_decode(int *dec_word_out, const alist *A, const double *llr_in, size_t k_info_len_no_crc, uint32_t expected_crc, bool is_cb_segmented);
bool MSA_decode(int *dec_word_out, const alist *A, const double *llr_in, size_t k_info_len_no_crc, uint32_t expected_crc, bool is_cb_segmented);
bool LMSA_decode(int *dec_word_out, const alist *A, const double *llr_in, size_t k_info_len_no_crc, uint32_t expected_crc, bool is_cb_segmented);

// =====================================================================================
// --- 解碼器實現 ---
// =====================================================================================

/**
 * @brief 對數域和積演算法 (Log-Sum-Product Algorithm) - 採用洪水式(Flooding)調度。
 * @details 這是 LDPC 解碼的基準演算法，性能最優但計算複雜度最高。
 *          洪水式調度在每次迭代中，所有變數節點先更新，然後所有校驗節點再更新。
 * @param dec_word_out      [輸出] 儲存最終硬判決結果的緩衝區，長度為 N。
 * @param A                 [輸入] 描述 LDPC 圖結構的 alist。
 * @param llr_in            [輸入] 來自解調器的初始 LLR 向量，長度為 N。
 * @param k_info_len_no_crc [輸入] 純資訊位元長度(不含CRC)，用於最終的CRC校驗。
 * @param expected_crc      [輸入] 期望的 CRC 值。
 * @param is_cb_segmented   [輸入] 標誌位，指示是否為分割後的碼塊。
 * @return bool             返回 true 表示解碼成功 (Syndrome 和 CRC 均通過)，否則返回 false。
 */
bool SPA_decode(int *dec_word_out, const alist *A, const double *llr_in, size_t k_info_len_no_crc, uint32_t expected_crc, bool is_cb_segmented)
{
    // --- 1. 記憶體分配與初始化 ---
    // Lq: 從變數節點到校驗節點的消息 (Variable-to-Check)
    double *Lq = (double *)calloc(A->total_connection, sizeof(double));
    // Lr: 從校驗節點到變數節點的消息 (Check-to-Variable)
    double *Lr = (double *)calloc(A->total_connection, sizeof(double));
    // LQ: 變數節點的後驗概率 LLR (A-Posteriori LLR)
    double *LQ = (double *)calloc(A->n, sizeof(double));
    if (!Lq || !Lr || !LQ)
    {
        fprintf(stderr, "[ERROR][DECODER] Memory allocation failed in SPA_decode.\n");
        free(Lq);
        free(Lr);
        free(LQ);
        return false;
    }

    // 初始化後驗 LLR 為通道 LLR
    memcpy(LQ, llr_in, (size_t)A->n * sizeof(double));

    // 計算因縮短碼(shortening)而產生的填充(<NULL>)位元數
    const int num_shortened = A->k - (int)k_info_len_no_crc - (is_cb_segmented ? 24 : ((k_info_len_no_crc > 3824) ? 24 : 16));

    // --- 2. 迭代解碼主迴圈 ---
    for (int iter = 0; iter < N_MAX_ITE; ++iter)
    {
        // --- 步驟 A: 變數節點更新 (V2C - Variable to Check) ---
        // Lq_ij = L(Qi) - Lr_ji = (L(ci) + Σ_{k∈CNi} Lr_ki) - Lr_ji = L(ci) + Σ_{k∈CNi\j} Lr_ki
        for (int i = 0; i < A->n; i++) // 遍歷所有變數節點
        {
            for (int j = 0; j < A->variable_deg[i]; j++)
            {
                int c_node_idx = A->v_node_connected_index[i][j];
                int edge_idx = A->cv_to_edge[c_node_idx][i];
                // 對於填充位元(<NULL>)，其LLR視為高信賴度的'0' (+inf)，消息固定
                if (i < num_shortened)
                    Lq[edge_idx] = 1.0e6;
                else
                    Lq[edge_idx] = LQ[i] - Lr[edge_idx]; // 計算外部訊息
            }
        }

        // --- 步驟 B: 校驗節點更新 (C2V - Check to Variable) ---
        // Lr_ji = (Π sign(Lq_ij')) * Φ( Σ Φ(|Lq_ij'|) )  (i'∈BNj\i)
        for (int i = 0; i < A->m; i++) // 遍歷所有校驗節點
        {
            double total_sign_prod = 1.0;
            double total_phi_sum = 0.0;
            // 先計算所有傳入消息的總貢獻
            for (int j = 0; j < A->check_deg[i]; j++)
            {
                int v_node_idx = A->c_node_connected_index[i][j];
                int edge_idx = A->cv_to_edge[i][v_node_idx];
                total_sign_prod *= (Lq[edge_idx] >= 0.0) ? 1.0 : -1.0;
                total_phi_sum += Phi(Lq[edge_idx]);
            }
            // 再為每個出向消息減去其自身的貢獻
            for (int j = 0; j < A->check_deg[i]; j++)
            {
                int v_node_idx = A->c_node_connected_index[i][j];
                int edge_idx = A->cv_to_edge[i][v_node_idx];
                double extrinsic_sign = total_sign_prod * ((Lq[edge_idx] >= 0.0) ? 1.0 : -1.0);
                double extrinsic_phi_sum = total_phi_sum - Phi(Lq[edge_idx]);
                Lr[edge_idx] = extrinsic_sign * Phi(extrinsic_phi_sum);
            }
        }

        // --- 步驟 C: 更新後驗 LLR (A-Posteriori LLR Update) ---
        // L(Qi) = L(ci) + Σ_{j'∈CNi} L(r_j'i)
        for (int i = 0; i < A->n; i++)
        {
            LQ[i] = llr_in[i]; // 從初始通道 LLR 開始
            for (int j = 0; j < A->variable_deg[i]; j++)
            {
                int c_node_idx = A->v_node_connected_index[i][j];
                int edge_idx = A->cv_to_edge[c_node_idx][i];
                LQ[i] += Lr[edge_idx]; // 累加所有校驗節點傳來的消息
            }
        }

        // --- 步驟 D: 硬判決與終止條件檢查 ---
        for (int i = 0; i < A->n; i++)
        {
            if (i < num_shortened)
                dec_word_out[i] = 0; // 填充位元恆為 0
            else
                dec_word_out[i] = (LQ[i] < 0.0) ? 1 : 0; // LLR < 0 -> bit 1, LLR >= 0 -> bit 0
        }

        // 計算校驗子 H*c^T
        int syndrome_sum = 0;
        for (int i = 0; i < A->m; i++)
        {
            int check_sum = 0;
            for (int j = 0; j < A->check_deg[i]; j++)
                check_sum ^= dec_word_out[A->c_node_connected_index[i][j]];
            syndrome_sum += check_sum;
        }

        // 如果校驗子全為零，則進行 CRC 校驗
        if (syndrome_sum == 0)
        {
            if (check_crc_for_decoded_word(dec_word_out + num_shortened, k_info_len_no_crc, is_cb_segmented, expected_crc))
            {
                free(Lq);
                free(Lr);
                free(LQ);
                return true; // 解碼成功
            }
        }
    }

    free(Lq);
    free(Lr);
    free(LQ);
    return false; // 達到最大迭代次數仍未成功
}

/**
 * @brief 分層式和積演算法 (Layered Sum-Product Algorithm)。
 * @details 一種高效的解碼排程，透過逐層(校驗節點)更新並立即使用新資訊來加速收斂，
 *          通常只需洪水式一半的迭代次數即可達到相似性能。
 * @return bool 返回 true 表示解碼成功，否則返回 false。
 */
bool LSPA_decode(int *dec_word_out, const alist *A, const double *llr_in, size_t k_info_len_no_crc, uint32_t expected_crc, bool is_cb_segmented)
{
    double *Lr = (double *)calloc(A->total_connection, sizeof(double));
    double *LQ = (double *)calloc(A->n, sizeof(double));
    double *temp_Lq = (double *)malloc((size_t)A->max_row_weight * sizeof(double));
    if (!Lr || !LQ || !temp_Lq)
    { /* ... 錯誤處理 ... */
        return false;
    }

    memcpy(LQ, llr_in, (size_t)A->n * sizeof(double));
    const int num_shortened = A->k - (int)k_info_len_no_crc - (is_cb_segmented ? 24 : ((k_info_len_no_crc > 3824) ? 24 : 16));

    for (int iter = 0; iter < N_MAX_ITE; ++iter)
    {
        // 外層循環按校驗節點 (層) 進行
        for (int i = 0; i < A->m; i++)
        {
            int deg = A->check_deg[i];
            // 步驟 A: 收集 V2C 消息
            for (int j = 0; j < deg; j++)
            {
                int v_node_idx = A->c_node_connected_index[i][j];
                int edge_idx = A->cv_to_edge[i][v_node_idx];
                temp_Lq[j] = (v_node_idx < num_shortened) ? 1.0e6 : LQ[v_node_idx] - Lr[edge_idx];
            }

            // 步驟 B: 計算 C2V 消息
            double total_sign_prod = 1.0;
            double total_phi_sum = 0.0;
            for (int j = 0; j < deg; j++)
            {
                total_sign_prod *= (temp_Lq[j] >= 0.0) ? 1.0 : -1.0;
                total_phi_sum += Phi(temp_Lq[j]);
            }

            // 步驟 C: 更新 Lr 並立即更新後驗 LLR (LQ)
            for (int j = 0; j < deg; j++)
            {
                int v_node_idx = A->c_node_connected_index[i][j];
                int edge_idx = A->cv_to_edge[i][v_node_idx];

                double extrinsic_sign = total_sign_prod * ((temp_Lq[j] >= 0.0) ? 1.0 : -1.0);
                double extrinsic_phi_sum = total_phi_sum - Phi(temp_Lq[j]);
                double new_Lr = extrinsic_sign * Phi(extrinsic_phi_sum);

                // 立即使用新計算的 Lr 更新 LQ
                if (v_node_idx >= num_shortened)
                {
                    LQ[v_node_idx] = LQ[v_node_idx] - Lr[edge_idx] + new_Lr;
                }
                Lr[edge_idx] = new_Lr; // 更新消息緩存
            }
        }

        // --- 硬判決與終止條件檢查 (每次完整迭代後) ---
        for (int i = 0; i < A->n; i++)
        {
            if (i < num_shortened)
                dec_word_out[i] = 0;
            else
                dec_word_out[i] = (LQ[i] < 0.0) ? 1 : 0;
        }

        int syndrome_sum = 0;
        for (int i = 0; i < A->m; i++)
        {
            int check_sum = 0;
            for (int j = 0; j < A->check_deg[i]; j++)
                check_sum ^= dec_word_out[A->c_node_connected_index[i][j]];
            syndrome_sum += check_sum;
        }
        if (syndrome_sum == 0)
        {
            if (check_crc_for_decoded_word(dec_word_out + num_shortened, k_info_len_no_crc, is_cb_segmented, expected_crc))
            {
                free(Lr);
                free(LQ);
                free(temp_Lq);
                return true;
            }
        }
    }
    free(Lr);
    free(LQ);
    free(temp_Lq);
    return false;
}

/**
 * @brief 最小和演算法 (Min-Sum Algorithm) - 採用洪水式(Flooding)調度。
 * @details 這是SPA的一種低複雜度近似，將C2V更新中的 `Phi` 函數替換為 `min` 操作。
 *          此為未經優化的標準 MSA，未包含歸一化或偏移因子。
 * @return bool 返回 true 表示解碼成功，否則返回 false。
 */
bool MSA_decode(int *dec_word_out, const alist *A, const double *llr_in, size_t k_info_len_no_crc, uint32_t expected_crc, bool is_cb_segmented)
{
    double *Lq = (double *)calloc(A->total_connection, sizeof(double));
    double *Lr = (double *)calloc(A->total_connection, sizeof(double));
    double *LQ = (double *)calloc(A->n, sizeof(double));
    if (!Lq || !Lr || !LQ)
    { /* ... 錯誤處理 ... */
        return false;
    }

    memcpy(LQ, llr_in, (size_t)A->n * sizeof(double));
    const int num_shortened = A->k - (int)k_info_len_no_crc - (is_cb_segmented ? 24 : ((k_info_len_no_crc > 3824) ? 24 : 16));

    for (int iter = 0; iter < N_MAX_ITE; ++iter)
    {
        // 步驟 A: V2C 更新 (與 SPA 相同)
        for (int i = 0; i < A->n; i++)
        {
            for (int j = 0; j < A->variable_deg[i]; j++)
            {
                int c_node_idx = A->v_node_connected_index[i][j];
                int edge_idx = A->cv_to_edge[c_node_idx][i];
                if (i < num_shortened)
                    Lq[edge_idx] = 1.0e6;
                else
                    Lq[edge_idx] = LQ[i] - Lr[edge_idx];
            }
        }

        // 步驟 B: C2V 更新 (使用 min 操作)
        for (int i = 0; i < A->m; i++)
        {
            double total_sign_prod = 1.0;
            double min1 = DBL_MAX, min2 = DBL_MAX; // 尋找最小和次小幅度
            int min_idx = -1;
            for (int j = 0; j < A->check_deg[i]; j++)
            {
                int v_node_idx = A->c_node_connected_index[i][j];
                int edge_idx = A->cv_to_edge[i][v_node_idx];
                total_sign_prod *= (Lq[edge_idx] >= 0.0) ? 1.0 : -1.0;
                double mag = fabs(Lq[edge_idx]);
                if (mag < min1)
                {
                    min2 = min1;
                    min1 = mag;
                    min_idx = j;
                }
                else if (mag < min2)
                {
                    min2 = mag;
                }
            }
            for (int j = 0; j < A->check_deg[i]; j++)
            {
                int v_node_idx = A->c_node_connected_index[i][j];
                int edge_idx = A->cv_to_edge[i][v_node_idx];
                double extrinsic_sign = total_sign_prod * ((Lq[edge_idx] >= 0.0) ? 1.0 : -1.0);
                // 傳出的消息幅度是除了自己以外的最小值
                double mag_to_send = (j == min_idx) ? min2 : min1;
                Lr[edge_idx] = extrinsic_sign * mag_to_send;
            }
        }

        // 步驟 C & D: 更新後驗 LLR, 硬判決與終止條件檢查 (與 SPA 相同)
        for (int i = 0; i < A->n; i++)
        {
            LQ[i] = llr_in[i];
            for (int j = 0; j < A->variable_deg[i]; j++)
            {
                int c_node_idx = A->v_node_connected_index[i][j];
                int edge_idx = A->cv_to_edge[c_node_idx][i];
                LQ[i] += Lr[edge_idx];
            }
            if (i < num_shortened)
                dec_word_out[i] = 0;
            else
                dec_word_out[i] = (LQ[i] < 0.0) ? 1 : 0;
        }

        int syndrome_sum = 0;
        for (int i = 0; i < A->m; i++)
        {
            int check_sum = 0;
            for (int j = 0; j < A->check_deg[i]; j++)
                check_sum ^= dec_word_out[A->c_node_connected_index[i][j]];
            syndrome_sum += check_sum;
        }
        if (syndrome_sum == 0)
        {
            if (check_crc_for_decoded_word(dec_word_out + num_shortened, k_info_len_no_crc, is_cb_segmented, expected_crc))
            {
                free(Lq);
                free(Lr);
                free(LQ);
                return true;
            }
        }
    }
    free(Lq);
    free(Lr);
    free(LQ);
    return false;
}

/**
 * @brief 分層式最小和演算法 (Layered Min-Sum Algorithm)。
 * @details 結合了分層式調度的高效率和最小和演算法的低複雜度，是硬體實現中非常流行的一種高性能解碼器。
 *          此為未經優化的標準 LMSA。
 * @return bool 返回 true 表示解碼成功，否則返回 false。
 */
bool LMSA_decode(int *dec_word_out, const alist *A, const double *llr_in, size_t k_info_len_no_crc, uint32_t expected_crc, bool is_cb_segmented)
{
    double *Lr = (double *)calloc(A->total_connection, sizeof(double));
    double *LQ = (double *)calloc(A->n, sizeof(double));
    double *temp_Lq = (double *)malloc((size_t)A->max_row_weight * sizeof(double));
    if (!Lr || !LQ || !temp_Lq)
    { /* ... 錯誤處理 ... */
        return false;
    }

    memcpy(LQ, llr_in, (size_t)A->n * sizeof(double));
    const int num_shortened = A->k - (int)k_info_len_no_crc - (is_cb_segmented ? 24 : ((k_info_len_no_crc > 3824) ? 24 : 16));

    for (int iter = 0; iter < N_MAX_ITE; ++iter)
    {
        for (int i = 0; i < A->m; i++)
        {
            int deg = A->check_deg[i];
            for (int j = 0; j < deg; j++)
            {
                int v_node_idx = A->c_node_connected_index[i][j];
                int edge_idx = A->cv_to_edge[i][v_node_idx];
                temp_Lq[j] = (v_node_idx < num_shortened) ? 1.0e6 : LQ[v_node_idx] - Lr[edge_idx];
            }

            double total_sign_prod = 1.0;
            double min1 = DBL_MAX, min2 = DBL_MAX;
            int min_idx_in_layer = -1;
            for (int j = 0; j < deg; j++)
            {
                total_sign_prod *= (temp_Lq[j] >= 0.0) ? 1.0 : -1.0;
                double mag = fabs(temp_Lq[j]);
                if (mag < min1)
                {
                    min2 = min1;
                    min1 = mag;
                    min_idx_in_layer = j;
                }
                else if (mag < min2)
                {
                    min2 = mag;
                }
            }

            for (int j = 0; j < deg; j++)
            {
                int v_node_idx = A->c_node_connected_index[i][j];
                int edge_idx = A->cv_to_edge[i][v_node_idx];

                double extrinsic_sign = total_sign_prod * ((temp_Lq[j] >= 0.0) ? 1.0 : -1.0);
                double mag_to_send = (j == min_idx_in_layer) ? min2 : min1;
                double new_Lr = extrinsic_sign * mag_to_send;

                if (v_node_idx >= num_shortened)
                {
                    LQ[v_node_idx] = LQ[v_node_idx] - Lr[edge_idx] + new_Lr;
                }
                Lr[edge_idx] = new_Lr;
            }
        }

        // 硬判決與終止條件檢查
        for (int i = 0; i < A->n; i++)
        {
            if (i < num_shortened)
                dec_word_out[i] = 0;
            else
                dec_word_out[i] = (LQ[i] < 0.0) ? 1 : 0;
        }

        int syndrome_sum = 0;
        for (int i = 0; i < A->m; i++)
        {
            int check_sum = 0;
            for (int j = 0; j < A->check_deg[i]; j++)
                check_sum ^= dec_word_out[A->c_node_connected_index[i][j]];
            syndrome_sum += check_sum;
        }
        if (syndrome_sum == 0)
        {
            if (check_crc_for_decoded_word(dec_word_out + num_shortened, k_info_len_no_crc, is_cb_segmented, expected_crc))
            {
                free(Lr);
                free(LQ);
                free(temp_Lq);
                return true;
            }
        }
    }
    free(Lr);
    free(LQ);
    free(temp_Lq);
    return false;
}

#endif