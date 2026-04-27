/*
 * --- START OF FILE decode.h ---
 */

#ifndef DECODERS_H
#define DECODERS_H

#include <math.h>
#include <float.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>

#include "header.h"

// =====================================================================================
// --- 內部輔助函式 (Internal Helper Functions) ---
// =====================================================================================

/**
 * @brief Phi 函數，用於 Sum-Product Algorithm (SPA) 解碼中的非線性轉換。
 */
static inline double Phi(double x)
{
    double abs_x = fabs(x);
    if (abs_x < 1e-10) return 23.02585;
    if (abs_x > 30.0)  return 2.0 * exp(-abs_x);
    return -log(tanh(abs_x / 2.0));
}

/**
 * @brief (內部輔助) 計算解碼結果的位元錯誤數。
 */
static int count_bit_errors(const int *dec_word, const int *orig_info, size_t k_info_len)
{
    int errors = 0;
    for (size_t i = 0; i < k_info_len; ++i) {
        if (dec_word[i] != orig_info[i]) {
            errors++;
        }
    }
    return errors;
}

// =====================================================================================
// --- 函式宣告 (更新動態邊界 effective_m, effective_n) ---
// =====================================================================================

void SPA_decode (int *dec_word_out, const alist *A, const double *llr_in, size_t k_info_len_no_crc,
                 int effective_m, int effective_n,
                 const int *original_info_bits, int *bit_err_per_iter, int *syn_err_per_iter, bool *success_per_iter);

void LSPA_decode(int *dec_word_out, const alist *A, const double *llr_in, size_t k_info_len_no_crc,
                 int effective_m, int effective_n,
                 const int *original_info_bits, int *bit_err_per_iter, int *syn_err_per_iter, bool *success_per_iter);

void MSA_decode (int *dec_word_out, const alist *A, const double *llr_in, size_t k_info_len_no_crc,
                 int effective_m, int effective_n,
                 const int *original_info_bits, int *bit_err_per_iter, int *syn_err_per_iter, bool *success_per_iter);

void LMSA_decode(int *dec_word_out, const alist *A, const double *llr_in, size_t k_info_len_no_crc,
                 int effective_m, int effective_n,
                 const int *original_info_bits, int *bit_err_per_iter, int *syn_err_per_iter, bool *success_per_iter);

// =====================================================================================
// --- 解碼器實現 ---
// =====================================================================================

/**
 * @brief 對數域和積演算法 (SPA) - 洪水式調度。
 */
void SPA_decode(int *dec_word_out, const alist *A, const double *llr_in, size_t k_info_len_no_crc,
                int effective_m, int effective_n,
                const int *original_info_bits, int *bit_err_per_iter, int *syn_err_per_iter, bool *success_per_iter)
{
    double *Lq = (double *)calloc(A->total_connection, sizeof(double));
    double *Lr = (double *)calloc(A->total_connection, sizeof(double));
    double *LQ = (double *)calloc(A->n, sizeof(double));
    if (!Lq || !Lr || !LQ) { free(Lq); free(Lr); free(LQ); return; }

    // [優化] 僅複製有效範圍內的 LLR
    memcpy(LQ, llr_in, (size_t)effective_n * sizeof(double));
    
    const int start_shortened_idx = (int)k_info_len_no_crc;

    for (int iter = 0; iter < N_MAX_ITE; ++iter)
    {
        // A: V2C (僅在有效變數節點上運行)
        for (int i = 0; i < effective_n; i++)
        {
            for (int j = 0; j < A->variable_deg[i]; j++)
            {
                int c_node_idx = A->v_node_connected_index[i][j];
                // [關鍵保護] 忽略被裁切的校驗節點
                if (c_node_idx >= effective_m) continue;

                int edge_idx = A->cv_to_edge[c_node_idx][i];
                if (i >= start_shortened_idx && i < A->k) 
                    Lq[edge_idx] = 1.0e6;
                else
                    Lq[edge_idx] = LQ[i] - Lr[edge_idx];
            }
        }

        // B: C2V (僅在有效校驗節點上運行)
        for (int i = 0; i < effective_m; i++)
        {
            double total_sign_prod = 1.0;
            double total_phi_sum   = 0.0;
            for (int j = 0; j < A->check_deg[i]; j++)
            {
                int v_node_idx = A->c_node_connected_index[i][j];
                int edge_idx   = A->cv_to_edge[i][v_node_idx];
                total_sign_prod *= (Lq[edge_idx] >= 0.0) ? 1.0 : -1.0;
                total_phi_sum   += Phi(Lq[edge_idx]);
            }
            for (int j = 0; j < A->check_deg[i]; j++)
            {
                int v_node_idx = A->c_node_connected_index[i][j];
                int edge_idx   = A->cv_to_edge[i][v_node_idx];
                double extrinsic_sign    = total_sign_prod * ((Lq[edge_idx] >= 0.0) ? 1.0 : -1.0);
                double extrinsic_phi_sum = total_phi_sum - Phi(Lq[edge_idx]);
                Lr[edge_idx] = extrinsic_sign * Phi(extrinsic_phi_sum);
            }
        }

        // C: A-posteriori & D: 硬判決 (僅在有效變數節點上運行)
        for (int i = 0; i < effective_n; i++)
        {
            LQ[i] = llr_in[i];
            for (int j = 0; j < A->variable_deg[i]; j++)
            {
                int c_node_idx = A->v_node_connected_index[i][j];
                if (c_node_idx >= effective_m) continue; // [關鍵保護]
                
                int edge_idx = A->cv_to_edge[c_node_idx][i];
                LQ[i] += Lr[edge_idx];
            }
            
            if (i >= start_shortened_idx && i < A->k) dec_word_out[i] = 0;
            else dec_word_out[i] = (LQ[i] < 0.0) ? 1 : 0;
        }

        // 統計校驗子 (僅計算 effective_m 範圍內的方程)
        int syndrome_sum = 0;
        for (int i = 0; i < effective_m; i++)
        {
            int check_sum = 0;
            for (int j = 0; j < A->check_deg[i]; j++)
                check_sum ^= dec_word_out[A->c_node_connected_index[i][j]];
            syndrome_sum += check_sum;
        }

        syn_err_per_iter[iter] = syndrome_sum;
        bit_err_per_iter[iter] = count_bit_errors(dec_word_out, original_info_bits, k_info_len_no_crc);
        success_per_iter[iter] = (syndrome_sum == 0);

        if (syndrome_sum == 0)
        {
            for (int k = iter + 1; k < N_MAX_ITE; ++k)
            {
                syn_err_per_iter[k] = 0;
                bit_err_per_iter[k] = 0;
                success_per_iter[k] = true;
            }
            break;
        }
    }

    free(Lq); free(Lr); free(LQ);
}

/**
 * @brief 分層式和積演算法 (Layered SPA)。
 */
void LSPA_decode(int *dec_word_out, const alist *A, const double *llr_in, size_t k_info_len_no_crc,
                 int effective_m, int effective_n,
                 const int *original_info_bits, int *bit_err_per_iter, int *syn_err_per_iter, bool *success_per_iter)
{
    double *Lr = (double *)calloc(A->total_connection, sizeof(double));
    double *LQ = (double *)calloc(A->n, sizeof(double));
    double *temp_Lq = (double *)malloc((size_t)A->max_row_weight * sizeof(double));
    if (!Lr || !LQ || !temp_Lq) { free(Lr); free(LQ); free(temp_Lq); return; }
    
    memcpy(LQ, llr_in, (size_t)effective_n * sizeof(double));
    const int start_shortened_idx = (int)k_info_len_no_crc;

    for (int iter = 0; iter < N_MAX_ITE; ++iter)
    {
        // 僅在有效校驗節點(層)上運行
        for (int i = 0; i < effective_m; i++)
        {
            int deg = A->check_deg[i];
            // gather
            for (int j = 0; j < deg; j++)
            {
                int v_node_idx = A->c_node_connected_index[i][j];
                int edge_idx   = A->cv_to_edge[i][v_node_idx];
                temp_Lq[j] = (v_node_idx >= start_shortened_idx && v_node_idx < A->k) ? 1.0e6 : LQ[v_node_idx] - Lr[edge_idx];
            }

            // compute
            double total_sign_prod = 1.0;
            double total_phi_sum   = 0.0;
            for (int j = 0; j < deg; j++)
            {
                total_sign_prod *= (temp_Lq[j] >= 0.0) ? 1.0 : -1.0;
                total_phi_sum   += Phi(temp_Lq[j]);
            }

            // scatter
            for (int j = 0; j < deg; j++)
            {
                int v_node_idx = A->c_node_connected_index[i][j];
                int edge_idx   = A->cv_to_edge[i][v_node_idx];
                double extrinsic_sign    = total_sign_prod * ((temp_Lq[j] >= 0.0) ? 1.0 : -1.0);
                double extrinsic_phi_sum = total_phi_sum - Phi(temp_Lq[j]);
                double new_Lr = extrinsic_sign * Phi(extrinsic_phi_sum);

                // 立即更新 LQ
                if (!(v_node_idx >= start_shortened_idx && v_node_idx < A->k))
                {
                    LQ[v_node_idx] = LQ[v_node_idx] - Lr[edge_idx] + new_Lr;
                }
                Lr[edge_idx] = new_Lr;
            }
        }

        // 硬判決
        for (int i = 0; i < effective_n; i++)
        {
            if (i >= start_shortened_idx && i < A->k) dec_word_out[i] = 0;
            else dec_word_out[i] = (LQ[i] < 0.0) ? 1 : 0;
        }

        // 統計校驗子 (僅 effective_m 範圍)
        int syndrome_sum = 0;
        for (int i = 0; i < effective_m; i++)
        {
            int check_sum = 0;
            for (int j = 0; j < A->check_deg[i]; j++)
                check_sum ^= dec_word_out[A->c_node_connected_index[i][j]];
            syndrome_sum += check_sum;
        }

        syn_err_per_iter[iter] = syndrome_sum;
        bit_err_per_iter[iter] = count_bit_errors(dec_word_out, original_info_bits, k_info_len_no_crc);
        success_per_iter[iter] = (syndrome_sum == 0);

        if (syndrome_sum == 0)
        {
            for (int k = iter + 1; k < N_MAX_ITE; ++k)
            {
                syn_err_per_iter[k] = 0;
                bit_err_per_iter[k] = 0;
                success_per_iter[k] = true;
            }
            break;
        }
    }

    free(Lr); free(LQ); free(temp_Lq);
}

/**
 * @brief 最小和演算法 (Min-Sum) - 洪水式。
 */
void MSA_decode(int *dec_word_out, const alist *A, const double *llr_in, size_t k_info_len_no_crc,
                int effective_m, int effective_n,
                const int *original_info_bits, int *bit_err_per_iter, int *syn_err_per_iter, bool *success_per_iter)
{
    double *Lq = (double *)calloc(A->total_connection, sizeof(double));
    double *Lr = (double *)calloc(A->total_connection, sizeof(double));
    double *LQ = (double *)calloc(A->n, sizeof(double));
    if (!Lq || !Lr || !LQ) { free(Lq); free(Lr); free(LQ); return; }

    memcpy(LQ, llr_in, (size_t)effective_n * sizeof(double));
    const int start_shortened_idx = (int)k_info_len_no_crc;

    for (int iter = 0; iter < N_MAX_ITE; ++iter)
    {
        // V2C (僅有效範圍)
        for (int i = 0; i < effective_n; i++)
        {
            for (int j = 0; j < A->variable_deg[i]; j++)
            {
                int c_node_idx = A->v_node_connected_index[i][j];
                if (c_node_idx >= effective_m) continue; // [關鍵保護]

                int edge_idx = A->cv_to_edge[c_node_idx][i];
                if (i >= start_shortened_idx && i < A->k) Lq[edge_idx] = 1.0e6;
                else                                      Lq[edge_idx] = LQ[i] - Lr[edge_idx];
            }
        }

        // C2V (僅有效範圍)
        for (int i = 0; i < effective_m; i++)
        {
            double total_sign_prod = 1.0;
            double min1 = DBL_MAX, min2 = DBL_MAX;
            int min_idx = -1;
            for (int j = 0; j < A->check_deg[i]; j++)
            {
                int v_node_idx = A->c_node_connected_index[i][j];
                int edge_idx   = A->cv_to_edge[i][v_node_idx];
                total_sign_prod *= (Lq[edge_idx] >= 0.0) ? 1.0 : -1.0;
                double mag = fabs(Lq[edge_idx]);
                if (mag < min1) { min2 = min1; min1 = mag; min_idx = j; }
                else if (mag < min2) { min2 = mag; }
            }
            for (int j = 0; j < A->check_deg[i]; j++)
            {
                int v_node_idx = A->c_node_connected_index[i][j];
                int edge_idx   = A->cv_to_edge[i][v_node_idx];
                double extrinsic_sign = total_sign_prod * ((Lq[edge_idx] >= 0.0) ? 1.0 : -1.0);
                double mag_to_send    = (j == min_idx) ? min2 : min1;
                Lr[edge_idx] = extrinsic_sign * mag_to_send;
            }
        }

        // A-posteriori & Hard decision (僅有效範圍)
        for (int i = 0; i < effective_n; i++)
        {
            LQ[i] = llr_in[i];
            for (int j = 0; j < A->variable_deg[i]; j++)
            {
                int c_node_idx = A->v_node_connected_index[i][j];
                if (c_node_idx >= effective_m) continue; // [關鍵保護]

                int edge_idx   = A->cv_to_edge[c_node_idx][i];
                LQ[i] += Lr[edge_idx];
            }
            if (i >= start_shortened_idx && i < A->k) dec_word_out[i] = 0;
            else dec_word_out[i] = (LQ[i] < 0.0) ? 1 : 0;
        }

        // 統計 (僅有效範圍)
        int syndrome_sum = 0;
        for (int i = 0; i < effective_m; i++)
        {
            int check_sum = 0;
            for (int j = 0; j < A->check_deg[i]; j++)
                check_sum ^= dec_word_out[A->c_node_connected_index[i][j]];
            syndrome_sum += check_sum;
        }

        syn_err_per_iter[iter] = syndrome_sum;
        bit_err_per_iter[iter] = count_bit_errors(dec_word_out, original_info_bits, k_info_len_no_crc);
        success_per_iter[iter] = (syndrome_sum == 0);

        if (syndrome_sum == 0)
        {
            for (int k = iter + 1; k < N_MAX_ITE; ++k)
            {
                syn_err_per_iter[k] = 0;
                bit_err_per_iter[k] = 0;
                success_per_iter[k] = true;
            }
            break;
        }
    }

    free(Lq); free(Lr); free(LQ);
}

/**
 * @brief 分層式最小和演算法 (Layered Min-Sum)。
 */
void LMSA_decode(int *dec_word_out, const alist *A, const double *llr_in, size_t k_info_len_no_crc,
                 int effective_m, int effective_n,
                 const int *original_info_bits, int *bit_err_per_iter, int *syn_err_per_iter, bool *success_per_iter)
{
    double *Lr = (double *)calloc(A->total_connection, sizeof(double));
    double *LQ = (double *)calloc(A->n, sizeof(double));
    double *temp_Lq = (double *)malloc((size_t)A->max_row_weight * sizeof(double));
    if (!Lr || !LQ || !temp_Lq) { free(Lr); free(LQ); free(temp_Lq); return; }

    memcpy(LQ, llr_in, (size_t)effective_n * sizeof(double));
    const int start_shortened_idx = (int)k_info_len_no_crc;

    for (int iter = 0; iter < N_MAX_ITE; ++iter)
    {
        // 僅在有效校驗節點(層)上運行
        for (int i = 0; i < effective_m; i++)
        {
            int deg = A->check_deg[i];
            for (int j = 0; j < deg; j++)
            {
                int v_node_idx = A->c_node_connected_index[i][j];
                int edge_idx   = A->cv_to_edge[i][v_node_idx];
                temp_Lq[j] = (v_node_idx >= start_shortened_idx && v_node_idx < A->k) ? 1.0e6 : LQ[v_node_idx] - Lr[edge_idx];
            }

            double total_sign_prod = 1.0;
            double min1 = DBL_MAX, min2 = DBL_MAX;
            int min_idx_in_layer = -1;
            for (int j = 0; j < deg; j++)
            {
                total_sign_prod *= (temp_Lq[j] >= 0.0) ? 1.0 : -1.0;
                double mag = fabs(temp_Lq[j]);
                if (mag < min1) { min2 = min1; min1 = mag; min_idx_in_layer = j; }
                else if (mag < min2) { min2 = mag; }
            }

            for (int j = 0; j < deg; j++)
            {
                int v_node_idx = A->c_node_connected_index[i][j];
                int edge_idx   = A->cv_to_edge[i][v_node_idx];
                double extrinsic_sign = total_sign_prod * ((temp_Lq[j] >= 0.0) ? 1.0 : -1.0);
                double mag_to_send    = (j == min_idx_in_layer) ? min2 : min1;
                double new_Lr = extrinsic_sign * mag_to_send;

                if (!(v_node_idx >= start_shortened_idx && v_node_idx < A->k))
                {
                    LQ[v_node_idx] = LQ[v_node_idx] - Lr[edge_idx] + new_Lr;
                }
                Lr[edge_idx] = new_Lr;
            }
        }

        // 硬判決
        for (int i = 0; i < effective_n; i++)
        {
            if (i >= start_shortened_idx && i < A->k) dec_word_out[i] = 0;
            else dec_word_out[i] = (LQ[i] < 0.0) ? 1 : 0;
        }

        // 統計校驗子 (僅 effective_m 範圍)
        int syndrome_sum = 0;
        for (int i = 0; i < effective_m; i++)
        {
            int check_sum = 0;
            for (int j = 0; j < A->check_deg[i]; j++)
                check_sum ^= dec_word_out[A->c_node_connected_index[i][j]];
            syndrome_sum += check_sum;
        }

        syn_err_per_iter[iter] = syndrome_sum;
        bit_err_per_iter[iter] = count_bit_errors(dec_word_out, original_info_bits, k_info_len_no_crc);
        success_per_iter[iter] = (syndrome_sum == 0);

        if (syndrome_sum == 0)
        {
            for (int k = iter + 1; k < N_MAX_ITE; ++k)
            {
                syn_err_per_iter[k] = 0;
                bit_err_per_iter[k] = 0;
                success_per_iter[k] = true;
            }
            break;
        }
    }

    free(Lr); free(LQ); free(temp_Lq);
}

#endif // DECODERS_H