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
    if (abs_x < 1e-10) return 23.02585;   // 約 -log(1e-10)
    if (abs_x > 30.0)  return 2.0 * exp(-abs_x);
    return -log(tanh(abs_x / 2.0));
}

/**
 * @brief (內部輔助) 計算解碼結果的位元錯誤數。
 * @details 縮短碼邏輯：資料在前，0 在後。因此直接比對前 k_info_len 個位元。
 */
static int count_bit_errors(const int *dec_word, const int *orig_info, size_t k_info_len)
{
    int errors = 0;
    for (size_t i = 0; i < k_info_len; ++i) {
        // dec_word 的前 k_info_len 個位元是有效資料
        if (dec_word[i] != orig_info[i]) {
            errors++;
        }
    }
    return errors;
}

// =====================================================================================
// --- 函式宣告 ---
// =====================================================================================

void SPA_decode (int *dec_word_out, const alist *A, const double *llr_in, size_t k_info_len_no_crc,
                 const int *original_info_bits, int *bit_err_per_iter, int *syn_err_per_iter, bool *success_per_iter);

void LSPA_decode(int *dec_word_out, const alist *A, const double *llr_in, size_t k_info_len_no_crc,
                 const int *original_info_bits, int *bit_err_per_iter, int *syn_err_per_iter, bool *success_per_iter);

void MSA_decode (int *dec_word_out, const alist *A, const double *llr_in, size_t k_info_len_no_crc,
                 const int *original_info_bits, int *bit_err_per_iter, int *syn_err_per_iter, bool *success_per_iter);

void LMSA_decode(int *dec_word_out, const alist *A, const double *llr_in, size_t k_info_len_no_crc,
                 const int *original_info_bits, int *bit_err_per_iter, int *syn_err_per_iter, bool *success_per_iter);

// =====================================================================================
// --- 解碼器實現 ---
// =====================================================================================

/**
 * @brief 對數域和積演算法 (SPA) - 洪水式調度。
 */
void SPA_decode(int *dec_word_out, const alist *A, const double *llr_in, size_t k_info_len_no_crc,
                const int *original_info_bits, int *bit_err_per_iter, int *syn_err_per_iter, bool *success_per_iter)
{
    double *Lq = (double *)calloc(A->total_connection, sizeof(double));
    double *Lr = (double *)calloc(A->total_connection, sizeof(double));
    double *LQ = (double *)calloc(A->n, sizeof(double));
    if (!Lq || !Lr || !LQ) { free(Lq); free(Lr); free(LQ); return; }

    memcpy(LQ, llr_in, (size_t)A->n * sizeof(double));
    // 縮短位元在尾部，從 k_info_len_no_crc 開始到 K-1
    const int start_shortened_idx = (int)k_info_len_no_crc;

    for (int iter = 0; iter < N_MAX_ITE; ++iter)
    {
        // A: V2C
        for (int i = 0; i < A->n; i++)
        {
            for (int j = 0; j < A->variable_deg[i]; j++)
            {
                int c_node_idx = A->v_node_connected_index[i][j];
                int edge_idx   = A->cv_to_edge[c_node_idx][i];
                // 如果索引 i 屬於尾部的縮短區域，LLR 固定為 +inf (0)
                if (i >= start_shortened_idx && i < A->k) 
                    Lq[edge_idx] = 1.0e6;
                else
                    Lq[edge_idx] = LQ[i] - Lr[edge_idx];
            }
        }

        // B: C2V
        for (int i = 0; i < A->m; i++)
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

        // C: A-posteriori
        for (int i = 0; i < A->n; i++)
        {
            LQ[i] = llr_in[i];
            for (int j = 0; j < A->variable_deg[i]; j++)
            {
                int c_node_idx = A->v_node_connected_index[i][j];
                int edge_idx   = A->cv_to_edge[c_node_idx][i];
                LQ[i] += Lr[edge_idx];
            }
        }

        // D: 硬判決 & 統計
        for (int i = 0; i < A->n; i++)
        {
            // 縮短區域強制為 0
            if (i >= start_shortened_idx && i < A->k) dec_word_out[i] = 0;
            else dec_word_out[i] = (LQ[i] < 0.0) ? 1 : 0;
        }

        int syndrome_sum = 0;
        for (int i = 0; i < A->m; i++)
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
                 const int *original_info_bits, int *bit_err_per_iter, int *syn_err_per_iter, bool *success_per_iter)
{
    double *Lr = (double *)calloc(A->total_connection, sizeof(double));
    double *LQ = (double *)calloc(A->n, sizeof(double));
    double *temp_Lq = (double *)malloc((size_t)A->max_row_weight * sizeof(double));
    if (!Lr || !LQ || !temp_Lq) { free(Lr); free(LQ); free(temp_Lq); return; }
    
    memcpy(LQ, llr_in, (size_t)A->n * sizeof(double));
    const int start_shortened_idx = (int)k_info_len_no_crc;

    for (int iter = 0; iter < N_MAX_ITE; ++iter)
    {
        for (int i = 0; i < A->m; i++)
        {
            int deg = A->check_deg[i];
            // gather
            for (int j = 0; j < deg; j++)
            {
                int v_node_idx = A->c_node_connected_index[i][j];
                int edge_idx   = A->cv_to_edge[i][v_node_idx];
                // [修正]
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

                // 僅對非縮短位元進行更新
                if (!(v_node_idx >= start_shortened_idx && v_node_idx < A->k))
                {
                    LQ[v_node_idx] = LQ[v_node_idx] - Lr[edge_idx] + new_Lr;
                }
                Lr[edge_idx] = new_Lr;
            }
        }

        for (int i = 0; i < A->n; i++)
        {
            if (i >= start_shortened_idx && i < A->k) dec_word_out[i] = 0;
            else dec_word_out[i] = (LQ[i] < 0.0) ? 1 : 0;
        }

        int syndrome_sum = 0;
        for (int i = 0; i < A->m; i++)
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
                const int *original_info_bits, int *bit_err_per_iter, int *syn_err_per_iter, bool *success_per_iter)
{
    double *Lq = (double *)calloc(A->total_connection, sizeof(double));
    double *Lr = (double *)calloc(A->total_connection, sizeof(double));
    double *LQ = (double *)calloc(A->n, sizeof(double));
    if (!Lq || !Lr || !LQ) { free(Lq); free(Lr); free(LQ); return; }

    memcpy(LQ, llr_in, (size_t)A->n * sizeof(double));
    const int start_shortened_idx = (int)k_info_len_no_crc;

    for (int iter = 0; iter < N_MAX_ITE; ++iter)
    {
        // V2C
        for (int i = 0; i < A->n; i++)
        {
            for (int j = 0; j < A->variable_deg[i]; j++)
            {
                int c_node_idx = A->v_node_connected_index[i][j];
                int edge_idx   = A->cv_to_edge[c_node_idx][i];
                if (i >= start_shortened_idx && i < A->k) Lq[edge_idx] = 1.0e6;
                else                                      Lq[edge_idx] = LQ[i] - Lr[edge_idx];
            }
        }

        // C2V (Min-Sum)
        for (int i = 0; i < A->m; i++)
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

        // A-posteriori & Hard decision
        for (int i = 0; i < A->n; i++)
        {
            LQ[i] = llr_in[i];
            for (int j = 0; j < A->variable_deg[i]; j++)
            {
                int c_node_idx = A->v_node_connected_index[i][j];
                int edge_idx   = A->cv_to_edge[c_node_idx][i];
                LQ[i] += Lr[edge_idx];
            }
            if (i >= start_shortened_idx && i < A->k) dec_word_out[i] = 0;
            else dec_word_out[i] = (LQ[i] < 0.0) ? 1 : 0;
        }

        int syndrome_sum = 0;
        for (int i = 0; i < A->m; i++)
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
                 const int *original_info_bits, int *bit_err_per_iter, int *syn_err_per_iter, bool *success_per_iter)
{
    double *Lr = (double *)calloc(A->total_connection, sizeof(double));
    double *LQ = (double *)calloc(A->n, sizeof(double));
    double *temp_Lq = (double *)malloc((size_t)A->max_row_weight * sizeof(double));
    if (!Lr || !LQ || !temp_Lq) { free(Lr); free(LQ); free(temp_Lq); return; }

    memcpy(LQ, llr_in, (size_t)A->n * sizeof(double));
    const int start_shortened_idx = (int)k_info_len_no_crc;

    for (int iter = 0; iter < N_MAX_ITE; ++iter)
    {
        for (int i = 0; i < A->m; i++)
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

        for (int i = 0; i < A->n; i++)
        {
            if (i >= start_shortened_idx && i < A->k) dec_word_out[i] = 0;
            else dec_word_out[i] = (LQ[i] < 0.0) ? 1 : 0;
        }

        int syndrome_sum = 0;
        for (int i = 0; i < A->m; i++)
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