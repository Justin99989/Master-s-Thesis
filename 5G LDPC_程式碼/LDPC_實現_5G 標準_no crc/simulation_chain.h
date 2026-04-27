/*
 * --- START OF FILE simulation_chain.h ---
 */

#ifndef SIMULATION_CHAIN_H
#define SIMULATION_CHAIN_H

#include "header.h"
#include <math.h>
#include <assert.h>

// =====================================================================================
// --- 內部輔助函式宣告 ---
// =====================================================================================

static void demodulate_and_deinterleave(const Complex *rx_symbols, int E_total_trans, ModulationOrder mod_order, double sigma_squared, double *llr_out);
static void rate_dematch_and_combine(const double *llr_deinterleaved, const alist *A, int E_cb, int rv_id, const CodeBlock *cb, size_t llr_read_offset, double **combined_llr_cb_io, size_t N_ref_cb);

// 解碼並收集每迭代統計
static void decode_and_collect_stats(const alist *A, const CodeBlock *cb, int C, const double *final_llr, DecoderType decoder_type,
                                     int *cb_bit_err_per_iter, bool *cb_success_per_iter);

// =====================================================================================
// --- 發送端鏈路實現 ---
// =====================================================================================

int run_transmitter_chain(const alist *alist_array, const CodeBlock *code_blocks, int C, int rv_id,
                          double total_k_prime_sum, int E_total_trans, ModulationOrder mod_order,
                          Complex *tx_symbols_out, size_t N_ref_per_cb)
{
    if (E_total_trans <= 0) return 0;
    assert(E_total_trans % mod_order == 0);

    int *concatenated_rm_bits = (int *)calloc(E_total_trans, sizeof(int));
    if (!concatenated_rm_bits) return -1;

    size_t rm_out_offset = 0;
    int E_total_allocated = 0;

    for (int cb_idx = 0; cb_idx < C; ++cb_idx)
    {
        if (alist_array[cb_idx].n == 0) continue;

        const int k_prime = (int)code_blocks[cb_idx].len; // 有效資料長度
        const int K = alist_array[cb_idx].k;             // LDPC 輸入總長度 (包含填充)

        int *codeword = (int *)calloc(alist_array[cb_idx].n, sizeof(int));
        int *info_padded = (int *)calloc(K, sizeof(int));
        if (!codeword || !info_padded) {
            free(concatenated_rm_bits); free(codeword); free(info_padded);
            return -1;
        }

        memcpy(info_padded, code_blocks[cb_idx].data, (size_t)k_prime * sizeof(int));
        
        ldpc_encode(&alist_array[cb_idx], info_padded, codeword);

        // 速率匹配
        int E_cb;
        if (cb_idx < C - 1) {
            E_cb = (int)round((double)E_total_trans * k_prime / total_k_prime_sum);
            E_cb = (E_cb / mod_order) * mod_order;
        } else {
            E_cb = E_total_trans - E_total_allocated;
        }

        if (E_cb > 0)
        {
            const int num_punctured_struct = 2 * alist_array[cb_idx].z_c;
            const int N = alist_array[cb_idx].n;
            int Ncb_limited = N - num_punctured_struct;

            // LBRM 邏輯
#if I_LBRM
            if (N_ref_per_cb > 0 && N > (int)N_ref_per_cb) {
                Ncb_limited = (int)N_ref_per_cb - num_punctured_struct;
            }
#endif
            if (Ncb_limited <= 0) Ncb_limited = 1;

            int k0 = 0;
            if (alist_array[cb_idx].bg_choice == 1) {
                const int factors[] = {0, 17, 33, 56};
                k0 = (int)(((long long)factors[rv_id] * Ncb_limited) / 66);
            } else {
                const int factors[] = {0, 13, 25, 43};
                k0 = (int)(((long long)factors[rv_id] * Ncb_limited) / 50);
            }

            for (int i = 0; i < E_cb; ++i) {
                int read_idx_in_codeword = num_punctured_struct + ((k0 + i) % Ncb_limited);
                concatenated_rm_bits[rm_out_offset + i] = codeword[read_idx_in_codeword];
            }
            rm_out_offset += E_cb;
            E_total_allocated += E_cb;
        }
        free(codeword); free(info_padded);
    }
    assert(E_total_allocated == E_total_trans);

    int *interleaved_bits = (int *)calloc(E_total_trans, sizeof(int));
    if (!interleaved_bits) { free(concatenated_rm_bits); return -1; }

    bit_interleave_int(concatenated_rm_bits, interleaved_bits, E_total_trans, mod_order);
    modulation(interleaved_bits, tx_symbols_out, E_total_trans, mod_order);

    free(concatenated_rm_bits); free(interleaved_bits);
    return 0;
}

// =====================================================================================
// --- 接收端鏈路實現 ---
// =====================================================================================

void run_receiver_chain_single_tx(const alist *alist_array, const CodeBlock *code_blocks, int C, const Complex *rx_symbols,
                                  double sigma_squared, double total_k_prime_sum, int E_total_trans, ModulationOrder mod_order, int rv_id,
                                  double **combined_llr_cbs_io, DecoderType decoder_type, int k_info_tb, size_t N_ref_per_cb,
                                  int *tb_bit_err_per_iter, int *tb_blk_err_per_iter, bool *tb_success_per_iter)
{
    // 初始化輸出統計
    for (int i = 0; i < N_MAX_ITE; ++i) {
        tb_bit_err_per_iter[i] = 0;
        tb_blk_err_per_iter[i] = 0;
        tb_success_per_iter[i] = false;
    }

    if (E_total_trans <= 0) {
        for (int i = 0; i < N_MAX_ITE; ++i) tb_blk_err_per_iter[i] = 1; 
        return;
    }

    // 1. 解調與解交織
    double *llr_deinterleaved = (double *)calloc(E_total_trans, sizeof(double));
    if (!llr_deinterleaved) exit(1);
    demodulate_and_deinterleave(rx_symbols, E_total_trans, mod_order, sigma_squared, llr_deinterleaved);

    // 2. 準備 CB 級別的統計暫存
    int **all_cb_bit_errs = (int **)calloc(C, sizeof(int *));
    bool **all_cb_success = (bool **)calloc(C, sizeof(bool *));
    for(int i=0; i<C; ++i) {
        all_cb_bit_errs[i] = (int *)calloc(N_MAX_ITE, sizeof(int));
        all_cb_success[i] = (bool *)calloc(N_MAX_ITE, sizeof(bool));
    }

    size_t llr_read_offset = 0;
    int E_total_allocated = 0;

    // 3. 逐個 CB 處理
    for (int cb_idx = 0; cb_idx < C; ++cb_idx)
    {
        if (alist_array[cb_idx].n == 0) continue;

        const int K_prime = (int)code_blocks[cb_idx].len;
        int E_cb;
        if (cb_idx < C - 1) {
            E_cb = (int)round((double)E_total_trans * K_prime / total_k_prime_sum);
            E_cb = (E_cb / mod_order) * mod_order;
        } else {
            E_cb = E_total_trans - E_total_allocated;
        }
        E_total_allocated += E_cb;

        // 3a. 速率解匹配與合併
        rate_dematch_and_combine(llr_deinterleaved, &alist_array[cb_idx], E_cb, rv_id, &code_blocks[cb_idx], llr_read_offset, &combined_llr_cbs_io[cb_idx], N_ref_per_cb);
        llr_read_offset += E_cb;

        // 3b. 解碼並收集每迭代統計
        decode_and_collect_stats(&alist_array[cb_idx], &code_blocks[cb_idx], C, combined_llr_cbs_io[cb_idx], decoder_type,
                                 all_cb_bit_errs[cb_idx], all_cb_success[cb_idx]);
    }

    // 4. 合併 CB 統計到 TB 統計
    for (int iter = 0; iter < N_MAX_ITE; ++iter)
    {
        long current_iter_total_bits_err = 0;
        bool current_iter_tb_success = true;

        for (int cb_idx = 0; cb_idx < C; ++cb_idx)
        {
            if (alist_array[cb_idx].n == 0) continue;
            current_iter_total_bits_err += all_cb_bit_errs[cb_idx][iter];
            if (!all_cb_success[cb_idx][iter]) {
                current_iter_tb_success = false;
            }
        }
        
        if (current_iter_total_bits_err > k_info_tb) current_iter_total_bits_err = k_info_tb;

        tb_bit_err_per_iter[iter] = (int)current_iter_total_bits_err;
        tb_success_per_iter[iter] = current_iter_tb_success;
        tb_blk_err_per_iter[iter] = current_iter_tb_success ? 0 : 1;
    }

    for(int i=0; i<C; ++i) {
        free(all_cb_bit_errs[i]);
        free(all_cb_success[i]);
    }
    free(all_cb_bit_errs);
    free(all_cb_success);
    free(llr_deinterleaved);
}

// =====================================================================================
// --- 內部輔助函式實現 ---
// =====================================================================================

static void demodulate_and_deinterleave(const Complex *rx_symbols, int E_total_trans, ModulationOrder mod_order, double sigma_squared, double *llr_out)
{
    double *llr_demod = (double *)calloc(E_total_trans, sizeof(double));
    if (!llr_demod) exit(1);

    for (int i = 0; i < E_total_trans / mod_order; ++i) {
        soft_demodulation(rx_symbols[i], mod_order, sigma_squared, &llr_demod[i * mod_order]);
    }
    bit_deinterleave_double(llr_demod, llr_out, E_total_trans, mod_order);
    free(llr_demod);
}

static void rate_dematch_and_combine(const double *llr_deinterleaved, const alist *A, int E_cb, int rv_id, const CodeBlock *cb, size_t llr_read_offset, double **combined_llr_cb_io, size_t N_ref_cb)
{
    double *current_rx_llr = (double *)calloc(A->n, sizeof(double));
    if (!current_rx_llr) exit(1);

    if (E_cb > 0)
    {
        const int num_punctured_struct = 2 * A->z_c;
        const int N = A->n;
        int Ncb_limited = N - num_punctured_struct;

#if I_LBRM
        if (N_ref_cb > 0 && N > (int)N_ref_cb) {
            Ncb_limited = (int)N_ref_cb - num_punctured_struct;
        }
#endif
        if (Ncb_limited <= 0) Ncb_limited = 1;

        int k0 = 0;
        if (A->bg_choice == 1) {
            const int factors[] = {0, 17, 33, 56};
            k0 = (int)(((long long)factors[rv_id] * Ncb_limited) / 66);
        } else {
            const int factors[] = {0, 13, 25, 43};
            k0 = (int)(((long long)factors[rv_id] * Ncb_limited) / 50);
        }

        for (int i = 0; i < E_cb; ++i) {
            current_rx_llr[num_punctured_struct + ((k0 + i) % Ncb_limited)] = llr_deinterleaved[llr_read_offset + i];
        }
    }

    // 縮短碼處理：資料在前，0 在後
    // 縮短位元位於索引 [k_prime, K-1]
    const int k_prime = (int)cb->len;
    const int K = A->k;
    // const int num_shortened = K - k_prime; // 註解掉，直接用 K

    for (int i = k_prime; i < K; ++i)
    {
        if ((*combined_llr_cb_io)[i] == 0.0) {
            current_rx_llr[i] = 1.0e6; // 為尾部的填充位設置高可信度'0'的LLR
        }
    }

    for (int i = 0; i < A->n; ++i) {
        (*combined_llr_cb_io)[i] += current_rx_llr[i];
    }
    free(current_rx_llr);
}

/**
 * @brief (內部輔助) 調用解碼器並收集每迭代統計。
 */
static void decode_and_collect_stats(const alist *A, const CodeBlock *cb, int C, const double *final_llr, DecoderType decoder_type,
                                     int *cb_bit_err_per_iter, bool *cb_success_per_iter)
{
    int *decoded_word_full = (int *)calloc(A->n, sizeof(int));
    if (!decoded_word_full) exit(1);

    int *syn_err_per_iter = (int *)calloc(N_MAX_ITE, sizeof(int));
    if (!syn_err_per_iter) exit(1);

    const bool is_cb_segmented = (C > 1);
    size_t k_info_len_no_crc;
    k_info_len_no_crc = cb->len; 

    switch (decoder_type) {
    case DECODER_SPA:
        SPA_decode(decoded_word_full, A, final_llr, k_info_len_no_crc, cb->original_info_bits, cb_bit_err_per_iter, syn_err_per_iter, cb_success_per_iter);
        break;
    case DECODER_MSA:
        MSA_decode(decoded_word_full, A, final_llr, k_info_len_no_crc, cb->original_info_bits, cb_bit_err_per_iter, syn_err_per_iter, cb_success_per_iter);
        break;
    case DECODER_LSPA:
        LSPA_decode(decoded_word_full, A, final_llr, k_info_len_no_crc, cb->original_info_bits, cb_bit_err_per_iter, syn_err_per_iter, cb_success_per_iter);
        break;
    case DECODER_LMSA:
        LMSA_decode(decoded_word_full, A, final_llr, k_info_len_no_crc, cb->original_info_bits, cb_bit_err_per_iter, syn_err_per_iter, cb_success_per_iter);
        break;
    }

    free(decoded_word_full);
    free(syn_err_per_iter);
}

#endif