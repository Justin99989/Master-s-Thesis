#ifndef SIMULATION_CHAIN_H
#define SIMULATION_CHAIN_H

#include "header.h"
#include <math.h>
#include <assert.h>

// =====================================================================================
// --- 內部輔助函式宣告 (Internal Helper Function Declarations) ---
// =====================================================================================

// 執行軟解調並將 LLR 數據流解交織
static void demodulate_and_deinterleave(const Complex *rx_symbols, int E_total_trans, ModulationOrder mod_order, double sigma_squared, double *llr_out);

// 執行速率解匹配並將當前傳輸的 LLR 與歷史 LLR 進行軟合併
static void rate_dematch_and_combine(const double *llr_deinterleaved, const alist *A, int E_cb, int rv_id, const CodeBlock *cb, size_t llr_read_offset, double **combined_llr_cb_io, size_t N_ref_cb);

// 執行解碼並進行 Syndrome 和 CRC 雙重校驗
static bool decode_and_check(const alist *A, const CodeBlock *cb, int C, const double *final_llr, DecoderType decoder_type, int **decoded_info_bits_out);

// 在傳輸塊(TB)解碼失敗後，累加所有碼塊的位元錯誤數
static long accumulate_bit_errors(const int *const *decoded_info_bits_from_cbs, const CodeBlock *code_blocks, int C, int k_info_tb);

// =====================================================================================
// --- 發送端鏈路實現 (Transmitter Chain Implementation) ---
// =====================================================================================

/**
 * @brief 執行完整的發送端處理鏈路。
 * @details 此函數模擬了從資訊位元到已調變複數符號的整個過程，包括：
 *          1. 對每個碼塊(Code Block)進行LDPC編碼。
 *          2. 根據目標傳輸位元數(E)和冗餘版本(rv_id)，對每個編碼後的碼塊進行速率匹配。
 *          3. 將所有碼塊的速率匹配輸出拼接(concatenate)在一起。
 *          4. 對拼接後的位元流進行位元級交織(interleaving)。
 *          5. 將交織後的位元流進行QAM調變，生成複數符號。
 * @param alist_array         [輸入] 指向 alist 結構陣列的指標，每個元素對應一個碼塊的圖結構。
 * @param code_blocks         [輸入] 指向 CodeBlock 結構陣列的指標，包含待編碼的資訊。
 * @param C                   [輸入] 碼塊的總數。
 * @param rv_id               [輸入] 當前傳輸使用的冗餘版本 (Redundancy Version) ID (0-3)。
 * @param total_k_prime_sum   [輸入] 所有碼塊的 K' 值之和，用於按比例分配傳輸資源。
 * @param E_total_trans       [輸入] 本次傳輸總共要發送的位元數。
 * @param mod_order           [輸入] 調變階數 (Qm)。
 * @param tx_symbols_out      [輸出] 指向存儲已調變複數符號的緩衝區。
 * @param N_ref_per_cb        [輸入] 每個碼塊的參考緩衝區大小 (僅在 LBRM 啟用時有意義)。
 * @return int                成功返回 0，失敗返回 -1。
 */
int run_transmitter_chain(const alist *alist_array, const CodeBlock *code_blocks, int C, int rv_id,
                          double total_k_prime_sum, int E_total_trans, ModulationOrder mod_order,
                          Complex *tx_symbols_out, size_t N_ref_per_cb)
{
    if (E_total_trans <= 0)
        return 0; // 沒有要傳輸的位元，直接返回。

    // 斷言，確保總傳輸位元數是調變階數的整數倍，否則無法一一對應到QAM符號。
    assert(E_total_trans % mod_order == 0 && "Total transmitted bits must be a multiple of modulation order.");

    int *concatenated_rm_bits = (int *)calloc(E_total_trans, sizeof(int));
    if (!concatenated_rm_bits)
    {
        fprintf(stderr, "[ERROR][TX] Malloc failed for 'concatenated_rm_bits' in TX chain.\n");
        return -1;
    }

    size_t rm_out_offset = 0;
    int E_total_allocated = 0; // 已分配的位元總數計數器

    // 逐一處理每個碼塊
    for (int cb_idx = 0; cb_idx < C; ++cb_idx)
    {
        if (alist_array[cb_idx].n == 0)
            continue; // 跳過無效的 alist

        const int k_prime = (int)code_blocks[cb_idx].len; // K' = 資訊位元 + CB CRC (如果有的話)
        const int K = alist_array[cb_idx].k;              // K = Kb * Zc，包含<NULL>填充位的長度
        const int num_fillers = K - k_prime;

        int *codeword = (int *)calloc(alist_array[cb_idx].n, sizeof(int));
        int *info_padded = (int *)calloc(K, sizeof(int));
        if (!codeword || !info_padded)
        {
            free(concatenated_rm_bits);
            free(codeword);
            free(info_padded);
            return -1;
        }

        // 步驟 1a: 準備編碼器輸入 - 進行<NULL>位填充 (Shortening)
        memcpy(info_padded + num_fillers, code_blocks[cb_idx].data, (size_t)k_prime * sizeof(int));

        // 步驟 1b: LDPC 編碼
        ldpc_encode(&alist_array[cb_idx], info_padded, codeword);

        // 步驟 2: 速率匹配 (Rate Matching)
        // 按比例計算當前碼塊應分配的傳輸位元數 E_cb
        int E_cb;
        if (cb_idx < C - 1)
        {
            E_cb = (int)round((double)E_total_trans * k_prime / total_k_prime_sum);
            E_cb = (E_cb / mod_order) * mod_order; // 確保 E_cb 是調變階數的整數倍
        }
        else
        {
            E_cb = E_total_trans - E_total_allocated; // 最後一個碼塊分配所有剩餘位元
        }

        if (E_cb > 0)
        {
            // 根據標準，系統性地打孔(Puncture)碼字的前 2*Zc 個位元。
            const int num_punctured_struct = 2 * alist_array[cb_idx].z_c;
            const int N = alist_array[cb_idx].n;

            // [關鍵] LBRM 核心邏輯：決定環形緩衝區的最終大小 Ncb
            int Ncb_full = N - num_punctured_struct;
            int Ncb_limited = Ncb_full; // 預設為完整大小
#if I_LBRM
            // 如果啟用LBRM，則 Ncb 取決於 N_ref
            if (N_ref_per_cb > 0 && N > (int)N_ref_per_cb)
            {
                // N_ref 是針對整個碼字 N 的參考大小，而循環緩衝區不包含打孔位元，因此也需減去
                Ncb_limited = (int)N_ref_per_cb - num_punctured_struct;
            }
#endif
            if (Ncb_limited <= 0)
                Ncb_limited = 1; // 安全保護

            // [關鍵] 根據 rv_id 計算循環緩衝區的讀取起始點 k0
            // 參考標準: TS 38.212, Table 5.4.2.1-2
            int k0 = 0;
            if (alist_array[cb_idx].bg_choice == 1)
            {
                const int factors[] = {0, 17, 33, 56};
                k0 = (int)(((long long)factors[rv_id] * Ncb_limited) / 66);
            }
            else
            { // BG2
                const int factors[] = {0, 13, 25, 43};
                k0 = (int)(((long long)factors[rv_id] * Ncb_limited) / 50);
            }

            // 從環形緩衝區讀取 E_cb 個位元
            for (int i = 0; i < E_cb; ++i)
            {
                int read_idx_in_codeword = num_punctured_struct + ((k0 + i) % Ncb_limited);
                concatenated_rm_bits[rm_out_offset + i] = codeword[read_idx_in_codeword];
            }
            rm_out_offset += E_cb;
            E_total_allocated += E_cb;
        }
        free(codeword);
        free(info_padded);
    }
    assert(E_total_allocated == E_total_trans && "Total allocated bits must match total transmitted bits.");

    // 步驟 3 & 4: 對拼接後的完整位元流進行交織和調變
    int *interleaved_bits = (int *)calloc(E_total_trans, sizeof(int));
    if (!interleaved_bits)
    {
        free(concatenated_rm_bits);
        return -1;
    }

    bit_interleave_int(concatenated_rm_bits, interleaved_bits, E_total_trans, mod_order);
    modulation(interleaved_bits, tx_symbols_out, E_total_trans, mod_order);

    free(concatenated_rm_bits);
    free(interleaved_bits);
    return 0;
}
// =====================================================================================
// --- 接收端鏈路實現 (Receiver Chain Implementation) ---
// =====================================================================================

/**
 * @brief 執行單次 HARQ 傳輸的接收、合併和解碼流程。
 * @return int 返回 1 (true) 表示傳輸塊(TB)成功解碼，返回 0 (false) 表示失敗。
 */
int run_receiver_chain_single_tx(const alist *alist_array, const CodeBlock *code_blocks, int C, const Complex *rx_symbols,
                                 double sigma_squared, double total_k_prime_sum, int E_total_trans, ModulationOrder mod_order, int rv_id,
                                 double **combined_llr_cbs_io, long *bit_error_count_out, DecoderType decoder_type, int k_info_tb,
                                 size_t N_ref_per_cb)
{
    if (E_total_trans <= 0)
    {
        *bit_error_count_out = 0;
        return 1; // 如果沒有傳輸任何位元，視為成功
    }

    // --- 步驟 1: 軟解調與解交織 ---
    double *llr_deinterleaved = (double *)calloc(E_total_trans, sizeof(double));
    if (!llr_deinterleaved)
    {
        exit(1);
    }
    demodulate_and_deinterleave(rx_symbols, E_total_trans, mod_order, sigma_squared, llr_deinterleaved);

    bool is_tb_error = false;
    int **decoded_info_bits_from_cbs = (int **)calloc(C, sizeof(int *));
    if (!decoded_info_bits_from_cbs)
    {
        free(llr_deinterleaved);
        exit(1);
    }

    size_t llr_read_offset = 0;
    int E_total_allocated = 0;
    // --- 步驟 2: 對每個碼塊獨立進行速率解匹配、合併和解碼 ---
    for (int cb_idx = 0; cb_idx < C; ++cb_idx)
    {
        if (alist_array[cb_idx].n == 0)
            continue;

        // 計算當前碼塊對應的傳輸位元數 E_cb
        const int K_prime = (int)code_blocks[cb_idx].len;
        int E_cb;
        if (cb_idx < C - 1)
        {
            E_cb = (int)round((double)E_total_trans * K_prime / total_k_prime_sum);
            E_cb = (E_cb / mod_order) * mod_order;
        }
        else
        {
            E_cb = E_total_trans - E_total_allocated;
        }
        E_total_allocated += E_cb;

        // 步驟 2a: 速率解匹配與 HARQ 軟合併
        rate_dematch_and_combine(llr_deinterleaved, &alist_array[cb_idx], E_cb, rv_id, &code_blocks[cb_idx], llr_read_offset, &combined_llr_cbs_io[cb_idx], N_ref_per_cb);
        llr_read_offset += E_cb;

        // 步驟 2b: 解碼與校驗
        bool cb_success = decode_and_check(&alist_array[cb_idx], &code_blocks[cb_idx], C, combined_llr_cbs_io[cb_idx], decoder_type, &decoded_info_bits_from_cbs[cb_idx]);

        // 如果任何一個碼塊解碼失敗，整個傳輸塊即宣告失敗
        if (!cb_success)
        {
            is_tb_error = true;
        }
    }

    // --- 步驟 3: 最終判斷與統計 ---
    // 僅在 TB 確實出錯時才計算位元錯誤數
    *bit_error_count_out = is_tb_error ? accumulate_bit_errors((const int *const *)decoded_info_bits_from_cbs, code_blocks, C, k_info_tb) : 0;

    // --- 步驟 4: 釋放臨時記憶體 ---
    for (int i = 0; i < C; ++i)
    {
        if (decoded_info_bits_from_cbs[i])
            free(decoded_info_bits_from_cbs[i]);
    }
    free(decoded_info_bits_from_cbs);
    free(llr_deinterleaved);

    return is_tb_error ? 0 : 1;
}

// =====================================================================================
// --- 接收端鏈路內部輔助函式 ---
// =====================================================================================

/** @brief (內部輔助) 執行軟解調和位元解交織。 */
static void demodulate_and_deinterleave(const Complex *rx_symbols, int E_total_trans, ModulationOrder mod_order, double sigma_squared, double *llr_out)
{
    double *llr_demod = (double *)calloc(E_total_trans, sizeof(double));
    if (!llr_demod)
    {
        exit(1);
    }

    for (int i = 0; i < E_total_trans / mod_order; ++i)
    {
        soft_demodulation(rx_symbols[i], mod_order, sigma_squared, &llr_demod[i * mod_order]);
    }
    bit_deinterleave_double(llr_demod, llr_out, E_total_trans, mod_order);
    free(llr_demod);
}

/**
 * @brief (內部輔助) 執行速率解匹配和HARQ軟資訊合併。
 * @details 將當前接收到的 LLR 流根據 rv_id 放置到碼字 LLR 緩衝區的正確位置，並與歷史 LLR 進行累加。
 */
static void rate_dematch_and_combine(const double *llr_deinterleaved, const alist *A, int E_cb, int rv_id, const CodeBlock *cb, size_t llr_read_offset, double **combined_llr_cb_io, size_t N_ref_cb)
{
    // 為本次傳輸的 LLR 創建一個臨時緩衝區，大小為完整碼字長度 N
    double *current_rx_llr = (double *)calloc(A->n, sizeof(double));
    if (!current_rx_llr)
    {
        exit(1);
    }

    if (E_cb > 0)
    {
        const int num_punctured_struct = 2 * A->z_c;
        const int N = A->n;

        // [關鍵] LBRM 核心邏輯：計算與發送端完全一致的循環緩衝區大小
        int Ncb_full = N - num_punctured_struct;
        int Ncb_limited = Ncb_full;
#if I_LBRM
        if (N_ref_cb > 0 && N > (int)N_ref_cb)
        {
            Ncb_limited = (int)N_ref_cb - num_punctured_struct;
        }
#endif
        if (Ncb_limited <= 0)
            Ncb_limited = 1;

        // [關鍵] 計算與發送端完全一致的起始位置 k0
        int k0 = 0;
        if (A->bg_choice == 1)
        {
            const int factors[] = {0, 17, 33, 56};
            k0 = (int)(((long long)factors[rv_id] * Ncb_limited) / 66);
        }
        else
        {
            const int factors[] = {0, 13, 25, 43};
            k0 = (int)(((long long)factors[rv_id] * Ncb_limited) / 50);
        }

        // 將接收到的LLR流根據k0和環形緩衝區規則，放置到碼字LLR緩衝區的對應位置
        for (int i = 0; i < E_cb; ++i)
        {
            current_rx_llr[num_punctured_struct + ((k0 + i) % Ncb_limited)] = llr_deinterleaved[llr_read_offset + i];
        }
    }

    // 處理縮短位元：為這些位元賦予高可信度的'0' LLR (+inf)
    const int num_shortened = A->k - (int)cb->len;
    for (int i = 0; i < num_shortened; ++i)
    {
        // 僅在第一次傳輸時(即歷史LLR緩衝區為0時)設置，避免覆蓋已合併的LLR
        if ((*combined_llr_cb_io)[i] == 0.0)
        {
            current_rx_llr[i] = 1.0e6;
        }
    }

    // IR-HARQ 軟合併: 將本次傳輸的 LLR 與歷史 LLR 進行累加
    for (int i = 0; i < A->n; ++i)
    {
        (*combined_llr_cb_io)[i] += current_rx_llr[i];
    }
    free(current_rx_llr);
}

/** @brief (內部輔助) 執行單個碼塊的解碼並進行校驗。 */
static bool decode_and_check(const alist *A, const CodeBlock *cb, int C, const double *final_llr, DecoderType decoder_type, int **decoded_info_bits_out)
{
    int *decoded_word_full = (int *)calloc(A->n, sizeof(int));
    if (!decoded_word_full)
    {
        exit(1);
    }

    bool success;
    const bool is_cb_segmented = (C > 1);

    // 計算並傳遞不含CRC的純資訊長度給解碼器和CRC校驗函數
    size_t k_info_len_no_crc;
    if (is_cb_segmented)
    {
        k_info_len_no_crc = cb->len - 24; // 對於分割後的碼塊，其長度 cb->len 包含 24 位 CB-CRC
    }
    else
    {
        k_info_len_no_crc = cb->original_info_len; // 對於未分割的傳輸塊，其原始資訊長度已儲存
    }

    // 根據選擇的解碼器類型調用對應的解碼函數
    switch (decoder_type)
    {
    case DECODER_SPA:
        success = SPA_decode(decoded_word_full, A, final_llr, k_info_len_no_crc, cb->crc, is_cb_segmented);
        break;
    case DECODER_MSA:
        success = MSA_decode(decoded_word_full, A, final_llr, k_info_len_no_crc, cb->crc, is_cb_segmented);
        break;
    case DECODER_LSPA:
        success = LSPA_decode(decoded_word_full, A, final_llr, k_info_len_no_crc, cb->crc, is_cb_segmented);
        break;
    case DECODER_LMSA:
        success = LMSA_decode(decoded_word_full, A, final_llr, k_info_len_no_crc, cb->crc, is_cb_segmented);
        break;
    default:
        success = false;
        break;
    }

    // 為BER統計保存解碼出的資訊位元(即使是錯誤的)。
    *decoded_info_bits_out = (int *)calloc(cb->original_info_len, sizeof(int));
    if (!(*decoded_info_bits_out))
    {
        free(decoded_word_full);
        exit(1);
    }

    // 從完整解碼碼字中提取出原始資訊位元部分
    const int num_shortened = A->k - (int)cb->len;
    memcpy(*decoded_info_bits_out, decoded_word_full + num_shortened, (size_t)cb->original_info_len * sizeof(int));

    free(decoded_word_full);
    return success;
}

/** @brief (內部輔助) 在TB解碼失敗後，累加所有已解碼碼塊的位元錯誤數。*/
static long accumulate_bit_errors(const int *const *decoded_info_bits_from_cbs, const CodeBlock *code_blocks, int C, int k_info_tb)
{
    long total_bit_errors = 0;
    size_t bits_counted = 0;
    // 遍歷所有碼塊
    for (int i = 0; i < C; ++i)
    {
        if (decoded_info_bits_from_cbs[i] && code_blocks[i].original_info_bits)
        {
            // 遍歷該碼塊中的每一個原始資訊位元
            for (size_t j = 0; j < code_blocks[i].original_info_len; ++j)
            {
                // 確保我們只統計屬於原始TB資訊位元的部分
                if (bits_counted < (size_t)k_info_tb)
                {
                    // 比較解碼位元與原始位元，若不同則錯誤數+1
                    if (decoded_info_bits_from_cbs[i][j] != code_blocks[i].original_info_bits[j])
                    {
                        total_bit_errors++;
                    }
                }
                else
                {
                    break; // 已統計完所有原始資訊位元，跳出內層迴圈
                }
                bits_counted++;
            }
        }
        if (bits_counted >= (size_t)k_info_tb)
        {
            break; // 已統計完所有原始資訊位元，跳出外層迴圈
        }
    }
    return total_bit_errors;
}

#endif